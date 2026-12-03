#!/usr/bin/env python3
"""Map sourmash gather matches that YACHT dereplicated away to their YACHT representative.

YACHT trains on an ANI-dereplicated copy of its database (one genome per group closer than
``ani_thresh``), while the sourmash gather database is often the full genome set. Gather can then
pick a genome that YACHT never saw, and a name-based merge leaves that row without any YACHT
decision, so post-processing drops it and its reads end up "unclassified".

``merge_with_representatives`` does the name-based outer merge as before and then, for every
gather row with no YACHT row of the same ``organism_name`` in the same sample, compares it with every
YACHT row of that sample (max containment ANI on the FracMinHash sketches YACHT keeps in
``<intermediate_files_dir>/signatures/<md5>.sig``). Candidates at ANI >= YACHT's ``ani_thresh`` are
genomes YACHT cannot tell apart from the gather genome; the representative is the one YACHT called
present at the highest min_coverage level (ties: highest ANI). Its YACHT decision columns (p_vals,
confidences, file_name) are copied onto the gather row. Gather columns (including relative_abundance),
``organism_name`` and lineage stay the gather genome's.

Three audit columns are appended to every merged row:

* ``yacht_match``: ``exact`` (same name), ``representative`` (mapped), ``none`` (no YACHT decision),
  empty on rows that are not gather matches (YACHT-only rows, the synthetic ``unclassified`` row);
* ``yacht_representative``: organism_name of the representative (``representative`` rows only);
* ``yacht_representative_ani``: max containment ANI to the representative.

Only the Python standard library is used for the sketches (``json`` + ``set``); pandas is only used
for the table merge. Anything missing (config, manifest, signatures, a single ``.sig``) never fails
the run: the affected rows stay ``none`` and a WARNING is logged.
"""
from __future__ import annotations

import csv
import gzip
import json
import logging
import os
import re
import threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

LOGGER = logging.getLogger("yacht_representative")

AUDIT_COLUMNS = ["yacht_match", "yacht_representative", "yacht_representative_ani"]
MERGE_KEYS = ["organism_name", "WGS_ID"]
WEIGHT_COLUMN = "f_unique_weighted"
NONE_WARNING_SHARE = 0.05
READ_THREADS = 8  # sketch reads are I/O bound (shared storage); JSON parsing is cheap
READ_BATCH = 512
_GATHER_FLAG = "__gather_row"
_YACHT_FLAG = "__yacht_row"
_LEVEL = re.compile(r"min_coverage\s*([0-9eE.+-]+)")


def coverage_strength(file_name) -> float:
    """Highest YACHT min_coverage level a genome was called present at (presence at a higher level is a
    stricter test, so a stronger call); -1 when none."""
    levels = []
    for value in _LEVEL.findall(str(file_name) if isinstance(file_name, str) else ""):
        try:
            levels.append(float(value))
        except ValueError:
            continue
    return max(levels, default=-1.0)


def configure_logging() -> None:
    """INFO/WARNING lines on stderr (captured in the Nextflow .command.log) when run as a script."""
    if not logging.getLogger().handlers:
        logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")


class YachtSketches:
    """Read-only view of a YACHT database: config, manifests and the per-genome sketches.

    ``available`` is False (with ``reason`` set) when representative mapping cannot run.
    """

    def __init__(self, config_path: str | os.PathLike | None, min_ani: float | None = None):
        self.available = False
        self.reason = ""
        self.ksize = 0
        self.ani_thresh = 1.0
        self.signatures_dir: Path | None = None
        self._kept_name_to_md5: dict[str, str] | None = None
        self._all_name_to_md5: dict[str, str] | None = None
        self._manifest_path: Path | None = None
        self._sourmash_manifest: Path | None = None
        self._cache: dict[str, frozenset | None] = {}
        self._max_hash: dict[str, int] = {}
        self._missing: set[str] = set()
        self._lock = threading.Lock()  # lazy manifest loads may be reached from reader threads
        if not config_path:
            self.reason = "no YACHT config given (--yacht_config)"
            return
        try:
            real_config = Path(os.path.realpath(config_path))
            with open(real_config) as handle:
                config = json.load(handle)
            self.ksize = int(config["ksize"])
            self.ani_thresh = float(config["ani_thresh"])
            if min_ani is not None:
                self.ani_thresh = float(min_ani)
            base = real_config.parent
            intermediate = Path(config["intermediate_files_dir"])
            intermediate = intermediate if intermediate.is_absolute() else base / intermediate
            manifest = Path(config["manifest_file_path"])
            self._manifest_path = manifest if manifest.is_absolute() else base / manifest
        except (OSError, ValueError, KeyError, TypeError) as error:
            self.reason = f"cannot read YACHT config {config_path}: {error}"
            return
        signatures = intermediate / "signatures"
        if not signatures.is_dir():
            self.reason = f"YACHT signatures directory not found: {signatures}"
            return
        if not self._manifest_path.is_file():
            self.reason = f"YACHT manifest not found: {self._manifest_path}"
            return
        self.signatures_dir = signatures
        self._sourmash_manifest = intermediate / "SOURMASH-MANIFEST.csv"
        self.available = True

    # -- manifests -------------------------------------------------------------------------
    def kept_md5(self, organism_name: str) -> str | None:
        """md5 of a genome kept in the YACHT database (YACHT's processed manifest)."""
        with self._lock:
            if self._kept_name_to_md5 is None:
                names: dict[str, str] = {}
                try:
                    with open(self._manifest_path, newline="") as handle:
                        for row in csv.DictReader(handle, delimiter="\t"):
                            names[row["organism_name"]] = row["md5sum"]
                except (OSError, KeyError, csv.Error) as error:
                    LOGGER.warning("Cannot read YACHT manifest %s: %s", self._manifest_path, error)
                self._kept_name_to_md5 = names
        return self._kept_name_to_md5.get(organism_name)

    def in_yacht_db(self, organism_name: str) -> bool:
        return self.kept_md5(organism_name) is not None

    def _any_md5(self, organism_name: str) -> str | None:
        """md5 of any genome YACHT sketched (kept or removed), via the intermediate sourmash manifest."""
        with self._lock:
            if self._all_name_to_md5 is None:
                names: dict[str, str] = {}
                path = self._sourmash_manifest
                if path is not None and path.is_file():
                    try:
                        with open(path, newline="") as handle:
                            lines = (line for line in handle if not line.startswith("#"))
                            for row in csv.DictReader(lines):
                                names.setdefault(row["name"], row["md5"])
                    except (OSError, KeyError, csv.Error) as error:
                        LOGGER.warning("Cannot read %s: %s", path, error)
                self._all_name_to_md5 = names
        return self._all_name_to_md5.get(organism_name)

    # -- sketches --------------------------------------------------------------------------
    def _read_sig(self, md5: str) -> tuple[frozenset, int] | None:
        for name in (f"{md5}.sig", f"{md5}.sig.gz"):
            path = self.signatures_dir / name
            if not path.is_file():
                continue
            try:
                with open(path, "rb") as handle:
                    raw = handle.read()
                if raw[:2] == b"\x1f\x8b":
                    raw = gzip.decompress(raw)
                data = json.loads(raw)
                for record in data if isinstance(data, list) else [data]:
                    for sketch in record.get("signatures", []):
                        if int(sketch.get("ksize", -1)) == self.ksize and sketch.get("molecule", "DNA").upper() == "DNA":
                            return frozenset(sketch.get("mins", [])), int(sketch.get("max_hash") or 0)
                LOGGER.debug("%s has no k=%s sketch", path, self.ksize)
            except (OSError, ValueError, TypeError, AttributeError) as error:
                LOGGER.warning("Cannot read sketch %s: %s", path, error)
            return None
        return None

    def hashes(self, md5: str | None, organism_name: str | None = None, *, cache: bool = True) -> frozenset | None:
        """Sketch hashes of one genome, by md5, else by name through the intermediate manifest."""
        if not self.available:
            return None
        key = md5 if isinstance(md5, str) and md5 else None
        if key is not None and key in self._cache:
            return self._cache[key]
        result = self._read_sig(key) if key else None
        if result is None and organism_name:
            alt = self._any_md5(organism_name)
            if alt and alt != key:
                result = self._read_sig(alt)
        sketch = None
        if result is not None:
            sketch, max_hash = result
            if key:
                self._max_hash[key] = max_hash
        else:
            self._missing.add(key or str(organism_name))
        if cache and key is not None:
            self._cache[key] = sketch
        return sketch

    @property
    def missing_sketches(self) -> int:
        return len(self._missing)

    def max_hash(self, md5: str) -> int:
        return self._max_hash.get(md5, 0)


def containment_ani(shared: int, size_a: int, size_b: int, ksize: int) -> float:
    """sourmash max_containment_ani: max(|A∩B|/|A|, |A∩B|/|B|) ** (1/ksize)."""
    if shared <= 0 or size_a <= 0 or size_b <= 0:
        return 0.0
    return max(shared / size_a, shared / size_b) ** (1.0 / ksize)


def find_representatives(
    queries: dict[tuple[str, str], frozenset],
    candidates_for: dict[tuple[str, str], set[tuple[str, str]]],
    db: YachtSketches,
    strength: dict[tuple[str, str], float] | None = None,
) -> dict[tuple[str, str], tuple[str, float]]:
    """Best YACHT candidate per gather genome and sample.

    queries: (sample, gather md5) -> sketch. candidates_for: same key -> {(organism_name, md5)} of the
    YACHT rows of that sample. Every candidate sketch is read once per run (shared between samples)
    and compared to all its queries through an inverted index over the query hashes, so the cost is
    one pass over the candidate hashes instead of one set intersection per pair.
    Only candidates with ANI >= ani_thresh qualify: YACHT cannot tell them apart from the gather genome.
    Among them the representative is the one with the strongest YACHT call (strength: (sample,
    organism_name) -> highest min_coverage level it was called present at), then the highest ANI, then
    the most shared hashes, then the name (deterministic).
    Returns key -> (representative organism_name, ANI).
    """
    index: dict[int, list[tuple[str, str]]] = defaultdict(list)
    for key, sketch in queries.items():
        for value in sketch:
            index[value].append(key)
    index_keys = frozenset(index)
    queries_of: dict[tuple[str, str], set[tuple[str, str]]] = defaultdict(set)
    for key, candidates in candidates_for.items():
        if key in queries:
            for candidate in candidates:
                queries_of[candidate].add(key)

    best: dict[tuple[str, str], tuple[float, float, int, str]] = {}
    ordered = sorted(queries_of.items())

    def read(item):
        (candidate_name, candidate_md5), _wanted = item
        return db.hashes(candidate_md5, candidate_name, cache=False)

    def batches():
        # read candidate sketches in parallel, a bounded batch at a time (memory stays small)
        with ThreadPoolExecutor(max_workers=READ_THREADS) as pool:
            for start in range(0, len(ordered), READ_BATCH):
                chunk = ordered[start:start + READ_BATCH]
                yield from zip(chunk, pool.map(read, chunk))

    for ((candidate_name, candidate_md5), wanted), sketch in batches():
        if not sketch:
            continue
        counts: dict[tuple[str, str], int] = defaultdict(int)
        for value in sketch & index_keys:
            for key in index[value]:
                if key in wanted:
                    counts[key] += 1
        for key, shared in counts.items():
            query = queries[key]
            query_max, candidate_max = db.max_hash(key[1]), db.max_hash(candidate_md5)
            if query_max and candidate_max and query_max != candidate_max:
                # sketches at different scaled: compare both at the coarser one
                limit = min(query_max, candidate_max)
                small_query = {value for value in query if value < limit}
                small_candidate = {value for value in sketch if value < limit}
                ani = containment_ani(len(small_query & small_candidate), len(small_query), len(small_candidate), db.ksize)
                shared = len(small_query & small_candidate)
            else:
                ani = containment_ani(shared, len(query), len(sketch), db.ksize)
            if ani < db.ani_thresh:
                continue
            call = (strength or {}).get((key[0], candidate_name), 0.0)
            current = best.get(key)
            rank = (call, ani, shared)
            if current is None or rank > current[:3] or (rank == current[:3] and candidate_name < current[3]):
                best[key] = (call, ani, shared, candidate_name)
    return {key: (name, ani) for key, (_call, ani, _shared, name) in best.items()}


def merge_with_representatives(
    sourmash_df: pd.DataFrame,
    yacht_df: pd.DataFrame | None,
    yacht_config: str | os.PathLike | None,
    min_ani: float | None = None,
) -> pd.DataFrame:
    """Outer-merge gather and YACHT rows by name, then map unmatched gather rows to a representative.

    Rows that matched by name are left untouched apart from the appended audit columns.
    """
    sourmash_df = sourmash_df.copy()
    if "name" in sourmash_df.columns and "organism_name" not in sourmash_df.columns:
        sourmash_df = sourmash_df.rename(columns={"name": "organism_name"})
    is_gather = sourmash_df["md5"].notna() if "md5" in sourmash_df.columns else pd.Series(False, index=sourmash_df.index)
    if "organism_name" in sourmash_df.columns:
        is_gather &= sourmash_df["organism_name"].astype(str).ne("unclassified")
    sourmash_df[_GATHER_FLAG] = is_gather

    if yacht_df is None:
        merged = sourmash_df
        merged[_YACHT_FLAG] = False
        yacht_value_columns: list[str] = []
    else:
        yacht_df = yacht_df.copy()
        yacht_df[_YACHT_FLAG] = True
        merged = pd.merge(sourmash_df, yacht_df, on=MERGE_KEYS, how="outer")
        merged[_YACHT_FLAG] = merged[_YACHT_FLAG].eq(True)
        yacht_value_columns = [c for c in yacht_df.columns if c not in MERGE_KEYS and c != _YACHT_FLAG]
    merged[_GATHER_FLAG] = merged[_GATHER_FLAG].eq(True)

    gather = merged[_GATHER_FLAG]
    exact = gather & merged[_YACHT_FLAG]
    unmatched = gather & ~merged[_YACHT_FLAG]
    match = pd.Series("", index=merged.index, dtype=object)
    match[exact] = "exact"
    match[unmatched] = "none"
    representative = pd.Series("", index=merged.index, dtype=object)
    ani_column = pd.Series(float("nan"), index=merged.index, dtype=float)

    db = YachtSketches(yacht_config, min_ani)
    if db.available:
        LOGGER.info("YACHT representative mapping: %s, min ANI %.4f%s", yacht_config, db.ani_thresh,
                    "" if min_ani is None else " (--representative_min_ani; YACHT ani_thresh overridden)")
    if unmatched.any() and not db.available:
        LOGGER.warning(
            "YACHT representative mapping disabled (%s): %d gather rows without a same-name YACHT row keep no "
            "YACHT decision, as before.",
            db.reason,
            int(unmatched.sum()),
        )
    elif unmatched.any() and yacht_df is not None:
        candidates_by_sample: dict[str, set[tuple[str, str]]] = defaultdict(set)
        unresolved_candidates = 0
        yacht_rows = merged[merged[_YACHT_FLAG]]  # every YACHT row of a sample, any min_coverage
        for name, sample in zip(yacht_rows["organism_name"], yacht_rows["WGS_ID"]):
            md5 = db.kept_md5(str(name))
            if md5 is None:
                unresolved_candidates += 1
                continue
            candidates_by_sample[str(sample)].add((str(name), md5))
        if unresolved_candidates:
            LOGGER.warning(
                "%d YACHT rows have no md5 in the YACHT manifest and cannot serve as representatives.",
                unresolved_candidates,
            )

        queries: dict[tuple[str, str], frozenset] = {}
        candidates_for: dict[tuple[str, str], set[tuple[str, str]]] = {}
        for md5, name, sample in zip(
            merged.loc[unmatched, "md5"], merged.loc[unmatched, "organism_name"], merged.loc[unmatched, "WGS_ID"]
        ):
            key = (str(sample), str(md5))
            sketch = db.hashes(key[1], str(name))
            if sketch and candidates_by_sample.get(key[0]):
                queries[key] = sketch
                candidates_for[key] = candidates_by_sample[key[0]]
        if db.missing_sketches:
            LOGGER.warning(
                "%d genome sketches were not found under %s; those gather rows stay yacht_match=none.",
                db.missing_sketches,
                db.signatures_dir,
            )

        strength = {}
        if "file_name" in yacht_rows.columns:
            strength = {
                (str(sample), str(name)): coverage_strength(file_name)
                for name, sample, file_name in zip(yacht_rows["organism_name"], yacht_rows["WGS_ID"], yacht_rows["file_name"])
            }
        found = find_representatives(queries, candidates_for, db, strength)
        yacht_lookup = (
            merged[merged[_YACHT_FLAG]]
            .assign(**{"__sample": lambda frame: frame["WGS_ID"].astype(str)})
            .drop_duplicates(["__sample", "organism_name"])
            .set_index(["__sample", "organism_name"])
        )
        for index in merged.index[unmatched]:
            key = (str(merged.at[index, "WGS_ID"]), str(merged.at[index, "md5"]))
            hit = found.get(key)
            if hit is None:
                continue
            name, ani = hit
            for column in yacht_value_columns:
                merged.at[index, column] = yacht_lookup.at[(key[0], name), column]
            match[index] = "representative"
            representative[index] = name
            ani_column[index] = round(ani, 6)

    merged["yacht_match"] = match
    merged["yacht_representative"] = representative
    merged["yacht_representative_ani"] = ani_column
    log_class_shares(merged, db)
    return merged.drop(columns=[_GATHER_FLAG, _YACHT_FLAG])


def log_class_shares(merged: pd.DataFrame, db: YachtSketches | None = None) -> dict[str, dict[str, float]]:
    """One line per sample: share of gather f_unique_weighted that is exact / representative / none."""
    shares: dict[str, dict[str, float]] = {}
    gather = merged[merged["yacht_match"].ne("")]
    if gather.empty:
        return shares
    weight_column = WEIGHT_COLUMN if WEIGHT_COLUMN in gather.columns else None
    for sample, rows in gather.groupby("WGS_ID", sort=True):
        weights = (
            pd.to_numeric(rows[weight_column], errors="coerce").fillna(0.0)
            if weight_column
            else pd.Series(1.0, index=rows.index)
        )
        total = float(weights.sum()) or 1.0
        share = {cls: float(weights[rows["yacht_match"].eq(cls)].sum()) / total for cls in ("exact", "representative", "none")}
        shares[str(sample)] = share
        none_rows = rows[rows["yacht_match"].eq("none")]
        detail = ""
        if db is not None and db.available and not none_rows.empty:
            in_db = none_rows["organism_name"].astype(str).map(db.in_yacht_db)
            absent = float(weights[none_rows.index[in_db.to_numpy()]].sum()) / total
            detail = f" (none: YACHT DB genome called absent {absent:.3f}, not in YACHT DB {share['none'] - absent:.3f})"
        basis = "f_unique_weighted" if weight_column else "row count"
        message = (
            f"YACHT merge {sample}: share of gather {basis} exact={share['exact']:.3f} "
            f"representative={share['representative']:.3f} none={share['none']:.3f}{detail}"
        )
        if share["none"] > NONE_WARNING_SHARE:
            LOGGER.warning("%s; none > %.0f%%: these gather matches have no YACHT decision and are dropped by "
                           "--min_coverage", message, NONE_WARNING_SHARE * 100)
        else:
            LOGGER.info(message)
    return shares
