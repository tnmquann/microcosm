process MERGE_READBASED_POSTPROCESS_INPUTS {
    tag "Aggregate read-based post-processing inputs: ${meta.id}"
    label 'process_low'

    conda "conda-forge::python=3.12 conda-forge::pandas=2.2.3"
    // python + pandas/openpyxl/biopython + gzip/zip/unzip for container profiles (Seqera Wave, frozen)
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/python_pandas_openpyxl_biopython_pruned:f9da7bb46b36d191' :
        'community.wave.seqera.io/library/python_pandas_openpyxl_biopython_pruned:e8608291079924c4' }"

    input:
    tuple val(meta), path(merged_inputs, stageAs: 'merged_inputs/*', arity: '1..*')

    output:
    tuple val(meta), path('merged_sourmash_yacht.csv'), emit: merged_csv
    path 'versions.yml', emit: versions

    script:
    """
    set -euo pipefail

    # bash glob, not find: the pruned container ships no findutils (sorted, staged symlinks count as files)
    shopt -s nullglob
    declare -a input_files=(merged_inputs/*.csv)
    shopt -u nullglob
    if [[ "\${#input_files[@]}" -eq 0 ]]; then
        echo 'ERROR: No single-sketch merged CSV files were staged for aggregate post-processing.' >&2
        exit 1
    fi

    python - merged_sourmash_yacht.csv "\${input_files[@]}" <<'PY'
import sys
from pathlib import Path

import pandas as pd

target = Path(sys.argv[1])
input_paths = [Path(path) for path in sys.argv[2:]]
frames = []
for input_path in input_paths:
    try:
        frame = pd.read_csv(input_path, dtype=object)
    except pd.errors.EmptyDataError as exc:
        raise SystemExit(f'ERROR: Aggregate input is empty: {input_path}') from exc
    if frame.columns.empty:
        raise SystemExit(f'ERROR: Aggregate input has no header: {input_path}')
    if 'WGS_ID' not in frame.columns:
        raise SystemExit(f'ERROR: Aggregate input lacks required WGS_ID column: {input_path}')
    if frame['WGS_ID'].isna().any() or frame['WGS_ID'].astype(str).str.strip().eq('').any():
        raise SystemExit(f'ERROR: Aggregate input contains blank WGS_ID values: {input_path}')
    frames.append(frame)

pd.concat(frames, ignore_index=True, sort=False).to_csv(target, index=False)
PY

    # printf, not a heredoc: the Python block above starts at column 0, so the script keeps its indentation
    # and an indented END_VERSIONS would never close the heredoc (malformed versions.yml)
    printf '"%s":\n    python: %s\n    pandas: %s\n' "${task.process}" \
        "\$(python --version 2>&1 | sed 's/Python //g')" \
        "\$(python -c 'import pandas; print(pandas.__version__)')" > versions.yml
    """

    stub:
    """
    touch merged_sourmash_yacht.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: "stub_version"
        pandas: "stub_version"
    END_VERSIONS
    """
}
