import re
import unittest
from pathlib import Path

BAKTA = Path(__file__).resolve().parents[4] / "modules" / "nf-core" / "bakta"


class BaktaVersionTest(unittest.TestCase):
    """The database download must use the Bakta version that annotates.

    bakta_db runs the amrfinder_update of its own container; an AMRFinderPlus database made by an older release is
    rejected by the newer amrfinder of the annotation container, and every bin fails.
    """

    def test_download_and_annotation_use_the_same_bakta(self):
        for name, pattern in (("main.nf", r"bakta:([\w.-]+)"), ("environment.yml", r"bakta=([\w.]+)")):
            download, annotation = (set(re.findall(pattern, (BAKTA / module / name).read_text())) for module in ("baktadbdownload", "bakta"))
            self.assertEqual(len(annotation), 1, name)
            self.assertEqual(download, annotation, name)


if __name__ == "__main__":
    unittest.main()
