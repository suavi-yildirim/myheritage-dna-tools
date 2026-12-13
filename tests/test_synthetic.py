"""Smoke tests on synthetic data. Run: python3 -m unittest discover tests"""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from mhdna import panel, roh, summary  # noqa: E402


def make(sex, seed):
    d = tempfile.mkdtemp()
    p = Path(d) / f"syn_{sex}.csv"
    subprocess.run([sys.executable, "-m", "mhdna.synthetic", str(p), "--sex", sex, "--seed", str(seed)],
                   cwd=ROOT, check=True, capture_output=True)
    return str(p)


class SyntheticTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.male = make("male", 1)
        cls.female = make("female", 2)

    def test_sex(self):
        self.assertEqual(summary.summarize(self.male)["genetic_sex"]["call"], "male")
        self.assertEqual(summary.summarize(self.female)["genetic_sex"]["call"], "female")

    def test_roh_finds_planted_segment(self):
        long = [s for s in roh.find_segments(self.male) if s[3] >= 4000]
        self.assertEqual(len(long), 1)
        self.assertEqual(long[0][0], 5)

    def test_panel_no_mismatch(self):
        res = panel.evaluate(self.male)
        self.assertTrue(res)
        self.assertTrue(all(r["status"] == "ok" for r in res))


if __name__ == "__main__":
    unittest.main()
