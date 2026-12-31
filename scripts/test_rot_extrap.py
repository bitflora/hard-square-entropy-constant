"""Check the extrapolation table with the archived runs and exact ties."""

from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


def table(rot, axis):
    output = subprocess.check_output(
        [sys.executable, "-I", "scripts/rot_extrap.py", rot, axis], cwd=ROOT, text=True
    )
    return [line.split() for line in output.splitlines()[1:]]


class ExtrapolationTest(unittest.TestCase):
    def test_last_axis_estimate_exceeds_the_finite_reference(self):
        rows = table("runs/rot_l12.csv", "runs/l12.csv")
        self.assertEqual([r[0] for r in rows], ["4980", "5980", "7170", "8300", "10000"])
        self.assertEqual(rows[0][1:], ["-157.53", "-160.90", "+", "0.49979"])
        self.assertEqual(rows[-2][1:], ["-174.57", "-175.26", "-", "0.60351"])
        self.assertEqual(rows[-1][1:], ["n/a", "-175.26", "-", "n/a"])

    def test_exact_ties_and_a_later_row(self):
        ref = (ROOT / "KAPPA.txt").read_text().strip()
        with tempfile.TemporaryDirectory() as folder:
            axis, rot = (Path(folder) / name for name in ("axis.csv", "rot.csv"))
            axis.write_text(f"n,kappa\n1,{ref}\n2,0\n3,{ref}\n")
            rot.write_text(f"n,kappa\n1,{ref}\n2,0\n3,0\n")
            rows = table(rot, axis)
        self.assertEqual(rows[0], ["1", "n/a", "-inf", "0", "n/a"])
        self.assertEqual(rows[1], ["2", "0.18", "0.18", "+", "0.00000"])
        self.assertEqual(rows[2], ["3", "n/a", "0.48", "+", "n/a"])


if __name__ == "__main__":
    unittest.main()
