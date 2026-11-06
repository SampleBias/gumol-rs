import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from summarize_trajectory import summarize


REPORT = """# gumol analysis
# step time_ps distance bond
0 0.00000000 1.00000000 1.00000000
10 1.00000000 3.00000000 0.00000000
20 2.00000000 5.00000000 1.00000000
30 3.00000000 7.00000000 1.00000000
# hbond_occupancy bond 0 1 2 3 4 0.75000000
# blocks
# block start_ps end_ps samples distance bond
0 0 4 4 4 0.75
# gumol analysis end
"""


class TrajectorySummaryTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.report = Path(self.temp.name) / "report.dat"
        self.report.write_text(REPORT)

    def test_windowed_summary_and_cli(self):
        result = summarize(self.report, 0, 2, 3)
        self.assertEqual(result["samples"], 4)
        self.assertEqual(result["terminal_samples"], 2)
        self.assertEqual(result["metrics"]["distance"], {
            "mean": 4.0, "terminal_mean": 6.0,
            "slope_per_ps": 2.0, "sample_variance": 20 / 3,
        })
        self.assertEqual(result["metrics"]["bond"]["mean"], 0.75)
        command = [sys.executable, str(Path(__file__).with_name("summarize_trajectory.py")),
                   str(self.report), "--start-ps", "0", "--terminal-start-ps", "2", "--end-ps", "3"]
        cli = subprocess.run(command, capture_output=True, text=True, check=True)
        self.assertEqual(json.loads(cli.stdout), result)

    def test_rejects_missing_samples_and_incomplete_or_nonfinite_reports(self):
        for report in [
            REPORT.replace("10 1.00000000 3.00000000 0.00000000\n", ""),
            REPORT.replace("# blocks", "# incomplete"),
            REPORT.split("# blocks")[0] + "# blocks\n",
            REPORT.replace("# gumol analysis end\n", ""),
            REPORT + "unexpected trailing content\n",
            REPORT.replace("# gumol analysis end\n", "# gumol analysis end\n# gumol analysis end\n"),
            REPORT.replace("3.00000000 0.00000000", "nan 0.00000000"),
            REPORT.replace("# step time_ps distance bond", "# step time_ps bond bond"),
        ]:
            self.report.write_text(report)
            with self.assertRaises(ValueError):
                summarize(self.report, 0, 2, 3)

    def test_rejects_invalid_or_uncovered_windows(self):
        for window in [(0, 0, 3), (0, 2, 4), (1, 2.5, 3), (0, float("nan"), 3)]:
            with self.assertRaises(ValueError):
                summarize(self.report, *window)


if __name__ == "__main__":
    unittest.main()
