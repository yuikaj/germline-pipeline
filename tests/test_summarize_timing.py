"""Run with: python3 -m unittest discover -s tests"""
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).parents[1]
SCRIPT = ROOT / "scripts" / "summarize_timing.py"
sys.path.insert(0, str(ROOT / "scripts"))
from summarize_timing import gigabytes, seconds  # noqa: E402

COLUMNS = ["task_id", "process", "tag", "status", "attempt", "cpus", "start", "complete", "realtime", "%cpu", "peak_rss"]


def task(number, start, complete, realtime, **changes):
    row = {"task_id": number, "process": "BCFTOOLS_CALL", "tag": "HG002_5x_s1", "status": "COMPLETED",
           "attempt": 1, "cpus": 1, "start": f"2026-01-01 {start}.000", "complete": f"2026-01-01 {complete}.000",
           "realtime": realtime, "%cpu": "50.0%", "peak_rss": "512 MB"}
    return {**row, **changes}


class SummarizeTimingTest(unittest.TestCase):
    def run_script(self, tasks, load="time\tcpu_percent\n"):
        with tempfile.TemporaryDirectory() as tmp:
            with open(f"{tmp}/trace.tsv", "w", newline="") as handle:
                writer = csv.DictWriter(handle, COLUMNS, delimiter="\t")
                writer.writeheader()
                writer.writerows(tasks)
            Path(f"{tmp}/load.tsv").write_text(load)
            result = subprocess.run([sys.executable, SCRIPT, f"{tmp}/trace.tsv", f"{tmp}/out.tsv", f"{tmp}/load.tsv"],
                                    capture_output=True, text=True)
            if result.returncode:
                return result.stderr
            with open(f"{tmp}/out.tsv") as handle:
                return list(csv.DictReader(handle, delimiter="\t"))

    def test_units(self):
        self.assertEqual(seconds("1h 2m 3s"), 3723)
        self.assertEqual(seconds("14.4s"), 14.4)
        self.assertEqual(seconds("500ms"), 0.5)
        self.assertEqual(gigabytes("512 MB"), 0.5)
        with self.assertRaises(SystemExit):
            seconds("3 minutes")

    def test_table(self):
        tasks = [task(1, "10:00:00", "10:01:10", "1m"), task(2, "10:02:00", "10:04:10", "2m"),
                 task(3, "10:05:00", "10:09:10", "4m", peak_rss="1 GB")]
        load = "time\tcpu_percent\n2026-01-01 10:00:30\t150\n2026-01-01 10:01:30\t900\n"  # the second is between tasks
        row, = self.run_script(tasks, load)
        self.assertEqual(row, {"step": "BCFTOOLS_CALL", "depth": "5", "runs": "3", "cpus": "1",
                               "minutes_median": "2.00", "minutes_min": "1.00", "minutes_max": "4.00",
                               "cpu_minutes_median": "1.00", "peak_memory_gb": "1.00", "other_load_cores": "1.50"})

    def test_bad_runs_are_refused(self):
        first = task(1, "10:00:00", "10:01:10", "1m")
        self.assertIn("same time", self.run_script([first, task(2, "10:01:00", "10:02:00", "1m")]))
        self.assertIn("FAILED", self.run_script([task(1, "10:00:00", "10:01:10", "1m", status="FAILED")]))
        self.assertIn("attempt 2", self.run_script([task(1, "10:00:00", "10:01:10", "1m", attempt=2)]))


if __name__ == "__main__":
    unittest.main()
