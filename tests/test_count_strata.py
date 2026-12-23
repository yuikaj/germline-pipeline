"""Run with: python3 -m unittest discover -s tests"""
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from count_strata import COLUMNS, STRATA, overlaps, read_bed  # noqa: E402

TOTAL = ["2", "1", "1", "1", "1", "0.500000", "0.500000", "0.500000"]


def write_gzip(path, text):
    with gzip.open(path, "wt") as handle:
        handle.write(text)


def record(pos, ref, alt, info):
    return f"chr20\t{pos}\t.\t{ref}\t{alt}\t50\t.\t{info}\tGT\t0/1\n"


class OverlapTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        path = Path(self.tmp.name) / "a.bed.gz"
        # Not sorted, one interval inside another, and two that touch.
        write_gzip(path, "chr20\t50\t60\nchr20\t10\t20\nchr20\t12\t15\nchr20\t20\t30\nchr1\t0\t5\n")
        self.bed = read_bed(path)

    def test_intervals_are_merged(self):
        self.assertEqual(self.bed["chr20"], ([10, 50], [30, 60]))

    def test_borders(self):
        cases = {(9, 10): False, (10, 11): True, (29, 30): True, (30, 31): False, (30, 50): False,
                 (30, 51): True, (0, 100): True, (60, 61): False}
        for (start, end), expected in cases.items():
            self.assertEqual(overlaps(self.bed, "chr20", start, end), expected, (start, end))
        self.assertFalse(overlaps(self.bed, "chr2", 0, 100))


class ScriptTest(unittest.TestCase):
    def run_script(self, table_row):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            directory = tmp / "results" / "vcfeval" / "HG002_5x_s1.gatk.filtered"
            directory.mkdir(parents=True)
            # The deletion at 9 reaches the stratum that starts at base 11 (one-based). The SNP at 40 does not.
            write_gzip(directory / "baseline.vcf.gz",
                       "#CHROM\n" + record(5, "A", "G", "BASE=OUT") + record(9, "ACG", "A", "BASE=TP")
                       + record(40, "A", "G", "BASE=TP") + record(41, "A", "G", "BASE=FN_CA"))
            write_gzip(directory / "calls.vcf.gz",
                       "#CHROM\n" + record(9, "ACG", "A", "DP=3;CALL=TP") + record(40, "A", "G", "CALL=TP")
                       + record(12, "A", "G", "CALL=FP"))
            name = "HG002_5x_s1.gatk.filtered"
            header = "\t".join(["Sample", "caller", "set", "type", *COLUMNS[7:]])
            (tmp / "results" / "metrics_mqc.tsv").write_text(
                "# comment\n" + header + "\n"
                + "\t".join([f"{name}.snp", "gatk", "filtered", "snp", *table_row]) + "\n"
                + "\t".join([f"{name}.indel", "gatk", "filtered", "indel", "1", "1", "0", "1", "0"]
                            + ["1.000000"] * 3) + "\n")
            for file in STRATA.values():
                write_gzip(tmp / file, "chr20\t10\t20\n")
            result = subprocess.run([sys.executable, ROOT / "scripts" / "count_strata.py", tmp / "results", tmp],
                                    capture_output=True, text=True)
        rows = [dict(zip(COLUMNS, line.split("\t"))) for line in result.stdout.splitlines()[1:]]
        return result, {(r["stratum"], r["type"]): r for r in rows}

    def test_counts_per_stratum(self):
        result, rows = self.run_script(TOTAL)
        self.assertEqual(result.returncode, 0, result.stderr)
        counts = {key: [rows[key][c] for c in ("truth_total", "tp_truth", "fn", "tp_call", "fp")] for key in rows}
        self.assertEqual(counts["low_mappability", "snp"], ["0", "0", "0", "0", "1"])
        self.assertEqual(counts["not_low_mappability", "snp"], ["2", "1", "1", "1", "0"])
        self.assertEqual(counts["low_mappability", "indel"], ["1", "1", "0", "1", "0"])
        self.assertEqual(rows["low_mappability", "snp"]["recall"], "NA")
        self.assertEqual((rows["all", "snp"]["depth"], rows["all", "snp"]["seed"]), ("5", "1"))

    def test_disagreement_with_pipeline_table_stops(self):
        result, _ = self.run_script(["3", *TOTAL[1:]])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("differ from metrics_mqc.tsv", result.stderr)


if __name__ == "__main__":
    unittest.main()
