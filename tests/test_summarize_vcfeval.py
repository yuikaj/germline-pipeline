"""Run with: python3 -m unittest discover -s tests"""
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / "bin" / "summarize_vcfeval.py"


def write_vcf(path, records):
    with gzip.open(path, "wt") as handle:
        handle.write("##fileformat=VCFv4.2\n")
        for ref, alt, info in records:
            handle.write(f"chr1\t1\t.\t{ref}\t{alt}\t50\t.\t{info}\tGT\t0/1\n")


def summarize(truth, calls):
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp) / "a.b.gatk.filtered"
        directory.mkdir()
        write_vcf(directory / "baseline.vcf.gz", truth)
        write_vcf(directory / "calls.vcf.gz", calls)
        result = subprocess.run([sys.executable, SCRIPT, directory], capture_output=True, text=True)
    lines = [line.split("\t") for line in result.stdout.splitlines() if not line.startswith("#")]
    return result, [dict(zip(lines[0], line)) for line in lines[1:]] if lines else []


class SummarizeTest(unittest.TestCase):
    def test_counts_and_ratios(self):
        truth = [("A", "G", "BASE=TP")] * 3 + [("A", "G", "BASE=FN"), ("A", "G", "BASE=FN_CA"), ("A", "G", "BASE=OUT")]
        calls = [("A", "G", "CALL=TP")] * 3 + [("A", "G", "DP=3;CALL=FP_CA"), ("A", "G", "CALL=IGN")]
        _, rows = summarize(truth, calls)
        snp = rows[0]
        self.assertEqual((snp["Sample"], snp["caller"], snp["set"]), ("a.b.gatk.filtered.snp", "gatk", "filtered"))
        self.assertEqual([snp[k] for k in ("truth_total", "tp_truth", "fn", "tp_call", "fp")], ["5", "3", "2", "3", "1"])
        self.assertEqual([snp[k] for k in ("precision", "recall", "f1")], ["0.750000", "0.600000", "0.666667"])

    def test_variant_types(self):
        truth = [("A", "G", "BASE=TP"), ("A", "G,*", "BASE=TP"), ("A", "AT", "BASE=TP"),
                 ("AT", "A", "BASE=TP"), ("A", "G,AT", "BASE=TP"), ("AT", "GC", "BASE=TP")]
        _, rows = summarize(truth, [])
        self.assertEqual({row["type"]: row["truth_total"] for row in rows}, {"snp": "2", "indel": "3", "mnp": "1"})

    def test_no_calls(self):
        _, rows = summarize([("A", "G", "BASE=FN")], [])
        self.assertEqual([rows[0][k] for k in ("precision", "recall", "f1")], ["NA", "0.000000", "NA"])
        self.assertEqual([rows[1][k] for k in ("precision", "recall", "f1")], ["NA", "NA", "NA"])

    def test_unknown_or_missing_status_is_an_error(self):
        for info in ("BASE=NEW", "DP=1"):
            result, _ = summarize([("A", "G", info)], [])
            self.assertNotEqual(result.returncode, 0)


if __name__ == "__main__":
    unittest.main()
