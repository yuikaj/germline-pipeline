"""Run with: python3 -m unittest discover -s tests"""
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from summarize_experiment import verdict  # noqa: E402

COLUMNS = ["sample", "depth", "seed", "caller", "set", "type", "stratum", "truth_total", "precision", "recall", "f1"]
STRATA = ["all", "all_difficult", "tandem_repeat_homopolymer", "low_mappability", "segmental_duplication"]


class SummarizeExperimentTest(unittest.TestCase):
    def test_verdict_needs_every_seed(self):
        self.assertEqual(verdict([0.1, 0.2]), "gatk")
        self.assertEqual(verdict([-0.1, -0.2]), "bcftools")
        self.assertEqual(verdict([0.1, -0.2]), "unclear")
        self.assertEqual(verdict([0.1, 0.0]), "unclear")

    def test_tables(self):
        recall = {5: {"low_mappability": 0.2, "tandem_repeat_homopolymer": 0.4}, 50: {}}
        with tempfile.TemporaryDirectory() as tmp:
            with open(f"{tmp}/in.tsv", "w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(COLUMNS)
                for depth in (5, 50):
                    for seed in (1, 2):
                        for caller in ("gatk", "bcftools"):
                            for call_set in ("filtered", "unfiltered"):
                                for kind in ("snp", "indel"):
                                    # bcftools wins at 50x only without filters, so 50x is unclear.
                                    f1 = 0.8 + 0.01 * seed
                                    if caller == "gatk":
                                        f1 += -0.1 if (depth, call_set) == (50, "unfiltered") else 0.1
                                    for stratum in STRATA:
                                        value = recall[depth].get(stratum, 0.7 if depth == 5 else 0.9)
                                        writer.writerow(["x", depth, seed, caller, call_set, kind, stratum, 10,
                                                         0.5, value, f1])
            subprocess.run([sys.executable, ROOT / "scripts" / "summarize_experiment.py", f"{tmp}/in.tsv", f"{tmp}/o"],
                           check=True)
            table = {}
            for name in ("accuracy", "difference", "loss"):
                with open(f"{tmp}/o.{name}.tsv") as handle:
                    table[name] = list(csv.DictReader(handle, delimiter="\t"))
        first = table["accuracy"][0]
        self.assertEqual([first[k] for k in ("f1_mean", "f1_min", "f1_max")], ["0.915000", "0.910000", "0.920000"])
        self.assertEqual({(r["depth"], r["better"]) for r in table["difference"]}, {("5", "gatk"), ("50", "unclear")})
        largest = {(r["depth"], r["stratum"], r["recall_loss_from_deepest"]) for r in table["loss"] if r["largest_loss"]}
        self.assertEqual(largest, {("5", "low_mappability", "0.700000")})


if __name__ == "__main__":
    unittest.main()
