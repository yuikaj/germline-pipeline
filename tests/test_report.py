"""Check the report against docs/results. Run with: python3 -m unittest discover -s tests"""
import re
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import build_report  # noqa: E402

DEPTHS = [5, 10, 15, 20, 30, 50]
BOTH = ("v5.0q", "v4.2.1")
SETS = ("filtered", "unfiltered")
CALLERS = ("gatk", "bcftools")


class FilesTest(unittest.TestCase):
    def test_committed_files_are_up_to_date(self):
        for name, text in build_report.build().items():
            with self.subTest(name):
                self.assertTrue((ROOT / name).read_text() == text, "run scripts/build_report.py")

    def test_links_and_figures(self):
        for name in ("README.md", "docs/FINDINGS.md", "docs/aws.md"):
            for target in re.findall(r"\]\(([^)#\s]+)", (ROOT / name).read_text()):
                if not target.startswith("http"):
                    self.assertTrue((ROOT / name).parent.joinpath(target).exists(), f"{name}: {target}")
        for figure in (ROOT / "docs/figures").glob("*.svg"):
            ET.parse(figure)


class StatementsTest(unittest.TestCase):
    """Statements that the text makes in words. The numbers in the text are computed."""

    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as tmp:
            cls.report = build_report.Report(build_report.summarize(Path(tmp)))

    def winners(self, truth, kind):
        return {d for d in DEPTHS if self.report.better(truth, kind, d) == "gatk"}

    def test_better_caller(self):
        for truth in BOTH:
            self.assertEqual(self.winners(truth, "indel"), {10, 15, 20, 30, 50})
        self.assertEqual(self.winners("v5.0q", "snp"), {10, 15, 30, 50})
        self.assertEqual(self.winners("v4.2.1", "snp"), set())
        self.assertNotIn("bcftools", {self.report.better(t, k, d) for t in BOTH for k in ("snp", "indel") for d in DEPTHS})

    def test_direction_of_the_differences(self):
        difference = self.report.difference
        for truth in BOTH:
            for kind in ("snp", "indel"):
                self.assertGreater(difference(truth, kind, 5, "filtered", "min"), 0)
                self.assertLess(difference(truth, kind, 5, "unfiltered", "max"), 0)
        for depth in (15, 20, 30, 50):
            self.assertLess(difference("v4.2.1", "snp", depth, "filtered", "max"), 0)
            self.assertGreater(difference("v4.2.1", "snp", depth, "unfiltered", "min"), 0)

    def test_regions(self):
        for truth in BOTH:
            for caller in CALLERS:
                self.assertLess(self.report.loss(truth, "indel", "filtered", caller, 20, "not_all_difficult"), 0.01)
        first = {(t, k, s, c): self.report.first_region(t, k, s, c)
                 for t in BOTH for k in ("snp", "indel") for s in SETS for c in CALLERS}
        for (truth, kind, _, caller), region in first.items():
            if truth == "v5.0q":
                expected = "low_mappability" if (kind, caller) == ("indel", "bcftools") else "tandem_repeat_homopolymer"
                self.assertEqual(region, expected)
        self.assertEqual([r for (t, *_), r in first.items() if t == "v4.2.1"].count("low_mappability"), 6)

    def test_overlap_analysis(self):
        self.assertEqual(self.report.region_changes, 1)
        self.assertEqual([self.report.first_region(t, "indel", "filtered", "bcftools") for t in ("v5.0q", "v5.0q.ref_overlap")],
                         ["low_mappability", "tandem_repeat_homopolymer"])

    def test_filters(self):
        for depth in DEPTHS:
            removed = self.report.removed("gatk", "snp", depth)
            self.assertGreater(removed, self.report.removed("gatk", "snp", depth, what="false"))
            self.assertGreater(self.report.accuracy("v5.0q", "snp", "unfiltered", "gatk", depth),
                               self.report.accuracy("v5.0q", "snp", "filtered", "gatk", depth))
            if depth <= 30:
                self.assertGreater(self.report.removed("gatk", "snp", depth, "SOR3"), removed / 2)
        self.assertGreater(self.report.removed("bcftools", "snp", 5, "QUAL20"), self.report.removed("bcftools", "snp", 5) / 2)


if __name__ == "__main__":
    unittest.main()
