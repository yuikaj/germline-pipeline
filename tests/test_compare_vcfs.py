import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from compare_vcfs import compare, records  # noqa: E402

LINE = "chr20\t{pos}\t.\tA\tG\t{qual}\tPASS\tDP=30;DB\tGT:GQ\t{gt}:99\n"


class CompareVcfs(unittest.TestCase):
    def read(self, *lines, header="##run=1\n"):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "x.vcf.gz"
            with gzip.open(path, "wt") as handle:
                handle.write(header + "".join(lines))
            return records(path)

    def test_headers_are_ignored(self):
        line = LINE.format(pos=1, qual=50, gt="0/1")
        self.assertEqual(compare(self.read(line), self.read(line, header="##run=2\n")), [])

    def test_every_difference_is_listed(self):
        a = self.read(LINE.format(pos=1, qual=50, gt="0/1"), LINE.format(pos=2, qual=50, gt="0/1"))
        b = self.read(LINE.format(pos=1, qual=51, gt="1/1"), LINE.format(pos=3, qual=50, gt="0/1"))
        found = [(key[1], field, left, right) for key, field, left, right in compare(a, b)]
        self.assertEqual(found, [
            (1, "FORMAT/GT", "0/1", "1/1"),
            (1, "QUAL", "50", "51"),
            (2, "record", "present", "absent"),
            (3, "record", "absent", "present"),
        ])


if __name__ == "__main__":
    unittest.main()
