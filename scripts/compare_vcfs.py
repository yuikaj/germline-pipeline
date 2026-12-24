#!/usr/bin/env python3
"""Compare two single-sample VCF files record by record, in every column.

Usage: compare_vcfs.py A.vcf.gz B.vcf.gz
Header lines are ignored because they hold run times and paths. Prints the number of
records, how many differ and in which fields, and each difference. Exits with 1 when
any record differs.
"""
import gzip
import sys
from collections import Counter

COLUMNS = ["ID", "QUAL", "FILTER"]


def records(path):
    """(chrom, pos, ref, alt) -> {field: value}, with INFO and FORMAT split into their parts"""
    out = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            key = (f[0], int(f[1]), f[3], f[4])
            if key in out:
                raise SystemExit(f"{path}: two records for {key}")
            fields = dict(zip(COLUMNS, [f[2], f[5], f[6]]))
            for item in f[7].split(";"):
                name, _, value = item.partition("=")
                fields[f"INFO/{name}"] = value
            for name, value in zip(f[8].split(":"), f[9].split(":")):
                fields[f"FORMAT/{name}"] = value
            out[key] = fields
    return out


def compare(a, b):
    """List of (key, field, value in a, value in b). A missing record has the field 'record'."""
    differences = []
    for key in sorted(a.keys() | b.keys()):
        if key not in a or key not in b:
            differences.append((key, "record", "present" if key in a else "absent",
                                "present" if key in b else "absent"))
            continue
        for field in sorted(a[key].keys() | b[key].keys()):
            left, right = a[key].get(field, "absent"), b[key].get(field, "absent")
            if left != right:
                differences.append((key, field, left, right))
    return differences


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    a, b = (records(path) for path in sys.argv[1:])
    differences = compare(a, b)
    print(f"records\t{len(a)}\t{len(b)}")
    print(f"records that differ\t{len({key for key, *_ in differences})}")
    for field, count in sorted(Counter(field for _, field, *_ in differences).items()):
        print(f"differs in {field}\t{count}")
    for key, field, left, right in differences:
        print(*key, field, left, right, sep="\t")
    raise SystemExit(1 if differences else 0)


if __name__ == "__main__":
    main()
