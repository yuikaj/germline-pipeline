#!/usr/bin/env python3
"""Draw false positives and false negatives at random for inspection by eye.

Usage: scripts/sample_errors.py RESULTS_DIR [SAMPLE] > errors.tsv
  RESULTS_DIR  output directory of the pipeline
  SAMPLE       read set (default: HG002_30x_s1)

Ten of each are drawn per caller from the filtered comparison, with a fixed random seed.
SNPs and indels are drawn together, in the proportion in which they occur.
"""
import gzip
import random
import sys
from pathlib import Path

NUMBER = 10
RANDOM_SEED = 1
FILES = {"FN": ("baseline.vcf.gz", "BASE", {"FN", "FN_CA"}), "FP": ("calls.vcf.gz", "CALL", {"FP", "FP_CA"})}


def errors(path, key, wanted):
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, _, info, _, sample = line.rstrip("\n").split("\t")
            status = next(i.partition("=")[2] for i in info.split(";") if i.startswith(key + "="))
            if status in wanted:
                yield chrom, int(pos), ref, alt, sample.split(":")[0], status


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    sample = sys.argv[2] if len(sys.argv) == 3 else "HG002_30x_s1"
    print("caller", "error", "chrom", "pos", "ref", "alt", "genotype", "status", sep="\t")
    for caller in ("gatk", "bcftools"):
        directory = Path(sys.argv[1]) / "vcfeval" / f"{sample}.{caller}.filtered"
        for error, (file, key, wanted) in FILES.items():
            records = list(errors(directory / file, key, wanted))
            for record in sorted(random.Random(RANDOM_SEED).sample(records, NUMBER)):
                print(caller, error, *record, sep="\t")


if __name__ == "__main__":
    main()
