#!/usr/bin/env python3
"""Turn rtg vcfeval output directories into one table of metrics.

Each directory is named <sample>.<caller>.<unfiltered|filtered> and was written with --output-mode annotate.
Records are counted from the annotated VCF files. The per-type ROC files are not used
for this: they rescale the number of truth variants to the caller's representation, so
the denominator of recall would differ between callers.
"""
import gzip
import sys
from collections import Counter
from pathlib import Path

HEADER = """\
# id: 'vcfeval'
# section_name: 'Comparison with the truth set'
# description: 'Calls inside the benchmark regions, compared by rtg vcfeval.'
# plot_type: 'table'"""
COLUMNS = ["Sample", "caller", "set", "type", "truth_total", "tp_truth", "fn", "tp_call", "fp",
           "precision", "recall", "f1"]
# A right allele with a wrong genotype (_CA) is an error.
TRUTH_STATUS = {"TP": "tp", "FN": "fn", "FN_CA": "fn"}
CALL_STATUS = {"TP": "tp", "FP": "fp", "FP_CA": "fp"}
NOT_EVALUATED = {"IGN", "OUT", "HARD"}


def variant_type(ref, alts):
    lengths = {len(alt) for alt in alts.split(",") if alt != "*"}
    if lengths - {len(ref)}:
        return "indel"
    return "snp" if len(ref) == 1 else "mnp"


def count_records(path, key, statuses):
    counts = Counter()
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            info = dict(item.partition("=")[::2] for item in fields[7].split(";"))
            if key not in info:
                raise ValueError(f"{path}: {fields[0]}:{fields[1]} has no {key} status")
            status = info[key]
            if status in statuses:
                counts[variant_type(fields[3], fields[4]), statuses[status]] += 1
            elif status not in NOT_EVALUATED:
                raise ValueError(f"{path}: unknown {key} status {status}")
    return counts


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def summarize(directory):
    sample, caller, call_set = directory.name.rsplit(".", 2)
    truth = count_records(directory / "baseline.vcf.gz", "BASE", TRUTH_STATUS)
    calls = count_records(directory / "calls.vcf.gz", "CALL", CALL_STATUS)
    found = {kind for kind, _ in [*truth, *calls]}
    for kind in ["snp", "indel"] + (["mnp"] if "mnp" in found else []):
        tp_truth, fn = truth[kind, "tp"], truth[kind, "fn"]
        tp_call, fp = calls[kind, "tp"], calls[kind, "fp"]
        precision = ratio(tp_call, tp_call + fp)
        recall = ratio(tp_truth, tp_truth + fn)
        f1 = None
        if precision is not None and recall is not None:
            f1 = ratio(2 * precision * recall, precision + recall) or 0.0
        yield [f"{sample}.{caller}.{call_set}.{kind}", caller, call_set, kind, tp_truth + fn, tp_truth, fn, tp_call, fp,
               *("NA" if v is None else f"{v:.6f}" for v in (precision, recall, f1))]


def main():
    print(HEADER)
    print(*COLUMNS, sep="\t")
    for directory in sorted(map(Path, sys.argv[1:])):
        for row in summarize(directory):
            print(*row, sep="\t")


if __name__ == "__main__":
    main()
