#!/usr/bin/env python3
"""Count true positives, false positives and false negatives per GIAB stratum.

Usage: scripts/count_strata.py RESULTS_DIR STRATA_DIR > strata.tsv
  RESULTS_DIR  output directory of the pipeline; reads vcfeval/ and metrics_mqc.tsv
  STRATA_DIR   directory with the GIAB stratification BED files

A record belongs to a stratum if any base of its REF allele overlaps it, and to the
complement of the stratum otherwise. The two groups therefore always add up to the total,
and the script stops if they do not add up to the pipeline's own table.
"""
import gzip
import re
import sys
from bisect import bisect_left
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from summarize_vcfeval import CALL_STATUS, TRUTH_STATUS, ratio, variant_type  # noqa: E402

STRATA = {
    "all_difficult": "GRCh38_alldifficultregions.bed.gz",
    "tandem_repeat_homopolymer": "GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz",
    "low_mappability": "GRCh38_lowmappabilityall.bed.gz",
    "segmental_duplication": "GRCh38_segdups.bed.gz",
}
COLUMNS = ["sample", "depth", "seed", "caller", "set", "type", "stratum", "truth_total", "tp_truth", "fn",
           "tp_call", "fp", "precision", "recall", "f1"]


def read_bed(path):
    """Return {chrom: (starts, ends)} with overlapping and touching intervals merged."""
    intervals = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            chrom, start, end = line.split("\t")[:3]
            intervals.setdefault(chrom, []).append((int(start), int(end)))
    merged = {}
    for chrom, items in intervals.items():
        starts, ends = [], []
        for start, end in sorted(items):
            if ends and start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
        merged[chrom] = (starts, ends)
    return merged


def overlaps(bed, chrom, start, end):
    """Tell whether the half-open, zero-based interval overlaps the BED file."""
    starts, ends = bed.get(chrom, ((), ()))
    last = bisect_left(starts, end) - 1
    return last >= 0 and ends[last] > start


def count(path, key, statuses, beds):
    counts = Counter()
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alts, _, _, info = line.rstrip("\n").split("\t")[:8]
            status = next(i.partition("=")[2] for i in info.split(";") if i.startswith(key + "="))
            if status not in statuses:
                continue
            kind, result = variant_type(ref, alts), statuses[status]
            counts["all", kind, result] += 1
            start = int(pos) - 1
            for name, bed in beds.items():
                prefix = "" if overlaps(bed, chrom, start, start + len(ref)) else "not_"
                counts[prefix + name, kind, result] += 1
    return counts


def stratify(directory, beds):
    sample, caller, call_set = directory.name.rsplit(".", 2)
    depth, seed = re.fullmatch(r".+_(\d+)x_s(\d+)", sample).groups()
    truth = count(directory / "baseline.vcf.gz", "BASE", TRUTH_STATUS, beds)
    calls = count(directory / "calls.vcf.gz", "CALL", CALL_STATUS, beds)
    for stratum in ["all"] + [prefix + name for name in beds for prefix in ("", "not_")]:
        for kind in ("snp", "indel"):
            tp_truth, fn = truth[stratum, kind, "tp"], truth[stratum, kind, "fn"]
            tp_call, fp = calls[stratum, kind, "tp"], calls[stratum, kind, "fp"]
            precision, recall = ratio(tp_call, tp_call + fp), ratio(tp_truth, tp_truth + fn)
            f1 = None if None in (precision, recall) else ratio(2 * precision * recall, precision + recall) or 0.0
            yield [sample, depth, seed, caller, call_set, kind, stratum, tp_truth + fn, tp_truth, fn, tp_call, fp,
                   *("NA" if v is None else f"{v:.6f}" for v in (precision, recall, f1))]


def pipeline_table(path):
    rows = [line.rstrip("\n").split("\t") for line in open(path) if not line.startswith("#")]
    return {row[0]: row[4:] for row in rows[1:]}


def work(directory):
    return list(stratify(directory, BEDS))


def start_worker(beds):
    global BEDS
    BEDS = beds


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    results, strata = Path(sys.argv[1]), Path(sys.argv[2])
    beds = {name: read_bed(strata / file) for name, file in STRATA.items()}
    expected = pipeline_table(results / "metrics_mqc.tsv")
    directories = [d for d in (results / "vcfeval").iterdir() if d.is_dir()]
    directories.sort(key=lambda d: [int(p) if p.isdigit() else p for p in re.split(r"(\d+)", d.name)])
    print(*COLUMNS, sep="\t")
    checked = 0
    with Pool(4, start_worker, (beds,)) as pool:
        for rows in pool.imap(work, directories):
            for row in rows:
                if row[6] == "all":
                    name = ".".join((row[0], row[3], row[4], row[5]))
                    if [str(v) for v in row[7:]] != expected[name]:
                        sys.exit(f"{name}: counts differ from metrics_mqc.tsv")
                    checked += 1
                print(*row, sep="\t")
            total = {r[5]: r[7:12] for r in rows if r[6] == "all"}
            for name in STRATA:
                for kind in total:
                    parts = [r[7:12] for r in rows if r[5] == kind and r[6] in (name, "not_" + name)]
                    if [sum(p) for p in zip(*parts)] != total[kind]:
                        sys.exit(f"{rows[0][0]} {name} {kind}: the parts do not add up to the total")
    if checked != len(expected):
        sys.exit(f"Expected {len(expected)} rows from metrics_mqc.tsv, found {checked}")


if __name__ == "__main__":
    main()
