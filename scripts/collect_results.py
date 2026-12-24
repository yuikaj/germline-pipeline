#!/usr/bin/env python3
"""Copy the small tables behind the report from the run directories to docs/results.

Usage: scripts/collect_results.py EXPERIMENT_DIR TIMING_DIR OTHER_LOAD.tsv OUT_DIR
  EXPERIMENT_DIR  finished run of run_experiment.sh, with the output of count_strata.py
                  (strata_*.tsv) and run_happy.sh
  TIMING_DIR      finished run of run_timing.sh
  OTHER_LOAD.tsv  CPU use of other programs during the timing run: time, percent, name

scripts/build_report.py makes every table, figure and number of the report from OUT_DIR.
"""
import csv
import gzip
import re
import shutil
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from summarize_vcfeval import CALL_STATUS, variant_type  # noqa: E402

STRATA = {
    "strata_v5.0q.tsv": "strata.v5.0q.tsv",
    "strata_v4.2.1.tsv": "strata.v4.2.1.tsv",
    "strata_results.ref_overlap.tsv": "strata.v5.0q.ref_overlap.tsv",
    "strata_results_v4.2.1.ref_overlap.tsv": "strata.v4.2.1.ref_overlap.tsv",
}
CURVE_DEPTHS = (10, 30)
CURVE_STEP = 0.004


def write(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def sample_key(name):
    depth, seed = re.search(r"_(\d+)x_s(\d+)$", name).groups()
    return int(depth), int(seed)


def depths(run):
    """Mean depth of chr20 per read set, as measured by mosdepth."""
    for path in (run / "results/depth").glob("*.mosdepth.summary.txt"):
        sample = path.name.split(".")[0]
        with open(path) as handle:
            mean, = [r["mean"] for r in csv.DictReader(handle, delimiter="\t") if r["chrom"] == "chr20"]
        yield [*sample_key(sample), mean]


def curve(run, caller, kind, depth):
    """Precision and recall of seed 1 at decreasing QUAL, thinned to steps of CURVE_STEP."""
    directory = run / f"results/vcfeval/HG002_{depth}x_s1.{caller}.unfiltered"
    with gzip.open(directory / {"snp": "snp_roc.tsv.gz", "indel": "non_snp_roc.tsv.gz"}[kind], "rt") as handle:
        points = [line.split("\t") for line in handle if not line.startswith("#")]
    last = None
    for i, point in enumerate(points):
        qual, precision, recall = float(point[0]), float(point[5]), float(point[6])
        moved = last is None or abs(precision - last[0]) + abs(recall - last[1]) >= CURVE_STEP
        if moved or i == len(points) - 1:
            last = precision, recall
            yield [kind, depth, caller, f"{qual:.3f}", f"{precision:.4f}", f"{recall:.4f}"]


def count_rules(directory):
    """Count the true and false calls that each filter rule removes."""
    sample, caller, _ = directory.name.rsplit(".", 2)
    depth, _seed = sample_key(sample)
    counts = Counter()
    with gzip.open(directory / "calls.vcf.gz", "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            status = CALL_STATUS.get(re.search(r"CALL=(\w+)", fields[7])[1])
            if status and fields[6] not in ("PASS", "."):
                for rule in fields[6].split(";") + ["any"]:
                    counts[caller, variant_type(fields[3], fields[4]), depth, rule, status] += 1
    return counts


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    run, timing, load, out = map(Path, sys.argv[1:])
    out.mkdir(parents=True, exist_ok=True)
    for source, target in STRATA.items():
        shutil.copyfile(run / source, out / target)

    write(out / "depth.tsv", ["target_depth", "seed", "mean_depth"], sorted(depths(run)))
    write(out / "precision_recall.tsv", ["type", "depth", "caller", "min_qual", "precision", "recall"],
          [row for kind in ("snp", "indel") for depth in CURVE_DEPTHS for caller in ("gatk", "bcftools")
           for row in curve(run, caller, kind, depth)])

    directories = sorted((run / "results/vcfeval").glob("*.unfiltered"))
    seeds = len({sample_key(d.name.split(".")[0])[1] for d in directories})
    with Pool(4) as pool:
        counts = sum(pool.imap(count_rules, directories), Counter())
    write(out / "filter_rules.tsv", ["caller", "type", "depth", "rule", "true_calls_removed", "false_calls_removed"],
          [[*key, *(f"{counts[(*key, status)] / seeds:.1f}" for status in ("tp", "fp"))]
           for key in sorted({k[:4] for k in counts})])

    happy = []
    for caller in ("gatk", "bcftools"):
        with open(run / f"happy/{caller}.summary.csv") as handle:
            for row in csv.DictReader(handle):
                happy.append([caller, row["Type"].lower(), {"PASS": "filtered", "ALL": "unfiltered"}[row["Filter"]],
                              row["TRUTH.TOTAL"], row["TRUTH.TP"], row["QUERY.FP"],
                              *(f"{float(row[f'METRIC.{m}']):.6f}" for m in ("Precision", "Recall", "F1_Score"))])
    write(out / "happy_30x_s1.tsv", ["caller", "type", "set", "truth_total", "tp_truth", "fp",
                                     "precision", "recall", "f1"], happy)

    shutil.copyfile(timing / "results/pipeline_info/trace.tsv", out / "timing_trace.tsv")
    total = defaultdict(float)
    with open(load) as handle:
        for time, percent, _name in csv.reader(handle, delimiter="\t"):
            total[time] += float(percent)
    write(out / "timing_other_load.tsv", ["time", "cpu_percent"], [[t, f"{total[t]:.1f}"] for t in sorted(total)])


if __name__ == "__main__":
    main()
