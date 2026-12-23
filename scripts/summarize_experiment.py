#!/usr/bin/env python3
"""Summarize the output of count_strata.py by the rules of docs/preregistration.md.

Usage: scripts/summarize_experiment.py strata.tsv OUT_PREFIX
Writes:
  OUT_PREFIX.accuracy.tsv    mean, minimum and maximum over seeds, whole benchmark region
  OUT_PREFIX.difference.tsv  GATK minus bcftools F1 within each read set, and the verdict per depth
  OUT_PREFIX.loss.tsv        recall at 50x minus recall at each depth, per stratum
"""
import csv
import sys
from collections import defaultdict
from statistics import mean

NAMED = ["all_difficult", "tandem_repeat_homopolymer", "low_mappability", "segmental_duplication"]


def number(text):
    return None if text == "NA" else float(text)


def fmt(value):
    return f"{value:.6f}"


def write(path, header, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def verdict(differences):
    """Better only if the sign is the same for every seed, both with and without filters."""
    if all(d > 0 for d in differences):
        return "gatk"
    if all(d < 0 for d in differences):
        return "bcftools"
    return "unclear"


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    with open(sys.argv[1]) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    prefix = sys.argv[2]
    depths = sorted({int(r["depth"]) for r in rows})
    seeds = sorted({int(r["seed"]) for r in rows})
    values = {(r["caller"], r["set"], r["type"], r["stratum"], int(r["depth"]), int(r["seed"])): r for r in rows}
    strata = list(dict.fromkeys(r["stratum"] for r in rows))
    groups = [(c, s, t) for t in ("snp", "indel") for s in ("filtered", "unfiltered") for c in ("gatk", "bcftools")]

    accuracy, loss = [], []
    for caller, call_set, kind in groups:
        for depth in depths:
            cells = []
            for metric in ("precision", "recall", "f1"):
                seen = [number(values[caller, call_set, kind, "all", depth, s][metric]) for s in seeds]
                cells += [fmt(mean(seen)), fmt(min(seen)), fmt(max(seen))]
            accuracy.append([kind, call_set, caller, depth, len(seeds), *cells])
        for depth in depths:
            mean_loss = {}
            for stratum in strata:
                key = (caller, call_set, kind, stratum)
                mean_loss[stratum] = mean(number(values[(*key, max(depths), s)]["recall"])
                                          - number(values[(*key, depth, s)]["recall"]) for s in seeds)
            first = max(NAMED, key=mean_loss.get) if depth != max(depths) else ""
            for stratum in strata:
                recalls = [number(values[caller, call_set, kind, stratum, depth, s]["recall"]) for s in seeds]
                total = values[caller, call_set, kind, stratum, depth, seeds[0]]["truth_total"]
                loss.append([kind, call_set, caller, depth, stratum, total, fmt(mean(recalls)),
                             fmt(mean_loss[stratum]), "yes" if stratum == first else ""])
    write(f"{prefix}.accuracy.tsv", ["type", "set", "caller", "depth", "seeds"]
          + [f"{m}_{s}" for m in ("precision", "recall", "f1") for s in ("mean", "min", "max")], accuracy)
    write(f"{prefix}.loss.tsv", ["type", "set", "caller", "depth", "stratum", "truth_total", "recall_mean",
                                 "recall_loss_from_deepest", "largest_loss"], loss)

    difference = []
    for kind in ("snp", "indel"):
        for depth in depths:
            found = defaultdict(list)
            for call_set in ("filtered", "unfiltered"):
                for s in seeds:
                    gatk, bcftools = (number(values[c, call_set, kind, "all", depth, s]["f1"])
                                      for c in ("gatk", "bcftools"))
                    found[call_set].append(gatk - bcftools)
            both = found["filtered"] + found["unfiltered"]
            difference.append([kind, depth, *(fmt(f(found[c])) for c in ("filtered", "unfiltered")
                                              for f in (mean, min, max)), verdict(both)])
    write(f"{prefix}.difference.tsv", ["type", "depth"]
          + [f"{c}_{s}" for c in ("filtered", "unfiltered") for s in ("mean", "min", "max")] + ["better"], difference)


if __name__ == "__main__":
    main()
