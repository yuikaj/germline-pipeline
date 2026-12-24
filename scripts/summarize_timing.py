#!/usr/bin/env python3
"""Summarize the Nextflow trace written by run_timing.sh.

Usage: scripts/summarize_timing.py trace.tsv OUT.tsv [OTHER_LOAD.tsv]
  OTHER_LOAD.tsv  optional, no header: time, CPU percent and name of other programs, sampled
                  during the run (100 percent is one core)

Writes one row per step and depth: median, minimum and maximum run time in minutes, median CPU
time in minutes (run time x average CPU use) and the highest peak memory in GB. The last column
is the average load from other programs during those tasks, in cores.
Stops if a task failed, was retried, was cached or ran at the same time as another task.
"""
import csv
import re
import sys
from collections import defaultdict
from datetime import datetime
from statistics import mean, median

STEPS = ["BWA_MEM", "SORT_MARKDUP", "GATK_HAPLOTYPECALLER", "BCFTOOLS_CALL"]
SECONDS = {"d": 86400, "h": 3600, "m": 60, "s": 1, "ms": 0.001}
GIGABYTES = {"B": 1 / 1024**3, "KB": 1 / 1024**2, "MB": 1 / 1024, "GB": 1, "TB": 1024}


def seconds(text):
    """'1h 2m 3s' -> 3723"""
    parts = re.findall(r"([\d.]+)(ms|d|h|m|s)(?= |$)", text)
    if not parts or " ".join(n + u for n, u in parts) != text:
        sys.exit(f"Cannot read duration: {text!r}")
    return sum(float(n) * SECONDS[u] for n, u in parts)


def gigabytes(text):
    value, unit = text.split()
    return float(value) * GIGABYTES[unit]


def moment(text):
    return datetime.fromisoformat(text)


def check(tasks):
    for task in tasks:
        if task["status"] != "COMPLETED" or task["attempt"] != "1":
            sys.exit(f"Task {task['task_id']} is {task['status']}, attempt {task['attempt']}")
    ordered = sorted(tasks, key=lambda t: moment(t["start"]))
    for before, after in zip(ordered, ordered[1:]):
        if moment(after["start"]) < moment(before["complete"]):
            sys.exit(f"Tasks {before['task_id']} and {after['task_id']} ran at the same time")


def read_load(path):
    load = defaultdict(float)
    with open(path) as handle:
        for time, percent, _name in csv.reader(handle, delimiter="\t"):
            load[moment(time)] += float(percent) / 100
    return load


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    with open(sys.argv[1]) as handle:
        tasks = list(csv.DictReader(handle, delimiter="\t"))
    check(tasks)
    load = read_load(sys.argv[3]) if len(sys.argv) == 4 else {}

    groups = defaultdict(list)
    for task in tasks:
        if task["process"] in STEPS:
            depth = int(re.search(r"_(\d+)x_s\d+$", task["tag"]).group(1))
            groups[STEPS.index(task["process"]), depth].append(task)

    with open(sys.argv[2], "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["step", "depth", "runs", "cpus", "minutes_median", "minutes_min", "minutes_max",
                         "cpu_minutes_median", "peak_memory_gb", "other_load_cores"])
        for (step, depth), runs in sorted(groups.items()):
            minutes = [seconds(r["realtime"]) / 60 for r in runs]
            cpu = [m * float(r["%cpu"].rstrip("%")) / 100 for m, r in zip(minutes, runs)]
            other = [value for time, value in load.items()
                     if any(moment(r["start"]) <= time <= moment(r["complete"]) for r in runs)]
            writer.writerow([STEPS[step], depth, len(runs), runs[0]["cpus"]]
                            + [f"{v:.2f}" for v in (median(minutes), min(minutes), max(minutes), median(cpu),
                                                    max(gigabytes(r["peak_rss"]) for r in runs))]
                            + [f"{mean(other):.2f}" if other else "NA"])


if __name__ == "__main__":
    main()
