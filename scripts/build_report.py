#!/usr/bin/env python3
"""Build README.md, docs/FINDINGS.md, the figures and the summary tables from docs/results.

Usage: scripts/build_report.py [--check]
  --check  write nothing, and fail if a committed file differs from what would be written

Text is edited in docs/templates. Every {{ ... }} there is a Python expression that is evaluated
with the functions of class Report, so no measured number is typed by hand.
"""
import csv
import re
import subprocess
import sys
import tempfile
from datetime import datetime
from functools import cached_property
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figures  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "docs/results"
TRUTHS = ["v5.0q", "v4.2.1", "v5.0q.ref_overlap", "v4.2.1.ref_overlap"]
DOCUMENTS = {"README.md": "README.md", "FINDINGS.md": "docs/FINDINGS.md", "aws.md": "docs/aws.md"}
STEPS = {"alignment": ["BWA_MEM", "SORT_MARKDUP"], "gatk": ["GATK_HAPLOTYPECALLER"], "bcftools": ["BCFTOOLS_CALL"]}
WORDS = {"gatk": "GATK", "bcftools": "bcftools", "unclear": "unclear", "snp": "SNP", "indel": "indel",
         "tandem_repeat_homopolymer": "tandem repeats and homopolymers", "low_mappability": "low mappability",
         "segmental_duplication": "segmental duplications", "all_difficult": "all difficult regions",
         "not_all_difficult": "outside all difficult regions", "all": "whole benchmark region"}


def read(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def table(header, rows):
    lines = [header, ["---"] * len(header), *rows]
    return "\n".join("| " + " | ".join(str(c) for c in line) + " |" for line in lines)


class Report:
    def __init__(self, summary):
        self.summary = summary  # {file name: Path}
        self._accuracy = {(t, r["type"], r["set"], r["caller"], int(r["depth"])): r
                          for t in TRUTHS for r in read(summary[f"{t}.accuracy.tsv"])}
        self._difference = {(t, r["type"], int(r["depth"])): r
                            for t in TRUTHS for r in read(summary[f"{t}.difference.tsv"])}
        self._loss = {(t, r["type"], r["set"], r["caller"], int(r["depth"]), r["stratum"]): r
                      for t in TRUTHS for r in read(summary[f"{t}.loss.tsv"])}
        self._timing = {(r["step"], int(r["depth"])): r for r in read(summary["timing.tsv"])}
        self._happy = {(r["caller"], r["type"], r["set"]): r for r in read(RESULTS / "happy_30x_s1.tsv")}
        self._rules = {(r["caller"], r["type"], int(r["depth"]), r["rule"]): r
                       for r in read(RESULTS / "filter_rules.tsv")}
        self.depths = sorted({key[4] for key in self._accuracy})

    # Single numbers
    def accuracy(self, truth, kind, call_set, caller, depth, metric="f1", stat="mean"):
        return float(self._accuracy[truth, kind, call_set, caller, depth][f"{metric}_{stat}"])

    def difference(self, truth, kind, depth, call_set="filtered", stat="mean"):
        return float(self._difference[truth, kind, depth][f"{call_set}_{stat}"])

    def better(self, truth, kind, depth):
        return self._difference[truth, kind, depth]["better"]

    def loss(self, truth, kind, call_set, caller, depth, stratum):
        return float(self._loss[truth, kind, call_set, caller, depth, stratum]["recall_loss_from_deepest"])

    def recall(self, truth, kind, call_set, caller, depth, stratum):
        return float(self._loss[truth, kind, call_set, caller, depth, stratum]["recall_mean"])

    def truth_total(self, truth, kind, stratum="all"):
        return int(self._loss[truth, kind, "filtered", "gatk", 20, stratum]["truth_total"])

    def first_region(self, truth, kind, call_set, caller, depth=20):
        (region,) = [k[5] for k, r in self._loss.items()
                     if k[:5] == (truth, kind, call_set, caller, depth) and r["largest_loss"] == "yes"]
        return region

    def _steps(self, step, depth, column):
        return sum(float(self._timing[s, depth][column]) for s in STEPS[step])

    def minutes(self, step, depth):
        return self._steps(step, depth, "minutes_median")

    def cpu_minutes(self, step, depth):
        return self._steps(step, depth, "cpu_minutes_median")

    def memory(self, step, depth):
        return max(float(self._timing[s, depth]["peak_memory_gb"]) for s in STEPS[step])

    def repeat_spread(self, step, depth):
        row = self._timing[STEPS[step][0], depth]
        return float(row["minutes_max"]) / float(row["minutes_min"]) - 1

    def removed(self, caller, kind, depth, rule="any", what="true"):
        return float(self._rules[caller, kind, depth, rule][f"{what}_calls_removed"])

    def happy(self, caller, kind, call_set, column):
        return float(self._happy[caller, kind, call_set][column])

    def counts(self, truth, caller, kind, call_set, column, depth=30, seed=1):
        (row,) = [r for r in self.strata[truth] if (r["caller"], r["type"], r["set"], r["depth"], r["seed"], r["stratum"])
                  == (caller, kind, call_set, str(depth), str(seed), "all")]
        return float(row[column])

    @cached_property
    def strata(self):
        return {t: read(RESULTS / f"strata.{t}.tsv") for t in TRUTHS}

    @cached_property
    def depth_error(self):
        return max(abs(float(r["mean_depth"]) / float(r["target_depth"]) - 1) for r in read(RESULTS / "depth.tsv"))

    @cached_property
    def errors(self):
        return read(RESULTS / "error_sites.tsv")

    @cached_property
    def removed_by_filter(self):
        return sum(r["caller"] == "gatk" and r["error"] == "FN" and r["reason"].startswith("Called correctly, removed")
                   for r in self.errors)

    # Main results against the sensitivity analysis
    @cached_property
    def verdicts(self):
        return sum(not t.endswith("overlap") for t, _, _ in self._difference)

    @cached_property
    def verdict_changes(self):
        return sum(self.better(t, k, d) != self.better(f"{t}.ref_overlap", k, d)
                   for t, k, d in self._difference if not t.endswith("overlap"))

    @cached_property
    def region_changes(self):
        questions = {k[:4] for k in self._loss if not k[0].endswith("overlap")}
        return sum(self.first_region(t, *rest) != self.first_region(f"{t}.ref_overlap", *rest)
                   for t, *rest in questions)

    @cached_property
    def region_answers(self):
        return len({k[:4] for k in self._loss if not k[0].endswith("overlap")})

    # Tables
    def f1_table(self, truth, call_set):
        return table(["Depth", "SNP, GATK", "SNP, bcftools", "Better", "Indel, GATK", "Indel, bcftools", "Better"],
                     [[f"{d}x"] + [cell for k in ("snp", "indel") for cell in (
                         *(f"{self.accuracy(truth, k, call_set, c, d):.3f}" for c in ("gatk", "bcftools")),
                         WORDS[self.better(truth, k, d)])] for d in self.depths])

    def precision_recall_table(self, truth, kind):
        def cell(call_set, caller, depth):
            return " / ".join(f"{self.accuracy(truth, kind, call_set, caller, depth, m):.3f}"
                              for m in ("precision", "recall"))
        return table(["Depth", "GATK, filtered", "bcftools, filtered", "GATK, unfiltered", "bcftools, unfiltered"],
                     [[f"{d}x"] + [cell(s, c, d) for s in ("filtered", "unfiltered") for c in ("gatk", "bcftools")]
                      for d in self.depths])

    def difference_table(self, truth):
        def cell(kind, depth, call_set):
            low, high = (self.difference(truth, kind, depth, call_set, s) for s in ("min", "max"))
            return f"{self.difference(truth, kind, depth, call_set):+.4f} ({low:+.4f} to {high:+.4f})"
        return table(["Type", "Depth", "Filtered", "Unfiltered", "Better"],
                     [[WORDS[k], f"{d}x", cell(k, d, "filtered"), cell(k, d, "unfiltered"),
                       WORDS[self.better(truth, k, d)]] for k in ("snp", "indel") for d in self.depths])

    def loss_table(self, truth):
        names = ["all", "all_difficult", "tandem_repeat_homopolymer", "low_mappability", "segmental_duplication",
                 "not_all_difficult"]
        return table(["Region", "Truth SNPs", "GATK", "bcftools", "Truth indels", "GATK", "bcftools"],
                     [[WORDS[s][0].upper() + WORDS[s][1:]] + [cell for k in ("snp", "indel") for cell in (
                         f"{self.truth_total(truth, k, s):,}",
                         *(f"{self.recall(truth, k, 'filtered', c, 20, s):.3f} (-{self.loss(truth, k, 'filtered', c, 20, s):.3f})"
                           for c in ("gatk", "bcftools")))] for s in names])

    def first_region_table(self):
        return table(["Type", "Calls", "Caller", "v5.0q", "v4.2.1", "v5.0q, overlaps allowed", "v4.2.1, overlaps allowed"],
                     [[WORDS[k], s, WORDS[c]] + [WORDS[self.first_region(t, k, s, c)] for t in TRUTHS]
                      for k in ("snp", "indel") for s in ("filtered", "unfiltered") for c in ("gatk", "bcftools")])

    def timing_table(self):
        def span(step, depth):
            row = self._timing[STEPS[step][0], depth]
            return f"{self.minutes(step, depth):.1f} ({float(row['minutes_min']):.1f}-{float(row['minutes_max']):.1f})"
        return table(["Depth", "Alignment and sorting, min", "GATK, min (range)", "bcftools, min (range)",
                      "CPU min: alignment", "GATK", "bcftools", "Peak memory, GB: alignment", "GATK", "bcftools"],
                     [[f"{d}x", f"{self.minutes('alignment', d):.1f}", span("gatk", d), span("bcftools", d)]
                      + [f"{self.cpu_minutes(s, d):.1f}" for s in STEPS] + [f"{self.memory(s, d):.1f}" for s in STEPS]
                      for d in self.depths])

    def happy_table(self):
        rows = []
        for kind in ("snp", "indel"):
            for caller in ("gatk", "bcftools"):
                cells = [WORDS[kind], WORDS[caller]]
                for column in ("tp_truth", "f1"):
                    values = (self.counts("v5.0q", caller, kind, "filtered", column),
                              self.counts("v5.0q.ref_overlap", caller, kind, "filtered", column),
                              self.happy(caller, kind, "filtered", column))
                    cells += [f"{v:,.0f}" if column == "tp_truth" else f"{v:.4f}" for v in values]
                rows.append(cells)
        return table(["Type", "Caller", "TP: pipeline", "TP: overlaps allowed", "TP: hap.py",
                      "F1: pipeline", "F1: overlaps allowed", "F1: hap.py"], rows)

    def filter_table(self):
        return table(["Depth", "True SNPs removed", "False SNPs removed", "True SNPs removed by SOR > 3",
                      "F1 filtered", "F1 unfiltered"],
                     [[f"{d}x", f"{self.removed('gatk', 'snp', d):,.0f}", f"{self.removed('gatk', 'snp', d, what='false'):,.0f}",
                       f"{self.removed('gatk', 'snp', d, 'SOR3'):,.0f}",
                       *(f"{self.accuracy('v5.0q', 'snp', s, 'gatk', d):.3f}" for s in ("filtered", "unfiltered"))]
                      for d in self.depths])

    def error_table(self):
        return table(["Caller", "Error", "Position on chr20", "What the reads show"],
                     [[WORDS[r["caller"]], r["error"], f"{int(r['pos']):,}", r["reason"]]
                      for r in self.errors])

    # The run on AWS (docs/aws.md)
    AWS_PRICES = {"machine": 0.09576, "disk": 100 * 0.08 / 730, "public address": 0.005}  # USD per hour, us-east-2

    @cached_property
    def aws_price(self):
        return sum(self.AWS_PRICES.values())

    @cached_property
    def aws_hours(self):
        return {r["run"]: (datetime.fromisoformat(r["machine_stop"]) - datetime.fromisoformat(r["machine_start"]))
                .total_seconds() / 3600 for r in read(RESULTS / "aws_machine.tsv")}

    def aws_run_table(self):
        return table(["Run", "Machine on, min", "Estimated cost, USD"],
                     [[run, f"{hours * 60:.0f}", f"{hours * self.aws_price:.2f}"] for run, hours in self.aws_hours.items()])

    @cached_property
    def aws_tasks(self):
        return read(RESULTS / "aws_trace.tsv")

    def aws_step_table(self, steps):
        rows = {r["process"]: r for r in self.aws_tasks}
        return table(["Step", "CPUs", "Time", "Peak memory"],
                     [[name, rows[p]["cpus"], rows[p]["realtime"], rows[p]["peak_rss"]] for p, name in steps.items()])

    def aws_comparison(self, caller):
        """Records in the local file, in the AWS file, in both but different, in one file only, with another genotype"""
        lines = [x.split("\t") for x in (RESULTS / f"aws_vs_local.{caller}.tsv").read_text().splitlines()]
        found = [x for x in lines if x[0] == "chr20"]
        only = {tuple(x[1:4]) for x in found if x[4] == "record"}
        return {"local": int(lines[0][1]), "aws": int(lines[0][2]), "only": len(only),
                "changed": len({tuple(x[1:4]) for x in found} - only),
                "genotype": sum(x[4] == "FORMAT/GT" for x in found)}

    def aws_comparison_table(self):
        rows = {WORDS[c]: self.aws_comparison(c) for c in ("gatk", "bcftools")}
        return table(["Caller", "Records, local", "Records, AWS", "In one file only", "In both, some value differs",
                      "Of these, other genotype"],
                     [[c, f"{r['local']:,}", f"{r['aws']:,}", r["only"], r["changed"], r["genotype"]] for c, r in rows.items()])

    def aws_f1_difference(self, caller):
        """Largest difference in F1 between AWS and the same sample in the experiment"""
        return max(abs(float(r["f1"]) - self.counts("v5.0q", caller, r["type"], r["set"], "f1"))
                   for r in read(RESULTS / "aws_metrics.tsv") if r["caller"] == caller)

    def render(self, text):
        names = {n: getattr(self, n) for n in dir(self) if not n.startswith("_")}
        return re.sub(r"\{\{(.+?)\}\}", lambda m: str(eval(m[1].strip(), {"abs": abs, "max": max, "min": min, "len": len,
                                                                         **names})), text, flags=re.S)


def summarize(directory):
    run = lambda *args: subprocess.run([sys.executable, *map(str, args)], check=True)  # noqa: E731
    for truth in TRUTHS:
        run(ROOT / "scripts/summarize_experiment.py", RESULTS / f"strata.{truth}.tsv", directory / truth)
    run(ROOT / "scripts/summarize_timing.py", RESULTS / "timing_trace.tsv", directory / "timing.tsv",
        RESULTS / "timing_other_load.tsv")
    return {path.name: path for path in directory.iterdir()}


def build():
    with tempfile.TemporaryDirectory() as tmp:
        summary = summarize(Path(tmp))
        report = Report(summary)
        files = {f"docs/results/summary/{name}": path.read_text() for name, path in summary.items()}
        files |= {
            "docs/figures/f1_by_depth.svg": figures.f1_by_depth(report.accuracy, report.depths),
            "docs/figures/difference.svg": figures.difference(report._difference, report.depths),
            "docs/figures/loss_by_region.svg": figures.loss_by_region(report.loss, 20, max(report.depths)),
            "docs/figures/precision_recall.svg": figures.precision_recall(read(RESULTS / "precision_recall.tsv")),
            "docs/figures/compute.svg": figures.compute(report.minutes, report.cpu_minutes, report.accuracy, report.depths),
        }
        for template, target in DOCUMENTS.items():
            files[target] = report.render((ROOT / "docs/templates" / template).read_text())
    return files


def main():
    if sys.argv[1:] not in ([], ["--check"]):
        sys.exit(__doc__)
    files = build()
    if sys.argv[1:]:
        changed = [n for n, text in files.items() if not (ROOT / n).exists() or (ROOT / n).read_text() != text]
        if changed:
            sys.exit("Not up to date, run scripts/build_report.py:\n" + "\n".join(sorted(changed)))
        return
    for name, text in files.items():
        (ROOT / name).parent.mkdir(parents=True, exist_ok=True)
        (ROOT / name).write_text(text)


if __name__ == "__main__":
    main()
