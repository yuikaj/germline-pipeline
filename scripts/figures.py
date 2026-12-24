"""Draw the figures of the report as SVG, with the standard library only.

The output depends only on the input tables, so a test can compare it with the committed files.
Used by scripts/build_report.py.
"""
from html import escape

INK, MUTED, GRID, SURFACE = "#191919", "#666666", "#e4e4e4", "#ffffff"
COLOR = {"gatk": "#257de0", "bcftools": "#f47230", "alignment": "#00b894"}
NAME = {"gatk": "GATK", "bcftools": "bcftools", "snp": "SNPs", "indel": "Indels"}
STRATA = {
    "tandem_repeat_homopolymer": "Tandem repeats, homopolymers",
    "low_mappability": "Low mappability",
    "segmental_duplication": "Segmental duplications",
    "not_all_difficult": "Outside all difficult regions",
}


class Figure:
    def __init__(self, width, height, title, subtitle):
        self.width, self.height, self.items = width, height, []
        self.title = title
        self.text(16, 26, title, size=16, weight=600)
        self.text(16, 46, subtitle, color=MUTED)

    def add(self, item):
        self.items.append(item)

    def text(self, x, y, value, size=12, color=INK, anchor="start", weight=400, turn=False):
        rotate = f' transform="rotate(-90 {x:.1f} {y:.1f})"' if turn else ""
        self.add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" text-anchor="{anchor}" '
                 f'font-weight="{weight}"{rotate}>{escape(value)}</text>')

    def line(self, points, color, width=2.0, dash=""):
        path = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
        dashed = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<polyline points="{path}" fill="none" stroke="{color}" stroke-width="{width}" '
                 f'stroke-linejoin="round" stroke-linecap="round"{dashed}/>')

    def dot(self, x, y, color, hollow=False):
        fill, stroke = (SURFACE, color) if hollow else (color, SURFACE)
        radius = 4 if hollow else 5
        self.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius}" fill="{fill}" stroke="{stroke}" stroke-width="2"/>')

    def legend(self, x, y, entries):
        """entries: (label, color, style), with the style 'line', 'dashed', 'dot', 'hollow' or 'bar'"""
        for label, color, style in entries:
            if style == "bar":
                self.add(f'<rect x="{x}" y="{y - 10}" width="12" height="12" rx="2" fill="{color}"/>')
                x += 18
            else:
                if style in ("line", "dashed"):
                    self.line([(x, y - 4), (x + 28, y - 4)], color, dash="5 5" if style == "dashed" else "")
                self.dot(x + 14, y - 4, color, hollow=style in ("dashed", "hollow"))
                x += 34
            self.text(x, y, label)
            x += 6.6 * len(label) + 20

    def svg(self):
        body = "\n".join(self.items)
        return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.width} {self.height}" '
                f'width="{self.width}" height="{self.height}" role="img" '
                f'font-family="-apple-system, BlinkMacSystemFont, Segoe UI, Helvetica, Arial, sans-serif">\n'
                f"<title>{escape(self.title)}</title>\n"
                f'<rect width="100%" height="100%" fill="{SURFACE}"/>\n{body}\n</svg>\n')


class Panel:
    """One plot area with linear axes."""

    def __init__(self, figure, box, x_range, y_range, title, x_ticks, y_ticks, x_title="", y_title="",
                 x_labels=None, y_format="{:g}"):
        self.figure, self.box, self.x_range, self.y_range = figure, box, x_range, y_range
        left, top, width, height = box
        figure.text(left, top - 12, title, size=13, weight=600)
        for tick in y_ticks:
            figure.line([(left, self.y(tick)), (left + width, self.y(tick))], GRID, 1)
            figure.text(left - 8, self.y(tick) + 4, y_format.format(tick) if tick else "0", color=MUTED, anchor="end")
        for tick, label in zip(x_ticks, x_labels or [f"{t:g}" for t in x_ticks]):
            figure.text(self.x(tick), top + height + 18, label, color=MUTED, anchor="middle")
        if x_title:
            figure.text(left + width / 2, top + height + 38, x_title, color=MUTED, anchor="middle")
        if y_title:
            figure.text(left - 48, top + height / 2, y_title, color=MUTED, anchor="middle", turn=True)

    def x(self, value):
        low, high = self.x_range
        return self.box[0] + (value - low) / (high - low) * self.box[2]

    def y(self, value):
        low, high = self.y_range
        return self.box[1] + self.box[3] - (value - low) / (high - low) * self.box[3]

    def series(self, points, color, dashed=False, dots=True):
        places = [(self.x(x), self.y(y)) for x, y in points]
        self.figure.line(places, color, dash="5 5" if dashed else "")
        for place in places if dots else []:
            self.figure.dot(*place, color, hollow=dashed)


def f1_by_depth(accuracy, depths):
    fig = Figure(860, 440, "Accuracy falls faster for indels than for SNPs as depth decreases",
                 "Mean F1 of five random read samples per depth, GIAB v5.0q truth set, chr20. The two GATK lines coincide for indels")
    fig.legend(16, 72, [(f"{NAME[c]}, {s}", COLOR[c], "line" if s == "filtered" else "dashed")
                        for c in ("gatk", "bcftools") for s in ("filtered", "unfiltered")])
    for i, kind in enumerate(("snp", "indel")):
        panel = Panel(fig, (70 + i * 410, 116, 350, 270), (0, 52), (0.5, 1), NAME[kind], depths,
                      [0.5, 0.6, 0.7, 0.8, 0.9, 1.0], "Depth (x)", "F1" if i == 0 else "", y_format="{:.1f}")
        for caller in ("bcftools", "gatk"):
            for call_set in ("unfiltered", "filtered"):
                panel.series([(d, accuracy("v5.0q", kind, call_set, caller, d, "f1")) for d in depths],
                             COLOR[caller], dashed=call_set == "unfiltered")
    return fig.svg()


def difference(rows, depths):
    fig = Figure(860, 700, "GATK leads on indels with both truth sets; for SNPs the answer depends on the truth set",
                 "F1 of GATK minus F1 of bcftools on the same reads: mean and range of five read samples (most ranges are smaller than the dot)")
    fig.legend(16, 72, [("filtered calls", COLOR["gatk"], "dot"), ("unfiltered calls", COLOR["gatk"], "hollow")])
    scale = {"snp": ((-0.02, 0.03), [-0.02, -0.01, 0, 0.01, 0.02, 0.03]),
             "indel": ((-0.04, 0.12), [-0.04, 0, 0.04, 0.08, 0.12])}
    for j, truth in enumerate(("v5.0q", "v4.2.1")):
        for i, kind in enumerate(("snp", "indel")):
            limits, ticks = scale[kind]
            panel = Panel(fig, (76 + i * 410, 116 + j * 300, 344, 210), (-0.5, len(depths) - 0.5), limits,
                          f"{NAME[kind]}, truth set {truth}", range(len(depths)), ticks,
                          "Depth (x)" if j else "", "F1 difference" if i == 0 else "",
                          [str(d) for d in depths], "{:+.2f}")
            fig.line([(panel.x(-0.5), panel.y(0)), (panel.x(len(depths) - 0.5), panel.y(0))], MUTED, 1.5, "6 4")
            for n, depth in enumerate(depths):
                row = rows[truth, kind, depth]
                for call_set, shift in (("filtered", -0.12), ("unfiltered", 0.12)):
                    low, mean, high = (float(row[f"{call_set}_{s}"]) for s in ("min", "mean", "max"))
                    fig.line([(panel.x(n + shift), panel.y(low)), (panel.x(n + shift), panel.y(high))], COLOR["gatk"])
                    fig.dot(panel.x(n + shift), panel.y(mean), COLOR["gatk"], hollow=call_set == "unfiltered")
            fig.text(panel.x(len(depths) - 0.5), panel.y(limits[1]) - 12, "above 0: GATK better", 11, MUTED, "end")
    return fig.svg()


def loss_by_region(loss, depth, deepest):
    fig = Figure(860, 560, "From 50x to 20x, repeats and hard-to-map regions lose the most recall",
                 f"Recall at {deepest}x minus recall at {depth}x, filtered calls, mean of five read samples")
    fig.legend(16, 72, [(NAME[c], COLOR[c], "bar") for c in ("gatk", "bcftools")])
    for j, truth in enumerate(("v5.0q", "v4.2.1")):
        for i, kind in enumerate(("snp", "indel")):
            left, top, width, height = 214 + i * 330, 122 + j * 226, 270, 160
            panel = Panel(fig, (left, top, width, height), (0, 0.13), (0, 1), f"{NAME[kind]}, truth set {truth}",
                          [0, 0.04, 0.08, 0.12], [], "Loss of recall" if j else "")
            for tick in (0, 0.04, 0.08, 0.12):
                fig.line([(panel.x(tick), top), (panel.x(tick), top + height)], GRID, 1)
            for n, (stratum, label) in enumerate(STRATA.items()):
                middle = top + (n + 0.5) * height / len(STRATA)
                if i == 0:
                    fig.text(left - 12, middle + 4, label, anchor="end")
                for caller, shift in (("gatk", -13), ("bcftools", 1)):
                    value = loss(truth, kind, "filtered", caller, depth, stratum)
                    size = panel.x(value) - left
                    y = middle + shift
                    corner = min(4, size)
                    fig.add(f'<path d="M{left} {y:.1f} h{size - corner:.1f} q{corner:.1f} 0 {corner:.1f} {corner:.1f} '
                            f'v{12 - 2 * corner:.1f} q0 {corner:.1f} -{corner:.1f} {corner:.1f} h-{size - corner:.1f} z" '
                            f'fill="{COLOR[caller]}"/>')
                    fig.text(panel.x(value) + 5, y + 10, f"{value:.3f}", 11, MUTED)
    return fig.svg()


def precision_recall(rows):
    fig = Figure(860, 720, "Precision and recall when calls are ranked by quality (QUAL)",
                 "Unfiltered calls of one read sample (seed 1), GIAB v5.0q truth set. Recall starts at 0.5, precision at 0.8")
    fig.legend(16, 72, [(NAME[c], COLOR[c], "bar") for c in ("gatk", "bcftools")])
    ticks = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    for j, depth in enumerate((10, 30)):
        for i, kind in enumerate(("snp", "indel")):
            panel = Panel(fig, (70 + i * 410, 116 + j * 300, 350, 220), (0.5, 1), (0.8, 1), f"{NAME[kind]}, {depth}x",
                          ticks, [0.8, 0.85, 0.9, 0.95, 1.0], "Recall" if j else "", "Precision" if i == 0 else "", y_format="{:.2f}")
            for caller in ("bcftools", "gatk"):
                points = [(float(r["recall"]), float(r["precision"])) for r in rows
                          if (r["type"], r["depth"], r["caller"]) == (kind, str(depth), caller)]
                points = [p for p in points if p[0] >= 0.5]
                panel.series(points, COLOR[caller], dots=False)
                fig.dot(panel.x(points[-1][0]), panel.y(points[-1][1]), COLOR[caller])
    return fig.svg()


def compute(minutes, cpu_minutes, accuracy, depths):
    fig = Figure(860, 440, "GATK costs far more calling time; more depth does not close the indel gap for bcftools",
                 "chr20, Apple processor, GATK under x86 emulation. Total = alignment, sorting and calling")
    fig.legend(16, 72, [("Alignment and sorting", COLOR["alignment"], "line"), ("GATK", COLOR["gatk"], "line"),
                        ("bcftools", COLOR["bcftools"], "line")])
    panel = Panel(fig, (70, 116, 200, 270), (0, 52), (0, 35), "Run time by step", depths, [0, 10, 20, 30],
                  "Depth (x)", "Minutes", ["5", "10", "", "20", "30", "50"])
    for step in ("bcftools", "alignment", "gatk"):
        panel.series([(d, minutes(step, d)) for d in depths], COLOR[step])
    for i, kind in enumerate(("snp", "indel")):
        panel = Panel(fig, (350 + i * 270, 116, 210, 270), (0, 220), (0.5, 1), f"{NAME[kind]}: F1 by total cost",
                      [0, 50, 100, 150, 200], [0.5, 0.6, 0.7, 0.8, 0.9, 1.0], "CPU minutes, total",
                      "F1, filtered calls" if i == 0 else "", y_format="{:.1f}")
        for caller in ("bcftools", "gatk"):
            points = [(cpu_minutes("alignment", d) + cpu_minutes(caller, d),
                       accuracy("v5.0q", kind, "filtered", caller, d, "f1")) for d in depths]
            panel.series(points, COLOR[caller])
            for depth, (x, y) in zip(depths, points) if kind == "indel" else []:
                if (caller, depth) == ("gatk", 20):
                    fig.text(panel.x(x) - 6, panel.y(y) - 9, "GATK, 20x", 11, MUTED, "end")
                if (caller, depth) == ("bcftools", 50):
                    fig.text(panel.x(x) + 6, panel.y(y) + 22, "bcftools, 50x", 11, MUTED)
    return fig.svg()
