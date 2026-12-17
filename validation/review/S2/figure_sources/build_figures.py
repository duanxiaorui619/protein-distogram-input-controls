"""Build the revised architecture and effect-distribution figures from saved data.

Requires NumPy, PyMuPDF and Pillow. Set FIGURE_FONT_DIR to an Arial font directory
when using a system without a default Windows font directory. Run from any working directory.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from figure_canvas import (
    BAND_EDGE, BAND_FILL, BLUE, FRAME, GRAY, GRID, INK, ORANGE, PURPLE,
    WHITE, Canvas, audit, fmt_num, tint, tw,
)

ROOT = Path(__file__).resolve().parent


def architecture(out):
    blue = (0.05, 0.38, 0.60)
    light = (0.92, 0.96, 0.98)
    edge = (0.55, 0.60, 0.64)
    c = Canvas(468, 644, "Figure 1. Architecture of the compact sequence-only distogram models")

    def text(x, y, s, size=8, bold=False, color=INK, anchor="start"):
        return c.text(x, y, s, size=size, style="bold" if bold else "reg", color=color, anchor=anchor)

    def box(x, y, width, height, title, lines, fill=light, border=blue):
        c.rect(x, y, x + width, y + height, fill=fill, stroke=border, width=0.7)
        text(x + 8, y + 14, title, 8.5, True)
        for k, line in enumerate(lines):
            assert tw(line, 8) <= width - 14, (title, line)
            text(x + 8, y + 28 + 11 * k, line)

    def arrow(points, color=INK):
        for (x, y), (xx, yy) in zip(points, points[1:]):
            c.line(x, y, xx, yy, color=color, width=0.8)
        (x, y), (xx, yy) = points[-2:]
        a = math.atan2(yy - y, xx - x)
        size = 3
        c.polyline([(xx, yy), (xx - size * math.cos(a - 0.5), yy - size * math.sin(a - 0.5)),
                    (xx - size * math.cos(a + 0.5), yy - size * math.sin(a + 0.5))],
                   fill=color, color=color, close=True, width=0.5)

    text(8, 13, "A  Common architecture for independently trained models", 9, True)
    box(8, 24, 141, 70, "Input representation", ["Token-derived contribution +", "chain-start embedding +",
                                              "sinusoidal position; L × 64"])
    box(167, 24, 151, 70, "Transformer encoder ×2", ["Width 64; 4 attention heads",
                                                  "FFN 64 → 128 → 64; GELU", "Pre-LayerNorm; padding mask"])
    box(336, 24, 124, 70, "Residue states", ["Final LayerNorm", "H = (h_1, ..., h_L)", "L × 64"])
    arrow([(149, 59), (167, 59)])
    arrow([(318, 59), (336, 59)])
    arrow([(398, 94), (398, 113), (234, 113), (234, 125)])
    box(8, 125, 452, 60, "Pair features f_ij  ·  209 dimensions", [
        "Concat: h_i + h_j (64) | abs(h_i - h_j) (64) | elementwise h_i * h_j (64)",
        "Clipped separation embedding (16) | same-chain indicator (1)"])
    arrow([(234, 185), (234, 197), (94, 197), (94, 208)])
    arrow([(234, 197), (322, 197), (322, 208)], blue)
    box(8, 208, 171, 104, "Base  ·  88,362 parameters", [
        "Pair MLP: 209 → 64 → 90", "GELU between linear layers", "90 distance logits per pair",
        "Distance loss only"], fill=(0.95, 0.95, 0.95), border=edge)
    box(195, 208, 265, 104, "Pair-track  ·  203,597 parameters", [
        "Add learned separation embedding: 33 × 209", "Two residual blocks: f ← f + MLP(LayerNorm(f))",
        "Each MLP: 209 → 128 → 209; GELU", "Distance head: 209 → 90    |    Aux. head: 209 → 1",
        "Training: distance loss + 0.1 × contact BCE"])
    arrow([(94, 312), (94, 326), (234, 326), (234, 338)])
    arrow([(322, 312), (322, 326), (234, 326)], blue)
    box(8, 338, 452, 57, "Distance output  ·  L × L × 90", [
        "Symmetrise distance logits: z̃ᵢⱼ = (zᵢⱼ + zⱼᵢ) / 2; softmax over 90 bins.",
        "Score resolved, same-chain pairs with i < j and separation ≥ 4."])

    text(8, 413, "B  Five input variants with independently trained pair-track predictors", 9, True)
    rows = [
        ("FullAA", ["Native tokens", "Embedding lookup"]),
        ("Constant", ["One token at each valid position", "Embedding lookup"]),
        ("Matched composition", ["20-AA composition × token dictionary", "Broadcast over L positions"]),
        ("Matched position", ["Zero token contribution", "Dictionary bypassed, no gradient"]),
        ("Shuffled training", ["Re-permute tokens each training epoch", "Embedding lookup, native evaluation"]),
    ]
    for i, (label, lines) in enumerate(rows):
        y = 426 + i * 36
        for x0, x1, fill in ((8, 94, WHITE), (104, 278, light), (288, 357, WHITE), (367, 460, light)):
            c.rect(x0, y, x1, y + 31, fill=fill, stroke=edge, width=0.6)
        text(51, y + 18, label, 7.0, True, anchor="middle")
        for j, line in enumerate(lines):
            assert tw(line, 7) <= 164, line
            text(111, y + 12 + 11 * j, line, 7)
        text(322.5, y + 12, "+ chain-start", 6.8, anchor="middle")
        text(322.5, y + 23, "+ position", 6.8, anchor="middle")
        text(413.5, y + 12, "Encoder + pair head", 7.0, anchor="middle")
        text(413.5, y + 23, "Own trained weights", 7.0, anchor="middle")
        for x0, x1 in ((94, 104), (278, 288), (357, 367)):
            arrow([(x0, y + 15.5), (x1, y + 15.5)])
    text(8, 615, "Position control retains the unused 21 × 64 dictionary in the nominal parameter count.", 7.5)
    text(8, 627, "Frozen-predictor perturbations alter inputs to an already trained fullAA model.", 7.5)
    text(8, 639, "Reported contact probabilities use the distogram marginal; the auxiliary head is for training.", 7.5, color=blue)
    report = audit(c, "Figure 1")
    c.save("Figure 1", str(out), svg_paths=(str(out / "Figure 1.svg"),))
    return report


def distribution(out):
    with (ROOT / "source_data/Figure2_data.csv").open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    with (ROOT / "source_data/PRIMARY_RESULTS.csv").open(encoding="utf-8-sig", newline="") as handle:
        results = {row["family"]: row for row in csv.DictReader(handle)}
    families = [
        ("A", "P1_FHS_fullAA_constant", "FHS constant − fullAA", BLUE),
        ("B", "P2_FHS_whole_shuffle", "FHS shuffled − original", ORANGE),
        ("C", "P3_recentPDB300_fullAA_constant", "recent-PDB constant − fullAA", PURPLE),
    ]
    c = Canvas(468, 367, "Figure 2. Distributions of saved per-protein and per-chain input contrasts")
    left, gap, right = 44, 18, 6
    width = (468 - left - right - 2 * gap) / 3
    focused_y = {"A": ([0, 30, 60, 90, 120], 130),
                 "B": ([0, 50, 100, 150], 190), "C": ([0, 20, 40, 60], 70)}
    fidelity = []
    for i, (letter, family, label, color) in enumerate(families):
        vals = np.asarray([float(row["mean_difference"]) for row in rows if row["family"] == family])
        summary = results[family]
        mean = float(summary["mean"])
        low, high = float(summary["ci_low"]), float(summary["ci_high"])
        assert abs(vals.mean() - mean) < 1e-12
        assert len(vals) == int(summary["n"])
        x0, x1 = left + i * (width + gap), left + i * (width + gap) + width
        y0, y1 = 29, 187
        ticks, ymax = focused_y[letter]
        X = lambda v: x0 + (v + 0.3) / 0.6 * width
        Y = lambda v: y1 - v / ymax * (y1 - y0)
        lw = c.text(x0, 11.5, letter, size=8, style="bold")
        assert lw + 4 + tw(label, 8) <= width - 2
        c.text(x0 + lw + 4, 11.5, label, size=8)
        c.text(x0, 22, f"n = {len(vals)}; full range [{fmt_num(vals.min(), 3)}, {fmt_num(vals.max(), 3)}]", size=7, color=GRAY)
        for t in ticks:
            c.line(x0, Y(t), x1, Y(t), color=GRID, width=0.4)
        edges = np.arange(-0.3, 0.3 + 1e-9, 0.02)
        counts, _ = np.histogram(vals, edges)
        c.rect(X(low), y0, X(high), y1, fill=BAND_FILL)
        bar_width = width / len(counts)
        for k, count in enumerate(counts):
            if count:
                c.rect(x0 + k * bar_width + 0.22, Y(count), x0 + (k + 1) * bar_width - 0.22, y1,
                       fill=tint(color, 0.55), stroke=tint(color, 0.85), width=0.3)
        for endpoint in (low, high):
            c.line(X(endpoint), y0, X(endpoint), y1, color=BAND_EDGE, width=0.5, dashes=[2, 1.6])
        c.line(X(mean), y0, X(mean), y1, color=INK, width=1.15)
        c.rect(x0, y0, x1, y1, stroke=FRAME, width=0.6)
        for t in np.arange(-0.3, 0.30001, 0.1):
            c.line(X(t), y1, X(t), y1 + 2.4, color=FRAME, width=0.5)
            c.text(X(t), y1 + 10, fmt_num(t, 1) if abs(t) > 1e-9 else "0", size=7, anchor="middle")
        for t in ticks:
            c.line(x0 - 2.4, Y(t), x0, Y(t), color=FRAME, width=0.5)
            c.text(x0 - 3.6, Y(t) + 2.45, str(t), size=7, anchor="end")

        # The second row contains the complete distribution, with the same 0.2-nat bins as before.
        lower_top, lower_bottom = 245, 325
        lo = round(math.floor(vals.min() / 0.2 + 1e-9) * 0.2, 1)
        hi = round(math.ceil(vals.max() / 0.2 - 1e-9) * 0.2, 1)
        full_edges = np.arange(lo, hi + 1e-9, 0.2)
        full_counts, _ = np.histogram(vals, full_edges)
        assert full_counts.sum() == len(vals)
        XX = lambda v: x0 + (v - lo) / (hi - lo) * width
        YY = lambda v: lower_bottom - (math.log10(v) - math.log10(0.5)) / (math.log10(600) - math.log10(0.5)) * (lower_bottom - lower_top)
        c.text(x0, 234, f"{letter} (full range)", size=8, style="bold")
        for t in (1, 10, 100):
            c.line(x0, YY(t), x1, YY(t), color=GRID, width=0.4)
            c.line(x0 - 2.4, YY(t), x0, YY(t), color=FRAME, width=0.5)
            c.text(x0 - 3.6, YY(t) + 2.45, str(t), size=7, anchor="end")
        full_width = width / len(full_counts)
        for k, count in enumerate(full_counts):
            if count:
                c.rect(x0 + k * full_width + 0.12, YY(count), x0 + (k + 1) * full_width - 0.12,
                       lower_bottom, fill=tint(color, 0.62))
        c.rect(x0, lower_top, x1, lower_bottom, stroke=FRAME, width=0.6)
        xticks = np.arange(math.ceil(lo / 0.5) * 0.5, hi + 1e-9, 0.5)
        for t in xticks:
            c.line(XX(t), lower_bottom, XX(t), lower_bottom + 2.4, color=FRAME, width=0.5)
            c.text(XX(t), lower_bottom + 10, fmt_num(t, 1) if t else "0", size=7, anchor="middle")
        fidelity.append({"family": family, "n": len(vals), "all_observations_in_full_range": int(full_counts.sum()),
                         "mean": mean, "mean_from_plot_data": float(vals.mean()), "ci_low": low, "ci_high": high,
                         "focused_count": int(counts.sum()), "focused_bin_width": 0.02,
                         "focused_counts": counts.tolist(), "full_bin_width": 0.2,
                         "full_edges": full_edges.tolist(), "full_counts": full_counts.tolist(),
                         "lower_xticks": xticks.tolist(), "lower_y_count_ticks": [1, 10, 100]})
    c.text(11, 108, "count", size=7, rot=90)
    c.text(11, 285, "count (log10 scale)", size=7, rot=90)
    c.text(234, 210, "saved per-protein (per-chain) effect (nats)", size=8, anchor="middle")
    c.line(106, 350, 106, 358, color=INK, width=1.15)
    c.text(115, 357, "saved mean", size=7)
    c.rect(183, 350, 193, 358, fill=BAND_FILL)
    for x in (183, 193):
        c.line(x, 350, x, 358, color=BAND_EDGE, width=0.5, dashes=[2, 1.6])
    c.text(199, 357, "95% percentile interval (Table 2)", size=7)
    report = audit(c, "Figure 2")
    c.save("Figure 2", str(out), svg_paths=(str(out / "Figure 2.svg"),))
    return report, fidelity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "revised")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    a = architecture(out)
    b, fidelity = distribution(out)
    files = {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
             for name in ("source_data/Figure2_data.csv", "source_data/PRIMARY_RESULTS.csv", "model_source_evidence.py")}
    result = {"inputs_sha256": files, "data_fidelity": fidelity, "figure1_layout": a, "figure2_layout": b,
              "plotting_endpoints": "Exact saved PRIMARY_RESULTS values; earlier artwork rounded endpoints to four decimals",
              "model_source_check": "CapModel pos branch constructs zero embedding contribution and bypasses self.tokens",
              "model_forward_inference": "NOT_RUN"}
    (out / "FIGURE_FIDELITY_REPORT.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    assert not a["out_of_page"] and not b["out_of_page"], result
    assert not a["overlaps"] and not b["overlaps"], result
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
