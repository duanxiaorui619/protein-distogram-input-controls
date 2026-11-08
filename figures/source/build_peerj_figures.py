#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
PeerJ upload packaging for Figure 1 and Figure 2 (derived from build_figures.py).

Data (read-only, never modified):
  .../02_submission/figure_data/Figure1_data.csv   columns: figure, family, sample_id, mean_difference
  .../02_submission/figure_data/Figure2_data.csv   columns: figure, family, seed, mean_difference

Rendering stack: PyMuPDF (bundled in the host Python 3.14 install) is used as the
single geometry engine; one scene is emitted as
  * vector PDF (Arial embedded),
  * 300-dpi PNG rasterised from that PDF,
  * hand-written SVG with live <text> elements (same coordinates).

Run with:
  C:\\Users\\LENOVO\\AppData\\Local\\Programs\\Python\\Python314\\python.exe build_figures.py
"""

import math
import os
import json

import numpy as np
import pandas as pd
import pymupdf

# --------------------------------------------------------------------------- #
# paths
# --------------------------------------------------------------------------- #
ROOT = r"D:\protein_recovery_work"
DATA_DIR = os.path.join(
    ROOT, r"_annotation_task\portable\PROTEIN_PAPER_PORTABLE\02_submission\figure_data"
)
LETTER_W, LETTER_H = 612.0, 792.0          # US Letter in PostScript points
MIN_MARGIN_PT = 70.87                       # 2.5 cm
PNG_WIDTH_PX = 3000
OUT_DIR = os.path.join(ROOT, r"submission_staging\peerj_upload\figures")
REPO_SOURCE = os.path.join(
    ROOT, r"submission_staging\github_repo\protein-distogram-input-controls\figures\source"
)
FIG1_CSV = os.path.join(DATA_DIR, "Figure1_data.csv")
FIG2_CSV = os.path.join(DATA_DIR, "Figure2_data.csv")

FONT_DIR = r"C:\Windows\Fonts"
FONT_FILES = {
    "reg": "arial.ttf",
    "bold": "arialbd.ttf",
    "ital": "ariali.ttf",
    "boldital": "arialbi.ttf",
}
FONTS = {k: pymupdf.Font(fontfile=os.path.join(FONT_DIR, v)) for k, v in FONT_FILES.items()}
PDF_FONT_NAME = {"reg": "AReg", "bold": "ABold", "ital": "AItal", "boldital": "ABoldItal"}
ASC = {k: float(getattr(FONTS[k], "ascender", 0.905)) for k in FONTS}
DESC = {k: float(getattr(FONTS[k], "descender", -0.212)) for k in FONTS}

# --------------------------------------------------------------------------- #
# palette (Okabe-Ito colour-blind safe: blue / orange / purple)
# --------------------------------------------------------------------------- #
BLUE = (0.000, 0.447, 0.698)   # #0072B2
ORANGE = (0.902, 0.624, 0.000)  # #E69F00
PURPLE = (0.800, 0.475, 0.655)  # #CC79A7
WHITE = (1.0, 1.0, 1.0)
INK = (0.10, 0.10, 0.10)        # mean line / frame
GRAY = (0.28, 0.28, 0.28)       # annotation text
MIDGRAY = (0.45, 0.45, 0.45)
GRID = (0.90, 0.90, 0.90)
BAND_FILL = (0.865, 0.865, 0.865)  # 95 % interval band (opaque, drawn behind the bars)
BAND_EDGE = (0.40, 0.40, 0.40)
FRAME = (0.13, 0.13, 0.13)

MINUS = "\u2212"  # typographic minus, used in every numeric label


def tint(color, t):
    """Blend `color` towards white; t=0 -> white, t=1 -> color."""
    return tuple(1.0 - t + t * c for c in color)


def shade(color, t):
    """Blend `color` towards black; t=0 -> color, t=1 -> black."""
    return tuple(c * (1.0 - t) for c in color)


def fmt_num(v, nd=2):
    s = f"{v:.{nd}f}"
    return MINUS + s[1:] if s.startswith("-") else s


# --------------------------------------------------------------------------- #
# canvas
# --------------------------------------------------------------------------- #
def tw(text, size, style="reg"):
    return FONTS[style].text_length(text, size)


def _dash_pdf(dashes):
    if not dashes:
        return None
    return "[" + " ".join(str(x) for x in dashes) + "] 0"


def _dash_svg(dashes):
    if not dashes:
        return ""
    return ' stroke-dasharray="' + " ".join(str(x) for x in dashes) + '"'


def _hex(rgb):
    return "#%02X%02X%02X" % tuple(int(round(max(0.0, min(1.0, c)) * 255)) for c in rgb)


def _xml_escape(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


class Canvas:
    """Tiny scene graph: identical geometry goes to PDF (PyMuPDF) and SVG."""

    def __init__(self, width_pt, height_pt, title=""):
        self.W = float(width_pt)
        self.H = float(height_pt)
        self.doc = pymupdf.open()
        self.page = self.doc.new_page(width=self.W, height=self.H)
        self._registered = set()
        self.svg = []
        self.text_boxes = []  # (label, x0, y0, x1, y1) for the overlap audit
        self.title = title

    def _ensure_font(self, style):
        """Register the Arial file with the page the first time that style is used."""
        if style in self._registered:
            return
        self.page.insert_font(
            fontname=PDF_FONT_NAME[style],
            fontfile=os.path.join(FONT_DIR, FONT_FILES[style]),
        )
        self._registered.add(style)

    # -- primitives ---------------------------------------------------------- #
    def rect(self, x0, y0, x1, y1, fill=None, stroke=None, width=0.6, dashes=None,
             fill_opacity=None):
        if x1 < x0:
            x0, x1 = x1, x0
        if y1 < y0:
            y0, y1 = y1, y0
        self.page.draw_rect(
            pymupdf.Rect(x0, y0, x1, y1),
            color=stroke,
            fill=fill,
            width=width,
            dashes=_dash_pdf(dashes),
            fill_opacity=(1.0 if fill_opacity is None else fill_opacity),
        )
        s = '<rect x="%.3f" y="%.3f" width="%.3f" height="%.3f"' % (x0, y0, x1 - x0, y1 - y0)
        s += ' fill="%s"' % (_hex(fill) if fill is not None else "none")
        if fill is not None and fill_opacity is not None and fill_opacity < 1.0:
            s += ' fill-opacity="%.3f"' % fill_opacity
        if stroke is not None:
            s += ' stroke="%s" stroke-width="%.3f"' % (_hex(stroke), width)
            s += _dash_svg(dashes)
        s += "/>"
        self.svg.append(s)

    def line(self, x0, y0, x1, y1, color=INK, width=0.6, dashes=None, cap=0):
        self.page.draw_line(
            (x0, y0), (x1, y1), color=color, width=width,
            dashes=_dash_pdf(dashes), lineCap=cap,
        )
        capname = {0: "butt", 1: "round", 2: "square"}[cap]
        s = '<line x1="%.3f" y1="%.3f" x2="%.3f" y2="%.3f" stroke="%s" stroke-width="%.3f" stroke-linecap="%s"' % (
            x0, y0, x1, y1, _hex(color), width, capname,
        )
        s += _dash_svg(dashes) + "/>"
        self.svg.append(s)

    def polyline(self, pts, color=None, fill=None, width=0.6, dashes=None, close=False, cap=1):
        self.page.draw_polyline(
            pts, color=color, fill=fill, width=width, dashes=_dash_pdf(dashes),
            lineCap=cap, lineJoin=1, closePath=close,
        )
        pts_s = " ".join("%.3f,%.3f" % (p[0], p[1]) for p in pts)
        tag = "polygon" if close else "polyline"
        s = '<%s points="%s"' % (tag, pts_s)
        s += ' fill="%s"' % (_hex(fill) if fill is not None else "none")
        if color is not None:
            s += ' stroke="%s" stroke-width="%.3f" stroke-linejoin="round"' % (_hex(color), width)
            s += _dash_svg(dashes)
        s += "/>"
        self.svg.append(s)

    def circle(self, cx, cy, r, fill, stroke=None, width=0.6):
        self.page.draw_circle((cx, cy), r, color=stroke, fill=fill, width=width)
        s = '<circle cx="%.3f" cy="%.3f" r="%.3f" fill="%s"' % (cx, cy, r, _hex(fill))
        if stroke is not None:
            s += ' stroke="%s" stroke-width="%.3f"' % (_hex(stroke), width)
        s += "/>"
        self.svg.append(s)

    # -- text --------------------------------------------------------------- #
    def _text_raw(self, x, y, s, size, color, style, rot=0):
        self._ensure_font(style)
        self.page.insert_text(
            (x, y), s, fontsize=size, fontname=PDF_FONT_NAME[style],
            color=color, rotate=rot,
        )
        weight = ' font-weight="bold"' if style in ("bold", "boldital") else ""
        ital = ' font-style="italic"' if style in ("ital", "boldital") else ""
        tr = ""
        if rot:
            tr = ' transform="rotate(%d %.3f %.3f)"' % (-rot, x, y)
        self.svg.append(
            '<text xml:space="preserve" x="%.3f" y="%.3f" font-family="Arial, Helvetica, sans-serif" '
            'font-size="%.3f" fill="%s"%s%s%s>%s</text>'
            % (x, y, size, _hex(color), weight, ital, tr, _xml_escape(s))
        )

    def text(self, x, y, s, size=7.0, color=INK, style="reg", anchor="start",
             rot=0, white_bg=False, label=None):
        """Draw one line of text.  For rot=90 pass the *centre* in x, y and the
        text is centred on that point (reads bottom-to-top)."""
        w = tw(s, size, style)
        if rot:
            # centre on (x, y): baseline sits at x + 0.35*size, text runs upwards
            x_ins = x + 0.35 * size
            y_ins = y + w / 2.0
            if white_bg:
                self.rect(
                    x_ins - 0.80 * size, y_ins - w - 0.6,
                    x_ins + 0.25 * size, y_ins + 0.6,
                    fill=WHITE, stroke=None,
                )
            self._text_raw(x_ins, y_ins, s, size, color, style, rot=90)
            self.text_boxes.append(
                (label or s, x_ins - 0.72 * size, y_ins - w, x_ins + 0.22 * size, y_ins)
            )
            return w
        if anchor == "middle":
            x -= w / 2.0
        elif anchor == "end":
            x -= w
        if white_bg:
            self.rect(x - 0.8, y - 0.80 * size, x + w + 0.8, y + 0.25 * size,
                      fill=WHITE, stroke=None)
        self._text_raw(x, y, s, size, color, style, rot=0)
        self.text_boxes.append((label or s, x, y - 0.78 * size, x + w, y + 0.24 * size))
        return w

    def texts(self, x, y, segs, size=7.0, color=INK, anchor="start", label=None):
        """Rich single line: segs = [(text, style), ...]."""
        widths = [tw(s, size, st) for s, st in segs]
        total = sum(widths)
        if anchor == "middle":
            x -= total / 2.0
        elif anchor == "end":
            x -= total
        cx = x
        for (s, st), w in zip(segs, widths):
            self._text_raw(cx, y, s, size, color, st)
            cx += w
        self.text_boxes.append((label or "".join(s for s, _ in segs), x, y - 0.78 * size,
                                x + total, y + 0.24 * size))
        return total

    # -- output (PeerJ packaging: US Letter page + 3000-px PNG + editable SVG) -- #
    def content_svg(self):
        header = (
            '<?xml version="1.0" encoding="UTF-8"?>\n'
            '<svg xmlns="http://www.w3.org/2000/svg" width="%.3fpt" height="%.3fpt" '
            'viewBox="0 0 %.3f %.3f">\n' % (self.W, self.H, self.W, self.H)
        )
        body = ['<rect x="0" y="0" width="%.3f" height="%.3f" fill="#FFFFFF"/>' % (self.W, self.H)]
        body.extend(self.svg)
        return header + "\n".join(body) + "\n</svg>\n"

    def save(self, stem, out_dir, svg_paths=(), png_width_px=PNG_WIDTH_PX):
        os.makedirs(out_dir, exist_ok=True)
        pdf_path = os.path.join(out_dir, stem + ".pdf")
        png_path = os.path.join(out_dir, stem + ".png")

        self.doc.set_metadata({"title": self.title, "producer": "PyMuPDF (custom scene)"})
        try:
            self.doc.subset_fonts()
        except Exception:
            pass

        # --- US Letter page, 6.5-in artwork centred, margins >= 2.5 cm ------- #
        dx = (LETTER_W - self.W) / 2.0
        dy = (LETTER_H - self.H) / 2.0
        out = pymupdf.open()
        page = out.new_page(width=LETTER_W, height=LETTER_H)
        page.show_pdf_page(
            pymupdf.Rect(dx, dy, dx + self.W, dy + self.H),
            self.doc, 0, keep_proportion=False,
        )
        out.set_metadata({"title": self.title,
                          "producer": "PyMuPDF (custom scene)",
                          "creator": "PeerJ figure packaging"})
        out.save(pdf_path, deflate=True, garbage=3)
        out.close()

        # --- PNG rasterised from the vector PDF, exactly png_width_px wide --- #
        dpi = png_width_px / (self.W / 72.0)
        scale = png_width_px / self.W            # device pixels per PostScript point
        src_doc = pymupdf.open(pdf_path)
        pm = src_doc[0].get_pixmap(matrix=pymupdf.Matrix(scale, scale), alpha=False)
        src_doc.close()
        from PIL import Image
        im = Image.frombytes("RGB", (pm.width, pm.height), pm.samples)
        x0 = int(round(dx * scale))
        y0 = int(round(dy * scale))
        h_px = int(round(self.H * scale))
        x1 = min(im.width, x0 + png_width_px)
        x0 = x1 - png_width_px
        y1 = min(im.height, y0 + h_px)
        crop = im.crop((x0, y0, x1, y1))
        crop.save(png_path, dpi=(dpi, dpi))

        # --- editable SVG (content sized); copies go to the GitHub source ---- #
        svg_text = self.content_svg()
        for extra in svg_paths:
            os.makedirs(os.path.dirname(extra), exist_ok=True)
            with open(extra, "w", encoding="utf-8") as fh:
                fh.write(svg_text)

        return dict(pdf=pdf_path, png=png_path,
                    svg=(svg_paths[0] if svg_paths else None),
                    png_size=(crop.width, crop.height), dpi=round(dpi, 3),
                    content=(self.W, self.H), letter=(LETTER_W, LETTER_H),
                    offset=(dx, dy))


# --------------------------------------------------------------------------- #
# layout audit
# --------------------------------------------------------------------------- #
def boxes_intersect(a, b, pad=0.0):
    return not (
        a[3] + pad <= b[1] or b[3] + pad <= a[1] or a[4] + pad <= b[2] or b[4] + pad <= a[2]
    )


def audit(canvas, name, vlines=(), allow=()):
    """Report text/text overlaps, out-of-page text and text/vertical-line clashes."""
    rep = {"figure": name, "n_text": len(canvas.text_boxes), "overlaps": [],
           "out_of_page": [], "line_crossings": []}
    bx = canvas.text_boxes
    for i in range(len(bx)):
        for j in range(i + 1, len(bx)):
            if boxes_intersect(bx[i], bx[j], pad=-0.35):
                pair = (bx[i][0], bx[j][0])
                if pair in allow or pair[::-1] in allow:
                    continue
                rep["overlaps"].append(pair)
    for lab, x0, y0, x1, y1 in bx:
        if x0 < 0.5 or x1 > canvas.W - 0.5 or y0 < 0.5 or y1 > canvas.H - 0.5:
            rep["out_of_page"].append((lab, round(x0, 2), round(y0, 2), round(x1, 2), round(y1, 2)))
    for lab, x0, y0, x1, y1 in bx:
        for (vx, vy0, vy1, vlab) in vlines:
            if x0 - 0.4 <= vx <= x1 + 0.4 and y0 < vy1 and y1 > vy0:
                rep["line_crossings"].append((lab, vlab))
    return rep


# --------------------------------------------------------------------------- #
# data
# --------------------------------------------------------------------------- #
FAMILIES = [
    dict(
        letter="A",
        family="P1_FHS_fullAA_constant",
        label="FHS constant " + MINUS + " fullAA",
        color=BLUE,
        ci=(0.0165, 0.0442),       # Table 2, current 95 % conditional percentile interval
    ),
    dict(
        letter="B",
        family="P2_FHS_whole_shuffle",
        label="FHS shuffled " + MINUS + " original",
        color=ORANGE,
        ci=(0.0368, 0.0510),
    ),
    dict(
        letter="C",
        family="P3_recentPDB300_fullAA_constant",
        label="recent-PDB constant " + MINUS + " fullAA",
        color=PURPLE,
        ci=(0.0502, 0.0809),
    ),
]


def load_data():
    d1 = pd.read_csv(FIG1_CSV)
    d2 = pd.read_csv(FIG2_CSV)
    assert list(d1.columns) == ["figure", "family", "sample_id", "mean_difference"]
    assert list(d2.columns) == ["figure", "family", "seed", "mean_difference"]
    vals1 = {f["family"]: d1.loc[d1.family == f["family"], "mean_difference"].to_numpy(float)
             for f in FAMILIES}
    vals2 = {f["family"]: d2.loc[d2.family == f["family"]].sort_values("seed")
             for f in FAMILIES}
    return d1, d2, vals1, vals2


# --------------------------------------------------------------------------- #
# Figure 1
# --------------------------------------------------------------------------- #
FIG1_W, FIG1_H = 468.0, 219.0          # 6.5 in x 3.04 in (legend row removed)
F1_LEFT, F1_RIGHT, F1_GAP = 44.0, 6.0, 18.0
F1_TOP, F1_BOT = 29.0, 187.0
F1_PW = (FIG1_W - F1_LEFT - F1_RIGHT - 2 * F1_GAP) / 3.0
F1_X_WIN = (-0.3, 0.3)
F1_Y_TICKS = {  # explicit, computed from the 0.02-nat histogram maxima
    "A": ([0, 30, 60, 90, 120], 130.0),
    "B": ([0, 50, 100, 150], 190.0),
    "C": ([0, 20, 40, 60], 70.0),
}
F1_XTICKS = [-0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3]
BAND_MODE = "under"  # interval band behind the bars; dashed edges + solid mean in front


def fig1_layout(fam, vals, canvas_mid):
    x0 = F1_LEFT + canvas_mid * (F1_PW + F1_GAP)
    return x0, x0 + F1_PW


def draw_figure1(vals1):
    c = Canvas(FIG1_W, FIG1_H, "Figure 1 (revised): saved per-protein / per-chain input contrasts")
    vlines = []

    for idx, fam in enumerate(FAMILIES):
        x = vals1[fam["family"]]
        n = int(x.size)
        x0 = F1_LEFT + idx * (F1_PW + F1_GAP)
        x1 = x0 + F1_PW
        yticks, ymax = F1_Y_TICKS[fam["letter"]]
        color = fam["color"]

        def X(v):
            return x0 + (v - F1_X_WIN[0]) / (F1_X_WIN[1] - F1_X_WIN[0]) * F1_PW

        def Y(v):
            return F1_BOT - v / ymax * (F1_BOT - F1_TOP)

        # ---- panel title + annotation (outside the axes -> never crossed) ----
        letter_w = c.text(x0, 11.5, fam["letter"], size=8.0, style="bold", color=INK,
                          anchor="start", label="title " + fam["letter"])
        title_w = c.text(x0 + letter_w + 4.0, 11.5, fam["label"], size=8.0, color=INK,
                         anchor="start", label="title text " + fam["letter"])
        assert letter_w + 4.0 + title_w <= F1_PW - 2
        ann = "n = %d; full range [%s, %s]" % (n, fmt_num(x.min(), 3), fmt_num(x.max(), 3))
        assert tw(ann, 7.0) <= F1_PW - 2, ann
        c.text(x0, 22.0, ann, size=7.0, color=GRAY, anchor="start", label="annot " + fam["letter"])

        # ---- grid ----
        for t in yticks:
            c.line(x0, Y(t), x1, Y(t), color=GRID, width=0.4)

        # ---- histogram (focused window, 0.02-nat bins) ----
        edges = np.arange(F1_X_WIN[0], F1_X_WIN[1] + 1e-9, 0.02)
        counts, _ = np.histogram(x, bins=edges)
        bw = F1_PW / len(counts)
        mu = float(x.mean())
        ci_lo, ci_hi = fam["ci"]

        if BAND_MODE == "under":
            c.rect(X(ci_lo), F1_TOP, X(ci_hi), F1_BOT, fill=BAND_FILL, stroke=None)
        for k, cnt in enumerate(counts):
            if cnt == 0:
                continue
            c.rect(
                x0 + k * bw + 0.22, Y(cnt), x0 + (k + 1) * bw - 0.22, F1_BOT,
                fill=tint(color, 0.55), stroke=tint(color, 0.85), width=0.30,
            )
        if BAND_MODE == "over":
            c.rect(X(ci_lo), F1_TOP, X(ci_hi), F1_BOT, fill=BAND_FILL, stroke=None)
        # interval edges (thin dashed) and mean (thick solid) -> distinguishable + legend
        c.line(X(ci_lo), F1_TOP, X(ci_lo), F1_BOT, color=BAND_EDGE, width=0.5, dashes=[2.0, 1.6])
        c.line(X(ci_hi), F1_TOP, X(ci_hi), F1_BOT, color=BAND_EDGE, width=0.5, dashes=[2.0, 1.6])
        c.line(X(mu), F1_TOP, X(mu), F1_BOT, color=INK, width=1.15)
        vlines += [(X(ci_lo), F1_TOP, F1_BOT, "CI lo " + fam["letter"]),
                   (X(ci_hi), F1_TOP, F1_BOT, "CI hi " + fam["letter"]),
                   (X(mu), F1_TOP, F1_BOT, "mean " + fam["letter"])]

        # ---- frame + ticks ----
        c.rect(x0, F1_TOP, x1, F1_BOT, fill=None, stroke=FRAME, width=0.6)
        for t in F1_XTICKS:
            c.line(X(t), F1_BOT, X(t), F1_BOT + 2.4, color=FRAME, width=0.5)
            c.text(X(t), F1_BOT + 10.0, fmt_num(t, 1) if t else "0", size=7.0,
                   color=INK, anchor="middle")
        for t in yticks:
            c.line(x0, Y(t), x0 - 2.4, Y(t), color=FRAME, width=0.5)
            c.text(x0 - 3.6, Y(t) + 2.45, "%d" % t, size=7.0, color=INK, anchor="end")
        if idx == 0:
            c.text(11.0, (F1_TOP + F1_BOT) / 2.0, "count", size=7.0, color=INK, rot=90)

        # ---- long-tail inset: full range, log10 count ----
        draw_fig1_inset(c, x0, x, fam, color)

    # ---- shared x label + legend ----
    c.text(FIG1_W / 2.0, 210.0, "saved per-protein (per-chain) effect (nats)",
           size=8.0, color=INK, anchor="middle", label="xlabel")
    # PeerJ compliance: in-figure legend removed; meanings are in the caption.

    rep = audit(c, "Figure 1", vlines=vlines)
    return c, rep


def draw_fig1_inset(c, x0, x, fam, color):
    bx, by, bw, bh = x0 + 3.0, F1_TOP + 4.0, 56.0, 46.0
    c.rect(bx, by, bx + bw, by + bh, fill=WHITE, stroke=(0.55, 0.55, 0.55), width=0.5)
    ax0, ax1 = bx + 5.0, bx + bw - 2.0
    ay_top, ay_bot = by + 2.0, by + 33.0

    lo = round(math.floor(x.min() / 0.2 + 1e-9) * 0.2, 1)
    hi = round(math.ceil(x.max() / 0.2 - 1e-9) * 0.2, 1)
    edges = np.arange(lo, hi + 1e-9, 0.2)
    counts, _ = np.histogram(x, bins=edges)
    loglo, loghi = math.log10(0.5), math.log10(600.0)

    def Ylog(cnt):
        f = (math.log10(cnt) - loglo) / (loghi - loglo)
        return ay_bot - f * (ay_bot - ay_top)

    bwpt = (ax1 - ax0) / len(counts)
    for k, cnt in enumerate(counts):
        if cnt <= 0:
            continue
        c.rect(ax0 + k * bwpt + 0.12, Ylog(cnt), ax0 + (k + 1) * bwpt - 0.12, ay_bot,
               fill=tint(color, 0.62), stroke=None)
    c.line(ax0, ay_bot, ax1, ay_bot, color=FRAME, width=0.5)

    inset_ticks = {
        "A": [(-1.0, "middle"), (0.0, "middle"), (1.0, "middle")],
        "B": [(-0.8, "middle"), (0.0, "middle"), (0.4, "middle")],
        "C": [(0.0, "middle"), (0.5, "middle"), (1.0, "middle")],
    }[fam["letter"]]
    for tv, anchor in inset_ticks:
        tx = ax0 + (tv - lo) / (hi - lo) * (ax1 - ax0)
        c.line(tx, ay_bot, tx, ay_bot + 1.8, color=FRAME, width=0.4)
        c.text(tx, ay_bot + 8.2, fmt_num(tv, 1) if tv else "0", size=7.0,
               color=GRAY, anchor=anchor)
    # inset caption sits below the box, in the empty lower-left corner region
    c.text(bx, by + bh + 8.0, "full range", size=7.0, color=GRAY, label="inset l1")
    c.text(bx, by + bh + 17.0, "log10 count", size=7.0, color=GRAY, label="inset l2")


def draw_fig1_legend(c, baseline):
    t1 = "saved mean (seeds pooled)"
    t2 = "95% percentile interval (Table 2)"
    w1 = 12.0 + 3.0 + tw(t1, 7.0)
    w2 = 14.0 + 3.0 + tw(t2, 7.0)
    gap = 20.0
    total = w1 + gap + w2
    x = (FIG1_W - total) / 2.0
    # mean swatch
    c.line(x + 6.0, baseline - 6.6, x + 6.0, baseline + 1.4, color=INK, width=1.15)
    c.text(x + 15.0, baseline, t1, size=7.0, color=INK)
    x2 = x + w1 + gap
    # interval swatch
    c.rect(x2, baseline - 6.6, x2 + 10.0, baseline + 1.4, fill=BAND_FILL, stroke=None)
    c.line(x2, baseline - 6.6, x2, baseline + 1.4, color=BAND_EDGE, width=0.5, dashes=[2.0, 1.6])
    c.line(x2 + 10.0, baseline - 6.6, x2 + 10.0, baseline + 1.4, color=BAND_EDGE,
           width=0.5, dashes=[2.0, 1.6])
    c.text(x2 + 13.0, baseline, t2, size=7.0, color=INK)


# --------------------------------------------------------------------------- #
# Figure 2
# --------------------------------------------------------------------------- #
FIG2_W, FIG2_H = 468.0, 170.0          # 6.5 in x 2.36 in (legend rows removed)
F2_LEFT, F2_RIGHT = 120.0, 6.0
F2_TOP, F2_BOT = 18.0, 136.0
F2_ROWS = [34.0, 76.0, 118.0]
F2_XLIM = (0.0, 0.095)
F2_XTICKS = [0.0, 0.02, 0.04, 0.06, 0.08]
SHAPES = ["circle", "square", "triangle"]


def draw_marker(c, shape, cx, cy, r, fill, stroke, width=0.7):
    if shape == "circle":
        c.circle(cx, cy, r, fill=fill, stroke=stroke, width=width)
    elif shape == "square":
        c.rect(cx - r, cy - r, cx + r, cy + r, fill=fill, stroke=stroke, width=width)
    elif shape == "triangle":
        pts = [(cx, cy - r * 1.15), (cx + r * 1.12, cy + r * 0.85),
               (cx - r * 1.12, cy + r * 0.85)]
        c.polyline(pts, color=stroke, fill=fill, width=width, close=True)


def draw_figure2(vals1, vals2):
    c = Canvas(FIG2_W, FIG2_H, "Figure 2 (revised): saved seed-mean contrasts, three families")
    plot_w = FIG2_W - F2_LEFT - F2_RIGHT

    def X(v):
        return F2_LEFT + (v - F2_XLIM[0]) / (F2_XLIM[1] - F2_XLIM[0]) * plot_w

    # light vertical grid
    for t in F2_XTICKS[1:]:
        c.line(X(t), F2_TOP, X(t), F2_BOT, color=(0.945, 0.945, 0.945), width=0.5)

    vlines = []
    for idx, fam in enumerate(FAMILIES):
        color = fam["color"]
        y = F2_ROWS[idx]
        sub = vals2[fam["family"]]
        seeds = [int(s) for s in sub["seed"].to_numpy()]
        vals = sub["mean_difference"].to_numpy(float)
        mu = float(vals1[fam["family"]].mean())
        ci_lo, ci_hi = fam["ci"]
        inferred = fam["family"].startswith("P3")   # labels inferred from a frozen loop

        # 95 % conditional percentile interval bar (Table 2) — same grey encoding as Figure 1
        c.rect(X(ci_lo), y - 4.6, X(ci_hi), y + 4.6, fill=BAND_FILL, stroke=None)
        c.line(X(ci_lo), y - 5.0, X(ci_lo), y + 5.0, color=BAND_EDGE, width=0.55)
        c.line(X(ci_hi), y - 5.0, X(ci_hi), y + 5.0, color=BAND_EDGE, width=0.55)
        # family mean tick (solid, dark)
        c.line(X(mu), y - 11.0, X(mu), y + 11.0, color=INK, width=1.15)
        # three saved seed means (shape encodes the seed record)
        for k, (sd, v) in enumerate(zip(seeds, vals)):
            if inferred:
                draw_marker(c, SHAPES[k], X(v), y, 3.1, fill=WHITE, stroke=shade(color, 0.15),
                            width=0.95)
            else:
                draw_marker(c, SHAPES[k], X(v), y, 3.1, fill=color, stroke=WHITE, width=0.7)
        vlines += [(X(ci_lo), y - 11, y + 11, "CI lo " + fam["letter"]),
                   (X(ci_hi), y - 11, y + 11, "CI hi " + fam["letter"]),
                   (X(mu), y - 11, y + 11, "mean " + fam["letter"])]

        # row label (letter bold, name regular); PeerJ: no in-figure notes/legend
        letter_w = tw(fam["letter"], 7.0, "bold")
        name_w = tw(fam["label"], 7.0)
        total_w = letter_w + 3.5 + name_w
        x_lab = F2_LEFT - 6.0 - total_w
        c.text(x_lab, y + 2.45, fam["letter"], size=7.0, style="bold",
               color=INK, anchor="start", label="row " + fam["letter"])
        c.text(x_lab + letter_w + 3.5, y + 2.45, fam["label"], size=7.0,
               color=INK, anchor="start", label="row text " + fam["letter"])
        c.line(F2_LEFT, y, F2_LEFT - 2.4, y, color=FRAME, width=0.5)

    # axes
    c.line(F2_LEFT, F2_BOT, FIG2_W - F2_RIGHT, F2_BOT, color=FRAME, width=0.7)
    c.line(F2_LEFT, F2_TOP, F2_LEFT, F2_BOT, color=FRAME, width=0.7)
    for t in F2_XTICKS:
        c.line(X(t), F2_BOT, X(t), F2_BOT + 2.4, color=FRAME, width=0.5)
        c.text(X(t), F2_BOT + 10.0, fmt_num(t, 2), size=7.0, color=INK, anchor="middle")
    c.text((F2_LEFT + FIG2_W - F2_RIGHT) / 2.0, 160.0, "saved seed-mean effect (nats)",
           size=8.0, color=INK, anchor="middle", label="xlabel")
    # PeerJ compliance: in-figure legend removed; meanings are in the caption.

    rep = audit(c, "Figure 2", vlines=vlines)
    return c, rep


def draw_fig2_legend(c, base1, base2):
    # ---- row 1: filled markers = recorded seed labels ----
    prefix = "saved seed mean (filled = recorded label):"
    items = [("20261023", "circle"), ("20261024", "square"), ("20261025", "triangle")]
    seg_w = [7.6 + tw(s, 7.0) for s, _ in items]
    total1 = tw(prefix, 7.0) + 6.0 + sum(seg_w) + 10.0 * (len(items) - 1)
    x = (FIG2_W - total1) / 2.0
    c.text(x, base1, prefix, size=7.0, color=INK)
    x += tw(prefix, 7.0) + 6.0
    for (s, shp), w in zip(items, seg_w):
        draw_marker(c, shp, x + 3.0, base1 - 2.3, 2.8, fill=shade(INK, 0.1), stroke=WHITE, width=0.6)
        c.text(x + 7.6, base1, s, size=7.0, color=INK)
        x += w + 10.0

    # ---- row 2: hollow markers = inferred labels; band+tick = mean + 95 % CI ----
    t_hollow = "= inferred seed labels (recent-PDB)"
    t_band = "family mean with 95% CI (Table 2)"
    trio_w = 3 * 2.8 * 2 + 8.0
    w_a = trio_w + 4.0 + tw(t_hollow, 7.0)
    w_b = 22.0 + 5.0 + tw(t_band, 7.0)
    gap = 22.0
    total2 = w_a + gap + w_b
    x = (FIG2_W - total2) / 2.0
    for k, shp in enumerate(SHAPES):
        draw_marker(c, shp, x + 3.0 + k * 8.0, base2 - 2.3, 2.8, fill=WHITE,
                    stroke=shade(INK, 0.1), width=0.9)
    c.text(x + trio_w + 1.0, base2, t_hollow, size=7.0, color=INK)
    x2 = x + w_a + gap
    c.rect(x2, base2 - 6.2, x2 + 12.0, base2 + 1.4, fill=BAND_FILL, stroke=None)
    c.line(x2, base2 - 6.6, x2, base2 + 1.8, color=BAND_EDGE, width=0.55)
    c.line(x2 + 12.0, base2 - 6.6, x2 + 12.0, base2 + 1.8, color=BAND_EDGE, width=0.55)
    c.line(x2 + 6.0, base2 - 7.6, x2 + 6.0, base2 + 2.8, color=INK, width=1.15)
    c.text(x2 + 17.0, base2, t_band, size=7.0, color=INK)


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def measure_page(pdf_path):
    """Page size, ink bounding box and four margins of the composed US Letter PDF."""
    doc = pymupdf.open(pdf_path)
    page = doc[0]
    xs, ys = [], []
    for dr in page.get_drawings():
        r = dr["rect"]
        xs += [r.x0, r.x1]
        ys += [r.y0, r.y1]
    for b in page.get_text("dict")["blocks"]:
        for line in b.get("lines", []):
            for span in line["spans"]:
                r = pymupdf.Rect(span["bbox"])
                xs += [r.x0, r.x1]
                ys += [r.y0, r.y1]
    bbox = (min(xs), min(ys), max(xs), max(ys)) if xs else (0.0, 0.0, 0.0, 0.0)
    info = {
        "page_pt": [round(page.rect.width, 2), round(page.rect.height, 2)],
        "ink_bbox_pt": [round(v, 2) for v in bbox],
        "margins_pt": {
            "left": round(bbox[0], 2),
            "right": round(page.rect.width - bbox[2], 2),
            "top": round(bbox[1], 2),
            "bottom": round(page.rect.height - bbox[3], 2),
        },
        "n_vector_drawings": len(page.get_drawings()),
        "n_raster_images": len(page.get_images(full=True)),
        "n_text_spans": sum(len(line["spans"]) for b in page.get_text("dict")["blocks"]
                            for line in b.get("lines", [])),
        "fonts": sorted({s["font"] for b in page.get_text("dict")["blocks"]
                         for line in b.get("lines", []) for s in line["spans"]}),
    }
    doc.close()
    return info


def main():
    import datetime
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(REPO_SOURCE, exist_ok=True)
    d1, d2, vals1, vals2 = load_data()

    c1, rep1 = draw_figure1(vals1)
    c1.title = "Figure 1. Distributions of saved per-protein (per-chain) input contrasts"
    p1 = c1.save("Figure 1", OUT_DIR,
                 svg_paths=(os.path.join(REPO_SOURCE, "Figure1.svg"),))
    c2, rep2 = draw_figure2(vals1, vals2)
    c2.title = "Figure 2. Saved seed-mean contrasts across the three fixed families"
    p2 = c2.save("Figure 2", OUT_DIR,
                 svg_paths=(os.path.join(REPO_SOURCE, "Figure2.svg"),))

    figures = []
    for tag, info in (("Figure 1", p1), ("Figure 2", p2)):
        m = measure_page(info["pdf"])
        margins = m["margins_pt"]
        figures.append({
            "figure": tag,
            "pdf": info["pdf"],
            "png": info["png"],
            "svg": info["svg"],
            "page_pt": m["page_pt"],
            "content_placement_pt": [
                round(info["offset"][0], 2), round(info["offset"][1], 2),
                round(info["offset"][0] + info["content"][0], 2),
                round(info["offset"][1] + info["content"][1], 2),
            ],
            "ink_bbox_pt": m["ink_bbox_pt"],
            "margins_pt": margins,
            "margins_ok_ge_2_5cm": all(v >= MIN_MARGIN_PT - 0.01 for v in margins.values()),
            "vector_drawings": m["n_vector_drawings"],
            "raster_images_in_pdf": m["n_raster_images"],
            "text_spans": m["n_text_spans"],
            "fonts_embedded": m["fonts"],
            "png_size_px": list(info["png_size"]),
            "png_width_ok_3000": info["png_size"][0] == PNG_WIDTH_PX,
            "png_dpi": info["dpi"],
            "audit_text_overlaps": len(rep1["overlaps"]) if tag == "Figure 1" else len(rep2["overlaps"]),
        })

    report = {
        "produced": datetime.datetime.now().isoformat(timespec="seconds"),
        "source_data": {
            "Figure1_data.csv": {"columns_used": ["family", "mean_difference"],
                                 "rows": int(len(d1))},
            "Figure2_data.csv": {"columns_used": ["family", "seed", "mean_difference"],
                                 "rows": int(len(d2))},
            "interval_endpoints": "main-text Table 2 (unchanged)",
        },
        "spec": {
            "pdf_page_pt": [LETTER_W, LETTER_H],
            "content_width_in": 6.5,
            "min_margin_pt": MIN_MARGIN_PT,
            "png_width_px": PNG_WIDTH_PX,
            "png_dpi": round(PNG_WIDTH_PX / 6.5, 3),
        },
        "peerj_in_figure_rules": {
            "figure_title_removed": True,
            "bottom_legend_blocks_removed": True,
            "fig2_inferred_row_note_removed": True,
            "kept_panel_letters_and_family_names": True,
            "kept_axis_titles": True,
            "kept_inset_full_range_log10_count": True,
        },
        "figures": figures,
        "layout_audit_figure1": rep1,
        "layout_audit_figure2": rep2,
    }
    report_path = os.path.join(REPO_SOURCE, "build_report_peerj.json")
    with open(report_path, "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print(json.dumps(report, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
