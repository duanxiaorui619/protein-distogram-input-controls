"""Native vector canvas, adapted from the archived historical figure source."""
import math
import os
import json

import numpy as np
import pymupdf

# --------------------------------------------------------------------------- #
# paths
# --------------------------------------------------------------------------- #
LETTER_W, LETTER_H = 612.0, 792.0
MIN_MARGIN_PT = 70.87
PNG_WIDTH_PX = 3000

FONT_DIR = os.environ.get("FIGURE_FONT_DIR", os.path.join(os.environ.get("WINDIR", "."), "Fonts"))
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

    # -- output (historical packaging: US Letter page + 3000-px PNG + editable SVG) -- #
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
                          "creator": "historical figure packaging"})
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


