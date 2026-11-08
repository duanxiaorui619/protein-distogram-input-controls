"""MREV1 stage B1: build final DOCX files (real tables, keep-with-next headings, non-splitting rows,
figures adjacent to captions, page numbers, optional line numbering)."""
import json
import re
from pathlib import Path

from docx import Document
from docx.shared import Pt, Inches
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

PROJ = Path(r'C:\\Users\\LENOVO\\Documents\\ChatGPT\\proj')
WORK = PROJ / 'work' / 'protein_distance_study' / 'MINT_20261107_INTEGRATED_PORTABLE'
CUR = WORK / 'current'
MD = CUR / '02_paper'
DOCS = MD / 'docs'
DOCS.mkdir(parents=True, exist_ok=True)
FIG = CUR / 't3' / 'figures'
MAIN_FIGS = {1: FIG / 'main' / 'Figure1_integrated.png', 2: FIG / 'main' / 'Figure2_integrated.png'}
SUPP_FIGS = {1: FIG / 'supp' / 'FigureS1_integrated.png', 2: FIG / 'supp' / 'FigureS2_integrated.png',
             3: FIG / 'supp' / 'FigureS3_integrated.png', 4: FIG / 'supp' / 'FigureS4_integrated.png'}


def parse_md(text):
    blocks, i, lines = [], 0, text.splitlines()
    while i < len(lines):
        line = lines[i]
        if line.startswith('|') and i + 1 < len(lines) and re.match(r'^\|[\s:|-]+\|$', lines[i + 1].strip()):
            rows = []
            while i < len(lines) and lines[i].startswith('|'):
                if not re.match(r'^\|[\s:|-]+\|$', lines[i].strip()):
                    rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')])
                i += 1
            blocks.append(('table', rows)); continue
        if line.startswith('#'):
            blocks.append(('h%d' % min(len(line) - len(line.lstrip('#')), 3), line.lstrip('#').strip()))
        elif not line.strip():
            blocks.append(('blank', ''))
        elif line.startswith('> '):
            blocks.append(('quote', line[2:].strip()))
        elif re.match(r'^[*-] ', line.strip()):
            blocks.append(('bullet', line.strip()[2:].strip()))
        else:
            blocks.append(('p', line.strip()))
        i += 1
    merged = []
    for k, v in blocks:
        if k == 'p' and merged and merged[-1][0] == 'p':
            merged[-1] = ('p', merged[-1][1] + ' ' + v)
        else:
            merged.append((k, v))
    return merged


def add_runs(p, text, size, bold=False, italic=False):
    pos = 0
    for m in re.finditer(r'\*\*(.+?)\*\*|\*(.+?)\*', text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()]); r.font.size = Pt(size); r.bold = bold; r.italic = italic
        seg = m.group(1) if m.group(1) is not None else m.group(2)
        r = p.add_run(seg); r.font.size = Pt(size); r.bold = m.group(1) is not None; r.italic = m.group(2) is not None
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:]); r.font.size = Pt(size); r.bold = bold; r.italic = italic


def section(page, line_numbers):
    page.page_width = Inches(8.27); page.page_height = Inches(11.69)
    page.left_margin = page.right_margin = Inches(0.85)
    page.top_margin = page.bottom_margin = Inches(0.75)
    if line_numbers:
        ln = OxmlElement('w:lnNumType'); ln.set(qn('w:countBy'), '1'); ln.set(qn('w:restart'), 'continuous')
        page._sectPr.append(ln)
    par = page.footer.paragraphs[0]; par.alignment = 1
    run = par.add_run()
    f1 = OxmlElement('w:fldChar'); f1.set(qn('w:fldCharType'), 'begin')
    it = OxmlElement('w:instrText'); it.set(qn('xml:space'), 'preserve'); it.text = 'PAGE'
    f2 = OxmlElement('w:fldChar'); f2.set(qn('w:fldCharType'), 'end')
    for e in (f1, it, f2):
        run._r.append(e)


def keep_next(p):
    p.paragraph_format.keep_with_next = True


def add_table(doc, rows, size=8.2):
    ncol = max(len(r) for r in rows)
    t = doc.add_table(rows=0, cols=ncol); t.style = 'Table Grid'; t.autofit = True
    lens = [1] * ncol
    for r in rows:
        for ci in range(ncol):
            lens[ci] = max(lens[ci], min(len(r[ci]) if ci < len(r) else 0, 90))
    widths = [Inches(6.55 * x / sum(lens)) for x in lens]
    for ri, r in enumerate(rows):
        cells = t.add_row().cells
        tr = cells[0]._tc.getparent()
        trPr = OxmlElement('w:trPr')
        trPr.append(OxmlElement('w:cantSplit'))
        if ri == 0:
            trPr.append(OxmlElement('w:tblHeader'))
        tr.insert(0, trPr)
        for ci in range(ncol):
            p = cells[ci].paragraphs[0]
            add_runs(p, r[ci] if ci < len(r) else '', size, bold=(ri == 0))
            p.paragraph_format.space_after = Pt(0)
    for ci in range(ncol):
        for cell in t.columns[ci].cells:
            cell.width = widths[ci]
    doc.add_paragraph()


def build(md_path, out, figmap, line_numbers):
    doc = Document()
    doc.styles['Normal'].font.name = 'Calibri'
    doc.styles['Normal'].font.size = Pt(10.5)
    section(doc.sections[0], line_numbers)
    blocks = parse_md(Path(md_path).read_text(encoding='utf-8'))
    for kind, payload in blocks:
        if kind == 'h1':
            add_runs(doc.add_paragraph(), payload, 16, bold=True)
        elif kind == 'h2':
            p = doc.add_paragraph(); add_runs(p, payload, 13, bold=True)
            p.paragraph_format.space_before = Pt(8); keep_next(p)
        elif kind == 'h3':
            m = re.match(r'^Figure (\d+)\.', payload)
            if m and int(m.group(1)) in figmap:
                doc.add_picture(str(figmap[int(m.group(1))]), width=Inches(6.3))
                pic_par = doc.paragraphs[-1]; pic_par.alignment = 1
                keep_next(pic_par)
            p = doc.add_paragraph(); add_runs(p, payload, 11, bold=True)
            p.paragraph_format.space_before = Pt(6); keep_next(p)
        elif kind == 'blank':
            continue
        elif kind == 'quote':
            p = doc.add_paragraph(); p.paragraph_format.left_indent = Inches(0.25)
            add_runs(p, payload, 10, italic=True)
        elif kind == 'bullet':
            add_runs(doc.add_paragraph(style='List Bullet'), payload, 10.5)
        elif kind == 'table':
            add_table(doc, payload)
        else:
            m = re.match(r'^\*\*Supplementary Figure (S?\d+)\.\*\*', payload)
            if m and int(m.group(1).lstrip('S')) in figmap:
                doc.add_picture(str(figmap[int(m.group(1).lstrip('S'))]), width=Inches(6.2))
                pic_par = doc.paragraphs[-1]; pic_par.alignment = 1
                keep_next(pic_par)
            p = doc.add_paragraph(); add_runs(p, payload, 10.5)
    doc.save(str(out))
    d2 = Document(str(out))
    return dict(docx=str(out), paragraphs=len(d2.paragraphs), tables=len(d2.tables), images=len(d2.inline_shapes))


def main():
    out = {}
    for stem, figs in (('MAIN_MANUSCRIPT_INTEGRATED', MAIN_FIGS),
                       ('SUPPLEMENT_INTEGRATED', SUPP_FIGS),
                       ('TABLES_INTEGRATED', {})):
        for variant, ln in (('', False), ('_LINENO', True)):
            out[stem + variant] = build(MD / (stem + '.md'), DOCS / (stem + variant + '.docx'), figs, ln)
    (CUR / 't5' / 'DOCX_BUILD.json').write_text(json.dumps(out, indent=2), encoding='utf-8')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
