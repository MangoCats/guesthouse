"""Corner-stake sheet: out/cmu_stakes.svg (+ .pdf), 11x17 landscape, and
out/cmu_tape_distances.odt (corner-to-corner tape table, Letter landscape).

    python cmu/gen_stakes.py        (also run by cmu/gen_cmu.py)

Every stake is the exact intersection of two extended STUCCO faces of the
current design (design.CORNER_STAKES).  It also reports how far each stake moved from the same
intersection on the as-drawn PDF footprint (pdf_asdrawn.py).
"""
from __future__ import annotations

import datetime
import math
import os
import subprocess
import sys
import zipfile
from html import escape
from xml.sax.saxutils import escape as xesc

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                          # noqa: E402
import pdf_asdrawn                                     # noqa: E402
from cmu_model import Line, Model, fmt_fi              # noqa: E402
from gen_cmu import offset_outline                     # noqa: E402

OUT = os.path.join(HERE, 'out')
W_IN, H_IN = 17.0, 11.0          # sheet, inches
U = 100.0                        # SVG units per sheet inch
SCALE = 3 / 16 / 12              # 3/16" = 1'-0"  (sheet in per real in)
K = SCALE * U                    # SVG units per real inch


def stakes(m: Model, n: float):
    return {sid: m.wall_intersection(a, b, n)
            for sid, _, a, b in design.CORNER_STAKES}


def nearest_face_point(m: Model, ref, target, n):
    """Point on the actual wall face (at offset n) that the extension starts from."""
    if '@' in ref:
        return m.face_line(ref, n)[0]
    s0, s1 = m.face_s(ref, n)
    ends = [m.pt(ref, s0, n), m.pt(ref, s1, n)]
    return min(ends, key=lambda p: math.dist(p, target))


def git_rev():
    try:
        rev = subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], cwd=HERE,
                             capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(['git', 'status', '--porcelain', '--', '.'],
                               cwd=HERE, capture_output=True, text=True).stdout
        dirty = any(ln[3:].startswith(('cmu/design.py', 'design.py', 'cmu/cmu_model'))
                    for ln in dirty.splitlines())
        return rev + (' + uncommitted design edits' if dirty else '')
    except OSError:
        return 'unknown'


def build(m: Model) -> str:
    env = design.INSUL_T + design.STUCCO_T
    stc = stakes(m, -env)                          # stucco face only
    ref = design.CORNER_STAKE_REF
    ids = [s[0] for s in design.CORNER_STAKES]
    desc = {s[0]: s[1] for s in design.CORNER_STAKES}
    pdf = Model(pdf_asdrawn)
    pdf_stc = stakes(pdf, -env)
    sw = ids[-1]                                   # ST9, held fixed for "moved"

    # plan placement
    xs = [p[0] for p in stc.values()]
    ys = [p[1] for p in stc.values()]
    px0, py0, pw, ph = 50, 110, 880, 900           # plan box on the sheet
    cx, cy = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
    ox, oy = px0 + pw / 2 - cx * K, py0 + ph / 2 + cy * K

    def P(p):
        return f'{ox + p[0] * K:.2f},{oy - p[1] * K:.2f}'

    def XY(p):
        return ox + p[0] * K, oy - p[1] * K

    o = []
    add = o.append

    def text(x, y, s, size=11, anchor='start', weight='normal', fill='#111'):
        add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" text-anchor="{anchor}" '
            f'font-weight="{weight}" fill="{fill}">{escape(s)}</text>')

    def ring(n_out, n_in, fill, sw_=0.5):
        d = ''
        for r in (offset_outline(m, n_out), offset_outline(m, n_in)):
            d += 'M' + ' L'.join(P(p) for p in r) + ' Z '
        add(f'<path d="{d}" fill="{fill}" fill-rule="evenodd" stroke="#444" '
            f'stroke-width="{sw_}"/>')

    add(f'<rect width="100%" height="100%" fill="#fff"/>')
    add(f'<rect x="20" y="20" width="{W_IN * U - 40}" height="{H_IN * U - 40}" '
        'fill="none" stroke="#000" stroke-width="2"/>')
    text(40, 60, 'CORNER STAKE LOCATIONS  -  CMU design', 26, weight='bold')
    text(40, 86, f'11910 Hood Landing Rd ADU  |  cmu/design.py @ {git_rev()}  |  '
         f'{datetime.date.today().isoformat()}  |  plan 3/16" = 1\'-0" on 11x17',
         12, fill='#444')

    # building: stucco + insulation ring, block wall band
    ring(-env, -design.INSUL_T, '#9e9e9e', 0.3)
    ring(-design.INSUL_T, 0.0, '#f7c6d9', 0.3)
    ring(0.0, m.t, '#d4d4d4', 0.7)

    # extension lines (stucco face): actual stucco face -> stake
    for sid, _, a, b in design.CORNER_STAKES:
        for r in (a, b):
            q = nearest_face_point(m, r, stc[sid], -env)
            if math.dist(q, stc[sid]) > 0.5:
                add(f'<polyline points="{P(q)} {P(stc[sid])}" fill="none" '
                    'stroke="#1f6fd1" stroke-width="1" stroke-dasharray="5 3"/>')

    # stakes
    for sid in ids:
        x, y = XY(stc[sid])
        add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#c00"/>')
        # label pushed away from the building centroid
        dx, dy = stc[sid][0] - cx, stc[sid][1] - cy
        d = math.hypot(dx, dy) or 1
        lx, ly = x + 26 * dx / d, y - 26 * dy / d
        text(lx, ly + 5, sid, 15, anchor='middle', weight='bold',
             fill='#c00' if sid != ref else '#000')
    xr, yr = XY(stc[ref])
    text(xr, yr + 44, 'REFERENCE (0,0)', 11, anchor='middle', weight='bold')

    # north arrow + scale bar
    ax, ay = px0 + 30, py0 + 40
    add(f'<path d="M{ax},{ay - 30} l10,28 l-10,-8 l-10,8 z" fill="#333"/>')
    text(ax, ay + 14, 'PLAN N', 10, anchor='middle')
    text(ax, ay + 26, '(sheet axes)', 9, anchor='middle', fill='#555')
    sx, sy = px0 + 20, py0 + ph - 10
    for i in range(4):
        add(f'<rect x="{sx + i * 60 * K:.1f}" y="{sy}" width="{60 * K:.1f}" height="6" '
            f'fill="{"#333" if i % 2 == 0 else "#fff"}" stroke="#333" stroke-width="0.6"/>')
    text(sx, sy - 4, "0", 10, anchor='middle')
    text(sx + 240 * K, sy - 4, "20'", 10, anchor='middle')

    # ---------------- tables
    tx = 960
    y = 130

    def row(cells, widths, yy, size=11, weight='normal', fill='#111'):
        xx = tx
        for c, w in zip(cells, widths):
            text(xx, yy, str(c), size, weight=weight, fill=fill)
            xx += w

    def rel(pts, sid):
        r = pts[ref]
        return pts[sid][0] - r[0], pts[sid][1] - r[1]

    text(tx, y, f'STUCCO FACE ({design.INSUL_T:g}" insulation + '
         f'{design.STUCCO_T:g}" stucco = {env:g}" outside block): from {ref}',
         15, weight='bold')
    y += 20
    Wd = [42, 330, 110, 110, 110]
    row(['', 'location (stucco-face extensions)', 'dx (E)', 'dy (N)', 'moved*'],
        Wd, y, 10.5, 'bold')
    y += 16
    for sid in ids:
        dx, dy = rel(stc, sid)
        mv = (stc[sid][0] - stc[sw][0] - (pdf_stc[sid][0] - pdf_stc[sw][0]),
              stc[sid][1] - stc[sw][1] - (pdf_stc[sid][1] - pdf_stc[sw][1]))
        mv = tuple(round(v, 1) + 0.0 for v in mv)          # no '-0.0'
        mvs = '-' if math.hypot(*mv) < 0.05 else f'{mv[0]:+.1f}, {mv[1]:+.1f}"'
        row([sid, desc[sid], fmt_fi(dx), fmt_fi(dy), mvs], Wd, y, 11,
            fill='#000' if sid == ref else '#111')
        y += 16
    y += 18

    text(tx, y, 'TAPE DISTANCES, corner to corner (stucco face)', 15,
         weight='bold')
    y += 16
    text(tx, y, 'bold = adjacent corners (perimeter)', 10, fill='#555')
    y += 18
    cw = 74
    row([''] + ids, [44] + [cw] * len(ids), y, 10.5, 'bold')
    y += 4
    nbr = {frozenset(pr) for pr in zip(ids, ids[1:] + ids[:1])}
    for i, a in enumerate(ids):
        y += 16
        if i % 2 == 0:
            add(f'<rect x="{tx - 4}" y="{y - 12}" width="{44 + cw * len(ids)}" '
                'height="16" fill="#eef3fb"/>')
        text(tx, y, a, 10.5, weight='bold')
        for j, b in enumerate(ids):
            v = '-' if a == b else fmt_fi(math.dist(stc[a], stc[b]))
            text(tx + 44 + j * cw, y, v, 10,
                 weight='bold' if frozenset((a, b)) in nbr else 'normal')
    y += 30

    notes = [
        'Each stake is the exact intersection of the two extended STUCCO faces',
        'named (dashed blue). ST1, ST2, ST4 and ST5 are virtual corners off',
        'the curved / cast walls.',
        f'Block face is {env:g}" inside the stucco face; footing edge is '
        f'{8 - env:g}" outside it.',
        'dx / dy are SHEET axes (plan north = along the west wall), not true',
        'north: orient on site from the site plan / survey.',
        'Tape distances: set any stake by swinging arcs from two set stakes.',
        f'* moved: change vs. the same intersection on the IFP 11.29.2026',
        f'footprint (stucco face), {sw} held fixed (x E, y N, inches).',
        'Generated from cmu/design.py by cmu/gen_stakes.py; regenerate after',
        'design changes and verify before staking.',
    ]
    text(tx, y, 'NOTES', 13, weight='bold')
    y += 16
    for ln in notes:
        text(tx, y, ln, 10.5, fill='#333')
        y += 14

    body = '\n'.join(o)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W_IN}in" height="{H_IN}in" '
            f'viewBox="0 0 {W_IN * U:.0f} {H_IN * U:.0f}" '
            'font-family="Segoe UI, Helvetica, Arial, sans-serif">\n' + body + '\n</svg>\n')


def build_odt_content(m: Model):
    """content.xml for the tape-distance table (stucco face)."""
    env = design.INSUL_T + design.STUCCO_T
    stc = stakes(m, -env)
    ids = [s[0] for s in design.CORNER_STAKES]
    desc = {s[0]: s[1] for s in design.CORNER_STAKES}
    nbr = {frozenset(pr) for pr in zip(ids, ids[1:] + ids[:1])}

    def para(txt, style='P'):
        return f'<text:p text:style-name="{style}">{xesc(txt)}</text:p>'

    def cell(txt, cstyle='Cell', pstyle='TC'):
        return (f'<table:table-cell table:style-name="{cstyle}" office:value-type="string">'
                f'{para(txt, pstyle)}</table:table-cell>')

    rows = []
    rows.append('<table:table-header-rows><table:table-row>'
                + cell('', 'Head', 'TH')
                + ''.join(cell(b, 'Head', 'TH') for b in ids)
                + '</table:table-row></table:table-header-rows>')
    for a in ids:
        r = cell(a, 'Head', 'TH')
        for b in ids:
            if a == b:
                r += cell('-', 'Diag', 'TC')
            else:
                v = fmt_fi(math.dist(stc[a], stc[b]))
                r += cell(v, 'Cell', 'TB' if frozenset((a, b)) in nbr else 'TC')
        rows.append(f'<table:table-row>{r}</table:table-row>')

    legend = ''.join(f'<text:p text:style-name="Small">{xesc(f"{i}: {desc[i]}")}</text:p>'
                     for i in ids)
    body = (
        para('Corner stake tape distances (stucco face)', 'Title')
        + para(f'11910 Hood Landing Rd ADU  |  cmu/design.py @ {git_rev()}  |  '
               f'{datetime.date.today().isoformat()}', 'Sub')
        + '<table:table table:name="TapeDistances" table:style-name="Tbl">'
        + '<table:table-column table:style-name="ColId"/>'
        + f'<table:table-column table:style-name="ColD" '
          f'table:number-columns-repeated="{len(ids)}"/>'
        + ''.join(rows) + '</table:table>'
        + para('Bold = adjacent corners (perimeter). Each corner is the exact '
               f'intersection of two extended stucco faces ({design.INSUL_T:g}" '
               f'insulation + {design.STUCCO_T:g}" stucco = {env:g}" outside the '
               'block face). Same points as out/cmu_stakes.pdf; regenerate with '
               'python cmu/gen_cmu.py after design changes.', 'Note')
        + legend)
    return ('<?xml version="1.0" encoding="UTF-8"?>\n'
            '<office:document-content '
            'xmlns:office="urn:oasis:names:tc:opendocument:xmlns:office:1.0" '
            'xmlns:style="urn:oasis:names:tc:opendocument:xmlns:style:1.0" '
            'xmlns:text="urn:oasis:names:tc:opendocument:xmlns:text:1.0" '
            'xmlns:table="urn:oasis:names:tc:opendocument:xmlns:table:1.0" '
            'xmlns:fo="urn:oasis:names:tc:opendocument:xmlns:xsl-fo-compatible:1.0" '
            'office:version="1.3"><office:automatic-styles>'
            '<style:style style:name="Tbl" style:family="table">'
            '<style:table-properties style:width="9.7in" table:align="center" '
            'fo:margin-top="0.12in" fo:margin-bottom="0.12in"/></style:style>'
            '<style:style style:name="ColId" style:family="table-column">'
            '<style:table-column-properties style:column-width="0.7in"/></style:style>'
            '<style:style style:name="ColD" style:family="table-column">'
            '<style:table-column-properties style:column-width="1.0in"/></style:style>'
            '<style:style style:name="Head" style:family="table-cell">'
            '<style:table-cell-properties fo:background-color="#dde6f3" '
            'fo:border="0.5pt solid #555555" fo:padding="0.04in"/></style:style>'
            '<style:style style:name="Cell" style:family="table-cell">'
            '<style:table-cell-properties fo:border="0.5pt solid #555555" '
            'fo:padding="0.04in"/></style:style>'
            '<style:style style:name="Diag" style:family="table-cell">'
            '<style:table-cell-properties fo:background-color="#eeeeee" '
            'fo:border="0.5pt solid #555555" fo:padding="0.04in"/></style:style>'
            '</office:automatic-styles><office:body><office:text>'
            + body + '</office:text></office:body></office:document-content>')


ODT_STYLES = (
    '<?xml version="1.0" encoding="UTF-8"?>\n'
    '<office:document-styles '
    'xmlns:office="urn:oasis:names:tc:opendocument:xmlns:office:1.0" '
    'xmlns:style="urn:oasis:names:tc:opendocument:xmlns:style:1.0" '
    'xmlns:text="urn:oasis:names:tc:opendocument:xmlns:text:1.0" '
    'xmlns:fo="urn:oasis:names:tc:opendocument:xmlns:xsl-fo-compatible:1.0" '
    'office:version="1.3"><office:styles>'
    '<style:default-style style:family="paragraph"><style:text-properties '
    'style:font-name="Arial" fo:font-family="Arial" fo:font-size="10pt"/>'
    '</style:default-style>'
    + ''.join(
        f'<style:style style:name="{n}" style:family="paragraph">'
        f'<style:paragraph-properties {pp}/><style:text-properties {tp}/></style:style>'
        for n, pp, tp in (
            ('P', '', ''),
            ('Title', 'fo:margin-bottom="0.04in"', 'fo:font-size="16pt" fo:font-weight="bold"'),
            ('Sub', 'fo:margin-bottom="0.06in"', 'fo:font-size="9pt" fo:color="#555555"'),
            ('TH', 'fo:text-align="center"', 'fo:font-size="11pt" fo:font-weight="bold"'),
            ('TC', 'fo:text-align="center"', 'fo:font-size="11pt"'),
            ('TB', 'fo:text-align="center"', 'fo:font-size="11pt" fo:font-weight="bold"'),
            ('Note', 'fo:margin-top="0.06in"', 'fo:font-size="9pt"'),
            ('Small', '', 'fo:font-size="8.5pt" fo:color="#333333"'),
        ))
    + '</office:styles><office:automatic-styles>'
    '<style:page-layout style:name="Landscape"><style:page-layout-properties '
    'fo:page-width="11in" fo:page-height="8.5in" style:print-orientation="landscape" '
    'fo:margin-top="0.5in" fo:margin-bottom="0.5in" fo:margin-left="0.6in" '
    'fo:margin-right="0.6in"/></style:page-layout></office:automatic-styles>'
    '<office:master-styles><style:master-page style:name="Standard" '
    'style:page-layout-name="Landscape"/></office:master-styles>'
    '</office:document-styles>')

ODT_MANIFEST = (
    '<?xml version="1.0" encoding="UTF-8"?>\n'
    '<manifest:manifest xmlns:manifest="urn:oasis:names:tc:opendocument:xmlns:manifest:1.0" '
    'manifest:version="1.3">'
    '<manifest:file-entry manifest:full-path="/" manifest:version="1.3" '
    'manifest:media-type="application/vnd.oasis.opendocument.text"/>'
    '<manifest:file-entry manifest:full-path="content.xml" manifest:media-type="text/xml"/>'
    '<manifest:file-entry manifest:full-path="styles.xml" manifest:media-type="text/xml"/>'
    '</manifest:manifest>')


def write_odt(m: Model, path):
    with zipfile.ZipFile(path, 'w') as z:
        # ODF: 'mimetype' must be the first entry, stored uncompressed
        z.writestr(zipfile.ZipInfo('mimetype'), 'application/vnd.oasis.opendocument.text',
                   compress_type=zipfile.ZIP_STORED)
        for name, data in (('META-INF/manifest.xml', ODT_MANIFEST),
                           ('styles.xml', ODT_STYLES),
                           ('content.xml', build_odt_content(m))):
            z.writestr(name, data, compress_type=zipfile.ZIP_DEFLATED)


def write(m: Model | None = None):
    m = m or Model(design)
    os.makedirs(OUT, exist_ok=True)
    svg_path = os.path.join(OUT, 'cmu_stakes.svg')
    with open(svg_path, 'w', encoding='utf-8') as f:
        f.write(build(m))
    try:
        import fitz                                    # PyMuPDF, optional
        with fitz.open(svg_path) as d:
            pdf = d.convert_to_pdf()
        with open(os.path.join(OUT, 'cmu_stakes.pdf'), 'wb') as f:
            f.write(pdf)
    except ImportError:
        pass
    write_odt(m, os.path.join(OUT, 'cmu_tape_distances.odt'))
    return svg_path


if __name__ == '__main__':
    print('wrote', write())
