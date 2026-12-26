"""Corner-stake sheet: out/cmu2_stakes.svg (+ .pdf), 11x17 landscape, and
out/cmu2_tape_distances.pdf (corner-to-corner tape table, Letter landscape).

    python cmu2/gen_stakes.py        (also run by cmu2/gen_cmu2.py)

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
from html import escape

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                          # noqa: E402
import pdf_asdrawn                                     # noqa: E402
from cmu2_model import Line, Model, fmt_fi              # noqa: E402
from gen_cmu2 import offset_outline                     # noqa: E402

OUT = os.path.join(HERE, 'out')
W_IN, H_IN = 17.0, 11.0          # sheet, inches
U = 100.0                        # SVG units per sheet inch
SCALE = 3 / 16 / 12              # 3/16" = 1'-0"  (sheet in per real in)
K = SCALE * U                    # SVG units per real inch


def stakes(m: Model, n: float, walls=None):
    """walls: stake id -> (ref_a, ref_b) in place of the design's"""
    return {sid: m.wall_intersection(*(walls or {}).get(sid, (a, b)), n)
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
        dirty = any(ln[3:].startswith(('cmu2/design.py', 'design.py', 'cmu2/cmu2_model'))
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
    pdf_stc = stakes(pdf, -env, pdf_asdrawn.STAKE_WALLS)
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
    text(40, 60, 'CORNER STAKE LOCATIONS  -  CMU2 design', 26, weight='bold')
    text(40, 86, f'11910 Hood Landing Rd ADU  |  cmu2/design.py @ {git_rev()}  |  '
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
        'named (dashed blue): the finished corners; no curved walls.',
        f'Block face is {env:g}" inside the stucco face; the slab edge is '
        'flush with the block.',
        'dx / dy are SHEET axes (plan north = along the west wall), not true',
        'north: orient on site from the site plan / survey.',
        'Tape distances: set any stake by swinging arcs from two set stakes.',
        f'* moved: change vs. the same intersection on the IFP 11.29.2026',
        f'outline (stucco face), {sw} held fixed (x E, y N, inches).',
        'Generated from cmu2/design.py by cmu2/gen_stakes.py; regenerate after',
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


def write_tape_pdf(m: Model, path: str):
    """Corner-to-corner tape-distance table (stucco face): 11 x 8.5 in
    landscape PDF, drawn directly with PyMuPDF (built-in Helvetica)."""
    import fitz                                        # PyMuPDF
    env = design.INSUL_T + design.STUCCO_T
    stc = stakes(m, -env)
    ids = [s[0] for s in design.CORNER_STAKES]
    desc = {s[0]: s[1] for s in design.CORNER_STAKES}
    nbr = {frozenset(pr) for pr in zip(ids, ids[1:] + ids[:1])}
    REG, BOLD = 'helv', 'hebo'
    doc = fitz.open()
    pg = doc.new_page(width=11 * 72, height=8.5 * 72)

    def text(x, y, s, size=10.5, font=REG, anchor='start', color=(0.07, 0.07, 0.07)):
        if anchor == 'middle':
            x -= fitz.get_text_length(s, fontname=font, fontsize=size) / 2
        pg.insert_text((x, y), s, fontname=font, fontsize=size, color=color)

    def box(x, y, w, h, fill):
        pg.draw_rect(fitz.Rect(x, y, x + w, y + h), color=(0.33, 0.33, 0.33),
                     fill=fill, width=0.5)

    blue, grey, white = (0.87, 0.90, 0.95), (0.93, 0.93, 0.93), (1, 1, 1)
    cw0, cw, rh = 50, 72, 27
    x0 = (pg.rect.width - cw0 - cw * len(ids)) / 2
    text(x0, 52, 'Corner stake tape distances (stucco face)', 17, BOLD)
    text(x0, 70, f'11910 Hood Landing Rd ADU  |  cmu2/design.py @ {git_rev()}  |  '
         f'{datetime.date.today().isoformat()}', 9, color=(0.33, 0.33, 0.33))
    ty = 86
    box(x0, ty, cw0, rh, blue)
    for j, b in enumerate(ids):
        box(x0 + cw0 + j * cw, ty, cw, rh, blue)
        text(x0 + cw0 + j * cw + cw / 2, ty + 17.5, b, 11, BOLD, 'middle')
    for i, a in enumerate(ids):
        yy = ty + (i + 1) * rh
        box(x0, yy, cw0, rh, blue)
        text(x0 + cw0 / 2, yy + 17.5, a, 11, BOLD, 'middle')
        for j, b in enumerate(ids):
            cx_ = x0 + cw0 + j * cw
            box(cx_, yy, cw, rh, grey if a == b else white)
            v = '-' if a == b else fmt_fi(math.dist(stc[a], stc[b]))
            text(cx_ + cw / 2, yy + 17.5, v, 10.5,
                 BOLD if frozenset((a, b)) in nbr else REG, 'middle')
    y = ty + (len(ids) + 1) * rh + 26
    for ln in ('Bold = adjacent corners (perimeter). Each corner is the exact intersection of '
               'two extended stucco faces',
               f'({design.INSUL_T:g}" insulation + {design.STUCCO_T:g}" stucco = {env:g}" '
               'outside the block face). Same points as out/cmu2_stakes.pdf; regenerate with '
               'python cmu2/gen_cmu2.py.'):
        text(x0, y, ln, 9, color=(0.2, 0.2, 0.2))
        y += 12.5
    y += 10
    y_desc = y
    for sid in ids:                                    # single column, left side
        text(x0, y, f'{sid}: {desc[sid]}', 9, color=(0.2, 0.2, 0.2))
        y += 13

    # ---- small outline diagram, lower right (fits the free area)
    x_table_r = x0 + cw0 + cw * len(ids)
    rx0, rx1 = x0 + 300, x_table_r                     # right of the descriptions
    ry0, ry1 = y_desc - 14, pg.rect.height - 24
    outline = offset_outline(m, -env)
    pts = outline + list(stc.values())
    mnx, mxx = min(p[0] for p in pts), max(p[0] for p in pts)
    mny, mxy = min(p[1] for p in pts), max(p[1] for p in pts)
    pad = 16                                           # room for ST labels
    k = min((rx1 - rx0 - 2 * pad) / (mxx - mnx), (ry1 - ry0 - 2 * pad) / (mxy - mny))
    ox_ = rx1 - pad - mxx * k                          # right-aligned
    oy_ = (ry0 + ry1) / 2 + (mny + mxy) / 2 * k        # vertically centered

    def T(p):
        return fitz.Point(ox_ + p[0] * k, oy_ - p[1] * k)

    pg.draw_polyline([T(p) for p in outline] + [T(outline[0])],
                     color=(0.25, 0.25, 0.25), fill=(0.93, 0.93, 0.93), width=0.7)
    for sid, _, a_, b_ in design.CORNER_STAKES:
        for r in (a_, b_):
            q = nearest_face_point(m, r, stc[sid], -env)
            if math.dist(q, stc[sid]) > 0.5:
                pg.draw_line(T(q), T(stc[sid]), color=(0.12, 0.44, 0.82), width=0.6,
                             dashes='[2 1.5] 0')
    ccx, ccy = (mnx + mxx) / 2, (mny + mxy) / 2
    for sid in ids:
        c = T(stc[sid])
        pg.draw_circle(c, 1.8, color=(0.8, 0, 0), fill=(0.8, 0, 0))
        dx, dy = stc[sid][0] - ccx, stc[sid][1] - ccy
        d = math.hypot(dx, dy) or 1
        text(c.x + 9 * dx / d, c.y - 9 * dy / d + 3, sid, 7.5, BOLD, 'middle',
             color=(0.8, 0, 0))
    cap = 'stake locations, stucco face (plan N = up, sheet axes)'
    text(rx1 - fitz.get_text_length(cap, fontname=REG, fontsize=7.5), ry1 + 12, cap,
         7.5, color=(0.33, 0.33, 0.33))
    doc.save(path)
    doc.close()


def write(m: Model | None = None):
    m = m or Model(design)
    os.makedirs(OUT, exist_ok=True)
    svg_path = os.path.join(OUT, 'cmu2_stakes.svg')
    with open(svg_path, 'w', encoding='utf-8') as f:
        f.write(build(m))
    try:
        import fitz                                    # PyMuPDF, optional
        from svgdash import undash
        with fitz.open('svg', undash(build(m)).encode('utf-8')) as d:
            pdf = d.convert_to_pdf()
        with open(os.path.join(OUT, 'cmu2_stakes.pdf'), 'wb') as f:
            f.write(pdf)
    except ImportError:
        pass
    try:
        write_tape_pdf(m, os.path.join(OUT, 'cmu2_tape_distances.pdf'))
    except ImportError:
        print('PyMuPDF not installed: skipped cmu2_tape_distances.pdf')
    return svg_path


if __name__ == '__main__':
    print('wrote', write())
