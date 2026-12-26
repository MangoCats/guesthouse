"""Overlay, letter landscape: cmu2/out/cmu2_overlay_a200_letter.pdf

    python cmu2/gen_overlay.py      (also run by gen_cmu2.py)

The rooms view (cmu2_plan_rooms_letter.pdf: this design, course 1 blocks,
room dimensions) with the IFP 11.29.2026 A200 dimensioned floor plan (p12)
drawn over it in red, to the same scale.  A200's vector linework is read
from the source PDF and redrawn: 1/2" = 1'-0" (3 pt per inch), registered at
the SW exterior block corner (office SW corner = this design's origin),
plan north up.  Skipped (with a message) when the source PDF is absent.
"""
from __future__ import annotations

import math
import os
import sys
from html import escape

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                    # noqa: E402
from cmu2_model import Model                      # noqa: E402
from gen_cmu2 import (LETTER_H, LETTER_MARGIN, LETTER_W, S, Svg,  # noqa: E402
                     draw_plan_body, svg_bbox, wrap)

OUT = os.path.join(HERE, 'out')
SRC = os.path.join(HERE, '11910 Hood Landing Rd. - IFP - 11.29.2026.pdf')
PAGE = 11                         # A200, page 12
PT_PER_IN = 3.0                   # 1/2" = 1'-0"
SW_CORNER = (324.84, 1348.2)      # A200 page pt: W wall x S wall exterior faces
C_A200 = '#d0021b'


def a200_to_plan(p):
    return ((p[0] - SW_CORNER[0]) / PT_PER_IN, (SW_CORNER[1] - p[1]) / PT_PER_IN)


def bezier(p0, p1, p2, p3, n=10):
    out = []
    for i in range(n + 1):
        t = i / n
        a, b, c, d = (1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3
        out.append((a * p0[0] + b * p1[0] + c * p2[0] + d * p3[0],
                    a * p0[1] + b * p1[1] + c * p2[1] + d * p3[1]))
    return out


def a200_paths(region):
    """A200 linework as plan-coordinate polylines [(pts, width_pt)], only
    items wholly inside region (x0, y0, x1, y1, plan inches)."""
    import fitz
    from svgdash import undash
    page = fitz.open(SRC)[PAGE]
    x0, y0, x1, y1 = region

    def inside(pts):
        return all(x0 <= x <= x1 and y0 <= y <= y1 for x, y in pts)
    out = []
    for g in page.get_drawings():
        if g.get('color') is None:              # fill-only (logo, hatch fill)
            continue
        w = g.get('width') or 0.24
        for it in g['items']:
            if it[0] == 'l':
                pts = [(it[1].x, it[1].y), (it[2].x, it[2].y)]
            elif it[0] == 'c':
                pts = bezier(*[(q.x, q.y) for q in it[1:5]])
            elif it[0] == 'qu':
                q = it[1]
                pts = [(q.ul.x, q.ul.y), (q.ur.x, q.ur.y), (q.lr.x, q.lr.y),
                       (q.ll.x, q.ll.y), (q.ul.x, q.ul.y)]
            elif it[0] == 're':
                r = it[1]
                pts = [(r.x0, r.y0), (r.x1, r.y0), (r.x1, r.y1), (r.x0, r.y1),
                       (r.x0, r.y0)]
            else:
                continue
            pp = [a200_to_plan(p) for p in pts]
            if inside(pp):
                out.append((pp, w))
    return out


def a200_texts(region):
    """A200 text spans inside region: [(plan origin, text, size_in, angle)]."""
    import fitz
    from svgdash import undash
    page = fitz.open(SRC)[PAGE]
    x0, y0, x1, y1 = region
    out = []
    for b in page.get_text('dict')['blocks']:
        for ln in b.get('lines', []):
            dx, dy = ln['dir']
            for sp in ln['spans']:
                t = sp['text'].strip()
                if not t:
                    continue
                o = a200_to_plan(sp['origin'])
                if x0 <= o[0] <= x1 and y0 <= o[1] <= y1:
                    out.append((o, t, sp['size'] / PT_PER_IN,
                                math.degrees(math.atan2(dy, dx))))
    return out


def draw_overlay_letter(m: Model, info: dict | None = None) -> str:
    v = Svg(m)
    draw_plan_body(v, m, 1, clean=True)
    body = v.out[:v.deco_from]
    bx0, by0, bx1, by1 = svg_bbox(body)
    pad = 4
    bx0, by0, bx1, by1 = bx0 - pad, by0 - pad, bx1 + pad, by1 + pad
    region = (bx0 / S + v.x0, v.y1 - (by1 - v.top) / S,
              bx1 / S + v.x0, v.y1 - (by0 - v.top) / S)
    paths = a200_paths(region)
    texts = a200_texts(region)
    over = []
    for pts, w in paths:
        over.append(f'<polyline points="{" ".join(v.P(p) for p in pts)}" '
                    f'fill="none" stroke="{C_A200}" stroke-opacity="0.8" '
                    f'stroke-width="{max(w, 0.3) / PT_PER_IN * S * 0.8:.2f}" '
                    'stroke-linecap="round"/>')
    for o, t, size, ang in texts:
        x, y = v.X(o[0]), v.Y(o[1])
        tr = f' transform="rotate({ang:.2f} {x:.2f} {y:.2f})"' if abs(ang) > 0.01 else ''
        over.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size * S:.2f}" '
                    f'fill="{C_A200}" fill-opacity="0.85"{tr}>{escape(t)}</text>')
    M = LETTER_MARGIN
    aw, ah = LETTER_W - 2 * M, LETTER_H - 2 * M
    k = min(ah / (by1 - by0), aw / (bx1 - bx0))
    pw, ph = (bx1 - bx0) * k, (by1 - by0) * k
    oy = M + (ah - ph) / 2
    el = ['<rect width="100%" height="100%" fill="#fff"/>',
          f'<g transform="translate({M:.3f},{oy:.3f}) scale({k:.6f}) '
          f'translate({-bx0:.3f},{-by0:.3f})">', *body, *over, '</g>']
    gap = 8
    x = M + pw + gap
    cw = LETTER_W - M - x
    el.append(f'<line x1="{x - gap / 2:.2f}" y1="{M}" x2="{x - gap / 2:.2f}" '
              f'y2="{LETTER_H - M}" stroke="#bbb" stroke-width="0.4"/>')
    y = M + 4

    def text(s, size, weight='normal', fill='#111', dx=0.0, lead=1.25):
        nonlocal y
        for ln in wrap(s, size, cw - dx):
            y += size * lead
            el.append(f'<text x="{x + dx:.2f}" y="{y:.2f}" font-size="{size}" '
                      f'font-weight="{weight}" fill="{fill}">{escape(ln)}</text>')

    def gap_(h):
        nonlocal y
        y += h

    text('CMU2 plan', 11, 'bold')
    text('overlay on A200', 8, 'bold')
    text('rooms view + IFP A200, to scale', 6.5, 'bold', fill='#444')
    gap_(3)
    real = 72 / (S * k)
    text(f'Scale 1:{real:.0f} on letter paper (use the scale bar). Plan north '
         'up: sheet axes, not true north.', 5.5, fill='#444')
    gap_(10)
    ax, ay = x + 6, y
    el.append(f'<path d="M{ax:.2f},{ay:.2f} l5,15 l-5,-4 l-5,4 z" fill="#333"/>')
    el.append(f'<text x="{ax + 10:.2f}" y="{ay + 13:.2f}" font-size="6">PLAN N</text>')
    gap_(22)
    seg = 12 * S * k
    for i in range(5):
        el.append(f'<rect x="{x + i * seg:.2f}" y="{y:.2f}" width="{seg:.2f}" '
                  f'height="3" fill="{"#333" if i % 2 == 0 else "#fff"}" '
                  'stroke="#333" stroke-width="0.4"/>')
    for i in (0, 5):
        el.append(f'<text x="{x + i * seg:.2f}" y="{y - 1.5:.2f}" font-size="5" '
                  f'text-anchor="middle">{i}\'</text>')
    gap_(8)
    text('LAYERS', 7.5, 'bold')
    el.append(f'<line x1="{x:.2f}" y1="{y + 5:.2f}" x2="{x + 11:.2f}" y2="{y + 5:.2f}" '
              f'stroke="{C_A200}" stroke-width="1.2"/>')
    text('red: IFP 11.29.2026 A200 dimensioned floor plan (p12), as drawn, '
         'linework and text', 5.5, dx=15, fill='#333')
    gap_(2)
    el.append(f'<rect x="{x:.2f}" y="{y + 2:.2f}" width="11" height="6" '
              'fill="#d4d4d4" stroke="#222" stroke-width="0.4"/>')
    text('blocks, CIP, partitions, green room dimensions: this design '
         '(cmu2_plan_rooms_letter.pdf)', 5.5, dx=15, fill='#333')
    gap_(6)
    text('REGISTRATION', 7.5, 'bold')
    for s in ('A200 at 1/2" = 1\'-0": 3 pt of the PDF per inch, the scale its '
              'linework measures at (W wall 344", S wall 136").',
              'Common point: the SW exterior block corner (office SW, '
              'W x S wall exterior faces) = this design\'s origin.',
              'No rotation: both plan north up.',
              'A200 items wholly inside the plan area only (no title block).'):
        text(s, 5.3, fill='#333')
        gap_(1.5)
    gap_(5)
    text('Differences in red are the change notes / follow-ups since the IFP '
         '(see cmu2/README.md).', 5.3, fill='#333')
    gap_(6)
    text('Generated by cmu2/gen_overlay.py from cmu2/design.py and the IFP '
         'PDF.', 5.2, fill='#555')
    if info is not None:
        info.update(paths=len(paths), texts=len(texts), k=k, region=region)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{LETTER_W}" '
            f'height="{LETTER_H}" viewBox="0 0 {LETTER_W} {LETTER_H}" '
            'font-family="Segoe UI, Helvetica, Arial, sans-serif">\n'
            + '\n'.join(el) + '\n</svg>\n')


def write(m: Model | None = None):
    if not os.path.exists(SRC):
        print('gen_overlay: source PDF not found, overlay skipped')
        return None
    import fitz
    from svgdash import undash
    m = m or Model(design)
    os.makedirs(OUT, exist_ok=True)
    svg = draw_overlay_letter(m)
    doc = fitz.open('svg', undash(svg).encode('utf-8'))
    p = os.path.join(OUT, 'cmu2_overlay_a200_letter.pdf')
    fitz.open('pdf', doc.convert_to_pdf()).save(p)
    return p


if __name__ == '__main__':
    print('wrote', write())
