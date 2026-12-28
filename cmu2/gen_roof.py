"""Roof plan of the CMU2 design: cmu2/out/cmu2_roof.svg / .pdf

    python cmu2/gen_roof.py        (also run by gen_cmu2.py)

Normal view from above the roof (plan north up, sheet axes): the roof edge
from gen_cmu2.roof_segments, the EIFS face of the walls below (dashed),
edge / overhang / overall dimensions, eave radii (if any), the corners R1.. with
their coordinates from the stake reference and their heights.

Heights: the underside of the roof is the tie-beam top plane
(Model.tie_top, set at the exterior block face, extended to the eaves);
top of roof = that + ROOF_T + ROOF_SEAM.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                    # noqa: E402
from cmu2_model import Model, fmt_fi, fmt_in              # noqa: E402
from gen_cmu2 import gutter, offset_outline, offset_pline, roof_outline, roof_segments   # noqa: E402
from gen_elev import (C_DIM, C_METAL, ENV, PAGE_H, PAGE_W, Sheet,  # noqa: E402
                      roof_extremes)

OUT = os.path.join(HERE, 'out')
K = 18 / 12                     # 1/4" = 1'-0": px per inch
SEAM_OC = 16.0                  # standing-seam spacing drawn (illustrative)
C_ROOF_TOP = '#e3e7eb'
C_WALL_BELOW = '#7a7a7a'
C_GUT, C_GUT_FILL = '#1f5f8f', '#d3e6f6'


def corners(m: Model):
    """Roof corners R1.. (segment ends, clockwise from the SW corner), with
    a description of what meets there."""
    segs = roof_segments(m)
    out = []
    for i, sg in enumerate(segs):
        prev = segs[i - 1]
        p = sg['pts'][0]
        desc = f'{prev["id"]} / {sg["id"]}'
        if prev['kind'] == 'arc' or sg['kind'] == 'arc':
            desc += ' eave tangent'
        out.append((p, desc))
    # start at the SW (min x + y)
    k = min(range(len(out)), key=lambda i: out[i][0][0] + out[i][0][1])
    out = out[k:] + out[:k]
    return [(f'R{i + 1}', p, d) for i, (p, d) in enumerate(out)]


def seam_lines(ring, oc=SEAM_OC):
    """Standing seams running with the slope (plan N-S) every oc inches,
    cut to the roof polygon: (x, y0, y1) pieces."""
    xs = [p[0] for p in ring]
    out = []
    x = math.floor(min(xs) / oc + 1) * oc
    while x < max(xs) - 1e-6:
        ys = []
        for a, b in zip(ring, ring[1:] + ring[:1]):
            if (a[0] - x) * (b[0] - x) < 0:
                t = (x - a[0]) / (b[0] - a[0])
                ys.append(a[1] + t * (b[1] - a[1]))
        ys.sort()
        out += [(x, ys[i], ys[i + 1]) for i in range(0, len(ys) - 1, 2)]
        x += oc
    return out


def poly_area(pts):
    return abs(sum(a[0] * b[1] - b[0] * a[1]
                   for a, b in zip(pts, pts[1:] + pts[:1]))) / 2


class Plan:
    def __init__(self, m, ox, oy):
        ring = roof_outline(m)
        self.x0 = min(p[0] for p in ring)
        self.y1 = max(p[1] for p in ring)
        self.ox, self.oy = ox, oy

    def P(self, p):
        return (self.ox + (p[0] - self.x0) * K, self.oy + (self.y1 - p[1]) * K)


def unit(a, b):
    d = math.dist(a, b)
    return ((b[0] - a[0]) / d, (b[1] - a[1]) / d)


def dim(sh: Sheet, pl: Plan, a, b, off, text=None, size=7.5, col=C_DIM,
        ext=True):
    """Aligned dimension a -> b (plan inches), offset `off` inches to the LEFT
    of a -> b (outside, for a clockwise edge)."""
    u = unit(a, b)
    n = (-u[1], u[0])
    a2 = (a[0] + n[0] * off, a[1] + n[1] * off)
    b2 = (b[0] + n[0] * off, b[1] + n[1] * off)
    A, B = pl.P(a2), pl.P(b2)
    if ext:
        sg = 1 if off > 0 else -1
        for p, q in ((a, a2), (b, b2)):
            p1 = (p[0] + n[0] * 2 * sg, p[1] + n[1] * 2 * sg)
            q1 = (q[0] + n[0] * 3 * sg, q[1] + n[1] * 3 * sg)
            sh.line([pl.P(p1), pl.P(q1)], stroke=col, sw=0.35)
    sh.line([A, B], stroke=col, sw=0.6)
    ang = math.degrees(math.atan2(B[1] - A[1], B[0] - A[0]))
    for P_ in (A, B):
        r = math.radians(ang - 45)
        dx, dy = 3.2 * math.cos(r), 3.2 * math.sin(r)
        sh.line([(P_[0] - dx, P_[1] - dy), (P_[0] + dx, P_[1] + dy)],
                stroke=col, sw=0.9)
    if ang > 90:
        ang -= 180
    elif ang <= -90:
        ang += 180
    # text on the outer side of the dimension line
    sgn = 1 if off > 0 else -1
    mid = ((a2[0] + b2[0]) / 2 + n[0] * sgn * 2.5 / K,
           (a2[1] + b2[1]) / 2 + n[1] * sgn * 2.5 / K)
    M = pl.P(mid)
    # baseline shift so the text sits off the line, on the offset side
    up = n[1] * sgn > 0 or (abs(n[1]) < 1e-9 and n[0] * sgn < 0)
    t = text if text is not None else fmt_fi(math.dist(a, b))
    sh.text(M[0], M[1] + (0 if up else 7), t, size=size, anchor='middle',
            fill=col, rot=ang)


def draw_gutter(sh: Sheet, pl: Plan, m: Model):
    """The gutter outside the S2, BD and S edges, arrows downhill, the downspout:
    its outlet at R5, its run under the S2 eave (dashed), its drop at the S2 / E corner."""
    import gen_sheets as gs
    g = gutter(m)
    for q in g['legs']:
        sh.poly([pl.P(q[k]) for k in ('a', 'b', 'bo', 'ao')], fill=C_GUT_FILL, stroke=C_GUT, sw=0.8)
        a, b = (q['a'], q['b']) if q['za'] > q['zb'] else (q['b'], q['a'])
        u, w = unit(a, b), design.GUTTER['w'] / 2
        e = unit(q['a'], q['b'])
        n = (-e[1], e[0])                                  # outward
        for t in ((0.5,) if q['L'] < 80 else (0.12, 0.37, 0.63, 0.88)):
            c = (a[0] + (b[0] - a[0]) * t + n[0] * w, a[1] + (b[1] - a[1]) * t + n[1] * w)
            sh.poly([pl.P((c[0] + u[0] * 5, c[1] + u[1] * 5)),
                     pl.P((c[0] - u[0] * 4 - u[1] * 2, c[1] - u[1] * 4 + u[0] * 2)),
                     pl.P((c[0] - u[0] * 4 + u[1] * 2, c[1] - u[1] * 4 - u[0] * 2))], fill=C_GUT, stroke='none')
        f = f'{gs.fin(round(q["fall"] * 8) / 8)} per ft'
        s = {'S': f'GUTTER, falls {f}', 'BD': f, 'S2': f'GUTTER, falls {f} to the OUTLET'}[q['id']]
        up = n[1] > 0
        M = ((q['a'][0] + q['b'][0]) / 2 + n[0] * 8.5, (q['a'][1] + q['b'][1]) / 2 + n[1] * 8.5)
        A, B, M = pl.P(q['a']), pl.P(q['b']), pl.P(M)
        ang = math.degrees(math.atan2(B[1] - A[1], B[0] - A[0]))
        ang += -180 if ang > 90 else 180 if ang <= -90 else 0
        r = math.radians(ang)
        k = 0 if up else 5.5
        sh.text(M[0] - k * math.sin(r), M[1] + k * math.cos(r), s, size=6.5, anchor='middle', fill=C_GUT, rot=ang)
    p, r = [q[0] for q in g['ds']['path'][1:5]], design.GUTTER['od'] / 2
    sh.poly([pl.P(q) for q in offset_pline(p, r) + offset_pline(p, -r)[::-1]], stroke=C_GUT, sw=0.8,
            extra='stroke-dasharray="4 2.5"')
    for c, fill in ((p[0], '#000'), (p[-1], '#fff')):              # outlet; drop
        x, y = pl.P(c)
        sh.add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{design.GUTTER["ds"] / 2 * K:.2f}" fill="{fill}" '
               'stroke="#000" stroke-width="1"/>')


def draw(m: Model, body_only=False):
    """The 11x17 roof plan SVG; body_only: just the plan's drawing elements
    (no title, north arrow, scale bar or side panel), for the ANSI C sheet."""
    d = design
    if body_only:                             # A-103: no text under 8 pt printed on 11x17
        from titleblock import MIN_PT, PLAN_K, U
        sh = Sheet(min_px=MIN_PT * U / (PLAN_K / K) + 0.01)
    else:
        sh = Sheet()
    row = max(9.0, sh.min_px * 1.12)          # from a line of text to the next
    pl = Plan(m, 80, 66)
    ring = roof_outline(m)
    segs = roof_segments(m)
    hi, lo = roof_extremes(m)
    if not body_only:
        sh.text(24, 26, 'CMU2 ADU: ROOF PLAN', size=15, weight='bold')
        sh.text(250, 26, 'generated by cmu2/gen_roof.py from cmu2/design.py; view from '
                'above the roof, plan north up (sheet axes, NOT true north); '
                '1/4" = 1\'-0"', size=8, fill='#555')

    # roof field + seams (cut to the roof edge)
    sh.poly([pl.P(p) for p in ring], fill=C_ROOF_TOP, stroke='none')
    xs = [p[0] for p in ring]
    ys = [p[1] for p in ring]
    for x, y0, y1 in seam_lines(ring):
        sh.line([pl.P((x, y0)), pl.P((x, y1))], stroke=C_METAL, sw=0.45)

    draw_gutter(sh, pl, m)
    # walls below (EIFS face), dashed
    sh.poly([pl.P(p) for p in offset_outline(m, -ENV)], stroke=C_WALL_BELOW,
            sw=0.7, extra='stroke-dasharray="5 3"')
    sh.line([pl.P(p) for p in ring + ring[:1]], stroke='#000', sw=1.4,
            extra='stroke-linejoin="round"')

    # slope arrows (down = plan south)
    for px in (60, 250, 400):
        py = 230 if px != 400 else 170
        a, b = pl.P((px, py + 40)), pl.P((px, py - 40))
        sh.line([a, b], stroke='#333', sw=0.9)
        sh.poly([b, (b[0] - 4, b[1] - 9), (b[0] + 4, b[1] - 9)], fill='#333',
                stroke='none')
        sh.text(a[0] + 6, (a[1] + b[1]) / 2, f'{d.ROOF_SLOPE * 12:g}:12', size=8,
                fill='#333', weight='bold')
        sh.text(a[0] + 6, (a[1] + b[1]) / 2 + row + 1, 'DOWN', size=7, fill='#333')

    # edge lengths (outside), eave radii
    for sg in segs:
        a, b = sg['pts'][0], sg['pts'][-1]
        if sg['kind'] == 'line' and math.dist(a, b) > 20:
            dim(sh, pl, a, b, 16)
        elif sg['kind'] == 'arc':
            mid = sg['pts'][len(sg['pts']) // 2]
            c = sg['c']
            u = unit(c, mid)
            sh.line([pl.P(c), pl.P(mid)], stroke=C_DIM, sw=0.5)
            M = pl.P(mid)
            r = math.atan2(-u[1], u[0])
            sh.poly([M, (M[0] - 7 * math.cos(r) - 2.5 * math.sin(r),
                         M[1] - 7 * math.sin(r) + 2.5 * math.cos(r)),
                     (M[0] - 7 * math.cos(r) + 2.5 * math.sin(r),
                      M[1] - 7 * math.sin(r) - 2.5 * math.cos(r))],
                    fill=C_DIM, stroke='none')
            C = pl.P(c)
            sh.line([(C[0] - 3, C[1]), (C[0] + 3, C[1])], stroke=C_DIM, sw=0.5)
            sh.line([(C[0], C[1] - 3), (C[0], C[1] + 3)], stroke=C_DIM, sw=0.5)
            sh.text(C[0] - u[0] * 6, C[1] + u[1] * 6 + 3,
                    f'R{fmt_fi(sg["r"])} eave ({sg["id"]})', size=7.5,
                    anchor='end' if u[0] >= 0 else 'start', fill=C_DIM)

    # overall
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    dim(sh, pl, (x0, y0), (x1, y0), -26, ext=False)
    for xx in (x0, x1):
        yy = min(p[1] for p in ring if abs(p[0] - xx) < 1e-6)
        sh.line([pl.P((xx, yy - 2)), pl.P((xx, y0 - 29))], stroke=C_DIM, sw=0.35)
    dim(sh, pl, (x1, y1), (x1, y0), 40, ext=False)
    for yy in (y0, y1):
        xx = max(p[0] for p in ring if abs(p[1] - yy) < 1e-6)
        sh.line([pl.P((xx + 2, yy)), pl.P((x1 + 43, yy))], stroke=C_DIM, sw=0.35)

    # overhangs: EIFS face -> roof edge (inside the roof)
    def face(lid, s_frac):
        L = m.geo[lid]['L']
        return m.pt(lid, L * s_frac, -ENV)

    def edge_hit(p, u):
        """First crossing of the ray p + t u (t > 0) with the roof edge."""
        best = None
        for a, b in zip(ring, ring[1:] + ring[:1]):
            e = (b[0] - a[0], b[1] - a[1])
            den = u[0] * e[1] - u[1] * e[0]
            if abs(den) < 1e-12:
                continue
            t = ((a[0] - p[0]) * e[1] - (a[1] - p[1]) * e[0]) / den
            s = ((a[0] - p[0]) * u[1] - (a[1] - p[1]) * u[0]) / den
            if t > 1e-6 and -1e-9 <= s <= 1 + 1e-9 and (best is None or t < best):
                best = t
        return (p[0] + u[0] * best, p[1] + u[1] * best)

    for lid, f in (('W', 0.25), ('N', 0.5), ('B', 0.5), ('E', 0.5), ('S2', 0.5),
                   ('S', 0.25), ('NT', 0.5)):
        p = face(lid, f)
        n = m.geo[lid]['n']                       # inward normal
        q = edge_hit(p, (-n[0], -n[1]))
        u = unit(p, q)
        # dimension along p -> q, drawn on the line itself
        dim(sh, pl, p, q, 0.0001, size=7, ext=False)
        if lid == 'NT':
            P_ = pl.P(((p[0] + q[0]) / 2, (p[1] + q[1]) / 2))
            sh.text(P_[0] + 12, P_[1] + 26, 'roof over the notch', size=7,
                    fill=C_DIM)

    # corners: tags + heights (A-103's origin: K19, as on S-101)
    ref_id, ref_tag = ('C_SW', 'K19') if body_only else (d.STAKE_REF, d.STAKE_REF)
    cs = corners(m)
    for rid, p, desc in cs:
        P_ = pl.P(p)
        sh.add(f'<circle cx="{P_[0]:.2f}" cy="{P_[1]:.2f}" r="2.2" fill="#000"/>')
        c = (sum(xs) / len(xs), sum(ys) / len(ys))
        u = unit(c, p)
        flip = body_only and math.dist(p, m.geo['C_SE']['p']) < 36
        if flip:
            u = (-u[0], -u[1])     # tag outside the roof, clear of C_SE
        T = (P_[0] - u[0] * 8, P_[1] + u[1] * 8)
        anchor = 'end' if u[0] > 0.2 else 'start' if u[0] < -0.2 else 'middle'
        dy = 10 if u[1] > 0 else -12
        if p[1] == min(q[1] for _r, q, _d in cs):   # lowest vertex: centred, up
            T, anchor, dy = (P_[0], P_[1]), 'middle', -44  # in the V, off its dims
        if flip:                   # between the two dimension extension lines
            T, anchor, dy = (P_[0] + 14, P_[1]), 'start', 2
        if body_only and rid == 'R1':
            T = (T[0] - 4, T[1])
        sh.text(T[0], T[1] + dy, rid, size=8.5, anchor=anchor, weight='bold')
        sh.text(T[0], T[1] + dy + row, f'U/S {fmt_fi(m.tie_top(p))}', size=6.5,
                anchor=anchor, fill='#444')

    if body_only:      # A-103: the corner table's dx, dy origin
        P_, a_ = pl.P(m.geo[ref_id]['p']), 1.5         # clear of R1's tag
        sh.line([(P_[0] - a_, P_[1]), (P_[0] + 5, P_[1])], stroke='#000', sw=0.6)
        sh.line([(P_[0], P_[1] - 5), (P_[0], P_[1] + a_)], stroke='#000', sw=0.6)
        sh.add(f'<circle cx="{P_[0]:.2f}" cy="{P_[1]:.2f}" r="1.5" fill="none" '
               'stroke="#000" stroke-width="0.6"/>')
        sh.text(P_[0] + 7, P_[1] - 6, ref_tag, size=8, anchor='start',
                weight='bold')

    # high / low marks
    P_ = pl.P(hi[0])
    sh.text(P_[0] + (100 if body_only else 60), P_[1] + (20 if body_only else 14), 'HIGH: ' + hi[2], size=8,
            fill='#b00', weight='bold')
    P_ = pl.P(lo[0])
    sh.text(P_[0] + 22, P_[1] + 28, 'LOW: ' + lo[2], size=8, fill='#b00',
            weight='bold', anchor='start')
    sh.add(f'<circle cx="{P_[0]:.2f}" cy="{P_[1]:.2f}" r="2.5" fill="none" '
           'stroke="#b00" stroke-width="1"/>')
    sh.line([(P_[0] + 20, P_[1] + 24), (P_[0] + 2, P_[1] + 2)], stroke='#b00',
            sw=0.5)

    # the plumbing vent, past the W edge (P-102)
    import gen_sheets as gs
    *v_, _z = gs.vent_routes(m)['V1'][-1]
    P_ = pl.P(v_)
    sh.add(f'<circle cx="{P_[0]:.2f}" cy="{P_[1]:.2f}" r="{gs.VENT_OD["V1"] / 2 * K:.2f}" fill="#fff" '
           'stroke="#000" stroke-width="0.9"/>')
    T_ = pl.P((8.0, v_[1] + 8))
    sh.line([(T_[0] - 2, T_[1] - 2), (P_[0] + 2, P_[1] - 1)], stroke='#333', sw=0.5)
    sh.text(*T_, 'PLUMBING VENT past the edge, no hole', size=7, fill='#333')
    sh.text(T_[0], T_[1] + row, f'in the roof; open {gs.VENT_OVER:g}" over the seams (P-102)', size=7, fill='#333')

    if body_only:
        return sh.el
    # north arrow + scale bar
    nx, ny = 790, 120
    sh.poly([(nx, ny - 18), (nx - 6, ny), (nx + 6, ny)], fill='#000', stroke='none')
    sh.text(nx, ny + 12, 'PLAN N', size=8, anchor='middle')
    bx, by = 80, PAGE_H - 12
    for i in range(4):
        sh.add(f'<rect x="{bx + i * 5 * 12 * K:.2f}" y="{by}" width="{5 * 12 * K:.2f}" '
               f'height="4" fill="{"#000" if i % 2 == 0 else "#fff"}" stroke="#000" '
               'stroke-width="0.5"/>')
    for i in range(5):
        sh.text(bx + i * 5 * 12 * K, by - 3, f"{i * 5}'", size=7, anchor='middle')

    side_panel(sh, m, cs, ring, hi, lo)
    return sh.svg()


def side_panel(sh: Sheet, m: Model, cs, ring, hi, lo):
    d = design
    x, y = 905, 64
    ref = m.geo[d.STAKE_REF]['p']
    sh.text(x, y, 'ROOF CORNERS', size=11, weight='bold')
    y += 13
    sh.text(x, y, f'dx / dy from {d.STAKE_REF} (stake reference, plan east / '
            'north); heights AFF', size=7, fill='#444')
    y += 14
    cols = [0, 26, 92, 150, 208, 262]
    for c, t in zip(cols, ('id', 'corner', 'dx', 'dy', 'U/S roof', 'T.O. roof')):
        sh.text(x + c, y, t, size=7.5, weight='bold')
    y += 12
    for rid, p, desc in cs:
        z = m.tie_top(p)
        row = (rid, desc.replace(' eave tangent', ' tan.'),
               fmt_fi(p[0] - ref[0]), fmt_fi(p[1] - ref[1]), fmt_fi(z),
               fmt_fi(z + d.ROOF_T + d.ROOF_SEAM))
        for c, t in zip(cols, row):
            sh.text(x + c, y, t, size=7.5)
        y += 11
    y += 14
    notes = [('ROOF', 'bold')] + [(t, None) for t in roof_notes(m, ring, hi, lo)]
    for t, w in notes:
        sh.text(x, y, t, size=7.5 if not w else 10, weight=w or 'normal')
        y += 11 if not w else 14


def roof_notes(m: Model, ring, hi, lo):
    """The ROOF notes lines (side panel / ANSI C title strip)."""
    d = design
    A = poly_area(ring) / 144
    f = math.sqrt(1 + d.ROOF_SLOPE ** 2)
    return [t for t, _ in [
        (f'Plan area {A:.1f} SF; on the {d.ROOF_SLOPE * 12:g}:12 slope '
         f'{A * f:.1f} SF.', None),
        (f'{d.ROOF_BUILD} = {fmt_in(d.ROOF_T)},', None),
        (f'{d.ROOF_METAL["name"]} standing-seam metal over (~{d.ROOF_SEAM:g}" seams; seams', None),
        (f'drawn @ {SEAM_OC:g}" o.c., illustrative), running with the slope.', None),
        (f'Overhang {d.ROOF_OVERHANG:g}" past the EIFS face, except:', None),
        (f'  N: straight edge {d.ROOF_OVERHANG:g}" beyond B, straight across N', None),
        ('     (over the WH alcove), to a sharp corner with E.', None),
        ('  S: S eave straight over to the BD eave line (roofs the notch).', None),
        ('Heights at the exterior block face: the underside (U/S)', None),
        ('is the tie-beam top plane, extended to the eaves.', None),
        (f'S wall: {fmt_fi(d.S_WALL_CMU)} block + {fmt_fi(d.S_WALL_TIE)} beam = '
         f'{fmt_fi(d.S_WALL_CMU + d.S_WALL_TIE)} U/S at its block face.', None),
        (f'Highest: {hi[2]}.', None),
        (f'Lowest: {lo[2]}.', None),
        ('Dashed grey: EIFS face of the walls below.', None),
        ('Green: dimensions (edge lengths outside the edge; overhangs', None),
        ('from the EIFS face inside).', None),
    ]]


def write(m: Model | None = None):
    import fitz
    from svgdash import undash
    m = m or Model(design)
    os.makedirs(OUT, exist_ok=True)
    svg = draw(m)
    p = os.path.join(OUT, 'cmu2_roof.svg')
    with open(p, 'w', encoding='utf-8') as f:
        f.write(svg)
    doc = fitz.open('svg', undash(svg).encode('utf-8'))
    pdf = fitz.open('pdf', doc.convert_to_pdf())
    pdf.save(os.path.join(OUT, 'cmu2_roof.pdf'))
    return p


if __name__ == '__main__':
    print('wrote', write())
