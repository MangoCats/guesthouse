"""Exterior elevations of the CMU design: cmu/out/cmu_elevations.svg / .pdf

    python cmu/gen_elev.py        (also run by gen_cmu.py)

Four projected views (from plan north, south, east, west: SHEET axes, not
true north) plus an unfolded elevation of the office east wall (OE) seen
from the notch, which a projected view cannot show.

Heights come from the model (cmu_model.Model):
  * the CIP tie-beam top is the roof bearing plane: S_WALL_CMU + TIE_MIN at
    the S wall's exterior block face, rising ROOF_SLOPE toward plan north;
  * block stops at the highest whole course leaving >= TIE_MIN of tie beam
    (stepping at 8" module joints); the beam fills the rest;
  * high windows sit with their head at the top of the block (the beam is
    their lintel);
  * precast lintels whose top would cut into the TIE_MIN beam are drawn red.
"""
from __future__ import annotations

import math
import os
import sys
from xml.sax.saxutils import escape

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                    # noqa: E402
from cmu_model import MOD, Arc, Line, Model, fmt_fi   # noqa: E402
from gen_cmu import arc_pts, offset_outline          # noqa: E402

OUT = os.path.join(HERE, 'out')
PAGE_W, PAGE_H = 1224, 792        # 17 x 11 in at 72 px/in
K = 13.5 / 12                     # 3/16" = 1'-0": px per inch
KD = 18 / 12                      # 1/4" = 1'-0" for the OE detail

C_WALL = '#f4f4f4'
C_TIE = '#d9c08a'
C_CIP = '#e8cf8f'
C_ROOF = '#cfcfcf'
C_LINTEL = '#1f5fa8'
C_BAD = '#d01818'
C_HIGH = '#1b1a6b'
C_COURSE = '#c8c8c8'

ENV = design.INSUL_T + design.STUCCO_T          # stucco face is ENV outside block

VIEWS = {                     # name: (direction from building toward viewer)
    'NORTH': (0.0, 1.0),
    'SOUTH': (0.0, -1.0),
    'EAST': (1.0, 0.0),
    'WEST': (-1.0, 0.0),
}


class Sheet:
    def __init__(self):
        self.el = []

    def add(self, s):
        self.el.append(s)

    def poly(self, pts, fill='none', stroke='#000', sw=0.6, extra=''):
        d = ' '.join(f'{x:.2f},{y:.2f}' for x, y in pts)
        self.add(f'<polygon points="{d}" fill="{fill}" stroke="{stroke}" '
                 f'stroke-width="{sw}" {extra}/>')

    def line(self, pts, stroke='#000', sw=0.6, extra=''):
        d = ' '.join(f'{x:.2f},{y:.2f}' for x, y in pts)
        self.add(f'<polyline points="{d}" fill="none" stroke="{stroke}" '
                 f'stroke-width="{sw}" {extra}/>')

    def text(self, x, y, s, size=9, anchor='start', fill='#111', weight='normal'):
        self.add(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" '
                 f'font-family="Helvetica, Arial, sans-serif" '
                 f'text-anchor="{anchor}" fill="{fill}" font-weight="{weight}">'
                 f'{escape(s)}</text>')

    def svg(self):
        return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{PAGE_W}" '
                f'height="{PAGE_H}" viewBox="0 0 {PAGE_W} {PAGE_H}">\n'
                f'<rect width="100%" height="100%" fill="#fff"/>\n'
                + '\n'.join(self.el) + '\n</svg>\n')


# --------------------------------------------------------------------------
def facets(m: Model):
    """Exterior stucco-face facets: dicts with pa, pb (plan), nrm (outward),
    mat, and for Lines the run id and block-face s range."""
    out = []
    for e in m.chain:
        if isinstance(e, Line):
            sa, sb = m.face_s(e.id, -ENV)
            n = m.geo[e.id]['n']
            out.append(dict(pa=m.pt(e.id, sa, -ENV), pb=m.pt(e.id, sb, -ENV),
                            nrm=(-n[0], -n[1]), mat=e.mat, lid=e.id, sa=sa, sb=sb))
        elif isinstance(e, Arc):
            pts = arc_pts(m, e.id, -ENV, k=max(12, int(e.sweep / 3)))
            for a, b in zip(pts, pts[1:]):
                u = (b[0] - a[0], b[1] - a[1])
                L = math.hypot(*u)
                # clockwise walk: exterior is on the LEFT of the direction
                out.append(dict(pa=a, pb=b, nrm=(-u[1] / L, u[0] / L), mat='CIP',
                                lid=None))
    return out


class View:
    """Orthographic elevation: viewer on side `d`, looking along -d."""

    def __init__(self, m, name, d, ox, oy, k):
        self.m, self.name, self.d, self.k = m, name, d, k
        look = (-d[0], -d[1])
        self.r = (look[1], -look[0])             # viewer's right hand
        self.look = look
        ring = offset_outline(m, -(ENV + design.ROOF_OVERHANG))
        xs = [self.h(p) for p in ring]
        self.x0 = min(xs)
        self.width = (max(xs) - self.x0) * k
        self.ox, self.oy = ox, oy

    def h(self, p):
        return p[0] * self.r[0] + p[1] * self.r[1]

    def depth(self, p):
        return p[0] * self.look[0] + p[1] * self.look[1]

    def P(self, p, z):
        return (self.ox + (self.h(p) - self.x0) * self.k, self.oy - z * self.k)


def lerp(a, b, t):
    return (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t)


def draw_view(sh: Sheet, v: View):
    m = v.m
    d = design
    # roof slab (filled first; walls in front cover its far, lower parts)
    ring = offset_outline(m, -(ENV + d.ROOF_OVERHANG))
    zb = [m.tie_top(p) for p in ring]
    zt = [z + d.ROOF_PANEL for z in zb]
    sh.poly([v.P(p, z) for p, z in zip(ring, zt)], fill=C_ROOF, stroke='none')
    sh.poly([v.P(p, z) for p, z in zip(ring, zb)], fill=C_ROOF, stroke='none')
    edges = []
    for i in range(len(ring)):
        a, b = ring[i], ring[(i + 1) % len(ring)]
        if math.dist(a, b) < 1e-6:
            continue
        u = (b[0] - a[0], b[1] - a[1])
        L = math.hypot(*u)
        nrm = (-u[1] / L, u[0] / L)              # outward (left of CW walk)
        quad = [v.P(a, zb[i]), v.P(b, zb[(i + 1) % len(ring)]),
                v.P(b, zt[(i + 1) % len(ring)]), v.P(a, zt[i])]
        sh.poly(quad, fill=C_ROOF, stroke='none')
        if nrm[0] * v.d[0] + nrm[1] * v.d[1] > 1e-6:
            edges.append((v.depth(lerp(a, b, 0.5)), 'roof', quad))

    # walls and roof edges (fascia), painter's order: far to near
    items = [(v.depth(lerp(f['pa'], f['pb'], 0.5)), 'wall', f)
             for f in facets(m)
             if f['nrm'][0] * v.d[0] + f['nrm'][1] * v.d[1] > 1e-6]
    for _, kind, obj in sorted(items + edges, key=lambda e: -e[0]):
        if kind == 'wall':
            draw_facet(sh, v, obj)
        else:
            sh.poly(obj, fill=C_ROOF, stroke='#333', sw=0.6)

    # the walls are all under the roof: where the roof's top surface faces the
    # viewer (rising away from it), it hides every wall above the eave
    if v.d[1] * d.ROOF_SLOPE < 0:
        sh.poly([v.P(p, z) for p, z in zip(ring, zt)], fill=C_ROOF,
                stroke='#333', sw=0.6)
        for _, _, quad in edges:
            sh.poly(quad, fill=C_ROOF, stroke='#333', sw=0.6)

    # finished floor line + title
    xa, xb = v.ox - 6, v.ox + v.width + 6
    sh.line([(xa, v.oy), (xb, v.oy)], stroke='#333', sw=0.8,
            extra='stroke-dasharray="6 3"')
    sh.text(xa, v.oy + 11, 'FF 0\'-0"', size=8, fill='#333')
    sh.text(v.ox, v.oy + 30, f'{v.name} ELEVATION', size=12, weight='bold')
    sh.text(v.ox + 150, v.oy + 30, '3/16" = 1\'-0"  (viewed from plan '
            f'{v.name.lower()}, sheet axes)', size=8, fill='#444')


def cells(sa, sb, L):
    """8" module cells (from the run start) covering [sa, sb]."""
    i = int(math.floor(max(sa, 0) / MOD))
    out = []
    while True:
        a, b = max(sa, i * MOD), min(sb, (i + 1) * MOD)
        if b - a > 1e-6:
            out.append((a, b, min(max((a + b) / 2, 0.0), L)))
        if (i + 1) * MOD >= sb:
            break
        i += 1
    return out


def draw_facet(sh: Sheet, v: View, f):
    m = v.m
    pa, pb = f['pa'], f['pb']
    ta, tb = m.tie_top(pa), m.tie_top(pb)
    wall = [v.P(pa, 0), v.P(pb, 0), v.P(pb, tb), v.P(pa, ta)]
    if f['mat'] == 'CIP':
        sh.poly(wall, fill=C_CIP, stroke='none')
        sh.line([v.P(pa, ta), v.P(pb, tb)], stroke='#555', sw=0.5)
        sh.line([v.P(pa, 0), v.P(pb, 0)], stroke='#000', sw=0.8)
        return
    lid = f['lid']
    L = m.geo[lid]['L']
    sh.poly(wall, fill=C_WALL, stroke='none')
    P = lambda s, z: v.P(m.pt(lid, s, -ENV), z)
    cl = cells(f['sa'], f['sb'], L)
    # tie beam band over the stepped block top
    top = [P(a, m.tie_top(m.pt(lid, a, -ENV))) for a, _, _ in cl] + \
          [P(cl[-1][1], m.tie_top(m.pt(lid, cl[-1][1], -ENV)))]
    step = []
    for a, b, c in cl:
        z = m.cmu_top(lid, c)
        step += [P(a, z), P(b, z)]
    sh.poly(top + step[::-1], fill=C_TIE, stroke='#555', sw=0.5)
    # course lines (light)
    zmax = max(m.cmu_top(lid, c) for _, _, c in cl)
    for zc in range(int(MOD), int(zmax), int(MOD)):
        run = []
        for a, b, c in cl:
            if m.cmu_top(lid, c) > zc + 1e-6:
                if run and abs(run[-1][1] - a) < 1e-6:
                    run[-1] = (run[-1][0], b)
                else:
                    run.append((a, b))
        for a, b in run:
            sh.line([P(a, zc), P(b, zc)], stroke=C_COURSE, sw=0.35)
    # openings
    for o in m.openings:
        if o.run != lid or o.kind == 'penetration':
            continue
        r0, r1 = m.ro_s[o.id]
        sill = o.sill or 0.0
        head = m.frame_head(o) if o.head is not None else sill
        col = C_HIGH if o.high else '#000'
        if o.kind == 'round':
            c = P((r0 + r1) / 2, (sill + head) / 2)
            u = m.geo[lid]['u']
            sx = abs(u[0] * v.r[0] + u[1] * v.r[1])
            rx, ry = (r1 - r0) / 2 * sx * v.k, (head - sill) / 2 * v.k
            sh.add(f'<ellipse cx="{c[0]:.2f}" cy="{c[1]:.2f}" rx="{rx:.2f}" '
                   f'ry="{ry:.2f}" fill="#fff" stroke="{col}" stroke-width="1"/>')
            continue
        rect = [P(r0, sill), P(r1, sill), P(r1, head), P(r0, head)]
        sh.poly(rect, fill='#fff', stroke=col, sw=1.0 if o.high else 0.8)
        if o.cast[0] or o.cast[1]:
            j0, j1 = m.op_s[o.id]
            for a, b in ((j0, r0), (r1, j1)):
                if b - a > 1e-6:
                    sh.poly([P(a, 0), P(b, 0), P(b, head), P(a, head)],
                            fill=C_CIP, stroke='#555', sw=0.4)
        if o.kind == 'window' and not o.high and (r1 - r0) > 48:
            mid = (r0 + r1) / 2
            sh.line([P(mid, sill), P(mid, head)], stroke=col, sw=0.5)
        if o.high:
            sh.line([P(r0, sill), P((r0 + r1) / 2, head), P(r1, sill)],
                    stroke=col, sw=0.5)
        lx, ly = P((r0 + r1) / 2, sill)
        sh.text(lx, ly - 3, o.id, size=6.5, anchor='middle', fill=col)
    # precast lintels
    for li in m.lintels:
        if li['run'] != lid:
            continue
        bad = li['tie_clear'] is not None and li['tie_clear'] < 0
        col = C_BAD if bad else C_LINTEL
        z0, z1 = li['bottom'], li['bottom'] + design.LINTEL_H
        sh.poly([P(li['s0'], z0), P(li['s1'], z0), P(li['s1'], z1), P(li['s0'], z1)],
                fill='none', stroke=col, sw=0.9 if bad else 0.6,
                extra='stroke-dasharray="3 2"')
        if bad:
            x, y = P((li['s0'] + li['s1']) / 2, z1)
            sh.text(x, y - 2, f'{li["id"]} {li["tie_clear"]:+.1f}"', size=6.5,
                    anchor='middle', fill=C_BAD, weight='bold')
    sh.line([P(f['sa'], 0), P(f['sb'], 0)], stroke='#000', sw=0.8)
    sh.poly(wall, fill='none', stroke='#000', sw=0.8)


# --------------------------------------------------------------------------
def draw_oe_detail(sh: Sheet, m: Model, ox, oy):
    """OE (office east wall) unfolded, seen from the notch (east): plan north
    on the right."""
    lid = 'OE'
    k = KD
    sa, sb = m.face_s(lid, -ENV)
    L = m.geo[lid]['L']
    # viewer faces west: right hand = north = toward s = 0
    X = lambda s: ox + (sb - s) * k
    Y = lambda z: oy - z * k
    P = lambda s, z: (X(s), Y(z))
    tz = lambda s: m.tie_top(m.pt(lid, s, -ENV))
    cl = cells(sa, sb, L)
    sh.poly([P(sa, 0), P(sb, 0), P(sb, tz(sb)), P(sa, tz(sa))], fill=C_WALL,
            stroke='none')
    top = [P(a, tz(a)) for a, _, _ in cl] + [P(cl[-1][1], tz(cl[-1][1]))]
    step = []
    for a, b, c in cl:
        z = m.cmu_top(lid, c)
        step += [P(a, z), P(b, z)]
    sh.poly(top + step[::-1], fill=C_TIE, stroke='#555', sw=0.6)
    for zc in range(8, int(max(m.cmu_top(lid, c) for *_, c in cl)), 8):
        for a, b, c in cl:
            if m.cmu_top(lid, c) > zc:
                sh.line([P(a, zc), P(b, zc)], stroke=C_COURSE, sw=0.4)
    # TIE_MIN line: lowest the beam bottom may go
    sh.line([P(sa, tz(sa) - design.TIE_MIN), P(sb, tz(sb) - design.TIE_MIN)],
            stroke=C_BAD, sw=0.7, extra='stroke-dasharray="5 3"')
    xr, yr = P(sa, tz(sa) - design.TIE_MIN)
    sh.text(xr + 6, yr - 3, f'{design.TIE_MIN:g}" min tie beam: lowest '
            'beam bottom', size=7, fill=C_BAD)
    for o in m.openings:
        if o.run != lid or o.kind == 'penetration':
            continue
        r0, r1 = m.ro_s[o.id]
        head = m.frame_head(o)
        sh.poly([P(r0, 0), P(r1, 0), P(r1, head), P(r0, head)], fill='#fff',
                stroke='#000', sw=0.9)
        sh.text((X(r0) + X(r1)) / 2, Y(head / 2), f'{o.id}', size=8,
                anchor='middle')
        sh.text((X(r0) + X(r1)) / 2, Y(head / 2) + 10,
                f'{fmt_fi(o.ro)} x {fmt_fi(head)} RO', size=7, anchor='middle')
    for li in m.lintels:
        if li['run'] != lid:
            continue
        bad = li['tie_clear'] < 0
        col = C_BAD if bad else C_LINTEL
        z0, z1 = li['bottom'], li['bottom'] + design.LINTEL_H
        sh.poly([P(li['s0'], z0), P(li['s1'], z0), P(li['s1'], z1), P(li['s0'], z1)],
                fill='#fbe3e3' if bad else 'none', stroke=col, sw=1.0)
        sh.text((X(li['s0']) + X(li['s1'])) / 2, Y(z0) - 8 * k / 2 + 3,
                f'{li["id"]} precast 8x8, top {fmt_fi(z1)}', size=7,
                anchor='middle', fill=col)
        # where does the beam-bottom line cross the lintel top?
        s_s = max(li['s0'], li['s1'])                # south end (s grows S)
        lim = tz(s_s) - design.TIE_MIN
        x, y = P(s_s, z1)
        sh.line([(x, y), (x + 22, y - 26)], stroke=C_BAD, sw=0.5)
        sh.text(x + 24, y - 28, f'S end: beam bottom may be {fmt_fi(lim)}, '
                f'lintel top {fmt_fi(z1)}: {li["tie_clear"]:+.2f}"', size=7,
                fill=C_BAD, weight='bold')
    sh.line([P(sa, 0), P(sb, 0)], stroke='#000', sw=0.9)
    sh.poly([P(sa, 0), P(sb, 0), P(sb, tz(sb)), P(sa, tz(sa))], fill='none',
            stroke='#000', sw=0.9)
    # level marks
    for z, lbl in ((0, 'FF 0\'-0"'), (design.S_WALL_CMU, 'S-wall block top 6\'-8"')):
        sh.line([(X(sb) - 10, Y(z)), (X(sa) + 6, Y(z))], stroke='#888', sw=0.4,
                extra='stroke-dasharray="2 2"')
        sh.text(X(sa) + 8, Y(z) + 3, lbl, size=7, fill='#555')
    sh.text(X(sa), oy + 12, 'N (K20) ->', size=7, anchor='end', fill='#555')
    sh.text(X(sb), oy + 12, '<- S (K21)', size=7, fill='#555')
    sh.text(X(sb), oy + 30, 'OFFICE EAST WALL (OE) from the notch', size=11,
            weight='bold')
    sh.text(X(sb), oy + 42, '1/4" = 1\'-0"; S end on the left, N end (K20) on '
            'the right', size=8, fill='#444')


def notes(m: Model):
    d = design
    lo = min(m.tie_top(p) for p in offset_outline(m, 0))
    hi = max(m.tie_top(p) for p in offset_outline(m, 0))
    l8 = next(li for li in m.lintels if 'D2-OE' in li['over'])
    bad = [li for li in m.lintels if li['tie_clear'] < 0]
    need = d.TIE_MIN - min(li['tie_clear'] for li in bad) if bad else None
    L = [
        f'ROOF: {d.ROOF_SLOPE * 12:g}:12 monoslope rising to plan north; '
        f'{d.ROOF_PANEL:g}" PIR panel, {d.ROOF_OVERHANG:g}" overhang (assumed).',
        f'TIE BEAM: CIP, {d.TIE_MIN:g}" min. S-wall block {fmt_fi(d.S_WALL_CMU)} '
        f'(10 courses) + {d.TIE_MIN:g}" beam = {fmt_fi(d.S_WALL_CMU + d.TIE_MIN)} '
        'at the S wall exterior block face.',
        f'Tie-beam top (exterior block face): low {fmt_fi(lo)} (A6, master '
        f'bath S curve), high {fmt_fi(hi)} (B).',
        'Block stops at the highest course leaving the minimum beam, stepping '
        'at module joints; beam (tan) fills to the roof plane.',
        'High windows HW1-4 + RW1: head at the block top, tie beam is the lintel.',
        f'L8 (D2 office door): top of lintel {fmt_fi(l8["bottom"] + d.LINTEL_H)}; '
        f'clearance under a {d.TIE_MIN:g}" beam {l8["tie_clear"]:+.2f}" at its S end: '
        'DOES NOT CLEAR.',
        f'Clearing every lintel ({", ".join(li["id"] for li in bad)}) needs the '
        f'S-wall beam >= {need:.2f}" ({fmt_fi(need)}); clearing L8 / L1 alone '
        f'needs {d.TIE_MIN - l8["tie_clear"]:.2f}" ({fmt_fi(d.TIE_MIN - l8["tie_clear"])}).'
        if bad else 'All precast lintels clear the tie beam.',
        'Or: let the tie beam drop to the head and serve as the lintel there '
        '(no precast lintel).',
    ]
    return L


def draw(m: Model) -> str:
    sh = Sheet()
    sh.text(24, 26, 'CMU ADU: EXTERIOR ELEVATIONS', size=15, weight='bold')
    sh.text(330, 26, 'generated by cmu/gen_elev.py from cmu/design.py; '
            'heights from the model (tie-beam plane, stepped block tops)',
            size=8, fill='#555')
    # layout: two columns x two rows of projected views, detail + notes below
    col_x = (40, 640)
    row_y = (230, 470)                 # finished-floor baselines
    order = (('NORTH', 0, 0), ('SOUTH', 1, 0), ('EAST', 0, 1), ('WEST', 1, 1))
    for name, c, r in order:
        v = View(m, name, VIEWS[name], col_x[c], row_y[r], K)
        draw_view(sh, v)
    draw_oe_detail(sh, m, 70, 735)
    # notes
    x, y = 470, 560
    sh.text(x, y, 'NOTES', size=11, weight='bold')
    y += 15
    for ln in notes(m):
        bad = 'NOT' in ln
        sh.text(x, y, ln, size=8, fill=C_BAD if bad else '#111',
                weight='bold' if bad else 'normal')
        y += 13
    y += 6
    legend = [(C_TIE, 'CIP tie beam'), (C_CIP, 'CIP wall / jamb pour'),
              (C_WALL, 'CMU (course lines light grey)'), (C_ROOF, 'roof panel')]
    for i, (c, s) in enumerate(legend):
        xx = x + i * 170
        sh.add(f'<rect x="{xx}" y="{y}" width="18" height="10" fill="{c}" '
               'stroke="#333" stroke-width="0.5"/>')
        sh.text(xx + 23, y + 9, s, size=8)
    y += 22
    sh.line([(x, y - 4), (x + 18, y - 4)], stroke=C_LINTEL, sw=0.8,
            extra='stroke-dasharray="3 2"')
    sh.text(x + 23, y, 'precast lintel (red = cuts into the min. tie beam)', size=8)
    sh.line([(x + 300, y - 4), (x + 318, y - 4)], stroke=C_HIGH, sw=1.2)
    sh.text(x + 323, y, 'high window (head at tie beam)', size=8)
    return sh.svg()


def write(m: Model | None = None):
    import fitz
    m = m or Model(design)
    os.makedirs(OUT, exist_ok=True)
    svg = draw(m)
    p = os.path.join(OUT, 'cmu_elevations.svg')
    with open(p, 'w', encoding='utf-8') as f:
        f.write(svg)
    doc = fitz.open('svg', svg.encode('utf-8'))
    pdf = fitz.open('pdf', doc.convert_to_pdf())
    pdf.save(os.path.join(OUT, 'cmu_elevations.pdf'))
    return p


if __name__ == '__main__':
    print('wrote', write())
