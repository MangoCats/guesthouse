"""Exterior elevations of the CMU2 design: cmu2/out/cmu2_elevations.svg / .pdf,
plus one letter-landscape sheet per view: cmu2/out/cmu2_elev_<view>_letter.pdf

    python cmu2/gen_elev.py        (also run by gen_cmu2.py)

Four projected views (from plan north, south, east, west: SHEET axes, not
true north) plus an unfolded elevation of the office east wall (OE) seen
from the notch, which a projected view cannot show.

Heights come from the model (cmu2_model.Model):
  * the CIP tie-beam top is the roof bearing plane: S_WALL_CMU + S_WALL_TIE
    at the S wall's exterior block face, rising ROOF_SLOPE toward plan north;
  * the roof (ROOF_LAYERS) + standing seam sits on that plane; its edge
    is gen_cmu2.roof_outline (overhang, with the straight N and S edges);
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
from cmu2_model import MOD, Arc, Line, Model, fmt_fi   # noqa: E402
from gen_cmu2 import (LETTER_H, LETTER_MARGIN, LETTER_W, arc_pts, entry_beam, gutter, notch_beam,   # noqa: E402
                     offset_outline, offset_pline, roof_outline, svg_bbox, wrap)

OUT = os.path.join(HERE, 'out')
PAGE_W, PAGE_H = 1224, 792        # 17 x 11 in at 72 px/in
K = 13.5 / 12                     # 3/16" = 1'-0": px per inch
KD = 18 / 12                      # 1/4" = 1'-0" for the OE detail

C_WALL = '#f4f4f4'
C_TIE = '#d9c08a'
C_CIP = '#e8cf8f'
C_ROOF = '#cfcfcf'
C_METAL = '#8f9ba6'
C_GUTTER = '#fbfbfb'
C_LINTEL = '#1f5fa8'
C_BAD = '#d01818'
C_HIGH = '#1b1a6b'
C_COURSE = '#c8c8c8'
C_WARN = '#b85a00'
C_DIM = '#0b5d3b'

ENV = design.INSUL_T + design.EIFS_T            # EIFS face is ENV outside block
C_MESH = '#8a4b12'                              # top of the heavy mesh

VIEWS = {                     # name: (direction from building toward viewer)
    'NORTH': (0.0, 1.0),
    'SOUTH': (0.0, -1.0),
    'EAST': (1.0, 0.0),
    'WEST': (-1.0, 0.0),
}


class Sheet:
    def __init__(self, w=PAGE_W, h=PAGE_H, min_px=0.0):
        self.el = []
        self.min_px = min_px                     # smallest text (the ANSI C sheets: 8 pt at 11x17)
        self.w, self.h = w, h

    def add(self, s):
        self.el.append(s)

    def poly(self, pts, fill='none', stroke='#000', sw=0.6, extra=''):
        """Filled polygon; its outline is a separate closed polyline (the
        PDF conversion drops a stroked polygon's closing side)."""
        d = ' '.join(f'{x:.2f},{y:.2f}' for x, y in pts)
        if fill != 'none':
            self.add(f'<polygon points="{d}" fill="{fill}" stroke="none"/>')
        if stroke != 'none':
            x0, y0 = pts[0]
            self.add(f'<polyline points="{d} {x0:.2f},{y0:.2f}" fill="none" '
                     f'stroke="{stroke}" stroke-width="{sw}" '
                     f'stroke-linejoin="miter" {extra}/>')

    def line(self, pts, stroke='#000', sw=0.6, extra=''):
        d = ' '.join(f'{x:.2f},{y:.2f}' for x, y in pts)
        self.add(f'<polyline points="{d}" fill="none" stroke="{stroke}" '
                 f'stroke-width="{sw}" {extra}/>')

    def text(self, x, y, s, size=9, anchor='start', fill='#111', weight='normal',
             rot=0.0):
        size = max(size, self.min_px)
        tr = f' transform="rotate({rot:.2f} {x:.2f} {y:.2f})"' if rot else ''
        self.add(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}"{tr} '
                 f'font-family="Helvetica, Arial, sans-serif" '
                 f'text-anchor="{anchor}" fill="{fill}" font-weight="{weight}">'
                 f'{escape(s)}</text>')

    def svg(self):
        return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" '
                f'height="{self.h}" viewBox="0 0 {self.w} {self.h}">\n'
                f'<rect width="100%" height="100%" fill="#fff"/>\n'
                + '\n'.join(self.el) + '\n</svg>\n')


def course_joints(m, lid, zc):
    """Head-joint positions (s) in the course at zc on run lid: every block
    end strictly inside the run, including a piece's first / last block end.
    At a corner the course that stops 8" short of the run end butts the
    perpendicular wall's block, seen end-on: that joint is drawn too."""
    L = m.lengths[lid]
    return {round(e, 4) for pc in m.course_pieces(lid, zc) for u in pc.units
            for e in (u.s0, u.s1) if 1e-6 < e < L - 1e-6}


def joint_holes(m, lid):
    """(s0, s1, z0, z1) boxes on run lid where head joints are not drawn:
    each opening from sill to head, and its precast lintel (8" bearing past
    each jamb) in the lintel course only; below that course the jamb block's
    joints are real and are drawn.  Round windows are not holes: their white
    ellipse covers the joints behind them."""
    holes = []
    for o in m.openings:
        if (o.run == lid and o.kind not in ('penetration', 'round')
                and o.head is not None):
            j0, j1 = m.op_s[o.id]
            holes.append((j0, j1, o.sill or 0.0, o.head))
            for a, b in m.cip_s[o.id]:          # poured piers: no block joints
                holes.append((a, b, 0.0, o.head))
            if m.has_lintel(o):
                b = design.LINTEL_BEARING
                holes.append((j0 - b, j1 + b, o.head, o.head + design.LINTEL_H))
    return holes


def lintel_outline(m, li):
    """Precast lintel outline in (s, z): the underside steps up by the notch
    depth across each notched (door) rough opening, so a door lintel reads
    as the notched section it is, not a plain 8" rectangle."""
    z0, z1 = li['bottom'], li['bottom'] + design.LINTEL_H
    n = li.get('notch', 0.0)
    pts = [(li['s0'], z0)]
    if n > 0:
        for a, b in sorted(li['notches']):
            a, b = max(a, li['s0']), min(b, li['s1'])
            if b - a > 1e-6:
                pts += [(a, z0), (a, z0 + n), (b, z0 + n), (b, z0)]
    return pts + [(li['s1'], z0), (li['s1'], z1), (li['s0'], z1)]


# --------------------------------------------------------------------------
def facets(m: Model):
    """Exterior EIFS-face facets: dicts with pa, pb (plan), nrm (outward),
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
        ring = roof_outline(m)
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


def _poly_pts(e):
    d = e.split('points="', 1)[1].split('"', 1)[0]
    return [tuple(map(float, xy.split(','))) for xy in d.split()]


def _text_xy(e):
    return (float(e.split(' x="', 1)[1].split('"', 1)[0]),
            float(e.split(' y="', 1)[1].split('"', 1)[0]))


def _inside(q, pts):
    """Point q strictly inside polygon pts (even-odd)."""
    x, y = q
    c = False
    for (x1, y1), (x2, y2) in zip(pts, pts[1:] + pts[:1]):
        if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
            c = not c
    return c


def draw_view(sh: Sheet, v: View, title: bool = True):
    m = v.m
    d = design
    # roof (filled first; walls in front cover its far, lower parts):
    # ceiling, rafters and plywood on the tie-beam plane, standing-seam
    # metal on top
    ring = roof_outline(m)
    base = [m.tie_top(p) for p in ring]
    layers = [(0.0, d.ROOF_T, C_ROOF),
              (d.ROOF_T, d.ROOF_T + d.ROOF_SEAM, C_METAL)]
    top_z = [z + layers[-1][1] for z in base]
    # roof surfaces, far side first: from the low (south) side the top is
    # visible, from the high side the soffit
    surf = [(0.0, C_ROOF), (d.ROOF_T, C_ROOF),
            (d.ROOF_T + d.ROOF_SEAM, C_METAL)]
    top_seen = v.d[1] * d.ROOF_SLOPE < 0
    for dz, col in (surf if top_seen else surf[::-1]):
        sh.poly([v.P(p, z + dz) for p, z in zip(ring, base)], fill=col,
                stroke='none')
    edges = []
    for i in range(len(ring)):
        j = (i + 1) % len(ring)
        a, b = ring[i], ring[j]
        if math.dist(a, b) < 1e-6:
            continue
        u = (b[0] - a[0], b[1] - a[1])
        L = math.hypot(*u)
        nrm = (-u[1] / L, u[0] / L)              # outward (left of CW walk)
        quads = [([v.P(a, base[i] + z0), v.P(b, base[j] + z0),
                   v.P(b, base[j] + z1), v.P(a, base[i] + z1)], col)
                 for z0, z1, col in layers]
        for q, col in quads:
            sh.poly(q, fill=col, stroke='none')
        if nrm[0] * v.d[0] + nrm[1] * v.d[1] > 1e-6:
            edges.append((v.depth(lerp(a, b, 0.5)), 'roof', quads))

    # walls and roof edges (fascia), painter's order: far to near
    items = [(v.depth(lerp(f['pa'], f['pb'], 0.5)), 'wall', f)
             for f in facets(m)
             if f['nrm'][0] * v.d[0] + f['nrm'][1] * v.d[1] > 1e-6]
    if v.d[1] > 1e-6:                            # the entry beam, seen from the N only
        q = entry_beam(m)
        a, b = (q['x0'] + ENV, q['y1'] + ENV), (q['x1'] - ENV, q['y1'] + ENV)
        items.append((v.depth(lerp(a, b, 0.5)), 'beam', (a, b, q['z'], 'ENTRY BEAM (CIP)')))
    if v.d[1] < -1e-6:                           # the notch beam, seen from the S only
        q = notch_beam(m)
        a, b = (q['end'](-ENV, -ENV), -ENV), (q['x0'] + ENV, -ENV)
        items.append((v.depth(lerp(a, b, 0.5)), 'beam', (a, b, q['z'], 'NOTCH BEAM (CIP)')))
    rims = [(v.depth(c), 'gutter', q) for c, n, q in gutter_faces(m)
            if n[0] * v.d[0] + n[1] * v.d[1] > 1e-6]
    items += rims
    ds = gutter(m)['ds']
    if v.name != 'NORTH':                        # the downspout: in front of S2 where S2 is seen
        z_ = v.depth(ds['path'][-1][0])
        if ds['n'][0] * v.d[0] + ds['n'][1] * v.d[1] > 1e-6:
            z_ = min([z_] + [i[0] for i in items if i[1] == 'wall' and i[2].get('lid') in ('S2', 'S2C')]) - 0.01
        items.append((z_, 'downspout', None))
    i0 = len(sh.el)
    owner = []                    # painter item index of each element from i0
    for k_, (_, kind, obj) in enumerate(sorted(items + edges, key=lambda e: -e[0])):
        if kind == 'wall':
            draw_facet(sh, v, obj)
        elif kind == 'gutter':
            sh.poly([v.P(*q) for q in obj], fill=C_GUTTER, stroke='#333', sw=0.6)
        elif kind == 'downspout':
            draw_downspout(sh, v)
        elif kind == 'beam':
            a, b, z, name_ = obj
            sh.poly([v.P(a, z), v.P(b, z), v.P(b, m.tie_top(b)), v.P(a, m.tie_top(a))],
                    fill=C_TIE, stroke='#555', sw=0.5)
            x, y = v.P(lerp(a, b, 0.5), z)
            dy = -4 * v.k
            if name_.startswith('NOTCH'):        # under the beam, clear of L7's label
                x, y = v.P(lerp(a, b, 0.7), z)
                dy = 11 * v.k
            if name_.startswith('NOTCH') and abs(v.d[0]) <= 1e-6:
                name_ = 'NOTCH BEAM'
            elif name_.startswith('NOTCH'):
                name_ = ''                   # oblique view: no room, the tan says it
            sh.text(x, y + dy, name_, size=6, anchor='middle', fill='#5a4310')
        else:
            draw_edge(sh, obj)
        owner += [k_] * (len(sh.el) - i0 - len(owner))

    # the walls are all under the roof: where the roof's top surface faces the
    # viewer (rising away from it), it hides every wall above the eave
    if top_seen:
        sh.poly([v.P(p, z) for p, z in zip(ring, top_z)], fill=C_METAL,
                stroke='#333', sw=0.6)
        for _, _, quads in edges:
            draw_edge(sh, quads)
        for _, _, q in sorted(rims, key=lambda e: -e[0]):
            sh.poly([v.P(*p) for p in q], fill=C_GUTTER, stroke='#333', sw=0.6)
    # wall text on top, so a nearer fascia or pour cannot clip a label; a
    # label whose anchor a nearer face covers stays hidden (dropped)
    seg = sh.el[i0:]
    owner += [len(items) + len(edges)] * (len(seg) - len(owner))   # roof top
    polys = [(owner[i], _poly_pts(e)) for i, e in enumerate(seg)
             if e.startswith('<polygon')]
    keep = []
    for i, e in enumerate(seg):
        if e.startswith('<text'):
            q = _text_xy(e)
            if any(k > owner[i] and _inside(q, pts) for k, pts in polys):
                continue
            keep.append(e)
    sh.el[i0:] = [e for e in seg if not e.startswith('<text')] + keep

    # the plumbing vent past the roof's W edge (P-102), outside everything there
    if v.name in ('WEST', 'SOUTH', 'NORTH'):
        import gen_sheets as gs
        pts, r = gs.vent_routes(m)['V1'][-3:], gs.VENT_OD['V1'] / 2
        x1 = v.P(pts[1][:2], 0)[0]
        z0, z1 = pts[1][2], pts[2][2]
        Q = lambda dh, z: (x1 + dh * v.k, v.oy - z * v.k)
        if v.name != 'WEST':                     # the level piece, from the EIFS out; from the S the
            # roof slopes up in front of it, so it shows only past the roof's edge
            xs = v.P((-ENV - (design.ROOF_OVERHANG if v.name == 'SOUTH' else 0.0), pts[0][1]), 0)[0]
            sh.poly([(xs, Q(0, z0 - r)[1]), Q(0, z0 - r), Q(0, z0 + r), (xs, Q(0, z0 + r)[1])], fill='#fff', sw=0.6)
        sh.poly([Q(-r, z0 - r), Q(r, z0 - r), Q(r, z1), Q(-r, z1)], fill='#fff', sw=0.6)
        if v.name == 'WEST':
            sh.text(*Q(r + 3, z1 - 3), 'plumbing vent', size=5.5)

    # roof height dimensions (from FF)
    hi, lo = roof_extremes(m)
    dims = {'NORTH': (hi,), 'SOUTH': (lo,), 'EAST': (hi, lo), 'WEST': (hi, lo)}
    short = {id(hi): 'T.O. roof', id(lo): 'U/S roof'}
    for e in dims.get(v.name, ()):
        level_dim(sh, v, e[0], e[1], f'{fmt_fi(e[1])} {short[id(e)]}')

    # finished floor line + title
    xa, xb = v.ox - 6, v.ox + v.width + 6
    sh.line([(xa, v.oy), (xb, v.oy)], stroke='#333', sw=0.8,
            extra='stroke-dasharray="6 3"')
    sh.text(xa, v.oy + 11, 'FF 0\'-0"', size=8, fill='#333')
    if not title:
        return
    sh.text(v.ox, v.oy + 30, f'{v.name} ELEVATION', size=12, weight='bold')
    sh.text(v.ox + 150, v.oy + 30, '3/16" = 1\'-0"  (viewed from plan '
            f'{v.name.lower()}, sheet axes)', size=8, fill='#444')


def roof_extremes(m: Model):
    """((p, z, label) of the highest roof point: top of the standing seam,
    (p, z, label) of the roof's lowest underside)."""
    d = design
    ring = roof_outline(m)
    ph = max(ring, key=m.tie_top)
    pl = min(ring, key=m.tie_top)
    zh = m.tie_top(ph) + d.ROOF_T + d.ROOF_SEAM
    zl = m.tie_top(pl)
    return ((ph, zh, f'{fmt_fi(zh)} top of roof (seam), N edge'),
            (pl, zl, f'{fmt_fi(zl)} underside of roof, S2 / BD eave corner (CIP corner)'))


def level_dim(sh: Sheet, v, p, z, label):
    """Vertical dimension FF -> z beside the view, on the side nearer p,
    with a dashed extension from the point."""
    hx = (v.h(p) - v.x0) * v.k
    right = hx > v.width / 2
    x = v.ox + v.width + 14 if right else v.ox - 14
    px, py = v.P(p, z)
    y0 = v.oy
    sh.line([(px, py), (x + (4 if right else -4), py)], stroke=C_DIM, sw=0.4,
            extra='stroke-dasharray="3 2"')
    sh.line([(x, y0), (x, py)], stroke=C_DIM, sw=0.6)
    for yy in (y0, py):
        sh.line([(x - 3, yy - 3), (x + 3, yy + 3)], stroke=C_DIM, sw=0.9)   # as gen_cmu2.tick
    if not right:                                    # room for the text: the page sets it larger
        sh.line([(x - 11, y0), (x - 11, py)], stroke='none', sw=0)
    outer = x + (10 if right else -4)
    tx = outer if outer + 2 < PAGE_W else x - 4      # inside near the page edge
    sh.text(tx, (y0 + py) / 2, label, size=7, anchor='middle', fill=C_DIM,
            weight='bold', rot=-90)


def gutter_faces(m: Model):
    """The gutter's outside faces and end caps: (middle, outward normal, [(plan, z)...])."""
    g, h = gutter(m), design.GUTTER['h']
    out = []
    for q in g['legs']:
        u = (q['b'][0] - q['a'][0], q['b'][1] - q['a'][1])
        n = (-u[1] / q['L'], u[0] / q['L'])
        out.append((lerp(q['ao'], q['bo'], 0.5), n,
                    [(q['ao'], q['za'] - h), (q['bo'], q['zb'] - h), (q['bo'], q['zb']), (q['ao'], q['za'])]))
    for q, s, a, b, z in ((g['legs'][0], -1, 'a', 'ao', 'za'), (g['legs'][-1], 1, 'b', 'bo', 'zb')):
        u = [s * (q['b'][i] - q['a'][i]) / q['L'] for i in (0, 1)]
        out.append((lerp(q[a], q[b], 0.5), u, [(q[a], q[z] - h), (q[b], q[z] - h), (q[b], q[z]), (q[a], q[z])]))
    return out


def draw_downspout(sh: Sheet, v):
    """The round downspout in view v: a band as wide as the pipe.  Two strokes, since a jog
    seen from the side can turn back on itself, where a mitred outline would spike."""
    ds = gutter(v.m)['ds']
    q = ds['path'][:4] if v.name == 'WEST' else [*ds['path'], ds['foot']]           # its drop is behind the house
    p, w = [v.P(*c) for c in q], design.GUTTER['od'] * v.k
    for col, sw in (('#000', w + 0.6), (C_GUTTER, w - 0.6)):
        sh.line(p, stroke=col, sw=sw, extra='stroke-linejoin="round"')


def draw_edge(sh: Sheet, quads):
    """Roof edge (fascia): one quad per layer, bottom to top."""
    for q, col in quads:
        sh.poly(q, fill=col, stroke='#333', sw=0.5)


def cells(sa, sb, L):
    """8" module cells (from the run start) covering [sa, sb], including the
    EIFS wrap before the block start (sa < 0) at a corner."""
    i = int(math.floor(sa / MOD))
    out = []
    while True:
        a, b = max(sa, i * MOD), min(sb, (i + 1) * MOD)
        if b - a > 1e-6:
            out.append((a, b, min(max((a + b) / 2, 0.0), L)))
        if (i + 1) * MOD >= sb:
            break
        i += 1
    return out


def mesh_line(sh: Sheet, v: View, pa, pb):
    """Top of the EIFS's ultra-high-impact mesh; openings are drawn over it."""
    z = design.EIFS_HI - design.FF_GRADE
    sh.line([v.P(pa, z), v.P(pb, z)], stroke=C_MESH, sw=0.8, extra='stroke-dasharray="7 3"')


def draw_facet(sh: Sheet, v: View, f):
    m = v.m
    pa, pb = f['pa'], f['pb']
    ta, tb = m.tie_top(pa), m.tie_top(pb)
    wall = [v.P(pa, 0), v.P(pb, 0), v.P(pb, tb), v.P(pa, ta)]
    if f['mat'] == 'CIP':          # stroked in its fill: no seams between facets
        sh.poly(wall, fill=C_CIP, stroke=C_CIP, sw=0.4)
        sh.line([v.P(pa, ta), v.P(pb, tb)], stroke='#555', sw=0.5)
        sh.line([v.P(pa, 0), v.P(pb, 0)], stroke='#000', sw=0.8)
        mesh_line(sh, v, pa, pb)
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
    # head joints (running bond), skipping openings and lintels
    holes = joint_holes(m, lid)
    for zc in range(0, int(zmax), int(MOD)):
        joints = course_joints(m, lid, zc)
        for sj in sorted(joints):
            if not (f['sa'] + 1e-6 < sj < f['sb'] - 1e-6):
                continue
            if any(m.cmu_top(lid, x) <= zc + 1e-6
                   for x in (max(sj - 0.01, 0), min(sj + 0.01, L))):
                continue
            if any(h0 - 1e-6 <= sj <= h1 + 1e-6 and s0 - 1e-6 <= zc < s1 - 1e-6
                   for h0, h1, s0, s1 in holes):
                continue
            sh.line([P(sj, zc), P(sj, zc + MOD)], stroke=C_COURSE, sw=0.35)
    mesh_line(sh, v, pa, pb)
    # tie-beam heads: the beam drops to the opening head (no precast lintel)
    for bl in m.beam_lintels:
        if bl['run'] != lid:
            continue
        a, b = bl['s0'], bl['s1']
        sh.poly([P(a, bl['bottom']), P(b, bl['bottom']),
                 P(b, m.tie_top(m.pt(lid, b, -ENV))),
                 P(a, m.tie_top(m.pt(lid, a, -ENV)))],
                fill=C_TIE, stroke='#555', sw=0.5)
        x, y = P((a + b) / 2, bl['bottom'])
        sh.text(x, y - 3, bl['id'],
                size=6, anchor='middle',
                fill=C_WARN if bl['short'] > 1 / 64 else '#5a4310')
    # wall penetrations: plain circles, centred in their block course
    for o in m.openings:
        if o.run != lid or o.kind != 'penetration':
            continue
        if o.run == 'NE':          # faces the office across the notch: hidden in every view
            continue
        s0, s1 = m.op_s[o.id]
        zc = m.pen_z(o)
        c = P((s0 + s1) / 2, zc)
        u = m.geo[lid]['u']
        sx = abs(u[0] * v.r[0] + u[1] * v.r[1])
        rx, ry = (s1 - s0) / 2 * sx * v.k, (s1 - s0) / 2 * v.k
        sh.add(f'<ellipse cx="{c[0]:.2f}" cy="{c[1]:.2f}" rx="{rx:.2f}" '
               f'ry="{ry:.2f}" fill="#fff" stroke="#000" stroke-width="0.8"/>')
        # label right of the circle, dropped below it (clear of the tie beam)
        # unless the penetration is low on the wall
        under = o.id == 'BATH-FAN'                  # under its circle: clear of W3-MB beside it
        words = design.PEN_NAMES.get(o.id, o.id)
        two = (o.id, v.name) in (('ERV-IN', 'NORTH'), ('ERV-OUT', 'SOUTHWEST'))    # two lines: W2-BR, the downspout right beside it
        for i, w_ in enumerate(words.split(' ', 1) if two else [words]):
            sh.text(c[0] if under else c[0] + rx + 1.5, c[1] + (2 if zc < 30 else ry + 6) + 8.5 * i, w_, size=5.5,
                    anchor='middle' if under else 'start', fill='#000')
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
            sh.text(c[0], c[1] + 2.3, o.id, size=6.5, anchor='middle', fill=col)
            continue
        rect = [P(r0, sill), P(r1, sill), P(r1, head), P(r0, head)]
        sh.poly(rect, fill='#fff', stroke=col, sw=1.0 if o.high else 0.8)
        for a, b in m.cip_s[o.id]:          # piers + jamb pours, floor up
            top = head if (r0 - 1e-6 <= a and b <= r1 + 1e-6) or \
                (a < r0 < b) or (a < r1 < b) else o.head
            sh.poly([P(a, 0), P(b, 0), P(b, top), P(a, top)],
                    fill=C_CIP, stroke='#555', sw=0.4)
        if o.kind == 'window':                 # operation marks as A-601
            import gen_sheets
            typ = gen_sheets.WINDOWS.get(o.id, ('', 'fixed', ''))[1]
            if o.id == 'W1':                       # stands on its counter, seen edge on
                ct = design.W1_CTR
                sill = ct['top']
                sh.poly([P(r0, sill - ct['stone']), P(r1, sill - ct['stone']), P(r1, sill), P(r0, sill)],
                        fill='#666', stroke=col, sw=0.5)
            flip = P(r0, 0)[0] > P(r1, 0)[0]       # run s grows to the viewer's left
            Q = lambda fx, fz: P(r1 - fx * (r1 - r0) if flip else r0 + fx * (r1 - r0),
                                 sill + fz * (head - sill))

            def ln(pts, kind):
                if kind == 'swing':
                    sh.line(pts, stroke=col, sw=0.5, extra='stroke-dasharray="3 2"')
                elif kind == 'arrow':
                    sh.line(pts, stroke=col, sw=0.5)
                    (ax, ay), (bx, by) = pts
                    sg = 1 if bx > ax else -1
                    sh.line([(bx - sg * 2, by - 1.2), (bx, by), (bx - sg * 2, by + 1.2)],
                            stroke=col, sw=0.5)
                else:
                    sh.line(pts, stroke=col, sw=0.9 if kind == 'meet' else 0.5)
            gen_sheets.window_glyph(typ, Q, ln)
        if o.kind == 'door':
            import gen_sheets
            lite = gen_sheets.door_lite(o, r0, r1)
            if lite:
                a, b, za, zb = lite
                sh.poly([P(a, za), P(b, za), P(b, zb), P(a, zb)], fill='#fff', stroke=col, sw=0.6)
        lx, ly = P((r0 + r1) / 2, sill)
        sh.text(lx, ly - 3, o.id, size=6.5, anchor='middle', fill=col)
    # precast lintels
    for li in m.lintels:
        if li['run'] != lid:
            continue
        bad = li['tie_clear'] is not None and li['tie_clear'] < 0
        col = C_BAD if bad else C_LINTEL
        z0, z1 = li['bottom'], li['bottom'] + design.LINTEL_H
        sh.poly([P(s, z) for s, z in lintel_outline(m, li)],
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
        sh.poly([P(s, z) for s, z in lintel_outline(m, li)],
                fill='#fbe3e3' if bad else 'none', stroke=col, sw=1.0)
        sh.text((X(li['s0']) + X(li['s1'])) / 2, Y(z0) - 8 * k / 2 + 3,
                f'{li["id"]} precast 8x8, top {fmt_fi(z1)}', size=7,
                anchor='middle', fill=col)
        # where does the beam-bottom line cross the lintel top?
        s_s = max(li['s0'], li['s1'])                # south end (s grows S)
        lim = tz(s_s) - design.TIE_MIN
        x, y = P(s_s, z1)
        sh.line([(x, y), (x + 22, y - 26)], stroke=col, sw=0.5)
        sh.text(x + 24, y - 28, f'S end: beam bottom may be {fmt_fi(lim)}, '
                f'lintel top {fmt_fi(z1)}: {li["tie_clear"]:+.2f}"', size=7,
                fill=col, weight='bold')
    sh.line([P(sa, 0), P(sb, 0)], stroke='#000', sw=0.9)
    sh.poly([P(sa, 0), P(sb, 0), P(sb, tz(sb)), P(sa, tz(sa))], fill='none',
            stroke='#000', sw=0.9)
    # level marks
    for z, lbl in ((0, 'FF 0\'-0"'), (design.S_WALL_CMU, 'S-wall block top 6\'-8"')):
        sh.line([(X(sb) - 10, Y(z)), (X(sa) + 6, Y(z))], stroke='#888', sw=0.4,
                extra='stroke-dasharray="2 2"')
        sh.text(X(sa) + 8, Y(z) + 3, lbl, size=7, fill='#555')
    sh.text(X(sa), oy + 12, 'N (K17) ->', size=7, anchor='end', fill='#555')
    sh.text(X(sb), oy + 12, '<- S (K18)', size=7, fill='#555')
    sh.text(X(sb), oy + 30, 'OFFICE EAST WALL (OE) from the notch', size=11,
            weight='bold')
    sh.text(X(sb), oy + 42, '1/4" = 1\'-0"; S end on the left, N end (K17) on '
            'the right', size=8, fill='#444')


def notes(m: Model):
    d = design
    beam = getattr(d, 'S_WALL_TIE', d.TIE_MIN)
    lo = min(m.tie_top(p) for p in offset_outline(m, 0))
    hi = max(m.tie_top(p) for p in offset_outline(m, 0))
    l8 = next(li for li in m.lintels if 'D2-OE' in li['over'])
    bad = [li for li in m.lintels if li['tie_clear'] < 0]
    need = beam - min(li['tie_clear'] for li in bad) if bad else None
    L = [
        f'ROOF: {d.ROOF_SLOPE * 12:g}:12 monoslope rising to plan north (A-103); '
        f'{d.ROOF_BUILD} = {fmt_in(d.ROOF_T)}, standing-seam metal over '
        f'(~{d.ROOF_SEAM:g}" seams).',
        f'Overhang {d.ROOF_OVERHANG:g}" past the EIFS; N edge straight across N, '
        f'{d.ROOF_OVERHANG:g}" beyond B; S edge straight over to BD (roofs the notch)'
        + ('; sharp eave corners (no rounded eaves).'
           if getattr(d, 'ROOF_SHARP', False) else '.'),
        f'TIE BEAM: CIP. S wall: block {fmt_fi(d.S_WALL_CMU)} (10 courses) + '
        f'{fmt_fi(beam)} beam = {fmt_fi(d.S_WALL_CMU + beam)}; {d.TIE_MIN:g}" min. '
        'elsewhere. Heights at the exterior block face.',
        f'Tie-beam top (exterior block face): low {fmt_fi(lo)} (master bath S '
        f'corner, CIP), high {fmt_fi(hi)} (B).',
        'Block stops at the highest course leaving the minimum beam, stepping '
        'at module joints; beam (tan) fills to the roof plane.',
        'High windows HW1-3 + RW1: head at the block top, tie beam is the lintel; '
        'square HW jambs on the 8" block module (no cuts).',
        *([f'{", ".join(li["id"] for li in bad)} still cuts the min. beam '
         f'({min(li["tie_clear"] for li in bad):+.2f}"): NOT CLEAR. Needs an S-wall beam '
         f'>= {fmt_fi(need)}, or the tie beam dropped to serve as its lintel.'
        ] if bad else []),
    ] + [
        f'{bl["id"]} ({" + ".join(bl["over"])}): no precast lintel; the tie beam '
        f'drops to the {fmt_fi(bl["bottom"])} head, {bl["depth"][0]:.2f}-'
        f'{bl["depth"][1]:.2f}" deep'
        + (f' (CHECK: {bl["short"]:.2f}" under the {d.TIE_MIN:g}" min. at the S jamb).'
           if bl['short'] > 1 / 64 else '.')
        for bl in m.beam_lintels
    ] + [
        'Roof heights (green, from FF): ' + '; '.join(lbl for *_, lbl in roof_extremes(m))
        + '.',
    ]
    return L


def draw(m: Model) -> str:
    sh = Sheet()
    sh.text(24, 26, 'CMU2 ADU: EXTERIOR ELEVATIONS', size=15, weight='bold')
    sh.text(330, 26, 'generated by cmu2/gen_elev.py from cmu2/design.py; '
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
        warn = 'CHECK' in ln
        sh.text(x, y, ln, size=8,
                fill=C_BAD if bad else C_WARN if warn else '#111',
                weight='bold' if bad or warn else 'normal')
        y += 13
    y += 6
    legend = [(C_TIE, 'CIP tie beam'), (C_CIP, 'CIP wall / jamb pour'),
              (C_WALL, 'CMU (joints light grey)'), (C_ROOF, 'roof edge'),
              (C_METAL, 'standing seam')]
    for i, (c, s) in enumerate(legend):
        xx = x + i * 140
        sh.add(f'<rect x="{xx}" y="{y}" width="18" height="10" fill="{c}" '
               'stroke="#333" stroke-width="0.5"/>')
        sh.text(xx + 23, y + 9, s, size=8)
    y += 22
    sh.line([(x, y - 4), (x + 18, y - 4)], stroke=C_LINTEL, sw=0.8,
            extra='stroke-dasharray="3 2"')
    sh.text(x + 23, y, 'precast lintel', size=8)
    sh.line([(x + 300, y - 4), (x + 318, y - 4)], stroke=C_HIGH, sw=1.2)
    sh.text(x + 323, y, 'high window (head at tie beam)', size=8)
    return sh.svg()


def seen(v: View, f):
    """Facet faces the viewer."""
    return f['nrm'][0] * v.d[0] + f['nrm'][1] * v.d[1] > 1e-6


def view_extents(m: Model, v: View):
    """(roof eave to eave, EIFS face to face) horizontal extents in the
    view: ((h0, h1), (h0, h1)) in plan inches along the viewer's right."""
    rh = [v.h(p) for p in roof_outline(m)]
    wh = [v.h(p) for f in facets(m) for p in (f['pa'], f['pb'])]
    return (min(rh), max(rh)), (min(wh), max(wh))


def hdim(sh: Sheet, v: View, h0, h1, y, label, ext_from=None):
    """Horizontal dimension under the view at sheet y, with ticks and light
    extension lines up to ext_from (sheet y) when given."""
    xa, xb = v.ox + (h0 - v.x0) * v.k, v.ox + (h1 - v.x0) * v.k
    sh.line([(xa, y), (xb, y)], stroke=C_DIM, sw=0.6)
    for x in (xa, xb):
        sh.line([(x - 3, y + 3), (x + 3, y - 3)], stroke=C_DIM, sw=0.9)
        if ext_from is not None:
            sh.line([(x, ext_from + 2), (x, y + 3)], stroke=C_DIM, sw=0.3,
                    extra='stroke-dasharray="2 2"')
    sh.text((xa + xb) / 2, y - 2.5, label, size=7, anchor='middle', fill=C_DIM,
            weight='bold')


def elev_sections(m: Model, name: str, v: View):
    """The per-view information as [(heading, [line, ...])]: heights, roof,
    overall sizes, walls and openings seen (left to right).  Returns
    (sections, runs seen, openings seen)."""
    d = design
    (r0, r1), (w0, w1) = view_extents(m, v)
    hi, lo = roof_extremes(m)
    ring0 = offset_outline(m, 0)
    tlo = min(m.tie_top(p) for p in ring0)
    thi = max(m.tie_top(p) for p in ring0)
    beam = getattr(d, 'S_WALL_TIE', d.TIE_MIN)
    secs = [('HEIGHTS (from FF)', ['- ' + s for s in (
        f'Top of roof (seam), N edge: {fmt_fi(hi[1])}',
        f'Underside of roof, lowest (S2 / BD eave corner, CIP corner): '
        f'{fmt_fi(lo[1])}',
        f'Tie-beam top at the exterior block face: {fmt_fi(tlo)} low (S2 / BD corner) '
        f'to {fmt_fi(thi)} high (B)',
        f'S wall: block {fmt_fi(d.S_WALL_CMU)} (10 courses) + {fmt_fi(beam)} '
        f'CIP tie beam = {fmt_fi(d.S_WALL_CMU + beam)}',
        f'Tie beam {d.TIE_MIN:g}" min. elsewhere; block steps at 8" '
        'module joints, beam fills to the roof plane')])]
    if name == 'NORTH':
        q = entry_beam(m)
        secs[0][1].append(f'- Entry beam: {fmt_fi(q["clear"])} clear, underside {fmt_fi(q["z"])}')
    if name == 'SOUTH':
        q = notch_beam(m)
        secs[0][1].append(f'- Notch beam: {fmt_fi(q["clear"])} clear, underside {fmt_fi(q["z"])}')
    secs.append(('ROOF', ['- ' + s for s in (
        f'{d.ROOF_SLOPE * 12:g}:12 monoslope rising to plan north',
        f'{d.ROOF_BUILD} = {fmt_in(d.ROOF_T)}, standing-seam metal '
        f'(~{d.ROOF_SEAM:g}" seams)',
        f'Overhang {d.ROOF_OVERHANG:g}" past the EIFS; N edge straight '
        f'across N; S edge straight over to BD'
        + ('; sharp eave corners' if getattr(d, 'ROOF_SHARP', False) else ''))]))
    secs.append(('OVERALL (this view)', [f'- Roof, eave to eave: {fmt_fi(r1 - r0)}',
                                         f'- Walls, EIFS face to face: {fmt_fi(w1 - w0)}']))
    fs = [f for f in facets(m) if seen(v, f) and f['lid']]
    runs = []
    for f in sorted(fs, key=lambda f: v.h(lerp(f['pa'], f['pb'], 0.5))):
        if f['lid'] not in runs:
            runs.append(f['lid'])
    secs.append(('WALLS SEEN (left to right)',
                 ['; '.join(f'{lid} {fmt_fi(m.geo[lid]["L"])}' for lid in runs)
                  + ' (block face lengths)']))
    ops = [o for o in m.openings if o.run in runs and o.kind != 'penetration']
    ops.sort(key=lambda o: v.h(m.pt(o.run, sum(m.ro_s[o.id]) / 2, 0)))
    lines = []
    for o, (oid, run, kind, wh, sill, hd, lin) in zip(ops, opening_rows(m, ops)):
        lint = next((bl['id'] for bl in m.beam_lintels if o.id in bl['over']), None)
        li = next((li['id'] for li in m.lintels if o.id in li['over']), None)
        extra = (f'; tie beam {lint} is the lintel' if lint else
                 f'; precast lintel {li}' if li else
                 '; tie beam is the lintel' if o.high else '')
        lines.append(f'- {oid} ({run}) {kind}: {wh} RO, sill {sill}, head {hd}'
                     + extra)
    if lines:
        secs.append(('OPENINGS SEEN (left to right)', lines))
    return secs, runs, ops


OPENING_COLS = ('OPENING', 'WALL', 'TYPE', 'RO W x H', 'SILL', 'HEAD', 'LINTEL')


from cmu2_model import fmt_in  # noqa: E402


def opening_rows(m: Model, ops):
    """One row per opening, OPENING_COLS order: id, wall, type, rough
    opening width x height, sill, head (from FF), lintel."""
    rows = []
    for o in ops:
        r0_, r1_ = m.ro_s[o.id]
        sill = o.sill or 0.0
        hd = m.frame_head(o) if o.head is not None else sill
        kind = 'high window' if o.high else o.kind
        lint = next((bl['id'] for bl in m.beam_lintels if o.id in bl['over']), None)
        li = next((li['id'] for li in m.lintels if o.id in li['over']), None)
        lin = (f'tie beam {lint}' if lint else f'precast {li}' if li else
               'tie beam' if o.high else '-')
        rows.append((o.id, o.run, kind, f'{fmt_in(r1_ - r0_)} x {fmt_in(hd - sill)}',
                     fmt_fi(sill), fmt_fi(hd), lin))
    return rows


LETTER_COL = 150          # pt: info column on the left of the letter sheets


def draw_elev_letter(m: Model, name: str, info: dict | None = None) -> str:
    """Letter landscape sheet for one projected view: the elevation (with
    its roof-height and overall dimensions) scaled uniformly to fill the
    space right of an information column, inside 1/2" margins."""
    d = design
    v = View(m, name, VIEWS[name], 0.0, 0.0, 1.0)     # plan inches as units
    body = Sheet()
    draw_view(body, v, title=False)
    (r0, r1), (w0, w1) = view_extents(m, v)
    hdim(body, v, w0, w1, 20, f'{fmt_fi(w1 - w0)} EIFS face to face', ext_from=0)
    hdim(body, v, r0, r1, 38, f'{fmt_fi(r1 - r0)} roof, eave to eave')
    bx0, by0, bx1, by1 = svg_bbox(body.el)
    pad = 4
    bx0, by0, bx1, by1 = bx0 - pad, by0 - pad, bx1 + pad, by1 + pad
    M, gap = LETTER_MARGIN, 10
    ax = M + LETTER_COL + gap
    aw, ah = LETTER_W - M - ax, LETTER_H - 2 * M
    k = min(aw / (bx1 - bx0), ah / (by1 - by0))
    pw, ph = (bx1 - bx0) * k, (by1 - by0) * k
    ox, oy = ax + (aw - pw) / 2, M + (ah - ph) / 2
    sh = Sheet(LETTER_W, LETTER_H)
    sh.add(f'<g transform="translate({ox:.3f},{oy:.3f}) scale({k:.6f}) '
           f'translate({-bx0:.3f},{-by0:.3f})">')
    sh.el += body.el
    sh.add('</g>')
    # information column
    x, cw = M, LETTER_COL
    sh.line([(ax - gap / 2, M), (ax - gap / 2, LETTER_H - M)], stroke='#bbb', sw=0.4)
    y = M

    def text(s, size, weight='normal', fill='#111', dx=0.0, lead=1.25):
        nonlocal y
        for ln in wrap(s, size, cw - dx):
            y += size * lead
            sh.text(x + dx, y, ln, size=size, weight=weight, fill=fill)

    def head(s):
        nonlocal y
        y += 7
        text(s, 7.5, 'bold')
        y += 1

    text(f'{name} ELEVATION', 13, 'bold')
    text('CMU2 ADU, exterior', 7, 'bold', fill='#444')
    y += 2
    text(f'Viewed from plan {name.lower()} (sheet axes, not true north). '
         'Heights from finished floor, FF = 0\'-0".', 5.5, fill='#444')
    real = 72 / k                                   # real inches per paper inch
    text(f'Scale 1:{real:.0f} on letter paper (use the scale bar).', 5.5,
         fill='#444')
    y += 9
    seg = 12 * k * 2                                # 2 ft
    for i in range(5):
        sh.add(f'<rect x="{x + i * seg:.2f}" y="{y:.2f}" width="{seg:.2f}" '
               f'height="3" fill="{"#333" if i % 2 == 0 else "#fff"}" '
               'stroke="#333" stroke-width="0.4"/>')
    for i in (0, 5):
        sh.text(x + i * seg, y - 1.5, f"{2 * i}'", size=5, anchor='middle')
    y += 4

    secs, runs, ops = elev_sections(m, name, v)
    for h, lines in secs:
        head(h)
        for ln in lines:
            text(ln, 6)
    head('LEGEND')
    for c, s in ((C_TIE, 'CIP tie beam'), (C_CIP, 'CIP wall / jamb pour'),
                 (C_WALL, 'CMU (joints light grey)'), (C_ROOF, 'roof edge'),
                 (C_METAL, 'standing-seam metal')):
        sh.add(f'<rect x="{x:.2f}" y="{y + 2:.2f}" width="11" height="6" '
               f'fill="{c}" stroke="#333" stroke-width="0.4"/>')
        sh.text(x + 15, y + 7.5, s, size=6)
        y += 9
    sh.line([(x, y + 5), (x + 11, y + 5)], stroke=C_LINTEL, sw=0.8,
            extra='stroke-dasharray="3 2"')
    sh.text(x + 15, y + 7.5, 'precast lintel', size=6)
    y += 9
    sh.line([(x, y + 5), (x + 11, y + 5)], stroke=C_HIGH, sw=1.2)
    sh.text(x + 15, y + 7.5, 'high window (head at the tie beam)', size=6)
    y += 9
    sh.line([(x, y + 5), (x + 11, y + 5)], stroke=C_DIM, sw=0.8)
    sh.text(x + 15, y + 7.5, 'dimensions (green)', size=6)
    y += 9
    sh.text(x, LETTER_H - M, 'Generated by cmu2/gen_elev.py from cmu2/design.py.',
            size=5, fill='#777')
    if info is not None:                            # layout, for the tests
        info.update(k=k, draw=(ox, oy, ox + pw, oy + ph), area=(ax, M, ax + aw, M + ah),
                    col_bottom=y, runs=runs, openings=[o.id for o in ops])
    return sh.svg()


def write_letters(m: Model):
    """cmu2_elev_<view>_letter.pdf, one per projected view."""
    import fitz
    from svgdash import undash
    out = []
    for name in VIEWS:
        svg = draw_elev_letter(m, name)
        doc = fitz.open('svg', undash(svg).encode('utf-8'))
        pdf = fitz.open('pdf', doc.convert_to_pdf())
        p = os.path.join(OUT, f'cmu2_elev_{name.lower()}_letter.pdf')
        pdf.save(p)
        out.append(p)
    return out


def w1_section_det(m):
    """Det, 1:8: W1 and its counter cut N-S, looking east (outside at the left): the sill
    and the head, the glass between broken out.  x = n, inches in from the outside block face."""
    from gen_sheets import Det
    from gen_cmu2 import C_EIFS, C_INSUL
    c, w, t = design.W1_CTR, design.W1_WIN, design.WALL_T
    env, fo, ei = design.INSUL_T + design.EIFS_T, design.INSUL_T, design.EIFS_T
    det = Det(8)
    det.tick = 0.35
    Z0, Z1, Z2, Z3 = 33.0, 48.0, 74.5, 87.6         # shown: Z0..Z1 and Z2..Z3
    lo = lambda z: z - Z0
    hi = lambda z: z - Z2 + (Z1 - Z0) + 1.5
    CONC, STEEL, STONE, SEAL = '#d6d6d6', '#5a6b7a', '#77726e', '#1f5fbf'
    n0, n1 = w['n'], w['n'] + w['frame_d']
    # sill course, grouted, with its bar; EIFS below the counter
    det.rect(0, lo(Z0), t, lo(c['sill']), fill=CONC, sw=1.0)
    det.out.append(f'<circle cx="{t / 2 * det.Q:.1f}" cy="{-lo(36) * det.Q:.1f}" r="{0.31 * det.Q:.1f}" fill="#c0392b"/>')
    det.rect(-ei - fo, lo(Z0), -fo, lo(c['sill']), fill=C_EIFS, sw=0.5)
    det.rect(-fo, lo(Z0), 0, lo(c['sill'] - 0.2), fill=C_INSUL, sw=0.5)
    det.rect(-fo, lo(c['sill'] - 0.2), 0, lo(c['sill']), fill=C_EIFS, stroke='none')
    # bar, grout beside it, granite (it falls outward, too little to draw)
    zb, zt = c['sill'] + c['bar_t'], c['top']
    det.rect(0, lo(c['sill']), t, lo(zb), fill='#ececec', sw=0.5)
    det.rect(c['bar_n'][0], lo(c['sill']), c['bar_n'][1], lo(zb), fill=STEEL, sw=0.8)
    a, b = c['n']
    det.poly([(a, lo(zb)), (a + 0.6, lo(zb)), (a + 0.6, lo(zb) + 0.2), (a + 0.85, lo(zb) + 0.2), (a + 0.85, lo(zb)),
              (b, lo(zb)), (b, lo(zt)), (a, lo(zt))], fill=STONE, sw=1.0)
    for n in c['bolts_n']:
        det.line([(n, lo(zb)), (n, lo(c['sill'] - 3.0))], stroke='#111', sw=2.2)
        det.line([(n - 0.4, lo(zb) - 0.03), (n + 0.4, lo(zb) - 0.03)], stroke='#111', sw=2.2)
    # window: frame, tracks, the two sashes one behind the other
    f0, f1 = zt + 0.25, zt + 0.25 + w['h']
    assert abs(f1 - 79.75) < 1e-6, f1
    det.rect(n0, lo(zt), n1, lo(f0), fill=SEAL, stroke='none')
    det.rect(n0, lo(f0), n1, lo(f0 + 1.4), fill='#fff', sw=1.0)
    det.rect(n0, hi(f1 - 1.4), n1, hi(f1), fill='#fff', sw=1.0)
    for x in (n0 + 0.35, n1 - 1.55):
        det.rect(x, lo(f0 + 0.7), x + 1.2, lo(f0 + 3.0), fill='#fff', sw=0.7)
        det.rect(x, hi(f1 - 3.0), x + 1.2, hi(f1 - 0.7), fill='#fff', sw=0.7)
        for z0, z1 in ((lo(f0 + 3.0), lo(Z1)), (hi(Z2), hi(f1 - 3.0))):
            det.rect(x + 0.3, z0, x + 0.9, z1, fill='#dcebf9', stroke='#4a6f94', sw=0.6)
    am = (n0 + n1) / 2
    det.line([(am, lo(f0 + 0.6)), (am, lo(c['sill'] - 1.5))], stroke='#111', sw=1.4, extra='stroke-dasharray="5 3"')
    # head: flush lintel, EIFS turned in under it to the frame
    det.rect(0, hi(80), t, hi(Z3), fill=CONC, sw=1.0)
    det.rect(-ei - fo, hi(79.8), -fo, hi(Z3), fill=C_EIFS, sw=0.5)
    det.rect(-fo, hi(80), 0, hi(Z3), fill=C_INSUL, sw=0.5)
    det.rect(-fo, hi(79.8), n0, hi(80), fill=C_EIFS, stroke='none')
    for x in (n0, n1 - 0.3):
        det.rect(x, hi(f1), x + 0.3, hi(80), fill=SEAL, stroke='none')
    for z in (lo(Z1), hi(Z2)):                       # break
        det.line([(n0 - 1.0, z), (am - 0.4, z), (am - 0.15, z + 0.5), (am + 0.15, z - 0.5), (am + 0.4, z),
                  (n1 + 1.0, z)], stroke='#555', sw=0.7)
    # dimensions
    det.dim((a, lo(zt)), (-env, lo(zt)), (0, 3.0), fmt_in(-env - a))
    det.dim((t, lo(zt)), (b, lo(zt)), (0, 3.0), fmt_in(b - t))
    det.dim((c['bar_n'][0], lo(c['sill'])), (-env, lo(c['sill'])), (0, -2.4), fmt_in(-env - c['bar_n'][0]))
    y = hi(f1) - 4.6
    for p, q in ((-env, n0), (n1, t)):
        det.dim((p, y), (q, y), (0, 0.01), 'EQ.')
        assert abs((q - p) - (n0 + env)) < 1e-6
    for x in (-env, t):
        det.line([(x, y - 0.6), (x, hi(79.6))], stroke='#0b5d3b', sw=0.6, extra='stroke-dasharray="4 3"')
    det.text((-13.8, hi(84)), 'OUTSIDE', 8, weight='bold')
    det.text((-13.8, lo(zt) + 0.55), f'top {fmt_in(zt)} AFF', 8, weight='bold', fill='#0b5d3b')
    det.leader((a + 0.72, lo(zb) + 0.1), (a + 1.6, lo(34.4)), 'drip groove')
    X = 12.0
    for p, z, s in (((5.0, hi(84)), hi(85.5), 'flush lintel L3'),
                    ((0.4, hi(79.9)), hi(82.2), 'EIFS coats and mesh turned in'),
                    (None, hi(82.2) - 1.2, 'to the frame, over the flashing'),
                    ((n1 - 0.15, hi(79.87)), hi(79.2), 'backer rod + sealant all round'),
                    ((n1 - 0.5, hi(f1 - 1.0)), hi(77.4), f'frame CENTERED, {fmt_in(n0 + env)} each side'),
                    ((n1 - 0.65, hi(75.4)), hi(75.6), 'both sashes slide, either side opens'),
                    ((n1 - 0.2, lo(zt) + 0.12), lo(44.4), 'full bed of sealant, no gap inside'),
                    ((b - 0.5, lo(zt) - 0.6), lo(42.1), f'granite {fmt_in(c["stone"])}, one piece'),
                    ((c['bar_n'][1] - 0.3, lo(c['sill']) + 0.25), lo(39.6),
                     f'flat bar {fmt_in(c["bar_t"])} x {fmt_in(c["bar_w"])}, stainless'),
                    ((c['bolts_n'][1], lo(38.0)), lo(37.2), '(2) flat-head stainless bolts a bar'),
                    ((t / 2, lo(36.0)), lo(34.6), 'sill course, grouted, (1) #5')):
        if p:
            det.leader(p, (X, z), s)
        else:
            det.text((X + 0.25 * det.fs(8) / det.Q, z - 0.3 * det.fs(8) / det.Q), s, 8, fill='#333')
    return det


def w1_bars_det(m):
    """Det, 1:12: the three bars under W1's counter, from above, outside up."""
    from gen_sheets import Det
    c, w, t = design.W1_CTR, design.W1_WIN, design.WALL_T
    env = design.INSUL_T + design.EIFS_T
    W = m.op_s['W1'][1] - m.op_s['W1'][0]
    det = Det(12)
    det.tick = 0.7
    det.rect(-7, -t, W + 7, 0, fill='#e4e4e4', sw=0.8)
    det.rect(-7, 0, W + 7, env, fill='#f6cdd6', sw=0.5)
    det.rect(0, -t, W, env, fill='#fff', stroke='none')
    for x in (0, W):
        det.line([(x, -t), (x, env)], sw=1.0)
    j = c['joint']
    for s in c['bar_s']:
        # from the outside at the top, W is on the right: s runs from the W jamb
        x = W - s
        det.rect(x - c['bar_w'] / 2, -c['bar_n'][1], x + c['bar_w'] / 2, -c['bar_n'][0], fill='#9fb0bf', sw=0.8)
        for n in c['bolts_n']:
            det.out.append(f'<circle cx="{x * det.Q:.1f}" cy="{n * det.Q:.1f}" r="{0.5 * det.Q:.1f}" fill="#111"/>')
    det.rect(j, -c['n'][1], W - j, -c['n'][0], stroke='#333', sw=1.2, extra='stroke-dasharray="8 4"')
    for n in (w['n'], w['n'] + w['frame_d']):
        det.line([(j, -n), (W - j, -n)], stroke='#1f5fbf', sw=0.8, extra='stroke-dasharray="3 3"')
    xs = sorted([0.0, W] + [W - s for s in c['bar_s']])
    for p, q in zip(xs, xs[1:]):
        det.dim((p, -c['n'][0]), (q, -c['n'][0]), (0, 2.0), fmt_in(q - p))
    det.text((1.2, 8.0), 'E', 8, weight='bold')
    det.text((W - 1.2, 8.0), 'W', 8, weight='bold', anchor='end')
    return det


def w1_spec():
    """The window and the counter of W1 (CMU2-13), on A-302."""
    c, w = design.W1_CTR, design.W1_WIN
    ro = next(o for o in design.OPENINGS if o.id == 'W1').width
    return ('W1: WINDOW AND COUNTER (details 1, 2)', [
        f'Window: {w["name"]}, white vinyl, or equal; both sashes slide. U-{w["u"]:g} and SHGC {w["shgc"]:g} at most, both '
        f'sashes safety glazing (R308.4.2). Unit {fmt_fi(ro - 0.5)} x {fmt_fi(w["h"])}: measure over the finished counter '
        f'first. Approval current for the 2026 code ({w["approval"]} was for the one before); pressures by the EOR. It has no nailing '
        'fin: jambs and head anchored into the grouted block at mid-wall.',
        'INSECT SCREEN: NONE. If the inspector requires one: one full screen that lifts out by hand, without tools, and '
        'leaves no track or clips behind.',
        f'Counter: dark granite, {fmt_in(c["stone"])}, sealed, one piece {fmt_in(ro - 2 * c["joint"])} x '
        f'{fmt_in(c["n"][1] - c["n"][0])}, edges eased, {fmt_in(c["joint"])} sealed joint at each jamb; falls '
        f'{fmt_in(c["fall"])} per ft outward. No quartz (engineered stone): the sun yellows it.',
        f'Bars: (3) 304 stainless, {fmt_in(c["bar_t"])} x {fmt_in(c["bar_w"])} x {fmt_in(c["bar_n"][1] - c["bar_n"][0])}, flat on '
        'the sill course, shimmed at the inner bolt for the fall, bolted into the grout, grout bed between them, granite '
        'bonded on. They cross over the EIFS and must not bear on it: seal there. EOR to confirm bars and bolts.',
        'Order: bars, granite, window, then the EIFS turned in to the frame. Shop-drill the granite for the sill anchors, '
        'clear of the bars; window maker and EOR to accept them. Cover the granite until the end.'])


ANSIC_RATIO = 48          # the ANSI C sheets
ANSIC_NO = {'NORTH': 'A-201', 'SOUTH': 'A-201', 'EAST': 'A-202', 'WEST': 'A-202'}


def gutter_det(m):
    """A-302 detail 3: the S edge and its gutter, looking east: high end solid, low end dashed."""
    import gen_sheets as gs
    from gen_cmu2 import gutter_profile
    d, g, q = design, gutter(m), design.GUTTER
    det = gs.Det(8)
    det.tick = 0.4
    sl, deck, t = d.ROOF_SLOPE, 0.0, d.ROOF_LAYERS[2][1]     # z = 0: the deck's top at the roof edge
    z = lambda x: deck - x * sl                              # x to the right, out
    X = -11.0
    slab = lambda x0, x1, lo, hi, **kw: det.poly(
        [(x0, z(x0) + lo), (x1, z(x1) + lo), (x1, z(x1) + hi), (x0, z(x0) + hi)], **kw)
    bot = -d.ROOF_T + d.RAFTER_SEAT                          # rafter's underside
    slab(X, -1.5, bot, -t, fill='#f3e2c0', sw=0.7)
    slab(-1.5, 0, bot, -t, fill='#c59a5f', sw=0.9)
    slab(X, 0, -t, 0, fill='#d9b27a', sw=0.7)
    slab(X, 0, bot - d.SOFFIT_T, bot, fill='#d0d0d0', sw=0.7)
    slab(X, 0.4, 0.05, 0.3, fill='#5a7085', sw=0.7)          # roof metal
    det.line([(0.12, -t), (0.12, bot - 0.3), (-0.5, bot - 0.2)], stroke='#5a7085', sw=2.2)          # fascia
    det.line([(-1.6, 0.35), (0.3, 0.02), (0.75, -1.3)], stroke='#7d3cb5', sw=2.0)                     # drip edge
    pr = gutter_profile()
    lo = -q['lip'] - g['drop']
    det.line([(0.2 + a, lo + c) for a, c in pr], stroke='#1f5f8f', sw=1.4, extra='stroke-dasharray="7 4"')
    det.line([(0.2 + a, -q['lip'] + c) for a, c in pr], stroke='#1f5f8f', sw=2.6)
    det.line([(-1.4, -1.1), (0.2, -1.1), (q['w'] - 0.3, -1.1)], sw=1.4)                                # hanger
    b = -d.ROOF_T
    det.leader((q['w'], -2.0), (9.4, 0.2), 'high end, R1 (solid)', col='#1f5f8f')
    det.leader((q['w'] + 0.2, lo - 0.6), (9.4, -5.6), 'low end, R6 (dashed)', col='#1f5f8f')
    det.leader((2.8, -1.1), (3.6, 1.6), 'hidden hanger, screw into the 2x10')
    det.leader((0.55, -0.7), (1.6, 3.6), 'drip edge laps into the gutter', col='#7d3cb5')
    det.leader((-0.8, -6.5), (-9.0, -14.0), '2x10 roof edge, metal fascia over it')
    det.dim((q['w'] + 0.2, -q['lip']), (q['w'] + 0.2, lo), (1.4, 0), '')
    det.text((q['w'] + 2.2, (lo - q['lip']) / 2 - 0.35), gs.fin(round(g['drop'] * 8) / 8), 8, weight='bold', fill='#0b5d3b')
    det.dim((1.6, lo - q['h']), (1.6, b), (0.01, 0), '')
    det.text((2.2, (lo - q['h'] + b) / 2 - 0.35), f'{gs.fin(lo - q["h"] - b)} left above the soffit', 8,
             weight='bold', fill='#0b5d3b')
    return det


PIPE_KW = dict(fill='#dbe9f5', stroke='#1f5f8f', sw=1.2)


def _wall_cut(det, z0, z1, x_in=0.0):
    """S2 in section, house at the right, x = 0 at the EIFS face: EIFS, foam, block."""
    d = design
    det.rect(ENV, z0, ENV + d.WALL_T - x_in, z1, fill='#d6d6d6', sw=0.8)
    det.rect(d.EIFS_T, z0, ENV, z1, fill='#f6cbd5', sw=0.5)
    det.rect(0, z0, d.EIFS_T, z1, fill='#8a8a8a', sw=0.5)


def _bracket(det, zp, x_in=3.0):
    """An arm of the downspout's run, its pipe's middle at zp: plate on the EIFS, arm, bolts."""
    q, r = design.GUTTER, design.GUTTER['od'] / 2
    a = zp - r
    det.rect(-q['run']['arm'], a - 1.6, 0, a, fill='#9aa3ab', stroke='#222', sw=0.8)
    det.rect(-0.4, a - 5.0, 0, a + 1.6, fill='#9aa3ab', stroke='#222', sw=0.8)
    for z in (a + 0.8, a - 4.0):
        det.line([(-0.8, z), (ENV + x_in, z)], sw=1.4)


def downspout_det(m):
    """A-302 detail 4: the drop at the S2 / E corner, across the S2 wall, house at the right."""
    import gen_sheets as gs
    from gen_cmu2 import offset_pline
    d, q, ds = design, design.GUTTER, gutter(m)['ds']
    (_b, zb), (w, zw), (_w, ze) = ds['path'][3:]
    det, t, zg, f = gs.Det(24), q['od'], -d.FF_GRADE, q['foot']
    xw, xb, top = -(q['gap'] + t / 2), -q['run']['off'], 92.0            # x = 0: EIFS face; out is minus
    det.rect(-44, zg - 8, 14, zg, fill='#eee4cc', stroke='none')
    det.rect(ENV, zg - 8, ENV + 9, 0, fill='#d6d6d6', sw=0.8)
    _wall_cut(det, 0, top)
    det.rect(0, -2, d.EIFS_T, 0, fill='#8a8a8a', sw=0.5)
    det.rect(d.EIFS_T, -2, ENV, 0, fill='#f6cbd5', sw=0.5)
    det.line([(-44, zg), (ENV, zg)], sw=1.8)
    det.line([(-1.5, top), (ENV + d.WALL_T + 1.5, top)], sw=0.8, extra='stroke-dasharray="6 3"')
    c = math.cos(math.radians(f['turn']))                    # the foot, turned E: seen shortened
    xt = xw - f['reach'] * c
    det.rect(xt + 3 * c - f['block'][1] * c, zg, xt + 3 * c, zg + f['block'][2], fill='#d6d6d6', sw=0.8)
    det.poly([(x, z) for x, z in _circle(xb, zb, t / 2)], **PIPE_KW)     # the run, end on
    p = [(xb, zb), (xw, zw), (xw, ze), (xt, ds['foot'][1])]
    det.poly(offset_pline(p, t / 2) + offset_pline(p, -t / 2)[::-1], **PIPE_KW)
    j0, j1 = f['joint']
    det.rect(xw - t / 2 - 0.4, zg + j0, xw + t / 2 + 0.4, zg + j1, fill='#555', stroke='#111', sw=0.8)    # rubber coupling
    for z in DROP_STRAPS:
        det.line([(xw - t / 2 - 0.4, z), (ENV + 3, z)], sw=1.6)
        det.rect(xw + t / 2, z - 1, 0, z + 1, fill='#555', stroke='none')
    det.leader((xb - 1.0, zb), (-15, zb + 7), 'the run, from R5', anchor='end')
    det.leader((xw - t / 2, 56), (-12, 56), '4" PVC', anchor='end')
    det.leader((xw - t / 2, 38), (-12, 38), 'strap, standoff,', anchor='end')
    det.text((-13, 33.2), 'anchor in the', 8, anchor='end', fill='#333')
    det.text((-13, 29.4), 'grouted corner', 8, anchor='end', fill='#333')
    det.leader((xw - t / 2 - 0.4, zg + (j0 + j1) / 2), (-13, zg + 21), 'rubber coupling', anchor='end')
    det.leader((xt + 4, ds['foot'][1] + t / 2), (-24, zg + 14), 'foot, turned E', anchor='end')
    det.text((-43, zg - 5.5), f'splash block, {f["block"][0]:g} x {f["block"][1]:g}', 8, fill='#333')
    return det


DROP_STRAPS = (64.0, 38.0, 12.0)


def _circle(x, z, r, n=36):
    return [(x + r * math.cos(2 * math.pi * k / n), z + r * math.sin(2 * math.pi * k / n)) for k in range(n)]


def outlet_det(m):
    """A-302 detail 5: from the aluminum gutter to the PVC downspout, across the eave at R5, house at the right."""
    import gen_sheets as gs
    from gen_cmu2 import gutter_profile, offset_pline
    q, ds = design.GUTTER, gutter(m)['ds']
    (o, z0), (_o, z1) = ds['path'][:2]
    up = m.tie_top(add2(o, ds['n'], -q['out'])) - z0          # z = 0: the gutter's bottom; x = 0: its back, out is minus
    det, x, r, blue = gs.Det(8), -q['out'], q['od'] / 2, '#1f5f8f'
    t, zp, e = q['outlet'][0] / 2, ds['zp'] - z0, z1 - z0
    det.rect(0.12, up, 1.62, up + 9.25, fill='#c59a5f', sw=0.9)
    det.line([(0.12, up - 0.2), (0.12, up + 9.6)], stroke='#5a7085', sw=2.2)
    kw = dict(fill='#dbe9f5', stroke=blue, sw=1.4)
    xr = design.ROOF_OVERHANG - q['run']['off']              # the run's middle, from the gutter's back
    p = [(x, zp - 2.6), (x, e), (xr, e)]
    det.poly(offset_pline(p, r) + offset_pline(p, -r)[::-1], **kw)                       # pipe, elbow
    det.poly(_circle(xr, e, r), **kw)                                                    # the run, end on
    det.poly([(x - t - 0.3, zp), (x + t + 0.3, zp), (x + t + 0.3, zp - 1.6), (x + r + 0.25, zp - 2.6), (x + r + 0.25, zp - 4.0),
              (x - r - 0.25, zp - 4.0), (x - r - 0.25, zp - 2.6), (x - t - 0.3, zp - 1.6)], **kw)      # the adapter
    det.line([(-a, q['h'] + c) for a, c in gutter_profile()], stroke='#222', sw=2.4)
    for s in (-1, 1):                                        # the outlet: flange in the gutter, tail in the adapter
        det.line([(x + s * (t + 0.3), 0.2), (x + s * t, 0.2), (x + s * t, zp - 2.0)], stroke='#222', sw=2.0)
    det.leader((x - t, -1.0), (-9.0, 1.2), '3 x 4 aluminum outlet,', anchor='end', col='#222')
    det.text((-9.3, -0.7), 'riveted and sealed to the gutter', 8, anchor='end', fill='#222')
    det.leader((x - t, zp - 1.0), (-9.0, zp - 1.0), 'its tail 2" inside the adapter, loose:', anchor='end')
    det.text((-9.3, zp - 2.9), 'no glue, 1/2" to move in', 8, anchor='end', fill='#333')
    det.leader((x - r - 0.25, zp - 3.6), (-9.0, zp - 5.4), 'adapter, 3 x 4 to 4" round PVC', anchor='end', col=blue)
    det.leader((x - r * 0.8, e - 0.6), (-9.0, e - 1.0), '90 deg elbow, turned E and in, then 45:', anchor='end', col=blue)
    det.text((-9.3, e - 2.9), f'the run, {gs.fin(q["run"]["off"])} off the EIFS', 8, anchor='end', fill=blue)
    return det


def erv_det(m):
    """A-302 detail 6: the downspout's run passing the ERV exhaust hood, across S2 at ERV-OUT, house at the right."""
    import gen_sheets as gs
    from gen_cmu2 import downspout_z, gutter_profile
    d, q, h, blue, red = design, design.GUTTER, design.ERV_HOOD, '#1f5f8f', '#b3261e'
    o = next(o for o in m.openings if o.id == 'ERV-OUT')
    s = sum(m.op_s['ERV-OUT']) / 2
    z, zp, r, off = m.pen_z(o), downspout_z(m, s), q['od'] / 2, q['run']['off']
    at = lambda x: m.tie_top(m.pt('S2', s, x - ENV))         # x = 0: EIFS face; out is minus
    zc, top = m.cmu_top('S2', s), at(ENV + d.WALL_T)
    det = gs.Det(12)
    _wall_cut(det, 60, top)
    det.poly([(ENV, zc), (ENV + d.WALL_T, zc), (ENV + d.WALL_T, top), (ENV, at(ENV))], fill='#e6cf93', sw=0.8)
    xe = -d.ROOF_OVERHANG
    det.poly([(xe, at(xe)), (13, at(13)), (13, at(13) + 6), (xe, at(xe) + 6)], fill='#f3e2c0', sw=0.8)
    det.line([(xe, at(xe) - 0.2), (0, at(0) - 0.2)], stroke='#777', sw=2.0)
    leg = gutter(m)['legs'][0]
    p = m.pt('S2', s, xe - ENV)
    zl = leg['za'] + (leg['zb'] - leg['za']) * math.dist(p, leg['a']) / leg['L']
    det.line([(xe - a, zl + c) for a, c in gutter_profile()], stroke='#222', sw=2.0)
    _bracket(det, zp)                                        # the next arm, beyond
    # the sleeve and the hood
    det.rect(-0.3, z - 3, ENV + d.WALL_T + 2, z + 3, fill='#fff', stroke=red, sw=1.0)
    det.rect(-0.3, z - h['h'] / 2, 0, z + h['h'] / 2, fill='#fff', stroke=red, sw=1.2)
    det.poly([(0, z + 3.6), (-h['d'], z + 1.0), (-h['d'], z - 3.6), (0, z - 3.6)], fill='#fbe4e2', stroke=red, sw=1.4)
    det.rect(-h['d'], z - h['h'] / 2, 0, z + h['h'] / 2, stroke=red, sw=0.9, extra='stroke-dasharray="5 3"')
    for x in (-1.6, -3.6):
        det.line([(x, z - 4.4), (x - 0.9, z - 8.2)], stroke=red, sw=1.2)
        det.line([(x - 1.35, z - 7.2), (x - 0.9, z - 8.2), (x - 0.1, z - 7.5)], stroke=red, sw=1.2)
    det.poly(_circle(-off, zp, r), **{**PIPE_KW, 'sw': 1.8})
    det.poly(_circle(-off, zp, r - 0.24), fill='#fff', stroke=blue, sw=0.8)
    air = off - r - h['d']
    green = '#0b5d3b'
    det.dim((-off, zp), (0, zp), (0, 8.0), '')
    det.text((-off - 1.0, zp + 7.6), gs.fin(off), 8, anchor='end', fill=green, weight='bold')
    zd = 62.5                                                # under the hood: its depth, the air to the pipe
    det.line([(-off + r, zp), (-off + r, zd - 0.8)], stroke=green, sw=0.6, extra='stroke-dasharray="3 2"')
    det.line([(-h['d'], z - h['h'] / 2 - 0.4), (-h['d'], zd - 0.8)], stroke=green, sw=0.6)
    det.dim((-off + r, zd), (-h['d'], zd), (0, 0.001), '')
    det.dim((-h['d'], zd), (0, zd), (0, 0.001), '')
    det.text((-off + r - 1.0, zd - 0.6), f'{gs.fin(air)} air', 8, anchor='end', fill=green, weight='bold')
    det.text((-h['d'] / 2, zd + 0.7), f'{gs.fin(h["d"])}', 8, anchor='middle', fill=green, weight='bold')
    xl, row = -14.5, 1.95
    for p, zt, col, ls in (
            ((-off - r * 0.7, zp + r * 0.7), zp + 5.0, blue, ['downspout, 4" PVC,', f'{fmt_fi(zp)} from FF,', f'falls {gs.fin(q["run"]["fall"])} per ft E']),
            ((-q['run']['arm'] + 0.4, zp - r - 0.8), zp - r - 1.4, '#333', ['stainless arm,', 'beyond']),
            ((-h['d'], z - 2.6), z - 6.2, red, ['ERV hood, opens', f'down, {h["w"]:g} x {h["h"]:g} x {gs.fin(h["d"])}', f'at most, {fmt_fi(z)}', 'from FF'])):
        det.leader(p, (xl, zt), ls[0], anchor='end', col=col)
        for i, s_ in enumerate(ls[1:], 1):
            det.text((xl - 0.4, zt - 0.6 - row * i), s_, 8, anchor='end', fill=col)
    return det


def add2(p, n, k):
    return (p[0] + n[0] * k, p[1] + n[1] * k)


def gutter_rows(m):
    """Heights from FF at the gutter's four corners."""
    g = gutter(m)
    return [(k, fmt_fi(m.tie_top(p) + design.ROOF_T), fmt_fi(z), fmt_fi(z - design.GUTTER['h']))
            for k, p, z in sorted(zip(('R4', 'R5', 'R6', 'R1'), g['pts'], g['lip']), key=lambda r: ('R1', 'R6', 'R5', 'R4').index(r[0]))]


def gutter_spec(m):
    """The gutter's spec on A-302 (CMU2-18)."""
    import gen_sheets as gs
    from gen_roof import poly_area
    q, g = design.GUTTER, gutter(m)
    s2, bd, s = (gs.fin(round(x['fall'] * 8) / 8) for x in g['legs'])
    gpm = poly_area(roof_outline(m)) / 144 * 5 / 96.23
    arms = ', '.join(fmt_fi(x) for x in q['run']['brackets'])
    return ('GUTTER AND DOWNSPOUT', [
        f'{q["w"]:g}" K-style, {q["h"]:g}" deep, seamless aluminum, 0.032", its color close to the roof metal. No copper. '
        f'Stainless screws only. Hidden hangers {q["hanger"]:g}" apart into the 2x10; EOR to check for wind.',
        f'S edge: level roof edge, gutter falls {s} per ft, {gs.fin(round(g["drop"] * 8) / 8)} in all, toward R6. BD: parallel to '
        f'its own sloping edge, {bd} per ft. S2: {s2} per ft. All meet at R5, the BD / S2 corner, the lowest.',
        'Drip edge laps into the gutter; a metal apron behind it where it hangs lower. Sealed miters at R6 '
        'and R5. Splash guards on both sides of R5: water from S2 arrives fast.',
        f'Downspout: {q["ds"]:g}" round PVC, Schedule 40. Its adapter under the outlet at R5 (detail 5) is made for Schedule 40 '
        '(NDS 9P09 or equal), not for sewer and drain pipe. From there it runs E along S2 under the eave, falling '
        f'{gs.fin(q["run"]["fall"])} per ft, its middle {gs.fin(q["run"]["off"])} off the EIFS: in front of the ERV exhaust hood, not over it (detail 6). '
        'It comes down at the S2 / E corner (detail 4).',
        f'Foot: {q["foot"]["reach"]:g}" of pipe, turned {q["foot"]["turn"]:g} deg E. It comes off at the coupling, for a later pipe (C-101).',
        f'{len(q["run"]["brackets"])} stainless arms, {arms} from the E end of S2 (block), each on a grouted cell or the tie beam, '
        'carry the run; its clamps let it slide. Straps carry the drop. Seal the anchors through the EIFS; EOR to check them for wind. Paint against the sun: 2 coats acrylic latex, '
        f'EIFS color "{design.EIFS_COLOR["color"]}".',
        f'Rain at 5" an hour (confirm): {gpm:.0f} gallons a minute. Rated: gutter 110, the run about 105, the drop 192 (IPC 1106).'])


def elev_legend():
    """Legend lines, colours named (they print as greys in B&W)."""
    return [('LEGEND', ['- tan: CIP tie beam, entry and notch beams', '- light tan: CIP wall / jamb pour',
                        '- light grey: CMU (joints light grey lines)',
                        '- grey: roof edge', '- blue-grey: standing-seam metal',
                        '- white, at the roof edge and under the eave: gutter, downspout (A-302)',
                        '- dashed blue: precast lintel',
                        '- heavy dark blue: high window (head at the tie beam); '
                        'circle RW1: round window',
                        '- small circles: wall penetrations (ERV, later bath fan, dryer, range, plumbing)',
                        '- blue marks: table below. Heavy brown line: the ground',
                        '- windows as A-601, seen from outside: dashed V = operating '
                        'sash, apex on the hinge side (awning: hinged at the head); '
                        'arrows = sliding sash; no marks = fixed',
                        '- dashed brown: top of heavy mesh (A-301); '
                        'green: dimensions (from FF)'])]


# ==========================================================================
# ground line and what hangs on the outside walls (A-201, A-202)
# ==========================================================================
EIFS_STOP = 6.0                      # the EIFS stops this far above the ground (A-301)
C_GROUND, C_EQ = '#5b4a2f', '#0b3d91'
DISC_Z = (40.0, 56.0)                # emergency disconnect, AFF: its handle 5'-0" above the ground


def equipment(m: Model):
    """What hangs on or stands at the outside walls: dicts of key (the letter or A-101's number), run, s, z (AFF), w, h,
    what, sheet.  The heights printed are above the ground."""
    import gen_sheets as gs
    import gen_struct as st
    d, g = design, design.FF_GRADE
    odu = d.MINISPLIT['odu']
    out = [dict(key=23, run='E', s=(a + b) / 2, z=d.MINISPLIT['pad'] + odu[2] / 2 - g, w=odu[0], h=odu[2], out=gs.ODU_STANDOFF, dep=gs.ODU_D,
                what=f'Outdoor units, on {gs.fin(d.MINISPLIT["pad"])} pads', sheet='M-102') for _k, _r, a, b in gs.odus(m)]
    out += [dict(key=21, run='W', s=gs.hb1_s(), z=gs.HB_Z, w=3, h=5, what='Hose bibbs BIB-1 (W), BIB-2 (S2)', sheet='P-101'),
            dict(key=21, run='S2', s=gs.hb2_s(m), z=gs.HB_Z, w=3, h=5, what='Hose bibbs BIB-1 (W), BIB-2 (S2)', sheet='P-101'),
            dict(key=20, run='NE', s=m.geo['NE']['L'] - gs.XSHOWER_S, z=gs.rinse_z(m), w=3, h=5, what='Hose bibb/rinse station', sheet='P-103'),
            dict(key='A', run='E', s=gs.EMERG_S, z=sum(DISC_Z) / 2, w=gs.EMERG_W, h=DISC_Z[1] - DISC_Z[0],
                 what='Emergency disconnect', sheet='E-101'),
            dict(key='B', run='E', s=gs.REC_SVC_S, z=gs.REC_SVC_Z, w=3, h=5, what='Outlets 26, covered; one more at the entry', sheet='E-101'),
            dict(key='B', run='OE', s=gs.DOOR_LIGHTS[1][1], z=18.0, w=3, h=5, what='Outlets 26, covered; one more at the entry', sheet='E-101'),
            dict(key='D', run='E', s=gs.LS_RISER_S, z=(4 + gs.LS_SLEEVE_Z) / 2, w=5, h=gs.LS_SLEEVE_Z - 4, what='Line set cover', sheet='M-102')]
    out += [dict(key='C', run=r, s=s, z=gs.DOOR_LIGHT_Z, w=5, h=8, what='Door lights Xd (entry), Xg (office)', sheet='E-102')
            for r, s, _t in gs.DOOR_LIGHTS]
    out += [dict(key='E', run=h['run'], s=h['s'], z=h['z'], w=2, h=2, what='Water heater drains, pan and spare', sheet='P-102')
            for h in st.wall_holes(m) if h['what'].startswith('heater')]
    return out


# where a mark stands off its item, in. on the view (right, up); default: on the item
MARK_OFF = {('EAST', 21): (9, 0), ('SOUTH', 21): (-9, 0), ('WEST', 21): (-10, 0), ('SOUTHWEST', 20): (0, 13), ('SOUTHWEST', 21): (-9, 0), ('EAST', 'A'): (0, 19),
            ('EAST', 'B'): (10, 8), ('EAST', 'C'): (0, 0), ('NORTH', 'C'): (0, 14), ('EAST', 'E'): (0, 0), ('WEST', 'E'): (4, 10),
            ('EAST', 'D'): (0, 34), ('OE', 'B'): (0, 12), ('OE', 'C'): (0, 14)}


def draw_equipment(sh: Sheet, v, runs):
    """The items on these runs (each faces the viewer), and one mark for each key."""
    done = set()
    for q in sorted(equipment(v.m), key=lambda q: q['key'] != 'D'):
        if q['run'] not in runs:
            continue
        m, n = v.m, ENV + q.get('out', 0)
        a, b = (m.pt(q['run'], q['s'] + e * q['w'] / 2, -n - q.get('dep', 0)) for e in (-1, 1))
        z0, z1 = q['z'] - q['h'] / 2, q['z'] + q['h'] / 2
        dark = q['key'] == 'A'
        sh.poly([v.P(a, z0), v.P(b, z0), v.P(b, z1), v.P(a, z1)], fill='#d8d8d8' if dark else '#fff', stroke='#222', sw=0.7)
        if q['key'] == 23:                               # its pad
            sh.poly([v.P(a, z0 - design.MINISPLIT['pad']), v.P(b, z0 - design.MINISPLIT['pad']), v.P(b, z0), v.P(a, z0)], fill='#ccc', stroke='#222', sw=0.5)
        if q['key'] in done and q['key'] != 23:
            continue
        done.add(q['key'])
        x, y = v.P(lerp(a, b, 0.5), q['z'])
        dx, dy = MARK_OFF.get((v.name if 'OE' not in runs else 'OE', q['key']), (0, 0))
        x1, y1 = x + dx * v.k, y - dy * v.k
        if dx or dy:
            sh.line([(x, y), (x1, y1)], stroke=C_EQ, sw=0.4)
        sh.add(f'<circle cx="{x1:.2f}" cy="{y1:.2f}" r="{4.9 * v.k:.2f}" fill="#fff" stroke="{C_EQ}" stroke-width="0.6"/>')
        sh.text(x1, y1 + 2.2, str(q['key']), size=6, anchor='middle', fill=C_EQ, weight='bold')


def draw_ground(sh: Sheet, v, h0, h1, slab=None, label=True):
    """The strip of bare slab edge under the EIFS from h0 to h1 (view coordinates), a poured slab at a door
    (its two ends in plan, the surface AFF) and the ground line."""
    g, X = design.FF_GRADE, lambda h: v.ox + (h - v.x0) * v.k
    Y = lambda z: v.oy - z * v.k
    sh.poly([(X(h0), Y(-g)), (X(h1), Y(-g)), (X(h1), Y(0)), (X(h0), Y(0))], fill='#dcd8cf', stroke='#555', sw=0.4)
    sh.line([(X(h0), Y(EIFS_STOP - g)), (X(h1), Y(EIFS_STOP - g))], stroke='#555', sw=0.4)
    for a, b, z in slab or ():
        q = sorted((v.h(a), v.h(b)))
        sh.poly([(X(q[0]), Y(-g)), (X(q[1]), Y(-g)), (X(q[1]), Y(z)), (X(q[0]), Y(z))], fill='#f1f1ef', stroke='#333', sw=0.6)
    xa, xb = min(v.ox, X(h0)) - 6, max(v.ox + v.width, X(h1)) + 6
    sh.line([(xa, Y(-g)), (xb, Y(-g))], stroke=C_GROUND, sw=1.6)


def view_body(m: Model, name: str, oy: float = 0.0, label: bool = False):
    """One elevation in plan inches (FF at y = oy): the view with its roof
    height and overall dimensions; optionally its title, left of the lower dimension."""
    v = View(m, name, VIEWS[name], 0.0, oy, 1.0)
    body = Sheet()
    draw_view(body, v, title=False)
    (r0, r1), (w0, w1) = view_extents(m, v)
    lo = design.FF_GRADE + 3 if label else 0.0            # room for the ground line
    if label:
        import gen_cmu2
        slabs = {'NORTH': 0, 'SOUTH': 1}
        sl = gen_cmu2.door_slabs(m)[slabs[name]] if name in slabs else None
        rim = sl and [p for p in sl['pts'] if abs(p[1] - sl['y1']) < 1e-6]
        ds = [e for e in body.el if 'FF 0' in e]
        body.el = [e for e in body.el if 'FF 0' not in e]
        draw_ground(body, v, w0, w1, slab=sl and [(rim[0], rim[1], sl['z'](sl['y1']))])
        assert len(ds) == 1
        body.text(v.ox - 6, oy + design.FF_GRADE + 9, f'FF 0\'-0", {fmt_fi(design.FF_GRADE)} above the ground', size=8, fill='#333')
        if name == 'NORTH':                               # the whole height, from the ground
            zt, x, y0 = roof_extremes(m)[0][1], v.ox + v.width + 36, oy + design.FF_GRADE * v.k
            for yy in (y0, oy - zt * v.k):
                body.line([(x - 3, yy - 3), (x + 3, yy + 3)], stroke=C_DIM, sw=0.9)
                body.line([(x - 20, yy), (x + 4, yy)], stroke=C_DIM, sw=0.4, extra='stroke-dasharray="3 2"')
            body.line([(x, y0), (x, oy - zt * v.k)], stroke=C_DIM, sw=0.6)
            body.text(x + 10, (y0 + oy - zt * v.k) / 2, f'{fmt_fi(zt + design.FF_GRADE)} from the ground', size=7, anchor='middle', fill=C_DIM,
                      weight='bold', rot=-90)
        if name in ('SOUTH', 'EAST'):
            draw_downspout(body, v)                       # over the slab edge
        draw_equipment(body, v, {'NORTH': ('N',), 'SOUTH': ('S2',), 'EAST': ('E', 'S2'), 'WEST': ('W',)}[name])
    hdim(body, v, w0, w1, oy + 20 + lo, f'{fmt_fi(w1 - w0)} EIFS face to face', ext_from=oy)
    hdim(body, v, r0, r1, oy + 38 + lo, f'{fmt_fi(r1 - r0)} roof, eave to eave')
    if label:
        body.text(0, oy + 35.5 + lo, f'{name} ELEVATION', size=14, weight='bold')
        body.text(v.width, oy + 35.5 + lo, f'from plan {name.lower()}', size=11, anchor='end', fill='#444')
    return v, body


def notch_section_body(m: Model, oy: float = 0.0, label: bool = True):
    """East elevation at the notch, cut at the middle of NT: looking west at
    the office east wall (OE) with everything east of the cut removed; NT and
    the roof drawn in section; from NT's interior face south to the roof
    edge.  Plan inches, FF at y = oy.  Returns (view, body)."""
    from gen_cmu2 import C_INSUL, C_EIFS
    d = design
    t = m.t
    L = m.geo['NT']['L']
    xc = m.pt('NT', L / 2, 0)[0]                    # the cut plane (x)
    v = View(m, 'EAST', VIEWS['EAST'], 0.0, oy, 1.0)
    at = lambda y: (xc, y)
    # roof south edge at the cut
    ring = roof_outline(m)
    ys = []
    for a, b in zip(ring, ring[1:] + ring[:1]):
        if (a[0] - xc) * (b[0] - xc) <= 0 and abs(b[0] - a[0]) > 1e-9:
            ys.append(a[1] + (xc - a[0]) / (b[0] - a[0]) * (b[1] - a[1]))
    y_s = min(ys)
    nt = lambda n: m.pt('NT', L / 2, n)[1]          # NT faces along y at the cut
    y_ext, y_ins, y_blk, y_int = nt(-ENV), nt(-d.INSUL_T), nt(0.0), nt(t)
    v.x0, v.width = y_s, (y_int - y_s) * v.k
    body = Sheet()
    P = lambda y, z: v.P(at(y), z)
    tz = lambda y: m.tie_top(at(y))
    # OE beyond the cut (its full face: blocks, tie beam, door, lintel)
    f = next(f for f in facets(m) if f.get('lid') == 'OE')
    draw_facet(body, v, f)
    # NT in section: EIFS, insulation, block (to its top course), tie beam
    s_nt = L / 2
    ztop = m.cmu_top('NT', s_nt)
    for y0, y1, col in ((y_ext, y_ins, C_EIFS), (y_ins, y_blk, C_INSUL)):
        body.poly([P(y0, 0), P(y1, 0), P(y1, tz(y1)), P(y0, tz(y0))], fill=col,
                  stroke='#000', sw=0.6)
    body.poly([P(y_blk, 0), P(y_int, 0), P(y_int, ztop), P(y_blk, ztop)],
              fill='#d6d6d6', stroke='#000', sw=0.9)
    for zc in range(int(MOD), int(ztop), int(MOD)):
        body.line([P(y_blk, zc), P(y_int, zc)], stroke='#888', sw=0.4)
    body.poly([P(y_blk, ztop), P(y_int, ztop), P(y_int, tz(y_int)),
               P(y_blk, tz(y_blk))], fill=C_TIE, stroke='#000', sw=0.9)
    # the notch beam in section: foam and EIFS outside, EIFS soffit and back
    nb = notch_beam(m)
    b0, b1, zb, st = nb['y0'], nb['y1'], nb['z'], d.EIFS_T
    for ya, yb, col in ((b0 - ENV, b0 - d.INSUL_T, C_EIFS), (b0 - d.INSUL_T, b0, C_INSUL),
                        (b0, b1, C_TIE), (b1, b1 + st, C_EIFS)):
        body.poly([P(ya, zb), P(yb, zb), P(yb, tz(yb)), P(ya, tz(ya))], fill=col,
                  stroke='#000', sw=0.6)
    body.poly([P(b0 - ENV, zb - st), P(b1 + st, zb - st), P(b1 + st, zb), P(b0 - ENV, zb)],
              fill=C_EIFS, stroke='#000', sw=0.4)
    # roof in section, NT interior face to the south edge
    for z0, z1, col in ((0.0, d.ROOF_T, C_ROOF),
                        (d.ROOF_T, d.ROOF_T + d.ROOF_SEAM, C_METAL)):
        body.poly([P(y_s, tz(y_s) + z0), P(y_int, tz(y_int) + z0),
                   P(y_int, tz(y_int) + z1), P(y_s, tz(y_s) + z1)],
                  fill=col, stroke='#000', sw=0.9)
    # the S edge's gutter, cut
    q = gutter(m)['legs'][-1]
    zg = q['za'] + (q['zb'] - q['za']) * (xc - q['a'][0]) / (q['b'][0] - q['a'][0])
    w, h = d.GUTTER['w'], d.GUTTER['h']
    body.poly([P(y_s - w, zg - h), P(y_s, zg - h), P(y_s, zg), P(y_s - w, zg)], fill=C_GUTTER, stroke='#000', sw=0.7)
    # the ground, the slab in the notch
    import gen_cmu2
    lo, g = d.FF_GRADE + 3, d.FF_GRADE
    sl = gen_cmu2.door_slabs(m)[1]
    draw_ground(body, v, m.pt('OE', m.face_s('OE', -ENV)[1], -ENV)[1], y_int)
    za, zb_ = sl['z'](sl['y0']), sl['z'](sl['y1'])
    body.poly([P(sl['y1'], -g), P(sl['y0'], -g), P(sl['y0'], za), P(sl['y1'], zb_)], fill='#f1f1ef', stroke='#333', sw=0.6)
    draw_equipment(body, v, ('OE',))
    # floor line, cut marks
    body.line([P(y_s - 6, 0), P(y_int + 6, 0)], stroke='#333', sw=0.8,
              extra='stroke-dasharray="6 3"')
    zr = tz(y_int) + d.ROOF_T + d.ROOF_SEAM
    for z in (-6.0, zr + 6):
        x, y = P(y_int, z)
        body.line([(x - 5, y), (x + 5, y)], stroke='#000', sw=1.2)
    body.text(*P(y_ins, zr + 12), 'CUT', size=7, anchor='middle', weight='bold')
    # dimensions: heights at the cut, overhang, wall
    y_oe = m.pt('OE', m.face_s('OE', -ENV)[1], -ENV)[1]   # OE south EIFS face
    hdim(body, v, y_oe, y_ext, oy + 20 + lo, f'{fmt_fi(y_ext - y_oe)} OE, EIFS face',
         ext_from=oy)
    hdim(body, v, y_s, y_oe, oy + 34 + lo, '', ext_from=oy)
    xa, _ = P(y_oe, 0)
    body.text(xa + 4, oy + 36.5 + lo, f'{fmt_fi(y_oe - y_s)} overhang', size=7,
              fill=C_DIM, weight='bold')
    for yy, z, lbl in ((y_s, tz(y_s), f'{fmt_fi(tz(y_s))} U/S roof, S edge'),
                       (y_int, zr, f'{fmt_fi(zr)} T.O. roof at NT')):
        level_dim(body, v, at(yy), z, lbl)
    if label:
        title = 'EAST ELEVATION AT NOTCH'
        x0 = P(y_s, 0)[0]
        body.add(f'<rect x="{x0:.2f}" y="{oy + 42 + lo:.2f}" width="{_title_w(title):.2f}" '
                 'height="16" fill="none" stroke="none"/>')   # room for the title
        body.text(x0, oy + 56 + lo, title, size=14, weight='bold')
        body.text(P(y_s, 0)[0], oy + 69 + lo, 'cut at mid NT, looking west at OE',
                  size=10, fill='#444')
    return v, body


def _clip_poly(pts, x0, x1):
    """Sutherland-Hodgman: the polygon pts clipped to x0 <= x <= x1."""
    for edge, inside in ((x0, lambda p: p[0] >= x0 - 1e-9),
                         (x1, lambda p: p[0] <= x1 + 1e-9)):
        out = []
        for i, q in enumerate(pts):
            p = pts[i - 1]
            if inside(q):
                if not inside(p):
                    out.append(_x_at(p, q, edge))
                out.append(q)
            elif inside(p):
                out.append(_x_at(p, q, edge))
        pts = out
        if not pts:
            break
    return pts


def _x_at(p, q, x):
    t = (x - p[0]) / (q[0] - p[0])
    return (x, p[1] + t * (q[1] - p[1]))


def _clip_seg(p, q, x0, x1):
    """The segment p-q clipped to x0 <= x <= x1, or None."""
    if p[0] > q[0]:
        p, q = q, p
        r = _clip_seg(p, q, x0, x1)
        return None if r is None else (r[1], r[0])
    if q[0] < x0 - 1e-9 or p[0] > x1 + 1e-9:
        return None
    if p[0] < x0 and q[0] > p[0]:
        p = _x_at(p, q, x0)
    if q[0] > x1 and q[0] > p[0]:
        q = _x_at(p, q, x1)
    return p, q


def clip_x(elements, x0, x1):
    """SVG elements (polygon / polyline / text / ellipse, as Sheet makes
    them) clipped to the band x0 <= x <= x1: polygons and closed outlines
    by Sutherland-Hodgman, open polylines piecewise; text and ellipses kept
    only when their anchor / centre is inside."""
    import re
    out = []
    num = r'(-?[\d.]+)'
    for el in elements:
        mm = re.search(r'points="([^"]*)"', el)
        if mm:
            pts = [tuple(float(c) for c in pr.split(','))
                   for pr in mm.group(1).split()]
            closed = el.startswith('<polygon') or (
                len(pts) > 2 and math.dist(pts[0], pts[-1]) < 1e-6)
            if closed:
                core = pts if el.startswith('<polygon') else pts[:-1]
                c = _clip_poly(core, x0, x1)
                if len(c) < 3:
                    continue
                if not el.startswith('<polygon'):
                    c = c + c[:1]
                pieces = [c]
            else:
                pieces, cur = [], []
                for p, q in zip(pts, pts[1:]):
                    r = _clip_seg(p, q, x0, x1)
                    if r is None:
                        if len(cur) > 1:
                            pieces.append(cur)
                        cur = []
                        continue
                    if cur and math.dist(cur[-1], r[0]) < 1e-6:
                        cur.append(r[1])
                    else:
                        if len(cur) > 1:
                            pieces.append(cur)
                        cur = [r[0], r[1]]
                if len(cur) > 1:
                    pieces.append(cur)
            for pc in pieces:
                d = ' '.join(f'{x:.2f},{y:.2f}' for x, y in pc)
                out.append(el[:mm.start(1)] + d + el[mm.end(1):])
            continue
        mm = re.search(r'<text x="' + num, el) or re.search(r'<ellipse cx="' + num, el)
        if mm and not (x0 - 1e-6 <= float(mm.group(1)) <= x1 + 1e-6):
            continue
        out.append(el)
    return out


def _title_w(s, size=14):
    """Width of a bold Helvetica title (SVG units), for an invisible box
    that keeps the title inside the cropped body (svg_bbox guesses)."""
    import fitz
    from svgdash import undash
    return fitz.Font('hebo').text_length(s, size) + 4


def sw_notch_body(m: Model, oy: float = 0.0, label: bool = True):
    """Southwest elevation at the notch: looking square at the bath diagonal
    wall BD (along its inward normal), cut by a vertical plane through the
    NE / NT outside (EIFS) corner, everything left of it removed, on past
    S2 to its corner with E and the roof's E / S2 eave corner.
    Plan inches, FF at y = oy.  Returns (view, body)."""
    d = design
    n = m.geo['BD']['n']                            # inward
    v = View(m, 'SOUTHWEST', (-n[0], -n[1]), 0.0, oy, 1.0)
    corner = m.pt('NT', m.face_s('NT', -ENV)[0], -ENV)   # NE / NT EIFS corner
    ring = roof_outline(m)
    south = min(ring, key=lambda p: p[1])           # S2 / BD eave corner
    h0, h1 = v.h(corner), max(v.h(p) for p in ring + gutter(m)['outer'])  # to the E / S2 eave corner
    v.x0, v.width = h0, (h1 - h0) * v.k
    tmp = Sheet()
    draw_view(tmp, v, title=False)
    body = Sheet()
    body.el = clip_x([e for e in tmp.el if 'FF 0' not in e], v.ox, v.ox + v.width)

    lo = d.FF_GRADE + 3                              # room for the ground line
    import gen_cmu2
    sl = gen_cmu2.door_slabs(m)[1]
    rim = max((p for p in sl['pts'] if abs(p[1] - sl['y1']) < 1e-6), key=v.h)
    draw_ground(body, v, h0, v.h(m.pt('S2', m.face_s('S2', -ENV)[0], -ENV)), slab=[(corner, rim, sl['z'](sl['y1']))])
    draw_downspout(body, v)
    draw_equipment(body, v, ('NE', 'S2'))

    def on_line(h):                 # plan points where the roof edge meets h
        hits = []
        for a, b in zip(ring, ring[1:] + ring[:1]):
            ha, hb = v.h(a), v.h(b)
            if (ha - h) * (hb - h) <= 0 and abs(hb - ha) > 1e-9:
                hits.append(lerp(a, b, (h - ha) / (hb - ha)))
        return hits
    top = d.ROOF_T + d.ROOF_SEAM
    pc = max(on_line(h0), key=m.tie_top)            # highest roof point at the cut
    zc = m.tie_top(pc) + top
    # cut line (the plane is edge-on) with marks and label
    x, _ = v.P(corner, 0)
    body.line([(x, oy + 14), (x, v.P(pc, zc)[1] - 6)], stroke='#000', sw=1.4,
              extra='stroke-dasharray="10 3 2 3"')
    body.text(x, v.P(pc, zc)[1] - 10, 'CUT', size=7, anchor='middle', weight='bold')
    # dimensions: BD block (between its CIP corners), BD eave, heights
    L = m.geo['BD']['L']
    sa, sb = m.face_s('BD', -ENV)
    pa, pb = m.pt('BD', sa, -ENV), m.pt('BD', sb, -ENV)
    ha, hb = sorted((v.h(pa), v.h(pb)))
    hdim(body, v, ha, hb, oy + 22 + lo, f'{fmt_fi(math.dist(pa, pb))} BD, block',
         ext_from=oy)
    sa, sb = m.face_s('S2', -ENV)                   # S2 seen obliquely
    qa, qb = m.pt('S2', sa, -ENV), m.pt('S2', sb, -ENV)
    i = ring.index(south)
    r6 = min([ring[i - 1], ring[(i + 1) % len(ring)]], key=v.h)   # BD eave's other end
    hdim(body, v, v.h(r6), v.h(south), oy + 40 + lo, f'{fmt_fi(math.dist(r6, south))} BD eave')
    hdim(body, v, *sorted((v.h(qa), v.h(qb))), oy + 58 + lo,
         f'S2 {fmt_fi(math.dist(qa, qb))} (oblique)', ext_from=oy)
    for p, z, lbl in ((pc, zc, f'{fmt_fi(zc)} T.O. roof at the cut'),
                      (south, m.tie_top(south), f'{fmt_fi(m.tie_top(south))} U/S roof')):
        level_dim(body, v, p, z, lbl)
    if label:
        title = 'SOUTHWEST ELEVATION AT NOTCH'
        x0 = v.ox
        body.add(f'<rect x="{x0:.2f}" y="{oy + 66:.2f}" width="{_title_w(title):.2f}" '
                 'height="16" fill="none" stroke="none"/>')   # room for the title
        body.text(x0, oy + 80, title, size=14, weight='bold')
        body.text(x0, oy + 94, 'looking NE, square to BD', size=9, fill='#444')
        body.text(x0, oy + 108, 'cut at the NE / NT corner; S2 to its corner with E',
                  size=9, fill='#444')
    return v, body


A200_FF = {}     # page y of the FF line of each view on A-201, A-202


def _fields(name, no, of, scale, title, sub):
    import datetime
    import titleblock as tb
    return dict(sheet_title=title, sheet_sub=sub, sheet_no=no, sheet_of=of,
                scale=scale, date=datetime.date.today().isoformat(),
                drawn=tb.DRAWN_BY, file='cmu2/gen_elev.py',
                source=tb.source(),
                revisions=[('A', datetime.date.today().isoformat(), 'First issue')])


def common_notes(m: Model):
    """What holds for all the elevations, once, on A-201: heights and roof."""
    secs, _runs, _ops = elev_sections(m, 'NORTH', View(m, 'NORTH', VIEWS['NORTH'], 0.0, 0.0, 1.0))
    q = notch_beam(m)
    secs[0][1].append(f'- Notch beam: {fmt_fi(q["clear"])} clear, underside {fmt_fi(q["z"])}')
    return [s for s in secs if s[0].startswith(('HEIGHTS', 'ROOF'))] + [
        ('HIGH WINDOWS', ['HW1-3 + RW1: head at the block top, tie beam is the lintel; square HW jambs on the 8" block '
                          'module (no cuts).'])]


def finish_notes():
    """A-201: what the outside is finished with; the views show the block behind it."""
    e, p, g = design.EIFS_COLOR, design.DOOR_PAINT, design.GUTTER
    return [('OUTSIDE FINISHES', [
        f'THE VIEWS SHOW THE BLOCK AND CONCRETE BEHIND THE FINISH. Every wall and beam face gets EIFS (synthetic finish on '
        f'1-1/2" foam), fine texture, color to match {e["name"]} "{e["color"]}" ({e["sku"]}): A-301.',
        f'Bottom {EIFS_STOP:g}" above the ground: bare slab edge, cement finish, kept visible for termite inspection.',
        'Roof, its edges: standing seam metal (A-103). Soffits: fiber cement, painted as the walls (A-602).',
        f'Doors D1, D2-OE, frames: {p["color"]} (A-602). Gutter: aluminum; downspout: PVC, painted as the walls (A-302).'])]


def equipment_rows(m: Model):
    """[(mark, what, height of the middle above the ground, sheet)]."""
    rows, tops = {}, {}
    for q in equipment(m):
        rows.setdefault(str(q['key']), (q['what'], q['sheet']))
        tops.setdefault(str(q['key']), []).append(q['z'] + design.FF_GRADE + (q['h'] / 2 if q['key'] in (23, 'D') else 4.0 if q['key'] == 'A' else 0))
    word = {'23': 'top ', 'D': 'top ', 'A': 'handle '}
    order = sorted(rows, key=lambda k: (not k.isdigit(), k))
    fi = lambda z: fmt_fi(round(z))
    return [(k, rows[k][0], word.get(k, '') + ' to '.join(dict.fromkeys(fi(z) for z in (min(tops[k]), max(tops[k])))), rows[k][1]) for k in order]


def _place_body(page, body, x, y, k, d):
    """Place a view drawn with FF at 0, its top left at (x, y); returns (rect, page y of its FF)."""
    import fitz
    from titleblock import body_svg, place_svg
    got = {}
    place_svg(page, body_svg(body.el), fitz.Rect(x, y, d.x1, d.y1), align='top', k=k, out=got, halign='left')
    r = got['rect']
    return r, r.y0 + (4 - svg_bbox(body.el)[1]) * k          # body_svg pads 4


def write_ansic(m: Model, doc, sheet_of=None):
    """Append the two elevation sheets at 1/4" = 1'-0": A-201 north over south, with the legend, the
    heights and the roof for all of them; A-202 east over west, and the two views at the notch.
    The openings carry only their marks: sizes are on A-601.  sheet_of(i) gives sheet i's 'n OF N'."""
    import fitz
    import titleblock as tb
    from titleblock import notes_block, scale_bar
    sheet_of = sheet_of or (lambda i: f'{i + 1} OF 2')
    U, k = tb.U, 72 / ANSIC_RATIO
    g = 12 * U
    A200_FF.clear()
    view = ('VIEW', ['Seen from the named plan side. Heights from finished floor, FF = 0\'-0", unless they say from the ground.',
                     'Openings carry their marks: sizes, sills, heads and lintels are on A-601.'])
    for i, (names, title, sub, strip) in enumerate((
            (('NORTH', 'SOUTH'), 'ELEVATIONS: NORTH, SOUTH', 'Exterior; legend and heights for all',
             [view] + elev_legend()),
            (('EAST', 'WEST'), 'ELEVATIONS: EAST, WEST', 'Exterior; the views at the notch',
             [view, ('LEGEND, HEIGHTS, ROOF, MARKS', ['A-201.'])]))):
        sh = tb.new_sheet(doc, _fields(names[0], ANSIC_NO[names[0]], sheet_of(i), tb.scale_name(ANSIC_RATIO), title, sub),
                          notes=strip)
        assert not sh['overflow'], (title, sh['overflow'])
        page, pen, d = sh['page'], sh['pen'], sh['draw']
        y, xr = d.y0 + g, 0
        for name in names:
            r, A200_FF[name] = _place_body(page, view_body(m, name, label=True)[1], d.x0 + g, y, k, d)
            assert r.x1 <= d.x1 and r.y1 <= d.y1, (name, r, d)
            y, xr = r.y1 + 4 * U, max(xr, r.x1)
        if i == 0:
            rest = notes_block(pen, fitz.Rect(xr + 12 * U, d.y0 + g, d.x1 - 8 * U, d.y1 - g),
                               common_notes(m))
            assert not rest, rest
            w, _h = tb.table_block(pen, d.x0 + 2 * g, y + 10 * U, 'ON THE OUTSIDE WALLS (numbers: A-101, A-603)',
                                   ('MARK', 'WHAT', 'ABOVE THE GROUND', 'SHEET'), equipment_rows(m))
            rest = notes_block(pen, fitz.Rect(d.x0 + 4 * g + w, y + 10 * U, d.x1 - 2 * g, d.y1 - 40 * U), finish_notes(), size=9)
            assert not rest, rest
        else:                                      # the two views at the notch, on one floor line
            bodies = [('SW NOTCH', sw_notch_body(m, label=False)[1]), ('E NOTCH', notch_section_body(m)[1])]
            up = [-svg_bbox(b.el)[1] for _n, b in bodies]
            x = d.x0 + g
            for (n, b), u_ in zip(bodies, up):
                r, A200_FF[n] = _place_body(page, b, x, y + (max(up) - u_) * k, k, d)
                assert r.x1 <= d.x1 and r.y1 <= d.y1, (n, r, d)
                x = r.x1 + 150 * U
                if n == 'SW NOTCH':                # its title beside it
                    rest = notes_block(pen, fitz.Rect(r.x1 + 8 * U, r.y1 - 74 * U, x - 24 * U, r.y1), [
                        (None, ['Looking NE, square to BD.', 'Cut at the NE / NT corner; S2 to its corner with E.'])])
                    assert not rest, rest
                    pen.text((r.x1 + 8 * U, r.y1 - 92 * U), 'SOUTHWEST', 10, 'tbb')
                    pen.text((r.x1 + 8 * U, r.y1 - 79 * U), 'ELEVATION AT NOTCH', 10, 'tbb')
        scale_bar(pen, d.x1 - 130 * U, d.y1 - 14 * U if i == 0 else A200_FF['WEST'], k, 10)
    return doc


def write_ext_details(m: Model, doc, sheet_of='1 OF 1'):
    """Append A-302, the exterior details: window W1 and its counter (1, 2), the gutter and its
    downspout (3 to 6)."""
    import fitz
    import gen_sheets as gs
    import titleblock as tb
    from titleblock import notes_block
    U = tb.U
    sh = tb.new_sheet(doc, _fields('DETAILS', 'A-302', sheet_of, 'As noted', 'EXTERIOR DETAILS',
                                   'Window W1 and its counter; gutter'),
                      notes=[('WHERE', ['W1, its counter: kitchen N wall (A-201). Window size: A-601.',
                                        'Gutter: S, BD and S2 roof edges; corners R1 to R6: A-103. Downspout: along S2, down at the '
                                        'S2 / E corner (A-201, A-202). Its water: C-101.'])])
    pen, d = sh['pen'], sh['draw']
    x0, xm, x1, g = d.x0 + 8 * U, d.x0 + 330 * U, d.x1 - 6 * U, 8 * U
    put = lambda det, r, t, note='', **kw: gs.place_det(sh, det, r, t, note, align='top', halign='left', **kw)
    a = put(w1_section_det(m), fitz.Rect(x0, d.y0 + g, xm - 6 * U, d.y1), '1  W1 AND ITS COUNTER, LOOKING EAST')
    b = put(w1_bars_det(m), fitz.Rect(x0, a.y1 + 38 * U, xm - 6 * U, d.y1), '2  BARS UNDER THE COUNTER, PLAN',
            '. Outside up; dashed: granite, window frame')
    rest = notes_block(pen, fitz.Rect(x0, b.y1 + 38 * U, xm - 14 * U, d.y1 - 4 * U), [w1_spec()])
    assert not rest, rest
    c = put(gutter_det(m), fitz.Rect(xm, d.y0 + g, x1, d.y1), '3  GUTTER AT THE S EDGE')
    f = gs.place_det(sh, erv_det(m), fitz.Rect(xm + 190 * U, d.y0 + g, x1, d.y1), '6  AT THE ERV HOOD', '', align='top', halign='right')
    e = put(outlet_det(m), fitz.Rect(xm, f.y1 + 34 * U, x1, d.y1), '5  GUTTER TO DOWNSPOUT')
    h = gs.place_det(sh, downspout_det(m), fitz.Rect(xm + 190 * U, f.y1 + 38 * U, x1, d.y1), '4  THE DROP, E CORNER', '',
                     align='top', halign='right')
    y = e.y1 + 38 * U
    _w, th = tb.table_block(pen, xm, y, 'GUTTER HEIGHTS, from FF (corners: A-103)', ('', 'ROOF EDGE', 'LIP', 'BOTTOM'), gutter_rows(m))
    rest = notes_block(pen, fitz.Rect(xm, max(y + th, h.y1 + 26 * U) + 12 * U, x1, d.y1 - 3 * U), [gutter_spec(m)])
    assert not rest, rest
    return sh


def write(m: Model | None = None):
    import fitz
    from svgdash import undash
    m = m or Model(design)
    os.makedirs(OUT, exist_ok=True)
    svg = draw(m)
    p = os.path.join(OUT, 'cmu2_elevations.svg')
    with open(p, 'w', encoding='utf-8') as f:
        f.write(svg)
    doc = fitz.open('svg', undash(svg).encode('utf-8'))
    pdf = fitz.open('pdf', doc.convert_to_pdf())
    pdf.save(os.path.join(OUT, 'cmu2_elevations.pdf'))
    write_letters(m)          # ANSI C sheets: titleblock.write (one set PDF)
    return p


if __name__ == '__main__':
    print('wrote', write())
