"""Build the CMU2 drawing set from cmu2/design.py; also the plan drawing code.

    python cmu2/gen_cmu2.py            (from the repo root or from cmu2/)
    python cmu2/gen_cmu2.py --all      also the standalone drawings
    python cmu2/gen_cmu2.py --no-model leave the 3D model as it is

Outputs (cmu2/out/):
    cmu2_set_ansic.pdf  the ANSI C drawing set (titleblock.write_set)
    cmu2_architectural_ansic.pdf, cmu2_structural_ansic.pdf, cmu2_site_ansic.pdf
                       the same sheets, cut for the City (titleblock.write_parts)
    cmu2_reference_ansic.pdf  the reference sheets X-1 to X-10, not in the set
                       (titleblock.write_reference)
    cmu2_report.md      run / opening schedules, cut-block and CIP-fill
                       summary, stake-out coordinates
    cmu2_points.csv     stake-out key points (exterior block face)
    cmu2_overlay_a200_letter.pdf  rooms plan with IFP A200 over it in red
                       (skipped without the IFP PDF in cmu2/)
    cmu2_adu.blend      the 3D model (gen_blend.py), made at the same time as the PDFs
                       (skipped without Blender); its pictures: gen_blend.py --render, --photo

--all adds the drawings the set does not use: plan, letter, elevation, roof,
stake, tape and blank-format files (write_extras).
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys
from html import escape

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                   # noqa: E402
from cmu2_model import (MOD, Arc, Corner, Line, Model, add, fmt_fi, fmt_in,  # noqa: E402
                       hvec, right)

OUT = os.path.join(HERE, 'out')
S = 2.4                       # px per inch
MARGIN = 70                   # inches of plan margin around the building
PANEL_W = 1040                # px, right-hand table panel

C_CHANGE = '#c2189b'
C_LINTEL = '#1f5fa8'
C_FULL, C_HALF, C_CUT = '#d4d4d4', '#b9d3ea', '#f4a259'
C_CIP = '#e8cf8f'
C_CIP_LINE = '#9a6b12'
C_PLY = '#d9b779'                # plywood skins on the stud partitions
C_STUD = '#f3e3c3'                   # bare 2x6
C_JOINT, JOINT_W = '#222', 0.7     # every block-end / piece-end line
C_INSUL, C_EIFS = '#f7c6d9', '#9e9e9e'


# --------------------------------------------------------------------------
class Svg:
    def __init__(self, m: Model, min_px=0.0):
        self.m = m
        self.min_px = min_px                     # smallest text, px (the ANSI C sheets: 8 pt at 11x17)
        xs, ys = [], []
        for e in m.chain:
            g = m.geo[e.id]
            for k in ('p0', 'p1', 'p'):
                if k in g:
                    xs.append(g[k][0]); ys.append(g[k][1])
            if isinstance(e, Arc):
                xs += [g['c'][0] - e.r, g['c'][0] + e.r]
                ys += [g['c'][1] - e.r, g['c'][1] + e.r]
        self.x0, self.x1 = min(xs) - MARGIN, max(xs) + MARGIN
        self.y0, self.y1 = min(ys) - MARGIN, max(ys) + MARGIN
        self.top = 60                            # px title band
        self.plan_w = (self.x1 - self.x0) * S
        self.plan_h = (self.y1 - self.y0) * S
        self.W = self.plan_w + PANEL_W
        self.H = self.plan_h + self.top
        self.out = []
        self.marks = True                        # change marking (magenta / Δ)

    def X(self, x):
        return (x - self.x0) * S

    def Y(self, y):
        return self.top + (self.y1 - y) * S

    def P(self, p):
        return f'{self.X(p[0]):.2f},{self.Y(p[1]):.2f}'

    def add(self, s):
        self.out.append(s)

    def poly(self, pts, fill='none', stroke='#000', sw=0.6, extra=''):
        """Filled polygon; its outline a separate closed polyline (the PDF
        conversion drops a stroked polygon's closing side)."""
        d = ' '.join(self.P(p) for p in pts)
        if stroke == 'none' or not pts:
            self.add(f'<polygon points="{d}" fill="{fill}" stroke="none" {extra}/>')
            return
        if fill != 'none':
            self.add(f'<polygon points="{d}" fill="{fill}" stroke="none"/>')
        self.add(f'<polyline points="{d} {self.P(pts[0])}" fill="none" '
                 f'stroke="{stroke}" stroke-width="{sw}" stroke-linejoin="miter" {extra}/>')

    def pline(self, pts, stroke='#000', sw=0.6, extra=''):
        self.add(f'<polyline points="{" ".join(self.P(p) for p in pts)}" '
                 f'fill="none" stroke="{stroke}" stroke-width="{sw}" {extra}/>')

    def text(self, p, s, size=10, anchor='middle', rot=0.0, fill='#111',
             weight='normal', px=False, dy=0.0, halo=False):
        x, y = (p if px else (self.X(p[0]), self.Y(p[1])))
        size = max(size, self.min_px)
        tr = f' transform="rotate({rot:.2f} {x:.2f} {y:.2f})"' if rot else ''
        if halo:                  # white outline under the text: reads over lines
            self.add(f'<text x="{x:.2f}" y="{y + dy:.2f}" font-size="{size}" '
                     f'text-anchor="{anchor}" fill="#fff" stroke="#fff" '
                     f'stroke-width="{size * 0.3:.2f}" stroke-linejoin="round" '
                     f'font-weight="{weight}"{tr}>{escape(s)}</text>')
        self.add(f'<text x="{x:.2f}" y="{y + dy:.2f}" font-size="{size}" '
                 f'text-anchor="{anchor}" fill="{fill}" font-weight="{weight}"'
                 f'{tr}>{escape(s)}</text>')

    def svg(self):
        return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.W:.0f}" '
                f'height="{self.H:.0f}" viewBox="0 0 {self.W:.0f} {self.H:.0f}" '
                f'font-family="Segoe UI, Helvetica, Arial, sans-serif">\n'
                + '\n'.join(self.out) + '\n</svg>\n')


def upright(h):
    """SVG rotation for text running along heading h, kept readable."""
    a = -h
    while a > 90:
        a -= 180
    while a <= -90:
        a += 180
    return a


def text_lines(v, p, lines, size, rot=0.0, lead=None, centre=False, **kw):
    """Lines of text at plan point p (the first line's centre, or the block's
    with centre=True), each next line below the last in the text's own frame
    (rot = SVG rotation, as upright() gives)."""
    size = max(size, v.min_px)
    lead = lead if lead is not None else size * 1.45 / S    # plan inches
    a = math.radians(rot)
    dn = (-math.sin(a), -math.cos(a))                       # text 'down', plan
    k0 = -(len(lines) - 1) / 2 if centre else 0.0
    for k, ln in enumerate(lines):
        q = (p[0] + dn[0] * lead * (k + k0), p[1] + dn[1] * lead * (k + k0))
        v.text(q, ln, size=size, rot=rot, **kw)


# --------------------------------------------------------------------------
def arc_pts(m: Model, aid, n, k=None):
    e = m.by_id[aid]
    g = m.geo[aid]
    c = g['c']
    rn = e.r - n if e.turn == 'R' else e.r + n
    phi0 = math.atan2(g['p0'][1] - c[1], g['p0'][0] - c[0])
    sgn = -1 if e.turn == 'R' else 1
    k = k or max(6, int(e.sweep / 4))
    return [(c[0] + rn * math.cos(phi0 + sgn * math.radians(e.sweep) * i / k),
             c[1] + rn * math.sin(phi0 + sgn * math.radians(e.sweep) * i / k))
            for i in range(k + 1)]


def offset_outline(m: Model, n):
    """The outline n in from the exterior block face, closed.  The joint between a wall
    and its poured corner leg is left out (it is on a straight line): deeper in than
    about 9" the short legs would run backwards there."""
    pts = []
    for e in m.chain:
        if isinstance(e, Line):
            s0, s1 = m.face_s(e.id, n)
            (k0, *_), (k1, *_) = m.ends[e.id]
            pts += [m.pt(e.id, s, n) for s, k in ((s0, k0), (s1, k1)) if k not in ('cip', 'join')]
        elif isinstance(e, Arc):
            pts += arc_pts(m, e.id, n)
    return pts


def entry_beam(m: Model):
    """The CIP beam over the entry recess (design.ENTRY_BEAM): plan box x0..x1
    (block face to block face), y0..y1 (as thick as the wall it lines up with),
    soffit z, depths at its N and S faces, and the roof past its N face."""
    e = design.ENTRY_BEAM
    x0, x1 = (m.geo[k]['p0'][0] for k in e['ends'])
    y1 = m.geo[e['line']]['p0'][1]
    y0 = y1 - m.t
    z = e['soffit']
    return dict(x0=x0, x1=x1, y0=y0, y1=y1, z=z, clear=x1 - x0,
                depth=(m.tie_top((x0, y1)) - z, m.tie_top((x0, y0)) - z),
                past=design.INSUL_T + design.EIFS_T + design.ROOF_OVERHANG)


def door_slabs(m: Model):
    """The two poured slabs at the doors (design.DOOR_SLAB_*), as dicts: name, pts (plan
    outline), y0 (back wall's slab edge), y1 (outer edge), z(y) the surface AFF,
    plane (a, b, c) with z = a + b x + c y, sf, edge (outline of the
    thickened part: the open outer edges and one width back past the wall corners), edge_in (its inside line),
    edge_len (along its middle), joints (sawn, plan lines).  They fill the recess between
    the slab edges (= block faces, under the foam) and keep its width out to
    the edge; the notch's E side follows the NE and BD walls."""
    past = design.INSUL_T + design.EIFS_T + design.ROOF_OVERHANG + design.DOOR_SLAB_PAST
    f = lambda lid: m.pt(lid, 0.0, 0.0)
    xw, xe, yn = f('WR')[0], f('NB')[0], f('N')[1]
    y_out = m.geo['B']['p0'][1] + past
    xm, w = (xw + xe) / 2, design.DOOR_SLAB_EDGE[0]
    out = [('ENTRY ALCOVE', [(xw, yn), (xw, y_out), (xe, y_out), (xe, yn)], yn, y_out, [((xm, yn), (xm, y_out))],
            [(xw, y_out - past - w), (xw + w, y_out - past - w), (xw + w, y_out - w),
             (xe - w, y_out - w), (xe - w, y_out - past - w), (xe, y_out - past - w)])]
    xo, xn, ys = f('OE')[0], f('NE')[0], f('NT')[1]
    y_out = -past
    u = m.geo['BD']['u']
    bd = lambda y: f('BD')[0] + u[0] / u[1] * (y - f('BD')[1])     # BD's face at y
    y_c = f('BD')[1] + u[1] / u[0] * (xn - f('BD')[0])             # where it meets NE's
    out.append(('NOTCH', [(xo, ys), (xn, ys), (xn, y_c), (bd(y_out), y_out), (xo, y_out)],
                ys, y_out, [((xo, y_c), (xn, y_c)), ((xn, y_c), (xn, y_out))],         # from the inside corner
                [(xo, w), (xo + w, w), (xo + w, y_out + w), (bd(y_out + w), y_out + w)]))         # BD's wall ends it on the E
    res = []
    for name, pts, y0, y1, joints, inner in out:
        c = design.DOOR_SLAB_SLOPE * (1 if y1 < y0 else -1)            # falls toward y1
        a = design.DOOR_SLAB_TOP - c * y0
        sf = abs(sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(pts, pts[1:] + pts[:1]))) / 288
        rim = sorted(p for p in pts if abs(p[1] - y1) < 1e-6)         # the outer corners, W and E
        leg = abs(y1 - inner[0][1]) - w / 2
        if name == 'NOTCH':
            run = leg + (rim[1][0] + inner[-1][0]) / 2 - rim[0][0] - w / 2
        else:
            run = 2 * leg + rim[1][0] - rim[0][0] - w
        res.append(dict(name=name, pts=pts, y0=y0, y1=y1, plane=(a, 0.0, c), sf=sf, joints=joints, edge=inner + rim[::-1], edge_in=inner, edge_len=run,
                        z=lambda y, a=a, c=c: a + c * y))
    return res


def draw_door_slabs(v, m: Model, label=True):
    """The two door slabs (dashed: thickened edge; thin: sawn joints) under everything already drawn in v."""
    n = len(v.out)
    texts = []
    for q in door_slabs(m):
        v.poly(q['pts'], fill='#f1f1ef', stroke='#8a8a86', sw=1.2)
        v.pline(q['edge_in'], stroke='#8a8a86', sw=0.9, extra='stroke-dasharray="7 4"')
        for a, b in q['joints']:
            v.pline([a, b], stroke='#8a8a86', sw=0.8)
        if label:
            s = 1 if q['y1'] > q['y0'] else -1
            texts.append((q, s))
    new = v.out[n:]
    v.out = new + v.out[:n]
    v.deco_from = v.deco_from + len(new)
    k = len(v.out)
    for q, s in texts:                          # just past the outer edge
        x = (q['pts'][0][0] + max(p[0] for p in q['pts'] if abs(p[1] - q['y1']) < 1e-6)) / 2
        t = f'SLAB {fmt_in(-q["z"](q["y0"]))} TO {fmt_in(-q["z"](q["y1"]))} BELOW FF'
        v.text((x if s > 0 else x - 34, q['y1'] + s * 7), t, size=12, fill='#5a5a56', weight='bold', dy=4)
    lab = v.out[k:]
    del v.out[k:]
    v.out[v.deco_from:v.deco_from] = lab
    v.deco_from += len(lab)


def cross_x(ring, y):
    """x of every place the closed ring crosses the plan line at y."""
    out = []
    for i in range(len(ring)):
        a, b = ring[i], ring[(i + 1) % len(ring)]
        if (a[1] - y) * (b[1] - y) <= 0 and a[1] != b[1]:
            out.append(a[0] + (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1]))
    return out


def notch_beam(m: Model):
    """The CIP beam over the notch (design.NOTCH_BEAM): as entry_beam, plus its
    plan outline `pts` (the E end follows the angled BD face) and end(y, off),
    the x of the BD face offset `off` at y."""
    x0 = m.geo['OE']['p1'][0]
    y0, y1 = 0.0, m.t
    end = lambda y, off=0.0: min(x for x in cross_x(offset_outline(m, off), y)
                               if x > x0 + 12)     # past the faces of OE
    z = m.tie_top((x0, y0)) - design.NOTCH_BEAM['depth']
    x1 = end((y0 + y1) / 2)
    return dict(x0=x0, x1=x1, y0=y0, y1=y1, z=z, clear=x1 - x0, end=end,
                pts=[(x0, y0), (end(y0), y0), (end(y1), y1), (x0, y1)],
                depth=(m.tie_top((x0, y1)) - z, m.tie_top((x0, y0)) - z))


def roof_segments(m: Model):
    """Roof edge in plan, as segments in chain (clockwise) order: dicts with
    id (the wall it overhangs), kind 'line' | 'arc', pts, and for arcs the
    center c and edge radius r.  The edge is the outline offset ROOF_OVERHANG
    past the EIFS face, except that for each (a, b) in design.ROOF_STRAIGHT
    the offset line of Line a runs on straight until it meets the offset line
    of Line b, bridging the walls between them."""
    n = -(design.INSUL_T + design.EIFS_T + design.ROOF_OVERHANG)
    segs = []
    for e in m.chain:
        if isinstance(e, Line):
            s0, s1 = m.face_s(e.id, n)
            segs.append(dict(id=e.id, kind='line',
                             pts=[m.pt(e.id, s0, n), m.pt(e.id, s1, n)]))
        elif isinstance(e, Arc):
            pts = arc_pts(m, e.id, n)
            c = m.geo[e.id]['c']
            segs.append(dict(id=e.id, kind='arc', pts=pts, c=c,
                             r=math.dist(c, pts[0])))
    ids = [sg['id'] for sg in segs]
    drop = set()
    for a, b in getattr(design, 'ROOF_STRAIGHT', []):
        ia, ib = ids.index(a), ids.index(b)
        (p0, p1), (q0, q1) = segs[ia]['pts'], segs[ib]['pts']
        ua = (p1[0] - p0[0], p1[1] - p0[1])
        ub = (q1[0] - q0[0], q1[1] - q0[1])
        den = ua[0] * ub[1] - ua[1] * ub[0]
        if abs(den) < 1e-9:              # collinear: run a straight on to b
            segs[ia]['pts'] = [p0, q0]
        else:
            t = ((q0[0] - p1[0]) * ub[1] - (q0[1] - p1[1]) * ub[0]) / den
            x = (p1[0] + ua[0] * t, p1[1] + ua[1] * t)
            segs[ia]['pts'] = [p0, x]
            segs[ib]['pts'] = [x, q1]
        i = (ia + 1) % len(segs)
        while i != ib:
            drop.add(i)
            i = (i + 1) % len(segs)
    segs = [sg for i, sg in enumerate(segs) if i not in drop]
    if getattr(design, 'ROOF_SHARP', False):
        # each remaining eave arc: run its neighbouring straight edges on to
        # their intersection, a sharp corner
        while any(sg['kind'] == 'arc' for sg in segs):
            i = next(k for k, sg in enumerate(segs) if sg['kind'] == 'arc')
            pa, pb = segs[i - 1], segs[(i + 1) % len(segs)]
            (p0, p1), (q0, q1) = pa['pts'][-2:], pb['pts'][:2]
            ua = (p1[0] - p0[0], p1[1] - p0[1])
            ub = (q1[0] - q0[0], q1[1] - q0[1])
            den = ua[0] * ub[1] - ua[1] * ub[0]
            t = ((q0[0] - p1[0]) * ub[1] - (q0[1] - p1[1]) * ub[0]) / den
            x = (p1[0] + ua[0] * t, p1[1] + ua[1] * t)
            pa['pts'] = pa['pts'][:-1] + [x]
            pb['pts'] = [x] + pb['pts'][1:]
            del segs[i]
    # collinear neighbouring edges (a wall and its CIP leg into a sharp
    # corner, e.g. S2 + S2C): one edge, named for the longer
    i = 0
    while len(segs) > 2 and i < len(segs):
        a, b = segs[i], segs[(i + 1) % len(segs)]
        if a['kind'] == b['kind'] == 'line':
            (p0, p1), (q0, q1) = a['pts'], b['pts']
            ua = (p1[0] - p0[0], p1[1] - p0[1])
            ub = (q1[0] - q0[0], q1[1] - q0[1])
            la, lb = math.hypot(*ua), math.hypot(*ub)
            if (la > 1e-9 and lb > 1e-9 and math.dist(p1, q0) < 1e-6
                    and abs(ua[0] * ub[1] - ua[1] * ub[0]) < 1e-9 * la * lb
                    and ua[0] * ub[0] + ua[1] * ub[1] > 0):
                a['pts'] = [p0, q1]
                a['id'] = a['id'] if la >= lb else b['id']
                del segs[(i + 1) % len(segs)]
                continue
        i += 1
    return segs


def roof_outline(m: Model):
    """Roof edge in plan as one closed polygon (see roof_segments)."""
    out = []
    for sg in roof_segments(m):
        for p in sg['pts']:
            if not out or math.dist(out[-1], p) > 1e-6:
                out.append(p)
    if math.dist(out[0], out[-1]) < 1e-6:
        out.pop()
    return out


def gutter(m: Model):
    """The gutter on the S2, BD and S roof edges (design.GUTTER) and its downspout:
    pts, outer (plan, R4 R5 R6 R1), lip (heights AFF), legs (id, a, b, ao, bo, za,
    zb, L, fall in. per ft), ds (u along S2 to the W, n outward, path [(plan, z)]: the outlet, its elbow, the
    run's two ends under the eave, the wall at the S2 / E corner, the foot's elbow; foot: its open end (plan, z),
    block: splash block (plan), zp where the PVC starts); and, LATER, pipe (plan) and its length."""
    d, q = design, design.GUTTER
    seg = {s['id']: s['pts'] for s in roof_segments(m)}
    pts = [seg['S2'][0], seg['S2'][-1], seg['BD'][-1], seg['S'][-1]]
    drop = math.dist(pts[2], pts[3]) / 12 * q['fall']
    deck = lambda p: m.tie_top(p) + d.ROOF_T
    lip = [deck(p) - q['lip'] - x for p, x in zip(pts, (0.0, drop, drop, 0.0))]
    outer = offset_pline(pts, q['w'])
    legs = []
    for i, k in enumerate(('S2', 'BD', 'S')):
        L = math.dist(pts[i], pts[i + 1])
        legs.append(dict(id=k, a=pts[i], b=pts[i + 1], ao=outer[i], bo=outer[i + 1], za=lip[i], zb=lip[i + 1],
                         L=L, fall=abs(lip[i] - lip[i + 1]) / L * 12))
    # the outlet, on S2's side of the poured corner, its middle 6" from the EIFS corner; the drop is at the other
    # end of S2 (CMU2-21)
    env = d.INSUL_T + d.EIFS_T
    u, n = m.geo['S2']['u'], [-c for c in m.geo['S2']['n']]
    c = add(m.pt('S2C', m.face_s('S2C', -env)[1], -env), u, -6.0)
    ru, out = q['run'], q['gap'] + q['od'] / 2
    w = m.pt('S2', ru['s'], -env - out)
    o = add(c, n, d.ROOF_OVERHANG + q['out'])
    t = math.dist(add(o, n, -q['out']), pts[1]) / legs[0]['L']
    z0 = lip[1] + (lip[0] - lip[1]) * t - q['h']                       # gutter bottom at the outlet
    zp = m.tie_top(add(o, n, -q['out'])) - 0.3                         # the adapter's top, just under the fascia
    a = add(add(o, n, -(d.ROOF_OVERHANG + q['out'] - ru['off'])), u, -(d.ROOF_OVERHANG + q['out'] - ru['off']))
    b = add(add(w, n, ru['off'] - out), u, ru['off'] - out)            # both jogs are at 45 deg
    path, z = [(o, z0), (o, zp - ru['elbow'])], zp - ru['elbow']
    for p0, p1 in ((o, a), (a, b), (b, w)):
        z -= math.dist(p0, p1) / 12 * ru['fall']
        path.append((p1, z))
    path.append((w, q['foot']['z'][0] - d.FF_GRADE))
    f, a_ = q['foot'], math.radians(q['foot']['turn'])
    e = tuple(n[i] * math.cos(a_) - u[i] * math.sin(a_) for i in (0, 1))       # out from S2, turned E
    tip, (bw, bl, _h) = add(w, e, f['reach']), f['block']
    block = [add(add(tip, e, k), (-e[1], e[0]), s * bw / 2) for k, s in ((-3, -1), (bl - 3, -1), (bl - 3, 1), (-3, 1))]
    bend = m.pt('S2', ru['s'], -env - q['pipe_off'])
    away = q['pipe_end_s'] - (d.SITE_S_FT * 12 - q['pipe_off'])         # farther from the S line than the bend
    end = add(add(bend, n, -away), u, -math.sqrt(q['pipe_run'] ** 2 - away ** 2))
    pipe = [w, bend, end]
    return dict(pts=pts, outer=outer, lip=lip, drop=drop, legs=legs, ds=dict(u=u, n=n, path=path, zp=zp, foot=(tip, f['z'][1] - d.FF_GRADE), block=block), pipe=pipe,
                length=sum(g['L'] for g in legs), pipe_len=sum(math.dist(a, b) for a, b in zip(pipe, pipe[1:])))


def downspout_z(m: Model, s):
    """Height AFF of the middle of the downspout's run where it passes s on S2."""
    g, p = m.geo['S2'], gutter(m)['ds']['path']
    at = lambda q: sum((q[i] - g['p0'][i]) * g['u'][i] for i in (0, 1))
    (a, za), (b, zb) = p[2], p[3]
    assert at(b) <= s <= at(a), s
    return zb + (za - zb) * (s - at(b)) / (at(a) - at(b))


def gutter_profile():
    """K-style section: (out from its back, up from its lip), back to front."""
    w, h = design.GUTTER['w'], design.GUTTER['h']
    return [(0, 0), (0, -h), (0.62 * w, -h), (0.66 * w, -0.62 * h), (0.8 * w, -0.42 * h), (w, -0.24 * h), (w, 0),
            (w - 0.6, 0)]


def _cip_corner(m, e):
    """Ids of the CIP Lines on both sides of Corner e, or () if not both CIP."""
    i = m.chain.index(e)
    a, b = m.chain[i - 1], m.chain[(i + 1) % len(m.chain)]
    if isinstance(a, Line) and isinstance(b, Line) and a.mat == b.mat == 'CIP':
        return (a.id, b.id)
    return ()


def band(m, lid, s0, s1, n0=0.0, n1=None):
    n1 = m.t if n1 is None else n1
    return [m.pt(lid, s0, n0), m.pt(lid, s1, n0),
            m.pt(lid, s1, n1), m.pt(lid, s0, n1)]


def changed_ids(m):
    return ({o.id for o in m.openings if o.change}
            | {e.id for e in m.chain if getattr(e, 'change', '')})


# --------------------------------------------------------------------------
def draw_plan(m: Model, course: int) -> str:
    v = Svg(m)
    t = m.t
    v.add('<rect width="100%" height="100%" fill="#fff"/>')

    # title
    other = 2 if course == 1 else 1
    v.text((20, 30), f'CMU2 plan - course {course} '
           f'({"odd" if course == 1 else "even"} courses)', size=22,
           anchor='start', weight='bold', px=True)
    v.text((20, 50), 'Source: IFP 11.29.2026 A100/A200 + cmu2/changeNotes.txt   '
           f'| edit cmu2/design.py, run cmu2/gen_cmu2.py   | see cmu2_plan_c{other}.svg '
           'for the alternate course', size=12, anchor='start', px=True,
           fill='#555')

    kp = draw_plan_body(v, m, course)

    y_end = draw_panel(v, m, course, kp)
    v.H = max(v.top + v.plan_h, y_end + 20)
    return v.svg()


LETTER_W, LETTER_H, LETTER_MARGIN = 792, 612, 36    # pt: 11 x 8.5 in, 1/2" margins


def svg_bbox(elements):
    """Approximate bounding box of SVG element strings: polygon / polyline
    points, path M / L coordinates, line ends, rect, circle, and text (the
    anchor point padded by the text's approximate length)."""
    import re
    xs, ys = [], []
    num = r'(-?[\d.]+)'
    for e in elements:
        if e.startswith('<rect width="100%"'):
            continue
        for m_ in re.finditer(r'points="([^"]+)"', e):
            for pr in m_.group(1).split():
                a, b = pr.split(',')
                xs.append(float(a)); ys.append(float(b))
        if e.startswith('<path'):
            d = re.search(r' d="([^"]+)"', e).group(1)
            for a, b in re.findall(r'[ML]\s*' + num + ',' + num, d):
                xs.append(float(a)); ys.append(float(b))
        if e.startswith('<line'):
            for i in (1, 2):
                xs.append(float(re.search(f'x{i}="{num}"', e).group(1)))
                ys.append(float(re.search(f'y{i}="{num}"', e).group(1)))
        if e.startswith('<rect'):
            x = float(re.search(r' x="' + num, e).group(1))
            y = float(re.search(r' y="' + num, e).group(1))
            w = float(re.search(r'width="' + num, e).group(1))
            h = float(re.search(r'height="' + num, e).group(1))
            xs += [x, x + w]; ys += [y, y + h]
        if e.startswith('<circle'):
            cx = float(re.search(r'cx="' + num, e).group(1))
            cy = float(re.search(r'cy="' + num, e).group(1))
            r = float(re.search(r' r="' + num, e).group(1))
            xs += [cx - r, cx + r]; ys += [cy - r, cy + r]
        if e.startswith('<text'):
            x = float(re.search(r' x="' + num, e).group(1))
            y = float(re.search(r' y="' + num, e).group(1))
            size = float(re.search(r'font-size="' + num, e).group(1))
            s = re.search(r'>([^<]*)</text>', e).group(1)
            half = 0.55 * size * len(s) / 2
            rot = re.search(r'rotate\(' + num, e)
            a = math.radians(float(rot.group(1))) if rot else 0.0
            anchor = re.search(r'text-anchor="(\w+)"', e)
            off = {'start': half, 'end': -half}.get(anchor.group(1) if anchor
                                                     else 'start', 0.0)
            cx, cy = x + off * math.cos(a), y + off * math.sin(a)
            dx = abs(half * math.cos(a)) + size * 0.5
            dy = abs(half * math.sin(a)) + size * 0.7
            xs += [cx - dx, cx + dx]; ys += [cy - dy, cy + dy]
    return min(xs), min(ys), max(xs), max(ys)


def wrap(text, size, width):
    """Greedy word wrap for an approximate glyph width of 0.52 em."""
    n = max(int(width / (0.52 * size)), 8)
    out, line = [], ''
    for w in text.split():
        if line and len(line) + 1 + len(w) > n:
            out.append(line)
            line = w
        else:
            line = f'{line} {w}' if line else w
    if line:
        out.append(line)
    return out


def draw_plan_letter(m: Model, course: int, clean: bool = False) -> str:
    """Letter landscape sheet: the plan region scaled 1:1 (uniformly) to fill
    the height (or width) inside 1/2" margins, title + legend in the space
    left on the right."""
    v = Svg(m)
    draw_plan_body(v, m, course, clean)
    body = v.out[:v.deco_from]                     # without arrow / scale bar
    bx0, by0, bx1, by1 = svg_bbox(body)
    pad = 4
    bx0, by0, bx1, by1 = bx0 - pad, by0 - pad, bx1 + pad, by1 + pad
    M = LETTER_MARGIN
    aw, ah = LETTER_W - 2 * M, LETTER_H - 2 * M
    k = min(ah / (by1 - by0), aw / (bx1 - bx0))
    pw, ph = (bx1 - bx0) * k, (by1 - by0) * k
    oy = M + (ah - ph) / 2
    el = [f'<rect width="100%" height="100%" fill="#fff"/>',
          f'<g transform="translate({M:.3f},{oy:.3f}) scale({k:.6f}) '
          f'translate({-bx0:.3f},{-by0:.3f})">', *body, '</g>']
    # right column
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
    if clean:
        text('room dimensions', 8, 'bold')
        text(f'block layout: course {course}', 6.5, 'bold', fill='#444')
    else:
        text(f'course {course} ({"odd" if course == 1 else "even"} courses)', 8,
             'bold')
    gap_(3)
    real = 72 / (S * k)                     # real inches per paper inch
    text(f'Scale 1:{real:.0f} on letter paper (use the scale bar). Plan north '
         'up: sheet axes, not true north.', 5.5, fill='#444')
    flips = [c.id for c in design.CHAIN if isinstance(c, Corner) and c.flip]
    text(f'Course {course}: ' + ('a run ENDING at a corner passes through'
                                if course == 1 else
                                'a run STARTING at a corner passes through')
         + (f' (reversed at {", ".join(flips)})' if flips else '')
         + '. Runs go clockwise.', 5.5, fill='#444')
    gap_(6)
    # north arrow + scale bar (5 ft at the letter scale)
    gap_(4)
    ax, ay = x + 6, y
    el.append(f'<path d="M{ax:.2f},{ay:.2f} l5,15 l-5,-4 l-5,4 z" fill="#333"/>')
    el.append(f'<text x="{ax + 10:.2f}" y="{ay + 13:.2f}" font-size="6">PLAN N</text>')
    gap_(22)
    seg = 12 * S * k                        # 1 ft
    for i in range(5):
        el.append(f'<rect x="{x + i * seg:.2f}" y="{y:.2f}" width="{seg:.2f}" '
                  f'height="3" fill="{"#333" if i % 2 == 0 else "#fff"}" '
                  'stroke="#333" stroke-width="0.4"/>')
    for i in (0, 5):
        el.append(f'<text x="{x + i * seg:.2f}" y="{y - 1.5:.2f}" font-size="5" '
                  f'text-anchor="middle">{i}\'</text>')
    gap_(8)
    text('LEGEND', 7.5, 'bold')
    gap_(2)
    for c, lbl in [(C_FULL, 'full block 8x8x16 (actual 7-5/8x7-5/8x15-5/8)'), (C_HALF, 'half block 8x8x8'),
                   (C_CUT, 'CUT block'), (C_CIP, 'cast-in-place'),
                   (C_INSUL, f'insulation {design.INSUL_T:g}"'),
                   (C_EIFS, f'EIFS coats {design.EIFS_T:g}"')]:
        el.append(f'<rect x="{x:.2f}" y="{y + 2:.2f}" width="11" height="6" '
                  f'fill="{c}" stroke="#222" stroke-width="0.4"/>')
        text(lbl, 5.8, dx=15, lead=1.0)
        gap_(3.2)
    gap_(2)
    lines = ['Δ / magenta: changed per changeNotes.txt',
             'red dashed: removed', 'orange: open question',
             'blue ticks: 8" module from the corner end',
             'dashed grey: 16" slab edge', 'dash-dot: roof edge',
             'K#: stake points',
             'dashed blue box L#: precast lintel (overhead)',
             'dashed brown L# beam: tie beam is the lintel']
    if clean:
        lines = [ln for ln in lines if not ln.startswith(
            ('Δ', 'red dashed', 'blue ticks', 'dashed grey', 'K#'))]
        lines.append('green: clear room dimensions, finish face to finish '
                     'face (doorways counted as wall)')
    for lbl in lines:
        text(lbl, 5.5, fill='#333')
        gap_(0.8)
    gap_(6)
    text('FLOOR AREA', 7.5, 'bold')
    for i, (lbl, sf) in enumerate(areas(m)):
        text(f'{sf:,.1f} SF {lbl}', 6 if i == 0 else 5.5,
             'bold' if i == 0 else 'normal')
    gap_(6)
    other = 2 if course == 1 else 1
    text('Full tables (wall runs, openings, lintels, stake-out points): '
         f'cmu2_plan_c{course}.pdf / cmu2_report.md. '
         + ('Window labels, stake points, footing and module rulers: '
            f'cmu2_plan_c{course}_letter.pdf.' if clean else
            f'Alternate course: cmu2_plan_c{other}_letter.pdf.'),
         5.2, fill='#555')
    gap_(3)
    text('Source: IFP 11.29.2026 A100/A200 + changeNotes. Generated by '
         'cmu2/gen_cmu2.py from cmu2/design.py.', 5.2, fill='#555')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{LETTER_W}" '
            f'height="{LETTER_H}" viewBox="0 0 {LETTER_W} {LETTER_H}" '
            'font-family="Segoe UI, Helvetica, Arial, sans-serif">\n'
            + '\n'.join(el) + '\n</svg>\n')


def draw_plan_body(v: Svg, m: Model, course: int, clean: bool = False,
                   rooms: bool = True, roof: bool = True, footing=None,
                   erv: bool = True, op_labels: bool = True,
                   footing_dims: bool = False, lintel_tags: bool = True,
                   item_text: bool = True, partition_opacity: float = 1.0,
                   arc_label_out: float = 0.0, drop_items=(),
                   run_labels: bool = True, arc_labels: bool = True,
                   one_fill: str | None = None, dim_opacity: float = 1.0,
                   circles=None, fixtures=None, label_at=None,
                   op_label_at=None, dims_avoid=(), joints: bool = True,
                   run_flags: bool = True, lintels: bool = True,
                   label_slide: float = 1.0, run_shift=None):
    """The plan drawing itself (plan region of v, below v.top): walls,
    blocks, openings, labels, north arrow, scale bar.  Returns the stake
    points.  clean: no footing outline, module rulers, stake points, window
    labels or removed-wall markup; room dimensions instead.  rooms=False:
    no room labels or room dimensions (the caller draws its own).
    roof=False: no roof edge.  footing: draw the footing outline (default:
    not clean).  erv=False: no ERV unit or its wall penetrations.
    op_labels=False: no door / window text.  footing_dims: footing width
    (typical section) and overall outside dimensions.  lintel_tags=False: no
    L# / beam tags.  item_text=False: no wall-item text (counter, shower).
    partition_opacity: interior partitions drawn at this opacity.
    arc_label_out: move the Ax Rr labels this much further from the wall
    (a number for all arcs, or {arc id: inches}).  drop_items: wall items
    (outline and text) whose label starts with any of these are left out.
    run_labels=False: no wall names / block counts.  arc_labels=False: no
    Ax Rr labels or arc-centre marks.  one_fill: every block, half block,
    cut and CIP piece (straight or arc) in this one colour.
    dim_opacity: the clear room dimensions drawn at this opacity.  circles:
    clearance circles to draw (default design.TEMP_CIRCLES).  fixtures:
    called before the room labels and dimensions, to draw under them.
    label_at: {room: (x, y, heading, size)} room labels moved (clean only).
    op_label_at: {opening id: (x, y)} door text moved.  dims_avoid: plan
    polygons the room dimension figures slide clear of, where they can.
    joints=False: the block walls plain grey, no units (A-102 shows them).
    run_flags=False: wall names carry the length only, no block counts.
    lintels=False: no dashed lintels or tie-beam heads.  label_slide: more
    of RUN_LABEL_ALONG, for a smaller scale.  run_shift: {run: more inches out} for its name."""
    t = m.t
    v.marks = not clean               # magenta / Δ change marking
    v.one_fill = one_fill             # also the jamb pours (draw_opening)
    # inside face of the thickened slab edge (dashed); its outside is the block face
    if footing is None:
        footing = not clean
    for n in (design.EDGE_W,) if footing else ():
        v.poly(offset_outline(m, n), stroke='#555' if footing_dims else '#999',
               sw=1.1 if footing_dims else 0.7, extra='stroke-dasharray="8 5"')

    # roof edge (dash-dot)
    if hasattr(design, 'ROOF_OVERHANG') and roof:
        ro = roof_outline(m)             # closed polyline: PyMuPDF drops a
        v.pline(ro + ro[:1], stroke='#6a7a88', sw=0.7,   # polygon's closing side
                extra='stroke-dasharray="14 4 2 4"')

    # interior partitions.  Faded (partition_opacity < 1): every wall, bend
    # and join is one translucent path (nonzero fill, so overlaps paint
    # once): one even tone, and what lies under it (the footing outline)
    # shows through
    v.part_tone = None
    if partition_opacity < 1:
        v.part_tone = PART_FADED
        v.part_door = '#999'
        d = ''
        for poly in partition_polys():
            d += 'M' + ' L'.join(v.P(q) for q in poly) + ' Z '
        v.add(f'<path d="{d}" fill="{PART_FADED}" fill-rule="nonzero" stroke="none" '
              f'opacity="{partition_opacity:g}"/>')
    for p in design.PARTITIONS:
        if clean and p.status == 'removed':
            continue
        draw_partition(v, p)
    draw_partition_joins(v)

    # wall items (under walls; labels drawn later, on top)
    item_labels = []
    for it in m.items:
        if (not erv and it.label.startswith('ERV')) or \
                any(it.label.startswith(d) for d in drop_items):
            continue
        s0, s1 = m.item_span(it)
        pts = band(m, it.run, s0, s1, it.n0, it.n1)
        col = C_CHANGE if it.change and v.marks else '#666'
        v.poly(pts, fill='#fff', stroke=col, sw=0.9,
               extra='stroke-dasharray="4 2"')
        n_lbl = it.n1 + 18 if it.n0 < 0 < it.n1 else (it.n0 + it.n1) / 2
        sl = (s0 + s1) / 2
        if it.lbl_at:                        # (along from the centre, inward)
            sl, n_lbl = sl + it.lbl_at[0], it.lbl_at[1]
        item_labels.append((m.pt(it.run, sl, n_lbl), it.label,
                            upright(m.geo[it.run]['h']), col))

    # exterior insulation + EIFS rings (outside the block face)
    ins, stc = design.INSUL_T, design.EIFS_T
    for n_out, n_in, col in ((-ins - stc, -ins, C_EIFS), (-ins, 0.0, C_INSUL)):
        d = ''
        for ring in (offset_outline(m, n_out), offset_outline(m, n_in)):
            d += 'M' + ' L'.join(v.P(p) for p in ring) + ' Z '
        v.add(f'<path d="{d}" fill="{col}" fill-rule="evenodd" stroke="#555" '
              'stroke-width="0.5"/>')
    # interior skim coat (inside the block face)
    if m.t_in > t:
        d = ''
        for ring in (offset_outline(m, t), finish_outline(m)):
            d += 'M' + ' L'.join(v.P(p) for p in ring) + ' Z '
        v.add(f'<path d="{d}" fill="{C_EIFS}" fill-rule="evenodd" stroke="#555" '
              'stroke-width="0.3"/>')

    # Wall pieces: fills first (no outlines), then the wall faces, then every
    # transverse end line (block / block, block / CIP, CIP / curve) drawn
    # once, all at one weight, so the block joints come out even.
    ends = []                                    # (p, q) across the wall
    faces = []                                   # (pts, stroke, width)

    def piece(lid, a, b, fill, face_col, face_sw):
        v.poly(band(m, lid, a, b), fill=fill, stroke='none')
        for n in (0.0, t):
            faces.append(([m.pt(lid, a, n), m.pt(lid, b, n)], face_col, face_sw))
        ends.extend([(m.pt(lid, a, 0), m.pt(lid, a, t)),
                     (m.pt(lid, b, 0), m.pt(lid, b, t))])

    # CIP arcs
    for e in m.chain:
        if isinstance(e, Arc):
            inner, outer = arc_pts(m, e.id, 0), arc_pts(m, e.id, t)
            v.poly(inner + outer[::-1], fill=one_fill or C_CIP, stroke='none')
            faces += [(inner, '#000', 0.9), (outer, '#000', 0.9)]
            ends += [(inner[0], outer[0]), (inner[-1], outer[-1])]

    # straight runs
    cut_labels = []
    for ln in m.lines:
        L = m.geo[ln.id]['L']
        if ln.mat == 'CIP':
            # mitred at a corner (a sharp CIP corner reads as one pour): the
            # exterior and interior faces each end on the corner bisector
            (a0, b0), (a1, b1) = m.face_s(ln.id, 0), m.face_s(ln.id, t)
            v.poly([m.pt(ln.id, a0, 0), m.pt(ln.id, b0, 0), m.pt(ln.id, b1, t),
                    m.pt(ln.id, a1, t)], fill=one_fill or C_CIP, stroke='none')
            faces.append(([m.pt(ln.id, a0, 0), m.pt(ln.id, b0, 0)], '#000', 0.9))
            faces.append(([m.pt(ln.id, a1, t), m.pt(ln.id, b1, t)], '#000', 0.9))
            (k0, _, _), (k1, _, _) = m.ends[ln.id]
            if k0 != 'corner':
                ends.append((m.pt(ln.id, a0, 0), m.pt(ln.id, a1, t)))
            if k1 != 'corner':
                ends.append((m.pt(ln.id, b0, 0), m.pt(ln.id, b1, t)))
            continue
        if not joints:                           # plain wall between openings and pours
            _plain_run(m, ln, course, v, faces, ends)
        for pc in m.layout[course][ln.id] if joints else ():
            for a, b in pc.cip:
                piece(ln.id, a, b, one_fill or C_CIP, '#000', 0.9)
            for u in pc.units:
                col = one_fill or {'full': C_FULL, 'half': C_HALF, 'cut': C_CUT}[u.kind]
                piece(ln.id, *u.body, col, '#222', 0.7)      # the actual block
                if u.kind == 'cut':
                    cut_labels.append((m.pt(ln.id, (u.s0 + u.s1) / 2, t / 2),
                                       f'{u.length:.1f}', upright(m.geo[ln.id]['h'])))
    for pts, col, sw in faces:
        v.pline(pts, stroke=col, sw=sw)
    seen = set()
    for p, q in ends:
        key = tuple(sorted(((round(p[0], 2), round(p[1], 2)),
                            (round(q[0], 2), round(q[1], 2)))))
        if key in seen:
            continue
        seen.add(key)
        v.pline([p, q], stroke=C_JOINT, sw=JOINT_W)
    for c, txt, rot in cut_labels:
        v.text(c, txt, size=7, fill='#7a2e00', rot=rot, dy=2.5)

    # module rulers outside the walls, measured from the corner end
    for ln in m.lines if not clean else ():
        L = m.geo[ln.id]['L']
        if ln.mat == 'CIP':
            continue
        (k0, _, _), (k1, _, _) = m.ends[ln.id]
        from_end = k1 == 'corner' and k0 != 'corner'
        n_r = -6
        k = 0
        while k * MOD <= L + 1e-6:
            s = L - k * MOD if from_end else k * MOD
            big = k % 6 == 0
            v.pline([m.pt(ln.id, s, n_r), m.pt(ln.id, s, n_r - (5 if big else 2.5))],
                    stroke='#2b6cb0', sw=0.8 if big else 0.5)
            k += 1
        v.pline([m.pt(ln.id, 0, n_r), m.pt(ln.id, L, n_r)], stroke='#2b6cb0', sw=0.5)

    # openings
    for o in m.openings:
        if not erv and (o.id.startswith('ERV') or o.kind == 'penetration'):
            continue
        draw_opening(v, m, o, label=op_labels and not (
            clean and o.kind in ('window', 'round')),
            label_at=(op_label_at or {}).get(o.id))

    # precast lintels (overhead): dashed outline over the wall, notch dotted
    for li in m.lintels if lintels else ():
        lid = li['run']
        v.poly(band(m, lid, li['s0'], li['s1']), stroke=C_LINTEL, sw=1.1,
               extra='stroke-dasharray="6 3"')
        for j0, j1 in li['notches']:
            v.pline([m.pt(lid, j0, 1.5), m.pt(lid, j1, 1.5)], stroke=C_LINTEL,
                    sw=0.6, extra='stroke-dasharray="1.5 2"')
        j0, j1 = li['spans'][0]
        if lintel_tags:
            v.text(m.pt(lid, (j0 + j1) / 2, t / 2), li['id'], size=8, fill=C_LINTEL,
                   rot=upright(m.geo[lid]['h']), dy=3, weight='bold')

    # tie-beam heads (beam drops to the head, no precast lintel)
    for bl in getattr(m, 'beam_lintels', []) if lintels else ():
        lid = bl['run']
        v.poly(band(m, lid, bl['s0'], bl['s1']), stroke=C_CIP_LINE, sw=1.1,
               extra='stroke-dasharray="6 3"')
        if lintel_tags:
            v.text(m.pt(lid, (bl['s0'] + bl['s1']) / 2, t / 2), f'{bl["id"]} beam',
                   size=8, fill=C_CIP_LINE, rot=upright(m.geo[lid]['h']), dy=3,
                   weight='bold')

    for c, s, rot, col in (item_labels if item_text else ()):
        text_lines(v, c, s.split('\n'), 8 if '\n' not in s else 7, rot=rot, fill=col,
                   dy=3, centre=True)

    # labels: runs
    for ln in m.lines if run_labels else ():
        g = m.geo[ln.id]
        L = g['L']
        sh = getattr(design, 'RUN_LABEL_SHIFT', {}).get(ln.id, 0.0) + (run_shift or {}).get(ln.id, 0.0)
        mid = m.pt(ln.id, L / 2, -20 - sh)
        rot = upright(g['h'])
        flag = run_flag(m, ln, course)
        col = C_CHANGE if ln.change and v.marks else '#0b3d91'
        if ln.mat == 'CIP' and L < 12:   # a sharp CIP corner's leg: one corner label
            continue
        if L < 100:     # short run: compact label, details in the table
            along = design.RUN_LABEL_ALONG.get(ln.id, 0.0) * label_slide if v.min_px else 0.0
            v.text(m.pt(ln.id, L / 2 + along, -13 - sh), f'{ln.id} {fmt_fi(L)}', size=9, halo=True,
                   rot=rot, fill=col, weight='bold', dy=3)
            continue
        v.text(mid, f'{ln.id}  {fmt_fi(L)}' + (f'  ({L / MOD:.2f} x 8")' if run_flags else ''), size=11,
               rot=rot, fill=col, weight='bold', dy=4)
        if run_flags:
            v.text(m.pt(ln.id, L / 2, -33 - sh), flag, size=9, rot=rot, dy=3,
               fill='#a33' if 'cut' in flag else '#555')
    for e in m.chain if run_labels else ():
        if isinstance(e, Corner) and e.id in m.geo and _cip_corner(m, e):
            legs = [ln for ln in m.lines if ln.mat == 'CIP' and ln.id in _cip_corner(m, e)]
            # outside the block run that leads into the corner, near its end:
            # clear of the corner's own dimension / footing lines (S-101)
            i = m.chain.index(e)
            run = next(x for x in reversed(m.chain[:i]) if hasattr(x, 'mat') and x.mat != 'CIP')
            gr = m.geo[run.id]
            ll = ' / '.join(fmt_fi(m.geo[ln.id]['L']).replace("0'-", '') for ln in legs)
            v.text(m.pt(run.id, gr['L'] - design.CIP_LABEL_BACK.get(e.id, 26), -22),
                   f'CIP {ll}', size=9, halo=True,
                   rot=upright(gr['h']), fill='#7a5200', weight='bold', dy=3)
    for e in m.chain if arc_labels else ():
        if isinstance(e, Arc):
            g = m.geo[e.id]
            ph = math.atan2(g['p0'][1] - g['c'][1], g['p0'][0] - g['c'][0])
            sg = -1 if e.turn == 'R' else 1
            phm = ph + sg * math.radians(e.sweep) / 2
            out = (arc_label_out.get(e.id, 0.0) if isinstance(arc_label_out, dict)
                   else arc_label_out)
            rr = e.r + 12 + out if e.turn == 'R' else e.r - t - 12 - out
            p = (g['c'][0] + rr * math.cos(phm), g['c'][1] + rr * math.sin(phm))
            if clean or e.id not in dict(getattr(design, 'ANGLE_DIMS', ())):
                v.text(p, f'{e.id} R{e.r:g}', size=9, fill='#6b5a2a', dy=3)
            v.add(f'<g stroke="#6b5a2a" stroke-width="0.6">'
                  f'<line x1="{v.X(g["c"][0]) - 4:.1f}" y1="{v.Y(g["c"][1]):.1f}" '
                  f'x2="{v.X(g["c"][0]) + 4:.1f}" y2="{v.Y(g["c"][1]):.1f}"/>'
                  f'<line x1="{v.X(g["c"][0]):.1f}" y1="{v.Y(g["c"][1]) - 4:.1f}" '
                  f'x2="{v.X(g["c"][0]):.1f}" y2="{v.Y(g["c"][1]) + 4:.1f}"/></g>')

    if not clean:
        draw_angle_dims(v, m)

    # stake points
    kp = stake_points(m)
    for i, (kid, desc, p, r, rel) in enumerate(kp):
        if kid.startswith('C:') or clean:
            continue
        v.add(f'<circle cx="{v.X(p[0]):.1f}" cy="{v.Y(p[1]):.1f}" r="2.6" '
              f'fill="#fff" stroke="#c00" stroke-width="1"/>')
        v.text(p, f'K{i + 1}', size=8, fill='#c00', anchor='start', dy=-4)

    if fixtures:
        fixtures(v)

    # rooms
    for r in design.ROOMS if rooms else ():
        size = ROOM_LABEL_CLEAN if clean else 11
        x, y, h, size = (label_at or {}).get(
            r.name, (r.x, r.y, r.axis if r.rot else 0.0, size))
        v.text((x, y), r.name, size=size, fill='#777', weight='bold', rot=upright(h))
    if clean and rooms:
        if dim_opacity < 1:            # one group: lines stay hidden under text
            v.add(f'<g opacity="{dim_opacity:g}">')
        draw_room_dims(v, m, ROOM_LABEL_CLEAN, ROOM_DIM_CLEAN, skip=label_at or (),
                       avoid=dims_avoid)
        if dim_opacity < 1:
            v.add('</g>')
        draw_temp_circles(v, m, circles=circles)
    if footing_dims:
        draw_footing_dims(v, m)
        draw_bearing_footing(v, m)

    # north arrow (plan north) and scale bar
    v.deco_from = len(v.out)          # letter sheet redraws these itself
    ax, ay = v.plan_w - 60, v.top + 60
    v.add(f'<path d="M{ax},{ay - 28} l9,26 l-9,-7 l-9,7 z" fill="#333"/>')
    v.text((ax, ay + 14), 'PLAN N', size=9, px=True)
    sx, sy = 30, v.top + v.plan_h - 20
    for i in range(5):
        v.add(f'<rect x="{sx + i * 48 * S:.1f}" y="{sy}" width="{48 * S:.1f}" '
              f'height="5" fill="{"#333" if i % 2 == 0 else "#fff"}" stroke="#333" '
              'stroke-width="0.6"/>')
    v.text((sx, sy - 4), "0", size=9, px=True)
    v.text((sx + 5 * 48 * S, sy - 4), "20'", size=9, px=True)
    return kp


def _plain_run(m, ln, course, v, faces, ends):
    """One block run without its units: grey between the openings, poured
    parts tan, the faces mitred at the corners so that walls read as one."""
    t, spans = m.t, []                           # [s0, s1, poured]
    for pc in m.layout[course][ln.id]:
        for a, b, cip in sorted([(a, b, True) for a, b in pc.cip] + [(*u.body, False) for u in pc.units]):
            if spans and spans[-1][2] == cip and a - spans[-1][1] < 0.6:
                spans[-1][1] = b
            else:
                spans.append([a, b, cip])
    L = m.geo[ln.id]['L']
    f0, f1 = m.face_s(ln.id, 0), m.face_s(ln.id, t)
    k0, k1 = (e[0] == 'corner' for e in m.ends[ln.id])
    for a, b, cip in spans:
        at0, at1 = k0 and a < t + 1, k1 and b > L - t - 1        # this end is a corner
        q = [[f0[0] if at0 else a, f0[1] if at1 else b], [f1[0] if at0 else a, f1[1] if at1 else b]]
        v.poly([m.pt(ln.id, q[0][0], 0), m.pt(ln.id, q[0][1], 0), m.pt(ln.id, q[1][1], t), m.pt(ln.id, q[1][0], t)],
               fill=v.one_fill or (C_CIP if cip else C_FULL), stroke='none')
        for (x0, x1), n in zip(q, (0.0, t)):
            faces.append(([m.pt(ln.id, x0, n), m.pt(ln.id, x1, n)], '#000', 0.9))
        for i, corner in ((0, at0), (1, at1)):
            if not corner:
                ends.append((m.pt(ln.id, q[0][i], 0), m.pt(ln.id, q[1][i], t)))


C_FTG = '#0b5d3b'
PART_FADED = '#757575'     # at 25% on white: the #dcdcdc of an outlined wall


def tick(u, k=1.0):
    """Half of a dimension's end mark, on every drawing: the line's direction u (unit, plan
    axes, y up) turned 45 deg counterclockwise, k long on each axis."""
    return k * (u[0] - u[1]), k * (u[1] + u[0])


def dim_line(v: Svg, p, q, off, txt, size=16, col=C_FTG, ext=True):
    """Dimension p -> q (plan inches), its line offset by the vector off,
    extension lines, 45 deg ticks, text centred above the line."""
    a = (p[0] + off[0], p[1] + off[1])
    b = (q[0] + off[0], q[1] + off[1])
    if ext:
        L = math.hypot(*off) or 1.0
        o = (off[0] / L, off[1] / L)
        for r, d in ((p, a), (q, b)):
            v.pline([(r[0] + o[0] * 2, r[1] + o[1] * 2),
                     (d[0] + o[0] * 4, d[1] + o[1] * 4)], stroke=col, sw=0.5)
    v.pline([a, b], stroke=col, sw=0.8)
    d = math.dist(a, b) or 1.0
    u = ((b[0] - a[0]) / d, (b[1] - a[1]) / d)
    t = tick(u, 3.0)
    for c in (a, b):
        v.pline([(c[0] - t[0], c[1] - t[1]), (c[0] + t[0], c[1] + t[1])], stroke=col, sw=0.9)
    rot = upright(math.degrees(math.atan2(u[1], u[0])))               # clockwise
    up = (math.sin(math.radians(rot)), math.cos(math.radians(rot)))   # the text's own up
    mid = ((a[0] + b[0]) / 2 + up[0] * 3, (a[1] + b[1]) / 2 + up[1] * 3)
    v.text(mid, txt, size=size, fill=col, rot=rot, weight='bold', dy=-2)


def footing_extents(m: Model):
    """Outside of the slab's thickened edge (the exterior block face): its
    bounding box (x0, y0, x1, y1) in plan inches."""
    ring = offset_outline(m, 0.0)
    xs, ys = [p[0] for p in ring], [p[1] for p in ring]
    return min(xs), min(ys), max(xs), max(ys)


def bearing_line(m: Model):
    """Centreline of the interior bearing-wall footing: the BEARING_WALLS
    partitions chained (corners at the intersections of consecutive legs),
    each end run on from the block face to the thickened edge's inside
    face (they meet the block square)."""
    ids = getattr(design, 'BEARING_WALLS', ())
    if not ids:
        return []
    by = {p.id: p for p in design.PARTITIONS}
    legs = []
    for pid in ids:
        pts = by[pid].pts
        legs += list(zip(pts[:-1], pts[1:]))
    out = [legs[0][0]]
    for (a, b), (c, d) in zip(legs, legs[1:]):
        out.append(_line_x(a, (b[0] - a[0], b[1] - a[1]), c, (d[0] - c[0], d[1] - c[1]))
                   if math.dist(b, c) > 1e-6 else b)
    out.append(legs[-1][1])
    fo = design.EDGE_W - m.t
    for i, j in ((0, 1), (-1, -2)):
        u = (out[j][0] - out[i][0], out[j][1] - out[i][1])
        L = math.hypot(*u)
        out[i] = (out[i][0] + u[0] / L * fo, out[i][1] + u[1] / L * fo)
    return out


def offset_pline(pts, n):
    """Polyline offset n to the left of its direction (mitred corners)."""
    segs = []
    for a, b in zip(pts, pts[1:]):
        L = math.dist(a, b)
        o = (-(b[1] - a[1]) / L * n, (b[0] - a[0]) / L * n)
        segs.append(((a[0] + o[0], a[1] + o[1]), (b[0] + o[0], b[1] + o[1])))
    out = [segs[0][0]]
    for (a, b), (c, d) in zip(segs, segs[1:]):
        out.append(_line_x(a, (b[0] - a[0], b[1] - a[1]), c, (d[0] - c[0], d[1] - c[1])))
    out.append(segs[-1][1])
    return out


def draw_bearing_footing(v: Svg, m: Model, label: bool = True):
    """Thickened-slab footing under the interior bearing walls: both edges
    dashed (as the slab edge), width dimensioned, label."""
    cl = bearing_line(m)
    if not cl:
        return
    w = design.BEARING_FTG_W
    for n in (w / 2, -w / 2):
        v.pline(offset_pline(cl, n), stroke='#555', sw=1.1,
                extra='stroke-dasharray="8 5"')
    if label:
        a, b = cl[0], cl[1]
        L = math.dist(a, b)
        u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
        nrm = (-u[1], u[0])
        p = add(a, u, 150)
        dim_line(v, add(p, nrm, -w / 2), add(p, nrm, w / 2), (u[0] * 10, u[1] * 10),
                 f'{w:g}"', size=12, ext=False)
        c, d = cl[-2], cl[-1]
        L = math.dist(c, d)
        u = ((d[0] - c[0]) / L, (d[1] - c[1]) / L)
        nrm = (-u[1], u[0])
        v.text(add(add(c, u, L * 0.48), nrm, w / 2 + 9),
               f'BEARING FOOTING: {w:g}" wide, {design.BEARING_FTG_D:g}" below the slab',
               size=12, fill=C_FTG, weight='bold',
               rot=upright(math.degrees(math.atan2(u[1], u[0]))))


FOOTING_SECTION_AT = ('W', 100.0)   # run, s: where the typical width is dimensioned


def draw_footing_dims(v: Svg, m: Model):
    """Slab dimensions: the thickened edge's typical width across one wall (the
    7-5/8" wall, then on to its inside face; 16" overall) and the overall outside extents, east-west and north-south."""
    t = m.t
    lid, s = FOOTING_SECTION_AT
    g = m.geo[lid]
    u = g['u']
    pts = [m.pt(lid, s, n) for n in (0.0, t, design.EDGE_W)]
    for a, b in zip(pts, pts[1:]):                 # too tight for 3 labels:
        dim_line(v, a, b, (u[0] * 12, u[1] * 12), '', size=12, ext=False)
    v.text(add(add(pts[-1], u, 12), (1, 0), 3),     # one label, inside the room
           ' + '.join(fmt_in(math.dist(a, b)) for a, b in zip(pts, pts[1:])),
           size=12, anchor='start', fill=C_FTG, weight='bold', dy=4)
    dim_line(v, pts[0], pts[-1], (u[0] * 28, u[1] * 28),
             f'{design.EDGE_W:g}" edge', size=12, ext=False)
    for p in pts:
        v.pline([add(p, u, 2), add(p, u, 31)], stroke=C_FTG, sw=0.5)
    x0, y0, x1, y1 = footing_extents(m)
    ring = offset_outline(m, 0.0)
    gap = 44.0                           # past the wall and corner labels
    # extension lines from the slab's extreme points to the dimension lines
    west = min(ring, key=lambda p: (p[0], p[1]))
    east = max(ring, key=lambda p: (p[0], -p[1]))
    south = min(ring, key=lambda p: (p[1], p[0]))
    north = max(ring, key=lambda p: (round(p[1], 3), p[0]))   # east-most top point
    yd, xd = y0 - gap, x1 + gap          # E-W below, N-S on the east side
    for p in (west, east):
        v.pline([(p[0], p[1] - 4), (p[0], yd - 4)], stroke=C_FTG, sw=0.5)
    for p in (south, north):
        v.pline([(p[0] + 4, p[1]), (xd + 4, p[1])], stroke=C_FTG, sw=0.5)
    dim_line(v, (x0, yd), (x1, yd), (0, 0),
             f'{fmt_fi(x1 - x0)} slab, outside to outside', ext=False)
    dim_line(v, (xd, y0), (xd, y1), (0, 0),
             f'{fmt_fi(y1 - y0)} slab, outside to outside', ext=False)


def run_flag(m, ln, course):
    if ln.mat == 'CIP':
        return 'cast-in-place'
    c, cuts, cip = m.run_stats(ln.id, course)
    parts = [f'c{course}: {c["full"]} full, {c["half"]} half']
    if cuts:
        parts.append('cut ' + ', '.join(f'{x:.1f}"' for x in cuts))
    if cip > 0.01:
        parts.append(f'CIP fill {cip:.1f}"')
    return ' | '.join(parts)


def _line_x(p, d, q, e):
    """Intersection of the lines p + a d and q + b e (None if parallel)."""
    den = d[0] * e[1] - d[1] * e[0]
    if abs(den) < 1e-9:
        return None
    a = ((q[0] - p[0]) * e[1] - (q[1] - p[1]) * e[0]) / den
    return (p[0] + a * d[0], p[1] + a * d[1])


def partition_joins(tol=3.0):
    """Where two standing partitions meet end to end at an angle, their butt
    ends leave a wedge on the outside of the bend.  For each such pair:
    (fill polygon, [face polylines]) -- the faces on the outside of the bend
    extended to where they intersect."""
    ends = []
    for p in design.PARTITIONS:
        if p.status == 'removed':
            continue
        for k, j in ((0, 1), (-1, -2)):
            e, f = p.pts[k], p.pts[j]
            d = math.dist(e, f)
            ends.append((p, e, ((e[0] - f[0]) / d, (e[1] - f[1]) / d)))
    out = []
    for i, (p, e, d) in enumerate(ends):
        for q, g, h in ends[i + 1:]:
            if q is p or math.dist(e, g) > tol:
                continue
            if abs(d[0] * h[1] - d[1] * h[0]) < 0.05:   # collinear: no wedge
                continue
            np_, nq = (-d[1], d[0]), (-h[1], h[0])
            corners, best = [], None
            for sp in (1, -1):
                cp = add(e, np_, sp * p.t / 2)
                for sq in (1, -1):
                    cq = add(g, nq, sq * q.t / 2)
                    x = _line_x(cp, d, cq, h)
                    if x is None:
                        continue
                    # outside of the bend: both faces run forward (past
                    # their butt ends) to meet
                    fa = (x[0] - cp[0]) * d[0] + (x[1] - cp[1]) * d[1]
                    fb = (x[0] - cq[0]) * h[0] + (x[1] - cq[1]) * h[1]
                    if fa > 1e-6 and fb > 1e-6 and (best is None or fa + fb < best[0]):
                        best = (fa + fb, cp, x, cq)
                corners.append(cp)
            if best is None:
                continue
            corners += [add(g, nq, s_ * q.t / 2) for s_ in (1, -1)]
            _, cp, x, cq = best
            out.append((_hull(corners + [x]), [[cp, x, cq]]))
    return out


def _hull(pts):
    pts = sorted(set((round(a, 6), round(b, 6)) for a, b in pts))
    if len(pts) < 3:
        return pts
    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lo, hi = [], []
    for p in pts:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(hi) >= 2 and cross(hi[-2], hi[-1], p) <= 0:
            hi.pop()
        hi.append(p)
    return lo[:-1] + hi[:-1]


def draw_partition_joins(v: Svg):
    """Fill the wedge between partitions meeting end to end at an angle."""
    tone = getattr(v, 'part_tone', None)
    for poly, faces in partition_joins():
        if tone:                                  # faded: in partition_polys
            continue
        v.poly(poly, fill='#f4f4f4', stroke='#f4f4f4', sw=0.8)   # no seams
        for f in faces:
            v.pline(f, stroke='#555', sw=0.8, extra='stroke-linejoin="miter"')


def finish_outline(m: Model):
    """The interior finish face, a closed ring: the skim coat on the block, but the
    bare block behind the water heater panel (P-WH's kitchen face)."""
    ring = offset_outline(m, m.t_in)
    if m.t_in <= m.t:
        return ring
    ring = [q for i, q in enumerate(ring) if math.dist(q, ring[i - 1]) > 1e-6]      # corners once
    p = next(q for q in design.PARTITIONS if q.id == 'P-WH')
    y, x0, x1 = p.pts[0][1] - p.t / 2, design.W_IN, design.WH_E_IN
    yb = design.WH_N - design.WALL_T
    k = m.t_in - m.t
    new = {(x0 + k, yb - k): [(x0 + k, y), (x0, y), (x0, yb)], (x1 - k, yb - k): [(x1, yb)], (x1 - k, y): [(x1, y)]}
    out, n = [], 0
    for i, q in enumerate(ring):
        c = next((c for c in new if math.dist(c, q) < 1e-6), None)
        if c is None:
            out.append(q)
            continue
        n += 1
        pts = new[c]
        if len(pts) > 1 and math.dist(ring[i - 1], (x1 - k, yb - k)) < 1e-6:
            pts = pts[::-1]                                   # ring walked the other way
        out += pts
    assert n == 3, n
    return out


def partition_subs(p):
    """The standing pieces of partition p between its door openings, as
    polylines."""
    pts = p.pts
    segs = list(zip(pts[:-1], pts[1:]))
    cum = [0.0]
    for a, b in segs:
        cum.append(cum[-1] + math.dist(a, b))

    def at(s):
        for i, (a, b) in enumerate(segs):
            if s <= cum[i + 1] + 1e-9 or i == len(segs) - 1:
                f = (s - cum[i]) / max(cum[i + 1] - cum[i], 1e-9)
                return (a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]))
    cuts = [0.0]
    for d0, d1 in sorted(p.doors + ([p.panel] if p.panel else [])):
        cuts += [d0, d1]
    cuts.append(cum[-1])
    out = []
    for i in range(0, len(cuts), 2):
        s0, s1 = cuts[i], cuts[i + 1]
        if s1 - s0 >= 0.1:
            out.append([at(s0)] + [q for q, c in zip(pts, cum) if s0 < c < s1]
                       + [at(s1)])
    return out


def _ccw(poly):
    a = sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(poly, poly[1:] + poly[:1]))
    return poly if a > 0 else poly[::-1]


def partition_polys():
    """Every standing partition as filled polygons: a band per segment, the
    mitre at each bend, and the wedge where two partitions meet end to end
    (partition_joins).  All counter-clockwise, so one nonzero-filled path
    paints overlaps once."""
    polys = []
    for p in design.PARTITIONS:
        if p.status == 'removed':
            continue
        h = p.t / 2
        for sub in partition_subs(p):
            dirs = []
            for a, b in zip(sub, sub[1:]):
                d = math.dist(a, b)
                if d < 1e-9:
                    continue
                u = ((b[0] - a[0]) / d, (b[1] - a[1]) / d)
                n = (-u[1], u[0])
                hs = h - design.PLY_T if p.panel else h       # bare 2x6 behind the panel
                polys.append(_ccw([add(a, n, hs), add(b, n, hs),
                                   add(b, n, -hs), add(a, n, -hs)]))
                dirs.append((a, b, u, n))
            for (a0, b0, u0, n0), (a1, b1, u1, n1) in zip(dirs, dirs[1:]):
                pts = [b0]
                for sg in (1, -1):
                    c0, c1 = add(b0, n0, sg * h), add(a1, n1, sg * h)
                    pts += [c0, c1]
                    x = _line_x(c0, u0, c1, u1)
                    if x is not None and math.dist(x, b0) < 4 * h:
                        pts.append(x)
                polys.append(_ccw(_hull(pts)))
    polys += [_ccw(list(poly)) for poly, _ in partition_joins()]
    return polys


def panel_poly(p):
    """Plan outline of a partition's removable panel: the skin on side R, over
    the furring at its ends (edges 1/8" clear of the walls' finish)."""
    (x0, y0), (x1, y1) = p.pts[0], p.pts[-1]
    L = math.dist(p.pts[0], p.pts[-1])
    u = ((x1 - x0) / L, (y1 - y0) / L)
    n = (u[1], -u[0])
    e = design.INT_SKIM + 0.125
    a, b = (add(p.pts[0], u, s) for s in (e, L - e))
    h = p.t / 2
    return [add(a, n, h - design.PLY_T), add(b, n, h - design.PLY_T), add(b, n, h), add(a, n, h)]


def band_poly(sub, h):
    """A straight piece's plan rectangle, h each side of its line."""
    a, b = sub[0], sub[-1]
    L = math.dist(a, b)
    n = (-(b[1] - a[1]) / L, (b[0] - a[0]) / L)
    return [add(a, n, h), add(b, n, h), add(b, n, -h), add(a, n, -h)]


def draw_partition(v: Svg, p):
    pts = p.pts
    segs = list(zip(pts[:-1], pts[1:]))
    cum = [0.0]
    for a, b in segs:
        cum.append(cum[-1] + math.dist(a, b))

    def at(s):
        for i, (a, b) in enumerate(segs):
            if s <= cum[i + 1] + 1e-9 or i == len(segs) - 1:
                f = (s - cum[i]) / max(cum[i + 1] - cum[i], 1e-9)
                return (a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]))

    cuts = [0.0]
    for d0, d1 in sorted(p.doors + ([p.panel] if p.panel else [])):
        cuts += [d0, d1]
    cuts.append(cum[-1])
    style = {'removed': ('#d33', 'stroke-dasharray="6 4"'),
             'question': ('#d97706', ''),
             'changed': (C_CHANGE, '')}.get(p.status if v.marks or p.status != 'changed'
                                            else '', ('#555', ''))
    for i in range(0, len(cuts), 2):
        s0, s1 = cuts[i], cuts[i + 1]
        if s1 - s0 < 0.1:
            continue
        sub = [at(s0)] + [q for q, c in zip(pts, cum) if s0 < c < s1] + [at(s1)]
        if p.status == 'removed':
            v.pline(sub, stroke=style[0], sw=p.t * S, extra=f'opacity="0.25"')
            v.pline(sub, stroke=style[0], sw=1, extra=style[1])
        elif getattr(v, 'part_tone', None):       # faded: one path, see below
            pass
        elif p.panel:                            # bare 2x6 furring, no skins
            v.poly(band_poly(sub, p.t / 2 - design.PLY_T), fill=C_STUD, stroke='#555', sw=0.6)
        else:
            ply = getattr(design, 'PLY_T', 0.0)
            v.pline(sub, stroke=style[0], sw=p.t * S,
                    extra='stroke-linejoin="miter" stroke-linecap="butt"')
            if ply:                              # plywood skins, then the studs
                v.pline(sub, stroke=C_PLY, sw=max(p.t * S - 1.2, 0.5),
                        extra='stroke-linejoin="miter" stroke-linecap="butt"')
                v.pline(sub, stroke='#888', sw=(p.t - 2 * ply) * S,
                        extra='stroke-linejoin="miter" stroke-linecap="butt"')
            v.pline(sub, stroke='#f4f4f4', sw=max((p.t - 2 * ply) * S - 0.8, 0.5),
                    extra='stroke-linejoin="miter" stroke-linecap="butt"')
    for d0, d1 in p.doors:
        a, b = at(d0), at(d1)
        v.pline([a, b], stroke='#999', sw=0.5, extra='stroke-dasharray="3 3"' + (
            ' opacity="0.25"' if getattr(v, 'part_tone', None) else ''))
    if p.panel:                                   # removable skin on side R, open behind it
        poly = panel_poly(p)
        if getattr(v, 'part_tone', None):
            v.poly(poly, fill=v.part_tone, stroke='none', extra='opacity="0.6"')
        else:
            v.poly(poly, fill=C_PLY, stroke='#555', sw=0.6)
    cv = design.COVE
    if p.id == cv['part'] and not getattr(v, 'part_tone', None):    # recess in face L, plan cut at 4'
        q = [at(s) for s in (cv['bay'][0] + cv['lining'], cv['bay'][1] - cv['lining'])]
        u = ((q[1][0] - q[0][0]) / math.dist(*q), (q[1][1] - q[0][1]) / math.dist(*q))
        f, b = p.t / 2, design.PLY_T - p.t / 2
        c = [(e[0] - u[1] * o, e[1] + u[0] * o) for e, o in ((q[0], f), (q[0], b), (q[1], b), (q[1], f))]
        v.poly(c, fill='#fff', stroke='#fff', sw=1.0)
        v.pline(c, stroke='#555', sw=0.8)
    if p.status == 'removed':
        v.text(at(cum[-1] / 2), f'REMOVED: {p.note}', size=8, fill=style[0],
               rot=upright(math.degrees(math.atan2(pts[-1][1] - pts[0][1],
                                                   pts[-1][0] - pts[0][0]))))
    elif p.status == 'question':
        v.text((pts[0][0] + 6, pts[0][1] - 12), f'? {p.note}', size=8,
               fill=style[0], anchor='start')


C_ROOMDIM = '#0b5d3b'
C_TEMP = '#c45c00'                  # temporary marks (turning circle)
ROOM_LABEL_CLEAN, ROOM_DIM_CLEAN = 22, 18    # px: room view text sizes


def room_obstacles(m: Model):
    """Faces that bound the rooms: the interior block face (a closed ring)
    and both faces of every standing partition (door openings count as
    wall, so a room dimension never runs through a doorway)."""
    segs = []
    ring = finish_outline(m)
    segs += list(zip(ring, ring[1:] + ring[:1]))
    for p in design.PARTITIONS:
        if p.status == 'removed':
            continue
        for a, b in zip(p.pts, p.pts[1:]):
            d = math.dist(a, b)
            if d < 1e-9:
                continue
            n = (-(b[1] - a[1]) / d * p.t / 2, (b[0] - a[0]) / d * p.t / 2)
            for k in (1 - 2 * design.PLY_T / p.t if p.panel else 1, -1):     # no skin behind a panel
                segs.append(((a[0] + k * n[0], a[1] + k * n[1]),
                             (b[0] + k * n[0], b[1] + k * n[1])))
            # end caps
            segs += [((a[0] + n[0], a[1] + n[1]), (a[0] - n[0], a[1] - n[1])),
                     ((b[0] + n[0], b[1] + n[1]), (b[0] - n[0], b[1] - n[1]))]
    return segs


def ray_hit(p, u, segs):
    """Distance along p + t u (t > 0) to the first segment crossed."""
    best = None
    for a, b in segs:
        e = (b[0] - a[0], b[1] - a[1])
        den = u[0] * e[1] - u[1] * e[0]
        if abs(den) < 1e-12:
            continue
        w = (a[0] - p[0], a[1] - p[1])
        tt = (w[0] * e[1] - w[1] * e[0]) / den
        ss = (w[0] * u[1] - w[1] * u[0]) / den
        if tt > 1e-6 and -1e-9 <= ss <= 1 + 1e-9 and (best is None or tt < best):
            best = tt
    return best


def inside_ring(p, ring):
    """p inside the closed polygon ring (even-odd)."""
    n = 0
    for a, b in zip(ring, ring[1:] + ring[:1]):
        if (a[1] > p[1]) != (b[1] > p[1]):
            if a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]) > p[0]:
                n += 1
    return n % 2 == 1


def room_dims(m: Model, lsize: float = 11):
    """Clear room dimensions (finish face to finish face: skim coat on block,
    plywood on studs) along
    each room's axes (Room.axis; plan east / north by default), measured on
    lines just off the room label: [(room, heading, p0, p1)].  Labels in
    parentheses (exterior) are skipped."""
    segs = room_obstacles(m)
    ring = finish_outline(m)
    out = []
    for r in design.ROOMS:
        if r.name.startswith('('):
            continue
        below = 0.5 * lsize / S + 7                  # w line under the label
        a = math.radians(r.axis)
        u1, u2 = (math.cos(a), math.sin(a)), (-math.sin(a), math.cos(a))
        p1 = (r.x - u2[0] * below, r.y - u2[1] * below)
        p2 = label_box(r, lsize)[4]               # d line: through the label
        x0, y0, x1, y1, _ = label_box(r, lsize)
        above = (y1 - r.y) + 7                     # fallback: w line over it
        p1b = (r.x + u2[0] * above, r.y + u2[1] * above)
        side = (x1 - x0) / 2 + 5                   # d line beside the label
        p2r = (p2[0] + u1[0] * side, p2[1] + u1[1] * side)
        p2l = (p2[0] - u1[0] * side, p2[1] - u1[1] * side)
        if r.w_at is not None:                     # w line at a fixed place
            k = r.w_at - (p1[0] * u2[0] + p1[1] * u2[1])
            p1 = (p1[0] + u2[0] * k, p1[1] + u2[1] * k)
        if r.d_at is not None:                     # d line at a fixed place
            k = r.d_at - (p2[0] * u1[0] + p2[1] * u1[1])
            p2 = (p2[0] + u1[0] * k, p2[1] + u1[1] * k)

        def span(p, u):
            if not inside_ring(p, ring):
                return None
            fwd = ray_hit(p, u, segs)
            back = ray_hit(p, (-u[0], -u[1]), segs)
            return None if fwd is None or back is None else (back, fwd)

        for key, axis, cands, u in (('w', r.axis, (p1,) if r.w_at is not None
                                     else (p1, p1b), u1),
                                    ('d', r.axis + 90, (p2,) if r.d_at is not None
                                     else (p2r, p2l, p2), u2)):
            if key not in r.dims:
                continue
            ref = span(p2, u) if key == 'd' else None
            for p in cands:
                sp = span(p, u)
                if sp is None:
                    continue
                # beside the label only where it measures the same clear
                # dimension as through the label
                if key == 'd' and p is not p2 and (
                        ref is None or abs(sum(sp) - sum(ref)) > 1 / 16):
                    continue
                back, fwd = sp
                break
            else:
                continue
            out.append((r.name, axis, (p[0] - u[0] * back, p[1] - u[1] * back),
                        (p[0] + u[0] * fwd, p[1] + u[1] * fwd)))
    return out


def label_box(r, lsize):
    """Room label extent in plan inches: (x0, y0, x1, y1, center); for a
    label along the room axis (Room.rot) the box bounds the rotated text."""
    half = len(r.name) * 0.62 * lsize / S / 2
    h = 0.72 * lsize / S
    if not r.rot:
        return (r.x - half - 1, r.y - 1, r.x + half + 1, r.y + h + 1,
                (r.x, r.y + h / 2))
    a = math.radians(r.axis)
    u1, u2 = (math.cos(a), math.sin(a)), (-math.sin(a), math.cos(a))
    pts = [(r.x + u1[0] * s + u2[0] * t, r.y + u1[1] * s + u2[1] * t)
           for s in (-half - 1, half + 1) for t in (-1, h + 1)]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    return (min(xs), min(ys), max(xs), max(ys),
            (r.x + u2[0] * h / 2, r.y + u2[1] * h / 2))


def clip_out(a, b, box):
    """Parts of segment a-b outside the axis-aligned box (x0, y0, x1, y1)."""
    t0, t1 = 0.0, 1.0
    d = (b[0] - a[0], b[1] - a[1])
    for k, (lo, hi) in enumerate(((box[0], box[2]), (box[1], box[3]))):
        if abs(d[k]) < 1e-12:
            if not lo <= a[k] <= hi:
                return [(a, b)]
            continue
        ta, tb = sorted(((lo - a[k]) / d[k], (hi - a[k]) / d[k]))
        t0, t1 = max(t0, ta), min(t1, tb)
    if t0 >= t1:
        return [(a, b)]
    P = lambda t: (a[0] + d[0] * t, a[1] + d[1] * t)
    return [(a, P(t0)), (P(t1), b)]


def fixture_front(m: Model, pid):
    """Plan point at the front of the toilet or sink on partition pid: the
    toilet's lip, or the front of the sink's bowl."""
    import gen_furnish as gf
    fx = next(f for f in design.FIXTURES if f['kind'] in ('toilet', 'lav') and f['at'][1] == pid)
    x = fx['bowl'][0] - fx['w'] / 2 if 'bowl' in fx else 0.0
    return gf.Local(*gf.frame(m, fx)).pts([(x, fx['d'])])[0]


def temp_circles(m: Model, circles=None):
    """circles (default design.TEMP_CIRCLES) solved: [(label, center, r)].  Each circle is
    tangent to the room-side faces of its two partition legs, or midway
    between the fronts of the fixtures on two partitions ('between'), or on
    a door's line ('door') or a fixture's front edge ('front'), as
    design.DOOR_CIRCLES and KIT_CIRCLES say."""
    import gen_furnish as gf
    parts = {p.id: p for p in design.PARTITIONS}
    rooms = {r.name: r for r in design.ROOMS}
    out = []
    for c in getattr(design, 'TEMP_CIRCLES', []) if circles is None else circles:
        r = c['d'] / 2
        if 'between' in c:                      # midway between two fixtures' fronts
            a, b = (fixture_front(m, pid) for pid in c['between'])
            out.append((c['label'], ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2), r))
            continue
        if 'door' in c:
            pid, k, side = c['door']
            q, u = gf.part_at(parts[pid], sum(sorted(parts[pid].doors)[k]) / 2)
            out.append((c['label'], gf.add(q, gf.side_normal(u, side), r), r))
            continue
        if 'front' in c:
            def fixture(kind, run):
                return next(f for f in design.FIXTURES
                            if f['kind'] == kind and f['at'][:2] == ('run', run))
            kind, run = c['front']
            fx = fixture(kind, run)
            o, f = gf.frame(m, fx)
            x = 0.0                                 # along the edge, from its middle
            if 'drain' in c:
                sk = fixture(c['drain'], run)
                q = gf.Local(*gf.frame(m, sk)).pts([gf.sink1_drain(sk)])[0]
                e = gf.Local((0.0, 0.0), f).pts([(1.0, 0.0)])[0]
                x = (q[0] - o[0]) * e[0] + (q[1] - o[1]) * e[1]
            out.append((c['label'], gf.Local(o, f).pts([(x, fx['d'] + r)])[0], r))
            continue
        ref = (rooms[c['room']].x, rooms[c['room']].y)
        lines = []
        for pid, k in c['tangent']:
            if pid == 'run':                        # a run's interior finish face
                a, b, half = m.pt(k, 0, m.t_in), m.pt(k, m.geo[k]['L'], m.t_in), 0.0
            else:
                p = parts[pid]
                a, b, half = p.pts[k], p.pts[k + 1], p.t / 2
            L = math.dist(a, b)
            u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
            n = (-u[1], u[0])
            if (ref[0] - a[0]) * n[0] + (ref[1] - a[1]) * n[1] < 0:
                n = (-n[0], -n[1])                  # toward the room
            off = half + r                          # face, then the radius
            lines.append(((a[0] + n[0] * off, a[1] + n[1] * off), u))
        (p0, u0), (p1, u1) = lines
        den = u0[0] * u1[1] - u0[1] * u1[0]
        t0 = ((p1[0] - p0[0]) * u1[1] - (p1[1] - p0[1]) * u1[0]) / den
        out.append((c['label'], (p0[0] + u0[0] * t0, p0[1] + u0[1] * t0), r))
    return out


def seg_dist(p, a, b):
    ab = (b[0] - a[0], b[1] - a[1])
    L2 = ab[0] ** 2 + ab[1] ** 2
    if L2 < 1e-12:
        return math.dist(p, a)
    t = max(0.0, min(1.0, ((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1]) / L2))
    return math.dist(p, (a[0] + ab[0] * t, a[1] + ab[1] * t))


def circle_overlap(m: Model, c, r):
    """How far the circle runs into the nearest wall / partition face
    (0 = clear; tangency counts as clear)."""
    d = min(seg_dist(c, a, b) for a, b in room_obstacles(m))
    return max(0.0, r - d) if r - d > 1e-6 else 0.0


def angle_dims(m: Model):
    """design.ANGLE_DIMS: [(arc id, center, (phi0, phi1) radians, dim radius,
    sweep deg)].  The dimension arc is `off` outside the block face."""
    out = []
    for aid, off in getattr(design, 'ANGLE_DIMS', ()):
        e, g = m.by_id[aid], m.geo[aid]
        c = g['c']
        ph0 = math.atan2(g['p0'][1] - c[1], g['p0'][0] - c[0])
        ph1 = math.atan2(g['p1'][1] - c[1], g['p1'][0] - c[0])
        sg = -1 if e.turn == 'R' else 1
        ph1 = ph0 + sg * math.radians(e.sweep)   # unwrapped
        rd = e.r + off
        out.append((aid, c, (ph0, ph1), rd, e.sweep))
    return out


def draw_angle_dims(v: Svg, m: Model, col: str = '#6b5a2a'):
    """Angular dimensions of the arcs in design.ANGLE_DIMS: radial
    extension lines through the two tangent points, a dimension arc with
    architectural ticks, the sweep in degrees."""
    for aid, c, (ph0, ph1), rd, sweep in angle_dims(m):
        r = m.by_id[aid].r
        P = lambda rr, ph: (c[0] + rr * math.cos(ph), c[1] + rr * math.sin(ph))
        for ph in (ph0, ph1):
            v.pline([c, P(r, ph)], stroke=col, sw=0.4, extra='stroke-dasharray="3 2"')
            v.pline([P(r + 3, ph), P(rd + 5, ph)], stroke=col, sw=0.5)
            q, a = P(rd, ph), ph + 0.75 * math.pi  # tick: 45 deg to the arc, as tick()
            v.pline([(q[0] - 3 * math.cos(a), q[1] - 3 * math.sin(a)),
                     (q[0] + 3 * math.cos(a), q[1] + 3 * math.sin(a))],
                    stroke=col, sw=1.1)
        n = max(8, int(abs(ph1 - ph0) / math.radians(3)))
        v.pline([P(rd, ph0 + (ph1 - ph0) * k / n) for k in range(n + 1)],
                stroke=col, sw=0.7)
        phm = (ph0 + ph1) / 2
        v.text(P(rd + 3, phm), f'{aid} R{r:g}  {sweep:.2f}\u00b0', size=8, fill=col,
               weight='bold', rot=upright(math.degrees(phm) + 90), dy=3, halo=True)


def draw_temp_circles(v: Svg, m: Model, size: float = 9, circles=None):
    src = getattr(design, 'TEMP_CIRCLES', []) if circles is None else circles
    for spec, (label, c, r) in zip(src, temp_circles(m, circles)):
        cx, cy = v.X(c[0]), v.Y(c[1])
        v.add(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r * S:.2f}" fill="none" '
              f'stroke="{C_TEMP}" stroke-width="1.2" stroke-dasharray="6 3"/>')
        v.add(f'<g stroke="{C_TEMP}" stroke-width="0.8"><line x1="{cx - 5:.2f}" '
              f'y1="{cy:.2f}" x2="{cx + 5:.2f}" y2="{cy:.2f}"/><line x1="{cx:.2f}" '
              f'y1="{cy - 5:.2f}" x2="{cx:.2f}" y2="{cy + 5:.2f}"/></g>')
        t0, t1 = spec.get('label_dy', (-6, -11))
        t1 = min(t1, t0 - v.min_px * 1.05 / S)                # the second line clear of the first
        v.text((c[0], c[1] + t0), label, size=size, fill=C_TEMP, weight='bold',
               halo=True)
        ov = circle_overlap(m, c, r)
        v.text((c[0], c[1] + t1), spec.get('note') or
               (f'runs {fmt_fi(ov)} into a wall' if ov else 'clear of all walls'), size=size * 0.9, fill=C_TEMP, halo=True)


def leg_face(p, k, side):
    """Face of partition p's leg k on the given side (+1 = right of the leg
    direction, -1 = left), trimmed (mitered) where it meets the same-side
    faces of the neighbouring legs: (start, end)."""
    def line(j):
        a, b = p.pts[j], p.pts[j + 1]
        L = math.dist(a, b)
        w = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
        o = (w[1] * side * p.t / 2, -w[0] * side * p.t / 2)
        return (a[0] + o[0], a[1] + o[1]), w, L

    def meet(j1, j2):
        (a1, w1, _), (a2, w2, _) = line(j1), line(j2)
        den = w1[0] * w2[1] - w1[1] * w2[0]
        tt = ((a2[0] - a1[0]) * w2[1] - (a2[1] - a1[1]) * w2[0]) / den
        return (a1[0] + w1[0] * tt, a1[1] + w1[1] * tt)

    a, w, L = line(k)
    p0 = meet(k, k - 1) if k > 0 else a
    p1 = meet(k, k + 1) if k + 2 < len(p.pts) else (a[0] + w[0] * L, a[1] + w[1] * L)
    return p0, p1


def extra_dims(m: Model):
    """design.EXTRA_DIMS solved: [(p0, p1, heading)].  Start: an opening RO
    corner, the middle of a run face, the middle of a corner arc, a corner, or the
    middle of a partition leg face (whichever face gives the shorter line).  End: the near face of a
    partition leg, or the interior block face of a run."""
    parts = {p.id: p for p in design.PARTITIONS}
    ops = {o.id: o for o in m.openings}
    out = []
    segs = None
    for d in getattr(design, 'EXTRA_DIMS', []):
        if 'span' in d:                 # clear span through a point
            if segs is None:
                segs = room_obstacles(m)
            p = d['span']
            a = math.radians(d['heading'])
            uu = (math.cos(a), math.sin(a))
            fwd = ray_hit(p, uu, segs)
            back = ray_hit(p, (-uu[0], -uu[1]), segs)
            if fwd is None or back is None:
                continue
            out.append(((p[0] - uu[0] * back, p[1] - uu[1] * back),
                        (p[0] + uu[0] * fwd, p[1] + uu[1] * fwd), d['heading']))
            continue
        if 'corner' in d:               # from a corner's point on a face
            i = [e.id for e in m.chain].index(d['corner'])
            ln = m.chain[i - 1].id
            off = m.t_in if d['face'] == 'in' else 0.0
            starts = [m.pt(ln, m.face_s(ln, off)[1], off)]
        elif 'arc' in d:                # from the middle of a corner arc
            g = m.geo[d['arc']]
            c = g['c']
            a0 = math.atan2(g['p0'][1] - c[1], g['p0'][0] - c[0])
            a1 = math.atan2(g['p1'][1] - c[1], g['p1'][0] - c[0])
            da = (a1 - a0 + math.pi) % (2 * math.pi) - math.pi
            am = a0 + da / 2
            rr = g['rin'] - (m.t_in - m.t) if d['face'] == 'in' else g['r']
            starts = [(c[0] + rr * math.cos(am), c[1] + rr * math.sin(am))]
        elif 'run' in d:                # from the middle (or point s) of a run's face
            g = m.geo[d['run']]
            off = m.t_in if d['face'] == 'in' else 0.0
            starts = [m.pt(d['run'], d.get('s', g['L'] / 2), off)]
        elif 'part' in d:               # from the middle of a partition face
            pp, k = parts[d['part'][0]], d['part'][1]
            starts = []
            for side in (1, -1):
                f0, f1 = leg_face(pp, k, side)
                starts.append(((f0[0] + f1[0]) / 2, (f0[1] + f1[1]) / 2))
        else:                           # from an opening RO corner
            o = ops[d['opening']]
            r0, r1 = m.ro_s[o.id]
            starts = [m.pt(o.run, r0 if d['jamb'] == 'start' else r1,
                           m.t_in if d['face'] == 'in' else 0.0)]
        u = m.geo[d['parallel']]['u']
        best = None
        for p0 in starts:
            if isinstance(d['to'], str):            # interior face of a run
                g = m.geo[d['to']]
                ti = m.t_in
                tgt = [((g['p0'][0] + g['n'][0] * ti, g['p0'][1] + g['n'][1] * ti),
                        (g['p1'][0] + g['n'][0] * ti, g['p1'][1] + g['n'][1] * ti))]
            else:                                   # near face of a partition leg
                p = parts[d['to'][0]]
                k = d['to'][1]
                a, b = p.pts[k], p.pts[k + 1]
                L = math.dist(a, b)
                w = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
                n = (-w[1], w[0])
                if (p0[0] - a[0]) * n[0] + (p0[1] - a[1]) * n[1] < 0:
                    n = (-n[0], -n[1])              # toward the start point
                tgt = [((a[0] + n[0] * p.t / 2, a[1] + n[1] * p.t / 2),
                        (b[0] + n[0] * p.t / 2, b[1] + n[1] * p.t / 2))]
            for uu in (u, (-u[0], -u[1])):
                t_ = ray_hit(p0, uu, tgt)
                if t_ is not None and (best is None or t_ < best[0]):
                    best = (t_, uu, p0)
        if best is None:
            continue
        t_, uu, p0 = best
        p1 = (p0[0] + uu[0] * t_, p0[1] + uu[1] * t_)
        out.append((p0, p1, math.degrees(math.atan2(uu[1], uu[0]))))
    return out


def draw_room_dims(v: Svg, m: Model, lsize: float = 11, dsize: float = 9, skip=(),
                   avoid=()):
    """Room dimensions plus design.EXTRA_DIMS.  Lines break around room
    labels (not those in skip, drawn elsewhere); each value sits on the longer piece, slid along it clear of
    the other dimension lines (or past an indoor end when too short), and
    clear of the avoid polygons (furniture) where the line has room."""
    lsize, dsize = max(lsize, v.min_px), max(dsize, v.min_px)
    rooms = {r.name: r for r in design.ROOMS}
    boxes = [label_box(r, lsize)[:4] for r in design.ROOMS if r.name not in skip]
    ring = offset_outline(m, m.t_in)
    lines = [(a, b, axis, False, [(a, b)] if name in skip else
              clip_out(a, b, label_box(rooms[name], lsize)[:4]))
             for name, axis, a, b in room_dims(m, lsize)]
    for a, b, h in extra_dims(m):
        parts = [(a, b)]
        for bx in boxes:
            parts = [pq for p, q in parts for pq in clip_out(p, q, bx)]
        lines.append((a, b, h, True, parts))
    for a, b, axis, dot, parts in lines:        # all lines under all text
        for p, q in parts:
            v.pline([p, q], stroke=C_ROOMDIM, sw=0.8)
        L = math.dist(a, b)
        tx, ty = tick(((b[0] - a[0]) / L, (b[1] - a[1]) / L), 4.0)
        for q in (a, b):                       # architectural ticks, turned with the line
            x, y = v.X(q[0]), v.Y(q[1])
            v.add(f'<line x1="{x - tx:.2f}" y1="{y + ty:.2f}" x2="{x + tx:.2f}" '
                  f'y2="{y - ty:.2f}" stroke="{C_ROOMDIM}" stroke-width="1.2"/>')
        if dot:
            v.add(f'<circle cx="{v.X(a[0]):.2f}" cy="{v.Y(a[1]):.2f}" r="1.8" '
                  f'fill="{C_ROOMDIM}"/>')
    for i, (a, b, axis, dot, parts) in enumerate(lines):
        L = math.dist(a, b)
        txt = fmt_fi(L)
        tl = len(txt) * 0.55 * dsize / S + 4       # text length, plan inches
        p, q = max(parts, key=lambda pq: math.dist(*pq))   # text on the longer
        if math.dist(p, q) >= tl:
            # slide the text along its line clear of the other dimension
            # lines crossing it
            Lp = math.dist(p, q)
            w = ((q[0] - p[0]) / Lp, (q[1] - p[1]) / Lp)
            cross = [s for s in (ray_hit(p, w, [(la, lb)])
                                 for j, (la, lb, *_r) in enumerate(lines) if j != i)
                     if s is not None and s <= Lp]
            r = math.radians(upright(axis))
            up, hgt = (math.sin(r), math.cos(r)), dsize / S + 1.5   # text stands on the line

            def covered(cc):
                return any(inside_ring((p[0] + w[0] * s + up[0] * n,
                                        p[1] + w[1] * s + up[1] * n), ring_)
                           for ring_ in avoid for n in (0.5, hgt / 2, hgt)
                           for s in (cc + tl * (i / 16 - 0.5) for i in range(17)))
            spots = [cc for cc in (Lp / 2 + (k + 1) // 2 * (1 if k % 2 else -1)
                                   for k in range(int(Lp) + 1))
                     if tl / 2 <= cc <= Lp - tl / 2 and all(
                         abs(s - cc) > tl / 2 + 2 for s in cross)]
            c = next((cc for cc in spots if not covered(cc)), (spots + [Lp / 2])[0])
            mid = (p[0] + w[0] * c, p[1] + w[1] * c)
        elif dot:          # short extra dimension: centered, as drawn before
            mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        else:              # too short: past whichever end stays indoors
            u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
            for e, sg in ((b, 1), (a, -1)):
                mid = (e[0] + sg * u[0] * (tl / 2 + 3), e[1] + sg * u[1] * (tl / 2 + 3))
                far = (e[0] + sg * u[0] * (tl + 3), e[1] + sg * u[1] * (tl + 3))
                if inside_ring(mid, ring) and inside_ring(far, ring):
                    v.pline([e, (e[0] + sg * u[0] * 3, e[1] + sg * u[1] * 3)],
                            stroke=C_ROOMDIM, sw=0.8)
                    break
            else:          # both ends outdoors (WH bulb): centred on the line
                mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        v.text(mid, txt, size=dsize, fill=C_ROOMDIM, rot=upright(axis),
               dy=-3, weight='bold', halo=True)


def door_swing(m: Model, o, a0: float, a1: float, n: int = 13):
    """(hinge, [leaf tip points]) of a door Opening's leaf swept from a0 to
    a1 degrees (0 = closed, 90 = open square to the wall).  Hinged at the
    rough-opening jamb (the face of any cast jamb pour)."""
    j0, j1 = m.ro_s[o.id]
    t = m.t
    n_env = -(design.INSUL_T + design.EIFS_T)
    out = o.swing == 'out'
    hs_ = j0 if o.hinge_end() == 'start' else j1
    toward = 1 if hs_ == j0 else -1      # closed leaf runs toward the other jamb
    w = o.leaf or (j1 - j0)
    n_face = n_env if out else t         # frame at the face it swings to
    sgn = -1 if out else 1               # +n = inward
    hinge = m.pt(o.run, hs_, n_face)
    nv, u = m.geo[o.run]['n'], m.geo[o.run]['u']
    pts = []
    for i in range(n):
        a = math.radians(a0 + (a1 - a0) * i / max(n - 1, 1))
        pts.append(add(add(hinge, u, toward * w * math.cos(a)), nv,
                       sgn * w * math.sin(a)))
    return hinge, pts


def draw_opening(v: Svg, m: Model, o, label: bool = True, label_at=None):
    """label_at: plan point of the door text's first line (default: past the
    open leaf)."""
    t = m.t
    lid = o.run
    j0, j1 = m.op_s[o.id]
    h = m.geo[lid]['h']
    col = C_CHANGE if o.change and v.marks else '#000'
    rot = upright(h)
    if o.kind == 'penetration':
        c = m.pt(lid, (j0 + j1) / 2, t / 2)
        r = (j1 - j0) / 2 * S
        v.add(f'<circle cx="{v.X(c[0]):.1f}" cy="{v.Y(c[1]):.1f}" r="{r:.1f}" '
              f'fill="#fff" stroke="{col}" stroke-width="1.2"/>')
        v.text(m.pt(lid, (j0 + j1) / 2, -10), o.label, size=8, fill=col,
               rot=rot, dy=3)                # outside: clear of the room text
        return
    overhead = o.kind == 'round' or bool(o.high)     # above the plan cut
    dash = 'stroke-dasharray="4 3"' if overhead else ''
    n_env = -(design.INSUL_T + design.EIFS_T)
    r0, r1 = m.ro_s[o.id]
    if not overhead:
        # insulation + EIFS are cut only at the frame RO: they run across
        # any cast jamb pour inside the masonry opening
        v.poly(band(m, lid, r0, r1, n_env - 0.3, 0.0), fill='#fff', stroke='none',
               sw=0)
        v.poly(band(m, lid, j0, j1, 0.0, m.t_in + 0.2), fill='#fff', stroke='none',
               sw=0)
    for j, r in ((j0 - o.pier[0], r0), (j1 + o.pier[1], r1)):
        v.pline([m.pt(lid, r, n_env), m.pt(lid, r, 0.0)], stroke=col, sw=1.2,
                extra=dash)
        v.pline([m.pt(lid, j, 0.0), m.pt(lid, j, t)], stroke=col, sw=1.2,
                extra=dash)
    # poured concrete: piers outside + jamb pours inside the masonry opening
    for a, b in m.cip_s[o.id]:
        v.poly(band(m, lid, a, b), fill=getattr(v, 'one_fill', None) or C_CIP,
               stroke='#000', sw=0.9)
    j0, j1 = m.ro_s[o.id]
    if o.kind in ('window', 'round'):
        for n in (t / 2 - 1, t / 2 + 1):
            v.pline([m.pt(lid, j0, n), m.pt(lid, j1, n)], stroke=col, sw=0.7,
                    extra=dash)
    else:   # door: leaf open 90 deg + swing arc (see Opening.hand / swing)
        hinge, leaf_end = door_swing(m, o, 90, 90)
        v.pline([hinge, leaf_end[0]], stroke=col, sw=1)
        v.pline(door_swing(m, o, 0, 90)[1], stroke=col, sw=0.5,
                extra='stroke-dasharray="3 3"')
    hs = ''
    if o.sill is not None and o.head is not None:
        hs = f' | {o.sill:g}-{m.frame_head(o):g} AFF'
    if o.kind == 'door' and o.hand:
        hs += (f' | {fmt_fi(o.leaf)} ' if o.leaf else ' | ') + \
              f'{o.hand} {o.swing}swing'
    mo = (f' (MO {fmt_fi(o.width)}, cast {o.cast[0]:g}+{o.cast[1]:g})'
          if any(o.cast) else '')
    if any(o.pier):
        mo = ' (' + ', '.join(f'{a + c:g}" poured pier {side}' for a, c, side in
                              ((o.pier[0], o.cast[0], 'W' if lid == 'N' else 'start'),
                               (o.pier[1], o.cast[1], 'E' if lid == 'N' else 'end'))
                              if a) + ')'
    a0, a1 = m.mo_s[o.id]                 # actual masonry opening (A-601)
    lbl = f'{o.label}  {fmt_fi(a1 - a0)}{mo}{hs}' + ('  Δ' if o.change and v.marks else '')
    n_lbl = t + 10 if o.kind != 'door' else (t + 10 if o.swing == 'out' else -44)
    if o.high and o.kind != 'round':      # overhead: compact, further inside
        lbl = f'{o.id} high {fmt_fi(o.ro)} | {o.sill:g}-{o.head:g}' + \
              ('  Δ' if o.change and v.marks else '')
        n_lbl = t + 36
    if label and o.kind == 'door':
        # two lines (opening + MO / sill-head + swing), inside the room: past
        # the open leaf for an inswing door, just in from the wall otherwise
        l1 = f'{o.label}  {fmt_fi(a1 - a0)}{mo}' + ('  Δ' if o.change and v.marks else '')
        l2 = hs[3:] if hs.startswith(' | ') else hs
        n1 = t + ((o.leaf or o.ro) + (5 if v.min_px else 8) if o.swing == 'in' else 8)
        text_lines(v, label_at or m.pt(lid, (j0 + j1) / 2, n1), [l1, l2], 9, rot=rot, fill=col, dy=3,
                   lead=v.min_px * 1.2 / S if v.min_px else None)
    elif label:
        v.text(m.pt(lid, (j0 + j1) / 2, n_lbl), lbl, size=9, fill=col, rot=rot,
               dy=3)


def areas(m: Model):
    """[(label, square feet)], total-to-EIFS first."""
    env = design.INSUL_T + design.EIFS_T
    return [
        (f'TOTAL, to outside of EIFS ({env:g}" outside block)',
         m.outline_area(-env) / 144),
        ('to exterior block face', m.outline_area(0) / 144),
        (f'inside block face (interior, {fmt_in(m.t)} wall)', m.outline_area(m.t) / 144),
    ]


def stake_points(m: Model):
    ref = m.geo[design.STAKE_REF]['p']
    out = []
    for kid, desc, p, r in m.key_points():
        out.append((kid, desc, p, r, (p[0] - ref[0], p[1] - ref[1])))
    return out


def draw_panel(v: Svg, m: Model, course, kp):
    x0 = v.plan_w + 10
    y = v.top + 10
    v.add(f'<line x1="{x0 - 10}" y1="{v.top}" x2="{x0 - 10}" y2="100%" '
          'stroke="#ccc"/>')

    def row(cells, widths, yy, size=10, weight='normal', fill='#111'):
        xx = x0
        for c, w in zip(cells, widths):
            anchor = 'start'
            v.text((xx, yy), str(c), size=size, anchor=anchor, weight=weight,
                   px=True, fill=fill)
            xx += w

    # legend
    v.text((x0, y + 12), 'LEGEND', size=13, anchor='start', weight='bold', px=True)
    y += 24
    items = [(C_FULL, 'full block 8x8x16 (actual 7-5/8x7-5/8x15-5/8)'), (C_HALF, 'half block 8x8x8'),
             (C_CUT, 'CUT block'), (C_CIP, 'cast-in-place'),
             (C_INSUL, f'insulation {design.INSUL_T:g}"'),
             (C_EIFS, f'EIFS coats {design.EIFS_T:g}"')]
    for i, (c, s) in enumerate(items):
        xx = x0 + i * 168
        v.add(f'<rect x="{xx}" y="{y}" width="22" height="12" fill="{c}" '
              'stroke="#222" stroke-width="0.7"/>')
        v.text((xx + 28, y + 10), s, size=10, anchor='start', px=True)
    y += 26
    v.text((x0, y), 'Δ / magenta = changed per changeNotes.txt;  red dashed = '
           'removed;  orange = open question;  blue ticks = 8" module from the '
           'corner end;  dashed grey = 16" slab edge;  dash-dot = roof edge;  K# = stake points;  '
           'dashed blue box L# = precast lintel (overhead)',
           size=9.5, anchor='start', px=True, fill='#444')
    y += 14
    flips = [c.id for c in design.CHAIN if isinstance(c, Corner) and c.flip]
    v.text((x0, y), 'Course 1: run ENDING at a corner passes through; course 2: '
           'run STARTING there passes through'
           + (f' (reversed at {", ".join(flips)})' if flips else '')
           + '. Runs go clockwise.',
           size=9.5, anchor='start', px=True, fill='#444')
    y += 30

    # floor areas
    v.text((x0, y), 'FLOOR AREA', size=13, anchor='start', weight='bold', px=True)
    y += 20
    for i, (lbl, sf) in enumerate(areas(m)):
        v.text((x0, y), lbl, size=12 if i == 0 else 10.5, anchor='start', px=True,
               weight='bold' if i == 0 else 'normal')
        v.text((x0 + 430, y), f'{sf:,.1f} SF', size=12 if i == 0 else 10.5,
               anchor='end', px=True, weight='bold' if i == 0 else 'normal')
        y += 16 if i == 0 else 14
    y += 18

    # runs table
    v.text((x0, y), f'WALL RUNS (exterior block face), course {course}', size=13,
           anchor='start', weight='bold', px=True)
    y += 18
    W = [42, 250, 90, 62, 140, 120, 120]
    row(['id', 'name', 'length', '/8"', 'ends (start/end)', f'c{course} F/H/cut',
         'CIP fill'], W, y, weight='bold', size=10)
    y += 15
    for ln in m.lines:
        L = m.geo[ln.id]['L']
        (k0, t0, _), (k1, t1, _) = m.ends[ln.id]
        nm = lambda k, tr: {'corner': 'cvx' if tr == 'R' else 'ccv',
                            'tan': 'curve'}.get(k, k)
        cuts = []
        if ln.mat == 'CIP':
            st, cip = 'CIP', ''
        else:
            c, cuts, cipl = m.run_stats(ln.id, course)
            st = f'{c["full"]}/{c["half"]}/' + (
                '+'.join(f'{x:.1f}"' for x in cuts) if cuts else '0')
            cip = f'{cipl:.2f}"' if cipl > 0.01 else '-'
        fill = C_CHANGE if ln.change else ('#a33' if cuts else '#111')
        row([ln.id, ln.name[:40], fmt_fi(L), f'{L / MOD:.2f}',
             f'{nm(k0, t0)} / {nm(k1, t1)}', st, cip], W, y, fill=fill, size=10)
        y += 14
    y += 18

    # openings table
    v.text((x0, y), 'OPENINGS (actual masonry openings; jamb faces along the run, '
           'exterior block face)', size=13, anchor='start', weight='bold', px=True)
    y += 18
    W2 = [70, 34, 150, 70, 70, 120, 70, 70, 330]
    row(['id', 'run', 'label', 'MO', 'RO', 'jambs (s)', 'sill', 'head', 'change / note'],
        W2, y, weight='bold')
    y += 15
    for o in m.openings:
        a0, a1 = m.mo_s[o.id]
        r0, r1 = m.ro_s[o.id]
        sill = '' if o.sill is None else f'{o.sill:g}" ({o.sill / MOD:g}c)'
        fh = m.frame_head(o)
        head = '' if o.head is None else (
            f'{fh:g}" ({o.head / MOD:g}c+{fh - o.head:g})' if fh != o.head
            else f'{o.head:g}" ({o.head / MOD:g}c)')
        row([o.id, o.run, o.label, fmt_fi(a1 - a0), fmt_fi(r1 - r0) + ('*' if any(o.cast) else ''),
             f'{fmt_fi(a0)} - {fmt_fi(a1)}', sill, head,
             (o.change or o.note)[:54]], W2, y,
            fill=C_CHANGE if o.change else '#111', size=9.5)
        y += 13.5
    y += 6
    v.text((x0, y), '(Nc) = height in 8" courses above the finished-floor datum '
           '(floor-to-coursing relationship not yet defined); head = RO head, '
           '(Nc+2.5) = lintel bearing course + door-lintel notch; '
           'MO = between the actual jamb faces; RO* = MO less the cast jamb pours', size=9,
           anchor='start', px=True, fill='#555')
    y += 26

    # lintel schedule
    if m.lintels:
        v.text((x0, y), f'PRECAST LINTELS: {design.LINTEL_TYPE}, '
               f'{design.LINTEL_BEARING:g}" nominal bearing', size=13,
               anchor='start', weight='bold', px=True)
        y += 18
        W4 = [40, 40, 140, 80, 90, 120, 120, 380]
        row(['id', 'run', 'over', 'length', 'bearing', 'bears at', 'RO head',
             'note'], W4, y, weight='bold')
        y += 15
        for li in m.lintels:
            row([li['id'], li['run'], ' + '.join(li['over']), fmt_fi(li['length']),
                 ' / '.join(f'{b:g}"' for b in li['bearing']),
                 f'{li["bottom"]:g}" AFF ({li["bottom"] / MOD:g}c)',
                 f'{li["frame_head"]:g}" AFF',
                 '; '.join((['2-1/2" recess'] if li['notch'] else ['flush'])
                           + li['notes'])[:64]],
                W4, y, size=9.5, fill='#a33' if li['notes'] and
                any('onto' in n for n in li['notes']) else '#111')
            y += 13.5
        for bl in m.beam_lintels:
            row([bl['id'], bl['run'], ' + '.join(bl['over']),
                 fmt_fi(bl['s1'] - bl['s0']), '-',
                 f'{bl["bottom"]:g}" AFF', f'{bl["bottom"]:g}" AFF',
                 f'CIP tie beam drops to the head, {bl["depth"][0]:.2f}-'
                 f'{bl["depth"][1]:.2f}" deep'
                 + (f' ({bl["short"]:.2f}" < min)' if bl['short'] > 1e-9 else '')],
                W4, y, size=9.5, fill='#b85a00' if bl['short'] > 1e-9 else '#111')
            y += 13.5
        y += 26

    # stake table
    ref = design.STAKE_REF
    v.text((x0, y), f'STAKE-OUT POINTS: exterior block face, from {ref} '
           f'({m.by_id[ref].name.split(" - ")[0]})', size=13, anchor='start',
           weight='bold', px=True)
    y += 15
    v.text((x0, y), 'dx = plan east, dy = plan north (sheet axes, NOT true north). '
           'The slab edge is flush with the block face.', size=9.5, anchor='start',
           px=True, fill='#555')
    y += 16
    W3 = [40, 120, 230, 110, 110, 90, 90]
    row(['K#', 'id', 'description', 'dx', 'dy', 'dx ft', 'dy ft'], W3, y,
        weight='bold')
    y += 14
    for i, (kid, desc, p, r, rel) in enumerate(kp):
        row([f'K{i + 1}', kid, desc[:38], fmt_fi(rel[0]), fmt_fi(rel[1]),
             f'{rel[0] / 12:.3f}', f'{rel[1] / 12:.3f}'], W3, y, size=9.5,
            fill='#c00' if kid == ref else '#111')
        y += 13
    if m.warnings:
        y += 12
        for w in m.warnings:
            v.text((x0, y), 'WARNING: ' + w, size=10, anchor='start', px=True,
                   fill='#c00')
            y += 13
    return y


# --------------------------------------------------------------------------
def report(m: Model) -> str:
    L = []
    L.append('# CMU2 layout report\n')
    L.append('Generated by `cmu2/gen_cmu2.py` from `cmu2/design.py`. Do not edit '
             'by hand.\n')
    L.append(f'Chain closure error: {m.closure_error():.2e} in.  Solved lengths: '
             + ', '.join(f'{ln.id} = {fmt_fi(m.lengths[ln.id])} '
                         f'({m.lengths[ln.id]:.3f}")'
                         for ln in m.lines if ln.length is None) + '\n')
    L.append('## Floor area\n')
    L.append('| measured to | area (SF) |')
    L.append('|---|---|')
    for lbl, sf in areas(m):
        L.append(f'| {lbl} | {sf:.1f} |')
    L.append('')
    L.append(f'Exterior envelope: {design.INSUL_T:g}" insulation + '
             f'{design.EIFS_T:g}" EIFS coats outside the block face. Stake-out '
             'points below are on the block face, not the EIFS.\n')
    L.append('## Wall runs (exterior block face)\n')
    L.append(f'Blocks are actual {fmt_in(m.t)} x {fmt_in(m.t)} x 15 5/8" with 3/8" '
             'joints on the 8" module. "head joints": a run between two square '
             'corners keeps its nominal block count and its far corner takes the '
             'difference, so every joint is 3/8".\n')
    L.append('| run | name | length | /8" | c1 full/half/cut | c2 full/half/cut '
             '| CIP fill | head joints | change |')
    L.append('|---|---|---|---|---|---|---|---|---|')
    for ln in m.lines:
        Ln = m.geo[ln.id]['L']
        cells = []
        cipl = 0
        for c in (1, 2):
            if ln.mat == 'CIP':
                cells.append('CIP')
                continue
            st, cuts, cipl = m.run_stats(ln.id, c)
            cells.append(f'{st["full"]}/{st["half"]}/'
                         + ('+'.join(f'{x:.2f}"' for x in cuts) if cuts else '0'))
        hj = []
        for c in (1, 2):
            for pc in (m.layout[c].get(ln.id, []) if ln.mat != 'CIP' else []):
                nj = len(pc.units) - 1
                if abs(pc.spread) > 1e-6 and nj > 0:
                    sg = '+' if pc.spread > 0 else '-'
                    hj.append(f'c{c} {sg}{fmt_in(abs(pc.spread))[:-1]}" / {nj} '
                              f'({sg}{fmt_in(abs(pc.spread) / nj, 64)[:-1]}" ea)')
        L.append(f'| {ln.id} | {ln.name} | {fmt_fi(Ln)} | {Ln / MOD:.3f} | '
                 f'{cells[0]} | {cells[1]} | '
                 f'{(f"{cipl:.2f} in" if cipl > 0.01 else "-")} | '
                 f'{"; ".join(hj) or "3/8\""} | {ln.change} |')
    L.append('\n## Openings\n')
    L.append('Actual openings only. MO: between the actual jamb faces (a block jamb '
             'carries no joint into the opening; poured jambs as formed). RO: the MO '
             'less any cast jamb pours. Jambs: the actual jamb faces along the run.\n')
    L.append('| id | run | label | MO | RO | jambs along run (s0-s1) | sill | head | '
             'change | note |')
    L.append('|---|---|---|---|---|---|---|---|---|---|')
    for o in m.openings:
        a0, a1 = m.mo_s[o.id]
        r0, r1 = m.ro_s[o.id]
        L.append(f'| {o.id} | {o.run} | {o.label} | {fmt_in(a1 - a0)} | {fmt_in(r1 - r0)}'
                 + (f' (cast jambs {o.cast[0]:g}" + {o.cast[1]:g}")' if any(o.cast) else '')
                 + ' | '
                 f'{fmt_fi(a0)} - {fmt_fi(a1)} | {o.sill if o.sill is not None else ""} | '
                 f'{m.frame_head(o) if o.head is not None else ""} | {o.change} | {o.note} |')
    L.append('\n"head" is the rough-opening head: lintel bearing height, plus '
             'the 2-1/2" lintel notch at doors.')
    if m.lintels:
        L.append(f'\n## Precast lintels\n')
        L.append(f'{design.LINTEL_TYPE}, {design.LINTEL_H:g}" (one course) high, '
                 f'{design.LINTEL_BEARING:g}" nominal bearing each end. The '
                 f'{design.LINTEL_NOTCH:g}" recess in the underside of door '
                 'lintels spans the clear opening; window lintels are flush. '
                 'Lengths are nominal; size for load by the engineer.\n')
        L.append('| id | run | over | length | s0 - s1 along run | bearing start / end '
                 '| bears at (AFF) | notch | RO head (AFF) | note |')
        L.append('|---|---|---|---|---|---|---|---|---|---|')
        for li in m.lintels:
            L.append(f'| {li["id"]} | {li["run"]} | {" + ".join(li["over"])} | '
                     f'{fmt_fi(li["length"])} | {fmt_fi(li["s0"])} - {fmt_fi(li["s1"])} | '
                     + ' / '.join(f'{b:g}"' for b in li['bearing'])
                     + f' | {li["bottom"]:g}" | {li["notch"]:g}" | {li["frame_head"]:g}" | '
                     f'{"; ".join(li["notes"])} |')
        for bl in m.beam_lintels:
            L.append(f'| {bl["id"]} | {bl["run"]} | {" + ".join(bl["over"])} | '
                     f'{fmt_fi(bl["s1"] - bl["s0"])} | {fmt_fi(bl["s0"])} - '
                     f'{fmt_fi(bl["s1"])} | - | - | 0" | {bl["bottom"]:g}" | '
                     f'no precast: CIP tie beam drops to the head, '
                     f'{bl["depth"][0]:.2f}-{bl["depth"][1]:.2f}" deep'
                     + (f', {bl["short"]:.2f}" under the {design.TIE_MIN:g}" minimum'
                        if bl['short'] > 1e-9 else '') + ' |')
    L.append('\n## Stake-out points (exterior block face)\n')
    L.append(f'Relative to `{design.STAKE_REF}`. dx = plan east, dy = plan north '
             '(sheet axes, not true north).\n')
    L.append('| K# | id | description | dx | dy | dx (ft) | dy (ft) | dist (ft) |')
    L.append('|---|---|---|---|---|---|---|---|')
    for i, (kid, desc, p, r, rel) in enumerate(stake_points(m)):
        L.append(f'| K{i + 1} | {kid} | {desc} | {fmt_fi(rel[0])} | '
                 f'{fmt_fi(rel[1])} | {rel[0] / 12:.4f} | {rel[1] / 12:.4f} | '
                 f'{math.hypot(*rel) / 12:.4f} |')
    if m.warnings:
        L.append('\n## Warnings\n')
        L += [f'- {w}' for w in m.warnings]
    return '\n'.join(L) + '\n'


def write_extras(m: Model):
    """--all: the standalone drawings outside the ANSI C set (plans, elevations,
    roof, stakes, furnished, blank sheet format)."""
    import fitz
    import gen_elev
    import gen_furnish
    import gen_roof
    import gen_stakes
    import titleblock
    from svgdash import undash
    for c in (1, 2):
        svg = draw_plan(m, c)
        with open(os.path.join(OUT, f'cmu2_plan_c{c}.svg'), 'w', encoding='utf-8') as f:
            f.write(svg)
        doc = fitz.open('svg', undash(svg).encode('utf-8'))
        fitz.open('pdf', doc.convert_to_pdf()).save(
            os.path.join(OUT, f'cmu2_plan_c{c}.pdf'))
        doc = fitz.open('svg', undash(draw_plan_letter(m, c)).encode('utf-8'))
        fitz.open('pdf', doc.convert_to_pdf()).save(
            os.path.join(OUT, f'cmu2_plan_c{c}_letter.pdf'))
    doc = fitz.open('svg', undash(draw_plan_letter(m, 1, clean=True)).encode('utf-8'))
    fitz.open('pdf', doc.convert_to_pdf()).save(
        os.path.join(OUT, 'cmu2_plan_rooms_letter.pdf'))
    for g in (gen_stakes, gen_elev, gen_roof, gen_furnish):
        g.write(m)
    titleblock.write_blank(m)


def start_model():
    """gen_blend.py in a process of its own, beside the PDFs; None without Blender."""
    import subprocess
    import gen_blend
    if not gen_blend.find_blender():
        print('3D model skipped: Blender not found (cmu2/HOWTO-BLEND.md)')
        return None
    return subprocess.Popen([sys.executable, os.path.join(HERE, 'gen_blend.py')], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, encoding='utf-8', errors='replace', env={**os.environ, 'PYTHONIOENCODING': 'utf-8'})


def main(argv=None):
    ap = argparse.ArgumentParser(description='Build the CMU2 drawing set, report, points and 3D model.')
    ap.add_argument('--all', action='store_true',
                    help='also write the standalone drawings that are not in the set')
    ap.add_argument('--no-model', action='store_true', help='do not rebuild the 3D model')
    args = ap.parse_args(argv)
    model = None if args.no_model else start_model()
    try:
        write_all(args)
    finally:
        said = model.communicate()[0] if model else ''
    if model:
        print('3D model:', said.strip())
        if model.returncode:
            raise SystemExit('The PDFs are done, but the 3D model failed: see above.')


def write_all(args):
    m = Model(design)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'cmu2_report.md'), 'w', encoding='utf-8') as f:
        f.write(report(m))
    with open(os.path.join(OUT, 'cmu2_points.csv'), 'w', newline='',
              encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['K', 'id', 'description', 'dx_in', 'dy_in', 'dx_ftin',
                    'dy_ftin', 'x_from_origin_in', 'y_from_origin_in'])
        for i, (kid, desc, p, r, rel) in enumerate(stake_points(m)):
            w.writerow([f'K{i + 1}', kid, desc, f'{rel[0]:.3f}', f'{rel[1]:.3f}',
                        fmt_fi(rel[0]), fmt_fi(rel[1]), f'{p[0]:.3f}', f'{p[1]:.3f}'])
    print(f'closure error {m.closure_error():.2e} in; solved: '
          + ', '.join(f'{ln.id}={fmt_fi(m.lengths[ln.id])}'
                      for ln in m.lines if ln.length is None))
    for ln in m.lines:
        print(f'  {ln.id:3} {fmt_fi(m.geo[ln.id]["L"]):>14}  {run_flag(m, ln, 1)}')
    for lbl, sf in areas(m):
        print(f'  area {sf:8.1f} SF  {lbl}')
    for w in m.warnings:
        print('WARNING:', w)
    import gen_overlay
    import titleblock
    titleblock.write(m)
    gen_overlay.write(m)                 # skipped without the (untracked) IFP PDF
    if args.all:
        write_extras(m)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
