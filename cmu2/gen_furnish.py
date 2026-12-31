"""Furnished floor plan, letter landscape: cmu2/out/cmu2_plan_furnished_letter.pdf

    python cmu2/gen_furnish.py      (also run by gen_cmu2.py)

The rooms-view plan (walls, blocks, openings, partitions) without room
dimensions, plus the appliances, plumbing fixtures, furniture and interior
door swings (design.FIXTURES, DOOR_SWINGS) in this design's
rooms: design.FIXTURES, design.DOOR_SWINGS, design.FURNISHED_LABELS.
"""
from __future__ import annotations

import math
import os
import sys
from html import escape

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                    # noqa: E402
from cmu2_model import Model, add, fmt_fi, hvec   # noqa: E402
import gen_cmu2                                   # noqa: E402
from gen_cmu2 import (C_FULL, LETTER_H, LETTER_MARGIN, LETTER_W, S, Svg,  # noqa: E402
                     door_swing, draw_plan_body, svg_bbox, upright, wrap)

OUT = os.path.join(HERE, 'out')
C_FIX = '#2a2a2a'                 # fixture linework
SW_FIX = 0.9
C_OVER = '#555'                   # overhead / high items (dashed)
LABEL_SIZE = 16                   # room labels (px in plan space, S px/in)
FIX_TEXT = 10


# --------------------------------------------------------------------------
# partition polyline helpers
def part_by_id(pid):
    return next(p for p in design.PARTITIONS if p.id == pid)


def part_at(p, s):
    """(point on the centreline, unit direction of the leg) at s."""
    pts = p.pts
    acc = 0.0
    for i, (a, b) in enumerate(zip(pts[:-1], pts[1:])):
        L = math.dist(a, b)
        if s <= acc + L + 1e-9 or i == len(pts) - 2:
            u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
            f = s - acc
            return (a[0] + u[0] * f, a[1] + u[1] * f), u
        acc += L


def side_normal(u, side):
    """Unit normal to direction u on side 'L' / 'R'."""
    return (-u[1], u[0]) if side == 'L' else (u[1], -u[0])


def frame(m: Model, fx):
    """(origin = back-centre, front unit vector f) of a fixture."""
    a = fx['at']
    if a[0] == 'xy':
        f = hvec(fx.get('face', 90))
        return add((a[1], a[2]), f, -fx['d'] / 2), f
    if a[0] == 'run':
        g = m.geo[a[1]]
        gap = a[3] if len(a) > 3 else 0.0         # held off the finish face
        return m.pt(a[1], a[2], m.t_in + gap), g['n']
    if a[0] == 'part':
        p = part_by_id(a[1])
        c, u = part_at(p, a[2])
        nrm = side_normal(u, a[3])
        gap = a[4] if len(a) > 4 else 0.0
        return add(c, nrm, p.t / 2 + gap), nrm
    raise ValueError(a)


def sink1_drain(fx):
    """Drain centre of a 'sink1' in its own frame (across, out from the back)."""
    bl = fx.get('bowl', 18.0)
    return -fx['w'] / 2 + 1.5 + bl / 2, 3 + bl / 2


def footprints(m: Model):
    """Plan outline (4 corners) of every fixture but the shower."""
    out = []
    for fx in design.FIXTURES:
        if fx['kind'] != 'shower':
            hw = fx['w'] / 2
            out.append(Local(*frame(m, fx)).pts(rect(-hw, 0, hw, fx['d'])))
    return out


def trench_box(t):
    """Trench drain (x0, y0, x1, y1): t['w'] wide, its north edge t['off']
    south of the wall face at y = t['north'], from x = t['west'] to where the
    east partition leg's face crosses the north edge."""
    yn = t['north'] - t['off']
    pid, leg, side = t['east']
    p = part_by_id(pid)
    a, b = p.pts[leg], p.pts[leg + 1]
    L = math.dist(a, b)
    u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
    q = add(a, side_normal(u, side), p.t / 2)      # a point on the face
    x1 = q[0] + (yn - q[1]) * u[0] / u[1]
    return t['west'], yn - t['w'], x1, yn


SHOWER_FACE_RUNS = ('BD', 'BDN', 'NEC', 'NE')       # the master bath's block face, CW


def room_face(m: Model, runs=SHOWER_FACE_RUNS, n_arc=12):
    """Finish-face polyline (block + skim) along the given runs, in walk order."""
    out = []
    for lid in runs:
        g = m.geo[lid]
        if 'c' in g:                                  # arc: convex corner, R - t_in
            c, r = g['c'], g['r'] - m.t_in
            a0 = math.atan2(g['p0'][1] - c[1], g['p0'][0] - c[0])
            a1 = math.atan2(g['p1'][1] - c[1], g['p1'][0] - c[0])
            da = (a1 - a0 + math.pi) % (2 * math.pi) - math.pi
            out += [(c[0] + r * math.cos(a0 + da * i / n_arc),
                     c[1] + r * math.sin(a0 + da * i / n_arc)) for i in range(n_arc + 1)]
        else:
            out += [m.pt(lid, 0.0, m.t_in), m.pt(lid, g['L'], m.t_in)]
    return out


def _leg(fx):
    pid, leg = fx['edge_square_to']
    p = part_by_id(pid)
    a, b = p.pts[leg], p.pts[leg + 1]
    L = math.dist(a, b)
    return p, leg, ((b[0] - a[0]) / L, (b[1] - a[1]) / L)


def shower_edge(m: Model, fx):
    """Curbless shower edge: from fx['edge_from'] (the barn door's N jamb on
    the bath face of P-MB-N leg 2) across the bath to the block finish face.
    Square to the leg, then turned clockwise about the jamb by fx['edge_rot']
    of the way to plan E-W (Dec 20: 1/2, splitting the difference).  Returns
    ([wall end, jamb end], face index of the hit, fall: the unit vector
    square to the edge pointing into the shower, the floor's fall direction)."""
    _p, _leg_i, u = _leg(fx)
    a0 = math.atan2(-u[0], u[1])                      # square to the leg, into the bath
    a = a0 + fx.get('edge_rot', 0.0) * ((math.pi - a0 + math.pi) % (2 * math.pi) - math.pi)
    nb = (math.cos(a), math.sin(a))
    e = fx['edge_from']
    face = room_face(m)
    best = None
    for i, (q0, q1) in enumerate(zip(face, face[1:])):
        dx, dy = q1[0] - q0[0], q1[1] - q0[1]
        den = nb[0] * dy - nb[1] * dx
        if abs(den) < 1e-12:
            continue
        wx, wy = q0[0] - e[0], q0[1] - e[1]
        t = (wx * dy - wy * dx) / den
        k = (wx * nb[1] - wy * nb[0]) / den
        if t > 0 and -1e-9 <= k <= 1 + 1e-9 and (best is None or t < best[0]):
            best = (t, i)
    t, i = best
    fall = (nb[1], -nb[0])                            # right of the W-going edge: N side
    return [add(e, nb, t), e], i, fall


def shower_ring(m: Model, fx, y_top):
    """Shower area outline: the edge, the block face back to y_top (the bath
    N wall face) and the leg 2 face from y_top down to the jamb."""
    (w, e), i, _fall = shower_edge(m, fx)
    face = room_face(m)
    path = [w] + [q for q in face[i + 1:] if q[1] < y_top]
    path.append((path[-1][0], y_top))
    p, leg, u = _leg(fx)
    q = add(p.pts[leg], (u[1], -u[0]), p.t / 2)
    path.append((q[0] + (y_top - q[1]) * u[0] / u[1], y_top))
    return path + [e]


class Local:
    """Local fixture coordinates: x across (-w/2..w/2), y depth from the
    back (0..d) toward the front."""

    def __init__(self, o, f):
        self.o, self.f = o, f
        self.a = (-f[1], f[0])           # across: f rotated +90

    def __call__(self, x, y):
        return (self.o[0] + self.a[0] * x + self.f[0] * y,
                self.o[1] + self.a[1] * x + self.f[1] * y)

    def pts(self, seq):
        return [self(x, y) for x, y in seq]


def curve(pts, closed=False, n=4):
    """A smooth line through the points (Catmull-Rom), n steps from each to the next; points of any dimension."""
    k, out = len(pts), []
    at = (lambda i: pts[i % k]) if closed else (lambda i: pts[max(0, min(k - 1, i))])
    for i in range(k if closed else k - 1):
        a, b, c, d = (at(i + j) for j in (-1, 0, 1, 2))
        for j in range(n):
            t = j / n
            out.append(tuple(0.5 * (2 * q + (r - p) * t + (2 * p - 5 * q + 4 * r - s) * t ** 2 + (3 * q - p - 3 * r + s) * t ** 3)
                             for p, q, r, s in zip(a, b, c, d)))
    return out if closed else out + [tuple(pts[-1])]


def chair_pad():
    """Outline of the kitchen chair's cushion, in the chair's frame."""
    h = design.KIT_CHAIR['pad']
    return curve(h + [(-x, y) for x, y in h[-2:0:-1]], closed=True, n=3)


def chair_crest(x):
    """y of the front of the chair's crest rail, at its bottom, x from the middle: bowed back between its ends."""
    long, thick, bow = design.KIT_CHAIR['crest']
    return thick + 1.4 - bow * (1 - (2 * x / long) ** 2)


def chair_plan():
    """The kitchen chair from above, in its own frame: closed outlines, the lowest first."""
    q = design.KIT_CHAIR
    out, r = [chair_pad()], q['arm_w'] / 2
    line = curve(q['arm'])
    a, b = [], []
    for i, p in enumerate(line):
        u, v = line[max(i - 1, 0)], line[min(i + 1, len(line) - 1)]
        k = math.dist(u, v)
        nx, ny = (u[1] - v[1]) / k * r, (v[0] - u[0]) / k * r
        a.append((p[0] + nx, p[1] + ny))
        b.append((p[0] - nx, p[1] - ny))
    c, s = line[0], math.atan2(b[0][1] - line[0][1], b[0][0] - line[0][0])
    turn = 1 if math.sin(s + math.pi / 2) > 0 else -1                    # round the front end, forward
    nose = [(c[0] + r * math.cos(s + turn * math.pi * i / 6), c[1] + r * math.sin(s + turn * math.pi * i / 6)) for i in range(1, 6)]
    arm = b[::-1] + nose + a
    out += [arm, [(-x, y) for x, y in arm]]
    long, thick, _bow = q['crest']
    xs = [long * (i / 10 - 0.5) for i in range(11)]
    return out + [[(x, chair_crest(x) - 0.5) for x in xs] + [(x, chair_crest(x) - 0.5 - thick) for x in xs[::-1]]]


def rect(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


def rrect(x0, y0, x1, y1, r, n=4):
    r = min(r, (x1 - x0) / 2, (y1 - y0) / 2)
    out = []
    for cx, cy, a0 in ((x1 - r, y0 + r, -90), (x1 - r, y1 - r, 0),
                       (x0 + r, y1 - r, 90), (x0 + r, y0 + r, 180)):
        for i in range(n + 1):
            a = math.radians(a0 + 90 * i / n)
            out.append((cx + r * math.cos(a), cy + r * math.sin(a)))
    return out


def ellipse(cx, cy, rx, ry, n=28):
    return [(cx + rx * math.cos(2 * math.pi * i / n),
             cy + ry * math.sin(2 * math.pi * i / n)) for i in range(n)]


def closed(v: Svg, pts, fill='#fff', stroke=C_FIX, sw=SW_FIX, extra=''):
    """Filled polygon outlined by a CLOSED polyline: PyMuPDF drops a
    polygon's closing side."""
    if fill != 'none':
        v.poly(pts, fill=fill, stroke='none', sw=0)
    v.pline(list(pts) + [pts[0]], stroke=stroke, sw=sw,
            extra=('stroke-linejoin="round" ' + extra).strip())


# --------------------------------------------------------------------------
def draw_fixture(v: Svg, m: Model, fx):
    k = fx['kind']
    if k == 'shower':
        v.pline(shower_edge(m, fx)[0], stroke=C_FIX, sw=1.1)
        x0, y0, x1, y1 = trench_box(fx['trench'])
        closed(v, rect(x0, y0, x1, y1), sw=0.7)
        n = max(int((x1 - x0) / 1.5), 2)              # grate slots
        for i in range(1, n):
            x = x0 + (x1 - x0) * i / n
            v.pline([(x, y0 + 0.6), (x, y1 - 0.6)], stroke=C_FIX, sw=0.3)
        v.text(fx.get('label_at', ((x0 + x1) / 2, y0 - 10)), fx.get('label', ''),
               size=FIX_TEXT, fill='#444')
        if fx.get('head'):                            # overhead: dashed, a square
            hx, hy, a = fx['head']
            closed(v, rect(hx - a / 2, hy - a / 2, hx + a / 2, hy + a / 2), sw=0.7, extra='stroke-dasharray="3 1.5"')
        return
    o, f = frame(m, fx)
    L = Local(o, f)
    w, d = fx['w'], fx['d']
    hw = w / 2
    if fx.get('url'):                    # titleblock.svg_links: a PDF link here
        q = [(v.X(x), v.Y(y)) for x, y in L.pts(rect(-hw, 0, hw, d))]
        v.add('<g class="fixlink" data-url="{}" data-box="{:.2f},{:.2f},{:.2f},{:.2f}"></g>'.format(
            fx['url'], min(p[0] for p in q), min(p[1] for p in q),
            max(p[0] for p in q), max(p[1] for p in q)))

    def P(seq, fill='#fff', sw=SW_FIX, stroke=C_FIX, extra=''):
        closed(v, L.pts(seq), fill=fill, stroke=stroke, sw=sw, extra=extra)

    def Ln(seq, sw=0.6, stroke=C_FIX, extra=''):
        v.pline(L.pts(seq), stroke=stroke, sw=sw, extra=extra)

    def circle(x, y, r, sw=0.6, stroke=C_FIX, fill='none', extra=''):
        c = L(x, y)
        v.add(f'<circle cx="{v.X(c[0]):.2f}" cy="{v.Y(c[1]):.2f}" '
              f'r="{r * S:.2f}" fill="{fill}" stroke="{stroke}" '
              f'stroke-width="{sw}" {extra}/>')

    def label(s, y=None):
        if s:
            v.text(L(0, d / 2 if y is None else y), s, size=FIX_TEXT,
                   fill='#333', dy=FIX_TEXT * 0.35)

    if k == 'clearance':
        P(rect(-hw, 0, hw, d), fill='#ececec', stroke='#9a9a9a', sw=0.4)
        step = 2.5                                   # 45 deg hatch, clipped
        c = -d
        while c < w:
            # line x' - y' = c in rect coords (x' = x + hw, 0..w; y' 0..d)
            p0 = (max(c, 0.0), max(c, 0.0) - c)
            p1 = (min(c + d, w), min(c + d, w) - c)
            if p1[0] > p0[0]:
                Ln([(p0[0] - hw, p0[1]), (p1[0] - hw, p1[1])], sw=0.3,
                   stroke='#a8a8a8')
            c += step
        if fx.get('label'):
            v.text(L(fx.get('label_x', 0), fx.get('label_y', d / 2)), fx['label'], size=FIX_TEXT * 0.8, fill='#555',
                   dy=FIX_TEXT * 0.3, halo=True,
                   rot=upright(math.degrees(math.atan2(L.a[1], L.a[0]))))
    elif k in ('counter', 'cab', 'island'):
        P(rect(-hw, 0, hw, d), sw=0.8)
    elif k == 'worktable':            # freestanding stainless table: legs dashed
        P(rect(-hw, 0, hw, d), sw=0.8)
        Ln([(-hw, fx['splash'][1]), (hw, fx['splash'][1])], sw=0.4)     # backsplash
        lx, ly = fx['legs']
        for x in (-hw + lx, hw - lx):
            for y in (ly, d - ly):
                circle(x, y, fx['leg'] / 2, sw=0.5)
        label(fx.get('label'), y=d / 2 + 3)          # clear of the receptacle
    elif k == 'shelving':             # open wire shelves: posts, wires, label between the receptacles
        P(rect(-hw, 0, hw, d), sw=0.8)
        for y in (1.5, d - 1.5):
            Ln([(-hw, y), (hw, y)], sw=0.3)
        r = fx['post'] / 2
        for x in (-hw + r, hw - r):
            for y in (r, d - r):
                circle(x, y, r, sw=0.6)
        v.text(fx.get('label_at', L(fx['label_x'], 12.5)), fx['label'], size=FIX_TEXT * 0.9, fill='#333',
               dy=FIX_TEXT * 0.32)
    elif k == 'ref':                  # case, door, handle; the door's swing dashed
        y0, y1, s_ = fx['gap'], fx['gap'] + fx['case_d'], -1 if fx['hinge'] == 'left' else 1
        P(rect(-hw, y0, hw, y1))
        P(rect(-hw, y1, hw, d))
        xa, xb = sorted((-s_ * (hw - 1), -s_ * (hw - 2.2)))
        P(rect(xa, d, xb, d + fx['handle']), sw=0.5)
        r = fx['gap'] + fx['open_d'] - y1
        a1 = math.degrees(math.asin((d - y1) / r))
        at = lambda q, t: (s_ * hw - s_ * q * math.sin(math.radians(t)), y1 + q * math.cos(math.radians(t)))
        t0 = 90 - fx['swing']                         # past 90 deg: over the hinge gap
        Ln([at(d - y1, t0)] + [at(r, t0 + (90 - a1 - t0) * i / 16) for i in range(17)], sw=0.5, extra='stroke-dasharray="3 3"')
        label(fx.get('label'), y=(y0 + y1) / 2)
    elif k == 'dw':                   # under the counter: dashed
        P(rect(-hw, fx['gap'], hw, d), fill='none', sw=0.6, extra='stroke-dasharray="4 2"')
        label(fx.get('label'))
    elif k == 'range':
        P(rect(-hw, 0, hw, d))
        P(rect(-hw + 2, d, hw - 2, d + fx['handle']), sw=0.5)      # oven door handle
        for x, y, dia in fx['elements']:
            circle(x - hw, y, dia / 2)
    elif k == 'sink1':                # fabricated 1-bowl sink, drainboard on the right
        bl, ex = fx.get('bowl', 18.0), 1.5               # bowl L-R; end / back rims
        P(rect(-hw, 0, hw, d), sw=0.6)
        Ln([(-hw, 1.5), (hw, 1.5)], sw=0.4)              # backsplash
        x0 = -hw + ex
        P(rrect(x0, 3, x0 + bl, 3 + bl, 1.5), sw=0.6)    # 18 x 18 bowl
        circle(*sink1_drain(fx), 1.3)                    # 1-1/2" basket drain
        for dx in (-4, 4):                               # 8" faucet centres
            circle(x0 + bl / 2 + dx, 2.3, 0.6, sw=0.4)
        for i in range(1, 6):                            # drainboard ribs
            y = 3 + (d - 6) * i / 6
            Ln([(x0 + bl + 2.5, y), (hw - ex - 1, y)], sw=0.3)
        Ln([(x0 + bl + 1, 3), (x0 + bl + 1, d - 3)], sw=0.4)
    elif k == 'sink2':
        P(rect(-hw, 2, hw, d - 1), sw=0.6)
        bw = (w - 6) / 2
        for x0 in (-hw + 2, 1):
            P(rrect(x0, 5, x0 + bw, d - 3, 2), sw=0.6)
            circle(x0 + bw / 2, d / 2 + 1, 1.2)
        circle(0, 3.2, 1.0)
    elif k in ('washer', 'dryer'):
        P(rect(-hw, 0, hw, d))
        Ln([(-hw, 4), (hw, 4)])
        if k == 'washer':
            circle(0, (d + 4) / 2, min(w, d - 4) * 0.33)
        else:                         # its 4" duct, straight from the port to the wall
            x, gap = design.DRYER_PORT['north'], fx['at'][3]
            P(rect(-w * 0.3, 8, w * 0.3, d - 4), sw=0.5)
            P(rect(x - 2, -gap, x + 2, 0), sw=0.5)
        label(fx.get('label'), y=(d + 4) / 2)
    elif k == 'lav' and fx.get('style') == 'pedestal':
        bx, by, bw, bd = fx['bowl']
        px, pw, p0, p1 = fx['ped']
        P(pedestal_rim(fx))
        P(rrect(px - hw - pw / 2, p0, px - hw + pw / 2, p1, 1.2), fill='none', sw=0.4,
          extra='stroke-dasharray="2 1.5"')                      # pedestal below
        P(ellipse(bx - hw, by, bw / 2, bd / 2), fill='none', sw=0.6)
        for x, y, dia in (fx['faucet'], fx['drain']):
            circle(x - hw, y, dia / 2, sw=0.5)
    elif k == 'lav' and fx.get('style') == 'offset':
        bx, by, dia = fx['bowl']
        P(offset_rim(fx))
        circle(bx - hw, by, dia / 2, sw=0.6)
        for x, y, dd in (fx['faucet'], fx['drain']):
            circle(x - hw, y, dd / 2, sw=0.5)
    elif k == 'lav':
        P(rrect(-hw, 0, hw, d, 4))
        P(ellipse(0, d * 0.55, hw * 0.7, d * 0.32), sw=0.6)
        circle(0, 2.2, 0.9)
    elif k == 'toilet':
        td, bw = fx['tank_d'], fx['bowl_w']
        P(rect(-bw * 0.4, td - 0.5, bw * 0.4, td + 5), sw=0.6)       # deck
        P(toilet_seat(fx), sw=0.8)
        P(toilet_seat(fx, 2.6), fill='none', sw=0.5)
        P(rrect(-hw, 0, hw, td, 1.2))                               # tank
        Ln([(-hw + 1.6, td + 0.7), (-hw + 4.8, td + 0.7)], sw=1.0)  # trip lever, left front
    elif k == 'bed':
        mw, ml = fx.get('mattress', (w - 2, d - 2))
        if fx.get('sleigh'):
            # frame overall; scrolled headboard at the wall, footboard at the
            # foot, side rails; mattress centred between the boards
            hb = ft = (d - ml) / 2
            P(rrect(-hw, 0, hw, d, 2))
            P(rrect(-hw, 0, hw, hb, 2), sw=0.8)                 # headboard
            P(rrect(-hw, d - ft, hw, d, 2), sw=0.8)             # footboard
            Ln([(-hw + 1.5, hb * 0.45), (hw - 1.5, hb * 0.45)], sw=0.4)
            Ln([(-hw + 1.5, d - ft * 0.45), (hw - 1.5, d - ft * 0.45)], sw=0.4)
            y0 = hb
        else:
            P(rect(-hw, 0, hw, d))
            y0 = (d - ml) / 2
        P(rect(-mw / 2, y0, mw / 2, y0 + ml), sw=0.7)           # mattress
        pw = (mw - 8) / 2
        for x0 in (-mw / 2 + 3, 1):
            P(rrect(x0, y0 + 3, x0 + pw, y0 + 15, 3), sw=0.6)  # pillows
        Ln([(-mw / 2, y0 + 26), (mw / 2, y0 + 26)])             # sheet fold
        Ln([(mw / 8, y0 + ml), (mw / 2, y0 + ml * 0.62)])       # turned-back corner
        label(fx.get('label'), y=y0 + ml * 0.55)
    elif k == 'daybed':
        mw, ml = fx.get('mattress', (d - 3, w - 3))  # mattress (width, length)
        bk, fr = fx.get('back', 1.5), fx.get('front', 1.5)
        arm = (w - ml) / 2
        P(rrect(-hw, 0, hw, d, 1.5))                 # frame overall
        P(rect(-hw, 0, hw, bk), sw=0.6)              # back rail
        P(rect(-hw, 0, -hw + arm, d), sw=0.6)        # arms
        P(rect(hw - arm, 0, hw, d), sw=0.6)
        y0, y1 = bk, d - fr                          # mattress
        P(rect(-ml / 2, y0, ml / 2, y1), sw=0.7)
        sg = fx.get('pillow', 1)                     # pillow end: +x or -x
        x0, x1 = ((ml / 2 - 17, ml / 2 - 2) if sg > 0
                  else (-ml / 2 + 2, -ml / 2 + 17))
        P(rrect(x0, y0 + 3, x1, y1 - 3, 3), sw=0.6)
        Ln([(-sg * ml * 0.3, y1), (-sg * ml * 0.45, y0)])   # turned-back sheet
        if fx.get('label'):
            v.text(L(sg * 3, (y0 + y1) / 2), fx['label'],
                   size=FIX_TEXT * 0.85, fill='#333', dy=FIX_TEXT * 0.3,
                   rot=upright(math.degrees(math.atan2(L.a[1], L.a[0]))))
    elif k == 'sofa':
        sw_, sd = fx.get('seat', (w - 10, d - 7))
        arm, bk = (w - sw_) / 2, d - sd
        P(rrect(-hw, 0, hw, d, 2))                  # overall
        P(rect(-hw, 0, -hw + arm, d), sw=0.6)       # arms
        P(rect(hw - arm, 0, hw, d), sw=0.6)
        P(rect(-hw + arm, 0, hw - arm, bk), sw=0.6)  # back
        n = fx.get('seats', 2)
        for i in range(1, n):                       # seat cushions
            x = -sw_ / 2 + sw_ * i / n
            Ln([(x, bk), (x, d)])
        if fx.get('label'):
            v.text(L(0, bk / 2), fx['label'], size=FIX_TEXT * 0.85,   # on the back
                   fill='#333', dy=FIX_TEXT * 0.3,
                   rot=upright(math.degrees(math.atan2(L.a[1], L.a[0]))))
    elif k == 'armchair':
        sw_, sd = fx.get('seat', (w - 8, d - 6))
        P(rrect(-hw, 0, hw, d, 5))                   # overall
        P(rrect(-sw_ / 2, d - sd, sw_ / 2, d, 3), sw=0.6)   # seat
        Ln([(-hw + 2, (d - sd) * 0.45), (hw - 2, (d - sd) * 0.45)], sw=0.4)
    elif k == 'ottoman':
        P(rrect(-hw, 0, hw, d, 2), sw=0.8)
    elif k == 'table':
        circle(0, d / 2, w / 2, sw=0.8, fill='#fff')
    elif k == 'chair':
        for q in chair_plan():
            P(q, sw=0.6)
    elif k == 'stool':
        circle(0, d / 2, w / 2 - 1, sw=0.8, fill='#fff')
    elif k == 'deskchair':
        P(rrect(-hw * 0.7, 5, hw * 0.7, d - 1, 4), sw=0.8)
        P(rrect(-hw * 0.8, 0, hw * 0.8, 5, 2.5), sw=0.8)
    elif k == 'desk':
        P(rect(-hw, 0, hw, d), sw=0.8)
    elif k == 'wh':
        circle(0, d / 2, w / 2, sw=0.9, fill='#fff')
        label(fx.get('label'))       # (the WH room label names it)
    elif k == 'arclamp':
        c, t = L(0, d / 2), fx['to']
        v.pline([c, t], stroke=C_FIX, sw=0.8)
        circle(0, d / 2, w / 2, sw=0.9, fill='#fff')
        tl = ((t[0] - L.o[0]) * L.a[0] + (t[1] - L.o[1]) * L.a[1],
              (t[0] - L.o[0]) * L.f[0] + (t[1] - L.o[1]) * L.f[1])
        circle(tl[0], tl[1], 4.2, sw=0.6, fill='#fff')
    elif k == 'pendant':
        circle(0, d / 2, w / 2, sw=0.9, stroke=C_OVER,
               extra='stroke-dasharray="2 1.5"')
    elif k == 'fan':
        r = w / 2
        circle(0, d / 2, r, sw=0.6, stroke=C_OVER, extra='stroke-dasharray="4 3"')
        for i in range(5):
            a = math.radians(90 + 72 * i)
            ux, uy = math.cos(a), math.sin(a)
            px_, py_ = -uy, ux
            blade = [(ux * rr + px_ * ww, d / 2 + uy * rr + py_ * ww)
                     for rr, ww in ((3, -1.2), (r * 0.55, -3), (r - 2, -1.6),
                                    (r - 2, 1.6), (r * 0.55, 3), (3, 1.2))]
            P(blade, sw=0.5, stroke=C_OVER, fill='none')
        circle(0, d / 2, 3, sw=0.6, stroke=C_OVER)
    elif k == 'ms':
        P(rect(-hw, 0, hw, d), sw=0.8)
        P(rect(-hw + 2, 2.5, hw - 2, d - 2), fill='#333', sw=0.3)
        n = 9
        for i in range(1, n):
            x = -hw + 2 + (w - 4) * i / n
            Ln([(x, 2.5), (x, d - 2)], sw=0.4, stroke='#fff')
    else:
        raise ValueError(f'unknown fixture kind {k!r}')


def draw_door(v: Svg, ds):
    """An interior door in a partition opening (design.DOOR_SWINGS).  One marked later is left
    out (X-8 draws it)."""
    if ds.get('later'):
        return
    p = part_by_id(ds['part'])
    d0, d1 = sorted(p.doors)[ds['door']]
    side = ds['side']
    if ds.get('kind') == 'barn':
        f = barn_door()
        c0, u = part_at(p, d0)
        nrm = side_normal(u, side)
        q = lambda t, n: add(add(c0, u, t - design.MB_DOOR[0]), nrm, p.t / 2 + n)
        box = lambda t, n: [q(t[0], n[0]), q(t[1], n[0]), q(t[1], n[1]), q(t[0], n[1])]
        closed(v, box(f['open'], f['n_slab']), sw=0.9)
        # overhead, dashed: the track, and the edge of the board it is on
        v.pline([q(t, sum(f['n_track']) / 2) for t in f['track']],
                stroke=C_OVER, sw=1.1, extra='stroke-dasharray="5 2"')
        v.pline([q(f['board'][0], 0), q(f['board'][0], design.BARN['board'][0]),
                 q(f['board'][1], design.BARN['board'][0]), q(f['board'][1], 0)],
                stroke=C_OVER, sw=0.4, extra='stroke-dasharray="2 1.5"')
        return
    for h, tip, arc in part_door_swing(ds, 0, 90):
        v.pline([h, tip], stroke=C_FIX, sw=1.0)
        v.pline(arc, stroke=C_FIX, sw=0.5, extra='stroke-dasharray="3 3"')


def barn_door():
    """The barn door (design.BARN): the spans of its finished opening, slab (open, closed),
    track, board, lags and floor guide in t along the bath / bedroom leg from MB_CORNER; z AFF;
    n = depth off the wall's plywood face on the bedroom side."""
    b, (r0, r1) = design.BARN, design.MB_DOOR
    w, h, th = b['slab']
    fin = (r0 + b['jamb'], r1 - b['jamb'])
    assert abs(fin[1] - fin[0] - b['opening'][0]) < 1e-6 and abs(w - b['opening'][0] - 2 * b['lap']) < 1e-6
    tr = b['track']
    t1 = tr['t0'] + tr['L']
    h0 = tr['t0'] + (tr['L'] - (tr['n'] - 1) * tr['cc']) / 2
    zt = b['gap'] + h + tr['up']
    n0 = b['board'][0] + tr['spacer']
    return dict(fin=fin, open=(r0 - w, r0), closed=(fin[0] - b['lap'], fin[1] + b['lap']),
                track=(tr['t0'], t1), board=(tr['t0'], t1), lags=[h0 + i * tr['cc'] for i in range(tr['n'])],
                guide=(fin[0] - b['guide'], fin[0]), z_slab=(b['gap'], b['gap'] + h), z_track=zt,
                n_slab=(b['off'], b['off'] + th), n_track=(n0, n0 + tr['t']))


def part_door_swing(ds, a0, a1, n=13):
    """[(hinge, leaf tip open 90 deg, arc points a0..a1 deg)] per leaf of a
    hinged interior door (design.DOOR_SWINGS entry)."""
    p = part_by_id(ds['part'])
    d0, d1 = sorted(p.doors)[ds['door']]
    hinges = [(d0, 1, d1 - d0 - 1)] if ds['hinge'] == 0 else \
        [(d1, -1, d1 - d0 - 1)] if ds['hinge'] == 1 else \
        [(d0, 1, (d1 - d0 - 1) / 2), (d1, -1, (d1 - d0 - 1) / 2)]
    out = []
    for s, toward, leaf in hinges:
        c, u = part_at(p, s)
        nrm = side_normal(u, ds['side'])
        h = add(c, nrm, p.t / 2)
        arc = []
        for i in range(n):
            a = math.radians(a0 + (a1 - a0) * i / max(n - 1, 1))
            arc.append(add(add(h, u, toward * leaf * math.cos(a)), nrm,
                           leaf * math.sin(a)))
        out.append((h, add(h, nrm, leaf), arc))
    return out


# X-1 sightlines: (window, rough-opening edge, inches in from it, fill)
SIGHT_WINDOW, SIGHT_DOOR = 'W3-MB', ('P-MB-N', 0)
SIGHTLINES = (('S', 1.0, '#1f5fd0'), ('N', 1.0, '#d02020'))
SIGHT_OPACITY = 0.25


def sight_obstacles(m: Model):
    """What stops a view from the master bath window: the interior faces with
    the window's own jambs, and the partitions, with the bath door
    opening clear (its edges limit the view) and every other door closed."""
    pid, k = SIGHT_DOOR
    j0, j1 = m.ro_s[SIGHT_WINDOW]
    run = next(o.run for o in m.openings if o.id == SIGHT_WINDOW)
    q = lambda s, n: m.pt(run, s, n)
    pw, u, n = q(j0, m.t_in), m.geo[run]['u'], m.geo[run]['n']
    segs = [(q(j, 0.0), q(j, m.t_in)) for j in (j0, j1)]
    for a, b in gen_cmu2.room_obstacles(m):
        s = [(e[0] - pw[0]) * u[0] + (e[1] - pw[1]) * u[1] for e in (a, b)]
        off = [abs((e[0] - pw[0]) * n[0] + (e[1] - pw[1]) * n[1]) for e in (a, b)]
        if max(off) < 1e-6 and min(s) < 0 and max(s) > j1 - j0:
            a, b = (a, b) if s[0] < s[1] else (b, a)       # cut the opening out
            segs += [(a, q(j0, m.t_in)), (q(j1, m.t_in), b)]
        else:
            segs.append((a, b))
    p = part_by_id(pid)                 # this partition again, door open
    hole = sorted(p.doors)[k]
    c, w = part_at(p, sum(hole) / 2)
    nl = side_normal(w, 'L')
    half = (hole[1] - hole[0]) / 2
    out = []
    for a, b in segs:
        off = [(e[0] - c[0]) * nl[0] + (e[1] - c[1]) * nl[1] for e in (a, b)]
        s = [(e[0] - c[0]) * w[0] + (e[1] - c[1]) * w[1] for e in (a, b)]
        if abs(off[0] - off[1]) < 1e-6 and abs(abs(off[0]) - p.t / 2) < 1e-6 \
                and min(s) < -half and max(s) > half:
            a, b = (a, b) if s[0] < s[1] else (b, a)
            at = lambda x: add(add(c, w, x), nl, off[0])
            out += [(a, at(-half)), (at(half), b)]
        else:
            out.append((a, b))
    for x in (-half, half):             # door jambs
        out.append((add(add(c, w, x), nl, p.t / 2), add(add(c, w, x), nl, -p.t / 2)))
    return out


def sight_wedge(m: Model, edge, inset):
    """View from the window glass (mid wall), inset inside the rough
    opening's S or N edge, limited by the window opening's own edges or the
    bath door's, whichever cuts it first, through the master bath door to the first wall: the polygon, its
    point first."""
    run = next(o.run for o in m.openings if o.id == SIGHT_WINDOW)
    j0, j1 = m.ro_s[SIGHT_WINDOW]                 # BD runs S to N
    o = m.pt(run, j0 + inset if edge == 'S' else j1 - inset, m.t / 2)
    p = part_by_id(SIGHT_DOOR[0])
    c, w = part_at(p, sum(sorted(p.doors)[SIGHT_DOOR[1]]) / 2)
    nl = side_normal(w, 'L')
    depth = lambda q: (q[0] - c[0]) * nl[0] + (q[1] - c[1]) * nl[1]
    segs = sight_obstacles(m)
    a0 = math.atan2(c[1] - o[1], c[0] - o[0])
    rays = set()
    for e in {e for s in segs for e in s}:
        a = math.atan2(e[1] - o[1], e[0] - o[0]) - a0
        a = (a + math.pi) % (2 * math.pi) - math.pi
        rays |= {a - 1e-6, a + 1e-6}
    pts = []
    for a in sorted(rays):
        u = (math.cos(a0 + a), math.sin(a0 + a))
        hit = gen_cmu2.ray_hit(o, u, segs)
        if abs(a) < math.pi / 2 and hit and depth(add(o, u, hit)) > p.t / 2 + 3:
            pts.append(add(o, u, hit))            # through the door, in the bedroom
    return [o] + pts


def draw_sightlines(v: Svg, m: Model):
    for edge, inset, col in SIGHTLINES:
        d = 'M' + ' L'.join(v.P(q) for q in sight_wedge(m, edge, inset)) + ' Z'
        v.add(f'<path d="{d}" fill="{col}" stroke="none" opacity="{SIGHT_OPACITY:g}"/>')


def fixture_order(fx):
    # flat items first, appliances on the counter, overhead last
    return {'counter': 0, 'island': 0, 'cab': 0, 'clearance': -1}.get(fx['kind'],
           {'table': 2, 'pendant': 3, 'fan': 3, 'ms': 4}.get(fx['kind'], 1))


def draw_furnished_body(v: Svg, m: Model, plain: bool = False):
    """plain (A-104): no wall names / block counts, arc labels, lintel tags
    or door text; every block and CIP piece in the full-block colour."""
    if plain:
        draw_plan_body(v, m, 1, clean=True, rooms=False, op_labels=False,
                       lintel_tags=False, run_labels=False, arc_labels=False,
                       one_fill=C_FULL)
    else:
        draw_plan_body(v, m, 1, clean=True, rooms=False)
    deco = v.out[v.deco_from:]
    v.out = v.out[:v.deco_from]
    for fx in sorted(design.FIXTURES, key=fixture_order):
        draw_fixture(v, m, fx)
    for ds in design.DOOR_SWINGS:
        draw_door(v, ds)
    if plain:      # A-104: wide-open swing past 90 deg, finer dashes
        for key, extra in getattr(design, 'WIDE_SWINGS', {}).items():
            if isinstance(key, tuple):          # (partition, door index)
                ds = next(x for x in design.DOOR_SWINGS
                          if (x['part'], x['door']) == key)
                arcs = [a for *_h, a in part_door_swing(ds, 90, 90 + extra, 7)]
                col = C_FIX
            else:                               # exterior door Opening id
                o = next(x for x in m.openings if x.id == key)
                arcs, col = [door_swing(m, o, 90, 90 + extra, 7)[1]], '#000'
            for arc in arcs:
                v.pline(arc, stroke=col, sw=0.5, extra='stroke-dasharray="1.5 2"')
    labels = getattr(design, 'FURNISHED_LABELS', {})
    for r in design.ROOMS:
        lb = labels.get(r.name, (r.x, r.y))
        x, y = lb[:2]
        rot = upright(lb[2] if len(lb) > 2 else (r.axis if r.rot else 0.0))
        v.text((x, y), r.name, size=LABEL_SIZE, fill='#777', weight='bold',
               rot=rot, dy=LABEL_SIZE * 0.35)
    v.deco_from = len(v.out)
    v.out += deco


# --------------------------------------------------------------------------
def doors_list(m: Model):
    out = []
    for o in m.openings:
        if o.kind == 'door':
            out.append(f'{o.id}: {fmt_fi(o.leaf or o.ro)} {o.hand} {o.swing}swing'
                       f' ({o.label})')
    names = {'P-KIT-S': ['laundry', 'half bath'], 'P-OFF-N': ['office'],
             'P-LV-BR': ['bedroom'], 'P-CLO': ['closet', 'closet'],
             'P-MB-N': ['master bath']}
    for ds in design.DOOR_SWINGS:
        p = part_by_id(ds['part'])
        d0, d1 = sorted(p.doors)[ds['door']]
        nm = names.get(p.id, [p.id] * 9)[ds['door']]
        if ds.get('kind') == 'barn':
            out.append(f'{nm}: {fmt_fi(design.BARN["slab"][0])} barn door, slides on '
                       'the bedroom side')
        elif ds.get('later'):
            out.append(f'{nm}: two framed openings, no doors now')
        elif ds['hinge'] == 'pair':
            out.append(f'{nm}: pair, {fmt_fi((d1 - d0 - 1) / 2)} leaves')
        else:
            out.append(f'{nm}: {fmt_fi(d1 - d0 - 1)} swing')
    merged = []                       # identical entries -> "2 x ..."
    for s in out:
        if s not in merged:
            merged.append(s)
    return [s.replace(': pair,', ': 2 pairs,') if out.count(s) > 1 else s
            for s in merged]


KEY_LINES = ('REF refrigerator (dashed: its door swing)', 'ICE: 24" ice maker under the 30" x 28" counter',
             'W / D washer / dryer on pedestals, large units drawn', 'WH water heater',
             'hatched bar: wall mini-split head (high on the wall)',
             'grey hatch: electrical panel working clearance, 30" W x 36" D',
             'dashed: overhead (lintels, roof edge, shower head)',
             'dashed arc: door swing')
SINK_LINK = 'open the product page'
TOILET_LINK = 'open the toilet page'
HB_SINK_LINK = 'open the sink page'
REF_LINK = 'open the refrigerator page'
RANGE_LINK = 'open the range page'
SST_LINK = '24 x 24 page'
SST60_LINK = '60 x 24 page'
SHELF_LINK = '18 x 60 page'
KSINK_LINK = 'open the kitchen sink page'
WASHER_LINK = 'washer page'
DRYER_LINK = 'dryer page'
FIXTURE_LINES = ('Kitchen: '
                 f'{fmt_fi((design.N_IN - design.INT_SKIM) - (design.KIT_Y + design.T6 / 2))} '
                 'N-S, finish to finish; 36" round table and 4 chairs; sink on '
                 'the W3 window.',
                 'Master bath: curbless shower N end, pedestal sink on the BD '
                 'pier, toilet on S2, barn door.',
                 f'MB sink, Miuara: {SINK_LINK}. '
                 f'Half bath sink, Swiss Madison SM-WS325: {HB_SINK_LINK}. '
                 f'Toilets, Glacier Bay N2428E-17: {TOILET_LINK}. '
                 f'LG LRDCS2603S, hinged left: {REF_LINK}. '
                 f'IKEA \u00d6RMINGE 24" induction: {RANGE_LINK}. '
                 f'Advance Tabco FS-1-1818-24R: {KSINK_LINK}. '
                 f'Regency tables: {SST_LINK}, {SST60_LINK}. '
                 f'Shelves: {SHELF_LINK}. '
                 'Water heater: owner-supplied (M-103). '
                 f'LG {WASHER_LINK}, {DRYER_LINK} (models may vary). '
                 'Drawn ones link too.',
                 'Bed head on the living wall, clear of the door swing.')


def offset_rim(fx, n=24):
    """Offset-bowl sink outline (local x, y): the straight part, shelf_d deep,
    with the round bowl's rim standing proud of its front."""
    hw, sd = fx['w'] / 2, fx['shelf_d']
    bx, by, _dia = fx['bowl']
    bx, ro = bx - hw, fx['d'] - by
    a0 = math.asin((sd - by) / ro)
    arc = [a0 + (math.pi - 2 * a0) * i / n for i in range(n + 1)]
    return [(-hw, 0), (hw, 0), (hw, sd),
            *[(bx + ro * math.cos(a), by + ro * math.sin(a)) for a in arc], (-hw, sd)]


def toilet_seat(fx, inset=0.0, n=16):
    """Elongated seat outline (local x, y): a long half ellipse to the front,
    a squarer back, `inset` in from the edge."""
    a = fx['bowl_w'] / 2 - inset
    y0, y1 = fx['tank_d'] + 2.6 + inset * 1.3, fx['d'] - inset
    yc = y0 + (y1 - y0) * 0.45
    out = []
    for i in range(4 * n):
        t = math.pi * i / (2 * n)
        c, s = math.cos(t), math.sin(t)
        if s >= 0:
            out.append((a * c, yc + (y1 - yc) * s))
        else:
            out.append((a * math.copysign(abs(c) ** 0.7, c), yc - (yc - y0) * abs(s) ** 0.7))
    return out


def toilet_profile(fx, view):
    """Elevation outlines of a toilet: closed [(x, z)] lists for the bowl, the
    seat, the tank and its lid, then the lever.  view 'front': x from the
    centreline, + to the right as you face it; 'side': x out from the tank
    back.  Heights and overall sizes are design.TOILET's; curves are drawn."""
    td, tz, h, rz, d = (fx[k] for k in ('tank_d', 'tank_z', 'h', 'rim_z', 'd'))
    fw, fl = fx['foot']
    st = rz + fx['seat']
    if view == 'front':
        hw, bw = fx['w'] / 2, fx['bowl_w'] / 2
        half = [(fw / 2, 0), (fw / 2 - 0.5, 3), (fw / 2 - 0.3, 8), (bw - 1.0, 13), (bw, 16), (bw, rz)]
        return [half + [(-x, z) for x, z in half[::-1]], rect(-bw, rz, bw, st),
                rect(-hw + 0.4, tz, hw - 0.4, h - 1.5), rect(-hw, h - 1.5, hw, h),
                rect(-hw + 1.6, h - 4.6, -hw + 4.8, h - 3.8)]
    f0 = td - 1.1                                   # back of the foot
    return [[(f0, 0), (f0 + fl, 0), (f0 + fl - 1.0, 3), (f0 + fl - 1.2, 7), (d - 2.2, 12),
             (d - 0.3, 15.5), (d, rz), (1.2, rz), (1.2, tz), (f0, 13.5)],
            rect(td + 2.6, rz, d, st), rect(0.4, tz, td - 0.4, h - 1.5),
            rect(0, h - 1.5, td, h), rect(td - 0.4, h - 4.6, td + 0.7, h - 3.8)]


def pedestal_rim(fx, n=6):
    """Pedestal sink outline (local x, y): its rim points, the back and the
    left side straight, the rest a smooth curve (Catmull-Rom) through them."""
    p = [(x - fx['w'] / 2, y) for x, y in fx['rim']]
    out = [p[0]]
    for i in range(1, len(p) - 1):
        a, b, c, e = p[i - 1], p[i], p[i + 1], p[min(i + 2, len(p) - 1)]
        for j in range(n):
            t = j / n
            out.append(tuple(0.5 * (2 * b[k] + (c[k] - a[k]) * t
                                    + (2 * a[k] - 5 * b[k] + 4 * c[k] - e[k]) * t * t
                                    + (3 * b[k] - a[k] - 3 * c[k] + e[k]) * t ** 3)
                             for k in (0, 1)))
    return out + [p[-1]]


def draw_furnished_letter(m: Model) -> str:
    v = Svg(m)
    draw_furnished_body(v, m)
    body = v.out[:v.deco_from]
    bx0, by0, bx1, by1 = svg_bbox(body)
    pad = 4
    bx0, by0, bx1, by1 = bx0 - pad, by0 - pad, bx1 + pad, by1 + pad
    M = LETTER_MARGIN
    aw, ah = LETTER_W - 2 * M, LETTER_H - 2 * M
    k = min(ah / (by1 - by0), aw / (bx1 - bx0))
    pw, ph = (bx1 - bx0) * k, (by1 - by0) * k
    oy = M + (ah - ph) / 2
    el = ['<rect width="100%" height="100%" fill="#fff"/>',
          f'<g transform="translate({M:.3f},{oy:.3f}) scale({k:.6f}) '
          f'translate({-bx0:.3f},{-by0:.3f})">', *body, '</g>']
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
    text('furnished', 8, 'bold')
    text('appliances, fixtures, doors', 6.5, 'bold', fill='#444')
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
    text('KEY', 7.5, 'bold')
    for s in KEY_LINES:
        text(s, 5.5, fill='#333')
        gap_(0.6)
    gap_(5)
    text('DOORS', 7.5, 'bold')
    for s in doors_list(m):
        text(s, 5.5, fill='#333')
        gap_(0.6)
    gap_(5)
    text('FIXTURES', 7.5, 'bold')
    for s in FIXTURE_LINES:
        text(s, 5.3, fill='#333')
        gap_(1.5)
    gap_(6)
    text('Room dimensions: cmu2_plan_rooms_letter.pdf. Generated by '
         'cmu2/gen_furnish.py from cmu2/design.py.', 5.2, fill='#555')
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{LETTER_W}" '
            f'height="{LETTER_H}" viewBox="0 0 {LETTER_W} {LETTER_H}" '
            'font-family="Segoe UI, Helvetica, Arial, sans-serif">\n'
            + '\n'.join(el) + '\n</svg>\n')


def write(m: Model | None = None):
    import fitz
    from svgdash import undash
    m = m or Model(design)
    os.makedirs(OUT, exist_ok=True)
    svg = draw_furnished_letter(m)
    doc = fitz.open('svg', undash(svg).encode('utf-8'))
    p = os.path.join(OUT, 'cmu2_plan_furnished_letter.pdf')
    fitz.open('pdf', doc.convert_to_pdf()).save(p)
    return p


if __name__ == '__main__':
    print('wrote', write())
