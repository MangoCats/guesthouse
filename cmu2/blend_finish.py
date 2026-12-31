"""What the photo renderings need beyond plain massing: pure Python, no Blender.

blend_model.build calls these.  Everything is placed by the design: the limewash
follows blend_model.masonry's own blocks and joints, the coves and soffits are
gen_coves.shapes (A-105), casings go round design.PARTITIONS' doors.  Only small
sizes the design does not record are assumed: SHEET, CASING and HOOD below, and
the shapes (not the overall sizes) of the furniture.

A "patch" is a convex outline on a wall's inside face, [(s, z)].
"""
import math

T = 0.03                    # paint thickness as drawn; above the imports: blend_model reads it while it loads

import blend_model as bm
import design
import gen_coves
import gen_furnish as gf
import gen_hpwh
import gen_sheets as gs
from cmu2_model import JOINT, MOD, Arc, add

RECESS = 0.25               # the tooled joints' depth, as blend_model.masonry's
EASE = 0.08                 # block edges slope this much over the joint's depth
SHEET = dict(w=48.0, h=96.0, gap=0.125)        # plywood sheets, upright, from each wall's start
CASING = dict(w=2.5, t=0.625, reveal=0.1875)   # door casings; 3" at most fits beside D4 / D5's shelving
HOOD = dict(d=19.0, z=design.HOOD_Z, h=3.0, duct=10.0)      # by the owner, not chosen: canopy depth, foot AFF, height; duct cover's width
BATH_SPANS = ('BD', 'NE')   # wholly in the master bath: bath paint, no limewash (CMU2-23)
# {name: wall}, white (A-602) over C1, C4 and trim T (d.LEVEL_COVE); bedroom: the top 1'-0"
HIGH_WALLS = {'KITCHEN W': 'W', 'LIVING E': 'E', 'BEDROOM E': 'E', **{w: w for w in design.TRIM_T['walls']}}


# ------------------------------------------------------------------ patches
def clip(poly, f):
    """The part of a convex outline where f(point) >= 0, f linear."""
    out = []
    for p, q in zip(poly, poly[1:] + poly[:1]):
        a, b = f(p), f(q)
        if a >= 0:
            out.append(p)
        if (a > 1e-9 and b < -1e-9) or (a < -1e-9 and b > 1e-9):
            k = a / (a - b)
            out.append((p[0] + (q[0] - p[0]) * k, p[1] + (q[1] - p[1]) * k))
    keep = [p for i, p in enumerate(out) if math.dist(p, out[i - 1]) > 1e-4]
    return keep if len(keep) > 2 and bm.poly_area(keep) > 0.02 else []


def slab(band, poly, n0, n1, back=None):
    """Closed solid on a patch from n0 to n1; back: its outline at n0, if it differs (sloped sides)."""
    at = lambda p, n: (*add(add(band.o, band.u, p[0]), band.n, n), p[1])
    a, b = [at(p, n0) for p in back or poly], [at(p, n1) for p in poly]
    me = bm.Mesh()
    me.face(a[::-1])
    me.face(b)
    for i in range(len(a)):
        j = (i + 1) % len(a)
        me.face([a[i], a[j], b[j], b[i]])
    if me.volume() < 0:
        me.faces = [f[::-1] for f in me.faces]
    return me


def rect(s0, s1, z0, z1):
    return [(s0, z0), (s1, z0), (s1, z1), (s0, z1)]


def patches(sc, e, end=None):
    """The inside face of a straight Span as three lists of patches: 'pad' (a block's face), 'joint', and
    'flat' (lintels, tie beam, poured jambs and corners).  end: stop at this s."""
    m, t = sc.m, sc.m.t
    sa, sb = e.band.s0 + e.band.m0 * t, e.band.s1 + e.band.m1 * t
    sb = min(sb, end) if end else sb
    top = lambda s: m.tie_top(add(add(e.band.o, e.band.u, s), e.band.n, t))
    out = dict(pad=[], joint=[], flat=[])
    for kind, lid, s0, s1, z0, z1 in sc.laid:
        if lid in e.off:
            a, b = max(s0 + e.off[lid], sa), min(s1 + e.off[lid], sb)
            if b - a > 0.05:
                out['pad' if kind == 'block' else 'joint'].append((a, b, z0, z1))
    laid = out['pad'] + out['joint']
    cuts = sorted({sa, sb} | {s for q in laid + [(a, b, 0, 0) for a, b, _z0, _z1 in e.ops] for s in q[:2] if sa < s < sb})
    bs = [cuts[0]]
    for s in cuts[1:]:
        if s - bs[-1] > 0.01:
            bs.append(s)
    bs[-1] = sb
    runs = {}                                   # (z0, z1) -> patch still growing along s
    for a, b in zip(bs, bs[1:]):
        c = (a + b) / 2
        busy = sorted((q[2], q[3]) for q in laid + list(e.ops) if q[0] < c < q[1])
        free, z = [], 0.0
        for z0, z1 in busy:
            if z0 - z > 0.02:
                free.append((z, z0))
            z = max(z, z1)
        free.append((z, bm.TOP))
        for k in [k for k in runs if k not in free]:
            out['flat'].append((*runs.pop(k), *k))
        for k in free:
            runs[k] = (runs[k][0] if k in runs else a, b)
    out['flat'] += [(*v, *k) for k, v in runs.items()]
    # round an outside corner the other wall's blocks show their ends: a pad each course, its bed joint flush
    flat, L = [], e.band.s1
    for a, b, z0, z1 in out['flat']:
        if (b <= 0.05 or a >= L - 0.05) and z1 != bm.TOP and z1 - z0 > JOINT:
            z = MOD * math.floor(z0 / MOD + 1e-6)
            while z < z1 - 0.02:
                for k, q0, q1 in ((flat, z, z + JOINT), (out['pad'], z + JOINT, z + MOD)):
                    if min(q1, z1) - max(q0, z0) > 0.05:
                        k.append((a, b, max(q0, z0), min(q1, z1)))
                z += MOD
        else:
            flat.append((a, b, z0, z1))
    poly = lambda q: [(q[0], q[2]), (q[1], q[2]), (q[1], top(q[1]) if q[3] == bm.TOP else q[3]),
                      (q[0], top(q[0]) if q[3] == bm.TOP else q[3])]
    out['flat'] = [p for p in (clip(poly(q), lambda p: top(p[0]) - p[1] + 1e-6) for q in flat) if p]
    for k in ('pad', 'joint'):
        out[k] = [rect(*q) for q in out[k]]
    hard = [sa, sb] + [s for a, b, _z0, _z1 in e.ops for s in (a, b)]
    return out, top, hard


def skin(sc, e, kind, poly, hard, lift=0.0):
    """One patch as a solid: pads stand out of the joints with sloped sides, over the bare block."""
    t, base = sc.m.t, sc.m.t - RECESS
    if kind == 'flat':
        return slab(e.band, poly, t - T, t + T + lift)
    if kind == 'joint':
        return slab(e.band, poly, base - T, base + T + lift)
    c = [sum(p[i] for p in poly) / len(poly) for i in (0, 1)]

    def grow(k):
        fixed = lambda s: any(abs(s - h) < 0.2 for h in hard)
        return [(s if fixed(s) else s + math.copysign(k, s - c[0]), max(z + math.copysign(k, z - c[1]), 0.0)) for s, z in poly]
    return slab(e.band, grow(0.01 + lift / 3), base - T, t + T + lift, back=grow(EASE + lift / 3))


def limewash(sc):
    """The finish on the inside of the block walls (CMU2-12, CMU2-23), on every block, joint, lintel and pour as they
    are laid, with the openings' returns; the master bath's walls in bath paint; white above the coves."""
    m, t = sc.m, sc.m.t
    wh = gf.part_by_id('P-WH')
    mb = next(p for p in design.PARTITIONS if p.id == 'P-MB-N')
    shapes = gen_coves.shapes(m)
    for e in bm.spans(m):
        if isinstance(e, Arc):
            sc.add(f'Interior limewash {e.id}', bm.E_, 'limewash', bm.arc_solid(m, e.id, t, t + T, 0.0, bm.TOP), smooth=True)
            continue
        if e.name in ('WN', 'WR') or not inside(m, e):
            continue                                       # bare block round the water heater
        b = e.band
        along = lambda p: (p[0] - b.o[0]) * b.u[0] + (p[1] - b.o[1]) * b.u[1]
        got, top, hard = patches(sc, e, along((0.0, wh.pts[0][1] - wh.t / 2)) if e.name == 'W' else None)
        # (name, material, first s, last s): S2 turns from closet to bath at their wall
        zones = [('Interior limewash', 'limewash', -math.inf, math.inf)]
        if e.name in BATH_SPANS:
            zones = [('Interior bath paint', 'bath_paint', -math.inf, math.inf)]
        elif e.name == 'S2':
            s = along(mb.pts[-1])
            zones = [('Interior limewash', 'limewash', -math.inf, s), ('Interior bath paint', 'bath_paint', s, math.inf)]
        for name, mat, z_a, z_b in zones:
            whole, cut = bm.Mesh(), {}
            for kind, polys in got.items():
                for p in polys:
                    if math.isfinite(z_a) or math.isfinite(z_b):
                        p = clip(clip(p, lambda q: min(q[0] - z_a, 1e6)), lambda q: min(z_b - q[0], 1e6))
                    if not p:
                        continue
                    ss, zs = [q[0] for q in p], [q[1] for q in p]
                    hit = next((k for lid in e.lids for k in [bm.hits(sc, lid, min(ss) - e.off[lid], max(ss) - e.off[lid],
                                                                      min(zs), max(zs))] if k), None)
                    (cut.setdefault((hit, kind), bm.Mesh()) if hit else whole).join(skin(sc, e, kind, p, hard))
            sc.add(f'{name} {e.name}', bm.E_, mat, whole)
            for (k, kind), me in cut.items():
                sc.add(f'{name} {e.name} {kind} at {k}', bm.E_, mat, me, cut=[k])
            me, high = bm.Mesh(), bm.Mesh()
            up = design.LEVEL_COVE[1] if e.name in design.TRIM_T['walls'] else math.inf      # the high windows' returns: white
            for a, b_, z0, z1, n in returns(m, e):
                if z_a < (a + b_) / 2 < z_b:
                    (high if z0 >= up else me).join(bm.extrude(bm.Band(b.o, b.u, a, b_), n, t + T, lambda s: [(z0, z1)],
                                       holes=[(a + T, b_ - T, z0 + T if z0 > 0 else -1.0, z1 - T)]))
            for k in e.pens if z_a == -math.inf else ():
                o = next(o for o in m.openings if o.id == k)
                if o.kind == 'round':                      # the round window's return
                    c = sc.cutters[k]
                    p, q = (m.pt(o.run, c['s'], n) for n in (design.WIN_FRAME_D, t + T))
                    (high if c['z'] - c['r'] >= up else me).join(bm.tube((*p, c['z']), (*q, c['z']), c['r'], 64, c['r'] - T))
            if me.faces:
                sc.add(f'{name} returns {e.name}', bm.E_, mat, me, smooth=True)
            if high.faces:
                sc.add(f'High returns {e.name}', bm.E_, 'limewash_high', high, smooth=True)
        for room, wall in HIGH_WALLS.items():              # the ceiling's color from the cove's or the trim's top up
            if e.name != wall:
                continue
            s0, s1 = {'KITCHEN W': lambda: sorted(along(p) for p in shapes['C1'][:2]),
                      'LIVING E': lambda: (-1e4, along(m.pt('E', gs.living_e_face_s(m), t))),
                      'BEDROOM E': lambda: [along(m.pt('E', s, t)) for s in gs.bedroom_e_span(m)]}.get(room, lambda: (-1e4, 1e4))()
            foot = (lambda s: top(s) - gs.STRIP_DROP) if room == 'BEDROOM E' else (lambda s: design.LEVEL_COVE[1])
            me, cut = bm.Mesh(), {}
            for kind, polys in got.items():
                for p in polys:
                    for f in (lambda v: v[0] - s0, lambda v: s1 - v[0], lambda v: v[1] - foot(v[0])):
                        p = p and clip(p, f)
                    if p:
                        ss, zs = [q[0] for q in p], [q[1] for q in p]
                        hit = next((k for lid in e.lids if wall in design.TRIM_T['walls'] for k in [bm.hits(
                            sc, lid, min(ss) - e.off[lid], max(ss) - e.off[lid], min(zs), max(zs))] if k), None)
                        (cut.setdefault((hit, kind), bm.Mesh()) if hit else me).join(skin(sc, e, kind, p, hard + [s0, s1], lift=T))
            sc.add(f'High wall limewash {room}', bm.E_, 'limewash_high', me)
            for (k, kind), me in cut.items():
                sc.add(f'High wall limewash {room} {kind} at {k}', bm.E_, 'limewash_high', me, cut=[k])


def inside(m, e):
    """The span is a wall of the house's rooms (all are, but keep a wall with no inside face out)."""
    return e.band.s1 + e.band.m1 * m.t - e.band.s0 - e.band.m0 * m.t > 0.5


def returns(m, e):
    """[(s0, s1, z0, z1, n)] of the frame openings whose sides show inside; n: the frame's inner face."""
    out = []
    for o in m.openings:
        if o.run not in e.off or o.kind in ('penetration', 'round'):
            continue
        s0, s1 = (s + e.off[o.run] for s in m.ro_s[o.id])
        fd = design.WIN_FRAME_D
        n = (design.W1_WIN['n'] if o.id == 'W1' else 0.0) + fd if o.kind == 'window' else 3.0 if o.swing == 'out' else None
        if n is not None:
            out.append((s0, s1, o.sill or 0.0, m.frame_head(o), n))
    return out


# ------------------------------------------------------- plywood and trim
def sheet_gaps(p, bands):
    """The joints between a partition's plywood sheets, as holes (s0, s1, z0, z1) in its skins."""
    g, out = SHEET['gap'] / 2, []
    doors = [d for ab in p.doors for d in ab]
    for b in bands:
        s = b.s0 + SHEET['w']
        while s < b.s1 - 6.0:
            if min([abs(s - d) for d in doors] or [99]) > 4.0:
                out.append((s - g, s + g, 0.0, bm.TOP))
            s += SHEET['w']
        out.append((b.s0, b.s1, SHEET['h'] - g, SHEET['h'] + g))
    return out


def casings(sc):
    """Flat casings on both faces of the hinged and the later closet openings (the barn door has its own board)."""
    q, bands = CASING, bm.partition_bands(sc.m)
    swings = {(d['part'], d['door']): d for d in design.DOOR_SWINGS}
    for p in design.PARTITIONS:
        for i, (d0, d1) in enumerate(sorted(p.doors) if p.id in bands else ()):
            ds = swings.get((p.id, i), {})
            if ds.get('kind') == 'barn':
                continue
            b = next(b for b in bands[p.id] if b.s0 - 1e-6 <= d0 and d1 <= b.s1 + 1e-6)
            e, jt = design.DOOR_RO_EXTRA / 2, design.CLOSET_STRIP if ds.get('later') else 1.0
            top = (design.CLOSET_RO_H if ds.get('later') else design.INT_DOOR['ro_h']) - jt + q['reveal']
            a, c = d0 - e + jt - q['reveal'], d1 + e - jt + q['reveal']
            me = bm.Mesh()
            for n0, n1 in ((p.t / 2, p.t / 2 + q['t']), (-p.t / 2 - q['t'], -p.t / 2)):
                for s0, s1, z0, z1 in ((a - q['w'], a, 0.0, top), (c, c + q['w'], 0.0, top), (a - q['w'], c + q['w'], top, top + q['w'])):
                    s0, s1 = max(s0, b.s0 + 0.3), min(s1, b.s1 - 0.3)
                    if s1 - s0 > 0.2:
                        me.join(bm.box(b, s0, s1, n0, n1, z0, z1))
            sc.add(f'Casing {p.id} door {i + 1}', bm.O, 'door', me)


def handles(u, side, w, t):
    """Lever handles on both faces of a leaf, about its hinge (blend_model.leaf); 36" AFF."""
    at = lambda x, y, z: (u[0] * x - u[1] * y, u[1] * x + u[0] * y, z)
    x, z, me = w - 2.75, 36.0, bm.Mesh()
    for y, o in ((0.0, side), (-side * t, -side)):
        me.join(bm.tube(at(x, y, z), at(x, y + o * 0.3, z), 1.25)).join(bm.tube(at(x, y + o * 0.3, z), at(x, y + o * 2.0, z), 0.4))
        me.join(bm.tube(at(x + 0.4, y + o * 2.0, z), at(x - 4.6, y + o * 2.0, z), 0.36))
    return me


def coves(sc):
    """Coves C2 to C4, ledges and soffits (A-105), as solid boxes; C1 is blend_model's 'WH duct cove'."""
    m, q = sc.m, gen_coves.shapes(sc.m)
    z0, z1 = design.LEVEL_COVE
    for tag, foot, top in (('C2', z1, m.tie_top), ('C3', z1, m.tie_top), ('C4', z0, z1)):
        a, b, c, d = q[tag]                             # a-b on the wall, d-c the front, in 8' lengths
        n = max(1, math.ceil(math.dist(d, c) / 96.0 - 0.02))
        on = lambda p, r, k: tuple(v + (w - v) * k for v, w in zip(p, r))
        me = bm.Mesh()
        for i in range(n):
            k0, k1 = min(i * 96.0 / math.dist(d, c), 1.0), min((i + 1) * 96.0 / math.dist(d, c), 1.0)
            k1 -= 0.06 / math.dist(d, c) if i < n - 1 else 0.0
            me.join(bm.prism([on(a, b, k0), on(a, b, k1), on(d, c, k1), on(d, c, k0)], foot, top))
        sc.add(f'Cove {tag}', bm.P_, 'cove', me, sheet='A-105')
    for i, (w, ring) in enumerate(gen_coves.trim(m)):
        sc.add(f'Trim T {i + 1}, wall {w}', bm.P_, 'cove', bm.prism(ring, *design.LEVEL_COVE), sheet='A-105')
    zl = m.tie_top(q['L1'][0]) - gs.STRIP_DROP
    for tag in ('L1', 'L2'):
        sc.add(f'Ledge {tag}', bm.P_, 'cove', bm.prism(q[tag], zl - gen_coves.LEDGE_T, zl), sheet='A-105')
    b0, b1 = gen_coves.bedroom_soffit_z()
    e0, e1, c0, x0, x1, c1 = q['F1']                    # along the bath wall, then square to it at the N end
    L = math.dist(e0, c1)
    u = ((c1[0] - e0[0]) / L, (c1[1] - e0[1]) / L)
    lo = lambda p: b0 + (b1 - b0) * ((p[0] - e0[0]) * u[0] + (p[1] - e0[1]) * u[1]) / L
    me = bm.prism([e0, e1, c0, c1], lo, m.tie_top).join(bm.prism([c1, c0, x0, x1], b1, m.tie_top))
    sc.add('Soffit F1', bm.P_, 'plywood', me, sheet='A-105')
    sc.add('Soffit F2', bm.P_, 'plywood', bm.prism(q['F2'], gen_coves.HB_SOFFIT_Z, m.tie_top), sheet='A-105')
    sc.add('Soffit F3', bm.P_, 'plywood', bm.prism(q['F3'], gen_coves.DROP['z'], b1), sheet='A-105')


def hood(sc):
    """A plain range hood, to close the vent sleeve: the owner's, not chosen yet."""
    m, q = sc.m, HOOD
    s1 = sum(m.op_s['RANGE-VENT']) / 2
    g, w = m.geo['W'], design.RANGE['w'] / 2
    b, c = bm.Band(g['p0'], g['u'], 0.0, 1.0), design.KIT_RANGE_S
    n, top = m.t_in + T, design.LEVEL_COVE[0] - T
    me = bm.box(b, c - w, c + w, n, n + q['d'], q['z'], q['z'] + q['h'])
    mid, dw, (dd, dh) = design.HOOD_DUCT['s'], q['duct'], design.HOOD_DUCT['cover']
    me.join(bm.box(b, mid - dw / 2, mid + dw / 2, n, n + dd, q['z'] + q['h'], top))
    me.join(bm.box(b, mid + dw / 2, s1 + dw / 2, n, n + dd, top - dh, top))           # N under the cove, to the sleeve
    sc.add('Range hood (by the owner, assumed)', bm.X, 'steel', me)


# --------------------------------------------------------------- furniture
def soft(x0, y0, x1, y1, z0, z1, r=2.0, puff=0.6, tilt=0.0, pivot=None):
    """A cushion: a box with round edges, its broad faces swollen by puff; tilt: degrees leaned back (toward y = 0)
    about pivot (y, z)."""
    c = [(a + b) / 2 for a, b in ((x0, x1), (y0, y1), (z0, z1))]
    h = [(b - a) / 2 for a, b in ((x0, x1), (y0, y1), (z0, z1))]
    r = min(r, *(v * 0.98 for v in h))
    ax = []
    for v in h:                                 # grid lines: close together on the round edges
        e = [v - r + r * math.tan(math.pi / 16 * i) for i in range(5)]
        k = max(2, min(8, int(2 * (v - r) / 4) + 1))
        mid = [-(v - r) + 2 * (v - r) * i / k for i in range(1, k)]
        ax.append([-a for a in e[::-1]] + mid + e)
    thin = h.index(min(h))
    ca, sa = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    py, pz = pivot or (c[1], z0)

    def put(p):
        q = [max(-(v - r), min(v - r, a)) for a, v in zip(p, h)]
        d = [a - b for a, b in zip(p, q)]
        L = math.hypot(*d)
        w = [b + (a * r / L if L > 1e-9 else 0) for a, b in zip(d, q)]
        u = [a / v for a, v in zip(w, h)]
        o = [i for i in range(3) if i != thin]
        w[thin] += puff * u[thin] * max(0.0, 1 - u[o[0]] ** 4) * max(0.0, 1 - u[o[1]] ** 4)
        x, y, z = (a + b for a, b in zip(w, c))
        y, z = y - py, z - pz
        return x, py + y * ca - z * sa, pz + y * sa + z * ca
    me = bm.Mesh()
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        for side in (-1, 1):
            for a0, a1 in zip(ax[i], ax[i][1:]):
                for b0, b1 in zip(ax[j], ax[j][1:]):
                    f = []
                    for a, b in ((a0, b0), (a1, b0), (a1, b1), (a0, b1)):
                        p = [0.0] * 3
                        p[i], p[j], p[k] = a, b, side * h[k]
                        f.append(put(p))
                    me.face(f if side > 0 else f[::-1])
    return me


def bx(x0, y0, x1, y1, z0, z1):
    return bm.prism(gf.rect(x0, y0, x1, y1), z0, z1)


def leg(x, y, z0, z1, r0, r1, dx=0.0, dy=0.0, n=12):
    """A round leg, r0 at the floor and r1 at the top; its foot (dx, dy) out from its top."""
    ring = lambda cx, cy, z, r: [(cx + r * math.cos(2 * math.pi * i / n), cy + r * math.sin(2 * math.pi * i / n), z) for i in range(n)]
    a, b, me = ring(x + dx, y + dy, z0, r0), ring(x, y, z1, r1), bm.Mesh()
    me.face(a[::-1])
    me.face(b)
    for i in range(n):
        j = (i + 1) % n
        me.face([a[i], a[j], b[j], b[i]])
    return me


def through(rings):
    """A closed solid through rings of as many points each, (x, y, z), its two ends flat."""
    me = bm.Mesh()
    me.face(rings[0][::-1])
    me.face(rings[-1])
    for a, b in zip(rings, rings[1:]):
        for i in range(len(a)):
            j = (i + 1) % len(a)
            me.face([a[i], a[j], b[j], b[i]])
    if me.volume() < 0:
        me.faces = [f[::-1] for f in me.faces]
    return me


def chair_arm(side):
    """One bent arm of the kitchen chair, side -1 or 1: an oval bar with a round front end."""
    q = design.KIT_CHAIR
    (z0, z1), n = q['arm_z'], len(q['arm']) - 1
    line = gf.curve([(x, y, z0 + (z1 - z0) * i / n - 0.8) for i, (x, y) in enumerate(q['arm'])])
    r, rings = q['arm_w'] / 2, []

    def ring(p, u, k):
        return [(side * (p[0] - u[1] * r * k * math.cos(a)), p[1] + u[0] * r * k * math.cos(a), p[2] + 0.8 * k * math.sin(a))
                for a in (2 * math.pi * i / 14 for i in range(14))]
    for i, p in enumerate(line):
        a, b = line[max(i - 1, 0)], line[min(i + 1, len(line) - 1)]
        L = math.dist(a[:2], b[:2])
        u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
        if i == 0:
            rings += [ring((p[0] - u[0] * r * s, p[1] - u[1] * r * s, p[2]), u, k) for s, k in ((0.97, 0.25), (0.8, 0.6), (0.5, 0.87))]
        rings.append(ring(p, u, 1.0 - 0.3 * max(0.0, i / (len(line) - 1) - 0.7) / 0.3))
    return through(rings)


def chair_rail(x1, z0, z1, front, back):
    """A bowed board across the chair's back, leaning with it; z1: its top at x; front, back: off the crest rail's face."""
    lean = lambda z: 0.19 * (z - design.KIT_CHAIR['crest_z'][0])
    rings = []
    for i in range(17):
        x = x1 * (i / 8 - 1)
        y, t = gf.chair_crest(x), z1(x)
        rings.append([(x, y - lean(z) + o, z) for z, o in ((z0, front), (t, front), (t, back), (z0, back))])
    return through(rings)


def kitchen_chair():
    """The owner's captain's chair, simplified: turned legs, tan cushion, bent arms, splat and carved crest rail."""
    q = design.KIT_CHAIR
    z, (b0, b1), (long, thick, _bow) = q['seat_z'], q['crest_z'], q['crest']
    o, pad = (0.0, q['mid']), gf.chair_pad()
    ring = lambda k, h: [(o[0] + (x - o[0]) * k, o[1] + (y - o[1]) * k, h) for x, y in pad]
    oak = [through([ring(0.99, z - 3.3), ring(1.0, z - 3.0), ring(1.0, z - 2.0)])]                          # the seat board
    feet = {}
    for s in (-1, 1):
        for name, (x, y), (fx, fy) in (('front', (6.9, 17.8), (8.9, 18.7)), ('rear', (6.0, 8.0), (7.3, 4.1))):
            oak += [leg(s * x, y, 2.4, z - 3.1, 0.7, 0.9, s * (fx - x) * 0.88, (fy - y) * 0.88), leg(s * fx, fy, 0, 2.5, 0.9, 0.95)]
            feet[s, name] = (s * (fx - (fx - x) * 0.33), fy - (fy - y) * 0.33, 6.0)
        oak += [bm.tube(feet[s, 'front'], feet[s, 'rear'], 0.55, 12), bm.tube((s * 8.3, 14.8, z - 2.6), (s * 9.4, 15.1, q['arm_z'][0] - 0.7), 0.75, 12),
                chair_arm(s)]
        a, b = (s * 4.7, 5.0), (s * 6.1, 2.0)                                                            # back post
        oak.append(through([[(x + i, y + j, h) for i, j in ((-0.65, -0.5), (0.65, -0.5), (0.65, 0.5), (-0.65, 0.5))] for (x, y), h in ((a, z - 2.5), (b, b0 + 0.4))]))
    mid = [tuple((p + r) / 2 for p, r in zip(feet[s, 'front'], feet[s, 'rear'])) for s in (-1, 1)]
    oak.append(bm.tube(*mid, 0.55, 12))
    up = lambda k: z - 2.4 + k * (b0 + 2.8 - z)
    splat = gf.curve([(w, y, up(k)) for w, y, k in ((1.5, 4.6, 0), (2.3, 3.9, 0.32), (1.9, 3.3, 0.49), (2.6, 2.5, 0.73), (2.3, 1.7, 1))])
    oak.append(through([[(-w, y - 0.35, h), (w, y - 0.35, h), (w, y + 0.35, h), (-w, y + 0.35, h)] for w, y, h in splat]))
    top = lambda x: b1 - 0.5 * min(1.0, max(0.0, abs(x) - 3.1) / 2.2)
    oak.append(chair_rail(long / 2, b0, top, 0.0, -thick))
    return [('oak', me) for me in oak] + [('dark', chair_rail(6.3, b0 + 0.6, lambda x: b1 - 1.0, 0.06, -0.3)),      # the carving, dark
            ('leather', through([ring(k, z + h) for k, h in ((0.96, -2.1), (1.0, -1.6), (1.0, -0.7), (0.97, -0.2), (0.88, 0.05), (0.6, 0.2))]))]


def kitchen_table(d):
    """The owner's round table: a top on a square post and two crossed feet with brackets."""
    c, h, f = d / 2, design.KIT_TABLE_H, design.KIT_TABLE_FOOT
    u = h - design.KIT_TABLE_T
    out = [bm.prism([(d / 2 * math.cos(2 * math.pi * i / 96), c + d / 2 * math.sin(2 * math.pi * i / 96)) for i in range(96)], u, h),
           bx(-2.05, c - 2.05, 2.05, c + 2.05, 2.0, u - 1.0), bx(-f, c - 1.8, f, c + 1.8, 0, 2.85), bx(-1.8, c - f, 1.8, c + f, 0, 2.8),
           bx(-11.5, c - 1.3, 11.5, c + 1.3, u - 1.4, u + 0.1), bx(-1.3, c - 11.5, 1.3, c + 11.5, u - 1.35, u + 0.1)]
    for a, b in ((1, 0), (0, 1), (-1, 0), (0, -1)):                                                      # brackets
        out.append(through([[(a * r - b * w, c + b * r + a * w, z) for r, z in ((1.8, 2.7), (6.9, 2.7), (6.9, 4.1), (4.1, 5.3), (1.8, 9.8))] for w in (-1.15, 1.15)]))
    return [('oak', me) for me in out]


def furniture(fx):
    """[(material, Mesh in the fixture's own frame)] of the pieces worth more than boxes, or None.  Overall sizes,
    seats and mattresses are design.FIXTURES'."""
    if 'w' not in fx:
        return None                               # the shower
    k, w, d = fx['kind'], fx['w'], fx['d']
    hw, out = w / 2, []
    put = lambda mat, *mes: [out.append((mat, me)) for me in mes]
    if k == 'sofa':
        sw, sd = fx['seat']
        a, bk, n = (w - sw) / 2, d - sd, fx['seats']
        put('fabric', soft(-hw, 1, hw, d - 1.0, 5.5, 11.5, 1.5, 0), soft(-hw, 0, hw, bk - 2.5, 5.5, 27, 2.2, 0.3),
            soft(-hw, 0, -hw + a, d, 5.5, 22, 2.4, 0.4), soft(hw - a, 0, hw, d, 5.5, 22, 2.4, 0.4))
        for i in range(n):
            x0, x1 = -sw / 2 + sw * i / n + 0.1, -sw / 2 + sw * (i + 1) / n - 0.1
            put('fabric', soft(x0, bk - 2.5, x1, d, 11.3, 16.5, 1.8, 0.8),
                soft(x0 + 0.2, bk - 2.0, x1 - 0.2, bk + 3.5, 16.2, 31, 2.4, 1.2, tilt=9, pivot=(bk, 16.5)))
        put('wood', *(leg(x, y, 0, 5.7, 0.6, 0.9) for x in (-hw + 3, hw - 3) for y in (3, d - 3)))
        return out
    if k == 'armchair':
        sw, sd = fx['seat']
        bk = d - sd
        put('fabric', soft(-sw / 2, bk - 4, sw / 2, d, 9.5, 16.5, 2.4, 0.8), soft(-sw / 2, bk - 6, sw / 2, bk - 0.5, 15, 38, 2.6, 1.0, tilt=16, pivot=(bk - 3, 15)))
        put('dark', leg(0, d / 2 + 3, 0, 1.0, 11.5, 11.5, n=40), leg(0, d / 2 + 3, 1.0, 9.8, 1.4, 1.4, n=20))
        return out
    if k == 'ottoman':
        put('fabric', soft(-hw, 0, hw, d, 9.0, 16, 2.4, 0.9))
        put('dark', leg(0, d / 2, 0, 1.0, 9.5, 9.5, n=40), leg(0, d / 2, 1.0, 9.4, 1.4, 1.4, n=20))
        return out
    if k == 'chair':
        return kitchen_chair()
    if k == 'table':
        return kitchen_table(d)
    if k == 'bed':
        mw, ml = fx['mattress']
        e = (d - ml) / 2
        put('wood', bx(-hw, 0.6, hw, e - 0.3, 0, 46), soft(-hw, 0, hw, 3.2, 44, 50, 1.5, 0), bx(-hw, d - e + 0.3, hw, d - 0.6, 0, 28),
            soft(-hw, d - 3.2, hw, d, 26.5, 32, 1.5, 0), bx(-hw + 1, e - 0.4, -mw / 2 - 0.4, d - e + 0.4, 6, 15), bx(mw / 2 + 0.4, e - 0.4, hw - 1, d - e + 0.4, 6, 15))
        put('sheet', soft(-mw / 2, e, mw / 2, e + ml, 13, 25, 2.5, 0.2))
        put('fabric', soft(-mw / 2 - 1.2, e + 22, mw / 2 + 1.2, e + ml - 0.2, 15.2, 27.2, 2.6, 0.8))
        pw = (mw - 6) / 2
        put('sheet', *(soft(x, e + 2, x + pw, e + 19, 24.6, 30.6, 2.9, 1.0) for x in (-mw / 2 + 2, 1)))
        return out
    if k == 'daybed':
        bk, fr, ml = fx['back'], fx['front'], fx['mattress'][1]
        a = (w - ml) / 2
        put('wood', bx(-hw, 0, hw, bk, 6, 36), bx(-hw, bk, -hw + a, d, 0, 30), bx(hw - a, bk, hw, d, 0, 30), bx(-hw + a, bk, hw - a, d, 6, 12),
            bx(-hw, 0, -hw + a, bk, 0, 6), bx(hw - a, 0, hw, bk, 0, 6))
        put('fabric', soft(-ml / 2 + 0.1, bk + 0.1, ml / 2 - 0.1, d - fr, 11.9, 20, 2.0, 0.3))
        x0 = -ml / 2 + 1 if fx.get('pillow', 1) < 0 else ml / 2 - 18
        put('sheet', soft(x0, bk + 4, x0 + 17, d - fr - 4, 19.5, 25, 2.6, 0.9))
        return out
    if k == 'deskchair':
        put('fabric', soft(-hw * 0.78, 4, hw * 0.78, d - 1, 16, 19.5, 1.7, 0.4), soft(-hw * 0.72, 1.6, hw * 0.72, 4.6, 22, 39, 1.4, 0.3, tilt=6, pivot=(3, 22)))
        put('dark', leg(0, d / 2 + 1, 2.5, 16.2, 1.0, 1.0), bx(-1.2, 2.6, 1.2, 3.4, 15.5, 24), bx(-1.2, 3.0, 1.2, d / 2 + 1, 15.2, 16.0),
            *(leg(0, d / 2 + 1, 1.2, 3.4, 0.6, 1.1, dx=11.5 * math.cos(2 * math.pi * i / 5), dy=11.5 * math.sin(2 * math.pi * i / 5)) for i in range(5)),
            *(leg(11.5 * math.cos(2 * math.pi * i / 5), d / 2 + 1 + 11.5 * math.sin(2 * math.pi * i / 5), 0, 2.0, 1.0, 1.0) for i in range(5)))
        return out
    return None


def placed(me, L):
    """A Mesh in a fixture's frame, moved to its place in plan (L: gen_furnish.Local)."""
    out = bm.Mesh()
    out.verts = [(*L(x, y), z) for x, y, z in me.verts]
    out.faces = [list(f) for f in me.faces]
    if out.volume() < 0:                         # the frame is left-handed: turn the faces back out
        out.faces = [f[::-1] for f in out.faces]
    return out
