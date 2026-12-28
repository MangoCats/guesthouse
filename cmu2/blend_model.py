"""3D scene of the CMU2 ADU, derived from design.py: pure Python, no Blender.

build(m) turns a cmu2_model.Model into a list of solids (vertices and faces in
plan INCHES, z = 0 at the finished floor, same axes and origin as design.py).
gen_blend.py hands the list to Blender.

Nothing about the building is redrawn here.  Runs, courses, openings,
lintels, block tops, the tie-beam plane and the roof edge come from
cmu2_model / gen_cmu2; doors, fixtures, the notch beam, the outdoor units and
the parcel from design.py and the sheet generators.  Edit the design, run
gen_blend.py again, and the model follows.  The few heights the 2D set does
not record are the ASSUMED table below.
"""
import math

import design
import gen_cmu2
import gen_furnish as gf
import gen_hpwh
import gen_roof
import gen_sheets as gs
import gen_site
import gen_struct as st_
import gen_section
import titleblock as tb
from cmu2_model import JOINT, MOD, Arc, Corner, Line, Model, add, right

ENV = design.INSUL_T + design.EIFS_T
TOL_C = 0.05                       # in; a run end, along s
TOP = math.inf                     # z level: the roof bearing plane

# Not fixed by design.py or the drawing set.  Everything here is a drawing
# assumption, explained in HOWTO-BLEND.md and stored on the Blender scene.
ASSUMED = dict(
    grade=-design.FF_GRADE,        # finished floor above grade (S-101)
    int_door_h=80.0,               # interior leaves 6'-8"
    int_door_ro_h=82.5,
    window_frame_d=3.25, window_frame_w=2.0,
    head_z=92.0, head_h=design.MINISPLIT['head'][2],      # mini-split wall heads
    odu_top=design.MINISPLIT['pad'] + design.MINISPLIT['odu'][2], odu_pad=design.MINISPLIT['pad'],     # above grade (notes/mechanical.md)
    seam_w=0.75,
    edge_metal=0.1,                # flashing over the roof's edge
)

F, M_, C, E_, B_, R, P_, O, X, Q, S, LATER = COLLECTIONS = (
    '01 Foundation', '02 Masonry', '03 Cast concrete', '04 Envelope finishes',
    '05 Notch beam', '06 Roof', '07 Partitions', '08 Windows and doors',
    '09 Fixtures and furniture', '10 Equipment', '11 Site',
    '12 Later, water heater ducts')


# --------------------------------------------------------------------------
# Meshes
# --------------------------------------------------------------------------
class Mesh:
    def __init__(self):
        self.verts, self.faces, self._ix = [], [], {}

    def v(self, p):
        """Index of point p, shared by the faces of one solid."""
        k = tuple(round(c, 5) for c in p)
        if k not in self._ix:
            self._ix[k] = len(self.verts)
            self.verts.append(tuple(p))
        return self._ix[k]

    def face(self, pts):
        ids = []
        for p in pts:
            i = self.v(p)
            if not ids or ids[-1] != i:
                ids.append(i)
        if len(ids) > 1 and ids[0] == ids[-1]:
            ids.pop()
        if len(ids) > 2:
            self.faces.append(ids)

    def join(self, other):
        n = len(self.verts)              # separate island: no shared vertices
        self.verts += other.verts
        self.faces += [[i + n for i in f] for f in other.faces]
        return self

    def volume(self):
        out = 0.0
        for f in self.faces:
            a = self.verts[f[0]]
            for i in range(1, len(f) - 1):
                b, c = self.verts[f[i]], self.verts[f[i + 1]]
                out += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                        + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6
        return out

    def open_edges(self):
        """Directed edges without a partner (0 = closed, consistently wound)."""
        n = {}
        for f in self.faces:
            for a, b in zip(f, f[1:] + f[:1]):
                n[a, b] = n.get((a, b), 0) + 1
        return sum(1 for (a, b), k in n.items() if n.get((b, a), 0) != k)


class Band:
    """A straight vertical slab in run coordinates: s along u, n across
    (right of u), z up.  Its ends may be mitred: end s shifts m0 / m1 per
    inch of n, as Model.face_s does at a corner."""

    def __init__(self, o, u, s0, s1, m0=0.0, m1=0.0):
        self.o, self.u, self.n = o, u, right(u)
        self.s0, self.s1, self.m0, self.m1 = s0, s1, m0, m1

    def at(self, s, n):
        if abs(s - self.s0) < 1e-7:
            s += self.m0 * n
        elif abs(s - self.s1) < 1e-7:
            s += self.m1 * n
        return add(add(self.o, self.u, s), self.n, n)


def cut_levels(ivals, z0, z1):
    out = []
    for a, b in ivals:
        if a < min(b, z0):
            out.append((a, min(b, z0)))
        if max(a, z1) < b:
            out.append((max(a, z1), b))
    return out


def extrude(band, n0, n1, column, breaks=(), holes=(), plane=None):
    """Closed solid of the band between offsets n0 and n1.  column(s) is the
    list of solid (z0, z1) levels at s (TOP = the roof plane), constant
    between breaks; holes = [(s0, s1, z0, z1)] are cut out."""
    bs = sorted({band.s0, band.s1} | {b for b in (*breaks, *(h[0] for h in holes),
                                                   *(h[1] for h in holes))
                                      if band.s0 + 1e-6 < b < band.s1 - 1e-6})
    cols = []
    for a, b in zip(bs, bs[1:]):
        mid = (a + b) / 2
        c = [tuple(i) for i in column(mid)]
        for h0, h1, z0, z1 in holes:
            if h0 < mid < h1:
                c = cut_levels(c, z0, z1)
        cols.append(sorted(c))
    i = 1                                   # merge equal neighbours
    while i < len(cols):
        if cols[i] == cols[i - 1]:
            del cols[i], bs[i]
        else:
            i += 1
    me = Mesh()

    def V(s, n, z):
        p = band.at(s, n)
        return (*p, plane(p) if z == TOP else z)
    levels = []                             # z levels on each interface
    for k in range(len(bs)):
        near = (cols[k - 1] if k else []) + (cols[k] if k < len(cols) else [])
        levels.append(sorted({z for iv in near for z in iv}))
    for k, col in enumerate(cols):
        a, b = bs[k], bs[k + 1]
        for lo, hi in col:
            loop = [(b, z) for z in levels[k + 1] if lo <= z <= hi] + \
                   [(a, z) for z in reversed(levels[k]) if lo <= z <= hi]
            me.face([V(s, n1, z) for s, z in loop])
            me.face([V(s, n0, z) for s, z in reversed(loop)])
            me.face([V(a, n0, lo), V(b, n0, lo), V(b, n1, lo), V(a, n1, lo)])
            me.face([V(a, n1, hi), V(b, n1, hi), V(b, n0, hi), V(a, n0, hi)])
    solid = lambda col, z0, z1: any(a <= z0 and z1 <= b for a, b in col)
    for k, s in enumerate(bs):
        A, B = (cols[k - 1] if k else []), (cols[k] if k < len(cols) else [])
        for z0, z1 in zip(levels[k], levels[k][1:]):
            ina, inb = solid(A, z0, z1), solid(B, z0, z1)
            if ina == inb:
                continue
            q = [V(s, n0, z0), V(s, n1, z0), V(s, n1, z1), V(s, n0, z1)]
            me.face(q if inb else q[::-1])
    return me


def box(band, s0, s1, n0, n1, z0, z1):
    b = Band(band.o, band.u, s0, s1)
    return extrude(b, n0, n1, lambda s: [(z0, z1)])


def prism(poly, lo, hi):
    """Vertical prism on a plan polygon; lo / hi a height or a function of p."""
    a = sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(poly, poly[1:] + poly[:1]))
    poly = list(poly) if a > 0 else list(poly)[::-1]
    z = lambda f, p: f(p) if callable(f) else f
    b, t = [(*p, z(lo, p)) for p in poly], [(*p, z(hi, p)) for p in poly]
    me = Mesh()
    me.face(b[::-1])
    me.face(t)
    for i in range(len(poly)):
        j = (i + 1) % len(poly)
        me.face([b[i], b[j], t[j], t[i]])
    return me


def tube(p, q, r, n=24, r_in=0.0):
    """Cylinder (or pipe, r_in > 0) from point p to point q."""
    ax = [b - a for a, b in zip(p, q)]
    L = math.hypot(*ax)
    ax = [c / L for c in ax]
    ref = (0, 0, 1) if abs(ax[2]) < 0.9 else (1, 0, 0)
    cr = lambda a, b: (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                       a[0] * b[1] - a[1] * b[0])
    e1 = cr(ref, ax)
    k = math.hypot(*e1)
    e1 = [c / k for c in e1]
    e2 = cr(ax, e1)
    ring = lambda c, rr: [tuple(c[i] + rr * (math.cos(2 * math.pi * j / n) * e1[i]
                                             + math.sin(2 * math.pi * j / n) * e2[i])
                                for i in range(3)) for j in range(n)]
    me = Mesh()
    a, b = ring(p, r), ring(q, r)
    ai, bi = (ring(p, r_in), ring(q, r_in)) if r_in else (None, None)
    if not r_in:
        me.face(a[::-1])
        me.face(b)
    for i in range(n):
        j = (i + 1) % n
        me.face([a[i], a[j], b[j], b[i]])
        if r_in:
            me.face([ai[j], ai[i], bi[i], bi[j]])
            me.face([a[j], a[i], ai[i], ai[j]])
            me.face([b[i], b[j], bi[j], bi[i]])
    return me


def poly_area(pts):
    return abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(pts, pts[1:] + pts[:1]))) / 2


# --------------------------------------------------------------------------
def clean_ring(pts, tol=1e-6):
    """Closed polygon without repeated or collinear points (either would
    leave a gap when Blender triangulates it)."""
    out = list(pts)
    i = 0
    while i < len(out) and len(out) > 3:
        a, b, c = out[i - 1], out[i], out[(i + 1) % len(out)]
        L = math.dist(a, c)
        if (math.dist(a, b) < 1e-4 or L > 0 and
                abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / L < tol):
            del out[i]
            i = max(i - 2, 0)
        else:
            i += 1
    return out


class Scene:
    def __init__(self, m):
        self.m, self.objects, self.cutters = m, [], {}

    def add(self, name, coll, mat, mesh, cut=(), smooth=False, origin=None, rot=0.0, **props):
        if mesh.faces:
            self.objects.append(dict(name=name, coll=coll, mat=mat, verts=mesh.verts,
                                     faces=mesh.faces, cut=list(cut), smooth=smooth,
                                     origin=origin, rot=rot, props=props, mesh=mesh))

    def plate(self, name, coll, mat, outer, lo, hi, holes=(), **props):
        """Plan polygon with holes between the planes lo and hi, each
        (a, b, c): z = a + b x + c y (parallel).  Triangulated in Blender."""
        assert lo[1:] == hi[1:], name
        outer, holes = clean_ring(outer), [clean_ring(h) for h in holes]
        vol = (poly_area(outer) - sum(poly_area(h) for h in holes)) * (hi[0] - lo[0])
        self.objects.append(dict(name=name, coll=coll, mat=mat, props=props, plate=dict(
            outer=outer, holes=holes, lo=tuple(lo), hi=tuple(hi), volume=vol)))

    def named(self, prefix):
        return [o for o in self.objects if o['name'].startswith(prefix)]

    def volume(self, prefix):
        return sum(o['mesh'].volume() for o in self.named(prefix) if 'mesh' in o)


class Span:
    """Consecutive collinear chain Lines (a block run and its poured legs) as
    one band, with the openings of all of them in its s."""

    def __init__(self, m, lines):
        self.lids = [ln.id for ln in lines]
        g = m.geo[lines[0].id]
        self.off, L = {}, 0.0
        for ln in lines:
            self.off[ln.id] = L
            L += m.geo[ln.id]['L']
        a, b = m.face_s(lines[0].id, 1.0)[0], m.face_s(lines[-1].id, 1.0)[1]
        self.band = Band(g['p0'], g['u'], 0.0, L, a, b - m.geo[lines[-1].id]['L'])
        self.name = max(lines, key=lambda ln: m.geo[ln.id]['L']).id
        self.ops = []                          # frame rough openings (s0, s1, sill, head)
        self.pens = []
        for o in m.openings:
            if o.run in self.off:
                k = self.off[o.run]
                if o.kind in ('penetration', 'round'):
                    self.pens.append(o.id)
                else:
                    s0, s1 = m.ro_s[o.id]
                    self.ops.append((s0 + k, s1 + k, o.sill or 0.0, m.frame_head(o)))


def spans(m):
    """The chain as [Span | Arc]."""
    out, cur = [], []
    for e in [*m.chain, None]:
        if isinstance(e, Line):
            cur.append(e)
            continue
        if cur:
            out.append(Span(m, cur))
            cur = []
        if isinstance(e, Arc):
            out.append(e)
    return out


def line_band(m, lid):
    L = m.geo[lid]['L']
    a, b = m.face_s(lid, 1.0)
    return Band(m.geo[lid]['p0'], m.geo[lid]['u'], 0.0, L, a, b - L)


def arc_solid(m, aid, n0, n1, lo, hi):
    k = max(12, int(m.by_id[aid].sweep / 3))
    z = lambda lev, p: m.tie_top(p) if lev == TOP else lev
    out, inn = gen_cmu2.arc_pts(m, aid, n0, k), gen_cmu2.arc_pts(m, aid, n1, k)
    ring = out + inn[::-1]
    return prism(ring, lo, (lambda p: z(hi, p)) if hi == TOP else hi)


def minus(a, b, cuts, tol=0.5):
    """Interval (a, b) less the intervals cuts, slivers dropped."""
    out = [(a, b)]
    for c, d in cuts:
        out = [iv for x, y in out for iv in ((x, min(y, c)), (max(x, d), y)) if iv[1] > iv[0]]
    return [(x, y) for x, y in out if y - x > tol]


# --------------------------------------------------------------------------
def cutters(sc):
    """Round openings and penetrations: cylinders Blender subtracts from
    every wall layer they pass through."""
    m = sc.m
    for o in m.openings:
        if o.kind in ('penetration', 'round'):
            s0, s1 = m.op_s[o.id]
            z = (o.sill + o.head) / 2 if o.kind == 'round' else m.pen_z(o)
            p, q = m.pt(o.run, (s0 + s1) / 2, -ENV - 3), m.pt(o.run, (s0 + s1) / 2, m.t_in + 3)
            r = (s1 - s0) / 2
            me = tube((*p, z), (*q, z), r, 64 if o.kind == 'round' else 32)
            sc.cutters[o.id] = dict(run=o.run, s=(s0 + s1) / 2, z=z, r=r,
                                    verts=me.verts, faces=me.faces)


def hits(sc, lid, s0, s1, z0, z1):
    """Cutter that touches the box (run lid), or None."""
    for k, c in sc.cutters.items():
        if c['run'] == lid:
            ds = max(s0 - c['s'], 0, c['s'] - s1)
            dz = max(z0 - c['z'], 0, c['z'] - z1)
            if math.hypot(ds, dz) < c['r']:
                return k
    return None


def masonry(sc, recess=0.25):
    """Every block of every course (Model.course_pieces, the layout the
    elevations draw), its mortar, the lintels and the poured fills."""
    m = sc.m
    J = JOINT
    for ln in m.lines:
        if ln.mat != 'CMU':
            continue
        lid, L = ln.id, m.geo[ln.id]['L']
        band = line_band(m, lid)
        cells = [(i * MOD, min((i + 1) * MOD, L)) for i in range(math.ceil(L / MOD - 1e-9))]
        tops = [m.cmu_top(lid, (a + b) / 2) for a, b in cells]
        block, mortar, fill, cut = Mesh(), Mesh(), Mesh(), {}
        count = 0

        def put(kind, s0, s1, n0, n1, z0, z1):
            b = box(band, s0, s1, n0, n1, z0, z1)
            k = hits(sc, lid, s0, s1, z0, z1)
            if k:                                 # apart: only these get the boolean
                cut.setdefault((k, kind), Mesh()).join(b)
            else:
                (block if kind == 'block' else mortar).join(b)
        for z0 in range(0, int(max(tops)), int(MOD)):
            gone = []                             # no block here in this course
            for i, ((a, b), t) in enumerate(zip(cells, tops)):
                if t < z0 + MOD - 1e-6:           # under the stepped tie beam
                    gone.append((-MOD if i == 0 else a, b + (MOD if i == len(cells) - 1 else 0)))
            gone += [(b['s0'], b['s1']) for b in m.beam_lintels
                     if b['run'] == lid and z0 >= b['bottom'] - 1e-6]
            lint = [(li['s0'] - J, li['s1'] + J) for li in m.lintels
                    if li['run'] == lid and abs(li['bottom'] - z0) < 1e-6]
            for pc in m.course_pieces(lid, z0):
                bodies = sorted(b for u in pc.units for b in minus(*u.body, gone + lint))
                count += len(bodies)
                for b0, b1 in bodies:
                    put('block', b0, b1, 0.0, m.t, z0 + J, z0 + MOD)
                    put('mortar', b0, b1, recess, m.t - recess, z0, z0 + J)
                for (_, a1), (b0, _) in zip(bodies, bodies[1:]):
                    if 0.01 < b0 - a1 < 2 * J:
                        put('mortar', a1, b0, recess, m.t - recess, z0, z0 + MOD)
                # a course stopping at a corner: the joint against the other wall
                if bodies and pc.k0 == 'corner' and pc.s0 > -TOL_C and (
                        pc.s0 > TOL_C or m._corner_turn(ln, 'start') == 'L'):
                    b0 = bodies[0][0]
                    put('mortar', b0 - J, b0, recess, m.t - recess, z0, z0 + MOD)
                if bodies and pc.k1 == 'corner' and pc.s1 < L + TOL_C and (
                        pc.s1 < L - TOL_C or m._corner_turn(ln, 'end') == 'L'):
                    b1 = bodies[-1][1]
                    put('mortar', b1, b1 + J, recess, m.t - recess, z0, z0 + MOD)
                for a, b in pc.cip:
                    for c0, c1 in minus(a, b, gone + lint, 0.02):
                        fill.join(box(band, c0, c1, 0.0, m.t, z0, z0 + MOD))
        sc.add(f'CMU {lid}', M_, 'block', block, run=lid, blocks=count, length_in=L,
               source=ln.name)
        sc.add(f'Mortar {lid}', M_, 'mortar', mortar, run=lid)
        for (k, kind), me in cut.items():
            sc.add(f'{"CMU" if kind == "block" else "Mortar"} {lid} cut at {k}', M_, kind, me,
                   cut=[k], run=lid)
        sc.add(f'CIP fill {lid}', C, 'concrete', fill, run=lid)
        # tie beam: from the stepped block top (or the head it forms) to the roof
        beams = [(b['s0'], b['s1'], b['bottom']) for b in m.beam_lintels if b['run'] == lid]

        def col(s):
            for a, b, z in beams:
                if a < s < b:
                    return [(z, TOP)]
            return [(m.cmu_top(lid, s), TOP)]
        k = [c for c in sc.cutters if sc.cutters[c]['run'] == lid]
        k = [c for c in k if sc.cutters[c]['z'] + sc.cutters[c]['r'] > m.cmu_top(lid, sc.cutters[c]['s'])]
        sc.add(f'Tie beam {lid}', C, 'tie', extrude(
            band, 0.0, m.t, col, [c for ab in cells for c in ab] + [s for b in beams for s in b[:2]],
            plane=m.tie_top), cut=k, run=lid)
    for li in m.lintels:
        n, over = li['notch'], [x for x in li['notches']]
        sc.add(f'Lintel {li["id"]}', M_, 'lintel', extrude(
            Band(m.geo[li['run']]['p0'], m.geo[li['run']]['u'], li['s0'], li['s1']), 0.0, m.t,
            lambda s: [(li['bottom'] + (n if any(a < s < b for a, b in over) else 0.0),
                        li['bottom'] + design.LINTEL_H)], [s for ab in over for s in ab]),
            over=', '.join(li['over']), run=li['run'])
    for o in m.openings:                          # poured piers and jambs
        for a, b in m.cip_s[o.id]:
            j0, j1 = m.op_s[o.id]
            sc.add(f'Poured jamb {o.id} {"start" if a < (j0 + j1) / 2 else "end"}', C, 'concrete',
                   extrude(Band(m.geo[o.run]['p0'], m.geo[o.run]['u'], a, b), 0.0, m.t,
                           lambda s: [(0.0, m.frame_head(o) if j0 < s < j1 else o.head)],
                           [j0, j1]), opening=o.id)


def cast_walls(sc):
    """Arcs, and the poured legs that meet at each sharp corner."""
    m = sc.m
    for i, e in enumerate(m.chain):
        if isinstance(e, Arc):
            sc.add(f'CIP wall {e.id}', C, 'concrete', arc_solid(m, e.id, 0.0, m.t, 0.0, TOP),
                   smooth=True, radius_in=e.r, sweep_deg=e.sweep, source=e.name)
        elif isinstance(e, Corner) and gen_cmu2._cip_corner(m, e):
            me = Mesh()
            for lid in gen_cmu2._cip_corner(m, e):
                me.join(extrude(line_band(m, lid), 0.0, m.t, lambda s: [(0.0, TOP)],
                                plane=m.tie_top))
            sc.add(f'CIP corner {e.id}', C, 'concrete', me, source=e.name)


def entry_beam(sc):
    """The CIP beam over the entry recess and its finish: the front face's foam and
    EIFS run on flush from WN and B; EIFS on the soffit and the back."""
    m, q = sc.m, gen_cmu2.entry_beam(sc.m)
    rect = lambda a, b, x0=q['x0'] + ENV, x1=q['x1'] - ENV: [(x0, a), (x1, a), (x1, b), (x0, b)]
    y0, y1, z, st = q['y0'], q['y1'], q['z'], design.EIFS_T
    sc.add('Entry beam', C, 'tie', prism(rect(y0, y1, q['x0'], q['x1']), z, m.tie_top),
           clear_in=q['clear'], depth_in=q['depth'][0], status='EOR to size and reinforce')
    sc.add('Insulation entry beam', E_, 'foam', prism(rect(y1, y1 + design.INSUL_T), z, m.tie_top))
    me = prism(rect(y1 + design.INSUL_T, y1 + ENV), z, m.tie_top)
    me.join(prism(rect(y0 - st, y0), z, m.tie_top))
    me.join(prism(rect(y0 - st, y1 + ENV), z - st, z))
    sc.add('EIFS entry beam', E_, 'eifs', me)


def notch_beam(sc):
    """The CIP beam over the notch and its finish: foam and EIFS on the S face,
    flush with the office S wall; EIFS on the soffit and the back."""
    m, q = sc.m, gen_cmu2.notch_beam(sc.m)
    y0, y1, z, st, end = q['y0'], q['y1'], q['z'], design.EIFS_T, q['end']
    w = q['x0'] + ENV                              # OE's EIFS face
    strip = lambda a, b: [(w, a), (end(a, -ENV), a), (end(b, -ENV), b), (w, b)]
    sc.add('Notch beam', B_, 'tie', prism(q['pts'], z, m.tie_top),
           clear_in=q['clear'], depth_in=q['depth'][1], status='EOR to size and reinforce')
    sc.add('Insulation notch beam', E_, 'foam',
           prism(strip(y0 - design.INSUL_T, y0), z, m.tie_top))
    me = prism(strip(y0 - ENV, y0 - design.INSUL_T), z, m.tie_top)
    me.join(prism(strip(y1, y1 + st), z, m.tie_top))
    me.join(prism(strip(y0 - ENV, y1 + st), z - st, z))
    sc.add('EIFS notch beam', E_, 'eifs', me)


def polyline_bands(pts):
    """[(Band, s at its start)] of a polyline, mitred at the bends; s runs on
    along the whole polyline."""
    legs = []
    for a, b in zip(pts, pts[1:]):
        L = math.dist(a, b)
        legs.append((a, ((b[0] - a[0]) / L, (b[1] - a[1]) / L), L))
    out, cum = [], 0.0
    turn = lambda u, v: math.tan(math.atan2(u[0] * v[1] - u[1] * v[0],
                                            u[0] * v[0] + u[1] * v[1]) / 2)
    for i, (a, u, L) in enumerate(legs):
        m0 = -turn(legs[i - 1][1], u) if i else 0.0
        m1 = turn(u, legs[i + 1][1]) if i + 1 < len(legs) else 0.0
        out.append(Band(add(a, u, -cum), u, cum, cum + L, m0, m1))
        cum += L
    return out


def foundation(sc):
    m, A = sc.m, ASSUMED
    # monolithic slab: the thickened edge under the wall (up to FF) and inside
    # it (up to the slab's underside), one pour with the slab
    edge, haunch = Mesh(), Mesh()
    for e in spans(m):
        for me, n0, n1, z0, z1 in ((edge, 0.0, m.t, -design.EDGE_D, 0.0),
                                   (haunch, m.t, design.EDGE_W, -design.EDGE_D, -gs.SLAB_T)):
            me.join(arc_solid(m, e.id, n0, n1, z0, z1) if isinstance(e, Arc) else
                    extrude(e.band, n0, n1, lambda s: [(z0, z1)]))
    sc.add('Slab edge', F, 'concrete', edge, width_in=design.EDGE_W)
    sc.add('Slab edge, inside the wall', F, 'concrete', haunch)
    me = Mesh()
    w = design.BEARING_FTG_W / 2
    for b in polyline_bands(gen_cmu2.bearing_line(m)):
        me.join(extrude(b, -w, w, lambda s: [(-gs.SLAB_T - design.BEARING_FTG_D, -gs.SLAB_T)]))
    sc.add('Bearing-wall footing', F, 'concrete', me, width_in=design.BEARING_FTG_W)
    # slab, with the curbless shower's sloped floor and trench drain
    f = gs.shower_facts(m)
    ring, e = f['ring'], f['pts'][1]
    k = gs.SHOWER_PITCH / 12
    dx, dy = f['down']
    fall = (k * (dx * e[0] + dy * e[1]), -k * dx, -k * dy)     # z = -pitch x run
    low = (fall[0] - gs.TOP_T - gs.SLAB_T, *fall[1:])
    sc.plate('Slab on grade', F, 'slab', gen_cmu2.offset_outline(m, m.t), (-gs.SLAB_T, 0, 0),
             (0, 0, 0), [ring])
    x0, y0, x1, y1 = f['trench']
    tr = [(x0 + 0.1, y0), (x1 - 0.1 - (y1 - y0) * 0.6, y0), (x1 - 0.1, y1), (x0 + 0.1, y1)]
    sc.plate('Shower floor', F, 'slab', ring, low, fall, [tr], pitch_in_per_ft=gs.SHOWER_PITCH)
    sc.plate('Shower trench drain', F, 'steel', tr, (fall[0] - 2.75, *fall[1:]),
             (fall[0] - 0.1, *fall[1:]))


PAINT_T = 0.03                                 # the limewash's thickness in the model


def envelope(sc):
    """Foam, EIFS and the limewash inside (drawn PAINT_T thick), cut at the frame openings."""
    m = sc.m
    t = m.t
    ends = []                                     # partition ends butting a wall
    for p in design.PARTITIONS:
        if p.status != 'removed':
            for q, r in ((p.pts[0], p.pts[1]), (p.pts[-1], p.pts[-2])):
                d = math.dist(q, r)
                ends.append((q, ((q[0] - r[0]) / d, (q[1] - r[1]) / d), p.t / 2))
    for name, mat, n0, n1 in (('Insulation', 'foam', -design.INSUL_T, 0.0),
                              ('EIFS', 'eifs', -ENV, -design.INSUL_T),
                              ('Interior limewash', 'limewash', t, t + PAINT_T)):
        # foam and EIFS run down past FF, to 6" above grade (A-301)
        base = 0.0 if name == 'Interior limewash' else gen_section.FOAM_STOP - design.FF_GRADE
        for e in spans(m):
            if isinstance(e, Arc):
                sc.add(f'{name} {e.id}', E_, mat, arc_solid(m, e.id, n0, n1, base, TOP), smooth=True)
                continue
            # the entry beam runs through WR's and NB's foam and EIFS to the block
            if name == 'Interior limewash' and e.name in ('WN', 'WR'):
                continue                           # bare CMU behind the WH panel
            # likewise the notch beam through OE's and BD's
            thru = []
            for q, walls in ((gen_cmu2.entry_beam(m), design.ENTRY_BEAM['ends']),
                             (gen_cmu2.notch_beam(m), ('OE', 'BD'))):
                if e.name not in walls:
                    continue
                xw = q['x0'] if e.name == walls[0] else None
                pts = ([(xw, q['y0']), (xw, q['y1'])] if xw is not None else
                       q['pts'][1:3] if 'pts' in q else
                       [(q['x1'], q['y0']), (q['x1'], q['y1'])])
                sy = sorted((p[0] - e.band.o[0]) * e.band.u[0]
                            + (p[1] - e.band.o[1]) * e.band.u[1] for p in pts)
                thru.append((*sy, q['z'], TOP))
            holes = list(e.ops) + (thru if name != 'Interior limewash' else [])
            r = design.EIFS_T                # EIFS returns into the reveals, over the foam
            wide = [(a - r, b + r, z0 - r if z0 > 0 else z0, z1 + r) for a, b, z0, z1 in e.ops]
            wide_i = wide + thru
            if name == 'Insulation':
                holes = wide_i
            if name == 'Interior limewash':
                b = e.band
                if e.name == 'W':                  # the same, N of P-WH's kitchen face
                    wh = gf.part_by_id('P-WH')
                    holes.append((wh.pts[0][1] - wh.t / 2 - b.o[1], b.s1 + t, 0.0, TOP))
                for q, u, h in ends:
                    w = (q[0] - b.o[0], q[1] - b.o[1])
                    s, n = w[0] * b.u[0] + w[1] * b.u[1], w[0] * b.n[0] + w[1] * b.n[1]
                    if (abs(n - t) < 0.5 and u[0] * b.n[0] + u[1] * b.n[1] < -0.99
                            and -t < s < b.s1 + t):
                        holes.append((s - h, s + h, 0.0, TOP))
            sc.add(f'{name} {e.name}', E_, mat, extrude(e.band, n0, n1, lambda s: [(base, TOP)],
                                                        holes=holes, plane=m.tie_top), cut=e.pens)
            if name == 'EIFS':
                me = Mesh()
                for (a, b, z0, z1), (c, d, y0, y1) in zip(e.ops, wide):
                    me.join(extrude(Band(e.band.o, e.band.u, c, d), n1, 0.0, lambda s: [(y0, y1)],
                                    holes=[(a, b, z0, z1)]))
                sc.add(f'EIFS reveals {e.name}', E_, mat, me)


def high_walls(sc):
    """The ceiling's limewash on the block above the coves (CMU2-23), drawn PAINT_T thick.  The plywood there stays clear."""
    m, k = sc.m, 12
    for name, wall, s0, s1, _z in gs.strip_runs(m):
        if not gs.COVE_FRONT[name] or wall not in m.geo:
            continue                                  # no cove there now, or a frame wall
        g, me = m.geo[wall], Mesh()
        b, n = Band(g['p0'], g['u'], s0, s1), m.t + PAINT_T
        o = lambda s, e: add(add(b.o, b.u, s), b.n, n + e)
        lo = lambda pt: m.tie_top(pt) - gs.STRIP_DROP   # its foot follows the cove's top, up the slope
        for i in range(k):
            a, c = (s0 + (s1 - s0) * j / k for j in (i, i + 1))
            me.join(prism([o(a, 0), o(c, 0), o(c, PAINT_T), o(a, PAINT_T)], lo, m.tie_top))
        sc.add(f'High wall limewash {name}', E_, 'limewash_high', me)


def shower_walls(sc):
    """The shower's tile and the bath paint above it, Ghiaccio (CMU2-23): the W wall from the angled corner, the N wall, and
    the bath / bedroom wall to the shower's edge."""
    m, f, tl = sc.m, gs.shower_facts(sc.m), gs.shower_tile(sc.m)
    x, yN = f['ring'][0][0], f['yF']
    y0 = min(q[1] for q in gen_cmu2.offset_outline(m, m.t) if abs(q[0] - x) < 0.05)
    c, e = f['ring'][3], f['ring'][4]
    top, t = sum(tl['top']) / 2, 0.375
    for i, (p, q) in enumerate((((x, y0), (x, yN)), ((x, yN), c), (c, e)), 1):
        L = math.dist(p, q)
        n = ((q[1] - p[1]) / L, -(q[0] - p[0]) / L)      # into the room: right of p -> q
        slab = lambda w: [p, q, add(q, n, w), add(p, n, w)]
        sc.add(f'Shower tile {i}', E_, 'white', prism(slab(t), tl['low'], top), courses=tl['courses'])
        sc.add(f'Shower paint {i}', E_, 'limewash_high', prism(slab(2 * PAINT_T), top, m.tie_top))


def roof(sc):
    m = sc.m
    ring = gen_cmu2.roof_outline(m)
    a = m.tie_top((0.0, 0.0))
    c = design.ROOF_SLOPE
    pl = lambda dz: (a + dz, 0.0, c)
    g, h, t = (q for _n, q in design.ROOF_LAYERS)
    room = gen_cmu2.offset_outline(m, m.t_in)
    z = g + h                                     # underside of the plywood
    # ceiling and foam in one piece: on site they stop at the bearing wall and the rafters
    sc.plate('Roof gypsum ceiling', R, 'limewash_high', room, pl(0), pl(g), thickness_in=g)
    sc.plate('Roof foam', R, 'eps', room, pl(z - design.ROOF_FOAM), pl(z), thickness_in=design.ROOF_FOAM)
    sc.plate('Roof soffit', R, 'eifs', ring, pl(g - design.SOFFIT_T), pl(g), [gen_cmu2.offset_outline(m, -ENV)],
             thickness_in=design.SOFFIT_T)
    w = design.RAFTER_W / 2
    lift = lambda dz: lambda p: m.tie_top(p) + dz
    wood = Mesh()
    for r_ in st_.rafters(m):
        for x, piece in ((r_['x'], r_['n']), (r_['xs'], r_['s'])):
            if piece:
                wood.join(prism([(x - w, piece[0]), (x + w, piece[0]), (x + w, piece[1]), (x - w, piece[1])],
                                lift(g), lift(z)))
    sc.add('Roof rafters', R, 'stud', wood, spacing_in=design.RAFTER_OC)
    sc.plate('Roof edge 2x10', R, 'stud', ring, pl(g), pl(z), [gen_cmu2.offset_pline(
        [ring[-1]] + ring + [ring[0]], -design.RAFTER_W)[1:-1]])
    sc.plate('Roof plywood', R, 'plywood', ring, pl(z), pl(z + t), thickness_in=t)
    z += t
    sc.plate('Roof metal pan', R, 'metal', ring, pl(z), pl(z + 0.05))
    k = clean_ring(ring)                          # clockwise: outside is on the left
    k = k if sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(k, k[1:] + k[:1])) < 0 else k[::-1]
    edge = []
    for p, q, w in zip(k[-1:] + k[:-1], k, k[1:] + k[:1]):
        edge.append(gen_cmu2.offset_pline([p, q, w], ASSUMED['edge_metal'])[1])
    sc.plate('Roof edge metal', R, 'metal', edge, pl(0), pl(z + 0.05), [ring])
    seams, w = Mesh(), ASSUMED['seam_w'] / 2
    top = lambda dz: lambda p: m.tie_top(p) + dz
    for x, y0, y1 in gen_roof.seam_lines(ring):
        seams.join(prism([(x - w, y0), (x + w, y0), (x + w, y1), (x - w, y1)],
                         top(z + 0.05), top(z + design.ROOF_SEAM)))
    sc.add('Standing seams', R, 'metal', seams, spacing_in=gen_roof.SEAM_OC)
    gutters(sc)


def gutters(sc):
    """The gutter (three legs, two end caps) and its downspout (gen_cmu2.gutter)."""
    g, q, t = gen_cmu2.gutter(sc.m), design.GUTTER, 0.1
    rows = [gen_cmu2.offset_pline(g['pts'], x) for x in (2 * t, 3 * t, q['w'] - t, q['w'])]
    me = Mesh()
    for i, leg in enumerate(g['legs']):
        a, b, L = leg['a'], leg['b'], leg['L']
        u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
        lip = lambda p: leg['za'] + (leg['zb'] - leg['za']) * ((p[0] - a[0]) * u[0] + (p[1] - a[1]) * u[1]) / L
        at = lambda dz: lambda p: lip(p) + dz
        for r0, r1, lo, hi in ((0, 1, -q['h'], 0), (2, 3, -q['h'], 0), (1, 2, -q['h'], t - q['h'])):
            me.join(prism([rows[r0][i], rows[r0][i + 1], rows[r1][i + 1], rows[r1][i]], at(lo), at(hi)))
        for k, s in ((i, 1), (i + 1, -1)):
            if k in (0, 3):                                 # an end cap
                p0, p1 = rows[1][k], rows[2][k]
                me.join(prism([p0, p1, add(p1, u, s * t), add(p0, u, s * t)], at(t - q['h']), at(0)))
    sc.add('Gutter', R, 'metal', me, fall_in_per_ft=q['fall'])
    # the round PVC downspout, painted; each piece runs on into its elbow
    p, r = [(*c, z) for c, z in g['ds']['path']], q['od'] / 2
    n, (tip, zt), z0 = g['ds']['n'], g['ds']['foot'], -design.FF_GRADE    # its foot and splash block, until the later pipe (X-5)
    p = [(*p[0][:2], g['ds']['zp'])] + p[1:] + [(*tip, zt)]
    dirs = [[(b[i] - a[i]) / math.dist(a, b) for i in range(3)] for a, b in zip(p, p[1:])]
    ext = [0.0] + [r * math.tan(math.acos(sum(x * y for x, y in zip(e, f))) / 2) for e, f in zip(dirs, dirs[1:])] + [0.0]
    me = Mesh()
    for i, (a, b, e) in enumerate(zip(p, p[1:], dirs)):
        me.join(tube([a[k] - e[k] * ext[i] for k in range(3)], [b[k] + e[k] * ext[i + 1] for k in range(3)], r))
    arms, env = Mesh(), design.INSUL_T + design.EIFS_T      # what carries the run under the eave (CMU2-21)
    for s in q['run']['brackets']:
        z = gen_cmu2.downspout_z(sc.m, s) - r
        c = [sc.m.pt('S2', s + i, -env - j) for i, j in ((-0.8, 0), (0.8, 0), (0.8, q['run']['arm']), (-0.8, q['run']['arm']))]
        arms.join(prism(c, z - 1.6, z))
    sc.add('Downspout arms', R, 'steel', arms)
    sc.add('Splash block', R, 'concrete', prism(g['ds']['block'], z0, z0 + q['foot']['block'][2]))
    sc.add('Downspout', R, 'eifs', me, pipe='4 in. PVC, Schedule 40')
    sc.add('Gutter outlet', R, 'metal', prism(
        [add(add(p[0][:2], g['ds']['u'], i * q['outlet'][1] / 2), n, j * q['outlet'][0] / 2)
         for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))], g['ds']['zp'], g['ds']['path'][0][1]))


# --------------------------------------------------------------------------
def partition_bands(m):
    """{partition id: [Band]}, each s as the doors are given (along the
    polyline from its first point), mitred where two partitions meet end to
    end at an angle (the bearing line's bend)."""
    live = [p for p in design.PARTITIONS if p.status != 'removed']
    out = {p.id: polyline_bands(p.pts) for p in live}
    for p in live:
        for q in live:
            a, b = out[p.id][-1], out[q.id][0]
            if p is q or math.dist(p.pts[-1], q.pts[0]) > 3.0 or p.t != q.t:
                continue
            cr = a.u[0] * b.u[1] - a.u[1] * b.u[0]
            if abs(cr) < 0.05:
                continue
            x = gen_cmu2._line_x(p.pts[-1], a.u, q.pts[0], b.u)
            k = math.tan(math.atan2(cr, a.u[0] * b.u[0] + a.u[1] * b.u[1]) / 2)
            a.s1, a.m1 = (x[0] - a.o[0]) * a.u[0] + (x[1] - a.o[1]) * a.u[1], k
            b.s0, b.m0 = (x[0] - b.o[0]) * b.u[0] + (x[1] - b.o[1]) * b.u[1], -k
    return out


def leaf(sc, name, hinge, u, nrm, w, h, t, angle, z0=0.5, lite=None, mat='door', **props):
    """Door leaf as its own object, origin on the hinge: closed along u with
    its face on the hinge line and its body away from nrm, the side it
    swings to; then turned angle degrees that way.  lite: (x0, x1, z0, z1)
    of a glass panel, from the hinge and the floor."""
    side = 1 if u[0] * nrm[1] - u[1] * nrm[0] > 0 else -1
    if lite:
        band = Band((0.0, 0.0), u, 0.0, w)                    # its n runs to the right of u
        n0, n1 = sorted((0.0, side * t))
        sc.add(name, O, mat, extrude(band, n0, n1, lambda s: [(z0, z0 + h)], holes=[lite]),
               origin=(*hinge, 0.0), rot=side * angle, **props)
        c = (n0 + n1) / 2
        sc.add(f'{name} glass', O, 'glass', box(band, lite[0], lite[1], c - 0.5, c + 0.5, *lite[2:]),
               origin=(*hinge, 0.0), rot=side * angle)
        return
    q = [(0, 0), (w, 0), (w, -side * t), (0, -side * t)]
    pts = [(u[0] * x - u[1] * y, u[1] * x + u[0] * y) for x, y in q]
    sc.add(name, O, mat, prism(pts, z0, z0 + h), origin=(*hinge, 0.0), rot=side * angle, **props)


def partitions(sc, open_deg):
    m, A = sc.m, ASSUMED
    bands = partition_bands(m)
    swings = {(d['part'], d['door']): d for d in design.DOOR_SWINGS}
    for p in design.PARTITIONS:
        if p.id not in bands:
            continue
        holes = []
        h, ply = p.t / 2, design.PLY_T
        for i, (d0, d1) in enumerate(sorted(p.doors)):
            ds = swings.get((p.id, i), {})
            barn = ds.get('kind') == 'barn'
            e = 0.0 if barn else design.DOOR_RO_EXTRA / 2
            later = ds.get('later')                     # framed opening only, the owner's strips in it
            ro_h = design.BARN['ro_h'] if barn else design.CLOSET_RO_H if later else A['int_door_ro_h']
            holes.append((d0 - e, d1 + e, 0.0, ro_h))
            b = next(b for b in bands[p.id] if b.s0 - 1e-6 <= d0 and d1 <= b.s1 + 1e-6)
            H, tag = A['int_door_h'], f'{p.id} door {i + 1}'
            jt = 1.0 if not barn else design.BARN['jamb']
            if later:
                jt = design.CLOSET_STRIP
            lap = 0.0 if later else 0.25
            sc.add(f'{"Strips" if later else "Frame"} {tag}', O, 'plywood' if later else 'frame', extrude(
                Band(b.o, b.u, d0 - e, d1 + e), -h - lap, h + lap,
                lambda s: [(0.0, ro_h)],
                holes=[(d0 - e + jt, d1 + e - jt, 0.0, design.BARN['opening'][1] if barn else ro_h - jt)]))
            if not ds or later:
                continue
            c0, u = gf.part_at(p, d0)
            nrm = gf.side_normal(u, ds['side'])
            if barn:
                bd, f = design.BARN, gf.barn_door()             # t -> s: the opening's N edge is d0
                sg, so = 1 if ds['side'] == 'R' else -1, d0 - design.MB_DOOR[0]
                part = lambda t, n, z: box(b, t[0] + so, t[1] + so, *sorted(sg * (h + q) for q in n), *z)
                sc.add(f'Door {tag} (barn, parked)', O, 'door', part(f['open'], f['n_slab'], f['z_slab']))
                sc.add(f'Barn door board {tag}', O, 'stud', part(f['board'], (0.0, bd['board'][0]), bd['board'][1:]))
                zt, th = f['z_track'], bd['track']['h'] / 2
                sc.add(f'Barn door track {tag}', O, 'steel', part(f['track'], f['n_track'], (zt - th, zt + th)))
                n1 = f['n_slab'][1]
                for i, t_ in enumerate((f['open'][0] + 5.0, f['open'][1] - 5.0)):    # hangers, from the kit
                    sc.add(f'Barn door hanger {tag} {i + 1}', O, 'steel',
                           part((t_ - 1.0, t_ + 1.0), (n1, n1 + 0.25), (f['z_slab'][1] - 6.0, zt + 3.5)))
                    sc.add(f'Barn door wheel {tag} {i + 1}', O, 'steel',
                           part((t_ - 1.3, t_ + 1.3), (f['n_track'][0] - 0.25, n1), (zt + th, zt + th + 2.6)))
                continue
            for k, (hinge, tip, _) in enumerate(gf.part_door_swing(ds, 0, 0)):
                toward = 1 if (ds['hinge'] == 0 or (ds['hinge'] == 'pair' and k == 0)) else -1
                leaf(sc, f'Door {tag}' + (f' leaf {k + 1}' if ds['hinge'] == 'pair' else ''),
                     hinge, (u[0] * toward, u[1] * toward), nrm, math.dist(hinge, tip), H, 1.375, open_deg,
                     {1: gs.D5_GAP, 0: gs.D4_GAP}[i] if p.id == 'P-KIT-S' else 0.5,   # half bath, laundry
                     partition=p.id)
        cove = []
        if p.id == design.COVE['part']:           # hidden space, then the open cove over its shelf
            f = gs.cove_facts()
            cove = [(*f['s'], *f['z_hid']), (*f['s'], *f['z_cove'])]
            b = next(b for b in bands[p.id] if b.s0 < f['s'][0] and f['s'][1] < b.s1)
            sc.add('Cove panel, removable', P_, 'plywood', box(
                b, f['s'][0] + 0.125, f['s'][1] - 0.125, -h, ply - h,
                f['z_hid'][0] + 0.125, f['z_hid'][1] - 0.125))
            bk, z0, z1 = design.COVE['back']
            sc.add('Cove 2x10, grab-bar blocking', P_, 'stud', box(b, *f['s'], h - ply - bk, h - ply, z0, z1))
        for nm, mat, n0, n1 in (('studs', 'stud', ply - h, h - ply), ('plywood L', 'plywood', -h, ply - h),
                                ('plywood R', 'plywood', h - ply, h)):
            me = Mesh()
            if p.panel and nm == 'plywood L':     # unfinished behind the panel
                continue
            hs = holes + ([(*p.panel, 0.0, p.panel_h)] if p.panel and nm != 'plywood R' else [])
            hs = hs + (cove if nm != 'plywood R' else [])
            for b in bands[p.id]:
                me.join(extrude(b, n0, n1, lambda s: [(0.0, TOP)], plane=m.tie_top,
                                holes=[(a, c, z0, z1) for a, c, z0, z1 in hs
                                       if b.s0 < (a + c) / 2 < b.s1]))
            sc.add(f'{p.id} {nm}', P_, mat, me, note=p.note,
                   bearing=p.id in design.BEARING_WALLS)


def openings(sc):
    """Windows (frame flush with the exterior block face, W1 centred in the wall; mullions as the
    schedule's operation) and the two outside doors, closed."""
    m, A = sc.m, ASSUMED
    fd, fw = A['window_frame_d'], A['window_frame_w']
    c = design.W1_CTR                             # granite on flat stainless bars (A-302)
    it = next(q for q in m.items if q.label.startswith('W1 counter'))
    s0, s1 = m.item_span(it)
    counters = [(it, (s0, s1), c['top'])]
    g = m.geo[it.run]
    b = Band(g['p0'], g['u'], 0, 1)
    sc.add('W1 counter slab', X, 'granite', box(b, s0 + c['joint'], s1 - c['joint'], it.n0, it.n1,
                                                      c['top'] - c['stone'], c['top']))
    me = Mesh()
    for s in c['bar_s']:
        me.join(box(b, s0 + s - c['bar_w'] / 2, s0 + s + c['bar_w'] / 2, *c['bar_n'], c['sill'], c['sill'] + c['bar_t']))
    sc.add('W1 counter bars', X, 'steel', me)
    for o in m.openings:
        if o.kind == 'penetration':
            continue
        r0, r1 = m.ro_s[o.id]
        g = m.geo[o.run]
        base = Band(g['p0'], g['u'], 0.0, 1.0)
        head, sill = m.frame_head(o), o.sill or 0.0
        if o.kind == 'round':
            c, r = (r0 + r1) / 2, (r1 - r0) / 2 - 0.25
            z = (sill + head) / 2
            P = lambda n: (*m.pt(o.run, c, n), z)
            sc.add(f'Window {o.id} frame', O, 'frame', tube(P(0), P(fd), r, 64, r - fw), smooth=True)
            sc.add(f'Window {o.id} glass', O, 'glass', tube(P(1.2), P(2.0), r - fw, 64), smooth=True)
            continue
        if o.kind == 'window':
            for it, (a, b), z in counters:       # the counter runs through over the sill
                if it.run == o.run and a < (r0 + r1) / 2 < b and sill <= z < head:
                    sill = z
            s0, s1, z0, z1 = r0 + 0.25, r1 - 0.25, sill + 0.25, head - 0.25
            typ, bars = gs.WINDOWS[o.id][1], []
            gs.window_glyph(typ, lambda fx, fz: s1 - fx * (s1 - s0),     # left to right from outside
                            lambda pts, kind: bars.append(pts[0]) if kind in ('mull', 'meet') else None)
            edge = [s0, *sorted(bars), s1]
            lites = [(a + (fw if i == 0 else fw / 2), b - (fw if i == len(edge) - 2 else fw / 2),
                      z0 + fw, z1 - fw) for i, (a, b) in enumerate(zip(edge, edge[1:]))]
            nw = design.W1_WIN['n'] if o.id == 'W1' else 0.0       # W1 is centred in the wall
            sc.add(f'Window {o.id} frame', O, 'white' if o.id == 'W1' else 'frame', extrude(
                Band(g['p0'], g['u'], s0, s1), nw, nw + fd, lambda s: [(z0, z1)], holes=lites),
                type=typ, width_in=s1 - s0, height_in=z1 - z0)
            me = Mesh()
            for a, b, c, e in lites:
                me.join(box(base, a, b, nw + 1.2, nw + 2.0, c, e))
            sc.add(f'Window {o.id} glass', O, 'glass', me)
            continue
        out = o.swing == 'out'
        n0, n1 = (-ENV, 3.0) if out else (2.0, m.t)
        w = o.leaf or r1 - r0 - 2.5
        j = (r1 - r0 - w) / 2
        sc.add(f'Door {o.id} frame', O, 'frame', extrude(
            Band(g['p0'], g['u'], r0, r1), n0, n1, lambda s: [(0.0, head)],
            holes=[(r0 + j, r1 - j, 0.0, head - 1.5)]))
        hinge_s, tw = (r0 + j, 1) if o.hinge_end() == 'start' else (r1 - j, -1)
        sg = -1 if out else 1
        g_ = gs.door_lite(o, r0, r1)
        leaf(sc, f'Door {o.id}', m.pt(o.run, hinge_s, n0 if out else n1),
             (g['u'][0] * tw, g['u'][1] * tw), (g['n'][0] * sg, g['n'][1] * sg),
             w, 80.0, 1.75, 0.0, mat='door_paint', lite=g_ and (*sorted((v - hinge_s) * tw for v in g_[:2]), *g_[2:]),
             swing=f'{o.hand} {o.swing}swing')


# --------------------------------------------------------------------------
def fixture_solids(fx):
    """[(material, kind, args)] massing of a fixture in its own frame (x
    across, y out from its back).  Plan sizes are design.FIXTURES'; heights
    are design's where given (toilet, sinks), typical otherwise."""
    k, w, d = fx['kind'], fx['w'], fx['d']
    hw = w / 2
    b = lambda mat, x0, y0, x1, y1, z0, z1: (mat, gf.rect(x0, y0, x1, y1), z0, z1)
    c = lambda mat, x, y, r, z0, z1: (mat, gf.ellipse(x, y, r, r), z0, z1)
    legs = lambda mat, z, i=2.0, s=0.8: [c(mat, x, y, s, 0, z) for x in (-hw + i, hw - i)
                                         for y in (i, d - i)]
    if k == 'worktable':
        h, (bh, bt), (lx, ly), z = fx['h'], fx['splash'], fx['legs'], fx['shelf']
        return [b('steel', -hw, 0, hw, d, h - 1.5, h), b('steel', -hw, 0, hw, bt, h, h + bh),
                b('steel', -hw + lx, ly, hw - lx, d - ly, z, z + 1)] + [
            c('steel', x, y, fx['leg'] / 2, 0, h - 1.5) for x in (-hw + lx, hw - lx) for y in (ly, d - ly)]
    if k == 'shelving':               # posts, shelves at even heights
        r, t, z0, n = fx['post'] / 2, fx['shelf_t'], fx['z0'], fx['n']
        step = (fx['h'] - 1.0 - t - z0) / (n - 1)
        return [b('steel', -hw + 2 * r, 2 * r, hw - 2 * r, d - 2 * r, z0 + i * step, z0 + i * step + t)
                for i in range(n)] + [c('steel', x, y, r, 0, fx['h']) for x in (-hw + r, hw - r) for y in (r, d - r)]
    if k == 'ref':
        y0, s = fx['gap'] + fx['case_d'], 1 if fx['hinge'] == 'left' else -1      # handles' side
        xa, xb = sorted((s * (hw - 1), s * (hw - 2.2)))
        return [b('steel', -hw, fx['gap'], hw, y0, 0, fx['case_h']),
                b('steel', -hw, y0, hw, d, 2, 27.5), b('steel', -hw, y0, hw, d, 28, fx['h']),
                b('dark', xa, d, xb, d + fx['handle'], 32, 60),
                b('dark', -hw + 2, d, hw - 2, d + fx['handle'], 24, 25.2)]
    if k == 'counter':                # a top on two end panels, open below
        return [b('wood', -hw, 0, hw, d, 34.5, 36), b('wood', -hw, 0, -hw + 0.75, d - 2, 0, 34.5),
                b('wood', hw - 0.75, 0, hw, d - 2, 0, 34.5)]
    if k in ('washer', 'dryer'):      # LG, brushed black steel, on its storage pedestal
        ph = design.PEDESTAL['h']
        out = [b('dark', -hw, 0, hw, design.PEDESTAL['d'], 0, ph - 0.25), b('dark', -hw, 0, hw, d, ph, fx['h'])]
        if k == 'dryer':              # its 4" duct, port to wall (x + is north on wall W)
            x, z, gap = design.DRYER_PORT['north'], design.DRYER_VENT['z'], fx['at'][3]
            out.append(b('steel', x - 2, -gap, x + 2, 0, z - 2, z + 2))
        return out
    if k == 'dw':
        q, y0 = design.ICE, fx['gap']     # the ice maker, without its legs; its door and grille face the room
        return [b('steel', -q['w'] / 2, y0, q['w'] / 2, y0 + q['d'] - 0.4, 0, q['h']),
                b('dark', -q['w'] / 2 + 1.5, y0 + q['d'] - 0.4, q['w'] / 2 - 1.5, y0 + q['d'], 2, 9)]
    if k in ('cab', 'range'):
        h = {'range': fx.get('h')}.get(k, 36)
        out = [b('wood' if k == 'cab' else 'steel' if k == 'range' else 'white',
                 -hw, fx.get('gap', 0), hw, d, 0, h)]
        if k == 'range':
            out += [c('dark', x - hw, y, dia / 2, h, h + 0.06) for x, y, dia in fx['elements']]
            out.append(b('dark', -hw + 2, d, hw - 2, d + fx['handle'], 28.5, 29.7))
        return out
    if k == 'sink1':
        bl, x0 = fx['bowl'], -hw + 1.5
        x1, y0, y1 = x0 + bl, 3.0, 3.0 + bl
        return [b('steel', -hw, 0, x0, d, 35.5, 37), b('steel', x1, 0, hw, d, 35.5, 37),
                b('steel', x0, 0, x1, y0, 35.5, 37), b('steel', x0, y1, x1, d, 35.5, 37),
                b('steel', -hw, 0, hw, 1.5, 37, 43), b('steel', x0 - 0.2, y0 - 0.2, x1 + 0.2, y1 + 0.2, 20.5, 20.7),
                b('steel', x0 - 0.2, y0 - 0.2, x0, y1 + 0.2, 20.7, 35.5), b('steel', x1, y0 - 0.2, x1 + 0.2, y1 + 0.2, 20.7, 35.5),
                b('steel', x0, y0 - 0.2, x1, y0, 20.7, 35.5), b('steel', x0, y1, x1, y1 + 0.2, 20.7, 35.5)] + legs('steel', 35.5)
    if k == 'lav' and fx['style'] == 'pedestal':
        px, pw, p0, p1 = fx['ped']
        bx, by, bw, bd = fx['bowl']
        return [('white', gf.pedestal_rim(fx), fx['h'] - 6.5, fx['h']),
                ('white', gf.rrect(px - hw - pw / 2, p0, px - hw + pw / 2, p1, 1.2), 0, fx['h'] - 6.5),
                ('grey', gf.ellipse(bx - hw, by, bw / 2, bd / 2), fx['h'], fx['h'] + 0.06),
                c('steel', fx['faucet'][0] - hw, fx['faucet'][1], 0.7, fx['h'], fx['h'] + 6)]
    if k == 'lav':
        bx, by, dia = fx['bowl']
        return [('white', gf.offset_rim(fx), fx['rim'] - fx['h'], fx['rim']),
                c('grey', bx - hw, by, dia / 2, fx['rim'], fx['rim'] + 0.06),
                c('steel', fx['faucet'][0] - hw, fx['faucet'][1], 0.7, fx['rim'], fx['rim'] + 6)]
    if k == 'toilet':
        fw_, fl = fx['foot']
        y0, rz, td, h = fx['tank_d'] - 1.1, fx['rim_z'], fx['tank_d'], fx['h']
        return [('white', gf.rrect(-fw_ / 2, y0, fw_ / 2, y0 + fl, 3), 0, rz - 6),
                ('white', gf.toilet_seat(fx, 0.6), rz - 6, rz), ('white', gf.toilet_seat(fx), rz, rz + fx['seat']),
                b('white', -fw_ / 2, 1.2, fw_ / 2, td + 5, rz - 6, rz - 0.5),
                b('white', -hw + 0.4, 0.4, hw - 0.4, td - 0.4, fx['tank_z'], h - 1.5),
                b('white', -hw, 0, hw, td, h - 1.5, h)]
    if k == 'bed':
        mw, ml = fx['mattress']
        e = (d - ml) / 2
        pw = (mw - 8) / 2
        return [b('wood', -hw, 0, hw, e - 0.1, 0, 50), b('wood', -hw, d - e + 0.1, hw, d, 0, 32),
                b('wood', -hw + 1, e - 0.1, hw - 1, d - e + 0.1, 6, 14), b('fabric', -mw / 2, e, mw / 2, e + ml, 14, 26)] + [
                ('white', gf.rrect(x, e + 3, x + pw, e + 15, 3), 26, 30) for x in (-mw / 2 + 3, 1)]
    if k == 'daybed':
        bk, fr = fx['back'], fx['front']
        ml = fx['mattress'][1]
        a = (w - ml) / 2
        x0 = -ml / 2 + 2 if fx.get('pillow', 1) < 0 else ml / 2 - 17
        return [b('wood', -hw, 0, hw, bk, 0, 36), b('wood', -hw, bk, -hw + a, d, 0, 30),
                b('wood', hw - a, bk, hw, d, 0, 30), b('wood', -hw + a, bk, hw - a, d, 6, 12),
                b('fabric', -ml / 2, bk, ml / 2, d - fr, 12, 20), ('white', gf.rrect(x0, bk + 3, x0 + 15, d - fr - 3, 3), 20, 24)]
    if k in ('sofa', 'armchair'):
        sw, sd = fx['seat']
        a, bk = max((w - sw) / 2, 0.4), d - sd
        arm, back = (25, 31) if k == 'sofa' else (17, 38)
        return [('fabric', gf.rrect(-hw, 0, hw, bk, 3), 3, back), b('fabric', -hw, bk, -hw + a, d, 3, arm),
                b('fabric', hw - a, bk, hw, d, 3, arm)] + [
                b('fabric', -sw / 2 + sw * i / fx.get('seats', 1) + 0.2, bk, -sw / 2 + sw * (i + 1) / fx.get('seats', 1) - 0.2, d, 3, 16.5)
                for i in range(fx.get('seats', 1))]
    if k == 'ottoman':
        return [('fabric', gf.rrect(-hw, 0, hw, d, 2), 3, 16)]
    if k == 'table':
        return [c('wood', 0, d / 2, hw, 28.75, 30), c('wood', 0, d / 2, 2.5, 1, 28.75), c('wood', 0, d / 2, 12, 0, 1)]
    if k == 'chair':
        return [('wood', gf.rrect(-hw, 2, hw, d, 2), 17, 18), b('wood', -hw + 1, 0.5, hw - 1, 1.8, 0, 34)] + [
                c('wood', x, d - 2, 0.8, 0, 17) for x in (-hw + 2, hw - 2)]
    if k == 'desk':
        return [b('wood', -hw, 0, hw, d, 28.75, 30)] + legs('steel', 28.75)
    if k == 'deskchair':
        return [('fabric', gf.rrect(-hw * 0.7, 5, hw * 0.7, d - 1, 4), 16, 19), c('dark', 0, d / 2 + 2, 1.2, 2, 16),
                ('fabric', gf.rrect(-hw * 0.8, 2, hw * 0.8, 5, 1.4), 20, 38), c('dark', 0, d / 2 + 2, 10, 0, 2)]
    if k == 'wh':
        return [c('white', 0, d / 2, hw, 0, fx['h'])]
    if k == 'ms':
        return [b('white', -hw, 0, hw, d, ASSUMED['head_z'], ASSUMED['head_z'] + ASSUMED['head_h'])]
    return None


# envelope only (the fixtures inside it are drawn), or not an object
NOT_SOLID = ('clearance',)


def fixtures(sc):
    m = sc.m
    n = {}
    for fx in design.FIXTURES:
        k = fx['kind']
        if k in NOT_SOLID:
            continue
        n[k] = n.get(k, 0) + 1
        name = f'{k} {n[k]}'
        if k == 'shower':
            pp = fx['pipe']
            xa, xb = gf.pipe_ends(m)
            y, z, r = pp['y'], pp['z'], pp['od'] / 2
            hx, dia = pp['head']
            sc.add('Overhead shower pipe', X, 'steel', tube((xa, y, z), (xb, y, z), r), smooth=True)
            sc.add('Overhead shower head', X, 'steel', tube((hx, y, z - r - 1.5), (hx, y, z - r), dia / 2, 40)
                   .join(tube((hx, y, z - r), (hx, y, z - r + 0.4), 0.75)))
            continue
        o, f = gf.frame(m, fx)
        L = gf.Local(o, f)
        if k == 'arclamp':
            p, q = L(0, fx['d'] / 2), fx['to']
            me = tube((*p, 0), (*p, 1.5), fx['w'] / 2).join(tube((*p, 1.5), (*p, 70), 0.6))
            me.join(tube((*p, 70), (*q, 78), 0.5)).join(tube((*q, 70), (*q, 78), 4.2))
            sc.add(name, X, 'steel', me, smooth=True)
            continue
        parts = fixture_solids(fx)
        if parts is None:
            raise ValueError(f'no 3D form for fixture kind {k!r}: add it to fixture_solids')
        by = {}
        for mat, poly, z0, z1 in parts:
            by.setdefault(mat, Mesh()).join(prism(L.pts(poly), z0, z1))
        for mat, me in by.items():
            sc.add(name if len(by) == 1 else f'{name} {mat}', Q if k in ('ms', 'wh') else X, mat, me,
                   product=fx.get('name') or fx.get('label') or k)


def hpwh_ducts(sc):
    """The cove casing, and the ducts of a later heat pump water heater (gen_hpwh.routes, X-6):
    those are in their own collection, off in every view layer (CMU2-4)."""
    r, q = gen_hpwh.routes(sc.m), design.WH_DUCT
    note = 'X-6; hood and outlet heights scaled from the maker\'s drawings'
    rect = lambda x0, y0, x1, y1: [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    a, b, c, e = r['intake']
    ri, cx = r['ri'], r['cx']
    lap = lambda p, t, k: tuple(v + (w - v) * k / math.dist(p, t) for v, w in zip(p, t))
    sc.add('WH intake hood', LATER, 'steel', tube((cx, a[1], design.WH_LATER['h']), (cx, a[1], a[2]), 9.0), smooth=True, note=note)
    for i, (p, t) in enumerate(((a, b), (b, c), (c, e)), 1):
        p0 = lap(p, t, -ri) if i > 1 else p
        t0 = lap(t, p, -ri) if i < 3 else t
        sc.add(f'WH intake duct {i}', LATER, 'steel', tube(p0, t0, ri, 32), smooth=True, dia_in=q['dia'], note=note)
    ins, zx = r['ins'], r['zx']
    yb = r['yr'] + r['rd'] / 2 + ins                          # back of the riser's wrap
    hh, ha = r['h'] / 2 + ins, r['ha'] / 2 + ins
    sc.add('WH exhaust boot', LATER, 'steel', tube((cx, r['back'], q['outlet_z']), (cx, r['yr'], q['outlet_z']), 5.0, 32), note=note)
    top = lambda p: zx(p[1]) + ha
    sc.add('WH exhaust riser', LATER, 'foam', prism(rect(cx - r['rw'] / 2 - ins, yb - r['rd'] - 2 * ins, cx + r['rw'] / 2 + ins, yb),
                                               q['outlet_z'] - 6.0, lambda p: zx(p[1]) - ha), size='18 x 5 + 1 in. wrap', note=note)
    sc.add('WH exhaust leg W', LATER, 'foam', prism(rect(r['xw'] + r['wa'] + ins, yb - r['wa'] - 2 * ins, cx + r['rw'] / 2 + ins, yb),
                                               lambda p: zx(p[1]) - ha, top), size='9 x 10-1/2 + 1 in. wrap', note=note)
    # the duct: full size in the cove, a taper in P-WH, narrower and higher in the alcove
    xw, xe, xa = r['xw'] - ins, r['xw'] + r['w'] + ins, r['xw'] + r['wa'] + ins
    (g0, g1), (t0, t1), x0, xf = r['out_y'], r['taper_y'], r['w_face'], r['front']
    at = [(g0 - ins, xe, hh), (t0, xe, hh), (t1, xa, ha), (yb, xa, ha)]
    rings = [[(xw, y, zx(y) - h_), (x_, y, zx(y) - h_), (x_, y, zx(y) + h_), (xw, y, zx(y) + h_)] for y, x_, h_ in at]
    me = Mesh()
    me.face(rings[0])
    me.face(rings[-1][::-1])
    for lo, hi in zip(rings, rings[1:]):
        for i in range(4):
            j = (i + 1) % 4
            me.face([lo[j], lo[i], hi[i], hi[j]])
    sc.add('WH exhaust duct', LATER, 'foam', me, size='11-1/2 x 8 + 1 in. wrap; 9 x 10-1/2 in the alcove', note=note)
    # its grille in the cove's front, along the slope: neck, frame, blades tilted up
    e, k = r['h'] / 2, math.tan(math.radians(q['aim'][1]))
    slab = lambda x_, x2, a_, b_, lo, hi: prism(rect(x_, a_, x2, b_), lambda p: zx(p[1]) + lo, lambda p: zx(p[1]) + hi)
    me = slab(xf, xf + 0.5, g0 - 1, g1 + 1, e, e + 1)
    me.join(slab(xf, xf + 0.5, g0 - 1, g1 + 1, -e - 1, -e))
    me.join(slab(xf, xf + 0.5, g0 - 1, g0, -e, e))
    me.join(slab(xf, xf + 0.5, g1, g1 + 1, -e, e))
    for i in range(1, 8):
        c_ = -e + i * r['h'] / 8
        tilt = lambda p, c_=c_: zx(p[1]) + c_ + (p[0] - xf) * k
        me.join(prism(rect(xf - 0.8, g0, xf + 0.5, g1), lambda p: tilt(p) - 0.04, lambda p: tilt(p) + 0.04))
    sc.add('WH exhaust grille', LATER, 'aluminum', me, size=f'30 x 8 in., blades {q["aim"][1]:g} deg up, {q["aim"][0]:g} deg N of E', note=note)
    # water lines in the cove, on the wall behind the duct, and the kitchen drop's chase
    zb = lambda y: r['cove_bot'](y)
    c0, c1 = r['cove_y']
    for k_, (x, z, q_) in gen_hpwh.water(sc.m).items():
        sc.add(f'Water {k_} in the cove', Q, 'foam', tube((x, c0 + 0.5, z(c0 + 0.5)), (x, c1, z(c1)), q_, 24), smooth=True,
               note='R-6 foam' if k_ in 'HR' else '1/2 in. foam')
    w_, d_ = design.WATER_CHASE
    ch = design.WATER_CHASE_S
    sc.add('Kitchen water chase', Q, 'white', prism(rect(x0, ch, x0 + d_, ch + w_), lambda p: 36.0, lambda p: zb(p[1])),
           note='H + C, M-103')
    # cove casing in the kitchen: bottom, top and front, 1/2" plywood (the grille comes later)
    ct = lambda p: r['ceil'](p[1]) - gs.STRIP_DROP
    lo = lambda p: zb(p[1])
    me = prism(rect(xf - 0.5, c0, xf, c1), lo, ct)
    me.join(prism(rect(x0, c0, xf - 0.5, c1), lo, lambda p: lo(p) + 0.5))
    me.join(prism(rect(x0, c0, xf - 0.5, c1), lambda p: ct(p) - 0.5, ct))
    sc.add('WH duct cove', Q, 'wood', me, note='kitchen W wall; the owner\'s later LED strip goes on its front edge (X-7)')


def equipment(sc):
    hpwh_ducts(sc)
    m, A = sc.m, ASSUMED
    for it in m.items:
        s0, s1 = m.item_span(it)
        g = m.geo[it.run]
        b = Band(g['p0'], g['u'], 0.0, 1.0)
        if it.id == 'ERV':
            f, h = gs.erv_hang_facts(m), design.ERV_HANG
            sc.add('ERV', Q, 'white', box(b, s0, s1, *f['unit'], *h['unit']), note=it.note)
            (l0, l1), lt = f['ledger'], h['t']
            wood = [box(b, l0, l1, a, a + lt, *h['rail']) for a in (f['face'], f['clo'][0] - lt)]
            wood += [box(b, r - lt / 2, r + lt / 2, f['face'] + lt, f['clo'][0] - lt, *h['rail']) for r in f['rails']]
            rails = wood[0]
            for w_ in wood[1:]:
                rails = rails.join(w_)
            sc.add('ERV rails', Q, 'wood', rails, note='ledgers on S2 and P-CLO, two rails; M-101')
        elif it.id == 'SHWR':
            f, L = gs.shower_piping(m), m.geo['NE']['L']      # its supply, down the wall from the overhead pipe
            q = [(*m.pt('NE', L - s, -ENV - 1.0), z_) for s, z_ in f['ext']]
            sc.add('Rinse station supply', Q, 'steel', tube(q[0], q[1], 0.45).join(tube(q[1], q[2], 0.45)), smooth=True)
            hose_bibb(sc, 'Hose bibb, rinse station', 'NE', L - gs.XSHOWER_S, gs.rinse_z(m))
    for no, run, s in (('HB-1', 'W', gs.hb1_s()), ('HB-2', 'S2', gs.hb2_s(m))):
        hose_bibb(sc, f'Hose bibb {no}', run, s, gs.HB_Z)
    g = m.geo['E']
    b = Band(g['p0'], g['u'], 0.0, 1.0)
    n1 = -ENV - gs.ODU_STANDOFF
    n0 = n1 - gs.ODU_D
    z = A['grade']
    for name, serves, s0, s1 in gs.odus(m):
        sc.add(name, Q, 'white', box(b, s0, s1, n0, n1, z + A['odu_pad'], z + A['odu_top']), serves=serves)
        sc.add(f'{name} pad', Q, 'concrete', box(b, s0 - 2, s1 + 2, n0 - 2, n1 + 2, z, z + A['odu_pad']))
    sc.add('Emergency disconnect', Q, 'steel', box(b, gs.EMERG_S - gs.EMERG_W / 2, gs.EMERG_S + gs.EMERG_W / 2,
                                                   -ENV - gs.EMERG_D, -ENV, z + 44, z + 64))


def hose_bibb(sc, name, run, s, z):
    """A hose bibb on the finished wall: body, vacuum breaker and handle; z = its centre AFF."""
    at = lambda n, z_: (*sc.m.pt(run, s, -ENV - n), z_)
    sc.add(name, Q, 'steel', tube(at(0.0, z), at(3.0, z), 0.5).join(tube(at(3.0, z + 0.4), at(3.0, z - 2.6), 0.65)).join(
        tube(at(3.2, z + 0.6), at(3.2, z + 1.0), 1.1)), smooth=True)


def site(sc):
    m, A = sc.m, ASSUMED
    P = gen_site.Placement(m)
    parcel = [P.inv(q) for q in (gen_site.LINE_TOP, gen_site.LINE_BOT, gen_site.BOT_LEFT, gen_site.TL_251)]
    g = A['grade']
    sc.plate('Ground (survey parcel)', S, 'grass', parcel, (g - 2, 0, 0), (g, 0, 0),
             [gen_cmu2.offset_outline(m, 0.0)])
    for q in gen_cmu2.door_slabs(m):              # the door slabs and their thickened edges
        a, b, c = q['plane']
        nm, t = q['name'].lower(), a - design.DOOR_SLAB_T
        sc.plate(f'Door slab {nm}', S, 'broomed', q['pts'], (t, b, c), (a, b, c), area_sf=round(q['sf'], 1))
        sc.plate(f'Door slab edge {nm}', S, 'broomed', q['edge'], (a - design.DOOR_SLAB_EDGE[1], b, c), (t, b, c),
                 width_in=design.DOOR_SLAB_EDGE[0])


def build(m=None, open_deg=90.0, recess=0.25):
    m = m or Model(design)
    sc = Scene(m)
    cutters(sc)
    foundation(sc)
    masonry(sc, recess)
    cast_walls(sc)
    entry_beam(sc)
    notch_beam(sc)
    envelope(sc)
    high_walls(sc)
    shower_walls(sc)
    roof(sc)
    partitions(sc, open_deg)
    openings(sc)
    fixtures(sc)
    equipment(sc)
    site(sc)
    names = [o['name'] for o in sc.objects]
    assert len(set(names)) == len(names), 'duplicate object names'
    return sc
