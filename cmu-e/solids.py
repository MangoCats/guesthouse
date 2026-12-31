"""Closed solids for the 3D model, in plan inches, z = 0 at the finished floor.  Plain Python: gen_blend.py hands them to Blender."""
import math

TAU = 2 * math.pi


class Mesh:
    def __init__(self):
        self.verts, self.faces, self._ix = [], [], {}

    def v(self, p):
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

    def join(self, *others):
        for o in others:
            n = len(self.verts)                                       # each keeps its own points
            self.verts += o.verts
            self.faces += [[i + n for i in f] for f in o.faces]
        return self

    def volume(self):
        out = 0.0
        for f in self.faces:
            a = self.verts[f[0]]
            for i in range(1, len(f) - 1):
                b, c = self.verts[f[i]], self.verts[f[i + 1]]
                out += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6
        return out

    def open_edges(self):
        n = {}
        for f in self.faces:
            for a, b in zip(f, f[1:] + f[:1]):
                n[a, b] = n.get((a, b), 0) + 1
        return sum(1 for (a, b), k in n.items() if n.get((b, a), 0) != k)

    def moved(self, fn):
        """The same solid with every point put through fn; faces stay outward."""
        out = Mesh()
        out.verts, out.faces = [tuple(fn(p)) for p in self.verts], [list(f) for f in self.faces]
        if out.volume() < 0:
            out.faces = [f[::-1] for f in out.faces]
        return out


def poly_area(p):
    return abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(p, p[1:] + p[:1]))) / 2


def prism(poly, lo, hi):
    """Upright prism on a plan outline; lo, hi: a height, or a function of the plan point (a plane)."""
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


def box(x0, y0, x1, y1, z0, z1):
    x0, x1, y0, y1 = min(x0, x1), max(x0, x1), min(y0, y1), max(y0, y1)
    return prism([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], z0, z1)


def tube(p, q, r, n=20, r2=None):
    """A round bar from p to q; r2: its radius at q."""
    ax = [b - a for a, b in zip(p, q)]
    L = math.hypot(*ax)
    ax = [c / L for c in ax]
    ref = (0, 0, 1) if abs(ax[2]) < 0.9 else (1, 0, 0)
    cr = lambda a, b: (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    e1 = cr(ref, ax)
    k = math.hypot(*e1)
    e1 = [c / k for c in e1]
    e2 = cr(ax, e1)
    ring = lambda c, rr: [tuple(c[i] + rr * (math.cos(TAU * j / n) * e1[i] + math.sin(TAU * j / n) * e2[i]) for i in range(3)) for j in range(n)]
    a, b, me = ring(p, r), ring(q, r if r2 is None else r2), Mesh()
    me.face(a[::-1])
    me.face(b)
    for i in range(n):
        j = (i + 1) % n
        me.face([a[i], a[j], b[j], b[i]])
    return me


def pipe(pts, r, n=16):
    """Round bars through the points, with a ball-like overlap at the bends."""
    me = Mesh()
    for a, b in zip(pts, pts[1:]):
        L = math.dist(a, b)
        k = min(r * .6 / L, .4)
        me.join(tube(tuple(p - (q - p) * k for p, q in zip(a, b)), tuple(q + (q - p) * k for p, q in zip(a, b)), r, n))
    return me


def circle(cx, cy, r, n=64):
    return [(cx + r * math.cos(TAU * i / n), cy + r * math.sin(TAU * i / n)) for i in range(n)]


def oval(cx, cy, rx, ry, n=40):
    return [(cx + rx * math.cos(TAU * i / n), cy + ry * math.sin(TAU * i / n)) for i in range(n)]


def rrect(x0, y0, x1, y1, r, n=6):
    out = []
    for cx, cy, a in ((x1 - r, y1 - r, 0), (x0 + r, y1 - r, 1), (x0 + r, y0 + r, 2), (x1 - r, y0 + r, 3)):
        out += [(cx + r * math.cos((a + i / n) * math.pi / 2), cy + r * math.sin((a + i / n) * math.pi / 2)) for i in range(n + 1)]
    return out


def loft(rings):
    """A closed solid through plan outlines of the same number of points: [(outline, z)], from the bottom up."""
    me = Mesh()
    P = [[(*p, z) for p in o] for o, z in rings]
    me.face(P[0][::-1])
    me.face(P[-1])
    for a, b in zip(P, P[1:]):
        for i in range(len(a)):
            j = (i + 1) % len(a)
            me.face([a[i], a[j], b[j], b[i]])
    if me.volume() < 0:
        me.faces = [f[::-1] for f in me.faces]
    return me


def skin(rings):
    """A closed solid through rings of as many points (x, y, z) each, its two ends flat."""
    me = Mesh()
    me.face(rings[0][::-1])
    me.face(rings[-1])
    for a, b in zip(rings, rings[1:]):
        for i in range(len(a)):
            j = (i + 1) % len(a)
            me.face([a[i], a[j], b[j], b[i]])
    if me.volume() < 0:
        me.faces = [f[::-1] for f in me.faces]
    return me


def curve(pts, closed=False, n=4):
    """A smooth line through the points (Catmull-Rom), n steps from each to the next."""
    k, out = len(pts), []
    at = (lambda i: pts[i % k]) if closed else (lambda i: pts[max(0, min(k - 1, i))])
    for i in range(k if closed else k - 1):
        a, b, c, d = (at(i + j) for j in (-1, 0, 1, 2))
        for t in (j / n for j in range(n)):
            out.append(tuple(.5 * (2 * q + (r - p) * t + (2 * p - 5 * q + 4 * r - s) * t ** 2 + (3 * q - p - 3 * r + s) * t ** 3) for p, q, r, s in zip(a, b, c, d)))
    return out if closed else out + [tuple(pts[-1])]


def soft(x0, y0, x1, y1, z0, z1, r=2.0, puff=0.6, tilt=0.0, pivot=None):
    """A cushion: a box with round edges, its broad faces swollen by puff; tilt: degrees leaned back (toward y = 0) about pivot (y, z)."""
    c = [(a + b) / 2 for a, b in ((x0, x1), (y0, y1), (z0, z1))]
    h = [(b - a) / 2 for a, b in ((x0, x1), (y0, y1), (z0, z1))]
    r = min(r, *(v * 0.98 for v in h))
    ax = []
    for v in h:                                                       # grid lines, close together on the round edges
        e = [v - r + r * math.tan(math.pi / 16 * i) for i in range(5)]
        k = max(2, min(8, int(2 * (v - r) / 4) + 1))
        ax.append([-a for a in e[::-1]] + [-(v - r) + 2 * (v - r) * i / k for i in range(1, k)] + e)
    thin = h.index(min(h))
    ca, sa = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    py, pz = pivot or (c[1], z0)

    def put(p):
        q = [max(-(v - r), min(v - r, a)) for a, v in zip(p, h)]
        f = [a - b for a, b in zip(p, q)]
        L = math.hypot(*f)
        w = [b + (a * r / L if L > 1e-9 else 0) for a, b in zip(f, q)]
        u = [a / v for a, v in zip(w, h)]
        o = [i for i in range(3) if i != thin]
        w[thin] += puff * u[thin] * max(0.0, 1 - u[o[0]] ** 4) * max(0.0, 1 - u[o[1]] ** 4)
        x, y, z = (a + b for a, b in zip(w, c))
        y, z = y - py, z - pz
        return x, py + y * ca - z * sa, pz + y * sa + z * ca
    me = Mesh()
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
    return keep if len(keep) > 2 and poly_area(keep) > .02 else []


def tidy(pts):
    """An outline without repeated points or points on a straight line."""
    out, i = list(pts), 0
    while i < len(out) and len(out) > 3:
        a, b, c = out[i - 1], out[i], out[(i + 1) % len(out)]
        L = math.dist(a, c)
        if math.dist(a, b) < 1e-4 or L > 0 and abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / L < 1e-6:
            del out[i]
            i = max(i - 2, 0)
        else:
            i += 1
    return out


class Face:
    """An upright plane: s along u from o, z up, n across it, positive in the direction n."""

    def __init__(self, o, u, n):
        self.o, self.u, self.n = o, u, n

    def at(self, s, z, n):
        return self.o[0] + self.u[0] * s + self.n[0] * n, self.o[1] + self.u[1] * s + self.n[1] * n, z

    def slab(self, poly, n0, n1, back=None):
        """A solid on the outline [(s, z)] from n0 to n1; back: its outline at n0, if its sides slope."""
        a, b, me = [self.at(*p, n0) for p in back or poly], [self.at(*p, n1) for p in poly], Mesh()
        me.face(a[::-1])
        me.face(b)
        for i in range(len(a)):
            j = (i + 1) % len(a)
            me.face([a[i], a[j], b[j], b[i]])
        if me.volume() < 0:
            me.faces = [f[::-1] for f in me.faces]
        return me

    def box(self, s0, s1, z0, z1, n0, n1):
        return self.slab(rect(s0, s1, z0, z1), n0, n1)


def rect(s0, s1, z0, z1):
    return [(s0, z0), (s1, z0), (s1, z1), (s0, z1)]


class Scene:
    def __init__(self):
        self.objects, self.lights = [], []

    def add(self, name, coll, mat, *meshes, smooth=False, origin=None, rot=0.0, **props):
        me = Mesh().join(*meshes)
        if me.faces:
            self.objects.append(dict(name=name, coll=coll, mat=mat, verts=me.verts, faces=me.faces, smooth=smooth, origin=origin, rot=rot, props=props, mesh=me))

    def plate(self, name, coll, mat, outer, lo, hi, holes=(), face=None, **props):
        """An outline with holes, between the planes lo and hi, each (a, b, c): a + b p + c q.  Level, or on a Face (then p = s, q = z).
        Blender cuts it into triangles."""
        lo, hi = ((v, 0.0, 0.0) if not isinstance(v, tuple) else v for v in (lo, hi))
        assert lo[1:] == hi[1:] and hi[0] > lo[0], name
        outer, holes = tidy(outer), [tidy(h) for h in holes]
        f = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)) if face is None else ((*face.o, 0), (*face.u, 0), (0, 0, 1), (*face.n, 0))
        vol = (poly_area(outer) - sum(poly_area(h) for h in holes)) * (hi[0] - lo[0])
        self.objects.append(dict(name=name, coll=coll, mat=mat, smooth=False, props=props, plate=dict(outer=outer, holes=holes, lo=lo, hi=hi, volume=vol, frame=f)))

    def named(self, start):
        return [o for o in self.objects if o['name'].startswith(start)]
