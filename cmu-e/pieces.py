"""Fixtures, appliances and furniture as solids: piece(f) for an entry of design.FIXTURES.  Overall sizes are the design's; the shapes are plain stand-ins.

A piece's own frame: x across it, y out from its back, z up."""
import math

import design as d
from solids import Mesh, box, circle, loft, oval, pipe, prism, rrect, soft, tube


def leg(x, y, z0, z1, r0, r1, dx=0.0, dy=0.0, n=14):
    """A round leg, r0 at the floor and r1 at the top; its foot (dx, dy) out from its top."""
    return tube((x + dx, y + dy, z0), (x, y, z1), r0, n, r1)


def shelves(w, z, h, n, dep):
    """Wire shelving: four posts, n shelves of wires."""
    out = [tube((x, y, 0), (x, y, h), .5, 10) for x in (-w / 2 + .6, w / 2 - .6) for y in (.6, dep - .6)]
    for i in range(n):
        q = z + (h - 2 - z) * i / (n - 1)
        out += [box(-w / 2 + .6, y, w / 2 - .6, y + .3, q - .9, q) for y in (.45, dep - .75)] + [box(x, .6, x + .3, dep - .6, q - .9, q) for x in (-w / 2 + .45, w / 2 - .75)]
        k = max(3, int(w / 1.6))
        out += [box(-w / 2 + .6 + (w - 1.2) * j / k - .08, .6, -w / 2 + .6 + (w - 1.2) * j / k + .08, dep - .6, q - .2, q) for j in range(1, k)]
    return out


def shape(f):
    """[(material, [Mesh])] of a fixture in its own frame."""
    k, (x0, y0, x1, y1), face = f['kind'], f['box'], f['face']
    w, dep = (x1 - x0, y1 - y0) if face in 'NS' else (y1 - y0, x1 - x0)
    h = w / 2
    ring4 = lambda ix, iy: [(x, y) for x in (-h + ix, h - ix) for y in (iy, dep - iy)]
    if k == 'ref':
        H, y = d.REF['h'], dep - 3.2
        return [('grey', [box(-h, 0, h, y, 1, H - 1)]), ('steel', [box(-h, y + .15, h, dep - .4, 28.2, H), box(-h, y + .15, h, dep - .4, 2.5, 27.8)]),
                ('dark', [box(-h + .3, y - 1, h - .3, y + .1, 1, H - .5), pipe([(h - 3, dep + 1.6, 34), (h - 3, dep + 1.6, 60)], .45), box(-h + 3, dep + .8, h - 3, dep + 1.8, 24.4, 25.3)])]
    if k == 'counter':
        a, b = d.CTR['z']
        return [('wood', [box(-h, 0, h, dep, a, b), box(-h, 0, -h + .75, dep - 1, 0, a), box(h - .75, 0, h, dep - 1, 0, a), box(-h + .75, .2, h - .75, 1.0, a - 5, a)])]
    if k == 'ice':
        return []                                                     # later
    if k == 'ksink':
        q, b = d.KSINK, 18.0
        xa = -h + 1.5                                                 # the bowl at the S end, the drainboard at the right hand
        ya, z, r = 3.0, q['rim'] - 1.4, q['rim']
        top = [box(-h, 0, xa, dep, z, r), box(xa + b, 0, h, dep, z, r), box(xa, 0, xa + b, ya, z, r), box(xa, ya + b, xa + b, dep, z, r), box(-h, 0, h, 1.2, r, q['h'])]
        bowl = [box(xa - .2, ya - .2, xa + b + .2, ya + b + .2, 23.2, 23.4), box(xa - .2, ya - .2, xa, ya + b + .2, 23.4, z), box(xa + b, ya - .2, xa + b + .2, ya + b + .2, 23.4, z),
                box(xa, ya - .2, xa + b, ya, 23.4, z), box(xa, ya + b, xa + b, ya + b + .2, 23.4, z)]
        c = xa + b / 2
        tap = [tube((c - 4, 1.2, 40), (c - 4, 3.6, 40), 1.1), tube((c + 4, 1.2, 40), (c + 4, 3.6, 40), 1.1), box(c - 5, 2.4, c + 5, 4.2, 39.2, 40.8),
               pipe([(c, 3.4, 40.5), (c, 3.4, 47), (c, 6, 49.2), (c, 11, 49.2), (c, 13.5, 47)], .5), pipe([(c - 4, 3.6, 40), (c - 7.2, 5.6, 40.8)], .32), pipe([(c + 4, 3.6, 40), (c + 7.2, 5.6, 40.8)], .32)]
        return [('steel', top + bowl + [leg(x, y, 0, z, .7, .8) for x, y in ring4(2, 2.2)]), ('aluminum', tap), ('dark', [tube((c, ya + b / 2, 23.4), (c, ya + b / 2, 23.5), 1.7)])]
    if k == 'range':
        H = d.RANGE['h']
        return [('dark', [box(-h, 0, h, dep, H - .35, H), box(-h + 1.3, dep - 1.0, h - 1.3, dep - .3, 12, 27)]), ('steel', [box(-h, 0, h, dep - 1.2, 3, H - .4), box(-h + .1, dep - 1.2, h - .1, dep - .6, 8.6, 29.5), box(-h + .1, dep - 1.2, h - .1, dep - .6, 3, 8.2),
                box(-h, dep - 1.2, h, dep - .4, 30, H - .4), pipe([(-h + 2.5, dep + 1.2, 28), (h - 2.5, dep + 1.2, 28)], .4), box(-h + 2.4, dep - .8, -h + 2.9, dep + 1.2, 27.7, 28.3), box(h - 2.9, dep - .8, h - 2.4, dep + 1.2, 27.7, 28.3)]),
                ('grey', [prism(circle(x, y, r, 40), H, H + .03) for x, y, r in ((-5.4, 6.5, 3.3), (5.4, 6.5, 4.2), (-5.4, 16.2, 4.2), (5.4, 16.2, 3.3))] + [tube((x, dep - .4, 32.8), (x, dep + .5, 32.8), .75) for x in (-8, -4, 4, 8)])]
    if k == 'table':                                                  # stainless work tables
        H = 34.0
        return [('steel', [box(-h, 0, h, dep, H - 1.5, H), box(-h + 1.5, 1.5, h - 1.5, dep - 1.5, 10, 11)] + [leg(x, y, 0, H - 1.5, .8, .8) for x, y in ring4(1.9, 1.9)])]
    if k == 'shelves':
        out = [('steel', shelves(w, 6, 86 if f['id'] == 'SHELVES' else 74, 5, dep))]
        if f['id'] == 'LINEN':
            z = [6 + (74 - 8) * i / 4 for i in range(5)]
            st = [(-13, 1), (-2, 1), (9, 1), (-12, 2), (4, 2), (-13, 3), (-1, 3)]
            out.append(('sheet', [soft(x, 3, x + 9.5, 15.5, z[i] + j * 2.1, z[i] + 2.1 + j * 2.1, .9, .15) for n, (x, i) in enumerate(st) for j in range(3 + n % 2)]))
        return out
    if k == 'wh':
        r = d.WH['w'] / 2
        return [('white', [tube((0, r, 3), (0, r, d.WH['h']), r, 48)]), ('grey', [tube((0, r, .3), (0, r, 2.8), r + 1.5, 48), box(-3, 2 * r - .8, 3, 2 * r + .3, 14, 22), box(-3, 2 * r - .8, 3, 2 * r + .3, 40, 48)]),
                ('copper', [pipe([(x, r, d.WH['h']), (x, r, 90)], .45) for x in (-4, 4)])]
    if k in ('washer', 'dryer'):
        P, H = d.PEDESTAL['h'], d.PEDESTAL['h'] + d.WASHER['h']
        c = P + 21
        return [('dark', [box(-h, 0, h, dep - 1.5, 0, P - .2), box(-h, 0, h, dep - 1.5, P, H), box(-h + .3, dep - 1.5, h - .3, dep - .9, 1.5, P - 1.5)]),
                ('grey', [tube((0, dep - 1.5, c), (0, dep - .4, c), 10.6, 48), box(-h + 1, dep - 1.5, h - 1, dep - 1.2, H - 5.5, H - 1.2)]), ('dark_glass', [tube((0, dep - .4, c), (0, dep + .1, c), 8.6, 48)]),
                ('steel', [box(-6, dep - .9, 6, dep - .3, P - 4.5, P - 3.7), tube((9.5, dep - 1.4, H - 3.3), (9.5, dep - .5, H - 3.3), 1.3)])]
    if k == 'hbsink':
        z1, z0 = d.HB_SINK['rim'], d.HB_SINK['rim'] - d.HB_SINK['h']
        o = lambda i: rrect(-h + i, i * .5, h - i, dep - i, 3.0)
        rim = [(o(5), z0), (o(1.2), z0 + 2.5), (o(0), z0 + 4), (o(0), z1), (rrect(-h + 2.2, 5.0, h - 2.2, dep - 1.4, 2.5), z1), (rrect(-h + 4, 6.0, h - 4, dep - 3.0, 2.5), z1 - 3.2)]
        return [('white', [loft(rim)]), ('dark', [pipe([(0, 2.6, z1), (0, 2.6, z1 + 6.2)], .8), box(-.9, 2.2, .9, 7.8, z1 + 5.4, z1 + 6.4)]), ('steel', [pipe([(0, 9, z0), (0, 9, 18), (0, 1, 18)], .7)])]
    if k == 'mbsink':
        H = d.MB_SINK['h']
        o = lambda i: rrect(-h + i, i * .4, h - i, dep - i, 3.0)
        rim = [(o(4.5), H - 7), (o(1.0), H - 4), (o(0), H - 2.5), (o(0), H), (rrect(-h + 2.2, 4.4, h - 2.2, dep - 1.3, 2.4), H), (rrect(-h + 4.2, 5.4, h - 4.2, dep - 3.2, 2.0), H - 3.8)]
        return [('white', [loft(rim), loft([(rrect(-4.6, 1.5, 4.6, 10.5, 2), 0), (rrect(-3.2, 2, 3.2, 8.6, 1.8), 7), (rrect(-3.4, 1.8, 3.4, 9.2, 1.8), H - 6.6)])]),
                ('dark', [pipe([(0, 2.4, H), (0, 2.4, H + 6.2)], .8), box(-.9, 2.0, .9, 7.4, H + 5.4, H + 6.4)])]
    if k == 'wc':
        H, z = d.TOILET['h'], 16.4
        egg = lambda s, yb=0.0: [(x * s, (y - 18) * s + 18 + yb) for x, y in oval(0, 19.6, 7.1, 9.8, 44)]
        foot = [(rrect(-4.8, 6, 4.8, 23, 4, 10), 0), (rrect(-4.4, 7, 4.4, 22, 4, 10), 8)]
        body = [([(x * .62, (y - 18) * .72 + 17) for x, y in oval(0, 19.6, 7.1, 9.8, 44)], 6), (egg(.98), z - 2), (egg(1.0), z)]
        return [('white', [loft(foot), loft(body), box(-6.2, 4.5, 6.2, 11.5, 8, z), loft([(egg(1.0), z + .05), (egg(1.02), z + .9), (egg(.97), z + 1.7)]), box(-h + .3, .5, h - .3, 7.6, 15.5, H - 1.6), loft([(rrect(-h, 0, h, 8.1, 1.4), H - 1.5), (rrect(-h, 0, h, 8.1, 1.4), H - .3), (rrect(-h + .5, .4, h - .5, 7.7, 1.2), H)])]),
                ('steel', [tube((0, 4, H), (0, 4, H + .25), .9)])]
    if k == 'desk':
        return [('wood', [box(-h, 0, h, dep, 28.75, 30)]), ('dark', [box(x - .8, y - .8, x + .8, y + .8, 0, 28.75) for x, y in ring4(2, 2.5)] + [box(-h + 2, 2, h - 2, 3, 26, 28.7)])]
    if k == 'deskchair':
        c = dep / 2 + 1
        return [('fabric', [soft(-h * .78, 4, h * .78, dep - 1, 16, 19.5, 1.7, .4), soft(-h * .72, 1.6, h * .72, 4.6, 22, 39, 1.4, .3, tilt=6, pivot=(3, 22))]),
                ('dark', [leg(0, c, 2.5, 16.2, 1, 1), box(-1.2, 2.6, 1.2, 3.4, 15.5, 24), box(-1.2, 3, 1.2, c, 15.2, 16)] + [leg(0, c, 1.2, 3.4, .6, 1.1, 11.2 * math.cos(1.2566 * i), 11.2 * math.sin(1.2566 * i)) for i in range(5)]
                 + [tube((11.2 * math.cos(1.2566 * i), c + 11.2 * math.sin(1.2566 * i), 0), (11.2 * math.cos(1.2566 * i), c + 11.2 * math.sin(1.2566 * i), 2), 1) for i in range(5)])]
    if k == 'bed':
        mw, ml = 76.0, 80.0
        e = 6.0
        return [('wood', [box(-h, .6, h, 3.4, 0, 46), soft(-h, 0, h, 4, 44, 48, 1.4, 0), box(-mw / 2 - 2, 3.4, mw / 2 + 2, e + ml + 2, 7, 13)] + [box(x - 1.6, y - 1.6, x + 1.6, y + 1.6, 0, 7) for x in (-mw / 2, mw / 2) for y in (8, e + ml - 1)]),
                ('sheet', [soft(-mw / 2, e, mw / 2, e + ml, 13, 24.5, 2.5, .2)] + [soft(x, e + 2, x + 34, e + 19, 24, 30, 2.9, 1) for x in (-36, 2)]), ('fabric', [soft(-mw / 2 - 1.6, e + 24, mw / 2 + 1.6, e + ml + .8, 12.5, 26.4, 2.6, .8)])]
    if k == 'daybed':
        return [('wood', [box(-h, 0, h, 1.6, 6, 34), box(-h, 1.6, -h + 1.8, dep, 0, 28), box(h - 1.8, 1.6, h, dep, 0, 28), box(-h + 1.8, 1.6, h - 1.8, dep, 7, 12)]),
                ('fabric', [soft(-h + 2, 1.8, h - 2, dep - .6, 12, 20, 2, .3)]), ('sheet', [soft(-h + 4, 4, -h + 21, dep - 6, 19.5, 25.5, 2.6, .9), soft(h - 22, 3, h - 5, 9, 19.5, 34, 2.4, 1, tilt=10, pivot=(4, 20)), soft(-8, 3, 9, 9, 19.5, 34, 2.4, 1, tilt=10, pivot=(4, 20))])]
    if k == 'sofa':
        a, bk = 6.5, dep - 22.0
        sw = w - 2 * a
        out = [soft(-h, 1, h, dep - 1, 5.5, 11.5, 1.5, 0), soft(-h, 0, h, bk - 2.5, 5.5, 27, 2.2, .3), soft(-h, 0, -h + a, dep, 5.5, 22, 2.4, .4), soft(h - a, 0, h, dep, 5.5, 22, 2.4, .4)]
        for i in range(2):
            p, q = -sw / 2 + sw * i / 2 + .1, -sw / 2 + sw * (i + 1) / 2 - .1
            out += [soft(p, bk - 2.5, q, dep, 11.3, 16.8, 1.8, .8), soft(p + .2, bk - 2, q - .2, bk + 3.5, 16.2, 31, 2.4, 1.2, tilt=9, pivot=(bk, 16.5))]
        return [('fabric', out), ('wood', [leg(x, y, 0, 5.7, .6, .9) for x, y in ring4(3, 3)])]
    if k == 'armchair':
        s, bk = 11.5, dep - 22.0
        c = dep / 2 + 3
        return [('fabric', [soft(-s, bk - 4, s, dep, 9.5, 16.5, 2.4, .8), soft(-s, bk - 6, s, bk - .5, 15, 38, 2.6, 1, tilt=16, pivot=(bk - 3, 15))]), ('dark', [tube((0, c, 0), (0, c, 1), 11.5, 40), tube((0, c, 1), (0, c, 9.8), 1.4)])]
    if k == 'round':
        c = dep / 2
        return [('wood', [prism(circle(0, c, h, 72), 28.8, 30)]), ('dark', [tube((0, c, 1), (0, c, 28.8), 2), tube((0, c, 0), (0, c, 1), 12, 48), tube((0, c, 27.6), (0, c, 28.8), 8, 36)])]
    if k == 'chair':
        return [('wood', [soft(-h, 2, h, dep, 16.6, 18, .65, 0), *(leg(x, dep - 2.2, 0, 16.8, .55, .8, dy=.8) for x in (-h + 2, h - 2)), *(leg(x, 2.6, 0, 32.5, .6, .6, dy=-1.6) for x in (-h + 1.6, h - 1.6)),
                          soft(-h + .6, 1.8, h - .6, 3, 25.5, 32, .55, 0), soft(-h + 1.4, 2, h - 1.4, 2.8, 20.5, 22.3, .35, 0)])]
    raise KeyError(f"no 3D form for fixture kind '{k}'")


def piece(f):
    """[(material, Mesh)] of a fixture where it stands."""
    x0, y0, x1, y1 = f['box']
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    put = {'N': lambda p: (cx - p[0], y0 + p[1], p[2]), 'S': lambda p: (cx + p[0], y1 - p[1], p[2]), 'E': lambda p: (x0 + p[1], cy + p[0], p[2]), 'W': lambda p: (x1 - p[1], cy - p[0], p[2])}[f['face']]
    return [(mat, Mesh().join(*ms).moved(put)) for mat, ms in shape(f)]


def chairs():
    """The four chairs of the round table, pushed in."""
    x0, y0, x1, y1 = d.FIX['ROUND TABLE']['box']
    c, r = ((x0 + x1) / 2, (y0 + y1) / 2), (x1 - x0) / 2
    out = []
    for a in d.CHAIRS['angles']:
        t = math.radians(a)
        f = dict(id='CHAIR', kind='chair', box=(-9, 0, 9, 19), face='N')
        u = (math.cos(t), math.sin(t))                                # from the table outward; the chair's back is out there
        k = r + d.CHAIRS['out']
        put = lambda p, u=u, k=k: (c[0] + u[0] * (k - p[1]) - u[1] * p[0], c[1] + u[1] * (k - p[1]) + u[0] * p[0], p[2])
        out += [(mat, Mesh().join(*ms).moved(put)) for mat, ms in shape(f)]
    return out
