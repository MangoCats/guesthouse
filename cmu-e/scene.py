"""The house in 3D as it stands at move-in, built from design.py, model.py and services.py: build() returns a solids.Scene.  Plain Python; gen_blend.py draws it in Blender.

What may come after move-in (X-5) is not in it."""
import math

import design as d
import model as m
import pieces
import services as sv
from solids import Face, Mesh, Scene, box, circle, clip, pipe, poly_area, prism, rect, skin, soft, tidy, tube

COLLECTIONS = F, M, C, E, R, P, O, X, Q, S, V, U = (
    '01 Foundation', '02 Masonry', '03 Poured concrete', '04 Finishes on the walls', '05 Roof framing', '06 Inside walls', '07 Windows and doors',
    '08 Fixtures and furniture', '09 Equipment', '10 Site', '12 Roof covering and soffits', '13 Ceilings')      # 11: look.py's scenery
T, GL, NOW = d.WALL_T, -d.FF_GRADE, -d.FF_GROUND                     # the finished ground at the walls; today's ground
PAINT = 0.03                                                          # as drawn
RECESS = 0.25                                                         # the joints' depth
FRAME = dict(w=2.0, n=d.FRAME_AT, glass=0.5)                          # window frames: face, place in the wall from the block's outside face, glass.  Face and glass are not from the design
SHEET = 48.0                                                          # plywood sheets, upright, from each wall's start
CASING = dict(w=2.5, t=0.625, reveal=0.1875)
RISE = (1 + d.PITCH ** 2) ** 0.5
FASCIA = 6.5
PAVER = dict(size=12.0, t=2.25, joint=0.2)                            # the landing's pavers, as drawn: the owner picks them
under = lambda q: d.deck_under(q[0])
top_z = lambda q: d.roof_top(q[0])
steel_top = lambda q: d.deck_under(q[0]) + d.DECK * RISE


def face_of(w, inward=True):
    """A block wall's plane: n = 0 at the block's outside face."""
    k = -1 if inward else 1
    return Face(w.a, w.u, (w.n[0] * k, w.n[1] * k))


def openings(name):
    return [o for o in d.OPENINGS if o['wall'] == name]


def hole(o, by=0.0):
    if o['kind'] == 'round':
        return circle(o['s'] + o['w'] / 2, (o['sill'] + o['head']) / 2, o['w'] / 2 + by)
    return rect(o['s'] - by, o['e'] + by, m.sill_top(o['mark']) - (by if o['sill'] else 0), o['head'] + by)


def with_doors(outer, name, by=0.0):
    """(outline, holes) of a wall face whose bottom is at outer's lowest edge: a door is cut into the outline, the rest are holes."""
    holes = []
    for o in openings(name):
        if o['kind'] == 'door':
            z = min(q[1] for q in outer)
            i = next(i for i, q in enumerate(outer) if q[1] == z and outer[(i + 1) % len(outer)][1] == z)
            a, b = outer[i], outer[(i + 1) % len(outer)]
            cut = [(o['s'] - by, z), (o['s'] - by, o['head'] + by), (o['e'] + by, o['head'] + by), (o['e'] + by, z)]
            outer = outer[:i + 1] + (cut if a[0] < b[0] else cut[::-1]) + outer[i + 1:]
        else:
            holes.append(hole(o, by))
    return outer, holes


def inner_ends(w):
    """The part of a wall's inside face that shows: its first and last s."""
    i = m.WALLS.index(w)
    return (T if m.CONVEX[i] else -T), w.L - (T if m.CONVEX[(i + 1) % len(m.WALLS)] else -T)


def cut_course(name, p, q, z):
    """The pieces of the course at z between p and q, each with its top: under the granite counter the block is cut lower between the jambs."""
    low = [(o['s'], o['e'], m.sill_top(o['mark'])) for o in openings(name) if o['mark'] in d.BRACKETS and z < m.sill_top(o['mark']) < z + 8]
    xs = sorted({p, q} | {s for a, b, _ in low for s in (a, b) if p < s < q})
    return [(a, b, next((t for s, e, t in low if s < (a + b) / 2 < e), z + 8)) for a, b in zip(xs, xs[1:])]


def sleeve(f, c, r, n0, n1, t=.04):
    """The lining of a round opening in the wall f: middle c, radius r, t thick, from n0 to n1."""
    A, B, A2, B2 = ([f.at(*q, n) for q in circle(*c, r - k)] for k, n in ((0, n0), (0, n1), (t, n0), (t, n1)))
    me = Mesh()
    for j in range(len(A)):
        k = (j + 1) % len(A)
        for q in ((A[j], A[k], B[k], B[j]), (A2[k], A2[j], B2[j], B2[k]), (A[k], A[j], A2[j], A2[k]), (B[j], B[k], B2[k], B2[j])):
            me.face(list(q))
    if me.volume() < 0:
        me.faces = [q[::-1] for q in me.faces]
    return me


# ---------------------------------------------------------------- foundation, site
def within(poly, q):
    """The part of a convex outline inside the box q, or nothing."""
    for f in (lambda p: p[0] - q[0], lambda p: q[2] - p[0], lambda p: p[1] - q[1], lambda p: q[3] - p[1]):
        poly = poly and clip(poly, f)
    return poly


def raised_ground():
    """The ground raised beside the walls and the porch, but not at the landing: [(part, outline, its height at a plan point)].  The strip falls an inch, then it slopes down to today's."""
    rings, out, far = ((m.bank(0, 0), 0.0), (m.STRIP_RING, d.BANK['fall']), (m.BANK_RING, d.RAISE + .04)), [], 1e4
    x0, y0, x1, y1 = m.LANDING
    for part, (r0, f0), (r1, f1) in zip(('strip', 'slope'), rings, rings[1:]):
        for i, (a, b) in enumerate(zip(r0, r0[1:] + r0[:1])):
            o, L = (r1[i], r1[(i + 1) % len(r1)]), math.dist(a, b)
            off = lambda p, a=a, n=((b[1] - a[1]) / L, (a[0] - b[0]) / L): (p[0] - a[0]) * n[0] + (p[1] - a[1]) * n[1]
            z = lambda p, off=off, k=(f0 - f1) / off(o[0]), f0=f0: GL - f0 + k * off(p)
            quad = [a, b, o[1], o[0]]
            cut = within(quad, m.LANDING)
            for q in ((-far, -far, x0, far), (x1, -far, far, far), (x0, -far, x1, y0), (x0, y1, x1, far)) if cut else ((-far, -far, far, far),):
                if within(quad, q):
                    out.append((part, within(quad, q), z))
    return out


def foundation(sc):
    sh = d.FIX['SHOWER']['box']
    pit = [(sh[0], sh[1]), (sh[2], sh[1]), (sh[2], d.SHOWER['edge']), (sh[0], d.SHOWER['edge'])]
    sc.plate('Slab, polished', F, 'slab', m.OUT, -d.SLAB_T, 0.0, [pit], sheet='S-101')
    sc.plate('Slab edge', F, 'concrete', m.OUT, -d.EDGE_D, -d.SLAB_T - .01, [m.grow(m.OUT, -d.EDGE_W)], sheet='S-501')
    q, k = d.SHOWER, d.SHOWER['fall'] / 12
    (t0, t1), e = q['trench'], q['edge']
    lowest = -k * (e - t1)
    sc.add('Shower floor', F, 'slab', prism([(sh[0], t1), (sh[2], t1), (sh[2], e), (sh[0], e)], -4, lambda p: -k * (e - p[1]) - .02),
           prism([(sh[0], sh[1]), (sh[2], sh[1]), (sh[2], t0), (sh[0], t0)], -4, lambda p: lowest + k * (t0 - p[1])), sheet='A-501')
    n = int((sh[2] - sh[0]) / .5)
    sc.add('Shower trench drain', X, 'steel', box(sh[0], t0, sh[2], t1, -4, lowest - .35), box(sh[0], t0, sh[2], t0 + .3, lowest - .35, lowest - .02), box(sh[0], t1 - .3, sh[2], t1, lowest - .35, lowest - .02),
           *(box(sh[0] + (sh[2] - sh[0]) * i / n, t0 + .3, sh[0] + (sh[2] - sh[0]) * i / n + .28, t1 - .3, lowest - .35, lowest - .02) for i in range(n)), sheet='A-501')
    P, Q_ = d.PORCH, d.PORCH_SLAB
    x0, x1, y0, y1 = P['x0'] + d.SKIN + .5, P['x1'], P['y0'] + d.SKIN + .5, P['y1']
    sc.add('Porch slab', F, 'porch', prism([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], GL - 6, lambda p: Q_['top'] - Q_['slope'] * (p[1] - P['y0'])), sheet='S-101')
    w = [(-600.0, -400.0), (900.0, -400.0), (900.0, 1100.0), (-600.0, 1100.0)]
    sc.plate("Today's ground", S, 'grass', w, NOW - .4, NOW - .05, sheet='C-101')
    ground = raised_ground()
    for part in ('strip', 'slope'):
        sc.add(f'Raised ground, {part}', S, 'grass', *(prism(poly, NOW - .2, z) for p, poly, z in ground if p == part), sheet='C-101')
    # washed stone where the roof's water falls, in the top of that ground
    for k, q in m.STONE.items():
        sc.add(f'Washed stone {k}', S, 'stone', *(prism(within(poly, q), lambda p, z=z: z(p) - 1, lambda p, z=z: z(p) + .2) for _, poly, z in ground if within(poly, q)), sheet='C-101')
    # the landing in line with D1: pavers on their bed, on top of today's ground
    (x0, y0, x1, y1), pv = m.LANDING, PAVER
    top, g = NOW + d.LANDING['t'], pv['joint'] / 2
    nx, ny = round((x1 - x0) / pv['size']), round((y1 - y0) / pv['size'])
    u, v = (x1 - x0) / nx, (y1 - y0) / ny
    sc.add('Landing, bed', S, 'stone', box(x0 + .6, y0 + .1, x1 - .6, y1 - .6, NOW - .2, top - pv['t'] + .3), sheet='C-102')
    sc.add('Landing, pavers', S, 'paver', *(box(x0 + u * i + g, y0 + v * j + g, x0 + u * (i + 1) - g, y0 + v * (j + 1) - g, top - pv['t'], top) for i in range(nx) for j in range(ny)), what='by the owner, before the final inspection', sheet='C-102')


def over_door(q, s0):
    """A pour's outline from s0; the lintel is notched to the door's head."""
    if q['id'] == 'PANEL':
        return tidy(m.pour(q))
    out = rect(s0, q['s1'], q['z0'], q['z1'])
    return with_doors(out, q['wall'])[0] if q['id'] == 'LINTEL' else out


# ---------------------------------------------------------------- block, poured concrete
def color_of(w, s, z):
    """The paint on the inside of a block wall there, or None: bare."""
    x, y = w.at(s, T)
    if w.name == 'B' or w.name in 'WR' and y > d.Y_WH - d.T4 / 2:
        return None
    if w.name == 'S' and d.X_SIDE < x < d.X_BED:
        return 'bath_paint'
    return 'limewash_high' if z >= d.SPRING_WHITE and (w.name == 'N' or w.name in 'WRE' and y > d.Y_MID) else 'limewash'


def paint_fields(w):
    """The inside face of a level wall, W, E or S, up to the top of its beam, by the paint on it: (material, s0, s1, z0, z1)."""
    (s0, s1), top, mid = inner_ends(w), d.BEAM_TOP, d.SPRING_WHITE
    if w.name == 'S':                                                 # clockwise: x falls along S
        a, b = d.W - d.X_BED, d.W - d.X_SIDE
        return [('limewash', s0, a, 0.0, top), ('bath_paint', a, b, 0.0, top), ('limewash', b, s1, 0.0, top)]
    k, j = (abs(y - w.a[1]) for y in (d.Y_WH - d.T4 / 2, d.Y_MID))
    (a, b), (c, e) = ((s0, j), (j, k)) if w.name == 'W' else ((j, s1), (s0, j))      # one color up to the ceiling; two, the pine strip between them
    return [('limewash', a, b, 0.0, top), ('limewash', c, e, 0.0, mid), ('limewash_high', c, e, mid, top)]


def color_lines(w):
    """Where the paint changes along a wall: behind a partition, so a block that runs through it has two colors."""
    if w.name == 'S':                                                 # clockwise: x falls along S
        return [d.W - d.X_BED, d.W - d.X_SIDE]
    return [abs(y - w.a[1]) for on, y in (('WR', d.Y_WH - d.T4 / 2), ('WE', d.Y_MID)) if w.name in on]


def masonry(sc):
    J = d.JOINT
    for w in m.WALLS:
        f, blocks, pads, n = face_of(w), Mesh(), {}, 0
        s0, s1 = inner_ends(w)
        steps, a = [], 0.0
        while a < w.L - .01:
            steps.append((a, min(a + 8, w.L), d.BEAM_TOP if w.name in 'WES' else m.beam_bottom(w.name, min(a + 4, w.L - 1))))
            a += 8
        for c, z, row in m.COURSES[w.name]:
            ends = {q for r in row for q in r}
            for a, b in row:
                ends_ = -T if a < 0 else a + (J / 2 if a > .01 or not m.CONVEX[m.WALLS.index(w)] else 0), w.L + T if b > w.L else b - (J / 2 if b < w.L - .01 else 0)
                blocks.join(*(f.box(p, q, z + J, top, 0, T) for p, q, top in cut_course(w.name, *ends_, z)))
                n += 1
            show = [(max(a + J / 2, s0), min(b - J / 2, s1)) for a, b in row]
            # an inside corner shows the other wall's block on the courses it runs through
            for lo, hi, on in ((s0, 0.0, s0 < 0 and 0.0 in ends and -8.0 not in ends), (w.L, s1, s1 > w.L and w.L in ends and w.L + 8 not in ends)):
                if on:
                    show.append((lo + (J / 2 if lo == w.L else 0), hi - (J / 2 if hi == 0.0 else 0)))
            for a, b in show:
                if b - a < .3 or w.name == 'N' and b < 0 and 80 <= z < 96:      # the lintel's paint runs on over it
                    continue
                parts = [(a, b)]
                for k in color_lines(w):
                    parts = [q for p, r in parts for q in ([(p, k), (k, r)] if p < k < r else [(p, r)])]
                for p, r, top in (q for p, r in parts for q in cut_course(w.name, p, r, z)):
                    c_ = (p + r) / 2
                    z_ = [z + J, top]
                    if color_of(w, c_, z_[0]) != color_of(w, c_, z_[1]):      # the color changes behind the pine strip's upper edge
                        z_ = [z + J, d.SPRING_WHITE, z + 8]
                    for lo, hi in zip(z_, z_[1:]):
                        mat = color_of(w, c_, (lo + hi) / 2)
                        if mat and r - p > .1:
                            g = lambda k: [(p + k * (p == a), lo + k), (r - k * (r == b), lo + k), (r - k * (r == b), hi - k), (p + k * (p == a), hi - k)]
                            pads.setdefault(mat, Mesh()).join(f.slab(g(.08), T - RECESS, T + PAINT, back=g(0)))
        sc.add(f'Block wall {w.name}', M, 'block', blocks, blocks=n, sheet='A-102')
        outline = [(s0, 0.0), (s1, 0.0)] + [q for a, b, z in reversed(steps) for q in ((min(b, s1) if b < w.L - .01 else s1, z), (max(a, s0) if a > .01 else s0, z))]
        outline, holes = with_doors(outline, w.name)
        sc.plate(f'Joints {w.name}', M, 'mortar', [(min(max(s, max(s0, 0)), min(s1, w.L)), z) for s, z in outline], RECESS, T - RECESS, holes, f)
        for mat, me in pads.items():
            sc.add(f'Paint on block {w.name}, {mat}', E, mat, me, sheet='A-602')
        # the same paint in the joints: a thin coat just under the pads' faces
        n0, n1 = T - RECESS - .01, T - RECESS + PAINT
        if w.name in 'WES':
            for i, (mat, a, b, z0, z1) in enumerate(paint_fields(w)):
                sc.plate(f'Paint in the joints {w.name} {i + 1}, {mat}', E, mat, rect(a, b, z0, z1), n0, n1, [q for q in holes if a < q[0][0] < b and z0 <= q[0][1] < z1], f)
            continue
        pan = next(q for q in d.POURS if q['id'] == 'PANEL')
        for mat in pads:                                              # N and R; B is bare
            high = mat == 'limewash_high'
            o2 = clip2(outline if w.name == 'N' else clip_s(outline, abs(d.Y_WH - d.T4 / 2 - w.a[1]), s1), d.SPRING_WHITE, high)
            h2 = [q for q in holes if min(z for _, z in q) >= min(z for _, z in o2) - .1 and max(z for _, z in q) <= max(z for _, z in o2) + .1]
            if w.name == 'N' and high:                                # not over the round window's panel: it has its own
                h2, lo = [], min(z for _, z in o2)
                q0, q1 = min(s for s, _ in o2), max(s for s, _ in o2)
                up = clip_s(o2, q0, pan['s0'])[2:] + [(pan['s0'], pan['z0']), (pan['s1'], pan['z0'])] + clip_s(o2, pan['s1'], q1)[2:]
                o2 = [(q1, lo), (q0, lo)] + up
            sc.plate(f'Paint in the joints {w.name}, {mat}', E, mat, o2, n0, n1, h2, f)


def clip_s(poly, a, b):
    """A wall outline with level steps, between s = a and s = b."""
    xs = sorted({min(max(s, a), b) for s, _ in poly} | {a, b})
    top = []
    for p, q in zip(xs, xs[1:]):
        if q - p < .01:
            continue
        c = (p + q) / 2
        z = max((z0 + (z1 - z0) * (c - s0) / (s1 - s0)) for (s0, z0), (s1, z1) in zip(poly, poly[1:] + poly[:1]) if min(s0, s1) < c < max(s0, s1))
        top += [(p, z), (q, z)]
    return [(b, 0.0), (a, 0.0)] + top if top else []


def clip2(poly, z, over):
    """A stepped outline below, or from, the level z."""
    if not over:
        return [(s, min(q, z)) for s, q in poly]
    run = [(s, q) for s, q in poly if q > z + .01]
    return [(run[0][0], z)] + run + [(run[-1][0], z)]


def beams(sc):
    """The poured beams of walls N, B and R and wall N's other pours, with their paint.  The beams of walls W, E and S are block (masonry), but for their last 8" at the corners K2 and K5: these belong to B's and N's pours."""
    for w in m.WALLS:
        f, n = face_of(w), w.name
        s0, s1 = inner_ends(w)
        if n in 'WES':                                                # the block ends under the plate; the paint runs on to the ceiling
            for k, (mat, a, b, _, z) in enumerate(paint_fields(w)):
                if z == d.BEAM_TOP:
                    sc.add(f'Paint over the beam {n} {k + 1}', E, mat, f.box(a, b, z, d.CEILING + .2, T - .02, T + PAINT))
            continue
        i = m.WALLS.index(w)
        at = lambda s: m.beam_top(n, min(max(s, 0), w.L))
        a0, a1 = (0.0 if m.CONVEX[i] else -T), w.L + (0 if n == 'N' else -T if m.CONVEX[(i + 1) % 6] else T)
        cuts = sorted({a0, a1} | {8.0 * k for k in range(int(w.L // 8) + 1) if a0 < 8.0 * k < a1} | {w.s_of((d.RIDGE_X, w.a[1])) for _ in 'x' if n == 'N'})
        bot = []
        for p, q in zip(cuts, cuts[1:]):
            z = m.beam_bottom(n, min(max((p + q) / 2, 0), w.L - 1))
            bot += [(p, z), (q, z)]
        tops = [(s, at(s)) for s in cuts]
        tops = [tops[0]] + ([(d.RIDGE_X - d.NOOK, at(d.RIDGE_X - d.NOOK))] if n == 'N' else []) + [tops[-1]]
        ring = bot + tops[::-1]
        sc.plate(f'Tie beam {n}', C, 'tie', ring, 0.0, T, (), f, sheet='S-501')
        # its painted inside face, up to the ceiling
        if n == 'B':
            continue
        if n == 'N':
            z_at = lambda s: d.vault(w.at(s)[0]) + .2
            up = [(s1, z_at(s1)), (d.RIDGE_X - d.NOOK, z_at(d.RIDGE_X - d.NOOK)), (max(s0, -T), z_at(s0))]
            vis = []
            for s, z in bot:
                s = min(max(s, s0), s1)
                vis.append((s, min(z, z_at(s) - .05)))
            sc.plate(f'Paint on the beam {n}', E, 'limewash_high', [(s, max(z, d.SPRING_WHITE)) for s, z in vis] + up, T - .02, T + PAINT, (), f)
            low = [f.box(p, q, z, d.SPRING_WHITE, T - .02, T + PAINT) for (p, z), (q, _) in zip(vis[::2], vis[1::2]) if q - p > .01 and z < d.SPRING_WHITE - .01]
            if low:
                sc.add(f'Paint on the beam {n}, low', E, 'limewash', *low)      # the steps under the color line
            continue
        sc.add(f'Paint on the beam {n}', E, 'limewash_high', f.box(abs(d.Y_WH - d.T4 / 2 - w.a[1]), s1, m.beam_bottom(n, 10), d.CEILING + .2, T - .02, T + PAINT))
    w = m.W['N']
    f = face_of(w)
    s0, _ = inner_ends(w)
    for q in d.POURS:
        o = m.OPEN['RW1']
        rnd = [hole(o)] if q['id'] == 'PANEL' else []
        sc.plate(f"Pour {q['id'].lower()}", C, 'tie', over_door(q, max(q['s0'], 0)), 0.0, T - .01, rnd, f, what=q['what'])
        lo, hi = q['s0'] if q['s0'] else s0, q['s1']
        if q['id'] == 'PANEL':
            sc.plate('Paint on the panel', E, 'limewash_high', over_door(q, lo), T - .02, T + PAINT, rnd, f)
        else:
            sc.plate(f"Paint on the {q['id'].lower()}", E, 'limewash', over_door(dict(q, z1=min(q['z1'], d.SPRING_WHITE)), lo), T - .02, T + PAINT, (), f)
            if q['z1'] > d.SPRING_WHITE:
                sc.add(f"Paint on the {q['id'].lower()}, over the strip", E, 'limewash_high', f.box(lo, hi, d.SPRING_WHITE, q['z1'], T - .02, T + PAINT))


def eifs(sc):
    """Foam and finish, 2" together; from 6" over the ground to the soffits."""
    for i, w in enumerate(m.WALLS):
        a = -d.SKIN if m.CONVEX[i] else 0.0
        b = w.L if m.CONVEX[(i + 1) % 6] else w.L - d.SKIN
        t = lambda s: d.roof_top(w.at(s)[0]) - FASCIA + 2 if w.name in 'NBS' else d.roof_top(0) - FASCIA if w.name in 'WE' else d.roof_top(d.NOOK) - FASCIA + 2
        up = [(b, t(b))] + ([(w.s_of((d.RIDGE_X, 0)), t(w.s_of((d.RIDGE_X, 0))))] if w.name in 'NS' else []) + [(a, t(a))]
        outline, holes = with_doors([(a, GL + 6), (b, GL + 6)] + up, w.name)
        sc.plate(f'EIFS {w.name}', E, 'eifs', outline, -d.SKIN, -.01, holes, face_of(w), color=d.EIFS_COLOR['name'], sheet='A-301')
        f = face_of(w)
        a, b = FRAME['n']
        for o in openings(w.name):                                    # returns: inside from the frame's back, outside the finish to its front
            sides = [('Returns', b, T + PAINT, 'limewash_high' if o['kind'] == 'round' else 'tile' if o['mark'] == 'WM' else color_of(w, o['s'] + 1, 50))] + [('Returns outside', 0.0, a, 'eifs')] * (o['kind'] != 'door')
            for what, n0, n1, mat in sides:
                if o['kind'] == 'round':
                    me = sleeve(f, (o['s'] + o['w'] / 2, (o['sill'] + o['head']) / 2), o['w'] / 2, n0, n1)
                else:
                    z0, z1 = o['sill'], o['head']
                    me = Mesh().join(f.box(o['s'], o['s'] + .04, z0, z1, n0, n1), f.box(o['e'] - .04, o['e'], z0, z1, n0, n1), f.box(o['s'], o['e'], z1 - .04, z1, n0, n1))
                    if z0 and o['mark'] not in d.BRACKETS:
                        me.join(f.box(o['s'], o['e'], z0, z0 + .04, n0, n1))
                sc.add(f"{what} {o['mark']}", E, mat, me)


# ---------------------------------------------------------------- roof
def edge(sc, name, a, b, n, z0, z1, t=.5, mat='metal', coll=V):
    """A board on edge along the plan line a-b, t thick toward n, between the heights z0 and z1 (functions of the plan point on a-b)."""
    c = [(a[0], a[1]), (b[0], b[1]), (b[0] + n[0] * t, b[1] + n[1] * t), (a[0] + n[0] * t, a[1] + n[1] * t)]
    sc.add(name, coll, mat, prism(c, z0, z1))


def roof(sc):
    k = d.PITCH
    for tag, ring, (a, b) in (('W', m.ROOF_W, (d.deck_under(0), k)), ('E', m.ROOF_E, (d.deck_under(0) + k * d.W, -k))):
        sc.plate(f'Roof plywood {tag}', V, 'plywood_rough', ring, (a, b, 0.0), (a + d.DECK * RISE, b, 0.0), sheet='A-301')
        sc.plate(f'Roof metal {tag}', V, 'metal', ring, (a + d.DECK * RISE, b, 0.0), (a + d.DECK * RISE + .08, b, 0.0), sheet='A-103')
        ribs, y, far = Mesh(), m.ROOF_S + 8, (m.ROOF_NOOK if tag == 'W' else m.ROOF_N)
        while y < far:
            x0, x1 = (m.EAVE_W, d.RIDGE_X if y < m.ROOF_N else m.NOOK_E) if tag == 'W' else (d.RIDGE_X, m.EAVE_E)
            ribs.join(prism([(x0, y - .3), (x1, y - .3), (x1, y + .3), (x0, y + .3)], lambda q: a + b * q[0] + d.DECK * RISE, lambda q: a + b * q[0] + d.DECK * RISE + d.SEAM))
            y += 16
        sc.add(f'Standing seams {tag}', V, 'metal', ribs)
    zr = d.roof_top(d.RIDGE_X)
    cap = Mesh()
    for s in (-1, 1):
        g = lambda q: zr + .6 - k * abs(q[0] - d.RIDGE_X)
        cap.join(prism([(d.RIDGE_X, m.ROOF_S - .5), (d.RIDGE_X + s * 7, m.ROOF_S - .5), (d.RIDGE_X + s * 7, m.ROOF_N + .5), (d.RIDGE_X, m.ROOF_N + .5)], lambda q, g=g: g(q) - 1.4, g))
    sc.add('Ridge cap, vented', V, 'metal', cap, sheet='A-103')
    lo, hi = (lambda q: top_z(q) - FASCIA), (lambda q: top_z(q) - d.SEAM + .4)
    ring = m.ROOF_RING
    for i, (a, b) in enumerate(zip(ring, ring[1:] + ring[:1])):
        n = ((b[1] - a[1]), -(b[0] - a[0]))
        L = math.hypot(*n)
        n = (-n[0] / L, -n[1] / L)                                    # clockwise ring: outside is on the left
        x = sorted((a[0], b[0]))
        for j, (p, q) in enumerate([(a, (d.RIDGE_X, a[1])), ((d.RIDGE_X, a[1]), b)] if x[0] < d.RIDGE_X < x[1] else [(a, b)]):
            edge(sc, f'Roof edge {i + 1}{"ab"[j]}', p, q, n, lo, hi)
    # soffits: level at the eaves, along the slope at the gables
    zs = d.roof_top(m.EAVE_W) - FASCIA + .3
    K, N_, sk = d.L, d.L + d.NOOK, d.SKIN
    for tag, x0, x1, y0, y1 in (('W', m.EAVE_W, -sk, m.ROOF_S, m.ROOF_NOOK), ('E', d.W + sk, m.EAVE_E, m.ROOF_S, m.ROOF_N)):
        sc.add(f'Soffit {tag}', V, 'eifs', box(x0, y0, x1, y1, zs, zs + .3), sheet='A-103')
    g = lambda q: top_z(q) - FASCIA + .3
    sc.add('Soffit R', V, 'eifs', prism([(d.NOOK + sk, K + sk), (m.NOOK_E, K + sk), (m.NOOK_E, m.ROOF_NOOK), (d.NOOK + sk, m.ROOF_NOOK)], g, lambda q: g(q) + .3))
    for tag, a, b, ends in (('W', m.EAVE_W, -sk, ((m.ROOF_S, -sk), (m.ROOF_NOOK, N_ + sk))), ('E', m.EAVE_E, d.W + sk, ((m.ROOF_S, -sk), (m.ROOF_N, K + sk)))):
        for j, (y, y1) in enumerate(ends):                            # the level eave under the sloping rake: closed at its ends
            s = 1 if y1 > y else -1
            sc.add(f'Eave end {tag}{j + 1}', V, 'eifs', prism([(a, y), (b, y), (b, y + s * .3), (a, y + s * .3)], zs, lambda q: g(q) + .3 if abs(q[0] - a) > .1 else zs + .35),
                   prism([(b, y + s * .3), (b, y1), (b + (.3 if b < a else -.3), y1), (b + (.3 if b < a else -.3), y + s * .3)], zs, lambda q: g((b, 0)) + .3))
    for tag, x0, x1, y0, y1 in (('B', 0, d.NOOK, N_ - 24, m.ROOF_NOOK - 1), ('N', d.NOOK + 24, d.W, K - 24, m.ROOF_N - 1), ('S', 0, d.W, m.ROOF_S + 1, 22.0)):
        me, x = Mesh(), x0 + 12
        while x < x1 - 4:
            if abs(x - d.RIDGE_X) > 2:
                me.join(prism([(x - .75, y0), (x + .75, y0), (x + .75, y1), (x - .75, y1)], lambda q: under(q) - d.OUTLOOKER * RISE, under))
            x += 24
        sc.add(f'Outlookers {tag}', R, 'stud', me, sheet='S-201')
    for tag, xs, y0, y1 in (('S', (-sk, d.RIDGE_X, d.W + sk), m.ROOF_S, -sk), ('N', (m.NOOK_E, d.RIDGE_X, d.W + sk), K + sk, m.ROOF_N), ('B', (-sk, d.NOOK + sk), N_ + sk, m.ROOF_NOOK)):
        for j, (a, b) in enumerate(zip(xs, xs[1:])):
            sc.add(f'Soffit {tag}{j + 1}', V, 'eifs', prism([(a, y0), (b, y0), (b, y1), (a, y1)], g, lambda q: g(q) + .3))
    # trusses, the nook's rafters
    for i, y in enumerate(d.TRUSSES):
        me = Mesh()
        f = Face((0.0, y), (1, 0), (0, 1))
        for kind, p, q in m.truss(y):
            L = math.dist(p, q)
            u = ((q[0] - p[0]) / L, (q[1] - p[1]) / L)
            nn = (-u[1], u[0]) if u[0] > 0 or (abs(u[0]) < 1e-9) else (u[1], -u[0])       # upward
            a, b = {'top': (-3.5, 0), 'bot': (0, 3.5), 'web': (-1.75, 1.75)}[kind]
            bar = [(p[0] + nn[0] * a, p[1] + nn[1] * a), (q[0] + nn[0] * a, q[1] + nn[1] * a), (q[0] + nn[0] * b, q[1] + nn[1] * b), (p[0] + nn[0] * b, p[1] + nn[1] * b)]
            if kind == 'web':                                         # cut to the chords' middles, on the web's own side of the ridge
                base = (lambda x: d.vault(x) + d.GYP) if y in m.VAULTED else (lambda x: d.BEAM_TOP + d.PLATE)
                for e in (-1, 1):
                    if (p[0] + q[0]) / 2 * e >= d.RIDGE_X * e:
                        x0 = d.RIDGE_X + e * 50
                        for g, up in ((d.deck_under, -1), (base, 1)):
                            g0, slope = g(d.RIDGE_X), (g(x0) - g(d.RIDGE_X)) / (x0 - d.RIDGE_X)
                            bar = clip(bar, lambda v, g0=g0, slope=slope, up=up: up * (v[1] - (g0 + slope * (v[0] - d.RIDGE_X) + up * 1.75)))
            me.join(f.slab(bar, -.75, .75))
        sc.add(f'Truss {i + 1}', R, 'stud', me, vaulted=y in m.VAULTED, sheet='S-201')
    for i, y in enumerate(d.NOOK_RAFTERS):
        sc.add(f'Nook rafter {i + 1}', R, 'stud', *(prism([(a, y - .75), (b, y - .75), (b, y + .75), (a, y + .75)], lambda q, h=h: under(q) - h * RISE, under)
                                                   for a, b, h in ((m.EAVE_W + 1.6, 0, 3.5), (0, d.NOOK, d.RAFTER[1]), (d.NOOK, m.NOOK_E - 1.6, 3.5))))      # the tails ripped to 3-1/2"
    v = sv.VENT
    sc.add('Plumbing vent', V, 'eifs', pipe([(v[0], -d.SKIN, sv.VENT_Z[0]), (v[0], v[1], sv.VENT_Z[0]), (v[0], v[1], sv.VENT_Z[1])], 1.2), smooth=True, sheet='P-102')


def porch(sc):
    P = d.PORCH
    ring = [(P['x0'] + d.SKIN, P['y0'] + d.SKIN), (P['x1'], P['y0'] + d.SKIN), (P['x1'], P['y1']), (P['x0'] + d.SKIN, P['y1'])]
    z = lambda k: (lambda q: m.porch_under(q[1]) + k)
    sc.add('Porch soffit', V, 'eifs', prism(ring, z(0), z(.4)), sheet='A-302')
    sc.add('Porch roof plywood', V, 'plywood_rough', prism(ring, z(5.6), z(6.3)))
    sc.add('Porch roof metal', V, 'metal', prism(ring, z(6.3), z(6.45)), *(prism([(x - .3, ring[0][1]), (x + .3, ring[0][1]), (x + .3, P['y1']), (x - .3, P['y1'])], z(6.45), z(7.7)) for x in range(int(P['x0']) + 14, int(P['x1']), 16)))
    y0, y1, x0, x1 = ring[0][1], P['y1'], ring[0][0], P['x1']
    edge(sc, 'Porch fascia N', (x0, y1), (x1, y1), (0, 1), z(-.2), z(6.8), 1.0, 'eifs')
    edge(sc, 'Porch fascia E', (x1, y0), (x1, y1 + 1), (1, 0), z(-.2), z(6.8), 1.0, 'eifs')
    (px, py), w = P['posts'][-1], P['post_w'] / 2
    zb = m.porch_under(py) + .2
    sc.add('Porch beam', R, 'eifs', box(d.NOOK + d.SKIN, py - P['beam'][0] / 2, px + w, py + P['beam'][0] / 2, zb - P['beam'][1], zb), sheet='S-502')
    for i, (px, py) in enumerate(P['posts']):
        sc.add(f'Porch post {i + 1}', R, 'eifs', box(px - w, py - w, px + w, py + w, -5.5, zb - P['beam'][1]), sheet='S-502')


def ceilings(sc):
    z, t = d.CEILING, d.GYP
    y = d.Y_MID
    h = d.HATCH
    hat = [(h['x'], h['y']), (h['x'] + h['w'], h['y']), (h['x'] + h['w'], h['y'] + h['h']), (h['x'], h['y'] + h['h'])]
    sc.plate('Ceiling, flat', U, 'ceiling_paint', [(d.X0, d.Y0), (d.X1, d.Y0), (d.X1, y), (d.X0, y)], z, z + t, [hat], sheet='A-105')
    sc.add('Attic hatch', U, 'ceiling_paint', box(hat[0][0] + .1, hat[0][1] + .1, hat[2][0] - .1, hat[2][1] - .1, z + .1, z + 1), sheet='A-105')
    # the half bath's dropped ceiling, the ERV's hatch in it
    lz, h = d.LOW_CEILING, d.ERV_HATCH
    (a0, b0, a1, b1), (c0, e0, c1, e1) = d.LOW_BOX
    hx = (h['x'], h['y'], h['x'] + h['w'], h['y'] + h['h'])
    sc.plate('Ceiling, half bath', U, 'ceiling_paint', [(c0, e0), (c1, e0), (c1, e1), (a1, b0), (a1, b1), (a0, b1), (a0, b0), (c0, e1)] if abs(c1 - a1) > .01 else [(c0, e0), (a1, e0), (a1, b1), (a0, b1), (a0, b0), (c0, e1)], lz, lz + t,
             [[(hx[0], hx[1]), (hx[2], hx[1]), (hx[2], hx[3]), (hx[0], hx[3])]], sheet='A-105')
    jo = Mesh()                                                       # its joists, N-S; the one in the middle stops at the hatch's frame
    for x in d.LOW_JOISTS:
        y0, y1 = d.Y_WET + d.H6, e1 if x < a0 else b1
        for p, q in ([(y0, hx[1]), (hx[3], y1)] if hx[0] < x < hx[2] else [(y0, y1)]):
            jo.join(box(x - .75, p, x + .75, q, lz + t, lz + t + d.LOW_FRAME))
    for p in (hx[1] - 1.5, hx[3]):                                    # the hatch's frame
        jo.join(box(hx[0], p, hx[2], p + 1.5, lz + t, lz + t + d.LOW_FRAME))
    sc.add('Joists over the half bath', Q, 'stud', jo, sheet='A-105')
    sc.add('ERV hatch', U, 'ceiling_paint', box(hx[0] + .1, hx[1] + .1, hx[2] - .1, hx[3] - .1, lz + .1, lz + .9), sheet='A-105')
    sc.add('ERV hatch, trim', U, 'ceiling_paint', *(box(*q, lz - .5, lz) for q in ((hx[0] - 1.5, hx[1] - 1.5, hx[2] + 1.5, hx[1]), (hx[0] - 1.5, hx[3], hx[2] + 1.5, hx[3] + 1.5), (hx[0] - 1.5, hx[1], hx[0], hx[3]), (hx[2], hx[1], hx[2] + 1.5, hx[3]))))
    i = 1.5
    sc.add('Attic hatch, trim', U, 'ceiling_paint', *(box(*q, z - .5, z) for q in ((hat[0][0] - i, hat[0][1] - i, hat[2][0] + i, hat[0][1]), (hat[0][0] - i, hat[2][1], hat[2][0] + i, hat[2][1] + i),
                                                                                 (hat[0][0] - i, hat[0][1], hat[0][0], hat[2][1]), (hat[2][0], hat[0][1], hat[2][0] + i, hat[2][1]))))
    for tag, a, b, k in (('W', d.X0, d.RIDGE_X, 1), ('E', d.RIDGE_X, d.X1, -1)):
        lo = d.vault(d.X0) - d.VAULT * d.X0 if k > 0 else d.CEILING + d.VAULT * d.X1
        sc.plate(f'Ceiling, vault {tag}', U, 'ceiling_paint', [(a, y), (b, y), (b, d.Y1), (a, d.Y1)], (lo, d.VAULT * k, 0.0), (lo + t, d.VAULT * k, 0.0), sheet='A-105')
    sc.add('Ceiling, nook', U, 'ceiling_paint', box(d.X0, d.Y1 + t, d.XN, d.YN, z, z + t), sheet='A-105')
    f = Face((0.0, d.Y1), (1, 0), (0, 1))
    sc.add('Gypsum over the nook opening', U, 'ceiling_paint', f.slab([(d.X0, z), (d.XN, z), (d.XN, d.vault(d.XN) + .3), (d.X0, z + .3)], 0, t), sheet='A-105')


# ---------------------------------------------------------------- stud walls, doors, trim
def door_top(o):
    return d.BARN['ro_h'] if o['hinge'] == 'barn' else d.DOOR_RO_H


def partitions(sc, swing):
    g, z = .0625, d.CEILING
    for p in d.PARTITIONS:
        x0, y0, x1, y1 = p['box']
        a, b = (x0, x1) if p['ew'] else (y0, y1)
        c = p['a'][1] if p['ew'] else p['a'][0]
        f = Face((0.0, c), (1, 0), (0, 1)) if p['ew'] else Face((c, 0.0), (0, 1), (1, 0))
        core = p['t'] / 2 - d.PLY
        doors = [m.DOOR[k] for k in p['doors']]
        holes = [dict(at=u, ro=v - u, top=t) for u, v, t in m.gaps(p)]
        tall, low = p['id'] == 'P-MID', p.get('h', 0)
        ceil = lambda s: d.vault(s) if tall else (low - .3 if low else z)
        me, skins = Mesh(), Mesh()
        cuts = sorted({a, b} | {q for o in holes for q in (o['at'], o['at'] + o['ro'])} | ({d.RIDGE_X} if tall else set()))
        for s0, s1 in zip(cuts, cuts[1:]):
            o = next((o for o in holes if o['at'] < (s0 + s1) / 2 < o['at'] + o['ro']), None)
            foot = o['top'] if o else 0.0
            me.join(f.slab([(s0, foot), (s1, foot), (s1, ceil(s1) + .3), (s0, ceil(s0) + .3)], -core, core))
        for side in (-1, 1):
            high = tall and side > 0
            zc = ceil if high else (lambda s: low or z)
            js = [a] + [a + SHEET * i for i in range(1, int((b - a) / SHEET) + 1) if a + SHEET * i < b - 6 and all(min(abs(a + SHEET * i - o['at']), abs(a + SHEET * i - o['at'] - o['ro'])) > 4 for o in holes)]
            mid = sorted(set(cuts) | set(js))
            for s0, s1 in zip(mid, mid[1:]):
                o = next((o for o in holes if o['at'] < (s0 + s1) / 2 < o['at'] + o['ro']), None)
                foot = o['top'] if o else 0.0
                p0, p1 = s0 + (g if s0 in js[1:] else 0), s1 - (g if s1 in js[1:] else 0)
                n0, n1 = (core, p['t'] / 2) if side > 0 else (-p['t'] / 2, -core)
                skins.join(f.box(p0, p1, foot, min(95.95, low or 999), n0, n1))
                if zc((p0 + p1) / 2) > 96.05:
                    skins.join(f.slab([(p0, 96.05), (p1, 96.05), (p1, zc(p1)), (p0, zc(p0))], n0, n1))
        sc.add(f"{p['id']} studs", P, 'stud', me, what=p['what'], type=p['type'], sheet='A-106')
        sc.add(f"{p['id']} plywood", P, 'plywood', skins, sheet='G-004')
        for o in doors:
            opening(sc, f, p, o, swing)
    # shower tile
    sh, q = d.FIX['SHOWER']['box'], d.SHOWER
    w = m.W['S']
    o = m.OPEN['WM']
    sc.plate('Tile, wall S', E, 'tile', rect(d.W - sh[2], d.W - sh[0], 0.0, q['tile_top']), T + .01, T + .45, [hole(o)], face_of(w), sheet='A-401')
    sc.add('Tile, P-SIDE and P-BED', E, 'tile', box(sh[0], sh[1], sh[0] + .4, q['tile_w'], -.3, q['tile_top']), box(sh[2] - .4, sh[1], sh[2], q['tile_e'], -.3, q['tile_top']), sheet='A-401')
    for x0, x1, y1 in ((sh[0], sh[0] + .03, q['tile_w']), (sh[2] - .03, sh[2], q['tile_e'])):
        sc.add(f'Bath paint over the tile {int(x0)}', E, 'bath_paint', box(x0, sh[1], x1, y1, q['tile_top'], d.CEILING))


def opening(sc, f, p, o, swing):
    """Jamb, casings and leaf of an inside door."""
    s0, s1, zt, h, mk = o['at'], o['at'] + o['ro'], door_top(o), p['t'] / 2, o['mark']
    j = 1.25 if o['leaf'] and o['hinge'] != 'barn' else .75
    trim = 'door_paint' if o['leaf'] and o['hinge'] != 'barn' else 'pine'
    sc.add(f'Jamb {mk}', O, trim, f.box(s0, s0 + j, 0, zt, -h, h), f.box(s1 - j, s1, 0, zt, -h, h), f.box(s0 + j, s1 - j, zt - j, zt, -h, h), sheet='A-104')
    q = CASING
    a, b, t = s0 + j - q['reveal'], s1 - j + q['reveal'], zt - j + q['reveal']
    x0, y0, x1, y1 = p['box']
    lo, hi = (x0, x1) if p['ew'] else (y0, y1)
    me = Mesh()
    for side in (-1, 1):
        if o['hinge'] == 'barn' and side > 0:
            continue
        n0, n1 = sorted((side * h, side * (h + q['t'])))
        l, r = max(a - q['w'], lo + .1), min(b + q['w'], hi - .1)
        me.join(f.box(l, a, 0, t, n0, n1), f.box(b, r, 0, t, n0, n1), f.box(l, r, t, t + q['w'], n0, n1))
    sc.add(f'Casing {mk}', O, trim if o['hinge'] != 'barn' else 'pine', me, sheet='A-104')
    if not o['leaf']:
        return
    if o['hinge'] == 'barn':
        w, H, th = d.BARN['slab']
        n0 = h + d.BARN['off']
        y = s1 + 1.0                                                  # slid N, off the opening
        y = min(y, d.Y_MID - d.H6 - w - 2)
        zz = d.BARN['gap']
        rails = [f.box(y + a, y + b, zz + c, zz + e, n0 + th, n0 + th + .35) for a, b, c, e in ((0, 5, 0, H), (w - 5, w, 0, H), (5, w - 5, 0, 8), (5, w - 5, H - 5, H), (5, w - 5, 38, 43))]
        sc.add(f'Barn door {mk}', O, 'door_paint', f.box(y, y + w, zz, zz + H, n0, n0 + th), *rails, sheet='A-104')
        tz = zz + H + 3.4
        sc.add('Barn door track', O, 'dark', f.box(s0 - 1, s0 - 1 + d.BARN['track'], tz, tz + 2, n0 + .4, n0 + .65), *(f.box(y + k - .75, y + k + .75, zz + H - 6, tz + 3, n0 + th + .35, n0 + th + .6) for k in (6, w - 6)),
               *(Mesh().join(tube(f.at(y + k, tz + 2.7, n0 + .1), f.at(y + k, tz + 2.7, n0 + 1.2), 1.5)) for k in (6, w - 6)), f.box(s0 - 2, s0 - 2 + d.BARN['track'] + 2, tz - 2.5, tz + 3.5, h, h + d.BARN['off'] - .75), sheet='A-104')
        sc.add('Barn door handle', O, 'dark', f.box(y + 2, y + 2.9, 32, 44, n0 + th + 1.4, n0 + th + 2), f.box(y + 2, y + 2.9, 32.5, 33.5, n0 + th + .3, n0 + th + 1.5), f.box(y + 2, y + 2.9, 42.5, 43.5, n0 + th + .3, n0 + th + 1.5))
        return
    lf = m.leaf(o)
    leaf(sc, mk, lf['h'], lf['a1'], lf['a0'], o['leaf'], 1.375, d.DOOR_H, -1 if (lf['a0'] - lf['a1']) % 360 < 180 else 1, swing)


def leaf(sc, mk, hinge, shut, wide, w, t, H, back, swing, panels=2, z0=.6):
    """A hinged door about its hinge.  Closed it lies at the angle shut, open at the angle wide; back: the side of its thickness."""
    y0, y1 = (0.0, t) if back > 0 else (-t, 0.0)
    me = Mesh().join(box(.15, y0, w - .15, y1, z0, H))
    rows = {2: ((9.5, 34), (42, H - 7)), 3: ((9, 29), (34, 54), (59, H - 7))}[panels]
    for a, b in rows:                                                 # raised frames round the panels
        for y, s in ((y1, 1), (y0, -1)):
            for q in ((5, 5.7, a, b), (w - 5.7, w - 5, a, b), (5.7, w - 5.7, a, a + .7), (5.7, w - 5.7, b - .7, b)):
                me.join(box(q[0], min(y, y + s * .2), q[1], max(y, y + s * .2), q[2], q[3]))
    k = Mesh()
    for y, s in ((y1, 1), (y0, -1)):
        x, z = w - 2.75, 38.0
        k.join(tube((x, y, z), (x, y + s * .35, z), 1.25), tube((x, y + s * .3, z), (x, y + s * 2.1, z), .4), tube((x + .4, y + s * 2.1, z), (x - 4.6, y + s * 2.1, z), .36))
    turn = (wide - shut + 180) % 360 - 180
    rot = shut + turn * swing
    props = dict(door=mk, shut=shut, open=shut + turn)
    sc.add(f'Door {mk}', O, 'door_paint', me, origin=(*hinge, 0.0), rot=rot, sheet='A-601', **props)
    sc.add(f'Door {mk} handles', O, 'dark', k, origin=(*hinge, 0.0), rot=rot, smooth=True, **props)


def windows(sc):
    fw, (n0, n1), gt = FRAME['w'], FRAME['n'], FRAME['glass']
    for o in d.OPENINGS:
        w = m.W[o['wall']]
        f = face_of(w)
        s0, s1, z0, z1, mk = o['s'], o['e'], o['sill'], o['head'], o['mark']
        if o['kind'] == 'door':
            j = 1.0
            sc.add('Frame D1', O, 'door_paint', f.box(s0, s0 + j, 0, z1, .2, 4.8), f.box(s1 - j, s1, 0, z1, .2, 4.8), f.box(s0 + j, s1 - j, z1 - j - .4, z1, .2, 4.8),
                   *(f.box(a, b, .5, z1 - j - .4, 2.2, 2.9) for a, b in ((s0 + j, s0 + j + .5), (s1 - j - .5, s1 - j))), sheet='A-601')      # the stops: inside, the door opens out
            sc.add('Threshold D1', O, 'aluminum', f.box(s0 + j, s1 - j, 0, .55, .2, 5.6))
            h = f.at(s1 - j, 0, .35)[:2]                              # hinged at the E, opens out: to the N
            leaf(sc, 'D1', h, 180.0, 90.0, 42.0, 1.75, 81.0, 1, 0.0, panels=3)
            sc.lights.append(None)
            continue
        c = ((s0 + s1) / 2, (z0 + z1) / 2)
        mid = f.at(*c, 5.6)
        if o['kind'] == 'round':
            r = o['w'] / 2
            sc.plate(f'Window {mk} frame', O, 'frame', circle(*c, r - .05), n0, n1, [circle(*c, r - fw)], f, sheet='A-601')
            sc.plate(f'Window {mk} glass', O, 'glass', circle(*c, r - fw + .2), n0 + 1.2, n0 + 1.2 + gt, (), f)
            sc.lights.append((mid, f.n, o['w'] - 5, o['w'] - 5))
            continue
        n = {'slider': 2, 'twin casement': 2}.get(o['kind'], 1)
        z0 = z0 + (.12 if mk in d.BRACKETS else .02)
        cells = [(s0 + fw * .8 + (s1 - s0 - fw * 1.6) * i / n, s0 + fw * .8 + (s1 - s0 - fw * 1.6) * (i + 1) / n) for i in range(n)]
        sc.plate(f'Window {mk} frame', O, 'frame', rect(s0 + .02, s1 - .02, z0, z1 - .05), n0, n1, [rect(s0 + fw * .8, s1 - fw * .8, z0 + fw * .8, z1 - fw * .8)], f, what=o['kind'], sheet='A-601')
        for i, (p, q) in enumerate(cells):
            k = .9 if o['kind'] == 'slider' else 0
            b0 = n0 + (.2 + 1.45 * i if o['kind'] == 'slider' else .6)
            p, q = p - (k if i else 0), q + (k if not i else 0)
            y0, y1 = z0 + fw * .8, z1 - fw * .8
            if o['kind'] != 'fixed':
                sc.plate(f'Window {mk} sash {i + 1}', O, 'frame', rect(p + .05, q - .05, y0 + .05, y1 - .05), b0, b0 + 1.4, [rect(p + 1.7, q - 1.7, y0 + 1.7, y1 - 1.7)], f)
                sc.add(f'Window {mk} glass {i + 1}', O, 'obscure' if mk == 'WM' else 'glass', f.box(p + 1.6, q - 1.6, y0 + 1.6, y1 - 1.6, b0 + .5, b0 + .5 + gt))
            else:
                sc.add(f'Window {mk} glass', O, 'glass', f.box(p - .1, q + .1, y0 - .1, y1 + .1, b0 + .6, b0 + .6 + gt))
        sc.lights.append((mid, f.n, o['w'] - 5, o['head'] - o['sill'] - 5))
    sc.lights = [q for q in sc.lights if q]
    # the inside sills, marble; in the shower one piece that slopes to the room
    q = d.SILLS
    for mk in (*q['at'], q['wet']):
        o = m.OPEN[mk]
        f = face_of(m.W[o['wall']])
        ring = [(o['s'] + q['gap'], n1), (o['e'] - q['gap'], n1), (o['e'] - q['gap'], T + q['into']), (o['s'] + q['gap'], T + q['into'])]
        pts = [f.at(s, 0, n)[:2] for s, n in ring]
        fall = .25 if mk == q['wet'] else 0.0
        top = lambda p, o=o, k=fall: o['sill'] + q['t'] - k * (p[1] - n1) / (T + q['into'] - n1)      # wall S: n is y
        sc.add(f'Marble sill {mk}', X, 'marble', prism(pts, o['sill'] + .05, top), sheet='A-303')
    # the granite counter through W1, on its bed and three brackets
    f, g = face_of(m.W['N']), d.GRANITE
    for mk, at in d.BRACKETS.items():
        o = m.OPEN[mk]
        sc.add(f'Granite counter {mk}', X, 'granite', f.box(o['s'] + .1, o['e'] - .1, o['sill'] - g['t'], o['sill'], -g['out'], T + g['into']), sheet='A-302')
        sc.add(f'Granite counter {mk}, its bed', X, 'mortar', f.box(o['s'] + .1, o['e'] - .1, m.sill_top(mk), o['sill'] - g['t'], -d.SKIN + .2, T - .1), sheet='A-302')
        br = Mesh()
        for s in at:
            br.join(f.box(s - 1, s + 1, 26, 38.5, -3.3, -2.05), f.box(s - 1, s + 1, 37.5, 38.7, -17, -2.05), f.slab([(s - .4, 28), (s + .4, 28), (s + .4, 30), (s - .4, 30)], -3.3, -2.05))
            br.join(tube(f.at(s, 28.5, -3), f.at(s, 37.6, -15), .8, 10))
        sc.add(f'Granite counter brackets {mk}', X, 'grey', br, sheet='A-302')


# ---------------------------------------------------------------- things
def fixtures(sc):
    for f in d.FIXTURES:
        if f['kind'] == 'shower':
            continue
        for i, (mat, me) in enumerate(pieces.piece(f)):
            sc.add(f"{f['id'].title()}, {mat}", X, mat, me, smooth=True, no=f['no'])
    for i, parts in enumerate(pieces.chairs()):
        for mat, me in parts:
            sc.add(f'Chair {i + 1}, {mat}', X, mat, me, smooth=True)
    # shower: rain head, straight down from the ceiling; hand shower on a bar and valve, on P-SIDE
    x, q = d.X_SIDE + d.H6 + .4, d.SHOWER
    hx, hy, hz = q['head']
    sc.add('Shower fittings', X, 'aluminum', tube((hx, hy, hz - 1), (hx, hy, d.CEILING), .5), box(hx - 8, hy - 8, hx + 8, hy + 8, hz - 1.4, hz - 1), tube((hx, hy, d.CEILING - .4), (hx, hy, d.CEILING), 1.6),
           tube((x, q['valve'][0], q['valve'][1]), (x + .4, q['valve'][0], q['valve'][1]), 3.2, 36), tube((x + .4, q['valve'][0], q['valve'][1]), (x + 2, q['valve'][0], q['valve'][1]), .7), box(x + 1.4, q['valve'][0] - .4, x + 2, q['valve'][0] + .4, q['valve'][1], q['valve'][1] + 3.4),
           pipe([(x + 1.6, q['hand'][0], 36), (x + 1.6, q['hand'][0], 66)], .45), box(x, q['hand'][0] - .4, x + 1.6, q['hand'][0] + .4, 37, 38), box(x, q['hand'][0] - .4, x + 1.6, q['hand'][0] + .4, 64, 65),
           tube((x + 2.4, q['hand'][0], 60), (x + 5, q['hand'][0], 65), .55), tube((x + 5.0, q['hand'][0], 65.4), (x + 5.5, q['hand'][0], 64.5), 2.0, 28), smooth=True, sheet='A-401')
    # range hood, its vent in a painted cover to the wall cap
    x0, y0, x1, y1 = d.FIX['RANGE']['box']
    hv = next(h for h in sv.HOLES if h['id'] == 'HV')
    b = lambda a, c, z0, z1, dep: box(d.X0 + PAINT, a, d.X0 + dep, c, z0, z1)
    sc.add('Range hood', X, 'steel', b(y0, y1, 65, 67.2, 19), prism([(d.X0 + PAINT, y0 + .01), (d.X0 + 19, y0 + .01), (d.X0 + 19, y1 - .01), (d.X0 + PAINT, y1 - .01)], 67.2, lambda p: 74.5 - (p[0] - d.X0) * .35), what='by the owner, an example', sheet='A-404')
    q, (y2, y3) = d.HOOD_BOX, m.HOOD_Y
    z2, (dep, t) = q['z'][1], q['shelf']
    assert y3 >= hv['at'] + hv['dia'] / 2 + .7
    sc.add('Range hood, duct cover', X, 'limewash', b(y2, y3, *q['z'], q['d']), sheet='A-404')
    sc.add('Range hood, pine shelf', X, 'pine', b(y2, y3, z2, z2 + t, dep), sheet='A-404')
    sc.add('Range hood, pine over the shelf', X, 'pine', b(y2, y3, z2 + t, d.STRIP['z'], d.STRIP['t']), sheet='A-404')
    # the pine strip round the block walls; 16 ft boards
    for k, (a, e, c, g) in m.STRIP_BOX.items():
        n = math.ceil(max(c - a, g - e) / 192)
        for i in range(n):
            bit = lambda u, v, j: u + (v - u) * j / n + (.03 if 0 < j < n else 0) * (1 if j == i else -1)
            q = (bit(a, c, i), e, bit(a, c, i + 1), g) if c - a > g - e else (a, bit(e, g, i), c, bit(e, g, i + 1))
            sc.add(f'Pine strip {k}{i + 1}', X, 'pine', box(*q, d.STRIP['z'], d.STRIP['z'] + d.STRIP['h']), sheet='A-404')
    # the closet's shelf on its cleat, the rod under the shelf's edge, the brackets
    q, y = d.CLOSET, d.Y0
    (rn, rz, dia), z = q['rod'], q['z'] - q['t']
    sc.add('Closet shelf', X, 'pine', box(d.X_BE, y + PAINT, d.X1 - PAINT, y + q['deep'], z, q['z']), box(d.X_BE, y + PAINT, d.X1 - PAINT, y + .75, z - q['cleat'], z), sheet='A-104')
    sc.add('Closet rod', X, 'steel', tube((d.X_BE, y + rn, rz), (d.X1, y + rn, rz), dia / 2), *(part for x in m.CLOSET_BRACKETS for part in (
        box(x - .5, y + .75, x + .5, y + .95, z - 13, z - .2), box(x - .5, y + .75, x + .5, y + rn + .1, z - .2, z), tube((x, y + .85, z - 12), (x, y + 9.2, z - .1), .22), box(x - .5, y + rn - .1, x + .5, y + rn + .1, rz, z - .2))), sheet='A-104')


def equipment(sc):
    G = GL
    for h in sv.HEADS:
        H = sv.head(h)
        k, half = H['h'] / 2, H['w'] / 2
        put = lambda p, h=h, k=k: (h['at'] - h['out'] * p[1], h['y'] + h['out'] * p[0], h['z'] - k + p[2])      # p: off the wall, along it, up
        sc.add(f"Heat pump {h['id']}", Q, 'white', soft(0.05, -half, H['d'], half, 0, 2 * k, 1.6, .15).moved(put), smooth=True, sheet='M-102')
        sc.add(f"Heat pump {h['id']} louver", Q, 'grey', box(3.2, 2 - half, H['d'] - .8, half - 2, .1, .5).moved(lambda p, put=put: put((p[0], p[1], p[2] - .5))))
        if h['cover']:
            sc.add(f"Line set cover {h['id']}, inside", Q, 'white', *(box(a, b, e, g, c, t) for a, b, c, e, g, t in h['cover']), sheet='M-102')
        # outside: along the wall it stands at, and off it.  Seen from the front, s runs to the left
        k_ = h['odu']
        side = sv.odu_wall(k_)
        f = face_of(m.W[side], False)
        put = lambda x, y, side=side: (sv.wall_at(side, x if side == 'S' else y), {'E': x - d.W, 'W': -x, 'S': -y}[side])
        x0, y0, x1, y1 = sv.ODU_BOX[k_]
        (sa, sb), (na, nb) = (sorted(q) for q in zip(put(x0, y0), put(x1, y1)))
        z = G + d.ODU['pad']
        c, line = (sa + sb) / 2 + 3.5, sv.LINE[k_]                    # the fan stands left of the middle, the valves at the right end
        tall = d.ODU['h'][line]
        fan, r = z + tall / 2, min(11.2, tall / 2 - 1.4)
        sc.add(f'Outdoor unit {k_}', Q, 'white', f.box(sa, sb, z, z + tall, na, nb), sheet='M-102')
        (vs, vn), vw = put(*sv.valve(k_)), d.ODU['valve'][line] / 2
        sc.add(f'Outdoor unit {k_} valves', Q, 'white', f.box(vs - vw, vs + vw - .02, z + 1, z + 10, vn - 4, vn + 4))
        sc.add(f'Outdoor unit {k_} fan', Q, 'grey', tube(f.at(c, fan, nb), f.at(c, fan, nb + .15), r, 48), *(f.box(c - r - .2, c + r + .2, fan + q - .12, fan + q + .12, nb, nb + .5) for q in range(-int(r - 1), int(r), 2)))
        sc.add(f'Pad {k_}', S, 'concrete', f.box(sa - 3, sb + 3, G - 1.5, z, na - 3, nb + 3))
        ls = next(q for q in sv.HOLES if q['id'] == h['id'].replace('HP', 'LS'))
        s, n = sv.wall_at(side, ls['at']), d.SKIN
        sc.add(f"Line set cover {ls['id']}", Q, 'eifs', f.box(s - 1.8, s + 1.8, z + 8, ls['z'] + 3, n, n + 2.8), sheet='M-102')
        if abs(vs - s) > .5:
            sc.add(f"Line set cover {ls['id']}, foot", Q, 'eifs', f.box(min(vs, s) - 1.8, max(vs, s) + 1.8, z + 4.4, z + 8, n, n + 2.8))
            sc.add(f"Line set {ls['id']}, to the unit", Q, 'eifs', f.box(vs - 1.2, vs + 1.2, z + 4.8, z + 7.4, n + 2.8, vn - 4))
    for h in sv.HOLES:
        w = m.W[h['wall']]
        f, s = face_of(w, False), sv.wall_at(h['wall'], h['at'])
        z = h['z']
        if h['dia'] > 4:
            sc.add(f"Wall hood {h['id']}", Q, 'aluminum', f.slab([(s - 4, z - 4), (s + 4, z - 4), (s + 4, z + 4.4), (s - 4, z + 4.4)], d.SKIN, d.SKIN + .3), Mesh().join(f.slab([(s - 3.6, z - 3.4), (s + 3.6, z - 3.4), (s + 3.6, z + 4), (s - 3.6, z + 4)], d.SKIN + .3, d.SKIN + 3.8, back=[(s - 3.8, z - 3.8), (s + 3.8, z - 3.8), (s + 3.8, z + 4.2), (s - 3.8, z + 4.2)])), what=h['what'])
        elif h['id'].startswith('BIB'):
            sc.add(f"Hose bibb {h['id']}", Q, 'brass', tube(f.at(s, z, d.SKIN), f.at(s, z, d.SKIN + .5), 1.4), tube(f.at(s, z, d.SKIN + .4), f.at(s, z, d.SKIN + 4), .55), tube(f.at(s, z, d.SKIN + 3.6), f.at(s, z - 2.2, d.SKIN + 4.4), .55), tube(f.at(s, z, d.SKIN + 2.4), f.at(s, z + 1.8, d.SKIN + 2.4), .3), tube(f.at(s, z + 1.8, d.SKIN + 2.4), f.at(s, z + 2.2, d.SKIN + 2.4), 1.2), smooth=True)
        elif h['id'] in ('TP', 'PAN'):
            sc.add(f"Pipe {h['id']}", Q, 'copper', pipe([f.at(s, z, d.SKIN - .5), f.at(s, z, d.SKIN + 2.2), f.at(s, max(z - 6, G + 6) if z > 0 else z - 2, d.SKIN + 2.2)], .5), smooth=True)
    x0, y0, x1, y1 = sv.ERV_BOX
    sc.add('ERV', Q, 'white', box(x0, y0, x1, y1, sv.ERV_Z, sv.ERV_Z + d.ERV['h']), sheet='M-101')
    sc.add('ERV rails', Q, 'stud', *(box(x, y - 1.75, d.X_BW, y + 1.75, d.CEILING - 1.5, d.CEILING) for x, y in sv.RAILS), sheet='M-101')
    sc.add('ERV chains', Q, 'aluminum', *(tube((x, y, sv.ERV_Z + 1.5), (x, y, d.CEILING - 1.5), .15, 8) for x, y in sv.CHAINS), sheet='M-101')
    for what, q in (('SA', sv.SA_BOX), ('RA', sv.RA_BOX)):
        sc.add(f'Duct {what}, box', Q, 'aluminum', box(*q, d.LOW_CEILING + d.GYP + .1, sv.BOX_TOP), sheet='M-101')
    sc.add('Duct SA, lined ends', Q, 'aluminum', *(box(x0_ + (.6 if x0_ < 100 else 0), y0_, x1_ - (0 if x0_ < 100 else .6), y1_, sv.PORT_Z - 3, sv.PORT_Z + 3) for x0_, y0_, x1_, y1_ in sv.LINED_ENDS), sheet='M-101')
    for tag, runs in (('over the dropped ceiling', sv.LOW_DUCTS), ('attic', [(*q, m.DUCT_Z) for q in sv.DUCTS])):
        for k, (what, size, pts, z) in enumerate(runs):
            r = float(size[:-1]) / 2
            if tag == 'attic' and what in ('OA', 'EA'):               # flat over the tie beam, then down through the soffit
                x = pts[-1][0]
                s = -1 if x < 0 else 1
                mid_ = lambda q, s=s: q if s < 0 else d.W - q
                a = sv.FLAT_FROM if s < 0 else d.W - sv.FLAT_FROM
                top = d.BEAM_TOP + d.PLATE + sv.FOAM + sv.FLAT[1]
                b, yc, one = a + 14 * s, pts[-1][1], lambda q: max(-1, min(1, 2 ** .5 * q))
                turn = [(math.cos(i * math.pi / 8), math.sin(i * math.pi / 8)) for i in range(16)]
                sc.add(f'Duct {what}, round to flat', Q, 'aluminum', skin([[(a, yc + r * p, z + r * q) for p, q in turn], [(b, yc + sv.FLAT[0] / 2 * one(p), top - sv.FLAT[1] / 2 * (1 - one(q))) for p, q in turn]]), sheet='M-101')
                sc.add(f'Duct {what}, flat part', Q, 'aluminum', box(min(b, mid_(-5.0)), pts[-1][1] - sv.FLAT[0] / 2, max(b, mid_(-5.0)), pts[-1][1] + sv.FLAT[0] / 2, top - sv.FLAT[1], top),
                       box(min(mid_(-5.0), mid_(-11.0)), pts[-1][1] - sv.FLAT[0] / 2, max(mid_(-5.0), mid_(-11.0)), pts[-1][1] + sv.FLAT[0] / 2, d.roof_top(m.EAVE_W) - FASCIA + .6, top - 1.5), sheet='M-101')
                pts = pts[:-1] + [(a, pts[-1][1])]
            if any(i in sv.GRILLE_WALL and (x, y) == pts[-1] for i, x, y, *_ in sv.GRILLES):      # it stops behind its grille, inside the wall
                back = (.6 * r + .6) / math.dist(pts[-2], pts[-1])
                pts = pts[:-1] + [tuple(q + back * (p - q) for p, q in zip(pts[-2], pts[-1]))]
            sc.add(f'Duct {what} {k + 1}, {tag}', Q, 'aluminum', pipe([(*p, z) for p in pts], r), smooth=True, sheet='M-101')
    for what, x, y in sv.UP:
        sc.add(f'Duct {what}, riser', Q, 'aluminum', pipe([(x, y, sv.PORT_Z), (x, y, m.DUCT_Z)], 3.0), smooth=True, sheet='M-101')
    zs = d.roof_top(m.EAVE_W) - FASCIA + .3
    for c in sv.CAPS:
        x, y = c['at']
        sc.add(f"Soffit cap {c['id']}", Q, 'white', prism(circle(x, y, 3.9, 32), zs - .7, zs + .02), sheet='M-101')
        sc.add(f"Soffit cap {c['id']}, grille", Q, 'dark', prism(circle(x, y, 2.9, 32), zs - .75, zs - .65))
    q = sv.PANEL
    (z0, z1), y = q['z'], q['y']
    sc.add('Electrical panel', Q, 'white', box(q['x'] - q['w'] / 2 - .8, y - .1, q['x'] + q['w'] / 2 + .8, y + .35, z0 - .8, z1 + .8), box(q['x'] - q['w'] / 2 + 1, y + .35, q['x'] + q['w'] / 2 - 1, y + .6, z0 + 2, z1 - 2), sheet='E-101')
    for i, x, y, w, z, c, what in sv.FIXED:
        if i[0] in 'AE':
            f, s, (a, b, t) = face_of(m.W[w], False), sv.wall_at(w, y if w in 'WRE' else x), (6, 9, 4.5) if i == 'ED' else (3, 5, 3)
            sc.add(f'Box {i}', Q, 'grey', f.box(s - a, s + a, z - b, z + b, d.SKIN, d.SKIN + t), what=what)
    sc.add('Pump buttons', Q, 'white', box(sv.PUMP_BUTTONS[0][1] - 1.4, d.Y_MID + d.H6, sv.PUMP_BUTTONS[0][1] + 1.4, d.Y_MID + d.H6 + .3, 39.7, 44.3), box(d.X_BW - .3, 87, d.X_BW, 89.8, 39.7, 44.3))


def _plate(wall, x, y, z, w, h, t=.25):
    """A cover plate on a wall's face at plan (x, y): wall is a block wall's letter, or a stud wall's name and side."""
    if wall in m.W:
        k, side = m.W[wall], 1
        f = face_of(k)
        s = k.s_of((x, y))
        return f.box(s - w / 2, s + w / 2, z - h / 2, z + h / 2, T + PAINT, T + PAINT + t)
    side = wall.split()[-1]
    a, b = {'N': (0, 1), 'S': (0, -1), 'E': (1, 0), 'W': (-1, 0)}[side]
    if a:
        return box(x, y - w / 2, x + a * t, y + w / 2, z - h / 2, z + h / 2)
    return box(x - w / 2, y, x + w / 2, y + b * t, z - h / 2, z + h / 2)


def niche(sc):
    """The office's niche: its lining and shelves, a router, a switch and a small computer as examples; over P-NIC the half bath's deep shelf."""
    q, x, t = d.NICHE, sv.HOB['x'], d.PLY
    a, b, x0 = q['at'], q['at'] + q['ro'], d.X_SIDE - d.H6
    sc.add('Niche, lining', P, 'plywood', box(x0, a, x, a + t, 0, q['h']), box(x0, b - t, x, b, 0, q['h']), box(x0, a + t, d.X_SIDE + d.H6, b - t, q['h'] - t, q['h']), sheet='A-403')
    sc.add('Niche, shelves', X, 'pine', *(box(x - q['deep'], a + t, x, b - t, z - q['t'], z) for z in q['shelves']), sheet='A-403')
    z = q['shelves']
    sc.add('Niche, network gear', X, 'dark', box(x - 7.5, 120, x - 1, 131, z[1], z[1] + 1.7), box(x - 7.5, 107, x - 1, 115, z[2], z[2] + 2.2), *(box(x - 7 + 5 * i, 107.4, x - 6.6 + 5 * i, 107.8, z[2] + 2, z[2] + 8) for i in (0, 1)),
           box(x - 8, 121, x - 1, 128, z[2], z[2] + 2.2), what='the owner\'s, examples')
    sc.add('Niche, books and boxes', X, 'sheet', box(x - 8, 105, x - 1, 117, z[3], z[3] + 6), box(x - 8, 120, x - 1, 132, z[4], z[4] + 5.5), what='the owner\'s, examples')
    u = d.LINEN
    sc.add('Linen, deep shelf', X, 'pine', box(d.X_SIDE + d.H6, d.Y_WET + d.H6, d.X_LAU + d.H6, d.Y_OFF - d.H6, u['deep'] - u['t'], u['deep']), sheet='A-401')


def small(sc):
    """Outlets, switches, lights, alarms, grilles."""
    me, dk, wp = Mesh(), Mesh(), Mesh()
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if k == 'wp':
            f, s = face_of(m.W[w], False), sv.wall_at(w, y if w in 'WRE' else x)
            wp.join(f.box(s - 1.8, s + 1.8, z - 2.8, z + 2.8, d.SKIN, d.SKIN + 2.2))
            continue
        big = k in ('range', 'dryer', 'washer')
        me.join(_plate(w, x, y, z, 4.6 if big else 2.8, 4.6))
        for q in ((0,) if big else (-.8, .8)):
            dk.join(_plate(w, x, y, z + q, 1.2, 1.0 if not big else 1.6, .28))
    for x, y, w, s in sv.SWITCHES:
        me.join(_plate(w, x, y, 48, 1.0 + 1.8 * len(s), 4.6))
        for i in range(len(s)):
            q = (i - (len(s) - 1) / 2) * 1.8
            me.join(_plate(w, x + (q if w[-1] in 'NS' else 0), y + (0 if w[-1] in 'NS' else q), 48, 1.3, 2.6, .36))
    for i, x, y, z, t in sv.DATA[:4]:
        side = {'J1': 'P-NIC W', 'J2': 'P-SIDE W', 'J3': 'P-MID N', 'J4': 'P-MID S'}[i]
        me.join(_plate(side, x, y, z, 2.8, 4.6))
    x = sv.HOB['x']
    me.join(_plate('P-NIC W', x, sv.HOB['y'], sv.HOB['z'], 12, 12))      # the data pull box
    niche(sc)
    me.join(_plate('P-BED E', d.X_BE, sv.SERVICE[-1][1], 24, 12, 16))      # the panel over the main shutoff
    (x, z), y = d.WH['alarm'], d.Y_WH - d.T4 / 2
    sc.add('Water alarm', Q, 'white', _plate('P-WH S', x, y, z, 4, 3.2, 1.1), what='its sensor lies in the water heater\'s pan', sheet='M-103')
    sc.add('Cover plates', Q, 'white', me, sheet='E-101')
    sc.add('Cover plates, slots', Q, 'grey', dk)
    sc.add('Outlet boxes outside', Q, 'grey', wp)
    rim, lamp = Mesh(), Mesh()
    for i, x, y, k, s in sv.LIGHTS:
        if k == 'round':
            z = m.ceiling(x, y)
            g = d.VAULT * (1 if x < d.RIDGE_X else -1) if d.Y_MID < y < d.Y1 else 0.0
            at = lambda k_, x=x, y=y, z=z, g=g: (lambda p: z - k_ + g * (p[0] - x))
            rim.join(prism(circle(x, y, 3.7, 40), at(.9), at(-.05)))
            lamp.join(prism(circle(x, y, 3.0, 40), at(1.05), at(.88)))
        elif k == 'small':
            z = m.ceiling(x, y)
            rim.join(prism(circle(x, y, 3.75, 40), z - .6, z + .05))
            lamp.join(prism(circle(x, y, 3.3, 40), z - .7, z - .58))
        elif k == 'bar':
            if i == 'H1':
                rim.join(box(x, y - 12, x + 1.2, y + 12, sv.BAR_Z - 2.2, sv.BAR_Z + 2.2))
                lamp.join(box(x + 1.2, y - 11.6, x + 3.4, y + 11.6, sv.BAR_Z - 1.5, sv.BAR_Z + 1.5))
            else:
                rim.join(box(x - 12, y - 1.2, x + 12, y, sv.BAR_Z - 2.2, sv.BAR_Z + 2.2))
                lamp.join(box(x - 11.6, y - 3.4, x + 11.6, y - 1.2, sv.BAR_Z - 1.5, sv.BAR_Z + 1.5))
        elif k == 'wall':
            rim.join(box(x - 2.5, d.L + d.SKIN, x + 2.5, d.L + d.SKIN + 4, 68, 76))
            lamp.join(box(x - 1.9, d.L + d.SKIN + .6, x + 1.9, d.L + d.SKIN + 3.4, 67.8, 68.0))
    sc.add('Lights', Q, 'dark', rim, sheet='E-102')
    sc.add('Lights, lenses', Q, 'lamp', lamp)
    al = Mesh()
    for i, x, y, t in sv.ALARMS:
        z = d.vault(x) if d.Y_MID < y < d.Y1 else d.CEILING
        g = d.VAULT * (1 if x < d.RIDGE_X else -1) if d.Y_MID < y < d.Y1 else 0.0
        al.join(prism(circle(x, y, 2.8, 32), lambda p, x=x, z=z, g=g: z - 1.5 + g * (p[0] - x), lambda p, x=x, z=z, g=g: z + .05 + g * (p[0] - x)))
    sc.add('Alarms', Q, 'white', al, sheet='E-103')
    gr, sl = Mesh(), Mesh()
    for i, x, y, t, c, b in sv.GRILLES:
        if i in sv.GRILLE_WALL:
            wall, z = sv.GRILLE_WALL[i]
            w, h = sv.GRILLE
            gr.join(_plate(wall, x, y, z, w + 1.5, h + 1.5, .35))
            for j in range(-3, 4):
                sl.join(_plate(wall, x, y, z + j * .75, w - .4, .32, .41))
            continue
        z = m.ceiling(x, y)
        g = d.VAULT * (1 if x < d.RIDGE_X else -1) if y > d.Y_MID else 0.0
        q = lambda k_, x=x, z=z, g=g: (lambda p: z - k_ + g * (p[0] - x))
        gr.join(prism([(x - 4, y - 4), (x + 4, y - 4), (x + 4, y + 4), (x - 4, y + 4)], q(.35), q(-.05)))
        for j in range(-3, 4):
            sl.join(prism([(x - 3.2, y + j * .9 - .2), (x + 3.2, y + j * .9 - .2), (x + 3.2, y + j * .9 + .2), (x - 3.2, y + j * .9 + .2)], q(.4), q(.34)))
    sc.add('Fresh air grilles', Q, 'white', gr, sheet='M-101')
    sc.add('Fresh air grilles, slots', Q, 'dark', sl)
    q, sides = sv.T3, (('P-MID N', d.Y_MID + d.H6), ('P-MID S', d.Y_MID - d.H6))
    sc.add('Dryer air T-3', Q, 'white', *(_plate(w, q['x'], y, q['z'], q['w'], q['h'], .35) for w, y in sides), sheet='A-402')
    sc.add('Dryer air T-3, slots', Q, 'dark', *(_plate(w, q['x'], y, q['z'] + .8 * j, q['w'] - 1.6, .34, .41) for w, y in sides for j in range(-4, 5)))


def build(swing=1.0):
    """The whole house.  swing: how far the inside doors stand open, 0 to 1 (the entry door is always drawn shut)."""
    sc = Scene()
    for fn in (foundation, masonry, beams, eifs, roof, porch, ceilings):
        fn(sc)
    partitions(sc, swing)
    for fn in (windows, fixtures, equipment, small):
        fn(sc)
    names = [o['name'] for o in sc.objects]
    assert len(set(names)) == len(names), sorted({n for n in names if names.count(n) > 1})
    return sc


def check(sc):
    """Every solid is closed and right side out; returns what is not."""
    return [(o['name'], o['mesh'].open_edges(), round(o['mesh'].volume(), 2)) for o in sc.objects if 'mesh' in o and (o['mesh'].open_edges() or o['mesh'].volume() <= 0)]


if __name__ == '__main__':
    s = build()
    print(len(s.objects), 'objects;', sum(o['props'].get('blocks', 0) for o in s.objects), 'blocks; bad:', check(s))
