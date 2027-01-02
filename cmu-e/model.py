"""Geometry worked out from design.py: walls, block courses, bars, roof, rooms, areas.  Inches; plan x east, y north, z up from the finished floor."""
import math
from collections import Counter

import design as d

DIRS = {'N': (0, 1), 'E': (1, 0), 'S': (0, -1), 'W': (-1, 0)}


def area(p):
    return abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(p, p[1:] + p[:1]))) / 2


def grow(ring, r):
    """A clockwise ring of square corners with every side moved out by r."""
    out = []
    for p, q, s in zip(ring[-1:] + ring[:-1], ring, ring[1:] + ring[:1]):
        u, v = unit(p, q), unit(q, s)
        nu, nv = (-u[1], u[0]), (-v[1], v[0])                       # left of a clockwise run: outside
        out.append((q[0] + r * (nu[0] + nv[0]), q[1] + r * (nu[1] + nv[1])))
    return out


def unit(a, b):
    n = math.dist(a, b)
    return (b[0] - a[0]) / n, (b[1] - a[1]) / n


# ---------------------------------------------------------------- walls
class Wall:
    def __init__(self, i):
        self.name = d.WALLS[i]
        (self.k0, self.a), (self.k1, self.b) = d.CORNERS[i], d.CORNERS[(i + 1) % len(d.CORNERS)]
        self.u = unit(self.a, self.b)
        self.n = (-self.u[1], self.u[0])                             # to the outside
        self.L = math.dist(self.a, self.b)

    def at(self, s, t=0.0):
        """The point s along the wall, t inches in from the block's outside face."""
        return self.a[0] + self.u[0] * s - self.n[0] * t, self.a[1] + self.u[1] * s - self.n[1] * t

    def s_of(self, p):
        return (p[0] - self.a[0]) * self.u[0] + (p[1] - self.a[1]) * self.u[1]


WALLS = [Wall(i) for i in range(len(d.WALLS))]
W = {w.name: w for w in WALLS}
CONVEX = [area([a for _, a in d.CORNERS]) and (WALLS[i - 1].u[0] * WALLS[i].u[1] - WALLS[i - 1].u[1] * WALLS[i].u[0]) < 0 for i in range(len(WALLS))]
OUT = [p for _, p in d.CORNERS]
SKIN = grow(OUT, d.SKIN)
FOAM = grow(OUT, d.FOAM_T)
INNER = grow(OUT, -d.WALL_T)
for o in d.OPENINGS:
    w = W[o['wall']]
    o.update(e=o['s'] + o['w'], a=w.at(o['s']), b=w.at(o['s'] + o['w']), h=o['head'] - o['sill'], mid=w.at(o['s'] + o['w'] / 2))
OPEN = {o['mark']: o for o in d.OPENINGS}


def beam_top(wall, s):
    """Top of the tie beam at s, AFF."""
    if wall in 'WES':
        return d.BEAM_TOP
    if wall == 'R':
        return d.R_BEAM_TOP
    return d.rake_beam_top(W[wall].at(s)[0])


def beam_bottom(wall, s):
    """The beam's underside: level on W, E and S, but a course lower over each window; stepped, a course at a time, on N and B; higher on R."""
    if wall in 'WES':
        return d.WIN_HEAD if any(o['wall'] == wall and o['s'] < s < o['e'] for o in d.OPENINGS) else d.BLOCK_H
    if wall == 'R':
        return d.R_BLOCK
    m = 16 * math.floor((s + 1e-6) / 16)                             # steps in whole 16" blocks
    low = min(beam_top(wall, max(0.0, m)), beam_top(wall, min(W[wall].L, m + 16)))
    return 8 * math.floor((low - d.BEAM_MIN) / 8 + 1e-9)


def block_top(wall, s):
    """Top of the block: on W, E and S the beam itself is block, but at the corners K2 and K5, poured with the sloping beams they meet; on N, B and R the poured beam's underside."""
    if wall in 'WES' and not (wall == 'W' and s > W['W'].L - 8 or wall == 'E' and s < 8):
        return d.BEAM_TOP
    return beam_bottom(wall, s)


def beam_unit(wall, a, b, z):
    """Is the block from a to b in the course from z up a bond beam unit: one of the beam's two level courses, or of the third one over a window and past it?"""
    return wall in 'WES' and (z >= d.BLOCK_H or z >= d.WIN_HEAD and any(o['wall'] == wall and a < o['e'] + d.BEAM_LAP - .1 and b > o['s'] - d.BEAM_LAP + .1 for o in d.OPENINGS))


def pour(q):
    """The outline (s, z) of a pour, from its low end, counterclockwise; the round window's panel runs up to the stepped underside of the sloping beam."""
    a, b, z0, z1 = q['s0'], q['s1'], q['z0'], q['z1']
    if q['id'] != 'PANEL':
        return [(a, z0), (b, z0), (b, z1), (a, z1)]
    s, top = a, []
    while s < b:
        z = min(z1, beam_bottom(q['wall'], s + 4))
        top += [(s, z), (s + 8, z)]
        s += 8
    return [(b, z0), (a, z0)] + [p for i, p in enumerate(top) if not (0 < i < len(top) - 1 and top[i - 1][1] == p[1] == top[i + 1][1]) ]


# ---------------------------------------------------------------- courses: every wall is whole 8" modules, laid in running bond
def start(i, c):
    """Where wall i's course c begins and ends: at a corner one wall runs through, on alternate courses."""
    w = WALLS[i]
    def through(j, first):
        """Corner j: is the incoming wall (first False: the outgoing one) the one that runs through on this course?"""
        # chosen so that every course is whole 16" blocks between corners
        return PATTERN[j][c % 2] == ('in' if first else 'out')
    s0 = 0.0 if CONVEX[i] else 0.0
    j, k = i, (i + 1) % len(WALLS)
    if CONVEX[j]:
        s0 = 0.0 if through(j, False) else 8.0
    else:
        s0 = -8.0 if through(j, False) else 0.0
    if CONVEX[k]:
        s1 = w.L if through(k, True) else w.L - 8.0
    else:
        s1 = w.L + 8.0 if through(k, True) else w.L
    return s0, s1


# which wall runs through at each corner, on the odd-numbered courses (1, 3 ...) and the even ones: 'in' the wall that ends there, 'out' the one that begins
PATTERN = [('out', 'in'), ('out', 'in'), ('in', 'out'), ('in', 'out'), ('in', 'out'), ('in', 'out')]
for i in range(len(WALLS)):
    for c in (0, 1):
        s0, s1 = start(i, c)
        assert (s1 - s0) % 16 == 0, (WALLS[i].name, c, s0, s1)


def courses(i):
    """[(course, z0, [(s0, s1)])] of wall i: the blocks between the openings and the pours, on the 8" module."""
    w, out = WALLS[i], []
    top = max(block_top(w.name, s + 4) for s in range(0, int(w.L), 8))
    for c in range(int(top // 8)):
        z = 8.0 * c
        s0, s1 = start(i, c)
        row, s = [], s0
        while s < s1 - 1e-6:
            a, b = s, s + 16.0
            cells = [(a, a + 8), (a + 8, b)]
            keep = []
            for q0, q1 in cells:
                m = min(max((q0 + q1) / 2, 0.01), w.L - 0.01)
                if z + 8 > block_top(w.name, m) + 1e-6:
                    continue
                if any(o['wall'] == w.name and q0 < o['e'] - 1e-6 and q1 > o['s'] + 1e-6 and z < o['head'] - 1e-6 and z + 8 > o['sill'] + 1e-6 for o in d.OPENINGS):
                    continue
                if any(p['wall'] == w.name and q0 < p['s1'] - 1e-6 and q1 > p['s0'] + 1e-6 and p['z0'] < z + 7.9 and z < p['z1'] - 0.1 for p in d.POURS):
                    continue
                keep.append((q0, q1))
            if len(keep) == 2:
                row.append((a, b))
            else:
                row += keep
            s = b
        out.append((c, z, row))
    return out


COURSES = {w.name: courses(i) for i, w in enumerate(WALLS)}


def count_blocks():
    """Blocks above the slab: whole and half ones, and the whole and half bond beam units of the beams of walls W, E and S."""
    c = Counter()
    for w, cs in COURSES.items():
        for _, z, row in cs:
            for a, b in row:
                c['beam ' * beam_unit(w, a, b, z) + ('whole' if b - a == 16 else 'half')] += 1
    return c


# ---------------------------------------------------------------- bars: one #5 in the cell at s, inches along the wall; corner, jambs, then 48" apart at most
def bars(w):
    """[(s, kind)]: 'full' runs from the slab to the beam; 'sill' stands under a window."""
    ops = sorted((o for o in d.OPENINGS if o['wall'] == w.name and o['kind'] != 'round'), key=lambda o: o['s'])
    must = {4.0, w.L - 4.0}
    if w.name == 'R':
        must = {4.0, w.L + 4.0}                                       # the cell in the inside corner itself
    for o in ops:
        if o['mark'] == 'D1':
            continue                                                  # its jambs are poured: S-501
        must |= {o['s'] - 4.0, o['e'] + 4.0}
    if w.name == 'N':
        must -= {92.0, 156.0}                                         # in the poured piers
        must |= {244.0}                                               # the second cell under the E end of the lintel
    if w.name == 'S':
        must |= {148.0}
    full, out = sorted(must), []
    for a, b in zip(full, full[1:]):
        out.append((a, 'full'))
        gap = [o for o in ops if o['s'] > a and o['e'] < b]
        n = math.ceil((b - a) / 48.0 - 1e-9)
        for i in range(1, n):
            s = 8 * round((a + (b - a) * i / n - 4) / 8) + 4
            if w.name == 'N' and s < 244:
                continue                                              # the sill bars, below
            if w.name == 'W' and s == 348:
                s = 356                                               # the range hood's vent takes that cell
            if w.name == 'E' and s == 252:
                s = 260                                               # the data conduit passes under the edge beside it
            out.append((s, 'sill' if gap else 'full'))
    out.append((full[-1], 'full'))
    if w.name == 'N':
        out += [(52.0, 'sill'), (196.0, 'sill')]                      # the middle of W1 and of W2
        out += [(s, 'gable') for s in (52.0, 92.0, 132.0, 172.0, 204.0)]      # from the poured lintel up into the sloping beam; 92 and 132 beside RW1
    return out


BARS = {w.name: bars(w) for w in WALLS}
PIER_BARS = {p['id']: (p['s0'] + 2.5, p['s1'] - 2.5) for p in d.POURS if p['id'].startswith('PIER')}      # s of the bars in the poured piers, (2) at each
DOWELS = sum(k != 'gable' for b in BARS.values() for _, k in b) - 5 + 8                    # a corner bar counts once; each poured pier has 4


# ---------------------------------------------------------------- stud walls and doors
PART = {p['id']: p for p in d.PARTITIONS}
for p in d.PARTITIONS:
    p['ew'] = abs(p['a'][1] - p['b'][1]) < 1e-6                      # runs E-W
    p['L'] = math.dist(p['a'], p['b'])
    h = p['t'] / 2
    p['box'] = (p['a'][0], p['a'][1] - h, p['b'][0], p['b'][1] + h) if p['ew'] else (p['a'][0] - h, p['a'][1], p['b'][0] + h, p['b'][1])
DOOR = {o['mark']: o for o in d.DOORS}
for o in d.DOORS:
    p = PART[o['wall']]
    o.update(ew=p['ew'], c=p['a'][1] if p['ew'] else p['a'][0], t=p['t'], mid=o['at'] + o['ro'] / 2)


def gaps(p):
    """[(from, to, top AFF)] of the openings in stud wall p: its doors, and the niche."""
    out = [(DOOR[k]['at'], DOOR[k]['at'] + DOOR[k]['ro'], d.BARN['ro_h'] if DOOR[k]['hinge'] == 'barn' else d.DOOR_RO_H) for k in p['doors']]
    q = d.NICHE
    return sorted(out + [(q['at'], q['at'] + q['ro'], q['h'])] * (p['id'] == q['wall']))


def solids(p):
    """The boxes of stud wall p between its openings."""
    x0, y0, x1, y1 = p['box']
    lo, hi = (x0, x1) if p['ew'] else (y0, y1)
    out, s = [], lo
    for a, b, _ in gaps(p):
        out.append((s, a))
        s = b
    out.append((s, hi))
    return [(a, y0, b, y1) if p['ew'] else (x0, a, x1, b) for a, b in out]


def leaf(o):
    """A hinged inside door: hinge point, the leaf's tip open, the jamb point it closes on, start and end angles of its swing."""
    x0, x1 = o['at'] + (o['ro'] - o['leaf']) / 2, o['at'] + (o['ro'] + o['leaf']) / 2
    y = o['c'] + (o['t'] / 2 if o['swing'] == 'N' else -o['t'] / 2)
    h, t = (x1, x0) if o['hinge'] == 'E' else (x0, x1)
    s = 1 if o['swing'] == 'N' else -1
    return dict(h=(h, y), tip=(h, y + s * o['leaf']), shut=(t, y), a0=90.0 * s, a1=180.0 if t < h and s > 0 else -180.0 if t < h else 0.0, r=o['leaf'])


# ---------------------------------------------------------------- roof
EAVE_W, EAVE_E = -d.OH, d.W + d.OH
ROOF_S, ROOF_N, ROOF_NOOK = -d.OH, d.L + d.OH, d.L + d.NOOK + d.OH
NOOK_E = d.NOOK + d.OH                                                # the roof over the nook ends here
ROOF_W = [(EAVE_W, ROOF_S), (d.RIDGE_X, ROOF_S), (d.RIDGE_X, ROOF_N), (NOOK_E, ROOF_N), (NOOK_E, ROOF_NOOK), (EAVE_W, ROOF_NOOK)]
ROOF_E = [(d.RIDGE_X, ROOF_S), (EAVE_E, ROOF_S), (EAVE_E, ROOF_N), (d.RIDGE_X, ROOF_N)]
ROOF_RING = [(EAVE_W, ROOF_S), (EAVE_W, ROOF_NOOK), (NOOK_E, ROOF_NOOK), (NOOK_E, ROOF_N), (EAVE_E, ROOF_N), (EAVE_E, ROOF_S)]
P = d.PORCH
PORCH_RING = [(P['x0'], P['y0']), (P['x0'], P['y1']), (P['x1'], P['y1']), (P['x1'], P['y0'])]
_f = (1 + d.PITCH ** 2) ** 0.5
ROOF_SF = (area(ROOF_W) + area(ROOF_E)) * _f / 144
PORCH_SF = area(PORCH_RING) / 144
PORCH_Z = (d.PORCH_SLAB['top'], d.PORCH_SLAB['top'] - d.PORCH_SLAB['slope'] * (P['y1'] - P['y0']))      # its top at wall N and at its N edge
VAULTED = [y for y in d.TRUSSES if y > d.Y_MID + 1]


def porch_under(y):
    return d.PORCH['under'] - d.PORCH['slope'] * (y - d.L)


def ceiling(x, y):
    """Underside of the ceiling over a point of the floor, AFF: the vault, the half bath's dropped one, or the flat one."""
    if d.Y_MID < y < d.Y1:
        return d.vault(x)
    return d.LOW_CEILING if any(a <= x <= c and b <= y <= e for a, b, c, e in d.LOW_BOX) else d.CEILING


DUCT_Z = d.CEILING + d.GYP + d.WOOL[0] + 4.0                          # middle of the attic ducts: on the lower chords


def truss_gap(y):
    """Clear width of the truss bay at y."""
    return min(t for t in d.TRUSSES if t > y) - max(t for t in d.TRUSSES if t <= y) - 1.5


def truss(y):
    """The members of the truss at y, [(name, (x, z), (x, z))], centerlines of the chords' outer edges."""
    zt = lambda x: d.deck_under(x)
    base = d.BEAM_TOP + d.PLATE
    top = [('top', (-d.OH, zt(-d.OH)), (d.RIDGE_X, zt(d.RIDGE_X))), ('top', (d.W + d.OH, zt(d.W + d.OH)), (d.RIDGE_X, zt(d.RIDGE_X)))]
    if y in VAULTED:
        zb = lambda x: d.vault(x) + d.GYP
        k = [d.X0, 62.0, 119.0, d.RIDGE_X]
        web = []
        for m in (lambda x: x, lambda x: d.W - x):
            web += [('web', (m(62.0), zt(62.0)), (m(62.0), zb(62.0))), ('web', (m(62.0), zb(62.0)), (m(119.0), zt(119.0))),
                    ('web', (m(119.0), zt(119.0)), (m(119.0), zb(119.0))), ('web', (m(119.0), zb(119.0)), (d.RIDGE_X, zt(d.RIDGE_X)))]
        web.append(('web', (d.RIDGE_X, zt(d.RIDGE_X)), (d.RIDGE_X, zb(d.RIDGE_X))))
        bot = [('bot', (0.0, base), (d.RIDGE_X, zb(d.RIDGE_X))), ('bot', (d.W, base), (d.RIDGE_X, zb(d.RIDGE_X)))]
    else:
        web = []
        for m in (lambda x: x, lambda x: d.W - x):
            web += [('web', (m(88.0), zt(88.0)), (m(117.0), base)), ('web', (m(117.0), base), (d.RIDGE_X, zt(d.RIDGE_X)))]
            web += [('web', (m(88.0), zt(88.0)), (m(58.0), base))]
        bot = [('bot', (0.0, base), (d.W, base))]
    return top + bot + web


# ---------------------------------------------------------------- the pine strip on the block walls of the kitchen and living room; the cover over the hood's duct; the screen
_y, _t = d.Y_WH - d.T4 / 2, d.STRIP['t']
STRIP_BOX = {'W': (d.X0, d.Y_MID + d.H6, d.X0 + _t, _y), 'R': (d.XN - _t, d.Y1 - _t, d.XN, _y), 'N': (d.XN, d.Y1 - _t, d.X1, d.Y1), 'E': (d.X1 - _t, d.Y_MID + d.H6, d.X1, d.Y1 - _t)}      # wall: plan box
STRIP_FT = sum(max(b[2] - b[0], b[3] - b[1]) for b in STRIP_BOX.values()) / 12
HOOD_TO = 352.0                                                       # the duct cover's N end, past the hole HV
HOOD_Y = (d.FIX['RANGE']['box'][1], HOOD_TO)                          # from the hood's S side, its left one seen from the room
SCREEN_Y = (OPEN['WV']['mid'][1] - d.SCREEN['w'] / 2, OPEN['WV']['mid'][1] + d.SCREEN['w'] / 2)
SCREEN_BOX = (d.X1 - _t - d.SCREEN['d'], SCREEN_Y[0], d.X1 - _t, SCREEN_Y[1])
SCREEN_Z = (d.SPRING_WHITE - d.SCREEN['drop'], d.SPRING_WHITE - d.SCREEN['case'], d.SPRING_WHITE)      # lowered: its lower edge; raised: the case


def sill_size(mark):
    """An inside marble sill: length, depth."""
    return OPEN[mark]['w'] - 2 * d.SILLS['gap'] + d.JOINT, d.WALL_T - d.FRAME_AT[1] + d.SILLS['into']


def sill_top(mark):
    """Top of the grouted course under a window, AFF: lower under the granite counter, by the stone and its bed."""
    return OPEN[mark]['sill'] - (d.GRANITE['t'] + d.GRANITE['bed']) * (mark in d.BRACKETS)


def counter():
    """The granite counter of W1, one piece: length, depth, pounds."""
    a, b = OPEN['W1']['w'] + d.JOINT, d.GRANITE['out'] + d.WALL_T + d.GRANITE['into']
    return a, b, a * b * d.GRANITE['t'] / 1728 * 170


def aisle(a, b):
    """Free floor E-W between fixture a and fixture b, E of it."""
    return d.FIX[b]['box'][0] - d.FIX[a]['box'][2]


CLOSET_BRACKETS = [d.X_BE + (d.X1 - d.X_BE) * (i + 1) / (d.CLOSET['brackets'] + 1) for i in range(d.CLOSET['brackets'])]      # x


# ---------------------------------------------------------------- rooms and areas
def room_area(r):
    return sum((x1 - x0) * (y1 - y0) for x0, y0, x1, y1 in r['box']) / 144


ROOM_SF = {r['name']: room_area(r) for r in d.ROOMS if r['box']}
AREAS = dict(eifs=area(SKIN) / 144, block=area(OUT) / 144, inside=area(INNER) / 144, roof=ROOF_SF, porch=PORCH_SF,
             cover=(area(ROOF_RING) + area(PORCH_RING) - (NOOK_E - d.NOOK) * (P['y1'] - P['y0'])) / 144)
VOLUME = AREAS['inside'] * d.CEILING / 12 + (d.X1 - d.X0) * (d.Y1 - d.Y_MID) * (d.vault(d.RIDGE_X) - d.CEILING) / 2 / 1728
PERIM = sum(w.L for w in WALLS)


# ---------------------------------------------------------------- the lot
def to_w_line(p):
    """Feet from a lot point (a, n) to the W property line."""
    return p[0] * d.W_LINE[1] - p[1] * d.W_LINE[0]


SITE_RING = [d.site(p) for p in OUT]


def site_ring(ring):
    return [((d.SITE_W_FT + (x + d.SKIN) / 12), (d.SITE_S_FT + (y + d.SKIN) / 12)) for x, y in ring]


def inside(p, ring):
    c = False
    for a, b in zip(ring, ring[1:] + ring[:1]):
        if (a[1] > p[1]) != (b[1] > p[1]) and p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]):
            c = not c
    return c


def seg_dist(p, a, b):
    L2 = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2
    t = max(0.0, min(1.0, ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / L2))
    return math.dist(p, (a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t))


def ring_dist(p, ring):
    return 0.0 if inside(p, ring) else min(seg_dist(p, a, b) for a, b in zip(ring, ring[1:] + ring[:1]))


DIG = grow([OUT[0], OUT[1], (P['x1'], P['y1']), (P['x1'], P['y0']), OUT[4], OUT[5]], 12.0)      # the digging: slab edge, porch slab, 12" of working room
# the ground raised beside the house and the porch: a strip, then a slope down to today's ground
YARD = [SKIN[0], SKIN[1], (P['x1'], SKIN[1][1]), (P['x1'], SKIN[4][1]), SKIN[4], SKIN[5]]
BANK_W = d.BANK['flat'] + (d.RAISE - d.BANK['fall']) * d.BANK['slope']


def bank(w, p):
    """The line w out from the yard, but p from the porch's N edge."""
    a = grow(YARD, w)
    return [a[0], a[1], (SKIN[2][0] + w, a[1][1]), (SKIN[2][0] + w, P['y1'] + p), (a[2][0], P['y1'] + p), *a[3:]]


STRIP_RING, BANK_RING = bank(d.BANK['flat'], 2.0), bank(BANK_W, d.BANK['porch'])
_x = OPEN['D1']['mid'][0]
LANDING = (_x - d.LANDING['w'] / 2, P['y1'], _x + d.LANDING['w'] / 2, P['y1'] + d.LANDING['deep'])
# stone where the roof's water falls: the strip beside walls W and E as long as the eaves, and the bank along the porch's N edge, but not at the landing
_f = d.SKIN + d.BANK['flat']
STONE = {'W': (-_f, ROOF_S, 0.0, ROOF_NOOK), 'E': (d.W, ROOF_S, d.W + _f, ROOF_N), 'porch, W part': (d.NOOK + d.SKIN, P['y1'], LANDING[0], P['y1'] + d.BANK['porch']), 'porch, E part': (LANDING[2], P['y1'], P['x1'], P['y1'] + d.BANK['porch'])}
STONE_SF = sum((q[2] - q[0]) * (q[3] - q[1]) for q in STONE.values()) / 144
assert d.SKIN + 12 <= d.DRIP <= _f - 8, 'the roof water misses the stone'
FILL_CY = (area(YARD) * d.RAISE + (area(STRIP_RING) - area(YARD)) * (d.RAISE - d.BANK['fall'] / 2) + (area(BANK_RING) - area(STRIP_RING)) * (d.RAISE - d.BANK['fall']) / 2) / 46656      # what the raise takes, compacted, under the house and beside it


def tree_rows():
    """Per tree: critical root circle (1 ft per inch of trunk), the part of it that is dug (slab edge, porch slab, 1 ft of working room round both), the part beside that where the ground is raised,
    distance trunk to dig."""
    dig, bank = [site_ring(DIG)], site_ring(BANK_RING)
    rows, h = [], 0.25
    for t in d.TREES:
        r, (a, n) = t['dbh'], t['at']
        m, hit, up = int(r / h) + 1, 0, 0
        for i in range(-m, m):
            for j in range(-m, m):
                p = (a + (i + .5) * h, n + (j + .5) * h)
                if (p[0] - a) ** 2 + (p[1] - n) ** 2 <= r * r:
                    if any(inside(p, q) for q in dig):
                        hit += 1
                    elif inside(p, bank):
                        up += 1
        rows.append(dict(t, r=r, circle=math.pi * r * r, dug=hit * h * h, pct=100 * hit * h * h / (math.pi * r * r), raised=100 * up * h * h / (math.pi * r * r), away=min(ring_dist(t['at'], q) for q in dig)))
    return rows


def rect(a, n, w, h):
    return [(a, n), (a + w, n), (a + w, n + h), (a, n + h)]


def septic():
    q = d.SEPTIC
    tr = {k: rect(*v, q['w']) for k, v in {**q['trench'], **q['reserve']}.items()}
    return tr, rect(*q['tank'])


# ---------------------------------------------------------------- checks of the design itself
def check():
    assert AREAS['eifs'] <= 950, AREAS
    for m, s in d.FIX.items():
        x0, y0, x1, y1 = s['box']
        assert x0 >= d.X0 - .01 and y0 >= d.Y0 - .01 and x1 <= d.X1 + .01 and y1 <= d.YN + .01, (m, 'outside the room')
        for p in d.PARTITIONS:
            for a0, b0, a1, b1 in solids(p):
                assert not (x0 < a1 - .01 and x1 > a0 + .01 and y0 < b1 - .01 and y1 > b0 + .01), (m, 'in stud wall', p['id'], s['box'], (a0, b0, a1, b1))
    p, t = d.FIX['PANTRY']['box'], d.FIX['TBL']['box']
    assert abs(p[1] - t[3] - 2) < .01 and .9 < d.Y_WH - d.T4 / 2 - p[3] < 1.1, 'the shelves between the work table and the heater panel'
    n, a = d.NICHE, PART['P-NIC']['box']
    assert a[0] - PART['P-SIDE']['box'][0] >= n['deep'] + .5 and abs(a[2] + 18 - PART['P-LAU']['box'][2]) < .01, 'niche, shelves'
    day, s = d.FIX['DAYBED']['box'], SCREEN_BOX
    assert day[2] <= s[0] or day[3] <= s[1], 'the lowered screen meets the daybed'
    assert d.STRIP['z'] == d.WIN_HEAD + 4 and d.HOOD_BOX['z'][1] + d.HOOD_BOX['shelf'][1] < d.STRIP['z'], 'strip, hood box'
    f = d.FIXTURES
    pairs = [(a['id'], b['id']) for i, a in enumerate(f) for b in f[i + 1:] if a['box'][0] < b['box'][2] - .01 and a['box'][2] > b['box'][0] + .01
             and a['box'][1] < b['box'][3] - .01 and a['box'][3] > b['box'][1] + .01]
    assert set(pairs) <= {('CTR', 'ICE'), ('DESK', 'DESK CHAIR')}, pairs
    return True


if __name__ == '__main__':
    check()
    print({k: round(v, 1) for k, v in AREAS.items()}, round(VOLUME), round(PERIM / 12, 1))
    print({k: round(v, 1) for k, v in ROOM_SF.items()})
    print(count_blocks(), DOWELS)
    for w in WALLS:
        print(w.name, w.L / 12, BARS[w.name])
    print([(s, beam_bottom('N', s), round(beam_top('N', s), 1)) for s in range(0, 289, 16)])
    print(beam_bottom('B', 4), beam_top('B', 0), beam_bottom('B', 50), beam_top('B', 64), d.R_BEAM_TOP)
    print('raised ground:', BANK_W, 'in. wide,', round(FILL_CY, 1), 'CY')
    for r in tree_rows():
        print(r['name'], {k: round(r[k], 1) for k in ('circle', 'dug', 'pct', 'raised', 'away')})
