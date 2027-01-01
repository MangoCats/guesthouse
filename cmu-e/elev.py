"""A-201, A-202: the four elevations, drawn from the model."""
import design as d
import model as m
import services as sv
from book import sheet
from sheet import *                                                   # noqa: F401,F403

GL = -d.FF_GRADE
MET = '#e4e8ea'
FASCIA = 6.5
_t = d.roof_top
_u = lambda x: _t(x) - FASCIA                                         # bottom of the edge metal


class Side:
    """One elevation: h(x, y) is the place of a plan point on the paper."""

    def __init__(self, sh, side, ox, oy, ratio=48):
        self.side = side
        self.f = {'N': lambda x, y: -x, 'S': lambda x, y: x, 'E': lambda x, y: y, 'W': lambda x, y: -y}[side]
        self.v = sh.view(ox, oy, ratio, 0, 0)

    def at(self, wall, a):
        """Paper place of the coordinate a on a wall (plan x on N, S, B; plan y on W, R, E)."""
        return self.f(a, a)

    def box(self, a, z0, b, z1, **k):
        self.v.box(self.f(a, a), z0, self.f(b, b), z1, **k)


def window(e, o):
    v, w = e.v, m.W[o['wall']]
    a, b = w.at(o['s']), w.at(o['e'])
    i = 0 if o['wall'] in 'NSB' else 1
    a, b = sorted((e.f(a[i], a[i]), e.f(b[i], b[i])))
    z0, z1 = o['sill'], o['head']
    if o['kind'] == 'round':
        c = ((a + b) / 2, (z0 + z1) / 2)
        v.circle(c, 14, w=.6, fill='#ffffff')
        v.circle(c, 12, w=.8, fill='#e3eef6')
        v.circle(c, 10.3, w=.5)
        return
    if o['kind'] == 'door':
        v.box(a, 0, b, z1, w=.9, fill='#ffffff')
        v.box(a + 1, .5, b - 1, 80.5, w=.7, fill='#ccd6e4')
        for y0 in (8, 30, 54):
            v.box(a + 9, y0, b - 9, y0 + 18, w=.35)
        v.circle((b - 5 if e.side == 'N' else a + 5, 38), 1.2, w=.5)
        return
    v.box(a - 2, z0 - 2, b + 2, z1 + 2, w=.5, fill='#f3f3f0')
    v.box(a, z0, b, z1, w=.9, fill='#ffffff')
    n = {'slider': 2, 'twin casement': 2}.get(o['kind'], 1)
    for j in range(n):
        p, q = a + (b - a) * j / n, a + (b - a) * (j + 1) / n
        v.box(p + 1.6, z0 + 1.6, q - 1.6, z1 - 1.6, w=.5, fill='#e3eef6')
        c = ((p + q) / 2, (z0 + z1) / 2)
        if 'casement' in o['kind']:
            hin = p + 1.6 if j == 0 else q - 1.6
            far = q - 1.6 if j == 0 else p + 1.6
            v.line((far, z1 - 1.6), (hin, c[1]), (far, z0 + 1.6), w=.35, dash=FINE)
        elif o['kind'] == 'awning':
            v.line((p + 1.6, z0 + 1.6), (c[0], z1 - 1.6), (q - 1.6, z0 + 1.6), w=.35, dash=FINE)
        elif o['kind'] == 'slider':
            s = 6 if j == 0 else -6
            v.arrow((c[0] - s, c[1]), (c[0] + s, c[1]), w=.6, head=5)


GROUND = [(GL, f'ground at the walls -{fin(d.FF_GRADE)}'), (-d.FF_GROUND, f"today's ground, about -{fin(d.FF_GROUND)}")]


def ground(e, a, b, lo, hi, by=(None, None)):
    """The ground before a side whose finished wall runs from lo to hi on the paper: raised beside it, then down to today's, `by` inches from each end (None: the full width)."""
    (f, k), t = (d.BANK['flat'], d.BANK['fall']), -d.FF_GROUND
    left = [(lo - m.BANK_W, t), (lo - f, GL - k)] if by[0] is None else [(lo - by[0], t)]
    right = [(hi + f, GL - k), (hi + m.BANK_W, t)] if by[1] is None else [(hi + by[1], t)]
    e.v.line([(a, t), *left, (lo, GL), (hi, GL), *right, (b, t)], w=1.6)
    e.v.line((left[0][0], t), (right[-1][0], t), c='#8a6d3b', w=.6, dash=DASH)
    e.v.line((a, 0), (b, 0), c='#888888', w=.35, dash=FINE)


def levels(e, x, items, side='right'):
    for z, s in items:
        e.v.line((x - 8, z), (x + 8, z), c=GREEN, w=.5)
        e.v.text((x + (10 if side == 'right' else -10), z), s, 8, GREEN, align='left' if side == 'right' else 'right', d=(0, {GL: 1.5, -d.FF_GROUND: -1.5}.get(z, 0)))


def ds(e, q, z0, wide=4.0):
    h = e.f(*q)
    e.v.box(h - wide / 2, GL + 3, h + wide / 2, z0, w=.5, fill='#ffffff')


def odu(e, k):
    x0, y0, x1, y1 = sv.ODU_BOX[k]
    a, b = e.f(x0, y0), e.f(x1, y1)
    z = GL + 3
    e.v.box(a - 1.5 if a < b else b - 1.5, GL, (b if a < b else a) + 1.5, z, w=.5, fill='#dddddd')
    h = d.ODU['h'][sv.LINE[k]]
    e.v.box(a, z, b, z + h, w=.8, fill='#f7f7f7')
    if abs(b - a) > 20:
        e.v.circle(((a + b) / 2 - 3.5, z + h / 2), h * .4, w=.5)
    e.v.text(((a + b) / 2, z + h + 4.4), k, 8)


def holes(e, wall):
    for h in sv.HOLES:
        if h['wall'] != wall:
            continue
        p = (e.at(wall, h['at']), h['z'])
        if h['id'].startswith('LS'):
            k = sv.ODU_BOX['ODU-' + h['id'][-1]]
            y0, y1 = k[::2] if wall == 'S' else k[1::2]
            near = min(max(h['at'], y0), y1)
            z0 = GL + 3 + d.ODU['h'][sv.LINE['ODU-' + h['id'][-1]]] if near == h['at'] else GL + 7.4      # down behind the unit, or to the ground and along the wall to it
            if near != h['at']:
                q = e.at(wall, near)
                e.v.box(min(p[0], q), z0, max(p[0], q), z0 + 3.6, w=.5, fill='#ffffff')
            e.v.box(p[0] - 1.6, z0, p[0] + 1.6, h['z'] + 2.5, w=.5, fill='#ffffff')
        elif h['dia'] > 4:
            e.v.box(p[0] - 4, p[1] - 4, p[0] + 4, p[1] + 4, w=.7, fill='#dfe4e8')
        else:
            e.v.circle(p, 1.6, w=.7, fill='#ffffff')
        e.v.text(p, h['id'], 8, TEAL, d=(0, 12) if h['dia'] > 4 else (0, 10))


def boxes(e, wall):
    """Outlets, disconnects on the outside of a wall."""
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if k == 'wp' and w == wall:
            h = e.f(x, y)
            e.v.box(h - 2, z - 3, h + 2, z + 3, w=.6, fill='#ffffff')
    for i, x, y, w, z, c, what in sv.FIXED:
        if w == wall and i[0] in 'AE':
            h = e.f(x, y)
            e.v.box(h - 3, z - 5, h + 3, z + 5, w=.7, fill='#d5d9dc')
            if i == 'ED':
                e.v.box(h - 6, z - 9, h + 6, z + 9, w=.8, fill='#d5d9dc')
                e.v.text((h, z + 19), 'main\ndisconnect', 8)


def gable(v, f, front):
    """Rake edges of the main roof, seen square on; f: plan x -> paper."""
    xs = (m.EAVE_W, d.RIDGE_X, m.EAVE_E)
    v.poly([(f(x), _t(x)) for x in xs] + [(f(x), _u(x)) for x in reversed(xs)], w=.9, fill=MET)


@sheet('A-201', 'ELEVATIONS: N, S', 'Gable ends', Q := '1/4" = 1\'-0"', index='Elevations: north and south', notes=[
    ('FINISHES', [f"Walls: EIFS, fine sand finish, color {d.EIFS_COLOR['name']} (A-602), down to 6\" above the ground. The S gable over the tie beam: the same finish on foam and sheathing (S-502, detail 3).",
                  'Roof, edges, gutters: bare Galvalume. Soffits: fiber cement, painted to match the walls.', 'Window frames: white. Entry door: Blu Notte.']),
    ('MARKS', ['Dashed lines on a sash meet at its hinge side; arrows: sliding sash; no marks: fixed. Teal: things that come through the wall, listed on S-301 and S-302.', 'Openings: A-601.']),
    ('GROUND', [f'Heavy line: the finished ground, {fin(d.FF_GRADE)} under the finished floor at the walls. Brown dashes: today\'s, about {fin(d.FF_GROUND)} under it. The raised strip is back at today\'s ground {fi(m.BANK_W)} from the walls (C-101).'])])
def a201(sh):
    e = Side(sh, 'N', 790, 420)
    v = e.v
    x0, x1 = -d.SKIN, d.W + d.SKIN
    ground(e, -404, 52, -x1, -x0)
    v.poly([(-x, z) for x, z in ((d.NOOK, GL + 6), (d.NOOK, _u(d.NOOK)), (d.RIDGE_X, _u(d.RIDGE_X)), (x1, _u(x1)), (x1, GL + 6))], w=.9, fill='#ffffff')
    for x in (d.NOOK + d.SKIN, x1):
        v.line((-x, GL), (-x, GL + 6), c='#888888', w=.5)
    gable(v, lambda x: -x, True)
    for k in ('W1', 'D1', 'W2', 'RW1'):
        window(e, m.OPEN[k])
    P = d.PORCH
    for o in (m.OPEN['W1'], m.OPEN['W2']):
        a, b = o['s'] + d.NOOK, o['e'] + d.NOOK
        if o['mark'] in d.BRACKETS:
            v.box(-a, o['sill'] - 1.25, -b, o['sill'], w=.8, fill='#8a8f94')
        v.text((-(a + b) / 2, o['sill'] + 30), o['mark'], 8, BLUE, True)
    zt = m.porch_under(P['y1']) + 7.5
    zw = P['under'] + 9
    v.box(-m.NOOK_E, zt, -P['x1'], zw, w=.6, fill=MET)
    v.box(-m.NOOK_E, zt - 6.5, -P['x1'], zt, w=.8, fill='#f4f4f4')
    v.box(-m.NOOK_E, zt - 5, -P['x1'], zt, w=.8, fill='#ffffff')
    for px, _ in P['posts']:
        v.box(-px - 2.75, d.PORCH_SLAB['top'] - 1, -px + 2.75, zt - 6.5, w=.8, fill='#ffffff')
    v.box(-d.NOOK - d.SKIN, -5.9, -P['x1'], -9.0, w=.7, fill='#dddddd')
    v.poly([(-x, z) for x, z in ((x0, GL + 6), (x0, _u(x0)), (d.NOOK + d.SKIN, _u(d.NOOK)), (d.NOOK + d.SKIN, GL + 6))], w=1.0, fill='#ffffff')
    v.line((-m.NOOK_E, _u(m.NOOK_E)), (-m.NOOK_E, _t(m.NOOK_E)), w=.9)
    xs = (m.EAVE_W, m.NOOK_E)
    v.poly([(-x, _t(x)) for x in xs] + [(-x, _u(x)) for x in reversed(xs)], w=.9, fill=MET)
    for q, z in ((sv.DOWNSPOUTS[0]['at'], _u(-8)), (sv.DOWNSPOUTS[1]['at'], _u(-8))):
        ds(e, q, z)
    ds(e, sv.DOWNSPOUTS[2]['at'], zt - 5)
    for h in (m.EAVE_W - 3, m.EAVE_E + 3):
        v.box(-h - 3, _t(-14) - 6, -h + 3, _t(-14) - 1, w=.7, fill='#ffffff')
    i = [q for q in sv.LIGHTS if q[0] == 'Xd'][0]
    v.box(-i[1] - 2.5, 68, -i[1] + 2.5, 76, w=.7, fill='#333333')
    v.text((-i[1], 62), 'light', 8)
    v.text((-32, 60), 'NOOK', 8, '#777777', True)
    levels(e, 28, [(_t(m.EAVE_W), f'eave, top {fi(_t(m.EAVE_W), 4)}'), (0, "FF 0'-0\""), (40, "sills 3'-4\""), (80, "heads 6'-8\"")])
    levels(e, 62, GROUND)
    levels(e, -392, [(_t(d.RIDGE_X), f'ridge {fi(_t(d.RIDGE_X), 4)}'), (126, "RW1, middle 10'-6\"")], 'left')
    v.dim((-d.W, GL - 20), (-d.NOOK, GL - 20), 0, 'N  ' + fi(d.W - d.NOOK))
    v.dim((-d.NOOK, GL - 20), (0, GL - 20), 0, 'B  ' + fi(d.NOOK))
    v.text((-120, 119), 'porch roof 1:12', 8)
    v.text((-262, 146), '4:12', 8, d=(-14, 8))
    v.done()
    sh.head(60, 60, 'NORTH', 'The front: entry between the windows W1, with its counter, and W2; porch')

    e = Side(sh, 'S', 262, 860)
    v = e.v
    ground(e, -50, 397, x0, x1)
    v.poly([(x, z) for x, z in ((x0, GL + 6), (x0, _u(x0)), (d.RIDGE_X, _u(d.RIDGE_X)), (x1, _u(x1)), (x1, GL + 6))], w=.9, fill='#ffffff')
    v.line((x0, d.BEAM_TOP), (x1, d.BEAM_TOP), c='#999999', w=.4, dash=FINE)
    v.text((262, d.BEAM_TOP + 6), 'top of the tie beam; a joint in the finish', 8, '#666666')
    gable(v, lambda x: x, True)
    window(e, m.OPEN['WM'])
    odu(e, 'ODU-3')
    holes(e, 'S')
    boxes(e, 'S')
    vx, vz = sv.VENT[0], sv.VENT_Z
    v.circle((vx, vz[0]), 2.2, w=.7)
    v.box(vx - 1.2, vz[0], vx + 1.2, vz[1], w=.7, fill='#ffffff')
    v.lead((vx, vz[1]), (30, 163), 'plumbing vent, painted (P-102)')
    for q in sv.DOWNSPOUTS[:2]:
        ds(e, q['at'], _u(-8))
    for h in (m.EAVE_W - 3, m.EAVE_E + 3):
        v.box(h - 3, _t(-14) - 6, h + 3, _t(-14) - 1, w=.7, fill='#ffffff')
    levels(e, 392, [(_t(d.RIDGE_X), f'ridge {fi(_t(d.RIDGE_X), 4)}'), (_t(-14), f'eave, top {fi(_t(-14), 4)}'), (80, "head 6'-8\""), (40, "sill, WM 3'-4\""), (0, "FF 0'-0\""), *GROUND])
    v.dim((0, GL - 20), (d.W, GL - 20), 0, 'S  ' + fi(d.W))
    v.done()
    sh.head(60, 510, 'SOUTH', f"{fi(12 * d.SITE_S_FT)} from the S property line")
    sh.notes(60, 930, 500, 200, [('WIND ON THE GABLES', ['N: block and concrete up to the roof, no hinge at the ceiling. S: the gable truss stands on the level tie beam and is braced back into the roof (S-201, S-502 detail 3).']),
                                 ('BIRDS, INSECTS', ['The fresh air cap in the soffit E: screen, no flap. The exhaust cap in the soffit W and the hoods: flap, no screen. Soffit and ridge vents: 1/8" mesh.'])])
    sh.table(620, 930, 'WHAT COMES THROUGH, WALL S AND THE GABLE', ['', 'WHAT', 'SHEET'], [[h['id'], f"{h['what'][0].upper()}{h['what'][1:]}, {fi(h['z'])} AFF", h['sheet']] for h in sv.HOLES if h['wall'] == 'S'] + [['-', 'Plumbing vent, 2"', 'P-102']], width=440)
    sh.bar(900, 1130, 48)


@sheet('A-202', 'ELEVATIONS: E, W', 'Eave sides', Q, index='Elevations: east and west', notes=[
    ('SEE', ['Finishes, marks and the ground: A-201. Gutters, downspouts, roof vents: A-103. What comes through the walls: S-301, S-302.']),
    ('EAST', ['The view window WV and the escape window WB. No outdoor unit stands in front of either; ODU-2 ends just S of WV, its top under the sill. 36" stay clear outside WB, for the way out.']),
    ('WEST', ['The sink window WK and the office window WO. Hoods stand 3 ft and more from every window that opens.']),
    ('SEEN PAST THE HOUSE', ['Both show the porch at the N end: its roof, 1:12, its beam and posts.'])])
def a202(sh):
    P = d.PORCH
    for side, ox, oy in (('E', 160, 400), ('W', 790, 850)):
        e = Side(sh, side, ox, oy)
        v, f = e.v, (lambda y: y) if side == 'E' else (lambda y: -y)
        y0, y1, yn = -d.SKIN, d.L + d.SKIN, d.L + d.NOOK + d.SKIN
        if side == 'E':                                               # the porch at the N end: the ground comes up only close to it
            ground(e, -50, 448, y0, P['y1'], (None, d.BANK['porch']))
        else:
            ground(e, -474, 50, -yn, -y0)
        zt = lambda y: m.porch_under(y) + 9 if y < d.L + 1 else m.porch_under(y) + 7.5
        if side == 'E':                                               # the nook's return R stands back, behind the porch
            v.box(d.L, GL + 6, yn, _u(m.NOOK_E), w=.7, fill='#fafafa')
            v.poly([(d.L, _u(m.NOOK_E)), (m.ROOF_NOOK, _u(m.NOOK_E)), (m.ROOF_NOOK, _t(m.NOOK_E)), (d.L, _t(m.NOOK_E))], w=.7, fill=MET)
        else:
            v.box(-d.L, GL + 6, -yn, _u(-14) + 2, w=.9, fill='#ffffff')
        if side == 'E':
            py = P['posts'][0][1]
            v.box(py - 2.75, d.PORCH_SLAB['top'] - 1, py + 2.75, m.porch_under(py) - 9.25, w=.8, fill='#ffffff')
            v.box(py - 1.5, m.porch_under(py) - 9.25, py + 1.5, m.porch_under(py), w=.7, fill=WOOD_F)
            v.poly([(d.L, P['under'] + 5.5), (d.L, P['under']), (P['y1'], m.porch_under(P['y1'])), (P['y1'], m.porch_under(P['y1']) + 5.5)], w=.7, fill='#f4f4f4')
            v.poly([(d.L, P['under'] + 9), (d.L, P['under'] + 5.5), (P['y1'], m.porch_under(P['y1']) + 5.5), (P['y1'], m.porch_under(P['y1']) + 9)], w=.7, fill=MET)
            v.box(P['y1'], m.porch_under(P['y1']) + 1.5, P['y1'] + 6, m.porch_under(P['y1']) + 6.5, w=.7, fill='#ffffff')
            v.poly([(d.L + 2, -5), (P['y1'], -6.3), (P['y1'], GL), (d.L + 2, GL)], w=.6, fill='#dddddd')
        v.box(f(y0), GL + 6, f(y1 if side == 'E' else yn), _u(-14) + 2, w=.9, fill='#ffffff')
        top = m.ROOF_N if side == 'E' else m.ROOF_NOOK
        # the slope, foreshortened, with its seams
        zr = _t(d.RIDGE_X)
        v.poly([(f(m.ROOF_S), _t(-14)), (f(m.ROOF_S), zr), (f(m.ROOF_N), zr), (f(m.ROOF_N), _t(m.NOOK_E) if side == 'W' else _t(-14))] +
               ([(f(top), _t(m.NOOK_E)), (f(top), _t(-14))] if side == 'W' else []), w=.9, fill=MET)
        y = m.ROOF_S + 8
        while y < top:
            v.line((f(y), _t(-14)), (f(y), zr if y < m.ROOF_N else _t(m.NOOK_E)), c='#9aa3a8', w=.3)
            y += 16
        v.box(f(m.ROOF_S), zr - .5, f(m.ROOF_N), zr + 2, w=.6, fill='#c9ced2')
        v.box(f(m.ROOF_S), _t(-14) - 6, f(top), _t(-14), w=.8, fill='#ffffff')
        for o in d.OPENINGS:
            if o['wall'] == side:
                window(e, o)
        for k in (('ODU-1', 'ODU-2') if side == 'E' else ()):
            odu(e, k)
        holes(e, side)
        for q in sv.CAPS:                                             # the ERV's caps, in the soffit
            if q['wall'] == side:
                h = f(q['at'][1])
                v.box(h - 4, _t(-14) - 9, h + 4, _t(-14) - 6, c=TEAL, w=.9, fill='#dfe4e8')
                v.text((h, _t(-14) - 9), q['id'], 8, TEAL, d=(0, 10))
        ds(e, sv.DOWNSPOUTS[1 if side == 'E' else 0]['at'], _t(-14) - 6)
        boxes(e, side)
        vy, vz = sv.VENT[1], sv.VENT_Z
        v.box(f(vy) - 1.2, vz[0], f(vy) + 1.2, vz[1], w=.6, fill='#ffffff')
        lv = [(zr + 2, f'ridge {fi(zr, 4)}'), (_t(-14), f'eave, top {fi(_t(-14), 4)}'), (80, "heads 6'-8\""), (24, "sills 2'-0\""), (0, "FF 0'-0\""), *GROUND]
        if side == 'W':
            lv.insert(3, (48, "sill, WK 4'-0\""))
        levels(e, f(-64) if side == 'W' else 458, lv, 'right')
        v.dim(*((f(a), GL - 20) for a in ((0, d.L) if side == 'E' else (d.L + d.NOOK, 0))), 0, f'{side}  ' + fi(m.W[side].L))
        for k in d.OPENINGS:
            if k['wall'] == side:
                v.text((f(k['mid'][1]), k['sill'] + 14), k['mark'], 8, BLUE, True)
        v.done()
    sh.head(60, 60, 'EAST', 'The view: living room at the right, bedroom at the left')
    sh.head(60, 510, 'WEST', 'Kitchen at the left, office at the right')
    P_ = [[h['id'], h['what'][0].upper() + h['what'][1:], h['wall'], fi(h['z']), h['sheet']] for h in sv.HOLES if h['wall'] in 'EW'] + [[q['id'], q['what'], q['wall'], 'soffit', q['sheet']] for q in sv.CAPS]
    sh.table(60, 910, 'WHAT COMES THROUGH THESE WALLS AND EAVES', ['', 'WHAT', 'WALL', 'AFF', 'SHEET'], P_[:5], widths=[52, 210, 48, 74, 64])
    sh.table(560, 910, 'AND', ['', 'WHAT', 'WALL', 'AFF', 'SHEET'], P_[5:], widths=[52, 210, 48, 74, 64])
    sh.bar(930, 1135, 48)
