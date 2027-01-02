"""Draws the porch study: out/porch_study.pdf, four sheets.

    python cmu-e-porch/study.py                  # the PDF
    python cmu-e-porch/study.py --png FOLDER     # also a picture of each sheet
"""
import argparse
import os
import math
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fitz                                                           # noqa: E402

import design as d                                                    # noqa: E402
import model as m                                                     # noqa: E402
import plan                                                           # noqa: E402
import services as sv                                                 # noqa: E402
import sheet as sh_                                                   # noqa: E402
from sheet import *                                                   # noqa: E402,F401,F403

OUT = os.path.join(HERE, 'out')
T, GL, NOW = d.WALL_T, -d.FF_GRADE, -d.FF_GROUND
PL = d.BEAM_TOP + d.PLATE                                             # the trusses' bearing
FASCIA = 6.5
MET, GLASS = '#e4e8ea', '#e3eef6'
P = d.PORCH
(PX, PY), PH = P['post'], P['post_w'] / 2
BEAM_Z = PL - P['beam'][1]                                            # the porch beam's underside
N_ = d.L + d.NOOK                                                     # block face of wall B; the slab's N edge
top, under = d.roof_top, lambda x: d.roof_top(x) - FASCIA
slab_z = lambda y: d.PORCH_SLAB['top'] - d.PORCH_SLAB['slope'] * (y - d.L)
POINTS = [('ROOF', f"The main roof runs on N to 14\" past the porch: one plain rectangle, {fi(m.EAVE_E - m.EAVE_W)} x {fi(m.ROOF_N - m.ROOF_S)}. Same slope, same ridge height."),
          ('TRUSSES', 'Three more vaulted ones, the last a gable truss. They bear on wall W and on the new beam, and span nook and porch in one.')]


def clear_n():
    return PX - PH - (d.NOOK + d.SKIN)


def clear_e():
    return PY - PH - (d.L + d.SKIN)


# ================================================================ 1 floor plan
def floor_plan(sh):
    v = sh.view(112, 800, 48)
    plan.porch(v)
    v.poly(m.ROOF_RING, c='#555555', w=.8, dash=DASHDOT)
    plan.skin(v)
    plan.block(v)
    for p in d.POURS:
        if not p['z0']:
            w = m.W[p['wall']]
            v.poly([w.at(p['s0']), w.at(p['s1']), w.at(p['s1'], T), w.at(p['s0'], T)], w=.6, fill=CONC_F)
    plan.openings(v)
    plan.studs(v)
    plan.doors(v)
    plan.chairs(v)
    plan.fixtures(v, furniture=True)
    plan.closet(v)
    o = m.OPEN['W1']
    v.box(o['a'][0], d.L + d.SKIN, o['b'][0], d.L + d.GRANITE['out'], w=.6, fill='#ffffff')
    for b in sv.ODU_BOX.values():
        v.box(*b, w=.6, fill='#ffffff')
    # above: beam, trusses, ridge, as dashes
    for x in (PX - d.PORCH['beam'][0] / 2, PX + d.PORCH['beam'][0] / 2):
        v.line((x, d.L + d.SKIN), (x, PY - PH), c=BROWN, w=.9, dash=DASH)
        v.line((x, PY + PH), (x, N_), c=BROWN, w=.9, dash=DASH)
    for y in d.TRUSSES[-3:]:
        v.line((m.EAVE_W, y), (m.EAVE_E, y), c=BROWN, w=.5, dash=FINE)
    v.line((d.RIDGE_X, d.L + d.SKIN), (d.RIDGE_X, m.ROOF_N), c='#555555', w=.5, dash=DASHDOT)
    x0, y0, x1, y1 = m.LANDING
    v.box(x0, y0, x1, y1, w=.6, fill='#e6d9c6')
    v.text(((x0 + x1) / 2, (y0 + y1) / 2 + 4), 'landing', 8)
    plan.names(v, skip=('WATER HEATER',))
    v.text((118, 394), 'PORCH', 9, bold=True)
    v.text((118, 384), f'{m.PORCH_SF:.0f} SF', 8)
    for o in d.OPENINGS:
        v.tag(m.W[o['wall']].at(o['s'] + o['w'] / 2, T / 2), o['mark'], r=11)
    v.dim((d.NOOK + d.SKIN, 411), (PX - PH, 411), 0, f'clear {fi(clear_n(), 4)}', at=.70)
    v.dim((PX - 12, d.L + d.SKIN), (PX - 12, PY - PH), 0, f'clear {fi(clear_e(), 4)}')
    v.dim((0, -36), (d.W, -36), 0, f'{fi(d.W)} block')
    v.dim((-36, 0), (-36, N_), 0, f'{fi(N_)} block')
    v.dim((d.W + 34, 0), (d.W + 34, d.L), 0, f'wall E  {fi(d.L)}')
    v.dim((d.W + 34, d.L), (d.W + 34, N_), 0, fi(d.NOOK))
    v.dim((m.EAVE_W, 472), (m.EAVE_E, 472), 0, f'roof {fi(m.EAVE_E - m.EAVE_W)}', at=.25)
    v.lead((PX, PY), (322, 454), 'the one post, 6x6', align='right')
    v.done()
    sh.north(1060, 60)
    sh.bar(850, 1130, 48)
    sh.head(60, 60, 'FLOOR PLAN', 'The house as in CMU-E; the porch goes on to the line of wall E')
    sh.table(722, 130, 'WHAT CHANGES', ['', 'CMU-E', 'STUDY'], [
        ['Porch slab', '108 SF', f'{m.PORCH_SF:.0f} SF'], ['Porch width', "20'-4\"", fi(P['x1'] - P['x0'])], ['Posts', 'two', 'one, at the corner'],
        ['Porch ceiling over the floor', "8'-6\" to 8'-0\"", f'{fi(d.vault(PX - PH), 1)} to {fi(d.vault(d.RIDGE_X), 1)}'], ['Lowest beam, N side', "7'-4\"", 'none'],
        ['Area under roof', '1,167 SF', f"{m.AREAS['cover']:,.0f} SF"], ['Floor area', '930 SF', f"{m.AREAS['eifs']:.0f} SF"], ['Round window RW1', 'yes', 'no'],
        ["Dug, of tallow T6's root circle", '12.4%', f"{next(r['pct'] for r in m.tree_rows() if r['id'] == 'T6'):.1f}%"]], width=405)
    sh.notes(722, 440, 405, 420, [
        ('THE PORCH', [f'Open on N and E. From the nook to the post {fi(clear_n(), 4)} are clear, with no post beside the door. At the E end {fi(clear_e(), 4)} are clear between wall and post.',
                       'The beam lies in line with wall E, from the wall\'s N end over the post. The N side needs none: the trusses span across it.']),
        ('ROOM INSIDE', ['Nothing moves. Without RW1 the N wall over the entry is block and beam, painted like the rest.']),
        ('FURNITURE', ['The owner\'s, as in the 3D model.'])])


# ================================================================ 2 north elevation
def window(v, o):
    a, b, z0, z1 = -o['e'] - d.NOOK, -o['s'] - d.NOOK, o['sill'], o['head']
    if o['kind'] == 'door':
        v.box(a, 0, b, z1, w=.9, fill='#ffffff')
        v.box(a + 1, .5, b - 1, 80.5, w=.7, fill='#ccd6e4')
        for y0 in (8, 30, 54):
            v.box(a + 9, y0, b - 9, y0 + 18, w=.35)
        v.circle((b - 5, 38), 1.2, w=.5)
        return
    v.box(a - 2, z0 - 2, b + 2, z1 + 2, w=.5, fill='#f3f3f0')
    v.box(a, z0, b, z1, w=.9, fill='#ffffff')
    for j in range(2):
        p, q = a + (b - a) * j / 2, a + (b - a) * (j + 1) / 2
        v.box(p + 1.6, z0 + 1.6, q - 1.6, z1 - 1.6, w=.5, fill=GLASS)
    v.text(((a + b) / 2, z0 + 24), o['mark'], 8, BLUE, True)


def back_wall(v, f):
    """Wall N behind the porch, its door and windows, counter and light; f: plan x -> paper (north: -x)."""
    for k in ('W1', 'D1', 'W2'):
        window(v, m.OPEN[k])
    o = m.OPEN['W1']
    a, b = f(o['a'][0]), f(o['b'][0])
    v.box(a, o['sill'] - 1.25, b, o['sill'], w=.8, fill='#8a8f94')
    for s in d.BRACKETS['W1']:
        v.line((f(d.NOOK + s), 28), (f(d.NOOK + s), o['sill'] - 1.25), w=1.0, c='#555555')
    i = next(q for q in sv.LIGHTS if q[0] == 'Xd')
    v.box(f(i[1]) - 2.5, 68, f(i[1]) + 2.5, 76, w=.7, fill='#333333')


def levels(v, x, rows, side):
    for z, s, k in rows:
        v.line((x - 8, z), (x + 8, z), c=GREEN, w=.5)
        v.text((x + (11 if side == 'right' else -11), z), s, 8, GREEN, align='left' if side == 'right' else 'right', d=(0, k))


def north(sh):
    v = sh.view(870, 610, 32)
    f = lambda x: -x
    x0, x1 = -d.SKIN, d.W + d.SKIN
    fl = d.BANK['flat']
    v.line((-x1 - fl - 4, GL - 1 - 4 / d.BANK['slope']), (-x1 - fl, GL - 1), (-x1, GL), (-x0, GL), (-x0 + fl, GL - 1), (-x0 + m.BANK_W, NOW), (-x0 + 48, NOW), w=1.6)
    v.line((-x1 - fl - 4, NOW), (-x0 + m.BANK_W, NOW), c='#8a6d3b', w=.6, dash=DASH)
    # behind: wall N, from its E corner to the nook, up to the porch ceiling
    xs = (x1, d.RIDGE_X, d.NOOK + d.SKIN)
    v.poly([(f(x1), GL + 6), (f(x1), d.vault(PX)), (f(PX - PH), d.vault(PX - PH)), (f(d.RIDGE_X), d.vault(d.RIDGE_X)), (f(xs[2]), d.vault(xs[2])), (f(xs[2]), GL + 6)], w=.5, fill='#eef1ee')
    back_wall(v, f)
    # slab, landing
    v.box(f(P['x1']), slab_z(N_) - 4, f(d.NOOK + d.SKIN), slab_z(N_), w=.8, fill='#dddddd')
    a, b = f(m.LANDING[2]), f(m.LANDING[0])
    v.box(a, NOW, b, NOW + d.LANDING['t'], w=.7, fill='#e6d9c6')
    # post; the face: wall B and the gable in one plane
    v.box(f(PX + PH), slab_z(PY), f(PX - PH), BEAM_Z, w=1.0, fill='#ffffff')
    face = [(x0, GL + 6), (d.NOOK + d.SKIN, GL + 6), (d.NOOK + d.SKIN, d.vault(d.NOOK + d.SKIN)), (d.RIDGE_X, d.vault(d.RIDGE_X)), (PX - PH, d.vault(PX - PH)), (PX - PH, BEAM_Z), (PX + PH, BEAM_Z), (PX + PH, under(m.EAVE_E)),
            (x1, under(m.EAVE_E)), (x1, under(x1)), (d.RIDGE_X, under(d.RIDGE_X)), (x0, under(x0))]
    v.poly([(f(x), z) for x, z in face], w=1.1, fill='#ffffff')
    for x in (x0, d.NOOK + d.SKIN):
        v.line((f(x), GL), (f(x), GL + 6), c='#888888', w=.5)
    xs = (m.EAVE_W, d.RIDGE_X, m.EAVE_E)
    v.poly([(f(x), top(x)) for x in xs] + [(f(x), under(x)) for x in reversed(xs)], w=1.0, fill=MET)
    v.text((f(32), 52), 'NOOK', 8, '#777777', True)
    v.text((-84, 150), '4:12', 8)
    v.lead((f(258), d.vault(258)), (-204, 167), f'porch ceiling {fi(d.vault(PX - PH), 1)} to {fi(d.vault(d.RIDGE_X), 1)}, as inside', align='right')
    v.lead((f(PX), BEAM_Z + 4), (-366, 148), f'end of the beam, underside {fi(BEAM_Z, 1)}', align='left')
    levels(v, 24, [(top(d.RIDGE_X), f'ridge {fi(top(d.RIDGE_X))}', 0), (top(m.EAVE_W), f'eave, top {fi(top(m.EAVE_W), 4)}', 0), (80, "heads 6'-8\"", 0), (40, "sills 3'-4\"", 0), (0, "floor 0'-0\"", 0)], 'right')
    levels(v, 52, [(GL, 'ground at walls -9"', 0), (NOW, 'today\'s, about -15"', 0)], 'right')
    v.dim((f(PX - PH), 14), (f(d.NOOK + d.SKIN), 14), 0, f'clear {fi(clear_n(), 4)}', at=.30)
    v.dim((f(x1), NOW - 16), (f(x0), NOW - 16), 0, f'{fi(x1 - x0)} finished')
    v.done()
    sh.head(60, 60, 'NORTH ELEVATION', 'The front: one gable over porch and nook; the entry stands back under it')
    sh.bar(830, 1130, 32)
    sh.notes(60, 790, 500, 330, [
        ('READING IT', ['White: the face in front, wall B and the gable in one plane. Pale green: wall N, 5\'-4" behind it.', 'No round window: RW1 is left out of the study.']),
        ('FINISHES', ['As in CMU-E: EIFS in Marinia, roof and edges of bare Galvalume, white window frames, door in Blu Notte. Gable face: the same finish on foam and sheathing. Porch ceiling, beam and post: painted to match.'])])
    sh.notes(610, 790, 500, 330, [
        ('WATER', ['All of it falls from the W and E eaves, onto washed stone. Nothing drips over the step, and the stone along the porch is not needed.']),
        ('TREE T6, NOT DRAWN', ["The middle of the tallow's trunk is 9'-1\" N of the slab's edge, in front of window W2. The roof's N edge is 14\" nearer than the slab and up to 14'-4\" high: the crown has to be pruned back from it. The pictures show it pruned 2 ft clear."])])


# ================================================================ 3 sections
def truss_members(v, f, y):
    """The truss at y; f: plan x -> paper."""
    for kind, p, q in m.truss(y):
        L = math.dist(p, q)
        u = ((q[0] - p[0]) / L, (q[1] - p[1]) / L)
        n = (-u[1], u[0]) if u[0] > 0 or abs(u[0]) < 1e-9 else (u[1], -u[0])
        a, b = {'top': (-3.5, 0), 'bot': (0, 3.5), 'web': (-1.75, 1.75)}[kind]
        v.poly([(f(e[0] + n[0] * k), e[1] + n[1] * k) for e, k in ((p, a), (q, a), (q, b), (p, b))], w=.6, fill=WOOD_F)


def across(sh):
    """Section 1: W-E through nook and porch at the middle truss, looking S to the entry; W is on the right."""
    v = sh.view(872, 478, 32)
    f = lambda x: -x
    x0, x1 = 0.0, d.W
    g = lambda pts: [(f(x), z) for x, z in pts]
    fl = d.BANK['flat']
    out_w, out_e = -d.SKIN, P['x1']
    v.poly(g([(-62, NOW), (-d.SKIN - m.BANK_W, NOW), (-d.SKIN - fl, GL - 1), (-d.SKIN, GL), (out_e, GL), (out_e + fl, GL - 1), (out_e + 28, GL - 1 - 4 / d.BANK['slope']), (out_e + 28, -34), (-62, -34)]), c=None, fill=SOIL_F)
    v.line(*g([(-62, NOW), (-d.SKIN - m.BANK_W, NOW), (-d.SKIN - fl, GL - 1), (-d.SKIN, GL)]), w=1.3)
    v.line(*g([(out_e, GL), (out_e + fl, GL - 1), (out_e + 28, GL - 1 - 4 / d.BANK['slope'])]), w=1.3)
    # behind: wall N
    y = d.TRUSSES[-2]
    c = lambda x: d.vault(x)
    v.poly(g([(d.NOOK + d.SKIN, slab_z(y)), (d.NOOK + d.SKIN, c(d.NOOK + d.SKIN)), (d.RIDGE_X, c(d.RIDGE_X)), (PX - PH, c(PX - PH)), (PX - PH, BEAM_Z), (x1 + d.SKIN, BEAM_Z), (x1 + d.SKIN, slab_z(y))]), w=.5, fill='#eef1ee')
    back_wall(v, f)
    # cut: slabs
    e, k = d.EDGE_W, d.EDGE_D
    v.poly(g([(0, 0), (d.NOOK, 0), (d.NOOK, -k), (d.NOOK - e, -k), (d.NOOK - e, -d.SLAB_T), (e, -d.SLAB_T), (e, -k), (0, -k)]), w=.9, fill=CONC_F)
    zs = slab_z(y)
    v.poly(g([(d.NOOK + .5, zs), (out_e, zs), (out_e, zs - 12), (out_e - 24, zs - 12), (out_e - 24, zs - 4), (d.NOOK + .5, zs - 4)]), w=.9, fill=CONC_F)
    # the post stands behind the cut's near side: in view
    v.box(f(PX + PH), slab_z(PY), f(PX - PH), BEAM_Z, w=.9, fill=WOOD_F)
    # cut: nook walls W and R, with their level beams
    for a, s in ((0.0, -1), (d.NOOK - T, 1)):
        v.box(f(a), 0, f(a + T), d.BLOCK_H, w=.8, fill=BLOCK_F)
        v.box(f(a), d.BLOCK_H, f(a + T), d.BEAM_TOP, w=.9, fill=CONC_F)
        face = a if s < 0 else a + T + .375
        hi = under(-14) + .3 if s < 0 else c(d.NOOK) + .3
        v.box(f(face), GL + 6 if s < 0 else zs + 2, f(face + s * d.FOAM_T), hi, w=.4, fill=FOAM_F)
        v.box(f(face + s * d.FOAM_T), GL + 6 if s < 0 else zs + 2, f(face + s * d.SKIN), hi, w=.4, fill=EIFS_F)
    v.box(f(0), d.BEAM_TOP, f(7.25), PL, w=.7, fill=WOOD_F)
    v.poly(g([(d.NOOK - 4.5, d.BEAM_TOP), (d.NOOK, d.BEAM_TOP), (d.NOOK, c(d.NOOK) + d.GYP), (d.NOOK - 4.5, c(d.NOOK - 4.5) + d.GYP)]), w=.7, fill=WOOD_F)
    v.box(f(d.X0), d.CEILING, f(d.XN), d.CEILING + d.GYP, w=.5, fill='#f4f4f4')
    lo = d.CEILING + d.GYP
    wool = g([(d.X0, lo), (d.XN, lo), (d.XN, lo + 9), (18, lo + 9), (d.X0, d.deck_under(d.X0) - 1.6)])
    v.poly(wool, c=None, fill=INS_F)
    v.hatch(wool, 7, 45, c='#e4a9c2', w=.35)
    # beam, its wrap; porch ceiling; truss; roof
    b = P['beam'][0] / 2
    v.box(f(PX + PH), BEAM_Z - .4, f(PX - PH), PL, w=.6, fill='#ffffff')
    for q in (PX - b, PX):
        v.box(f(q), BEAM_Z, f(q + b), PL, w=.8, fill=WOOD_F)
    truss_members(v, f, y)
    t = d.CEIL_T
    v.poly(g([(d.NOOK + d.SKIN, c(d.NOOK + d.SKIN)), (d.RIDGE_X, c(d.RIDGE_X)), (PX - PH, c(PX - PH)), (PX - PH, c(PX - PH) + t), (d.RIDGE_X, c(d.RIDGE_X) + t), (d.NOOK + d.SKIN, c(d.NOOK + d.SKIN) + t)]), w=.7, fill='#dcdcdc')
    u, r = d.deck_under, (1 + d.PITCH ** 2) ** .5
    xs = (m.EAVE_W, d.RIDGE_X, m.EAVE_E)
    v.poly(g([(x, u(x)) for x in xs] + [(x, u(x) + d.DECK * r) for x in reversed(xs)]), w=.5, fill=PLY_F)
    v.line(*g([(x, u(x) + (d.DECK + .6) * r) for x in xs]), w=1.5)
    se = under(m.EAVE_W) + .3
    for a, q in ((m.EAVE_W, -d.SKIN), (PX + PH, m.EAVE_E)):
        v.box(f(a), se, f(q), se + .35, w=.5, fill='#dcdcdc')
    for a in (m.EAVE_W, m.EAVE_E):
        v.line((f(a), se), (f(a), top(a)), w=1.4)
    v.text((f(32), 50), 'NOOK', 8.5, bold=True)
    v.text((f(246), 20), 'PORCH', 8.5, bold=True)
    for p, q, t_ in (((f(300), d.deck_under(300) - 2), (-204, 167), 'vaulted truss, one of three'), ((f(322), c(322)), (-262, 149), 'porch ceiling, fiber cement'),
                     ((f(PX + .5), 101), (-328, 91), 'beam, (2) 2x10 PT, wrapped'), ((f(PX), 30), (-328, 33), '6x6 post, tied against uplift'), ((f(out_e - 6), zs - 8), (-322, -25), 'slab edge 12" deep, with a pad under the post')):
        v.lead(p, q, t_, align='right' if q[1] > 140 else 'left')
    for p, q, t_ in (((f(30), 118), 158, 'wool R-38 over the\nnook\'s flat ceiling'), ((f(d.NOOK - 2), 110), 132, 'short stud wall, 13":\nwall R up to the truss'), ((f(4), 96), 96, 'level tie beam,\nwalls W, B and R')):
        v.lead(p, (34, q), t_)
    v.dim((f(PX - PH), 8), (f(d.NOOK + d.SKIN), 8), 0, f'clear {fi(clear_n(), 4)}', at=.16)
    v.dim((f(d.RIDGE_X), slab_z(y)), (f(d.RIDGE_X), c(d.RIDGE_X)), 0, fi(c(d.RIDGE_X) - slab_z(y), 1), at=.90)
    v.done()
    sh.head(40, 42, 'ACROSS, LOOKING SOUTH', '3/8" = 1\'-0"; through nook and porch, W is on the right', no='1')


def along(sh):
    """Section 2: S-N through the entry, looking W; N is on the right."""
    v = sh.view(70, 1032, 32, 178.0, 0)
    xc = m.OPEN['D1']['mid'][0]                         # the middle of the door
    u, r = d.deck_under(xc), (1 + d.PITCH ** 2) ** .5
    lo, hi = 178.0, m.ROOF_N
    ce = d.vault(xc)
    far = 486
    x0, y0, x1, y1 = m.LANDING
    bank = N_ + d.BANK['porch']
    v.poly([(lo, -4), (d.L, -4), (d.L, GL), (N_, GL), (bank, NOW), (far, NOW), (far, -34), (lo, -34)], c=None, fill=SOIL_F)
    v.line((bank, NOW), (far, NOW), w=1.3)
    # in view: inside, wall W's side is left plain; outside, wall R and the nook
    v.box(d.Y_MID + d.H6, 0, d.Y1, ce, c=None, fill='#fafafa')
    v.poly([(d.L + d.SKIN, slab_z(d.L)), (N_ + d.SKIN, slab_z(N_)), (N_ + d.SKIN, d.vault(d.NOOK)), (d.L + d.SKIN, d.vault(d.NOOK))], w=.5, fill='#eef1ee')
    v.box(d.L + d.SKIN, d.vault(d.NOOK), N_, ce, c=None, fill='#f5f7f5')      # the ceiling rising toward the ridge, seen from under
    v.line((d.L + d.SKIN, d.vault(d.NOOK)), (N_, d.vault(d.NOOK)), w=.5)
    g = d.GRANITE
    v.box(d.L - T - g['into'], 40 - g['t'], d.L + g['out'], 40, w=.6, c='#777777', fill='#c9ccd0')
    # slabs, landing
    v.poly([(lo, 0), (d.L, 0), (d.L, -d.EDGE_D), (d.L - d.EDGE_W, -d.EDGE_D), (d.L - d.EDGE_W, -d.SLAB_T), (lo, -d.SLAB_T)], w=.9, fill=CONC_F)
    a = d.L + .5
    v.poly([(a, slab_z(a)), (N_, slab_z(N_)), (N_, slab_z(N_) - 12), (N_ - 12, slab_z(N_) - 12), (N_ - 12, slab_z(N_) - 4), (a, slab_z(a) - 4)], w=.9, fill=CONC_F)
    v.box(y0, NOW, y1, NOW + d.LANDING['t'], w=.7, fill='#e6d9c6')
    # wall N over the door: lintel, block, sloping beam; the door shut
    o, Y1 = m.OPEN['D1'], d.Y1
    v.box(Y1, 0, d.L, .5, w=.5, fill='#999999')
    v.box(d.L - 3.0, .5, d.L - 1.2, o['head'] - 1, w=.7, fill='#ccd6e4')
    s = o['s'] + o['w'] / 2
    z_b, z_t = m.beam_bottom('N', s), m.beam_top('N', s)
    v.box(Y1, o['head'], d.L, 96, w=.9, fill=CONC_F)
    z = 96.0
    while z < z_b - .1:
        v.box(Y1, z, d.L, z + 8, w=.6, fill=BLOCK_F)
        z += 8
    v.box(Y1, z_b, d.L, z_t, w=.9, fill=CONC_F)
    v.box(Y1, z_t, d.L, u, w=.6, fill=WOOD_F)
    v.box(d.L, o['head'], d.L + d.FOAM_T, ce + .5, w=.4, fill=FOAM_F)
    v.box(d.L + d.FOAM_T, o['head'], d.L + d.SKIN, ce + .5, w=.4, fill=EIFS_F)
    v.box(d.L, ce + .5, d.L + d.FOAM_T, u - 1, w=.4, fill=FOAM_F)
    # wall P-MID, in front of it the flat ceiling S of it
    v.box(d.Y_MID - d.H6, 0, d.Y_MID + d.H6, ce, w=.8, fill=WOOD_F)
    # ceilings, wool, trusses cut, roof
    v.box(d.Y_MID + d.H6, ce, Y1, ce + d.GYP, w=.5, fill='#f4f4f4')
    wool = [(d.Y_MID + d.H6, ce + d.GYP), (Y1, ce + d.GYP), (Y1, ce + 9.6), (d.Y_MID + d.H6, ce + 9.6)]
    v.poly(wool, c=None, fill=INS_F)
    v.hatch(wool, 7, 45, c='#e4a9c2', w=.35)
    v.box(d.L + d.SKIN, ce, N_, ce + d.CEIL_T, w=.6, fill='#dcdcdc')
    for y in [t for t in d.TRUSSES if t > d.Y_MID]:
        for z0, z1 in ((ce + d.GYP, ce + d.GYP + 3.6), (u - 3.7, u)):
            v.box(y - .75, z0, y + .75, z1, w=.6, fill=WOOD_F)
        if y > d.L:
            v.line((y, ce + 4.3), (y, u - 3.7), c=BROWN, w=.5, dash=FINE)
    v.box(d.TRUSSES[-2], u - 3.7, hi - 1.5, u, w=.5, fill=WOOD_F)     # the outlooker, let into the gable truss
    v.box(N_, ce, N_ + d.FOAM_T, u - 4, w=.4, fill=FOAM_F)
    v.box(N_ + d.FOAM_T, ce, N_ + d.SKIN, u - 4, w=.4, fill=EIFS_F)
    v.box(N_ + d.SKIN, u - 4.3, hi, u - 4, w=.5, fill='#dcdcdc')
    v.box(lo + 8, u, hi, u + d.DECK * r, w=.5, fill=PLY_F)
    v.line((lo + 8, u + 1.3), (hi + .4, u + 1.3), (hi + .4, u - 4.6), w=1.5)
    v.text((272, 52), 'LIVING', 8.5, bold=True)
    v.text((392, 24), 'PORCH', 8.5, bold=True)
    v.text((d.L + d.SKIN + 30, 78), 'wall R', 8, '#777777')
    v.dim((d.L, -27), (N_, -27), 0, fi(d.NOOK))
    v.dim((N_, 104), (hi, 104), 0, '14"', ext=False)
    v.dim((232, 0), (232, ce), 0, fi(ce, 1), at=.72)
    v.dim((410, slab_z(410)), (410, ce), 0, fi(ce - slab_z(410), 1), at=.72)
    for p, q, t_ in (((hi - 3, u + 1.2), 180, 'one roof, 14" past the gable'), ((N_ + 1.5, ce + 9), 164, 'gable truss, sheathing, foam, finish'), ((d.TRUSSES[-3], ce + 2.2), 148, 'vaulted trusses, 20" to 24" apart'), ((N_ + 20, NOW + 3), 8, 'landing of pavers')):
        v.lead(p, (492, q), t_)
    v.lead((Y1 + 3, z_b - 5), (338, 108), 'block and sloping beam:\nwall N goes up to the roof', align='right')
    v.done()
    sh.head(40, 590, 'ALONG, LOOKING WEST', '3/8" = 1\'-0"; through the middle of the entry, N is on the right', no='2')


def section(sh):
    across(sh)
    along(sh)
    sh.notes(790, 742, 340, 250, [
        ('FOR AN ENGINEER FIRST', ['The post: most of three truss ends comes down on it, and the wind lifts that roof from below too. Tie, post base and pad have to hold it.',
                                   'Wall N, the weakest in line with the wall, gets somewhat more wind from the longer roof.',
                                   'All sizes here are guesses, as a start.'])])
    sh.bar(830, 1130, 32)


# ================================================================ 4 pictures
SHOTS = [('front', 'FRONT'), ('north_west__near', 'FROM THE NORTH-WEST, NEAR'), ('north_east__near', 'FROM THE NORTH-EAST, NEAR'), ('north_west_corner', 'FROM THE NORTH-WEST'), ('north_east_corner', 'FROM THE NORTH-EAST'),
         ('porch__looking_east', 'ON THE PORCH, LOOKING EAST')]


def pictures(sh):
    w = 528
    h = w * 2 / 3
    for i, (k, s) in enumerate(SHOTS):
        x, y = 36 + (i % 2) * (w + 24), 42 + (i // 2) * (h + 26)
        path = os.path.join(OUT, f'porch_study_photo_{k}.png')
        assert os.path.isfile(path), (path, 'missing: run gen_blend.py --photo first')
        q = fitz.Pixmap(path)
        q = fitz.Pixmap(q, 0) if q.alpha else q                       # JPEG has no transparency
        r = fitz.Rect(sh_.DRAW.x0 + x, sh_.DRAW.y0 + y, sh_.DRAW.x0 + x + w, sh_.DRAW.y0 + y + h)
        sh.page.insert_image(r, stream=q.tobytes('jpeg', jpg_quality=90))
        sh.head(x, y - 6, s)


Q3 = '3/8" = 1\'-0"'
SHEETS = [
    ('PS-1', 'FLOOR PLAN', 'Porch to the line of wall E', '1/4" = 1\'-0"', [
        *[(a, [b]) for a, b in POINTS],
        ('LEGEND', ['Grey: block. Tan: concrete poured with the wall. Pink: foam. Light brown: studs, post.', 'Dash-dot: roof edge and ridge above. Brown dashes: beam and trusses above.']),
        ('THE REST', ['The house\'s place on the lot, its walls and all its rooms are those of CMU-E of 2027-01-02.'])], floor_plan),
    ('PS-2', 'NORTH ELEVATION', 'The front', Q3, [(a, [b]) for a, b in POINTS], north),
    ('PS-3', 'SECTIONS', 'Across and along the porch', Q3, [
        *[(a, [b]) for a, b in POINTS],
        ('CEILING', ['2-1/2 in 12, in the plane of the living room\'s: one ceiling line, inside and out.']),
        ('NOOK', ['Its rafters go. Walls B and R end in the same level beam as wall W; short stud walls close the gap up to the trusses.']),
        ('LEGEND', ['Grey: block. Tan: concrete. Pink: foam. Light brown: wood. Pink hatch: wool. Pale green: walls seen behind the cut.'])], section),
    ('PS-4', 'PICTURES', 'The front, from the 3D model', 'None', [
        ('WHAT THEY ARE', ['Pictures made from the 3D model of the study, not photos. The sun stands in the south, behind the house.']),
        ('TREES', ['Places by the owner\'s tape, sizes by eye. The tallow in front of W2 is shown pruned 2 ft clear of the roof. Trees in the distance are invented; the residence is not shown.'])], pictures)]


def main():
    ap = argparse.ArgumentParser(description='Draw the porch study.')
    ap.add_argument('--png', metavar='FOLDER')
    ap.add_argument('--only', nargs='*', help='only these sheets, as pictures')
    a = ap.parse_args()
    m.check()
    sv.check()
    os.makedirs(OUT, exist_ok=True)
    doc, bad = fitz.open(), 0
    use = [s for s in SHEETS if not a.only or s[0] in a.only]
    for no, title, sub, scale, notes, fn in use:
        sh = sh_.Sheet(doc, no, title, sub, scale, notes, sheet_of=f'{[s[0] for s in SHEETS].index(no) + 1} OF {len(SHEETS)}', date=d.DATE)
        fn(sh)
        sh.done()
        for b in sh_.overlaps(sh):
            print('CHECK', no, *b)
            bad += 1
    assert sh_.min_font_pt(doc) >= sh_.MIN_PT - 1e-3
    if a.png:
        os.makedirs(a.png, exist_ok=True)
        for s, p in zip(use, doc):
            p.get_pixmap(dpi=110).save(os.path.join(a.png, s[0] + '.png'))
    if not a.only:
        doc.set_toc([[1, f'{s[0]}  {s[1]}', i + 1] for i, s in enumerate(SHEETS)])
        doc.set_metadata(dict(title='ADU, porch study', author=sh_.DRAWN_BY))
        sh_.save(doc, os.path.join(OUT, sh_.SET_FILE))
        print('wrote', os.path.join(OUT, sh_.SET_FILE))
    print(len(use), 'sheets;', bad, 'to look at')


if __name__ == '__main__':
    main()
