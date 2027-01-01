"""C-101, C-102 (lot, trees) and the reference sheets X-1 to X-5.  Lot points: feet (a, n), a along the S property line from its W end, n in from it."""
import math
import os

import fitz

import design as d
import links
import model as m
import plan
import services as sv
from arch import quarter
from book import sheet
from sheet import *                                                   # noqa: F401,F403

SURVEY = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'site', 'site_survey.pdf')      # the boundary survey, 1" = 30'
S_E, S_W, W_N, N_E = (698.9, 55.2), (817.9, 557.8), (160.0, 561.9), (108.0, 174.5)      # its corners on the page, points; S line: S_W to S_E
PT_FT = 2.4
_u = [(S_E[i] - S_W[i]) / math.dist(S_E, S_W) for i in (0, 1)]
F = lambda pts: [(12 * a, 12 * n) for a, n in pts]                    # feet -> the view's inches
GREEN_F = '#e4f3e0'


def on_survey(p):
    """Lot feet -> survey page points."""
    a, n = p
    return S_W[0] + PT_FT * (a * _u[0] + n * _u[1]), S_W[1] + PT_FT * (a * _u[1] - n * _u[0])


def ring(r, by=0.0):
    return F(m.site_ring(m.grow(r, by) if by else r))


def w_line(n):
    return (n * d.W_LINE[0] / d.W_LINE[1], n)


def on_ring(p, r):
    """The point of a ring nearest to p."""
    out = []
    for a, b in zip(r, r[1:] + r[:1]):
        L = math.dist(a, b)
        t = max(0, min(1, ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / L / L))
        out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
    return min(out, key=lambda q: math.dist(p, q))


def lot(v, n1, a1, block=True, fill='#eef0fb'):
    """Property lines, the residence's corner, the house and its slabs."""
    v.line(F([w_line(n1), (0, 0), (a1, 0)]), w=2)
    P = d.PORCH
    v.poly(ring([(P['x0'], P['y0'] + 2), (P['x0'], P['y1']), (P['x1'], P['y1']), (P['x1'], P['y0'] + 2)]), c='#777777', w=.6, fill='#e2e3dc')
    v.poly(ring(m.SKIN), c='#0a1a8c', w=1.6, fill=fill)
    if block:
        v.poly(ring(m.INNER), c='#888888', w=.4)
    v.poly(ring(m.ROOF_RING), c='#0a1a8c', w=.5, dash=FINE)


def clip(poly, a1, n1):
    """The part of a lot polygon with a <= a1 and n <= n1."""
    for i, lim in ((0, a1), (1, n1)):
        out = []
        for p, q in zip(poly, poly[1:] + poly[:1]):
            if (p[i] <= lim) != (q[i] <= lim):
                t = (lim - p[i]) / (q[i] - p[i])
                c = (p[0] + (q[0] - p[0]) * t, p[1] + (q[1] - p[1]) * t)
                out += [p, c] if p[i] <= lim else [c]
            elif p[i] <= lim:
                out.append(p)
        poly = out
    return poly


def residence(v, n1, a1):
    """The existing residence and its patio, turned as the survey shows them, as far as the drawing reaches."""
    u, t = d.RES_SIDE, d.RES_DEPTH
    v.poly(F(clip([d.res(0, 0)] + [d.res(*q) for q in d.PATIO] + [d.res(u, 0)], a1, n1)), c='#777777', w=.7, fill='#ecebe6')
    v.poly(F(clip([d.res(0, 0), d.res(u, 0), d.res(u, -t), d.res(0, -t)], a1, n1)), c='#333333', w=1.8, fill='#d5d5d5')
    v.text(F([d.res(5.2, -3.9)])[0], 'EXISTING\nRESIDENCE', 8, '#333333', True, halo=False)
    v.text(F([d.res(5.4, 5)])[0], 'concrete\npatio', 8, '#555555', halo=False)


WATER_WAY = [(78.3, 25.2), (72.5, 25.2), (72.5, 17.25), (d.site((d.X_BED, 0))[0], 17.25), d.site((d.X_BED, 0))]      # the water line on the lot: round the SE corner to wall S


def septic(v, names=True, skip=()):
    tr, tank = m.septic()
    for k, r in tr.items():
        if k in skip:
            continue
        v.poly(F(r), c='#0a1a8c', w=.9, dash=None if k[0] == 'L' else DOT, fill='#dfeaf8' if k[0] == 'L' else '#f3f8fe')
        if names:
            c = [sum(p[i] for p in r) / 4 for i in (0, 1)]
            v.text(F([c])[0], k, 8, '#0a1a8c', True)
    v.poly(F(tank), c='#0a1a8c', w=1.2, fill='#ffffff')
    c = [sum(p[i] for p in tank) / 4 for i in (0, 1)]
    v.text(F([c])[0], 'TANK', 8, '#0a1a8c', True)
    co = d.site((-30, 70))
    x, y = max(p[0] for p in tank) - .5, max(p[1] for p in tank)       # into the N side at the tank's E end: 45 degrees at CO-1 and 45 at the tank
    v.line(F([d.site((-2, 70)), co, (x, co[1] - (co[0] - x)), (x, y)]), c=GREEN, w=1.6, dash=DASH)
    v.circle(F([co])[0], 5, c=GREEN, w=1.2, fill='#ffffff')


def tree(v, t, circle=True):
    p = F([t['at']])[0]
    if circle:
        v.circle(p, 12 * t['dbh'], c=GREEN, w=.8, dash=DASH, fill=GREEN_F)


def trunk(v, t):
    p = F([t['at']])[0]
    v.circle(p, max(t['dbh'] / 2, 5), c='#6b4a22', w=.9, fill='#b98b55')


def true_north(sh, x, y):
    sh.north(x, y, d.TRUE_N, 'N')


D_S = lambda: d.SITE_S_FT
W_NEAR = min(m.site_ring(m.SKIN), key=m.to_w_line)
W_FT = m.to_w_line(W_NEAR)
RES = m.ring_dist(d.RESIDENCE, m.site_ring(m.SKIN))
PAT_AT = min((d.res(*q) for q in d.PATIO), key=lambda p: m.ring_dist(p, m.site_ring(m.SKIN)))
PAT = m.ring_dist(PAT_AT, m.site_ring(m.SKIN))


# ================================================================ C-101
@sheet('C-101', 'SITE PLAN', 'Parcel, setbacks, building placement', '1" = 40\', 1" = 10\'', index='Site plan: parcel, setbacks, building, septic', notes=[
    ('BASE', ['Boundary survey of the parcel, drawn at 1" = 30\', shown at 1" = 40\'. A current boundary survey that shows the ADU follows for the permit.']),
    ('PLACEMENT', [f"Wall S stands parallel to the 216.73' south line, {fi(12 * d.SITE_S_FT)} from it to the finish. The nearest point to the 275.08' west line, the nook's NW corner, is {W_FT:.1f}' from it. RA-26-01 was approved with 11.5' and 25.5'."]),
    ('SURVEYOR', ['One Florida-licensed surveyor, hired by the owner: boundary, trees and ground levels for the permit; stakes of the corners K1 to K6 (S-101); the form boards before the pour; the final survey. The contractor calls them five working days ahead.']),
    ('HEIGHTS', [f'FF {fin(d.FF_GRADE)} above the finished ground at the walls, about {fin(d.FF_GROUND)} above today\'s: over the 1\' above the historical grade that Ord. 656.1601 asks for. The ground is raised {fin(d.RAISE)} at the walls and is back at today\'s {fi(m.BANK_W)} from them (detail 1): the fall of 6" within 10\' of FBC-R R401.3.',
                 'The surveyor\'s levels settle it. Then one mark on the site fixes FF for everybody.']),
    ('FIRE ACCESS, HOUSE NUMBER', ['By the limerock drive, as to the primary residence. Number: the signs at the gate and at the residence; City to confirm.'])])
def c101(sh):
    clip, z = fitz.Rect(70, 22, 870, 592), .75
    x0, y0 = 20, 52
    rect = fitz.Rect(sh_x(sh, x0), sh_y(sh, y0), sh_x(sh, x0) + clip.width * z, sh_y(sh, y0) + clip.height * z)
    src = fitz.open(SURVEY)
    pix = src[0].get_pixmap(matrix=fitz.Matrix(3, 3), clip=clip, colorspace=fitz.csGRAY)
    sh.page.insert_image(rect, stream=pix.tobytes('png'))
    q = lambda p: (rect.x0 + (on_survey(p)[0] - clip.x0) * z, rect.y0 + (on_survey(p)[1] - clip.y0) * z)
    blue, red = (.04, .1, .55), (.75, .1, .1)
    sh.page.draw_polyline([q(p) for p in m.site_ring(m.SKIN)], color=blue, fill=(.86, .89, 1), width=1.2, closePath=True)
    tr, tank = m.septic()
    for r in list(tr.values()) + [tank]:
        sh.page.draw_polyline([q(p) for p in r], color=blue, width=.6, closePath=True)
    sh.page.draw_polyline([q(p) for p in ((-4, -4), (97, -4), (97, 60), (-4, 60))], color=red, width=.8, dashes='[4 3] 0', closePath=True)
    sh.head(24, 34, 'SITE PLAN, WHOLE PARCEL', '1" = 40\'')
    sh.notes(628, 330, 130, 80, [('PROPOSED ADU', ['enlarged below'])])
    p = q(d.res(0, -d.RES_SE))
    sh.page.draw_circle(p, 3.2, color=red, fill=red, width=.6)
    sh.page.draw_polyline([p, (p[0] + 14, p[1] + 9), (sh_x(sh, 628), sh_y(sh, 276))], color=red, width=.6)
    sh.notes(634, 262, 140, 60, [(None, ['Red dot: water, power and data come from here.'])])
    # enlarged
    v = sh.view(50, 1080, 120, -36, -36, site=True)
    residence(v, 62, 97)
    lot(v, 62, 97)
    v.poly(ring(m.BANK_RING), c=BROWN, w=1.0, dash=DOT)
    septic(v)
    v.text(F([d.site((176, 200))])[0], f'PROPOSED ADU\n1 story, {m.AREAS["eifs"]:.0f} SF\n(950 SF allowed)', 9, '#0a1a8c', True)
    s = d.SITE_S_FT
    k6 = m.site_ring(m.SKIN)[-1]
    xs = sorted(p[0] for p in m.site_ring(m.SKIN))
    v.dim((12 * 48.2, 0), (12 * 48.2, 12 * s), 0, fi(12 * s), at=.2)
    t = W_NEAR[0] * d.W_LINE[0] + W_NEAR[1] * d.W_LINE[1]
    foot = (t * d.W_LINE[0], t * d.W_LINE[1])
    v.dim(F([foot])[0], F([W_NEAR])[0], 0, f"{W_FT:.1f}'")
    near = on_ring(d.RESIDENCE, m.site_ring(m.SKIN))
    v.dim(F([near])[0], F([d.RESIDENCE])[0], 0, f"{RES:.1f}'")
    near = on_ring(PAT_AT, m.site_ring(m.SKIN))
    v.dim(F([near])[0], F([PAT_AT])[0], 0, f"{PAT:.1f}'")
    N, E = d.L + d.NOOK, d.W
    v.dim(F([d.site((-2, -2))])[0], F([d.site((-2, N + 2))])[0], 26, fi(N + 4))
    v.dim(F([d.site((-2, -2))])[0], F([d.site((E + 2, -2))])[0], -18, fi(E + 4), above=False)
    for i, b in sv.ODU_BOX.items():
        q0, q1 = d.site(b[:2]), d.site(b[2:])
        v.box(12 * q0[0], 12 * q0[1], 12 * q1[0], 12 * q1[1], c=TEAL, w=.9)
    for (x, y), t, c, to in (((E, 180), 'E', RED, 8), ((E, sv.HOB['y']), 'D', TEAL, 8)):
        p, r = d.site((x, y)), to
        v.line(F([p, (p[0] + r, p[1])]), c=c, w=1.4, dash=DASH)
        v.tag((12 * (p[0] + r + 1.3), 12 * p[1]), t, c=c)
    v.line(F(WATER_WAY), c=BLUE, w=1.4, dash=DASH)
    v.tag((12 * 79.6, 12 * 25.2), 'W', c=BLUE)
    v.text((12 * 88.6, 12 * 30.6), 'E, D, W: from the\nresidence\'s plan SE\ncorner; the route is\nnot mapped yet', 8, '#555555')
    for q_ in sv.DOWNSPOUTS:
        p = F([d.site(q_['at'])])[0]
        v.dot(p, 3, TEAL, TEAL)
        v.text(p, q_['id'], 8, TEAL, True, d=(-15, 6) if q_['id'] == 'DS1' else (17, 5))
    for t in d.TREES:
        trunk(v, t)
        v.text(F([t['at']])[0], t['id'], 8, GREEN, True, d=(0, 13))
    p = F([d.PALM['at']])[0]
    v.circle(p, 12 * d.PALM['r'], c=GREEN, w=.7, dash=DASH)
    v.text(p, 'palm', 8, GREEN)
    v.text((12 * 60, -14), "S PROPERTY LINE, 216.73'", 8)
    q1 = w_line(30)
    v.text((12 * q1[0], 12 * q1[1]), "W PROPERTY LINE, 275.08'", 8, ang=77, d=(-10, 0))
    v.done()
    sh.head(24, 502, 'ADU PLACEMENT', '1" = 10\'')
    sh.north(600, 60, 298, 'N')
    sh.bar(560, 1120, 120, 20)
    true_north(sh, 720, 560)
    _, h = sh.table(790, 34, 'SITE DATA', ['ITEM', 'VALUE'], [
        ['Parcel', 'Parcel "A", 1.22 acres (survey)'], ['Zoning', 'RR-Acre; ADU by RA-26-01, 950 SF at most'], ['Floor area', f'{m.AREAS["eifs"]:.1f} SF to the outside of the walls'], ['To the S line', fi(12 * s)], ['To the W line', f"{W_FT:.1f}'"], ['To the residence', f"{RES:.1f}' to its nearest corner, {PAT:.1f}' to its patio"], ['Ridge', f"{fi(d.roof_top(d.RIDGE_X) + d.FF_GRADE, 2)} above the finished ground"],
        ['Porch slab', f'{m.PORCH_SF:.0f} SF'], ['Under roof', f'{m.AREAS["cover"]:.0f} SF'], ['Trees', 'None protected is removed (C-102)'], ['Sewage', 'Septic (OSTDS), 200 gallons a day']], widths=[90, 250])
    y = 34 + h + 24
    y = sh.notes(790, y, 340, 500, [
        ('SEPTIC (OSTDS), BY THE OWNER', ['A licensed septic contractor, signed by the owner, designs it, gets the permit (DOH-Duval, 62-6 FAC) and builds it, from the cleanout CO-1 on (P-102), after an evaluation of the soil and the wet-season water. Drawn: a proposal by gravity (X-4). L: first drainfield. R, dotted: kept for the later 50% and more: build, pave or park on neither.',
                            'Its levels are open: lower for cover, or built up over ground water. The house drains follow them: settle both before the slab drains are laid. Confirm that no JEA sewer is available.']),
        ('ROOF WATER', ['Gutters along the W and E eaves and the porch; downspouts DS1 to DS3 onto splash blocks that reach over the raised strip (A-103, A-302). From there over grass to the E and N, no swale dug in a root circle. None toward the drainfield (62-6.006), the neighbor, or within 1\' of a wall.']),
        ('UNDERGROUND LINES', ['W water, E electric feeder, D data: from the residence\'s plan SE corner. Its own septic tank and drainfield lie in between: they are found and marked first, then the route round them is mapped.',
                               '24" deep, W 12" from E and D at least, side by side in one wide trench where they can; by hand in the root circles of C-102. Within 10\' of a drainfield, old, new, R3 and R4 too, W is SCHEDULE 40 PVC in one line, 24" and more from it, 15" below grade, above the floor of the trenches (62-6.005).'])])
    sh.head(790, y + 16, 'LEGEND')
    v = sh.view(796, y + 34, 48)
    rows = [('#0a1a8c', None, 'house; dots: roof edge'), ('#000000', None, 'property line'), (GREEN, DASH, 'building sewer, CO-1'), (RED, DASH, 'E, electric feeder'), (BLUE, DASH, 'W, water service'), (TEAL, DASH, 'D, data; DS; heat pumps'), (BROWN, DOT, 'foot of raised ground')]
    for i, (c, ds, t) in enumerate(rows):
        a, b = 116 * (i % 2), -10 * (i // 2)
        v.line((a, b), (a + 15, b), c=c, w=1.6, dash=ds)
        v.text((a + 19, b), t, 8, align='left')
    v.done()
    y += 104
    sh.head(790, y, 'THE GROUND AT THE WALLS', '1/2" = 1\'-0"', no='1')
    ground(sh.view(980, y + 62, 24, 0, 0))


def ground(v):
    """The raised ground at a wall, in section: outside face of the block at x 0, FF at 0."""
    T, (f, e), g, t = d.WALL_T, (d.BANK['flat'], d.BANK['fall']), -d.FF_GRADE, -d.FF_GROUND
    sk = d.SKIN
    top = [(0, g), (-sk, g), (-sk - f, g - e), (-sk - m.BANK_W, t)]
    v.poly([(46, t), (46, -d.SLAB_T), (d.EDGE_W, -d.SLAB_T), (d.EDGE_W, t)], c=None, fill='#f2e3c4')
    v.poly(top + [(0, t)], c=None, fill='#f2e3c4')
    v.line((-62, t), (-sk - m.BANK_W, t), c='#8a6d3b', w=1.3)
    v.line((-sk - m.BANK_W, t), (46, t), c='#8a6d3b', w=.8, dash=DASH)
    v.line(top, w=1.3)
    v.poly([(0, 0), (46, 0), (46, -d.SLAB_T), (d.EDGE_W, -d.SLAB_T), (d.EDGE_W, -d.EDGE_D), (0, -d.EDGE_D)], w=.9, fill=CONC_F)
    v.box(0, 0, T, 9, w=.7, fill=BLOCK_F)
    v.box(-sk, g + 6, 0, 9, w=.5, fill=FOAM_F)
    v.dim((-sk - f, g - e), (-sk, g - e), 14.5, fin(f))
    v.line((-13, 0), (0, 0), w=.3)
    v.dim((-sk - m.BANK_W, t), (-sk - f, t), -3.5, fin(m.BANK_W - f), above=False)
    v.dim((31, t), (31, 0), 0, fin(-t), at=.62)
    v.dim((-10, -d.EDGE_D), (-10, g - .3), 0, fin(d.EDGE_D + g), at=.35)
    v.dim((-10, g - .3), (-10, 0), 0, fin(-g))
    v.text((-61, t), "today's\nground", 8, '#8a6d3b', align='left', d=(0, 15))
    v.text((38, 3.6), 'FF', 8.5, bold=True)
    v.done()


def sh_x(sh, x):
    from sheet import DRAW
    return DRAW.x0 + x


def sh_y(sh, y):
    from sheet import DRAW
    return DRAW.y0 + y


# ================================================================ C-102
T6 = next(r for r in m.tree_rows() if r['id'] == 'T6')


@sheet('C-102', 'TREE PLAN', 'Trees, root circles, building, septic', '1" = 10\'', index='Tree plan: trees, root circles, protection', notes=[
    ('STATUS', ['Trees from the owner\'s tapes, good to about 3". The survey locates them for the permit.']),
    ('TREES THAT STAY', ['No protected tree is removed.', 'Fence the trees off at the circles, or as far out as the work allows, before any digging. No parking, stored material or washout inside the fence, and no change of grade but the strip along the walls.']),
    ('ROOTS', ['Dashed circles: 1\' of radius for each inch of trunk, a rule of thumb and not a survey of the roots. An arborist looks at T1, T2 and T6 before the slab edge is dug.', 'Inside a circle: dig by hand or air tool, cut roots over 1" clean with a saw, cover them the same day.', 'Lines for water, power and data run outside the circles, or are bored or dug by hand.']),
    ('T6: RED CIRCLE', ['No digging, footing, post hole, change of grade or machine within 7\' of the bark: the roots there hold the tree up. An estimate.', f"The digging for the porch slab ends {fi(12 * (T6['away'] - T6['dbh'] / 24), 1)} from the bark at the slab's N edge. Dig the E half of that slab by hand; machines and spoil stay S and W of it."]),
    ('NOT PLACED YET', ['Crepe myrtle, 16". The pad of pavers beside T6: laid in 2015, on just under a quarter of its circle; it stays.'])])
def c102(sh):
    v = sh.view(60, 640, 120, -36, -36, site=True)
    for t in d.TREES:
        tree(v, t)
    residence(v, 74, 96)
    lot(v, 74, 96, block=False, fill=None)
    v.poly(ring(m.DIG), c=BROWN, w=.8, dash=DASH)
    v.poly(ring(m.BANK_RING), c=BROWN, w=1.0, dash=DOT)
    septic(v)
    for t in d.TREES:
        trunk(v, t)
        v.text(F([t['at']])[0], f"{t['id']} {t['name']}, {t['dbh']:.0f}\"", 8, GREEN, True, d=(0, 16) if t['id'] != 'T2' else (6, -14))
        if 'hold' in t:
            v.circle(F([t['at']])[0], 12 * t['hold'] + t['dbh'] / 2, c='#c00000', w=1.3)
    p = F([d.OAK['at']])[0]
    v.circle(p, 18, c=BROWN, w=1, dash=FINE, fill='#ffffff')
    v.text(p, 'T4 dead oak: comes down first', 8, BROWN, d=(0, -26))
    p = F([d.PALM['at']])[0]
    v.circle(p, 12 * d.PALM['r'], c=GREEN, w=.7, dash=DASH)
    v.text(p, 'T5\npalm', 8, GREEN)
    v.text(F([d.site((190, 190))])[0], 'PROPOSED ADU', 9, '#0a1a8c', True)
    rows = {r['id']: r for r in m.tree_rows()}
    for i, c in (('T1', (0, d.L + d.NOOK)), ('T2', (d.W, d.L))):
        t = rows[i]
        q = on_ring(t['at'], m.site_ring(m.SKIN))
        L = math.dist(q, t['at']) - t['dbh'] / 24
        v.dim(F([t['at']])[0], F([q])[0], 0, fi(12 * L, 1), at=.5)
    v.done()
    sh.head(24, 34, 'TREES', '1" = 10\'; brown dashes: 12" of working room round the slab edge; brown dots: foot of the raised ground')
    sh.bar(60, 700, 120, 20)
    true_north(sh, 850, 120)
    tr, tank = m.septic()
    rr = []
    for t in d.TREES:
        r = rows[t['id']]
        h = t['dbh'] / 24
        w = m.to_w_line(t['at']) - h
        rr.append([t['id'], t['name'], f"{t['dbh']:.0f}\"", fi(12 * (t['at'][1] - h), 1), fi(12 * w, 1), fi(12 * (m.ring_dist(t['at'], m.site_ring(m.SKIN)) - h), 1), fi(12 * (min(m.ring_dist(t['at'], x) for k, x in list(tr.items()) + [('T', tank)] if k[0] != 'R') - h), 1), f"{t['dbh']:.0f}'", f"{r['pct']:.1f}%", f"{r['raised']:.1f}%"])
    sh.table(60, 740, 'TREES: FROM THE OUTSIDE OF THE TRUNK', ['', 'TREE', 'TRUNK', 'S LINE', 'W LINE', 'HOUSE', 'SEPTIC', 'CIRCLE', 'OF IT DUG', 'RAISED'], rr, widths=[36, 118, 60, 68, 68, 68, 68, 64, 62, 62])
    sh.notes(60, 896, 630, 240, [
        ('WHAT THE NUMBERS SAY', [f"The digging for the house, with 12\" of room to work, takes {rows['T1']['pct']:.1f}% of the big cedar's circle, {rows['T2']['pct']:.1f}% of the red maple's and {rows['T6']['pct']:.1f}% of the tallow's; the porch slab included. Arborists usually worry above 20 to 25%: for T6, whose old pavers count too, ask first. No septic trench comes nearer than {min(m.ring_dist(d.TREES[0]['at'], x) for x in tr.values()):.0f}' to the middle of the cedar's trunk."]),
        ('ORDER OF WORK', ['1. Before the contract, by the owner: dead oak T4 down, stump ground. 2. Arborist, fences. 3. Slab edge near T1 and T2, and the porch near T6, by hand, roots cut clean. 4. At the end the raised ground beside the walls; then the fences go.'])])
    r_ = lambda k: f"{rows[k]['raised']:.1f}%"
    sh.notes(800, 330, 330, 800, [
        ('RAISED GROUND', [f"Beside the walls the ground comes up {fin(d.RAISE)} and is back at today's level {fi(m.BANK_W)} from them, {fin(d.BANK['porch'])} from the porch's N edge (C-101): steep on purpose, to cover few roots. It takes {r_('T1')} of T1's circle, {r_('T2')} of T2's, {r_('T6')} of T6's, and stays outside the red circle.",
                           'Inside the circles: clean sand on the mown grass, by hand, no stripping, no roller, then sod. It stays for good: the slab edge needs it (S-101).']),
        ('THE PALM T5', ['Stays. Nothing is dug inside its circle, 3\' round the middle.']),
        ('LATER LINES', ['Keep the strip S of the house between the reserve trenches and wall S free of new trees: roots seek the drainfield.']),
        ('A PATH OVER T6\'S ROOTS, LATER', ['By the owner: pavers laid on top of the ground, nothing dug (X-5). Its first 3\'-0" at the porch come before the final inspection (G-002).']),
        ('WHILE THE WORK GOES ON', ['Power and water come from the residence, free of charge. The contractor brings a toilet and a dumpster, cleans up every day, and at the end repairs ruts and restores the lawn.',
                                    'Trucks stay off the root circles and off L1 to L4 and R1 to R4, the boom truck of the truss yard too: agree on its place with the yard before the slab is poured.'])])


# ================================================================ X-1
SRC = 'Reference: not in the permit set.'


@sheet('X-1', 'PLAN, FURNISHED', 'How the rooms are meant to be used', '1/4" = 1\'-0"', notes=[
    ('STATUS', [SRC, 'The furniture is the owner\'s; drawn at the size of real pieces.']),
    ('LEGEND', ['Teal: view lines. Orange dashes: projection screen, rolled down over the view window. Grey dots: overhead.'])])
def x1(sh):
    v = quarter(sh, 112, 760)
    plan.porch(v)
    plan.skin(v)
    plan.block(v)
    plan.openings(v)
    plan.studs(v)
    plan.doors(v)
    plan.roof_edge(v)
    plan.chairs(v)
    plan.fixtures(v, furniture=True)
    s = d.FIX['SOFA']['box']
    v.line(((m.SCREEN_BOX[0] + m.SCREEN_BOX[2]) / 2, m.SCREEN_Y[0]), ((m.SCREEN_BOX[0] + m.SCREEN_BOX[2]) / 2, m.SCREEN_Y[1]), c=ORANGE, w=2, dash=DASH)
    v.link(*m.SCREEN_BOX, links.URL['SCREEN'])
    for y in (240, 312):
        v.line((s[0] + 24, 276), (d.X1, y), (d.W + 40, 276 + (y - 276) * 1.4), c=TEAL, w=.7, dash=DASH)
    v.text((292, 276), "view and screen,\n7'-10\" from the seat", 8, TEAL)
    v.text((d.W + 32, 276), 'E', 9, TEAL, True)
    for q in (((116, 360), (116, 400)),):
        v.arrow(*q, c=ORANGE)
    v.text((112, 408), 'food out through W1', 8, ORANGE)
    plan.names(v, skip=('KITCHEN', 'LIVING', 'WATER HEATER', 'BEDROOM', 'CLOSET', 'OFFICE'))
    v.text((66, 232), 'KITCHEN', 8.5, bold=True)
    v.text((180, 232), 'LIVING', 8.5, bold=True)
    v.text((215, 70), 'BEDROOM', 8.5, bold=True)
    v.text((262, 25), 'CLOSET', 8.5, bold=True)
    v.text((50, 100), 'OFFICE', 8.5, bold=True)
    for i, t in (('BED', 'king'), ('DAYBED', 'twin XL daybed'), ('SOFA', 'sofa'), ('ARMCHAIR', 'chair'), ('OTTOMAN', 'stool'), ('DESK', 'desk 84" x 30"')):
        b = d.FIX[i]['box']
        v.text(((b[0] + b[2]) / 2, (b[1] + b[3]) / 2), t, 8, '#555555', ang=90 if i == 'SOFA' else 0)
    v.done()
    sh.north(1050, 40)
    sh.bar(100, 1000, 48)
    sh.notes(712, 60, 418, 1000, [
        ('COOKING, EATING', ['Refrigerator, counter, sink, range and work table stand in one line on wall W, with an aisle 4\'-10" wide in front of the counter and 4\'-6" at its N end, beside the table under W1. That table takes what comes off the stove and passes it out to the porch counter, on the shady side of the house. W2, E of the door, is a plain window of the same size.', 'A 32" round table with four armchairs in the middle, drawn as people leave them, not pushed in.']),
        ('LIVING', ['The sofa looks E through the 6\' window. A 128" screen rolls down over the same window (A-404), its lower edge 17" over the floor; from a viewer\'s eyes on the sofa about 9\'-5". The projector stands on a shelf on wall P-MID or hangs behind the sofa. No walkway crosses between the seat and the screen but the way to the armchair. By the N wall the swivel chair with its footstool.']),
        ('SOFA, CHAIR (THE OWNER\'S)', [f"Drawn: sofa {d.SOFA['name']}, {fin(d.SOFA['w'])} x {fin(d.SOFA['d'])}; chair {d.ARMCHAIR['name']}, {fin(d.ARMCHAIR['w'])} x {fin(d.ARMCHAIR['d'])}, with its footstool, {fin(d.OTTOMAN)} square."]),
        ('OFFICE', ['At the far SW corner, behind the laundry and two doors: the quiet end. Reached from the kitchen through 6\'-9" of laundry, 43" clear between the machines. A desk under wall S, its window at the W; by the door, behind its open leaf, a niche with shelves for routers and computers.']),
        ('BEDROOM, BATHS', ['The bedroom closes from the living room by one door. Its bath opens by a barn door, 36" clear, and has no door swing to step round. The half bath opens from the living side; its shelves are 41" wide, 18" deep, and one over them deeper still.', 'In front of every toilet and sink: 36" and more.']),
        ('OUTSIDE', ['Porch 20\'-4" x 5\'-4" over the entry, the counter of W1 and the window W2.'])])


# ================================================================ X-2
@sheet('X-2', 'CORNER STAKES', 'Tapes from stake to stake, finished face', '3/16" = 1\'-0"', notes=[
    ('STATUS', [SRC, 'A field aid. The permit layout is the table of S-101 (block face, K1 to K6).']),
    ('STAKES', ['Each stake is the corner of two finished faces, 2" outside the block.', 'Two tapes from two known stakes fix a third. Check with the diagonals ST1 to ST5 and ST2 to ST6.'])])
def x2(sh):
    v = sh.view(130, 720, 64)
    v.poly(m.SKIN, w=1.4, fill='#f4f4f4')
    P = m.SKIN
    n = len(P)
    for i in range(n):
        a, b = P[i], P[(i + 1) % n]
        v.dim(a, b, 18, fi(math.dist(a, b)))
    for i, j in ((0, 4), (1, 5), (0, 3), (3, 5)):
        v.line(P[i], P[j], c='#999999', w=.5, dash=DASHDOT)
        c = [P[i][k] + (P[j][k] - P[i][k]) * {(0, 4): .72, (1, 5): .4, (3, 5): .72}.get((i, j), .4) for k in (0, 1)]
        v.text(c, fi(math.dist(P[i], P[j])), 8, '#555555', True)
    for i, p in enumerate(P):
        v.dot(p, 3, RED, RED)
        q = ((p[0] - 170), (p[1] - 190))
        h = math.hypot(*q)
        v.text(p, f'ST{i + 1}', 9, RED, True, d=(20 * q[0] / h, 20 * q[1] / h) if i != 3 else (-18, -12))
    v.done()
    sh.north(560, 60)
    sh.bar(130, 780, 64)
    f = lambda a, b: '-' if a is b else fi(math.dist(a, b))
    sh.table(60, 840, 'TAPES', [''] + [f'ST{i + 1}' for i in range(n)], [[f'ST{i + 1}'] + [f(p, q) for q in P] for i, p in enumerate(P)], widths=[50] + [96] * n)
    rows = []
    for i, p in enumerate(P):
        a, nn = m.site_ring([p])[0]
        rows.append([f'ST{i + 1}', fi(12 * nn, 4), fi(12 * a, 4), fi(12 * m.to_w_line((a, nn)), 4)])
    sh.table(700, 120, 'ON THE LOT', ['STAKE', 'TO THE S LINE', "ALONG IT, FROM THE LOT'S SW CORNER", 'TO THE W LINE'], rows, widths=[60, 110, 140, 110])


# ================================================================ X-3
@sheet('X-3', 'PLAN, CLEARANCES', "5'-0\" and 3'-0\" circles", '1/4" = 1\'-0"', notes=[
    ('STATUS', [SRC, 'Accessibility is voluntary here (G-001). The circles show what fits.']),
    ('CIRCLES', ["Purple: 5'-0\", a wheelchair's turn. Teal: 3'-0\", a person who stands and turns."])])
def x3(sh):
    v = quarter(sh, 112, 760)
    plan.porch(v)
    plan.skin(v)
    plan.block(v)
    plan.openings(v)
    plan.studs(v)
    plan.doors(v)
    plan.chairs(v, c='#8a8a8a')
    plan.fixtures(v, c='#8a8a8a', furniture=True)
    S = d.SHOWER['circle']
    big = [(S, 'bath'), ((62, 300), 'kitchen'), ((170, 222), ''), ((228, 58), 'bedroom'), ((60, 98), 'office')]
    small = [((155.9, 160), ''), ((119.1, 40), ''), ((66, 163), ''), ((104, 309), ''), ((52, 282), ''), ((66, 330), ''), ((262, 22), ''), ((176, 330), '')]
    for p, t in big:
        v.circle(p, 30, c=PURPLE, w=1.1, dash=DASH)
        v.text(p, "5'-0\"", 8, PURPLE, True)
    for p, t in small:
        v.circle(p, 18 if p[1] != 22 else 14, c=TEAL, w=1, dash=DASH)
    v.dim((d.X_SIDE + d.H6, 52), (sv._mb[0], 52), 0, '1\'-6"')
    v.dim((sv._hb[0], 134), (d.X_BW, 134), 0, '1\'-6"')
    v.done()
    sh.north(1050, 40)
    sh.bar(100, 1000, 48)
    dr = [[o['mark'], o['where'], {'hinge': ''}.get('x', '') + ('36" by sliding' if o['hinge'] == 'barn' else fin(o['ro'] - 2.5 - (2 if o['hinge'] in 'EW' and o['hinge'] else 0)) if o['hinge'] else "5'-0\"")] for o in d.DOORS]
    sh.table(712, 60, 'CLEAR WIDTH OF THE DOORS, ABOUT', ['DOOR', 'WHERE', 'CLEAR'], [['D1', 'Entry', '39"']] + dr, widths=[60, 220, 120])
    sh.notes(712, 330, 418, 600, [
        ('MASTER BATH', [f"The 5'-0\" circle lies half in the shower, over the flush edge line; it clears the toilet and the sink. In front of both the floor is open for {fi(d.FIX['MB WC']['box'][1] - d.Y0, 2)}, to wall S; the last 3'-4\" of it is the shower.",
                         'Toilet: 1\'-6" from its middle to the finished wall P-SIDE, where a bar goes; 30" to the middle of the sink.']),
        ('HALF BATH', [f"The door swings out. {fi(d.Y_OFF - d.H6 - d.FIX['HB WC']['box'][3] + 42.5)} of clear floor in front of the toilet, its middle 1'-6\" from the finished wall P-BED; 36\" beside the sink."]),
        ('KITCHEN', ['Aisle 4\'-10" and more between the counters on wall W and the round table; the 3\'-0" circle fits in front of every appliance with its door open.']),
        ('NO STEP', ['Entry: the porch slab is 5" under the floor: one step; a level platform and a ramp can come later (X-5). D1 opens out: no swing inside. Inside there is no step, no threshold and no curb.'])])


# ================================================================ X-4
# levels, inches below the finished ground at the house: cleanout, tank in, tank out, header, trench floor; the floor sits low enough for 6" of soil over 11" chambers, if the ground over them comes up as high
LV = dict(co1=round(sv.main_inv(-30.0) - 9.0, 2), tin=7.32, tout=9.32, head=11.0, floor=17.0)
WATER = LV['floor'] + 24.0


@sheet('X-4', 'SEPTIC: PROPOSED LAYOUT', 'By gravity, away from the big cedar', 'As noted', notes=[
    ('STATUS', ['A proposal for the owner\'s septic contractor and DOH-Duval. Nobody has evaluated the soil or the wet-season water yet.']),
    ('HOW HIGH: NOT SETTLED', [f"Levels count from the finished ground at the house, {fin(d.RAISE)} over today's. As drawn, the ground over sewer, tank and trenches comes up as high: a filled system, level for 4' past the trenches, then 1 in 2 down (62-6.009).",
                               f"Gravity works only if the wet-season water stands {fin(WATER - d.RAISE)} or more below today's ground. A bore hole showed 42\" on 2026-12-21, 35\" on 12-28. Higher water: a pump, or more fill, but S of L1 there is no room for a longer bank. Settle it before FF."]),
    ('CEDAR', ["No trench or tank within 25' of the middle of its trunk. Dig L3 from its S side: no machine or spoil N of it."]),
    ('TANK', ["900 gallons, concrete, two compartments, DEP approved, outlet filter, lids within 8\" of the ground. 7'-7\" x 5'-0\" outside at most; 8'-0\" long fits too. Inlet: N side, E end. Outlet: W end.", 'Ground water lifts it: fill it at once, hold it down. Shore the hole; the EOR checks it against the slab edge.']),
    ('TRENCHES', ['Infiltrator Quick4 Equalizer 24, 11" high, two rows in each 36" trench. Floor and header level. 6" of soil over them at least. No driving on them.'])])
def x4(sh):
    v = sh.view(60, 480, 60, 0, 0, site=True)
    v.line(F([w_line(27), (0, 0), (72, 0)]), w=2)
    inside = m.site_ring(m.SKIN)
    top = 27.0
    a0, a1, n0 = min(p[0] for p in inside), max(p[0] for p in inside), min(p[1] for p in inside)
    v.line(F([(a0, top), (a0, n0), (a1, n0), (a1, top)]), c='#0a1a8c', w=1.8)
    v.text((12 * (a0 + a1) / 2, 12 * 22.5), 'ADU\noffice, master bath, bedroom', 9, '#0a1a8c', True)
    septic(v, skip=('R2', 'R4'))
    p = F([d.PALM['at']])[0]
    v.circle(p, 12 * d.PALM['r'], c=GREEN, w=.9, dash=DASH)
    v.text(p, 'palm', 8, GREEN)
    o = F([d.OAK['at']])[0]
    v.circle(o, 18, c=BROWN, w=1, dash=FINE, fill='#ffffff')
    v.text(o, 'T4, dead oak', 8, BROWN, d=(0, -28))
    tr, tank = m.septic()
    x = lambda r, k: (min(p[k] for p in r), max(p[k] for p in r))
    l1, l3, l4, tk = tr['L1'], tr['L3'], tr['L4'], tank
    v.dim(F([(x(l1, 0)[0] + 3, 0)])[0], F([(x(l1, 0)[0] + 3, x(l1, 1)[0])])[0], 0, fi(12 * x(l1, 1)[0]))
    c = (x(l4, 0)[0] + 13)
    r3 = tr['R3']
    v.dim(F([(c, x(r3, 1)[1])])[0], F([(c, n0)])[0], 0, fi(12 * (n0 - x(r3, 1)[1])))
    v.dim(F([(c, x(l4, 1)[1])])[0], F([(c, x(r3, 1)[0])])[0], 0, fi(12 * (x(r3, 1)[0] - x(l4, 1)[1])))
    v.dim(F([(c, 0)])[0], F([(c, x(l4, 1)[0])])[0], 0, fi(12 * x(l4, 1)[0]))
    v.dim(F([(x(tk, 0)[1], 15.9)])[0], F([(a0, 15.9)])[0], 0, fi(12 * (a0 - x(tk, 0)[1]), 2), at=.5)
    T = d.TREES[0]['at']
    v.text((12 * 16.5, 12 * 23.2), f"big cedar T1: its middle is {fi(12 * (T[1] - x(l3, 1)[1]))} N of L3", 8, GREEN, True)
    v.text(F([d.site((-30, 70))])[0], 'CO-1', 8, GREEN, True, d=(0, 14))
    v.text((12 * 62.8, 12 * 15.5), 'R1, R3, and R2, R4 beyond them to the E,\nthe same: kept free for later', 8, '#0a1a8c')
    v.done()
    sh.head(24, 34, 'LAYOUT', '1" = 5\'')
    sh.bar(900, 520, 60, 10)
    sh.north(1040, 60)
    true_north(sh, 940, 60)
    trench_w = lambda r: m.to_w_line(min(r, key=m.to_w_line))
    hs = m.site_ring(m.SKIN)
    _, h = sh.table(24, 560, 'SIZE', ['ITEM', 'VALUE'], [['Flow, 751 to 1,200 SF of house', f"{d.SEPTIC['gpd']} gallons a day"], ['Fine sand, in a trench', '0.80 gallons a day per SF'], ['Needed', f"{d.SEPTIC['need']} SF"], ['30 chambers in 15 pairs', f"{d.SEPTIC['credit']} SF"], ['Kept for later, R1 to R4', '274 SF, over 100%']], widths=[190, 150])
    near = lambda rs: min(trench_w(r) for r in rs)
    L = [r for k, r in tr.items()]
    rows = [['Trench to the S line', "5'-0\"", fi(12 * min(x(r, 1)[0] for r in L))], ['Trench to the W line', "5'-0\"", fi(12 * near(L))], ['Trench to the house', "5'-0\"", fi(12 * min(ring_gap(r, hs) for r in L))], ['Tank to the house', "5'-0\"", fi(12 * ring_gap(tk, hs), 2)], ['Tank to a trench', '-', fi(12 * min(ring_gap(tk, r) for r in L))],
            ['Trench to trench, side by side', "2'-0\"", fi(12 * (x(tr['L2'], 1)[0] - x(l1, 1)[1]))], ['To the water line W, Schedule 40 (C-101)', "2'-0\"", fi(12 * min(m.seg_dist(p, a, b) for r in L + [tk] for p in r for a, b in zip(WATER_WAY, WATER_WAY[1:])))], ['R2 to the well, S line', "75'-0\"", "99'"]]
    _, h2 = sh.table(24, 560 + h + 20, 'DISTANCES', ['', 'LEAST', 'HERE'], rows, widths=[190, 70, 80])
    low = WATER - d.RAISE                                             # below today's ground
    _, h3 = sh.table(24, 560 + h + h2 + 36, 'DOES GRAVITY WORK? WET-SEASON WATER', ["BELOW TODAY'S GROUND", 'AS DRAWN'], [[f'{fin(low)} or deeper', 'yes'], ['35", seen 2026-12-28', 'just enough' if low == 35 else f'{fin(low - 35)} too high'], ['21", usual for the soil on the map', f'{fin(low - 21)} too high']], widths=[238, 102])
    # levels
    sh.head(420, 560, 'LEVELS', '1/2" = 1\'-0"; heights only, below the finished ground at the house; lengths shortened')
    v = sh.view(440, 680, 24)
    G = lambda y: -y
    v.line((0, 0), (224, 0), c=GREEN, w=1.6)
    v.line((-4, G(d.RAISE)), (180, G(d.RAISE)), c='#8a6d3b', w=.9, dash=DASH)
    v.text((-4, 0), 'finished ground, built up as high as at the house', 8, GREEN, align='left', d=(0, 9))
    v.text((-4, G(d.RAISE)), "today's", 8, '#8a6d3b', align='left', d=(-36, 0))
    v.box(180, G(14), 224, 9, c='#0a1a8c', w=1.4, fill='#eef0fb')
    v.text((202, 1), 'ADU', 9, '#0a1a8c', True)
    v.line((224, 9), (180, 9), w=1.6)
    v.box(166, G(LV['co1'] + 2), 171, 0, c=GREEN, w=1)
    v.box(100, G(62), 158, G(3), c='#0a1a8c', w=1.4, fill='#ffffff')
    v.text((129, G(34)), 'TANK', 9, '#0a1a8c', True)
    v.line((180, G(LV['co1'])), (158, G(LV['tin'])), c=GREEN, w=2.4)
    v.line((100, G(LV['tout'])), (70, G(LV['head'])), c=GREEN, w=2.4)
    v.box(8, G(LV['floor']), 70, G(LV['floor'] - 11), c='#0a1a8c', w=1.4, fill='#dfeaf8')
    v.text((39, G(LV['floor'] - 5.5)), 'CHAMBERS', 8, '#0a1a8c', True)
    v.line((0, G(WATER)), (94, G(WATER)), c=BLUE, w=1.4, dash=DASH)
    v.text((47, G(WATER)), f'WET-SEASON WATER: {fi(WATER)} OR DEEPER', 8, BLUE, True, d=(0, -11))
    v.text((47, G(WATER)), f'{fin(low)} below today\'s ground; seen 12-28: 35"', 8, RED, d=(0, -24))
    v.line((70, G(LV['floor'])), (90, G(LV['floor'])), w=.4)
    v.dim((84, G(LV['floor'])), (84, G(WATER)), 0, '24" least')
    v.done()
    sh.table(820, 890, 'INSIDE BOTTOMS, BELOW', ['', 'FINISHED GROUND', "TODAY'S"], [[t, fin(LV[k]), fin(LV[k] - d.RAISE)] for t, k in (('CO-1', 'co1'), ('Tank, in', 'tin'), ('Tank, out', 'tout'), ('Header', 'head'), ('Trench floor', 'floor'))], widths=[90, 120, 80])
    sh.notes(820, 1054, 310, 90, [('FIRST', ["The owner has the dead oak T4 taken down; its roots come out of L1. Ask both neighbors about wells: none may be within 75' of a trench or the tank."])])
    sh.head(420, 900, 'ACROSS TWO TRENCHES', '1/2" = 1\'-0"')
    v = sh.view(440, 960, 24)
    v.line((-6, 0), (110, 0), c=GREEN, w=1.6)
    v.line((-6, G(d.RAISE)), (110, G(d.RAISE)), c='#8a6d3b', w=.9, dash=DASH)
    for x0 in (0, 60):
        v.poly([(x0, 0), (x0, G(LV['floor'])), (x0 + 36, G(LV['floor'])), (x0 + 36, 0)], c=BROWN, w=.8, fill='#f6efe2')
        for k in (1, 19):
            v.poly([(x0 + k, G(LV['floor'])), (x0 + k + 2.5, G(LV['floor'] - 11)), (x0 + k + 13.5, G(LV['floor'] - 11)), (x0 + k + 16, G(LV['floor']))], c='#0a1a8c', w=1.1, fill='#dfeaf8')
        v.dim((x0, G(LV['floor'])), (x0 + 36, G(LV['floor'])), -12, '3\'-0"', above=False)
    v.dim((36, G(LV['floor'])), (60, G(LV['floor'])), -12, '2\'-0"', above=False)
    v.dim((96, 0), (96, G(LV['floor'])), 14, fin(LV['floor']))
    v.done()


def ring_gap(a, b):
    return min([m.ring_dist(p, b) for p in a] + [m.ring_dist(p, a) for p in b])


@sheet('X-5', 'LATER: SMALL PROJECTS', 'What the contract makes ready', notes=[('STATUS', [SRC, 'Each can be done alone, any time after move-in. Ask the City first whether it wants a permit.'])])
def x5(sh):
    sh.table(30, 40, 'READY FOR LATER', ['WHAT', 'BUILT NOW', 'TO ADD IT', 'SHEETS'], [
        ['Projection screen', 'Pine strip and beam over the view window; outlet 36 beside the N end', f"{d.SCREEN['name']}, sleeve anchors through the strip into the beam; projector on a shelf on P-MID", 'A-404, E-101'],
        ['Closet doors', 'Two openings framed for standard 5\'-0" pairs', 'Two pairs of bifold or sliding doors, casings cut to suit', 'A-104'],
        ['Grab bars', '2x10 blocking in the bath walls, grouted cells in wall S', 'Bars into the blocking; sleeve anchors into the grouted cells; seal every hole in tile', 'A-401, S-302'],
        ['Ice maker', 'Counter on two panels, 28" clear; cold stop, outlet, drain connection', 'Slide it in, connect three things', 'A-404, P-101'],
        ['Cameras', 'Boxes and cable at five eaves', 'Cameras, PoE switch, surge protectors', 'E-103'],
        ['Solar panels', 'Seams of the roof take clamps; loads allowed for (EOR)', 'No hole in the roof; an inverter beside the emergency disconnect; export limit cable in the data conduit', 'S-001, A-103, E-103'],
        ['Heat pump water heater', '240 V circuit, pan with drain, condensate can use it', 'Louvers in the panel or a duct: the nook holds only 85 cu ft of air', 'M-103'],
        ['Paver path, porch to the pad beside T6', 'Its first 3\'-0" at the porch, by the owner before the final inspection: the landing at the foot of the step (G-002). The pad has been there since 2015', 'Pavers that let water through, 5\' wide, in line with D1, laid ON TOP of the ground: grass cut short, fabric, a plastic grid of 1" to 3" filled with clean stone, pavers; 4" to 6" in all. No digging, no plate compactor, no cement; clear of the swelling at the foot of the trunk. The arborist agrees first', 'C-102'],
        ['Ramp to the entry', 'Porch slab 5" under the floor, D1 with a low threshold, 12\'-6" open between wall R and the first post', f'Platform level with the floor, 5\'-4" deep and 6\'-6" wide, 18" of it past the latch side of D1; from it straight N, 1 in 12: about 10\' down to the paver path, {d.FF_GROUND:.0f}\' to today\'s ground. On pads laid on the ground: nothing is dug within 7\' of T6', 'A-302, C-102'],
        ['Screened porch', 'Posts and beam on two sides', 'Aluminum frames between posts, beam and wall; its own permit', 'A-302'],
        ['50% more drainfield', 'Ground kept free S of the house: R1 to R4', 'Two trenches of the four, by the septic contractor', 'X-4, C-101']], widths=[170, 290, 490, 130])
