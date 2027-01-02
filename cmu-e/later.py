"""The reference sheets X-5 to X-9: what may be added to the house after move-in, or never.

None of it is in the contract.  What the contract builds to make it easy, the provisions, is on G-003 (general.PROVISIONS);
the permit sheets name only those, and this module says what each one is for.
"""
import math

import design as d
import links
import model as m
import plan
import services as sv
from arch import quarter
from book import sheet
from details import SOIL_F, T, bond, chord, course, ground_top, roof_layers, stone
from general import PROV_NO
from inside import bath_walls, wall_e
from sheet import *                                                   # noqa: F401,F403

NOT_YET = 'Nothing on this sheet is in the contract or due at move-in. What is ready for it then: the provisions of G-003, named here by their numbers.'
PAVER_F = '#ecdcc4'
pn = lambda *k: ', '.join(str(n) for n in sorted(PROV_NO[q] for q in k))
by_xy = lambda a, b: f'{fi(a, 1)} x {fi(b, 1)}'

# no, what, ready at move-in, provisions of G-003, to add it, sheets
LIST = [
    ('Gutters, downspouts', 'A solid, straight 2x6 behind the metal of the three edges that drip. Under them washed stone, which takes the water until then, or for good', ('FASCIA',), 'Three runs of gutter, three downspouts, three splash blocks. The code asks for none: the eaves reach 12" past the finish, and only those under 6" need them (FBC-R R318.5)', 'X-6'),
    ('Solar panels', 'Seams that take clamps, trusses and ties for 4 psf more, room for two cables in the data conduit', ('SEAMS', 'LOAD', 'CONDUIT'), 'Clamps on the seams, no hole in the roof; inverter beside the emergency disconnect ED; a cable to the residence for the export limit. Its own permit', 'X-6'),
    ('Cameras', 'Boxes J6 to J10 in the eaves, their cables on jacks in the network niche', ('EAVES',), 'Up to five cameras, a PoE switch in the niche, a surge protector on each cable, grounded', 'X-6, E-103'),
    ('Projection screen', 'Outlet 36; the pine strip, screwed to the tie beam over the window WV', ('OUTLET',), 'The screen, its brackets on sleeve anchors through the strip into the beam', 'X-7'),
    ('Projector', 'Lights K and L on two switches, so that the side of the screen can be dark', (), 'Hung from the vault behind the sofa, on the middle line of the screen', 'X-7'),
    ('Ice maker', 'The open bay under the counter with its outlet, cold stop and drain connection; its heat is in the loads of M-102', ('BAY',), 'Slide it in, connect three things', 'X-7'),
    ('Grab bars', '2x10 blocking in the bath walls, two grouted cells in wall S', ('BLOCKING', 'CELLS'), 'Screws into the blocking, sleeve anchors into the grouted cells; every hole in tile sealed', 'X-8'),
    ('Closet doors', 'Two openings of a standard size, 5\'-0" x 6\'-8", plumb and level', ('CLOSET',), 'Two pairs of bifold doors, or of sliding ones', 'X-8'),
    ('Paver path to the pad beside T6', 'The landing at the porch, by the owner (G-004). The pad of pavers has been there since 2015', (), 'Pavers on top of the ground, in line with D1; nothing dug. The arborist agrees first', 'X-9'),
    ('Platform and ramp to the entry', f'A porch slab {fin(-d.PORCH_SLAB["top"])} under the floor, a threshold 1/2" high, 12\'-6" of slab edge without a post, box or pipe', ('ENTRY',), 'A platform level with the floor, a ramp straight N from it, 1 in 12. Its own permit', 'X-9'),
    ('Screened porch', 'Posts and a beam on two sides, walls on the other two', (), 'Aluminum frames between posts, beam and walls. Its own permit', 'X-9'),
    ('Heat pump water heater', 'The 240 V circuit, the pan and its drain fit one', (), 'When the present heater is worn out. Louvers in the panel or a duct: the nook holds only 85 cu ft of air', 'M-103'),
    ('50% more drainfield', 'The ground of R1 to R4, S of the house, left as it is', ('GROUND',), 'Two of the four trenches, by the septic contractor, if the health department ever asks for them', 'X-4, C-101'),
    ('Water sensor in the laundry', 'Nothing needed', (), 'Battery type, on the floor beside the washer', 'A-402')]
NO = {q[0]: i + 1 for i, q in enumerate(LIST)}
GUT, SOL, CAM, SCR, PRO, ICE, BARS, CLO, PATH, RAMP, PORCH = range(1, 12)


# ================================================================ X-5
@sheet('X-5', 'LATER: THE LIST', 'After move-in, or never', notes=[
    ('WHAT THIS IS', ['Things the owner may add to the finished house. None is in the contract, none is due at move-in, and the sheets for permit and bid name none of them.']),
    ('PROVISIONS', ['What makes them easy IS in the contract and due at move-in: the twelve provisions of G-003. The fourth column says which of them serves what.']),
    ('ORDER', ['Each one stands alone: any time, in any order. Ask the City first which want a permit; expect it for the panels, the ramp, the porch screens and the drainfield.'])])
def x5(sh):
    _, h = sh.table(30, 40, 'MAY COME LATER', ['', 'WHAT', 'READY AT MOVE-IN', 'G-003', 'TO ADD IT', 'SHEETS'],
                    [[i + 1, w, r, pn(*p) or '-', a, s] for i, (w, r, p, a, s) in enumerate(LIST)], widths=[34, 168, 340, 66, 372, 100],
                    pages={(SCR - 1, 1): links.URL['SCREEN'], (ICE - 1, 1): links.URL['ICE']})
    sh.notes(30, 40 + h + 26, 1080, 1100 - h, [
        ('NOT ON THIS LIST', ['What the owner does before move-in: plywood, wood finish, the pine strip, hood cover, shelves, the landing at the porch, furniture (G-004, A-603).']),
        ('KEEP FOR THEN', ['The photographs of the open walls with a tape in the picture, the marked set of sheets and the data printouts (G-003): they show where blocking, pipes and cables are.'])], cols=2)


# ================================================================ X-6
PANEL = (41.0, 68.0)                                                  # a usual solar panel, in.
FREE = dict(ends=36.0, ridge=18.0)                                    # kept clear of panels, in. along the slope


def solar():
    """The panels that fit on the W slope: [(x0, y0, x1, y1)] in plan, two rows, 68" up the slope."""
    f = math.cos(math.atan(d.PITCH))
    x1, up = d.RIDGE_X - FREE['ridge'] * f, PANEL[1] * f
    n = int((m.ROOF_N - m.ROOF_S - 2 * FREE['ends'] + 1) // (PANEL[0] + 1))
    y0 = (m.ROOF_S + m.ROOF_N - n * (PANEL[0] + 1) + 1) / 2
    return [(x1 - (j + 1) * up - j, y0 + i * (PANEL[0] + 1), x1 - j * (up + 1), y0 + i * (PANEL[0] + 1) + PANEL[0]) for j in range(2) for i in range(n)]


@sheet('X-6', 'LATER: ROOF, EAVES', 'Gutters, solar panels, cameras', 'AS NOTED', notes=[
    ('LATER, OR NEVER', [NOT_YET]),
    ('LEGEND', ['Blue: gutters, their outlets and downspouts. Orange: solar panels. Squares: the eave boxes J6 to J10.'])])
def x6(sh):
    v = quarter(sh, 92, 790)
    v.poly(m.ROOF_RING, w=1.6, fill='#f8f9fa')
    P = d.PORCH
    v.poly([(m.NOOK_E, m.ROOF_N), (m.NOOK_E, P['y1']), (P['x1'], P['y1']), (P['x1'], m.ROOF_N)], w=1.2, fill='#f8f9fa')
    v.poly(m.SKIN, c='#666666', w=.6, dash=DASH)
    v.line((d.RIDGE_X, m.ROOF_S), (d.RIDGE_X, m.ROOF_N), w=1.4)
    v.text((d.RIDGE_X, 300), 'RIDGE', 8, bold=True, ang=90, d=(11, 0))
    S = solar()
    for b in S:
        v.box(*b, c=ORANGE, w=.8, fill='#fdf1e4')
    c = [(min(b[0] for b in S) + max(b[2] for b in S)) / 2, (min(b[1] for b in S) + max(b[3] for b in S)) / 2]
    v.text(c, f'{len(S)} PANELS\n{fin(PANEL[0])} x {fin(PANEL[1])}', 8.5, ORANGE, True)
    G = d.GUTTER['w']
    runs = [((m.EAVE_W - G, m.ROOF_S), (m.EAVE_W, m.ROOF_NOOK)), ((m.EAVE_E, m.ROOF_S), (m.EAVE_E + G, m.ROOF_N)), ((d.NOOK + d.SKIN, P['y1']), (P['x1'], P['y1'] + G))]
    for (a, b), ds in zip(runs, sv.DOWNSPOUTS):
        v.box(*a, *b, c=BLUE, w=1.3, fill='#e3ecf8')
        q = ds['at']
        o = (min(max(q[0], a[0] + 3), b[0] - 3), min(max(q[1], a[1] + 3), b[1] - 3))      # the outlet, over its downspout
        v.line(o, q, c=BLUE, w=1.2)
        v.dot(o, 2.6, BLUE, BLUE)
        v.circle(q, d.DOWN[0] / 2, c=BLUE, w=1.4, fill='#ffffff')
        v.text(q, ds['id'], 8, BLUE, True, d={'DS1': (17, 0), 'DS2': (-17, 0), 'DS3': (4, -13)}[ds['id']])
    for x in (m.EAVE_W - G / 2, m.EAVE_E + G / 2):
        v.arrow((x, 60), (x, 110), c=BLUE, w=1.2)
        v.text((x, 20), 'falls N', 8, BLUE, ang=90)
    v.arrow((230, P['y1'] + G / 2), (180, P['y1'] + G / 2), c=BLUE, w=1.2)
    v.text((262, P['y1'] + G / 2), 'falls W', 8, BLUE)
    for i, x, y, t in sv.EAVES:
        v.box(x - 4, y - 4, x + 4, y + 4, c=PURPLE, w=1.2, fill='#ffffff')
        v.text((x, y), i, 8, PURPLE, True, d=(-17, 0) if i == 'J6' else (17, 0) if x < 100 else (-17, 0))
    v.dim((m.EAVE_W, m.ROOF_S), (m.EAVE_W, m.ROOF_NOOK), 26)
    v.dim((m.EAVE_E, m.ROOF_S), (m.EAVE_E, m.ROOF_N), -30)
    v.dim((d.NOOK + d.SKIN, P['y1']), (P['x1'], P['y1']), 26)
    for k, (x, y, w, h) in sv.ODU_BOX.items():
        v.box(x, y, w, h, c=TEAL, w=.9, dash=DASH)
    q = sv.ODU_BOX['ODU-2']
    v.lead((q[0], (q[1] + q[3]) / 2), (330, (q[1] + q[3]) / 2 + 12), 'ODU-2,\non the ground', c=TEAL, align='right')
    for k in ('ODU-1', 'ODU-3'):
        q = sv.ODU_BOX[k]
        v.text(((q[0] + q[2]) / 2, (q[1] + q[3]) / 2), k, 8, TEAL, halo=False)
    ed = next(q for q in sv.FIXED if q[0] == 'ED')
    v.dot((ed[1] + 3, ed[2]), 3, RED, RED)
    v.lead((ed[1] + 2, ed[2]), (330, 168), 'ED, inverter', c=RED, align='right')
    v.done()
    sh.head(30, 34, 'FROM ABOVE', '1/4" = 1\'-0"; dashed: the finished walls')
    sh.north(600, 60)
    # the gutter at the eave
    g = sh.view(930, 216, 8, -14, 108)
    U_ = d.deck_under
    chord(g, -d.OH + 1.5, 8, U_)
    roof_layers(g, -d.OH - .6, 8)
    zs = U_(-d.OH) - 4.4
    g.box(-d.OH, zs, -d.OH + 1.5, U_(-d.OH) - .1, w=.7, fill=WOOD_F)
    g.box(-d.OH + .2, zs - .35, -d.SKIN, zs, w=.5, fill='#dcdcdc')
    g.box(-9.5, zs - .5, -6.5, zs + .1, w=.5, fill='#ffffff')
    g.line((-9.5, zs - .2), (-6.5, zs - .2), c=TEAL, w=1.2, dash=DOT)
    g.line((-d.OH + 1.6, U_(-d.OH) + 1.1), (-d.OH - .8, U_(-d.OH) + .35), (-d.OH - .8, U_(-d.OH) - 1.2), w=1.6)
    g.line((-d.OH - .25, U_(-d.OH) - .3), (-d.OH - .25, zs - .5), (-d.OH + 1.2, zs - .5), w=1.4)
    t0, q = U_(-d.OH) - .5, -d.OH - .45
    g.line((q, t0), (q, t0 - 5), (q - 4.0, t0 - 5), (q - 6, t0 - 1.8), (q - 6, t0 - .7), (q - 5.4, t0 - .7), w=1.8, c=BLUE)
    g.line((q, t0 - .3), (q - 5.8, t0 - .9), w=1.0)
    g.line((q, t0 - .6), (q + 2.4, t0 - .6), w=1.4)
    g.box(-d.SKIN, 98, -d.FOAM_T, zs - .4, w=.4, fill=EIFS_F)
    g.box(-d.FOAM_T, 98, 0, zs - .4, w=.4, fill=FOAM_F)
    bond(g, 96, 1)
    g.box(0, 104, 7.25, 105.5, w=.6, fill=WOOD_F)
    g.lead((-13, U_(-13) + .9), (-17, 117), 'drip edge, over the gutter\'s back', align='right')
    g.lead((q - 3, t0 - .6), (-24, 109), 'hidden hanger,\nscrew into the 2x6', align='right')
    g.lead((-8, zs - .4), (-13, 99.5), 'vent strip: stays open', align='right')
    g.done()
    sh.head(690, 60, 'GUTTER AT THE EAVE (1)', '1-1/2" = 1\'-0"', no='1')
    # the foot of a downspout
    w = sh.view(990, 470, 16, 0, 0)
    x0 = -62.0
    w.poly([(x0, -24), (x0, ground_top(x0))] + [(x, ground_top(x)) for x in (-d.SKIN - m.BANK_W, -26.0, -d.SKIN, 0.0)] + [(0, -24)], c=None, fill=SOIL_F)
    stone(w, m.STONE['W'][0], 0.0, ground_top)
    w.line([(x, ground_top(x)) for x in (x0, -d.SKIN - m.BANK_W, -26.0, -d.SKIN, 0.0)], w=1.2)
    w.poly([(0, 0), (20, 0), (20, -d.SLAB_T), (d.EDGE_W, -d.SLAB_T), (d.EDGE_W, -d.EDGE_D), (0, -d.EDGE_D)], w=.9, fill=CONC_F)
    course(w, 0, 3)
    w.box(-d.FOAM_T, -d.FF_GRADE + 6, 0, 24, w=.4, fill=FOAM_F)
    w.box(-d.SKIN, -d.FF_GRADE + 6, -d.FOAM_T, 24, w=.4, fill=EIFS_F)
    r = d.DOWN[0] / 2
    x, z, out = sv.DOWNSPOUTS[0]['at'][0], ground_top(-9) + 3.6, -15.0      # its mouth: 12" from the wall at least (R318.5)
    w.box(x - r, z + 5.5, x + r, 24, c=BLUE, w=1.3, fill='#eef3fa')
    w.poly([(x + r, z + 5.5), (x + r, z + 3.5), (x - 4, z), (out, z - .5), (out, z + 3.5), (x - 4, z + 4.2), (x - r, z + 5.5)], c=BLUE, w=1.3, fill='#eef3fa')
    s0, s1 = -9.0, -45.0
    top = lambda q: max(ground_top(q), -d.FF_GROUND) + 2.6
    w.poly([(s0, top(s0) + .8), (s1, top(s1)), (s1, top(s1) - 2.4), (s0, top(s0) - 2.4)], w=.9, fill='#dcdcdc')
    w.box(x - r - .3, 14, x + r + .3, 15.4, c=BLUE, w=1, fill='#ffffff')
    w.line((x + r, 14.7), (3.6, 14.7), w=1.6, c='#444444')
    w.lead((x - r, 20), (-16, 21), f'{fin(d.DOWN[0])} PVC, painted\nas the wall', c=BLUE, align='right')
    w.lead((0, 14.7), (-16, 11), 'stainless rod in a plastic\nsleeve, anchor in a web', align='right')
    w.lead((-32, top(-32) + .1), (-32, 1), 'splash block over the\nstone, its end on sod', align='right')
    w.dim((-d.SKIN, -19), (out, -19), 0, fin(-out - d.SKIN), above=False)
    w.done()
    sh.head(690, 350, 'FOOT OF A DOWNSPOUT (1)', '3/4" = 1\'-0"', no='2')
    L = [m.ROOF_NOOK - m.ROOF_S, m.ROOF_N - m.ROOF_S, P['x1'] - d.NOOK - d.SKIN]
    az = lambda a: round((a - d.TRUE_N) % 360)
    sh.notes(690, 610, 440, 520, [
        (f'{GUT}. GUTTERS, DOWNSPOUTS', [f'Provision {pn("FASCIA")}. Three straight runs: W {fi(L[0], 1)}, E {fi(L[1], 1)}, porch {fi(L[2], 1)}; {fin(d.GUTTER["w"])}, half-round or K-style, 0.032" aluminum or bare Galvalume, hangers {fin(d.GUTTER["hanger"])} apart into the 2x6. Fall 1/16" per ft: W and E to the N, the porch to the W. Wire mesh on top: trees stand close.',
                                       f'Three downspouts, {fin(d.DOWN[0])} {d.DOWN[1]}: DS1 at the nook\'s NW corner, DS2 at the NE corner, DS3 on the nook\'s N wall beside the porch. Two brackets each, never a screw in the foam. They let go of the water 12" and more from the wall (R318.5), N of the house: none toward the drainfield.',
                                       'If only one: the E side first. It keeps the drip off the outdoor unit ODU-2.']),
        (f'{SOL}. SOLAR PANELS', [f'Provisions {pn("SEAMS", "LOAD", "CONDUIT")}. The W slope first: it faces about {az(270)} degrees, southwest; the E slope {az(90)}, northeast. Drawn: {len(S)} panels, {fin(FREE["ends"])} free at both ends and {fin(FREE["ridge"])} under the ridge for the fire department (R324.6); the installer\'s drawing decides.',
                                  'Clamps on the seams, tested on the roof\'s own profile. Measure the shade of the trees before you buy. What the panel on P-MID can take from an inverter depends on its bus (NEC 705.12).']),
        (f'{CAM}. CAMERAS', [f'Provision {pn("EAVES")}. On the boxes J6 to J10; the PoE switch stands in the network niche.'])])
    sh.bar(84, 1110, 48)


# ================================================================ X-7
def throw(r):
    """How far from the screen the lens of a projector with the throw ratio r stands, in."""
    return r * d.SCREEN['image'][0]


@sheet('X-7', 'LATER: SCREEN, ICE MAKER', 'Projection screen, projector, ice maker', 'AS NOTED', notes=[
    ('LATER, OR NEVER', [NOT_YET]),
    ('ON THE PLANS', ['The screen and the seats: X-1. The bay under the counter: A-404. Outlets: E-101.'])])
def x7(sh):
    v = sh.view(60 + d.Y1 * 3, 390, 24, 0, 0)
    wall_e(v, screen=True)
    v.done()
    sh.head(30, 50, 'WALL E OF THE LIVING ROOM, WITH THE SCREEN', '1/2" = 1\'-0"; N at the left')
    # from the side
    w = sh.view(30, 860, 32, 132, 0)
    yc = m.OPEN['WV']['mid'][1]
    x0, x1 = 132.0, d.W + d.SKIN
    w.poly([(x0, 0), (x0, d.vault(x0)), (d.RIDGE_X, d.vault(d.RIDGE_X)), (d.X1, d.CEILING), (d.X1, 0)], w=1.2, fill='#fdfaf5')
    o = m.OPEN['WV']
    w.box(d.X1, 0, d.W, o['sill'], w=.8, fill=BLOCK_F)
    w.box(d.X1, o['head'], d.W, d.BEAM_TOP, w=.8, fill=BLOCK_F)
    w.box(d.X1 + 2, o['sill'], d.X1 + 5, o['head'], w=.8, fill='#e3eef6')
    w.box(d.X1 - .75, d.STRIP['z'], d.X1, d.SPRING_WHITE, w=.7, fill=WOOD_F)
    zl, zc, zt = m.SCREEN_Z
    sx = (m.SCREEN_BOX[0] + m.SCREEN_BOX[2]) / 2
    w.box(m.SCREEN_BOX[0], zc, m.SCREEN_BOX[2], zt, c=ORANGE, w=1.1, fill='#f7e3d0')
    w.line((sx, zc), (sx, zl), c=ORANGE, w=2)
    s = d.FIX['SOFA']['box']
    w.poly([(s[0], 4), (s[0], 31), (s[0] + 9, 31), (s[0] + 12, 17), (s[2], 17), (s[2], 4)], w=.9, fill='#e9e3da')
    eye = (s[0] + 18, 43.0)
    w.circle((eye[0] - 2, eye[1] + .5), 4.2, w=.8, fill='#ffffff')
    iw, ih = d.SCREEN['image']
    zi = zl + 2                                                       # the picture's lower edge
    for z in (zi, zi + ih):
        w.line(eye, (sx, z), c=TEAL, w=.6, dash=DASH)
    near, far = sx - throw(1.2), sx - throw(1.5)
    pz = zi + ih + 4
    for p, k in ((near, .9), (far, .9)):
        w.box(p - 11, pz, p, pz + 6, c=ORANGE, w=k, fill='#ffffff')
        w.line((p - 6, pz + 6), (p - 6, d.vault(p - 6)), c=ORANGE, w=1.2)
    for z in (zi, zi + ih):
        w.line((near, pz + 3), (sx, z), c=ORANGE, w=.5, dash=DOT)
    w.dim((near, 8), (sx, 8), 0, f'1.2: {fi(sx - near, 1)}')
    w.dim((far, -6), (sx, -6), 0, f'1.5: {fi(sx - far, 1)}', above=False)
    w.dim((eye[0], 60), (sx, 60), 0, fi(sx - eye[0], 1), c=TEAL)
    w.dim((sx - 9, 0), (sx - 9, zl), 0, fin(zl, 4), at=.5)
    w.text((217, 105), 'projector: 1.5 or 1.2 times\nas far as the picture is wide', 8, ORANGE, align='left')
    w.done()
    sh.head(30, 500, 'THE SEAT AND THE SCREEN, LOOKING N', '3/8" = 1\'-0"')
    # the ice maker in its bay: from the front, from the side
    a, b = d.FIX['CTR']['box'][1], d.FIX['CTR']['box'][3]
    I, k = d.ICE, d.CTR
    y0 = d.FIX['ICE']['box'][1]
    f = sh.view(646, 290, 16, a, 0)
    f.line((a - 6, 0), (b + 12, 0), w=1.4)
    f.box(a, k['z'][0], b, k['z'][1], w=1, fill='#cfcfcf')
    for p in (a, b - 1):
        f.box(p, 0, p + 1, k['z'][0], w=.8, fill=WOOD_F)
    f.box(y0, 0, y0 + I['w'], I['h'], c=ORANGE, w=1.3, fill='#fdf1e4')
    f.box(y0 + 2, 9, y0 + I['w'] - 2, 31, c=ORANGE, w=.6)
    f.link(y0, 0, y0 + I['w'], I['h'], links.URL['ICE'])
    f.text((y0 + I['w'] / 2, 20), 'ICE MAKER', 8.5, ORANGE, True)
    f.dim((a + 1, -4), (b - 1, -4), 0, fin(b - a - 2), above=False)
    f.dim((b + 7, 0), (b + 7, k['z'][0]), 0, fin(k['z'][0]))
    f.done()
    sh.head(630, 50, 'ICE MAKER IN ITS BAY', '3/4" = 1\'-0"; looking W')
    e = sh.view(866, 290, 16, 0, 0)
    e.line((0, 0), (52, 0), w=1.4)
    course(e, 0, 5)
    e.box(d.X0, k['z'][0], d.X0 + k['d'], k['z'][1], w=1, fill='#cfcfcf')
    x = d.FIX['ICE']['box'][0]
    e.box(x, 0, x + I['d'], I['h'], c=ORANGE, w=1.3, fill='#fdf1e4')
    o19 = next(q for q in sv.OUTLETS if q[0] == 19)
    e.box(d.X0 - 2.2, o19[4] - 2.2, d.X0, o19[4] + 2.2, c=PURPLE, w=1, fill='#ffffff')
    e.lead((d.X0 - .5, o19[4]), (41, 24), 'outlet 19', c=PURPLE)
    e.line((d.X0 + 1.2, k['z'][0]), (d.X0 + 1.2, 9), c=BLUE, w=1.6)
    e.lead((d.X0 + 1.2, 11), (41, 11), 'cold stop,\nfilter; drain\nto the sink', c=BLUE)
    e.dim((d.X0, -4), (x, -4), 0, fin(x - d.X0), above=False)
    e.dim((x, -4), (x + I['d'], -4), 0, fin(I['d']), above=False)
    e.done()
    sh.head(860, 50, 'FROM THE S SIDE', '3/4" = 1\'-0"; looking N')
    sh.notes(630, 360, 500, 770, [
        (f'{SCR}. PROJECTION SCREEN', [f'Provision {pn("OUTLET")}. {d.SCREEN["name"]}, 128", electric, {fin(d.SCREEN["w"], 8)} long with its case, in the middle over WV. Its brackets go through the pine strip into the tie beam: 1/4" sleeve anchors. It plugs into outlet 36 at its N end and has a remote: no switch.',
                                     f'Lowered, its edge hangs {fin(zl, 4)} over the floor, in front of the whole window. No light and no head stands in its way.']),
        (f'{PRO}. PROJECTOR', [f'The picture is {fin(iw)} wide. The lens stands 1.2 to 1.5 times as far from the screen with most models: {fi(sx - near, 1)} to {fi(sx - far, 1)}, over the sofa\'s back or behind it, on the screen\'s middle line, {fi(yc - d.Y_MID - d.H6, 1)} N of wall P-MID. Hang it from the vault, into a truss.',
                              f'A shelf on P-MID, over outlet 24, is that far off the line: it suits only a model whose lens shifts the picture sideways by {100 * (yc - d.Y_MID - d.H6) / iw:.0f}% of its width.',
                              'Lights K and L have switches of their own: the screen side stays dark while the kitchen is lit.']),
        (f'{ICE}. ICE MAKER', [f'Provision {pn("BAY")}. {d.ICE["name"]}, {fin(I["w"])} x {fin(I["d"])} x {fin(I["h"])}, without its legs, flat on the floor; or equal. The bay is {fin(b - a - 2)} wide: room for the hand that connects it.',
                            'Outlet 19 shares circuit 16 with the range hood. Water: the cold stop with its filter. Drain: a pump with a hose to the capped inlet on the kitchen sink\'s tailpiece, over an air gap, above the trap (P-101). Its heat, 2,500 BTU/h, is in the loads of M-102.'])])
    sh.bar(60, 1110, 32, 10)


# ================================================================ X-8
@sheet('X-8', 'LATER: GRAB BARS, CLOSET DOORS', 'Both baths; the bedroom closet', '1/2" = 1\'-0"', notes=[
    ('LATER, OR NEVER', [NOT_YET]),
    ('LEGEND', ['Red dashes: grab bars. Brown bands: the 2x10 blocking behind plywood and tile. Everything else in the views is on A-401.'])])
def x8(sh):
    bath_walls(sh, bars=True)
    v = sh.view(30 + 345 * 2.25, 1085, 32, 0, 0)
    f = lambda x: -x
    z1, lo, hi = 80.0, d.X_BE, d.X1
    v.box(f(hi), 0, f(lo), d.CEILING, w=1.1, fill='#fbf5e8')
    for k in ('D7', 'D8'):
        o = m.DOOR[k]
        a, b = o['mid'] - 30, o['mid'] + 30
        v.box(f(b) - 2.5, 0, f(a) + 2.5, z1 + 2.5, w=.8, fill=WOOD_F)
        v.box(f(b), 0, f(a), z1, w=1, fill='#ffffff')
        for i in range(4):
            p = f(b) + 15 * i
            v.box(p + .3, .5, p + 14.7, z1 - 1, c=RED, w=.9)
            n = p + (14.7 if i % 2 == 0 else .3)                      # the fold of each pair
            v.line((n, z1 - 1), (2 * p + 15 - n, 40), (n, .5), c=RED, w=.35, dash=FINE)
        v.text((f(o['mid']), 60), k, 9, RED, True)
        v.dim((f(b), -5), (f(a), -5), 0, fi(60), above=False)
    v.dim((f(hi) - 6, 0), (f(hi) - 6, z1), 0, fi(z1))
    v.done()
    sh.head(30, 800, f'CLOSET DOORS ({CLO})', '3/8" = 1\'-0"; from the bedroom, E at the left')
    sh.notes(400, 795, 360, 335, [
        (f'{BARS}. GRAB BARS', [f'Provisions {pn("BLOCKING", "CELLS")}. Bars 1-1/4" to 1-1/2" thick, 1-1/2" clear of the wall, for 250 lb in any direction. Stainless screws 2" into the blocking, all screws of a flange in it.',
                                'WALL S OF THE SHOWER: sleeve anchors into the grouted cells at 11\'-0" and 14\'-4" E of K1: the level bar on the W side of the window, the upright one on its E side. A flange that misses a grouted cell: sleeve anchors in the face shells.',
                                'IN TILE: drill with a diamond bit, fill each hole with polyurethane sealant before the screw: the membrane is behind it.'])])
    sh.notes(775, 795, 355, 335, [
        (f'{CLO}. CLOSET DOORS', [f'Provision {pn("CLOSET")}. Each opening takes a standard pair of bifold doors for 5\'-0" x 6\'-8": track into the head, pivots on the floor with glue or a bracket on the jamb, no drilling of the slab. Sliding doors fit too, but leave only half of an opening free at a time.',
                                  'Paint as the other inside doors (A-602). Keep the lights C1 and C2 clear: the track stands in front of them.'])])
    sh.bar(940, 1135, 24, 5)


# ================================================================ X-9
def ramp():
    """Platform and ramp, plan boxes: the platform on the porch slab, the run down to the path's pavers, the run down to today's ground."""
    o = m.OPEN['D1']
    top, c = d.LANDING['t'] - d.FF_GROUND, o['mid'][0]
    y, post = d.PORCH['y1'], d.PORCH['posts'][0][0] - d.PORCH['post_w'] / 2
    return dict(platform=(o['a'][0] - 18, d.PORCH['y0'] + d.SKIN, post, y), pavers=(c - 24, y, c + 24, y - 12 * top), ground=(c - 24, y, c + 24, y + 12 * d.FF_GROUND))


@sheet('X-9', 'LATER: PATH, RAMP, PORCH', 'Paver path, platform, ramp, porch screens', 'AS NOTED', notes=[
    ('LATER, OR NEVER', [NOT_YET]),
    ('TREE T6', ['Red circle: 7\' from the bark. Nothing is dug in it, ever: no footing, no post hole, no trench for an edge.', 'An arborist looks at the tree before anything is laid over its roots, and says how near to the trunk.']),
    ('LEGEND', ['Tan: pavers. Orange: platform and ramp. Green dashes: T6\'s root circle.'])])
def x9(sh):
    v = sh.view(40, 672, 48, 40, 340)
    t = next(q for q in d.TREES if q['id'] == 'T6')
    o = d.site((0, 0))
    at = lambda p: (12 * (p[0] - o[0]), 12 * (p[1] - o[1]))           # lot feet -> plan inches
    c = at(t['at'])
    top = 740.0
    arc = [(c[0] + 12 * t['dbh'] * math.cos(q / 60 * math.pi), c[1] + 12 * t['dbh'] * math.sin(q / 60 * math.pi)) for q in range(120)]
    arc = [p for p in arc if 428 < p[1] < top]
    k = max(range(len(arc)), key=lambda i: math.dist(arc[i], arc[i - 1]))
    v.line(arc[k:] + arc[:k], c=GREEN, w=.9, dash=DASH)
    v.circle(c, 12 * t['hold'] + t['dbh'] / 2, c='#c00000', w=1.3)
    P = d.PORCH
    L = m.LANDING
    v.poly([(L[0], L[1]), (L[2], L[1]), (L[2], top - 20), (L[0], top - 20)], c='#7a5a30', w=.8, fill='#f7efe3', dash=DASH)
    v.box(*L, c='#7a5a30', w=1, fill=PAVER_F)
    v.text(((L[0] + L[2]) / 2, top - 34), 'path to the pad of pavers\nbeside T6, not surveyed yet', 8, '#7a5a30')
    v.circle(c, t['dbh'] / 2, c='#6b4a22', w=1, fill='#b98b55')
    v.text(c, 'T6', 9, GREEN, True, d=(0, 16))
    v.box(d.NOOK + d.SKIN, P['y0'] + d.SKIN, P['x1'], P['y1'], w=.8, fill='#efefef')
    for q in P['posts']:
        h = P['post_w'] / 2
        v.box(q[0] - h, q[1] - h, q[0] + h, q[1] + h, w=1, fill=WOOD_F)
    op = {k: m.OPEN[k] for k in ('W1', 'D1', 'W2')}
    xs = [d.NOOK] + [x for k in op for x in (op[k]['a'][0], op[k]['b'][0])] + [d.W]
    for a, b in zip(xs[::2], xs[1::2]):
        v.box(a, d.L - T, b, d.L, w=.8, fill=BLOCK_F)
        v.box(a, d.L, min(b, d.W) , d.L + d.SKIN, w=.4, fill=FOAM_F)
    v.box(d.NOOK - T, d.L - T, d.NOOK, d.L + d.NOOK, w=.8, fill=BLOCK_F)
    v.box(d.NOOK, d.L, d.NOOK + d.SKIN, d.L + d.NOOK + d.SKIN, w=.4, fill=FOAM_F)
    for k in ('W1', 'W2'):
        v.box(op[k]['a'][0], d.L - 6, op[k]['b'][0], d.L - 2, c=BLUE, w=.6, fill='#e3eef6')
        v.text((op[k]['mid'][0], d.L - 14), k, 8, BLUE, True)
    R = ramp()
    for k, w_ in (('ground', .8), ('pavers', 1.4)):
        v.box(*R[k], c=ORANGE, w=w_, dash=DASH if k == 'ground' else None)
    v.box(*R['platform'], c=ORANGE, w=1.5, fill='#fdf1e4')
    hx, hy = op['D1']['b'][0] - 1, d.L
    v.line((hx, hy), (hx, hy + 42), w=1.3)
    v.arc((hx, hy), 42, 90, 180, w=.4)
    v.text((op['D1']['mid'][0] - 2, d.L - 14), 'D1', 8, BLUE, True)
    v.text(((R['platform'][0] + R['platform'][2]) / 2 - 8, 410), 'platform', 8, ORANGE, True)
    a = R['pavers']
    v.arrow(((a[0] + a[2]) / 2, a[1] + 8), ((a[0] + a[2]) / 2, a[3] - 8), c=ORANGE, w=1.2)
    v.text(((a[0] + a[2]) / 2, (a[1] + a[3]) / 2), 'ramp\n1 in 12', 8, ORANGE, True)
    v.dim((a[0], a[1]), (a[0], a[3]), 16, fi(a[3] - a[1]))
    g = R['ground']
    v.dim((g[0], g[1]), (g[0], g[3]), 44, fi(g[3] - g[1]))
    v.dim((a[0], a[3]), (a[2], a[3]), 10, fi(a[2] - a[0]))
    p = R['platform']
    v.dim((p[0], P['y1']), (p[0], p[1]), -14, fi(p[3] - p[1]))
    v.dim((d.NOOK, 436), (P['posts'][0][0] - h, 436), 0, fi(P['posts'][0][0] - h - d.NOOK, 2), at=.2)
    near = c[0] - t['dbh'] / 2 - a[2]
    v.dim((a[2], c[1]), (c[0] - t['dbh'] / 2, c[1]), 0, fi(near, 1))
    v.done()
    sh.head(24, 34, 'PLAN', '1/4" = 1\'-0"')
    sh.north(500, 60)
    # along the ramp
    w = sh.view(60, 888, 32, d.L - 20, 0)
    x1, zt, zp = g[3] + 24, -d.FF_GROUND, d.LANDING['t'] - d.FF_GROUND
    w.poly([(d.L - 20, zt), (x1, zt), (x1, zt - 10), (d.L - 20, zt - 10)], c=None, fill=SOIL_F)
    w.line((P['y1'], zt), (x1, zt), c='#8a6d3b', w=1.2)
    w.poly([(d.L - 20, 0), (d.L, 0), (d.L, -d.EDGE_D), (d.L - d.EDGE_W, -d.EDGE_D), (d.L - d.EDGE_W, -4), (d.L - 20, -4)], w=.8, fill=CONC_F)
    w.poly([(d.L + .5, m.PORCH_Z[0]), (P['y1'], m.PORCH_Z[1]), (P['y1'], m.PORCH_Z[1] - 12), (P['y1'] - 12, m.PORCH_Z[1] - 12), (P['y1'] - 12, m.PORCH_Z[1] - 3.8), (d.L + .5, m.PORCH_Z[0] - 4)], w=.8, fill=CONC_F)
    w.box(P['y1'], zt, x1, zp, c='#7a5a30', w=.8, fill=PAVER_F)
    w.poly([(p[1], 0), (P['y1'], 0), (P['y1'], -1.5), (p[1], -1.5)], c=ORANGE, w=1.3, fill='#fdf1e4')
    w.poly([(a[1], 0), (a[3], zp), (a[3], zp), (a[1], -1.5)], c=ORANGE, w=1.3, fill='#fdf1e4')
    w.line((a[1], 0), (g[3], zt), c=ORANGE, w=.8, dash=DASH)
    w.box(d.L - T, 0, d.L, 30, w=.7, fill='#ccd6e4')
    w.text((d.L - T / 2, 15), 'D1', 8, BLUE, True)
    for x, n in ((P['y1'] + 5, 0), (a[3] - 30, 0)):
        w.line((x, -12 * 0 - (x - a[1]) / 12), (x, 36 - (x - a[1]) / 12), c=ORANGE, w=1.2)
    w.line((P['y1'] + 5, 36 - 5 / 12), (a[3] - 30, 36 - (a[3] - 30 - a[1]) / 12), c=ORANGE, w=1.6)
    w.dim((a[1], 44), (a[3], 44), 0, f'{fi(a[3] - a[1])}, to the pavers')
    w.dim((p[1], 44), (P['y1'], 44), 0, fi(P['y1'] - p[1]))
    w.dim((x1 - 10, zp), (x1 - 10, 0), 0, fin(-zp))
    w.line((a[3], 0), (x1, 0), c='#888888', w=.35, dash=FINE)
    w.text((x1 - 26, 3), 'floor', 8, '#888888')
    w.lead((g[3] - 20, zp - 2), (g[3] - 40, -28), f'pavers on top of today\'s ground, {fin(d.LANDING["t"])} in all', c='#7a5a30', align='right')
    w.done()
    sh.head(24, 748, 'ALONG THE RAMP, LOOKING W', '3/8" = 1\'-0"; dashed: without the path, down to today\'s ground')
    # the path's layers
    q = sh.view(90, 1056, 12, 0, 0)
    q.box(-8, -9, 74, 0, c=None, fill=SOIL_F)
    q.line((-8, 0), (74, 0), c='#8a6d3b', w=1.2)
    q.line((0, .15), (60, .15), c='#333333', w=1.2, dash=FINE)
    q.box(0, .3, 60, 2.6, w=.7, fill='#f4f4f2')
    for i in range(40):
        q.circle((.9 + 1.5 * i, 1.0 + .8 * (i % 2)), .62, c='#777777', w=.3, fill='#dcdcd8')
    for i in range(7):
        q.box(8.6 * i + .2, 2.7, min(8.6 * i + 8.3, 60), 5.0, w=.8, fill=PAVER_F)
    q.dim((0, 8.5), (60, 8.5), 0, fi(60))
    q.dim((66, 0), (66, 5), 0, fin(d.LANDING['t']))
    q.done()
    sh.head(24, 980, f'LAYERS OF THE PATH ({PATH})', '1" = 1\'-0"')
    lat = op['D1']['a'][0] - p[0]
    sh.notes(655, 60, 475, 720, [
        (f'{PATH}. PAVER PATH', [f'From the landing of G-004 to the pad of pavers beside T6, {fi(60)} wide, in line with D1. ON TOP of the ground: grass cut short, filter fabric, a plastic grid of 1" to 3" filled with clean stone, pavers with open joints; 4" to 6" in all. Water and air reach the roots.',
                                  'No digging, no plate compactor, no cement, no edge staked into the roots; clear of the swelling at the foot of the trunk. The pad has been there since 2015, on just under a quarter of T6\'s circle; with the digging for the porch and the raised bank (C-102) about 40% of the circle is touched before the path. Arborists worry from 20 to 25% on: theirs is the word on it.']),
        (f'{RAMP}. PLATFORM AND RAMP', [f'Provision {pn("ENTRY")}. PLATFORM: level with the floor, on the porch slab, {by_xy(p[2] - p[0], p[3] - p[1])}, from {fin(lat)} past the latch side of D1 to the porch\'s W post; the leaf swings out over it. Treated or aluminum frame, screwed to nothing but the slab.',
                                        f'RAMP: straight N, 1 in 12: {fi(a[3] - a[1])} down to the path, or {fi(g[3] - g[1])} down to today\'s ground without one. {fi(a[2] - a[0])} wide, handrails on both sides, curbs 4" high. On pads laid on the ground, no post hole. It passes {fi(near, 1)} from T6\'s bark, inside the red circle.',
                                        'The step beside the platform stays. Nothing of it touches the EIFS or stops the water of the porch roof, which then falls on the ramp: a strip of gutter helps here (X-6).']),
        (f'{PORCH}. SCREENED PORCH', [f'Aluminum frames with insect screen between the two posts, the beam, wall R and wall N: {fi(P["x1"] - P["x0"] - d.SKIN)} along the N, {fi(P["y1"] - P["y0"] - d.SKIN)} at the E end; a screen door in line with D1, 42" at least, if a ramp is to pass. Frames on the slab\'s edge with a gap of 1/4" under the sill, so that the slab drains N.',
                                      'WIND: the frames and their screws for the loads of S-001. Posts and ledger carry an open porch: the engineer looks at it first.']),
        ('WHEELS', ['A level floor, no step, no threshold inside (X-3). With platform and ramp the way in from the path has none either. Accessibility is voluntary here (G-001).']),
        ('MOWER, WHEELBARROW', ['The path carries them, a car or truck never.'])])
    sh.bar(400, 715, 48, 10)
