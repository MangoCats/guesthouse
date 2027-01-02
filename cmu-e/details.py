"""A-301 to A-303: wall sections, the counter window, porch, roof water, flashing.  Pieces of section drawing that the S sheets use too."""
import math

import design as d
import model as m
import services as sv
from book import sheet
from sheet import *                                                   # noqa: F401,F403

T, GL = d.WALL_T, -d.FF_GRADE
WET = '#1f4fa3'                                                       # flashing, water barriers
SEAL = '#c62828'                                                      # sealant
F0, F1 = d.FRAME_AT                                                   # front and back of a window frame, in from the block's outside face
FM = (F0 + F1) / 2


def course(v, z, n=1, x=0.0, grout=False, t=T):
    """n block courses in section from z up, outside face at x; grout: the cells are full."""
    for i in range(n):
        q = z + 8 * i
        v.box(x, q, x + t, q + 7.625, w=.6, fill='#e2e2e2')
        if grout:
            v.box(x + 1.3, q, x + t - 1.3, q + 7.625, w=.3, fill=CONC_F)
        else:
            v.box(x + 1.3, q, x + t - 1.3, q + 7.625, w=.4, fill='#ffffff')
        v.box(x, q + 7.625, x + t, q + 8, w=.25, fill='#bdbdbd')


def bond(v, z, n=2, x=0.0, lintel=False):
    """The tie beam of walls W, E and S in section: n courses of bond beam block from z up, grouted solid, two bars in each; lintel: the lowest course is U-block, closed below, with a stirrup."""
    for i in range(n):
        q = z + 8 * i
        v.box(x, q, x + T, q + 7.625, w=.7, fill='#e2e2e2')
        v.box(x, q + 7.625, x + T, q + 8, w=.25, fill='#bdbdbd')
    v.box(x + 1.3, z + (1.5 if lintel else 0), x + T - 1.3, z + 8 * n - .375, w=.5, fill=CONC_F)
    for i in range(n):
        for a in (x + 2.5, x + T - 2.5):
            v.dot((a, z + 8 * i + 3.2), 2.2, STEEL, STEEL)
    if lintel:
        v.line((x + 2.0, z + 8 * n - 2), (x + 2.0, z + 2.3), (x + T - 2.0, z + 2.3), (x + T - 2.0, z + 8 * n - 2), c=STEEL, w=.7)


def eifs(v, z0, z1, x=0.0):
    v.box(x - d.FOAM_T, z0, x, z1, w=.5, fill=FOAM_F)
    v.box(x - d.SKIN, z0, x - d.FOAM_T, z1, w=.5, fill=EIFS_F)


def stone(v, x0, x1, top):
    """A strip of washed stone in the top of the raised ground between x0 and x1, on fabric; top(x): the ground."""
    t, n = d.STONE['t'], max(4, round((x1 - x0) / 1.55))
    v.poly([(x0, top(x0)), (x1, top(x1)), (x1, top(x1) - t), (x0, top(x0) - t)], w=.4, fill='#f4f4f2')
    for i in range(n):
        for j, r in enumerate((.66, .72, .6)):
            x = x0 + (x1 - x0) * (i + .5) / n + (.34 if j == 1 else -.12) * (1 if i < n - 1 else -1)
            v.circle((x, top(x) - .7 - .8 * j), r * (1 + .12 * ((i * 7 + j * 3) % 3 - 1)), c='#666666', w=.35, fill='#dcdcd8')
    v.line((x0, top(x0) - .2), (x0, top(x0) - t - .1), (x1, top(x1) - t - .1), (x1, top(x1) - .2), c='#333333', w=.9, dash=FINE)


def ground_top(x):
    """The finished ground beside wall W at x: the strip, then the bank."""
    f = -d.SKIN - d.BANK['flat']
    return GL if x >= -d.SKIN else GL - d.BANK['fall'] * (-d.SKIN - x) / d.BANK['flat'] if x >= f else max(-d.FF_GROUND, GL - d.BANK['fall'] - (f - x) / d.BANK['slope'])


def slab(v, x1=60.0, steel=True, soil=True, wire=True, stones=False):
    """Thickened edge and slab, outside face of the edge at x 0; the raised ground beside it, and today's (fine dashes); stones: the strip of stone under the eave."""
    if soil:
        v.box(0, d.EDGE_D * -1 - 8, x1, -d.SLAB_T, c=None, fill=SOIL_F)
        lo = -30.0 if stones else -26.0
        top = [(x, ground_top(x)) for x in (0.0, -d.SKIN, -26.0, lo)]
        v.poly([(0, -d.EDGE_D - 8)] + top + [(lo, -d.EDGE_D - 8)], c=None, fill=SOIL_F)
        if stones:
            stone(v, m.STONE['W'][0], 0.0, ground_top)
        v.line(top, w=1.2)
        for a, b in ((lo, 0), (d.EDGE_W + 1, x1)):
            v.line((a, -d.FF_GROUND), (b, -d.FF_GROUND), c='#8a6d3b', w=.5, dash=FINE)
    v.poly([(0, 0), (x1, 0), (x1, -d.SLAB_T), (d.EDGE_W, -d.SLAB_T), (d.EDGE_W, -d.EDGE_D), (0, -d.EDGE_D)], w=.9, fill=CONC_F)
    v.line((x1, -d.SLAB_T - .5), (d.EDGE_W + .5, -d.SLAB_T - .5), (d.EDGE_W + .5, -d.EDGE_D - .5), (-.0, -d.EDGE_D - .5), c=WET, w=1.0, dash=DASH)
    if steel:
        for x, z in ((3.3, -18.6), (12.7, -18.6), (3.3, -3.3), (12.7, -3.3)):
            v.dot((x, z), 2.4, STEEL, STEEL)
        v.line((5.5, -5), (5.5, -1.6), (40, -1.6), c=STEEL, w=1.2)
        if wire:
            v.line((16, -2.2), (x1, -2.2), c=STEEL, w=.6, dash=DOT)


def beam(v, z0, z1, x=0.0, t=T):
    v.box(x, z0, x + t, z1, w=.9, fill=CONC_F)
    for p in ((x + 2.1, z0 + 2.1), (x + t - 2.1, z0 + 2.1), (x + 2.1, z1 - 2.1), (x + t - 2.1, z1 - 2.1)):
        v.dot(p, 2.2, STEEL, STEEL)
    v.box(x + 1.6, z0 + 1.6, x + t - 1.6, z1 - 1.6, c=STEEL, w=.7)


def roof_layers(v, x0, x1, fill=True):
    """Deck, underlayment, metal between two plan x on the W slope."""
    f = (1 + d.PITCH ** 2) ** .5
    u = d.deck_under
    v.poly([(x0, u(x0)), (x1, u(x1)), (x1, u(x1) + d.DECK * f), (x0, u(x0) + d.DECK * f)], w=.6, fill=PLY_F)
    v.line((x0, u(x0) + (d.DECK + .25) * f), (x1, u(x1) + (d.DECK + .25) * f), c=WET, w=.9)
    v.line((x0, u(x0) + (d.DECK + .55) * f), (x1, u(x1) + (d.DECK + .55) * f), w=1.2)


def chord(v, x0, x1, top, depth=3.5, slope=None, fill=WOOD_F):
    s = d.PITCH if slope is None else slope
    f = (1 + s * s) ** .5
    v.poly([(x0, top(x0)), (x1, top(x1)), (x1, top(x1) - depth * f), (x0, top(x0) - depth * f)], w=.7, fill=fill)


def insul(v, pts, c='#c0487a'):
    v.poly(pts, c=None, fill=INS_F)
    v.hatch(pts, 7, 45, c='#e4a9c2', w=.35)
    v.hatch(pts, 7, -45, c='#e4a9c2', w=.35)


def eave(v, x1, vaulted=False, z_low=None):
    """The eave at wall W: plate, truss heel, overhang, drip edge, soffit."""
    u = d.deck_under
    pl = d.BEAM_TOP + d.PLATE
    gz = d.CEILING + d.GYP
    v.box(0, d.BEAM_TOP, 7.25, pl, w=.7, fill=WOOD_F)
    zb = (lambda x: pl) if not vaulted else (lambda x: pl + max(0, x - d.X0) * d.VAULT)
    air = lambda x: u(x) - 1.6
    lo, hi = (d.WOOL[0], sum(d.WOOL))                                 # two layers of batts: between the lower chords, and across them
    full = next(x / 4 for x in range(6, 400) if air(x / 4) >= zb(x / 4) + hi)
    insul(v, [(1.5, pl + .1), (d.X0, zb(d.X0)), (x1, zb(x1)), (x1, zb(x1) + lo), (d.X0, zb(d.X0) + lo), (1.5, pl + lo)])
    insul(v, [(1.5, pl + lo), (d.X0, zb(d.X0) + lo), (x1, zb(x1) + lo), (x1, zb(x1) + hi), (full, zb(full) + hi), (1.5, air(1.5))])
    v.line((1.5, air(1.5)), (full, zb(full) + hi), (x1, zb(x1) + hi), w=.5, c='#c0487a')
    if vaulted:
        v.poly([(0, pl), (d.X0, pl), (x1, zb(x1)), (x1, zb(x1) + 3.6), (0, pl + 3.5)], w=.7, fill=WOOD_F)
    else:
        v.box(0, pl, x1, pl + 3.5, w=.7, fill=WOOD_F)
    v.line((1.5, air(1.5)), (min(x1, 60), air(min(x1, 60))), c=TEAL, w=.9)
    chord(v, -d.OH + 1.5, x1, u)
    roof_layers(v, -d.OH - .6, x1)
    v.poly([(T, gz - d.GYP), (x1, gz - d.GYP + (d.VAULT * (x1 - T) if vaulted else 0)), (x1, gz + (d.VAULT * (x1 - T) if vaulted else 0)), (T, gz)], w=.6, fill='#f4f4f4')
    # overhang: sub-fascia, fascia metal, soffit with its vent, drip edge
    zs = u(-d.OH) - 4.4
    v.box(-d.OH, zs, -d.OH + 1.5, u(-d.OH) - .1, w=.7, fill=WOOD_F)
    v.line((-d.OH - .25, u(-d.OH) + .9), (-d.OH - .25, zs - .4), (-d.OH + 1.2, zs - .4), w=1.4)
    v.box(-d.OH + .2, zs - .35, -d.SKIN, zs, w=.5, fill='#dcdcdc')
    v.box(-9.5, zs - .5, -6.5, zs + .1, w=.5, fill='#ffffff')
    v.line((-9.5, zs - .2), (-6.5, zs - .2), c=TEAL, w=1.0, dash=DOT)
    v.line((-d.OH - .8, u(-d.OH - .8) + .9), (-d.OH - .8, u(-d.OH - .8) - .9), (-d.DRIP, u(-d.OH - .8) - 1.2), c='#333333', w=1.1)
    v.arrow((-8, zs - 4), (-8, zs + 1.4), c=TEAL, w=.9, head=5)
    v.arrow((-3, u(-3) - 2.6), (6, u(6) - 1.0), c=TEAL, w=.9, head=5)
    return zs


@sheet('A-301', 'WALL SECTIONS', 'Slab to roof: eave wall, gable tops', 'AS NOTED', index='Wall sections: slab, block wall, tie beam, eave, both gables', notes=[
    ('AIR, WATER, HEAT', ['Red dash-dot on the block: a liquid-applied air and water barrier over the whole outside of the block, under the foam. It is the wall\'s air barrier; the gypsum is the ceiling\'s. They meet on the tie beam.',
                          'Every hole through the wall is sealed to it before the foam goes on (A-303, G-002).']),
    ('INSIDE FACE', ['The block stays bare and is limewashed (A-602): lay it with the good face in, joints struck flush, no chips. No furring, no wiring on the surface: boxes sit in the cells (S-301).']),
    ('EIFS', ['Its own Florida approval, over masonry, with drainage. Heavy mesh (15 oz) up to 6\'-0" on walls E and N and round the porch.',
              'Stops 6" above the ground: the inspector sees the slab edge, and termites cannot pass behind it unseen (R318).']),
    ('SEE', ['Steel: S-501, S-502. Roof edges, windows, pipes: A-303. Ceilings: A-105.'])])
def a301(sh):
    v = sh.view(215, 850, 16, 0, 0)
    slab(v, 48, stones=True)
    course(v, 0, 11)
    bond(v, 88)
    v.line((T / 2 + .9, -14), (T / 2 + .9, 101), c=STEEL, w=1.3)
    eifs(v, GL + 6, 104)
    v.line((-.12, GL + 6), (-.12, 104), c=SEAL, w=1.1, dash=DASHDOT)
    v.box(-d.SKIN - .1, GL + 5.7, 0, GL + 6.1, w=.5, fill='#333333')
    zs = eave(v, 48)
    v.box(-d.SKIN, 103.9, -.05, zs - .35, w=.5, fill='#f7f7f7') if zs - .35 > 104 else None
    L = lambda p, q, s, **k: v.lead(p, q, s, **k)
    L((30, d.deck_under(30) + 1), (54, 141), 'standing seam, bare Galvalume;\npeel-and-stick underlayment;\n19/32" plywood')
    L((44, d.deck_under(44) - 1.6), (54, 130), 'baffle, 1" of air under the plywood')
    L((44, 112), (54, 121.5), 'mineral wool batts, R-38 in two layers that cross:\n5-1/2" over 3-1/2" between the chords')
    L((2.4, 109.2), (54, 112.5), 'baffle and blocks at the plate hold the wool\nback from the soffit vent')
    L((38, d.CEILING + .3), (54, 103), '5/8" gypsum, sealed to the beam')
    L((5, 104.8), (54, 95), 'PT 2x8 plate, 5/8" bolts, sill sealer')
    L((5.5, 93), (54, 87), 'tie beam: two courses of bond beam block,\ngrouted solid, (2) #5 in each; over each window\na third one below them (S-501, detail 2)')
    L((6.8, 60), (54, 66), 'block 8x8x16, inside face bare, limewashed')
    L((T / 2 + .9, 48), (54, 55), '#5 in a grouted cell: S-301')
    L((3, 31.8), (54, 44), 'ladder wire every second joint')
    L((30, -.2), (54, 22), 'FF: polished slab 4", on a 10 mil retarder')
    L((34, -d.FF_GROUND), (54, -23), f"today's ground, about {fin(d.RAISE)} lower than the\nfinished ground at the wall (C-101)", c='#8a6d3b')
    L((14, -8), (54, 11), 'thickened edge 16" x 22", one pour')
    L((38, -5.5), (54, -11), 'compacted, termite-treated sand')
    L((-1.8, 70), (-14, 73), 'EIFS: finish, base coat,\nmesh', align='right')
    L((-.8, 58), (-14, 61), '1-1/2" EPS foam, R-5.7,\nglued, no anchors', align='right')
    L((-.12, 46), (-14, 48), 'liquid air and\nwater barrier', align='right')
    L((-1, GL + 5.9), (-14, 14), 'track with weeps, 6"\nabove the ground', align='right')
    v.dim((-9, GL), (-9, 0), 0, fin(-GL), d=(-6, 0))
    v.dim((0, -d.EDGE_D), (d.EDGE_W, -d.EDGE_D), -5, '16"', above=False)
    v.dim((24, -d.EDGE_D), (24, 0), 0, '22"', at=.3)
    v.dim((18, 0), (18, 88), 0, '11 courses  7\'-4"')
    v.dim((18, 88), (18, 104), 0, '2 courses 16"')
    v.dim((28, 0), (28, d.CEILING), 0)
    v.dim((-d.OH, 126), (0, 126), 0, '14"')
    L((-14, ground_top(-14) - 1.2), (-14, 27), 'stone, 3" deep, where\nthe roof\'s water falls:\nA-302, detail 3', align='right')
    v.done()
    sh.head(60, 60, 'EAVE WALL (W; E ALIKE)', '3/4" = 1\'-0"', no='1')
    # the N gable
    zc = d.vault(129)
    n = sh.view(800, 420, 16, 0, 120)
    course(n, 120, 1)
    course(n, 128, 1)
    n.box(0, 136, T, 149.2, w=.9, fill=CONC_F)
    for p in ((2.1, 138), (T - 2.1, 138), (2.1, 147), (T - 2.1, 147)):
        n.dot(p, 2.2, STEEL, STEEL)
    n.box(1.6, 137.5, T - 1.6, 147.6, c=STEEL, w=.7)
    eifs(n, 120, 149.2)
    n.line((-.12, 120), (-.12, 149.2), c=SEAL, w=1.1, dash=DASHDOT)
    n.box(.2, 149.2, 7.4, 150.7, w=.7, fill=WOOD_F)
    n.box(-d.OH + 1.5, 150.7, 31.2, 154.2, w=.7, fill=WOOD_F)
    n.box(-d.OH, 150, -d.OH + 1.5, 154.2, w=.7, fill=WOOD_F)
    n.box(31.2, zc + .7, 32.7, 154.2, w=.7, fill=WOOD_F)
    n.box(-d.OH - .5, 154.2, 34, 154.9, w=.6, fill=PLY_F)
    n.line((-d.OH - .8, 155.2), (34, 155.2), w=1.3)
    n.box(-d.OH + .2, 149.5, -d.SKIN, 149.9, w=.5, fill='#dcdcdc')
    n.line((-d.OH - .3, 155.2), (-d.OH - .3, 149.2), (-d.OH + 1.2, 149.2), w=1.4)
    n.box(T, zc, 34, zc + .62, w=.6, fill='#f4f4f4')
    insul(n, [(T, zc + .7), (31, zc + .7), (31, zc + 4.2), (T, zc + 4.2)])
    insul(n, [(T, zc + 4.2), (31, zc + 4.2), (31, zc + 9.7), (T, zc + 9.7)])
    n.line((T, zc + 4.2), (31, zc + 4.2), w=.5, c='#c0487a')
    n.lead((20, 152.6), (38, 162.6), '2x4 outlookers 24" apart,\nto the first truss')
    n.lead((32, 142.6), (38, 145.6), 'first truss')
    n.lead((4, 150), (38, 133), 'PT plate, bolts 24" apart')
    n.lead((5, 142.6), (38, 125), 'sloping beam, 12" at least,\nover stepped block')
    n.dim((-d.OH, 158.6), (0, 158.6), 0, '14"')
    n.text((22, zc - 4), 'vault', 8)
    n.done()
    sh.head(730, 60, 'TOP OF WALL N (GABLE)', '3/4" = 1\'-0"; drawn where the beam is 12\'-5" up', no='2')
    s = sh.view(800, 772, 16, 0, 104)
    course(s, 80, 1)
    bond(s, 88)
    eifs(s, 80, 104)
    s.line((-.12, 80), (-.12, 104), c=SEAL, w=1.1, dash=DASHDOT)
    s.box(0, 104, 7.25, 105.5, w=.7, fill=WOOD_F)
    s.box(.5, 105.5, 2, 129, w=.7, fill=WOOD_F)
    s.box(0, 105.5, .5, 129, w=.6, fill=PLY_F)
    s.box(-d.FOAM_T, 104.4, 0, 129, w=.5, fill=FOAM_F)
    s.box(-d.SKIN, 104.4, -d.FOAM_T, 129, w=.5, fill=EIFS_F)
    s.line((-.1, 105), (-.1, 129), c=SEAL, w=1.1, dash=DASHDOT)
    s.box(-d.OH + 1.5, 129, 23.2, 132.5, w=.7, fill=WOOD_F)
    s.box(-d.OH, 128.3, -d.OH + 1.5, 132.5, w=.7, fill=WOOD_F)
    s.box(23.2, 105.5, 24.7, 132.5, w=.7, fill=WOOD_F)
    s.box(-d.OH - .5, 132.5, 34, 133.2, w=.6, fill=PLY_F)
    s.line((-d.OH - .8, 133.5), (34, 133.5), w=1.3)
    s.box(-d.OH + .2, 127.8, -d.SKIN, 128.2, w=.5, fill='#dcdcdc')
    s.line((-d.OH - .3, 133.5), (-d.OH - .3, 127.5), (-d.OH + 1.2, 127.5), w=1.4)
    s.box(T, d.CEILING, 34, d.CEILING + d.GYP, w=.6, fill='#f4f4f4')
    insul(s, [(2, 105.6), (34, 105.6), (34, 109.1), (2, 109.1)])
    insul(s, [(2, 109.1), (34, 109.1), (34, 114.6), (2, 114.6)])
    s.line((2, 109.1), (34, 109.1), w=.5, c='#c0487a')
    s.line((2, 107), (23.5, 129), w=2.2, c=BROWN)
    s.lead((1.2, 124), (38, 129), 'gable truss: 2x4 studs\n16" apart, plywood')
    s.lead((15, 120.3), (38, 121), '2x4 braces, 4 ft apart\n(S-502, detail 3)')
    s.lead((-.9, 104.2), (38, 98), 'joint in the foam at the plate:\nbacker rod, sealant, flashing')
    s.lead((5, 96), (38, 90), 'tie beam of block')
    s.done()
    sh.head(730, 470, 'TOP OF WALL S (GABLE)', '3/4" = 1\'-0"; at 5 ft from the corner', no='3')
    sh.table(690, 895, 'HEAT', ['PART', 'LAYERS', 'R', 'LIMIT'], [
        ['Block walls', 'EPS 1-1/2" outside, bare block', '5.7 + block', 'R-4 outside'], ['Ceiling', 'Mineral wool batts, 3-1/2" and 5-1/2" across them', '15 + 23', 'R-38'],
        ['Edge at the eaves, 6" to 16" wide', 'The same batts, thinner under the baffle', '20 to 38', 'whole house, G-002'], ['S gable, wall P-MID over the ceiling', 'Mineral wool batts in the studs', '15; 23', 'R-13']], widths=[112, 158, 80, 90])
    sh.notes(60, 1050, 560, 90, [('THE VAULT', [f"Over the kitchen and living room the trusses' lower edge climbs 2-1/2 in 12 from the same plate: {fi(d.CEILING)} at the wall, {fi(d.vault(d.RIDGE_X))} at the ridge. The same two layers lie on it. Here they go in from below, before the gypsum, and are inspected before the ceiling closes."])])


# ================================================================ A-302
@sheet('A-302', 'EXTERIOR DETAILS', 'Counter window, porch, roof water', 'AS NOTED', index='Exterior details: window W1 with its counter, porch, roof water', notes=[
    ('COUNTER WINDOW W1', ['One slab of granite runs through the wall: the sill inside, a counter outside, both at 3\'-4" and level with each other to the eye. Outside it falls 1/8" per ft.',
                           'Food and drink pass through either half of the slider. The work table inside W1 stands 6" lower than the counter (A-404).']),
    ('GRANITE', [f'1-1/4" thick, one piece {fin(m.counter()[0], 8)} x {fin(m.counter()[1], 8)}, about {5 * round(m.counter()[2] / 5)} lb, honed top and edges, drip groove under the outside edge. It lies on a 1/8" bed of sealant on a sill course that ends lower than the others (S-301). Sealed twice, then every year by the owner.', 'Template after the opening is built. The other windows have sills of marble (A-601).']),
    ('PORCH', [f'Open on N and E; no rail: the slab is {fin(m.PORCH_Z[1] - GL, 8)} to {fin(m.PORCH_Z[0] - GL)} above the finished ground beside it, {fin(m.PORCH_Z[1] + d.FF_GROUND, 8)} to {fin(m.PORCH_Z[0] + d.FF_GROUND)} above today\'s. Its roof keeps the rain from W1, D1 and W2. At the foot of the step down, in line with D1: a level landing of pavers, 3\'-0" deep, by the owner (G-004).', 'PROVISION (G-003): between wall R and the W post, 12\'-6", the edge of the slab stays free: no box, pipe, light or rail.']),
    ('SEE', ['Window: A-601. Porch beam, post, ledger: S-502, detail 5. Slab: S-101. Lights: E-102.'])])
def a302(sh):
    # 1 the counter window
    o = m.OPEN['W1']
    v = sh.view(330, 345, 8, 0, 40)
    z0, z1 = 40, 80
    cut = lambda z: z if z < 54 else z - 16                           # the middle of the window is left out
    course(v, 24, 1)
    zc = m.sill_top('W1')
    v.box(0, 32, T, zc, w=.6, fill='#e2e2e2')
    v.box(1.3, 32, T - 1.3, zc, w=.3, fill=CONC_F)
    v.dot((T / 2, 36), 2.6, STEEL, STEEL)
    eifs(v, 24, 38.5)
    v.box(-20, 40 - d.GRANITE['t'], T + d.GRANITE['into'], 40, w=1, fill='#9aa0a6')
    v.line((-.12, 24), (-.12, zc + .05), (T, zc + .05), c=WET, w=1.4)
    v.box(-20 + .9, 38.55, -20 + 1.3, 38.9, w=.3, fill='#ffffff')
    v.poly([(-17, 38.6), (-2.05, 38.6), (-2.05, 26), (-3.2, 26), (-3.2, 37.2), (-17, 37.6)], w=.8, fill='#777777')
    v.line((-15, 37.6), (-3.2, 28), w=2.4, c='#777777')
    v.box(F0, 40.1, F1, 42.4, w=.8, fill='#ffffff')
    sash = (F0 + .35, F0 + 1.75)                                      # the two sashes, one behind the other
    for a in sash:
        v.box(a, 42.4, a + 1.05, 54, w=.6, fill='#ffffff')
        v.box(a + .375, 43.5, a + .675, 54, w=.4, fill='#cfe3f1')
    v.line((-3, 54), (T + 3, 54.9), w=.4)
    v.line((-3, 54.6), (T + 3, 55.5), w=.4)
    q = lambda z: z - 24
    v.box(F0, q(80) - 1.0, F1, q(80), w=.8, fill='#ffffff')
    v.box(0, q(80), T, q(88), w=.9, fill=CONC_F)
    v.dot((2, q(82)), 2.4, STEEL, STEEL)
    v.dot((T - 2, q(82)), 2.4, STEEL, STEEL)
    v.box(-d.FOAM_T, q(80), 0, q(88), w=.5, fill=FOAM_F)
    v.poly([(-d.SKIN, q(88)), (-d.FOAM_T, q(88)), (-d.FOAM_T, q(80)), (F0 - .1, q(80)), (F0 - .1, q(80) - .4), (-d.SKIN, q(80) - .4)], w=.5, fill=EIFS_F)
    v.line((-.12, q(88)), (-.12, q(80) + .05), (3, q(80) + .05), c=WET, w=1.2)
    v.dot((F0 - .1, 40.35), 2.4, SEAL, SEAL)
    v.dot((F1 + .25, 40.35), 2.4, SEAL, SEAL)
    v.dot((F0, q(80) - .6), 2.4, SEAL, SEAL)
    L = v.lead
    L((-12, 39.3), (-21.5, 44), 'granite counter\n1-1/4", falls out', align='right')
    L((-12, 36), (-21.5, 34), 'three steel brackets,\ngalvanized, 24" apart,\nthrough-bolted into\ngrouted cells', align='right')
    L((-19.1, 38.7), (-21.5, 28), 'drip groove', align='right')
    L((sash[1] + .5, 50), (13, 53), 'both sashes slide')
    L((FM, 40.1), (13, 47.2), f'frame bedded in sealant on the granite, its front\n{fin(F0)} in from the face of the block; screws at\nthe jambs and head only')
    L((T + .8, 39.3), (13, 41), 'granite 1" past the block inside')
    L((5.6, zc + .05), (13, 36.6), 'liquid flashing over the sill course,\nup the jambs 6", down the face')
    L((T / 2 + .2, 35.9), (13, 31.2), f"grouted sill course, (1) #5: under W1 it ends at\n{fi(zc, 8)}, {fin(o['sill'] - zc, 8)} lower than a full course")
    L((5, q(84)), (13, q(84)), 'poured lintel, 16" deep')
    L((-.8, q(85.5)), (-6, q(87.5)), 'EIFS returns to\nthe frame', align='right')
    v.dim((-20, 57), (-2, 57), 0, '18"')
    v.done()
    sh.head(60, 60, 'WINDOW W1 WITH ITS COUNTER', '1-1/2" = 1\'-0"; the middle of the window is left out', no='1')
    # 2 the porch
    P = d.PORCH
    p = sh.view(150, 1030, 24, 0, 0)
    u = lambda y: P['under'] - P['slope'] * y
    D = P['y1'] - P['y0']
    foot = d.BANK['porch']
    low = lambda y: GL if y <= D else max(-d.FF_GROUND, GL - d.RAISE * (y - D) / foot)
    p.poly([(-30, -30), (D + 20, -30), (D + 20, low(D + 20)), (D + foot, low(D + foot)), (D, GL), (-30, GL)], c=None, fill=SOIL_F)
    stone(p, D, D + foot, low)
    for a, b in ((-30, -16.5), (1, D - 12.5), (D, D + 20)):
        p.line((a, -d.FF_GROUND), (b, -d.FF_GROUND), c='#8a6d3b', w=.5, dash=FINE)
    p.poly([(-30, 0), (0, 0), (0, -22), (-16, -22), (-16, -4), (-30, -4)], w=.8, fill=CONC_F)
    top, edge, thick = (lambda y: m.PORCH_Z[0] - d.PORCH_SLAB['slope'] * y), m.PORCH_Z[1] - d.PORCH_SLAB['edge'][1], d.PORCH_SLAB['t']
    p.poly([(.5, top(0)), (D, top(D)), (D, edge), (D - 12, edge), (D - 12, top(D - 12) - thick), (.5, top(0) - thick)], w=.8, fill=CONC_F)
    p.line((0, GL), (0.4, GL), w=1)
    p.line((D, GL), (D + foot, low(D + foot)), (D + 20, low(D + 20)), w=1.2)
    p.box(-T, 0, 0, 80, w=.7, fill=BLOCK_F)
    p.box(-T, 80, 0, 96, w=.7, fill=CONC_F)
    p.box(-T, 112, 0, 128, w=.7, fill=BLOCK_F)
    for z in (96, 104):
        p.box(-T, z, 0, z + 8, w=.6, fill='#d9d9d9')
    for z in d.GROUTS[0]['bars']:
        p.dot((-T / 2, z), 2.0, STEEL, STEEL)
    p.box(0, GL + 6, 1.5, 99.9, w=.4, fill=FOAM_F)
    p.box(1.5, GL + 6, 2, 99.9, w=.4, fill=EIFS_F)
    p.box(0, 111, 1.5, 128, w=.4, fill=FOAM_F)
    p.box(1.5, 111, 2, 128, w=.4, fill=EIFS_F)
    p.box(0, u(0) - 1.7, 1.5, u(0) + 5.55, w=.7, fill=WOOD_F)
    for z in d.LEDGER_BOLTS['z']:
        p.line((-4.6, z), (2.4, z), w=1.4, c='#444444')
    p.poly([(1.5, u(1.5)), (D - 1.5, u(D - 1.5)), (D - 1.5, u(D - 1.5) + 5.6), (1.5, u(1.5) + 5.6)], w=.7, fill=WOOD_F)
    p.poly([(1.5, u(1.5) + 5.6), (D - .5, u(D - .5) + 5.6), (D - .5, u(D - .5) + 6.3), (1.5, u(1.5) + 6.3)], w=.5, fill=PLY_F)
    p.line((1.5, u(1.5) + 7), (D + .2, u(D + .2) + 7), w=1.3)
    p.line((2.2, 112.5), (2.2, u(2.2) + 7.4), (8, u(8) + 7.4), c=WET, w=1.4)
    p.box(D - 1.5, u(D - 1.5) - .3, D, u(D - 1.5) + 5.8, w=.6, fill=WOOD_F)
    by = P['posts'][0][1] - d.L
    p.box(by - 1.5, u(by) - 9.25, by + 1.5, u(by), w=.8, fill=WOOD_F)
    p.box(by - 2.75, top(by) + 2.2, by + 2.75, u(by) - 9.25, w=.8, fill=WOOD_F)
    p.box(by - 3.2, top(by) + .2, by + 3.2, top(by) + 2.2, w=.6, fill='#777777')
    p.line((2, u(2) - .5), (by - 1.5, u(by - 1.5) - .5), w=1.6, c='#999999')
    p.line((D - .5, u(D) + 6.2), (D + .5, u(D) + 6.1), (D + .5, u(D) + 4.6), (D + .9, u(D) + 4.2), w=1.1)
    p.line((D + 1.2, u(D) + 3.6), (D + 1.2, low(D + 1.2) + .4), c=BLUE, w=1.0, dash=DOT)
    p.lead((-4, 88), (-14, 100), 'lintel', align='right')
    p.lead((.8, 104), (D + 16, 128), 'ledger 2x8 PT, bolted into two grouted courses')
    p.lead((2.2, 111.8), (D + 16, 119), 'flashing behind the EIFS (A-303, detail 8)')
    p.lead((25, u(25) + 3), (D + 16, 110), '2x6 rafters 24" apart, plywood, underlayment, metal')
    p.lead((20, u(20) - .5), (D + 16, 101), 'fiber cement soffit, closed, painted')
    p.lead((by, u(by) - 5), (D + 16, 92), '(2) 2x10 PT beam, metal wrapped')
    p.lead((D + .2, u(D) + 2), (D + 16, 83), 'straight 2x6 behind the metal (G-003)')
    p.lead((D + 1.2, 72), (D + 16, 72), 'roof water, onto stone: detail 3', c=BLUE)
    p.lead((by + 2, 50), (D + 16, 60), '6x6 PT posts, two, painted')
    p.lead((by + 2, top(by) + 1.1), (D + 16, 20), 'post base, 1" standoff')
    p.lead((30, top(30) - 2), (D + 16, 6), 'porch slab: float swirls, stained')
    p.lead((.25, -6), (D + 16, -6), '1/2" rubber strip, sealed: not tied to the house')
    p.lead((D + 9, low(D + 9) - 1.2), (D + 22, -15), f'the bank, {fin(foot)} wide, of stone')
    p.lead((D + 18, -d.FF_GROUND), (D + 22, -26), "today's ground, about", c='#8a6d3b')
    p.dim((0, 40), (D, 40), 0, fi(D))
    p.dim((25, top(25)), (25, u(25)), 0, f"{fi(u(D) - top(D), 1)} to {fi(u(0) - top(0))}", at=.62)
    p.done()
    sh.head(60, 560, 'THE PORCH, LOOKING W', '1/2" = 1\'-0"', no='2')
    # 3 the roof's water at the eave: the middle of the wall is left out, so the two halves stand in two views
    U_ = d.deck_under
    up, lo = sh.view(890, 226, 16, 0, 92), sh.view(890, 290, 16, 0, 0)
    x0, tip = -44.0, U_(-d.OH - .8) - 1.2
    lo.poly([(x0, -26), (x0, ground_top(x0))] + [(x, ground_top(x)) for x in (-d.SKIN - m.BANK_W, -26.0, -d.SKIN, 0.0)] + [(0, -26)], c=None, fill=SOIL_F)
    stone(lo, m.STONE['W'][0], 0.0, ground_top)
    lo.line([(x, ground_top(x)) for x in (x0, -d.SKIN - m.BANK_W, -26.0, -d.SKIN, 0.0)], w=1.2)
    lo.line((-d.SKIN - m.BANK_W, -d.FF_GROUND), (0, -d.FF_GROUND), c='#8a6d3b', w=.6, dash=FINE)
    lo.poly([(0, 0), (20, 0), (20, -d.SLAB_T), (d.EDGE_W, -d.SLAB_T), (d.EDGE_W, -d.EDGE_D), (0, -d.EDGE_D)], w=.9, fill=CONC_F)
    course(lo, 0, 1)
    lo.box(-d.FOAM_T, GL + 6, 0, 9, w=.4, fill=FOAM_F)
    lo.box(-d.SKIN, GL + 6, -d.FOAM_T, 9, w=.4, fill=EIFS_F)
    bond(up, 92 - 4, 2)
    up.box(-d.FOAM_T, 90, 0, 104, w=.4, fill=FOAM_F)
    up.box(-d.SKIN, 90, -d.FOAM_T, 104, w=.4, fill=EIFS_F)
    zs = eave(up, 20)
    up.box(-d.SKIN, 103.9, -.05, zs - .35, w=.5, fill='#f7f7f7')
    for v_, z in ((up, 88.0), (lo, 10.0)):                            # the break
        v_.box(-4, z - 1.2 if v_ is lo else z - 1, 21, z + 1.2 if v_ is lo else z + 4.9, c=None, fill='#ffffff')
        v_.line((-5, z), (T / 2 - 1, z), (T / 2, z + 1.5), (T / 2 + 1, z - 1.5), (T / 2 + 2, z), (T + 5, z), w=.5)
    up.line((-d.DRIP, tip - .6), (-d.DRIP, 82), c=BLUE, w=1.3, dash=DOT)
    lo.line((-d.DRIP, 17), (-d.DRIP, ground_top(-d.DRIP) + .4), c=BLUE, w=1.3, dash=DOT)
    lo.arrow((-d.DRIP, 0), (-d.DRIP, ground_top(-d.DRIP) + .3), c=BLUE, w=.9, head=6)
    lo.dim((-d.SKIN, 5), (-d.DRIP, 5), 0, f'{d.DRIP - d.SKIN:.0f}"')
    lo.dim((-d.SKIN - d.BANK['flat'], -20), (0, -20), 0, fin(d.SKIN + d.BANK['flat']), above=False)
    R = 24.5
    up.lead((-d.DRIP + .2, tip + .4), (-22, 113), 'drip edge, 1/2"\noff the fascia', align='right')
    up.lead((-d.OH + .7, U_(-d.OH) - 2.6), (-22, 103), 'solid, straight 2x6\n(G-003)', align='right')
    up.lead((-8, zs - .3), (R, 99.5), 'vent strip in the\nsoffit (A-301)')
    lo.lead((-d.DRIP, 9), (-22, 12), 'the roof\'s water', c=BLUE, align='right')
    lo.lead((-8, ground_top(-8) - 1.4), (R, 7), f'washed stone, {fin(d.STONE["t"])} deep,\n{d.STONE["size"]}, no fines')
    lo.lead((-5, ground_top(-5) - d.STONE['t'] - .1), (R, -7), 'filter fabric under it\nand up both sides')
    lo.lead((-.1, -6), (R, -16), 'the slab\'s edge stays in\nsight over the stone')
    lo.lead((-33, ground_top(-33)), (-36, -3.5), 'sod', align='right')
    lo.text((-34, -23), "today's ground", 8, '#8a6d3b')
    up.done()
    lo.done()
    sh.head(700, 60, 'ROOF WATER AT WALLS W AND E', '3/4" = 1\'-0"; the middle of the wall is left out', no='3')
    sh.notes(700, 462, 420, 660, [
        ('ROOF WATER', [f'No pipe carries it. It falls free {d.DRIP - d.SKIN:.0f}" outside the finish from the two eaves, and just past the slab from the porch\'s N edge, onto washed stone; there it soaks in or runs off over the grass.',
                        f'STONE in the top of the finished fill, {fin(d.STONE["t"])} deep: the whole {fin(d.BANK["flat"])} strip beside walls W and E, as long as the eaves, and the {fin(d.BANK["porch"])} bank along the porch, but not at the landing. About {5 * round(m.STONE_SF / 5)} SF, {m.STONE_SF * d.STONE["t"] / 12 / 27:.1f} cubic yards. Its top is the finished ground of C-101, falls with it, and touches no finish.',
                        'LAST OF ALL: the fill, then the termite treatment beside the slab, then fabric and stone. Nothing is dug for it in today\'s ground.']),
        ('EVERYTHING FASTENED TO AN OUTSIDE WALL', ['Hose bibbs, lights, hoods, disconnects, line covers: never into the foam. Either a stainless rod through a plastic sleeve in the foam into an anchor in a block web, sealed at the finish, or a mounting block glued in with the foam. The liquid barrier is sealed round every anchor before the foam goes on.']),
        ('OUTDOOR UNITS', ['On plastic pads on the compacted ground, 8" clear of the finish, the stone laid round them; tied down with straps to screw anchors for the design wind (M-102).']),
        ('PORCH SLAB', [f'A {d.PORCH_FINISH["float"]}. It starts {fin(-m.PORCH_Z[0])} below the finished floor and falls 1/4" per ft to the N: the step at D1 is {fin(-m.PORCH_Z[0])} down. The door opens out over it: Florida\'s R311.3.1 allows up to 7-3/4" there; the City confirms.',
                        f'After the concrete cures (typically {d.PORCH_FINISH["cure"]} days) and is clean and dry: FIRST THE STAIN, {d.PORCH_FINISH["stain"]}; once it is dry, a {d.PORCH_FINISH["repellent"]}, or equivalent. Never the repellent first: no stain goes in after it. No curing compound: wet cure.',
                        'Both when the porch is painted and the wall finished, by the makers\' data sheets, no rain for a day before and two days after. Sample first (G-003).'])])


# ================================================================ A-303 flashing
def _cap(sh, i, no, title, text):
    """Cell i of a 4 x 2 grid: title over it, words under the drawing; returns the place of the drawing's middle."""
    x, y = 30 + (i % 4) * 280, 34 + (i // 4) * 560
    sh.head(x, y + 10, title, no=no)
    sh.notes(x, y + 330, 258, 215, [(None, [t]) for t in text])
    return x + 125, y + 185


@sheet('A-303', 'FLASHING', 'Windows, door, pipes, roof edges', '1-1/2" = 1\'-0"', index='Flashing: windows, doors, pipes, roof edges', notes=[
    ('COLORS', ['Blue: flashing and water barriers. Red dots: sealant on backer rod. Orange-red dashes: the liquid air and water barrier on the block.']),
    ('PRODUCTS', ['Liquid flashing, liquid barrier, sealants, tape: one maker, compatible with the EIFS, confirmed in writing before ordering (G-003). Sealant: silicone, class 50, where it shows and lasts.']),
    ('WATER TEST', ['The first window and the entry door: hose test before the others go in (G-003). Nobody covers a joint before the test.']),
    ('ORDER OF WORK', ['1. Liquid barrier on the block, into the openings.', '2. Sill pan, back dam.', '3. Window or door, fastened, sealed inside.', '4. Foam, base coat, mesh to the frame, finish.', '5. Outside sealant.']),
    ('SEE', ['Openings and how each unit is fastened: A-601. W1 on its granite: A-302. The porch ledger: S-502, detail 5.'])])
def a303(sh):
    f = (1 + d.PITCH ** 2) ** .5
    Ltxt = lambda v, p, q, s, **k: v.lead(p, q, s, **k)
    # 1 sill
    x, y = _cap(sh, 0, '1', 'WINDOW SILL', ['The sill course is grouted flush, sloped 1/4" out, coated with liquid flashing 6" up the jambs and down the face.', 'A back dam 3/4" high keeps water from the room. The frame stands on shims; its weeps stay open: never seal under the outside edge.', 'EIFS sill slopes out 2 in 12 with a drip. Inside: honed marble, 3/4", in mortar over the dam, 1" past the block, 1/8" short of each side, sealant at the frame. In the shower (WM): sloped in 1/4", over the membrane, a drip groove below.'])
    v = sh.view(x + 10, y + 50, 8, 0, 0)
    course(v, -8, 1, grout=True)
    course(v, -12, 0)
    v.poly([(0, -.1), (T, -.1), (T, .2)], w=.4, fill=CONC_F)
    v.line((-.15, -8), (-.15, 0), (T - 1.2, .3), (T - 1.2, 1.1), (T, 1.1), c=WET, w=1.8)
    v.box(T - 1.1, .3, T, 1.1, w=.5, fill=WOOD_F)
    v.box(F0, .7, F1, 3.4, w=.9, fill='#ffffff')
    v.box(FM - .8, 3.4, FM + .8, 12, w=.7, fill='#e3eef6')
    v.poly([(-1.5, -8), (0, -8), (0, -.3), (1.0, .4), (-1.5, .1)], w=.5, fill=FOAM_F)
    v.poly([(-2, -8), (-1.5, -8), (-1.5, .1), (1.0, .5), (1.0, .9), (-2.6, .2), (-2.6, -.4), (-2, -.4)], w=.5, fill=EIFS_F)
    a = F1 + .15
    v.poly([(a, .25), (T - 1.1, .35), (T - 1.1, 1.1), (T, 1.1), (T, 1.3), (a, 1.3)], w=.4, fill='#d8d4cc')
    v.box(a, 1.3, T + d.SILLS['into'], 1.3 + d.SILLS['t'], w=.8, fill='#eceef0')
    v.dot((F1 + .1, 1.4 + d.SILLS['t']), 2.6, SEAL, SEAL)
    v.text((-5.5, 8), 'OUT', 8, bold=True)
    v.text((10, 8), 'IN', 8, bold=True)
    v.done()
    # 2 head
    x, y = _cap(sh, 1, '2', 'WINDOW HEAD', ['The tie beam is the head, a third course of U-block under it. The liquid barrier turns into the opening and laps over the frame\'s fin or edge.', 'A drip in the finish, 1/2" deep, over the whole width. Sealant between frame and EIFS, with two 1-1/2" gaps as weeps.', 'Inside: sealant all round, the air barrier\'s line; then a thin smooth mortar coat and limewash, no gypsum.'])
    v = sh.view(x + 10, y - 40, 8, 0, 0)
    v.box(0, 0, T, 7.625, w=.9, fill='#e2e2e2')
    v.box(0, 7.625, T, 8, w=.25, fill='#bdbdbd')
    v.box(0, 8, T, 12, w=.9, fill='#e2e2e2')
    v.box(1.3, 1.5, T - 1.3, 12, w=.5, fill=CONC_F)
    v.dot((2.5, 3.2), 2.4, STEEL, STEEL)
    v.dot((T - 2.5, 3.2), 2.4, STEEL, STEEL)
    v.line((-.15, 12), (-.15, -.1), (F1 + .2, -.1), c=WET, w=1.8)
    v.box(-1.5, .2, 0, 12, w=.5, fill=FOAM_F)
    v.poly([(-2, 12), (-1.5, 12), (-1.5, .2), (1.0, .2), (1.0, -.3), (-1.4, -.3), (-1.4, -.8), (-2, -.8)], w=.5, fill=EIFS_F)
    v.box(F0, -3.2, F1, -.4, w=.9, fill='#ffffff')
    v.box(FM - .8, -12, FM + .8, -3.2, w=.7, fill='#e3eef6')
    v.dot((F0 - .2, -.9), 2.4, SEAL, SEAL)
    v.dot((F1 + .4, -.6), 2.6, SEAL, SEAL)
    v.done()
    # 3 jamb, in plan
    x, y = _cap(sh, 2, '3', 'WINDOW JAMB, IN PLAN', ['Units are fastened straight to the grouted jamb: screw anchors through the frame, by the maker\'s approval. No wood bucks.', f'Every frame stands {fin(F0)} in from the block\'s outside face: nearer to it, the screws would be too close to the edge of the block.', 'The opening in the block is 3/8" wider than its nominal size (A-601).', 'EIFS returns to the frame; the mesh is wrapped behind the foam\'s edge.'])
    v = sh.view(x + 10, y + 30, 8, 0, 0)
    v.box(-14, -T, 0, 0, w=.7, fill='#e2e2e2')
    v.box(-6.6, -T + 1.3, -1.3, -1.3, w=.4, fill=CONC_F)
    v.box(-13.2, -T + 1.3, -7.9, -1.3, w=.4, fill='#ffffff')
    v.dot((-4, -T / 2), 3, STEEL, STEEL)
    v.line((-14, .15), (.1, .15), (.1, -F1 - .2), c=WET, w=1.8)
    v.box(-14, .2, 0, 1.7, w=.5, fill=FOAM_F)
    v.poly([(-14, 1.7), (.6, 1.7), (.6, -1.0), (1.1, -1.0), (1.1, 2.2), (-14, 2.2)], w=.5, fill=EIFS_F)
    v.box(.5, -F1, 3.3, -F0, w=.9, fill='#ffffff')
    v.box(3.3, -FM - .8, 12, -FM + .8, w=.7, fill='#e3eef6')
    v.line((2.6, -FM), (-3.0, -FM), w=1.6, c='#444444')
    v.dot((.9, -F0 + .3), 2.4, SEAL, SEAL)
    v.dot((.4, -F1 - .4), 2.6, SEAL, SEAL)
    v.line((1.4, 0), (6.6, 0), c=GREEN, w=.3)
    v.line((3.6, -F0), (6.6, -F0), c=GREEN, w=.3)
    v.dim((5.8, -F0), (5.8, 0), 0, '')
    v.text((7.0, -F0 / 2), fin(F0), 8, GREEN, True, align='left')
    v.text((6, 5), 'OUT', 8, bold=True)
    v.text((6, -9), 'IN', 8, bold=True)
    v.done()
    # 4 door sill
    x, y = _cap(sh, 3, '4', 'ENTRY DOOR SILL', ['The slab\'s edge at the door: a seat 1-1/4" deep and 7" wide, sloped out, coated with liquid flashing up the back and 6" up both jambs. A metal pan with end dams on it.', 'The threshold stands on sealant on the inside line only. The door opens OUT: its stop and weatherstrip are inside the leaf, so wind presses it shut. Threshold 1/2" at most over the floor.', 'The porch slab starts 4" lower, behind a 1/2" rubber strip.'])
    v = sh.view(x, y + 20, 8, 0, 0)
    v.poly([(0, -1.5), (7, -1.2), (7, 0), (15, 0), (15, -4), (9, -9), (0, -9)], w=.8, fill=CONC_F)
    v.line((-.15, -5), (-.15, -1.35), (6.9, -1.05), (6.9, -.05), c=WET, w=1.8)
    v.box(.4, -1.0, 6.4, .4, w=.8, fill='#b9c2c9')
    v.box(.9, .75, 2.65, 12, w=.8, fill='#ccd6e4')
    v.box(2.65, .4, 3.6, .95, w=.6, fill='#b9c2c9')
    v.dot((6.2, -1.0), 2.6, SEAL, SEAL)
    v.poly([(-12, -5.3), (-.6, -5), (-.6, -9), (-12, -9)], w=.8, fill=CONC_F)
    v.box(-.55, -9, -.05, -5, w=.4, fill='#444444')
    v.dot((-.3, -5.1), 2.4, SEAL, SEAL)
    v.text((-6, 7), 'PORCH', 8, bold=True)
    v.text((10.5, 7), 'IN', 8, bold=True)
    v.done()
    # 5 pipe
    x, y = _cap(sh, 4, '5', 'PIPE THROUGH THE WALL', ['A plastic sleeve set as the block is laid, in an open cell, sloped 1/4" per ft out.', 'The liquid barrier runs onto the sleeve. Foam and sealant close the ring between pipe and sleeve at both faces.', 'Hoods and plates: butyl tape behind, sealant on three sides, open below.', 'Holes: S-301, S-302.'])
    v = sh.view(x + 10, y + 30, 8, 0, 0)
    course(v, -8, 1)
    course(v, 8, 1)
    v.box(0, 0, T, 8, w=.5, fill='#f3f3f3')
    v.box(-2, 2.0, T, 5.6, w=.8, fill='#ffffff')
    v.box(-4, 2.6, T + 6, 5.0, w=.9, fill='#dfe6ea')
    for a, b in ((-8, 1.9), (5.7, 16)):
        v.box(-1.5, a, 0, b, w=.4, fill=FOAM_F)
        v.box(-2, a, -1.5, b, w=.4, fill=EIFS_F)
    v.line((-.15, -8), (-.15, 1.9), (-1.2, 1.9), c=SEAL, w=1.3, dash=DASHDOT)
    v.line((-.15, 16), (-.15, 5.7), (-1.2, 5.7), c=SEAL, w=1.3, dash=DASHDOT)
    v.box(-4, .2, -2, 7.4, w=.8, fill='#c9d1d6')
    for p in ((-2, 2.2), (-2, 5.4), (T, 2.2), (T, 5.4)):
        v.dot(p, 2.4, SEAL, SEAL)
    v.done()
    # 6 eave edge
    x, y = _cap(sh, 5, '6', 'EAVE EDGE', ['Self-adhering underlayment over the whole deck, lapped OVER the drip edge at the eave.', 'The drip edge ends 1/2" and more below the plywood and stands 1/2" off the fascia: the water falls clear. The panels are hemmed round it.', 'Fascia of the same metal, its top under the drip edge, its bottom turned under the soffit. Behind it a solid, straight 2x6 (G-003).'])
    v = sh.view(x + 10, y + 10, 4, -d.OH, d.deck_under(-d.OH))
    a, b = -d.OH - .6, -d.OH + 6
    u = d.deck_under
    chord(v, -d.OH + 1.5, b, u)
    v.poly([(a, u(a)), (b, u(b)), (b, u(b) + d.DECK * f), (a, u(a) + d.DECK * f)], w=.7, fill=PLY_F)
    v.line((b - 1, u(b - 1) + .72 * f), (a + .2, u(a + .2) + .72 * f), c=WET, w=1.8)
    v.line((a + 3, u(a + 3) + .62 * f), (a - .3, u(a - .3) + .62 * f), (a - .3, u(a) - 1.2), (a - .55, u(a) - 1.5), w=1.6)
    v.line((b, u(b) + 1.0 * f), (a - .6, u(a - .6) + 1.0 * f), (a - .6, u(a) - .1), (a - .25, u(a) - .1), w=1.8)
    v.box(-d.OH, u(-d.OH) - 4.4, -d.OH + 1.5, u(-d.OH) - .05, w=.7, fill=WOOD_F)
    v.line((-d.OH - .15, u(-d.OH) - .2), (-d.OH - .15, u(-d.OH) - 4.9), (-d.OH + 1.3, u(-d.OH) - 4.9), w=1.6)
    v.done()
    # 7 ridge
    x, y = _cap(sh, 6, '7', 'RIDGE VENT', ['The plywood stops 1" short of the ridge on both sides. Panels stop there too, their ends turned up 1".', 'Vent material with a baffle, tested for wind-driven rain (TAS 100A), under a ridge cap of the roof\'s metal, riveted to Z closures between the seams.', 'It ends 12" short of both gables, over solid closure.'])
    v = sh.view(x + 5, y + 20, 4, d.RIDGE_X, u(d.RIDGE_X))
    for s in (1, -1):
        X = lambda q: d.RIDGE_X - s * q
        zu = lambda q: d.deck_under(d.RIDGE_X) - q * d.PITCH
        v.poly([(X(0), zu(0)), (X(6), zu(6)), (X(6), zu(6) - 3.5 * f), (X(0), zu(0) - 3.5 * f)], w=.6, fill=WOOD_F)
        v.poly([(X(1), zu(1)), (X(6.4), zu(6.4)), (X(6.4), zu(6.4) + .62), (X(1), zu(1) + .62)], w=.6, fill=PLY_F)
        v.line((X(1), zu(1) + .75), (X(6.4), zu(6.4) + .75), c=WET, w=1.4)
        v.line((X(1.1), zu(1.1) + 1.9), (X(1.1), zu(1.1) + 1.0), (X(6.4), zu(6.4) + 1.0), w=1.6)
        v.poly([(X(2.2), zu(2.2) + 1.1), (X(4.4), zu(4.4) + 1.1), (X(4.4), zu(4.4) + 2.4), (X(2.2), zu(2.2) + 2.4)], w=.6, fill='#c8d8c8')
        v.line((X(0), zu(0) + 2.6), (X(4.9), zu(4.9) + 2.6), (X(4.9), zu(4.9) + 1.7), w=1.8)
        v.arrow((X(1.6), zu(1.6) - .5), (X(5.6), zu(5.6) + 1.9), c=TEAL, w=.9, head=5)
    v.done()
    # 8 porch roof at the wall, under the round window; rake alike
    x, y = _cap(sh, 7, '8', 'PORCH ROOF UNDER RW1', ['The roof meets the wall 5" under the round window\'s sill. Underlayment 5" up the wall, metal flashing over the panels\' turned-up ends; the window\'s liquid sill flashing laps down OVER both.', 'EIFS stops 2" above the roof, on a track with weeps, sealant behind it left open below.', 'RAKES: edge metal over the underlayment, the seam locked to it; fascia as at the eave.'])
    v = sh.view(x - 40, y + 50, 8, 0, 0)
    s = d.PORCH['slope']
    z = lambda q: -s * q
    r = m.OPEN['RW1']['sill'] - d.PORCH['under'] - 5.55
    top = d.PORCH['under'] + 5.55                                     # z 0 here: the ledger's top
    for a, b in ((-9.6, 104 - top), (104 - top, r - 2)):              # two grouted courses
        v.box(-T, a, 0, b, w=.6, fill='#d9d9d9')
    for q in d.GROUTS[0]['bars']:
        v.dot((-T / 2, q - top), 2.4, STEEL, STEEL)
    v.box(-T, r - 2, 0, r, w=.7, fill=CONC_F)
    v.box(-F1, r + .3, -F0, r + 2.2, w=.9, fill='#ffffff')
    v.box(-FM - .6, r + 2.2, -FM + .6, 17, w=.7, fill='#e3eef6')
    v.box(0, -7.25, 1.5, 0, w=.7, fill=WOOD_F)
    for q in d.LEDGER_BOLTS['z']:
        v.line((-4.6, q - top), (2.3, q - top), w=1.8, c='#444444')
    v.poly([(1.5, z(1.5)), (17, z(17)), (17, z(17) - 5.5), (1.5, z(1.5) - 5.5)], w=.7, fill=WOOD_F)
    v.poly([(.2, z(.2) + .65), (17.4, z(17.4) + .65), (17.4, z(17.4)), (.2, z(.2))], w=.5, fill=PLY_F)
    v.line((17.4, z(17.4) + .9), (.3, .9), (.3, 5.0), c=WET, w=1.6)
    v.line((17.4, z(17.4) + 1.15), (1.2, 1.1), (1.2, 2.2), w=1.6)
    v.line((6, 1.0), (1.5, 1.6), (.55, 1.9), (.55, 5.0), w=1.8, c='#333333')
    v.line((-T + 1.2, r + .15), (.1, r + .15), (.85, r - .3), (.85, 3.6), c=WET, w=1.8)
    v.box(.9, 3.4, 2.0, r + .2, w=.4, fill=FOAM_F)
    v.poly([(2.0, 3.4), (2.5, 3.4), (2.5, r + .4), (-F0 + .1, r + 1.0), (-F0 + .1, r + .5), (2.0, r + .1)], w=.4, fill=EIFS_F)
    v.dot((-F0 + .1, r + 1.05), 2.4, SEAL, SEAL)
    v.text((-8, 16), 'RW1', 8, BLUE, True)
    v.text((9, 5), '1 in 12', 8)
    v.done()
    sh.pen.text((DRAW.x0 + 590, DRAW.y0 + 1130), 'Details 6 and 7: 3" = 1\'-0"', 8)
