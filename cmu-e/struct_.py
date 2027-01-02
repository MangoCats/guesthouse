"""S-001 to S-502: a first pass at the structure, for the engineer of record (EOR) to confirm, change or replace."""
import math

import design as d
import model as m
import plan
import services as sv
from book import sheet
from details import GL, T, beam, bond, chord, course, eifs, insul, slab
from sheet import *                                                   # noqa: F401,F403

Q4 = '1/4" = 1\'-0"'
SPAN = d.W
TRIB = (d.W / 2 + d.OH) * d.TRUSS_OC / 144                            # SF of roof on one end of a truss
PROV = 4                                                              # psf on the whole roof, a provision (G-003)
GRAV = TRIB * (40 + PROV)                                             # 20 live, 10 + 10 dead, the provision
QU = [0.00256 * k * 0.85 * v * v for k, v in ((0.57, 130), (0.85, 140))]     # psf, Vult, at 15 ft: exposure B, C
UP = [TRIB * (0.6 * 0.85 * q - 0.6 * 10) for q in QU]                 # lb at each end of an inner truss, allowable stress, coefficient 0.85 net
WALL_LB = 57 * d.BLOCK_H / 12 + 80 * d.BEAM_H / 12                    # lb per ft: open block, grouted beam
BEAR = (WALL_LB + GRAV / 2 + 150 * d.EDGE_W * d.EDGE_D / 144) / (d.EDGE_W / 12)


# ================================================================ S-001
@sheet('S-001', 'STRUCTURAL NOTES', 'Assumptions, bar schedule, open questions', index='Structural notes: assumptions, bar schedule, questions for the EOR', notes=[
    ('NOT ENGINEERED YET', ['No engineer has designed this structure. S-001 to S-502 are starting guesses, drawn so that the engineer of record (EOR) and the trades see what has to fit where. The EOR confirms, changes or replaces everything on them.']),
    ('HOW THE BARS WERE PLACED', ['A bar at every corner and window jamb, then 48" apart at most, never in a cell that a hole needs. Sizes are ordinary ones for one-story block.']),
    ('HOLES THAT NO SHEET SHOWS', ['Free to drill: an open cell (white on S-301, S-302), up to 3" across.', 'Never: tie beam, the course under it at a window, sloping beam, lintel, sill courses, grouted cells, poured piers, slab edge, trusses. Anything else: ask the EOR first.']),
    ('STARTING VALUES FROM', ['FBC-R R606, R802; TMS 402 and CMHA TEK 05-11, 12-04D (block); ACI 318 (laps, cover); TPI 1 and BCSI (trusses).'])])
def s001(sh):
    _, h = sh.table(24, 24, 'DESIGN VALUES', ['ITEM', 'USED HERE', 'SET BY THE EOR'], [
        ['Code', 'FBC-Residential 9th Ed. (2026), ASCE 7-22', ''], ['Risk category', 'II', ''], ['Wind speed, Vult', 'open; 130 to 140 mph looked at', ''], ['Exposure', 'open; B and C looked at', ''],
        ['Enclosure', 'enclosed, impact-rated openings', ''], ['Roof live load', '20 psf', ''], ['Dead load', f'10 + {PROV} (G-003) psf top chord, 10 psf bottom', ''], ['Block wall', '57 psf; grouted solid 80 psf', ''],
        ['Soil bearing', f'1,500 psf presumptive; about {round(BEAR, -1):,.0f} used', ''], ['Flood zone, BFE', 'Zone X by the FEMA map: none', ''],
        ['Truss reaction', f'{round(GRAV, -1):,.0f} lb down at each end', ''], ['Uplift, inner truss', f'{round(UP[0], -1):.0f} to {round(UP[1], -1):.0f} lb each end; end zones about double', ''],
        ['C&C pressures', 'open; by zone, and by opening: DP column, A-601', '']], widths=[108, 330, 112])
    y = 24 + h + 18
    _, h = sh.table(24, y, 'MATERIALS', ['ITEM', 'STARTING GUESS', 'EOR'], [
        ['Concrete', "f'c 3,000 psi; 3/8\" stone in the piers, lintel, sloping beams", ''], ['Block', "ASTM C90, 8x8x16, f'm 2,000 psi", ''], ['Mortar', 'ASTM C270, Type S', ''],
        ['Grout', 'ASTM C476, coarse, 8" to 11" slump', ''], ['Bars', 'ASTM A615, Grade 60', ''], ['Ladder wire', '9 gauge, galvanized, ASTM A951', ''], ['Welded wire', '6x6-W2.9xW2.9, flat sheets, ASTM A1064', ''],
        ['Anchor bolts', '5/8", ASTM F1554 Gr. 36, galvanized', ''], ['Trusses', 'Southern Pine; by the truss maker\'s engineer', ''], ['Framing', 'Southern Pine No. 2; treated on concrete', ''], ['Straps, ties', 'galvanized or stainless; near salt water by R332', '']], widths=[108, 352, 90])
    y += h + 18
    _, h = sh.table(24, y, 'BARS AND ANCHORS', ['WHERE', 'STARTING GUESS', 'DRAWN ON'], [
        ['Slab, 4"', '6x6-W2.9xW2.9 on chairs, upper half', 'S-102'], ['Slab edge, all round', '(2) #5 top, (2) bottom; 36" corner bars', 'S-501/1, 6'],
        ['Slab to edge', '#4 L @ 24", 3\'-0" into the slab, upper half', 'S-501/1'], ['Inside corner K4', '(2) #4 x 4\'-0" across it', 'S-102'],
        ['Walls', '(1) #5 per grouted cell', 'S-301, S-302'], ['Dowels', '#5, hooked, 30" up into the cell', 'S-102, S-501'], ['Piers beside D1, two', '(4) #5, #3 ties @ 8"', 'S-501/3, 7'],
        ['Under each end of the lintel', '(1) #5 in each of two grouted cells', 'S-501/3'], ['Lintel over W1, D1, W2', '(2) #5 bottom, (2) #5 top, #3 ties @ 8"', 'S-501/3'], ['Behind the porch ledger', '(1) #5 in each of two grouted courses', 'S-502/5'], ['Window sills', '(1) #5 in the course, 16" past the jambs', 'S-301, S-302'],
        ['Tie beam W, E, S: of block', 'two courses of bond beam block, (2) #5 in each, grouted solid', 'S-502/1'], ['Its third course, over a window', 'U-block, (2) #5, #3 stirrups @ 8"', 'S-501/2'], ['Sloping beam N, B; beam R: poured', '(4) #5, #3 ties @ 24"', 'S-502/2'], ['Plates', '5/8" bolts @ 24", 7" in', 'S-502/1, 2'], ['Trusses', 'one steel tie at each end, both faces of the plate', 'S-502/1']], widths=[176, 276, 98])
    x = 590
    y = sh.notes(x, 24, 540, 660, [
        ('QUESTIONS FOR THE EOR', [
            '1. Wind speed (Vult, FBC Fig. R301.2.1) and exposure? From 130 mph, B to 140 mph, C every wind load grows by about 70%.',
            '2. The wall stands on the outer half of the slab edge. Is 16" with the #4 L-bars enough, or 24"?',
            '3. KO1: the 3" drain crosses the slab edge between its bars (S-501, detail 4). Agreed?',
            '4. Wall N: a pier, 14" x 7-5/8", on each side of the door D1, between it and a 72" window. Each takes the wind on 6 ft of wall and its share of the 20\'-8" lintel, the W one with the panel of RW1. Are (4) #5 enough, or must they be wider?',
            '5. Shear in line with wall N: of its 24 ft only 16" of block W of W1 and 4\'-8" of block E of W2 are solid from the floor up; wall B adds 5\'-4". Enough, with the piers and the lintel as a frame? This is the weakest wall of the house: look at it first.',
            f"6. The N gable is block up to {fi(max(m.beam_top('N', s) for s in range(0, 289, 8)))}, held at the roof by the sloping beam and the plywood. Bars 48\" apart: enough for wind? Walls W, E, S: {fi(d.BEAM_TOP)}.",
            '7. The S gable is a truss on a level beam: hinge at the ceiling. Braces 4 ft apart and the ceiling gypsum as a diaphragm (S-502, detail 3): agreed, or block up to the roof as at N?',
            '8. Vaulted trusses, ceiling 2-1/2 in 12 under a roof of 4 in 12: shallow, so they push outward, by our rough figure 5/8". Can the truss maker keep it under 1/2", or does one end need a sliding connection?',
            '9. Roof diaphragm: which plywood nailing, zone by zone? Blocks over walls W and E? In the bay 14\'-0" to 16\'-0" N of K1 two flat ducts pass over the beam (M-101): no blocks there, on both sides. Agreed?',
            '10. Control joints: none in the walls (longest 35\'-4"); slab: A-602. Agreed?',
            '11. The vapor retarder under the edge keeps its steel off the earth: no electrical ground there. Stop it at the inside face, or ground rods?',
            f'12. Trusses and ties for {PROV} psf more on the whole roof, and its uplift: a provision of this contract (G-003). Agreed?',
            '13. Porch: ledger bolted into two grouted courses of wall N, two posts, 12\'-9" from wall R to the first one for the (2) 2x10 beam, the beam\'s W end in a hanger on a grouted cell of wall R (S-502, detail 5). Uplift of the open roof, at 1 in 12?',
            '14. The block sits level with the floor: a flat way in for rain. Drop its seat 3/4" to 1-1/2"?',
            '15. Walls W, E and S: the tie beam is block, two courses grouted solid, three over each window (S-501, detail 2). Its bars, the stirrups, and the laps with the poured beams at the corners K2 and K5: agreed?',
            f'16. The ground is raised {fin(d.RAISE)} at the walls (C-101): the slab edge then ends {fin(d.EDGE_D - d.FF_GRADE)} under the finished ground and {fin(d.EDGE_D - d.FF_GROUND)} under today\'s. Deep enough with a tested fill, or a 28" edge?'])])
    y = max(y, 590)
    _, h = sh.table(x, y + 14, 'LAPS AND COVER', ['', '#4 LAP', '#5 LAP', 'TO SOIL', 'TO WEATHER', 'GROUT ROUND A BAR'], [['in block', '24"', '30"', '2"', '2"', '1/2"'], ['in concrete', '29"', '36", top bars 47"', '3"', '1-1/2"', '-']], widths=[76, 58, 116, 66, 88, 126])
    y += h + 30
    sh.notes(x, y, 540, 1128 - y, [('STOP AND CHECK', [
        '1. Before the slab pour: bars on chairs; every dowel against S-301 and S-302; sleeves KO1 to KO4; conduits (P-104); shower recess; soil treatment and its certificate; vapor retarder whole.',
        '2. At each course of block: sleeves, boxes, open wire cells, ladder wire.', '3. Before the grout: cells clean, bars lapped and held; cleanouts where a pour is over 5\'-4" high (wall N).',
        '4. Before the lintel is poured and the beams are filled: bars, ties, stirrups, corner bars, bolts, the shores under the U-block over the windows, the form of RW1.', '5. Before the trusses: plates in one plane; the sealed truss drawings on site. Before the roof: braces, ties, plywood nailing.'
        ])], cols=2)


# ================================================================ S-101
def recess(v, **k):
    s = d.FIX['SHOWER']['box']
    v.box(s[0], s[1], s[2], s[3], c=BLUE, w=.9, dash=DASH, **k)


def edge_lines(v, c='#000000', w=.9):
    v.poly(m.OUT, c=c, w=w)
    v.poly(m.grow(m.OUT, -d.EDGE_W), c=c, w=.6, dash=DASH)


PORCH_JOINTS = (125.0, 186.0, 247.0)                                         # sawn across the porch slab


@sheet('S-101', 'FOUNDATION PLAN', 'Monolithic slab, thickened edge', Q4, index='Foundation plan: slab, corner points, porch slab, termite treatment', notes=[
    ('LEGEND', ['Grey: block (A-102). Tan: poured with the wall. Dashed: thickened edge, 16" in from the block\'s outside face. Faint: stud walls. Blue: shower recess.']),
    ('MONOLITHIC SLAB', ['4" slab and a continuous 16" wide x 22" deep thickened edge in one pour, under every block wall. Steel: S-102, S-501.', 'No footing inside: no inside wall carries the roof.',
                         f"Outside to outside: {fi(d.W)} E-W, {fi(d.L)} N-S, {fi(d.L + d.NOOK)} with the nook."]),
    ('PLACE ON THE LOT', [f"Wall S is parallel to the S property line, {fi(12 * d.SITE_S_FT)} from it to the finish (C-101)."]),
    ('HEIGHT OF THE FLOOR', [f"FF {fin(d.FF_GRADE)} above the finished ground at the walls, about {fin(d.FF_GROUND)} above today's: the ground is raised {fin(d.RAISE)} there. The surveyor's levels settle it (C-101)."]),
    ('SLAB FINISH, SLEEVES', ['Joints, flatness, curing, polish: A-602. Pipes and conduits at the edge: S-102. Risers through the slab: thin sleeve, clamped (R318.2).']),
    ('EOR TO CONFIRM', ['Everything structural: S-001.'])])
def s101(sh):
    v = sh.view(110, 790, 48)
    P = d.PORCH
    v.box(P['x0'], P['y0'] + .5, P['x1'], P['y1'], w=.8, fill='#efefef')
    v.line((P['x0'] + 12, P['y1'] - 12), (P['x1'] - 12, P['y1'] - 12), (P['x1'] - 12, P['y0']), w=.6, dash=DASH)
    for x in PORCH_JOINTS:
        v.line((x, P['y0'] + .5), (x, P['y1']), w=.4)
    for x, y in P['posts']:                                           # the pads under the posts
        v.box(min(x, P['x1'] - 12) - 12, P['y1'] - 24, min(x, P['x1'] - 12) + 12, P['y1'], w=.6, dash=DASH)
    v.poly(m.OUT, w=1.0, fill=BLOCK_F)
    v.poly(m.INNER, w=.6, fill='#ffffff')
    for p in d.POURS:
        if p['z0']:
            continue
        w = m.W[p['wall']]
        v.poly([w.at(p['s0']), w.at(p['s1']), w.at(p['s1'], T), w.at(p['s0'], T)], w=.6, fill=CONC_F)
    v.poly(m.grow(m.OUT, -d.EDGE_W), w=.6, dash=DASH)
    plan.studs(v, faint=True)
    recess(v)
    s = d.FIX['SHOWER']['box']
    v.box(s[0], d.SHOWER['trench'][0] - 1, s[2], d.SHOWER['trench'][1] + 1, c=BLUE, w=.6)
    for w in m.WALLS:
        v.dim(w.a, w.b, 30, f'{w.name}  {fi(w.L)}')
    v.dim((0, 100), (16, 100), 0, '16"', d=(0, 0))
    for i, (k, p) in enumerate(d.CORNERS):
        q = {'K1': (-15, -13), 'K2': (-15, 13), 'K3': (15, 13), 'K4': (-28, -26), 'K5': (15, 13), 'K6': (15, -13)}[k]
        v.dot(p, 2.6, RED, RED)
        v.text(p, k, 8.5, RED, True, d=q)
    v.line((0, 0), (d.W, d.L), c='#bbbbbb', w=.4, dash=DASHDOT)
    v.text((250, 256), f'square check: {fi(math.hypot(d.W, d.L))}', 8, '#666666', ang=45.6, d=(-8, 8))
    v.text((156, d.L + 47), f'PORCH SLAB\n{fin(-m.PORCH_Z[0])} to {fin(-m.PORCH_Z[1], 8)} below FF', 8)
    v.lead((150, 30), (222, 34), f"SHOWER RECESS (A-501): the\nslab goes down {fin(d.SHOWER['recess'][0])} at the\nedge line, {fin(d.SHOWER['recess'][1])} at the trench;\n4\" thick under it too", c=BLUE)
    v.lead((150, 70), (222, 78), 'BATH FLOOR: falls 1/8" per ft\nfrom the door D6 to the shower', c=BLUE)
    v.lead((0, 70), (-20, 52), 'KO1', c=RED)
    v.done()
    sh.table(700, 60, 'BUILDING LAYOUT: OUTSIDE BLOCK FACE, FROM K1', ['PT', 'E', 'N', 'CORNER'], [[k, fi(p[0]), fi(p[1]), 'inside' if not m.CONVEX[i] else 'outside'] for i, (k, p) in enumerate(d.CORNERS)], width=300)
    # the edge, 3/4" = 1'-0"
    e = sh.view(815, 385, 16, 0, 0)
    slab(e, 30, wire=False)
    course(e, 0, 2)
    eifs(e, GL + 6, 16)
    e.dim((0, -d.EDGE_D), (16, -d.EDGE_D), -4, '16"', above=False)
    e.dim((21, -d.EDGE_D), (21, 0), 0, '22"', at=.35)
    e.dim((-13, -d.EDGE_D), (-13, GL - .5), 0, fin(d.EDGE_D + GL))
    e.dim((-13, GL - .5), (-13, 0), 0, fin(-GL))
    for p, q, n in (((26, -2), (34, 4), 'slab, one pour\nwith the edge'), ((26, -4.5), (34, -5), '10 mil retarder'), ((24, -9), (34, -12), 'compacted,\ntreated sand'), ((-1.5, GL + 6.2), (34, 14), 'EIFS stops 6"\nabove grade'), ((12.7, -18.6), (34, -25), '(2) #5 top,\nbottom: S-501')):
        e.lead(p, q, n)
    e.lead((28, -d.FF_GROUND), (34, -18.5), "today's ground", c='#8a6d3b')
    e.done()
    sh.head(700, 250, 'THICKENED EDGE', '3/4" = 1\'-0"', no='1')
    sh.notes(700, 580, 430, 550, [
        ('SITE PREPARATION', ['Strip rooty topsoil under the slab and 3\' beyond, but only 12" beyond inside the root circles of C-102. Dig out large roots. Test holes set the depth. Proof-roll; refill with clean sand in 8" lifts, 95% modified Proctor, tested.',
                              f'The edge ends {fin(d.EDGE_D - d.FF_GRADE)} below the finished ground, {fin(d.EDGE_D - d.FF_GROUND)} below today\'s: on the ground that is there, firm clean sand, not on the fill. Check the trench for roots before the pour. Inside face vertical: form it if the sand will not stand.',
                              f'The fill, about {5 * round(m.FILL_CY / 5)} cubic yards compacted, with the bank beside the walls: C-101. That ground stays for good: no bed or walk is dug into it, because the edge needs it.',
                              'Roots of the cedar: its circle and the way to cut them, C-102.']),
        ('TERMITE TREATMENT (FBC-R R318)', ['Soil treatment by a licensed firm under the whole slab and in the trenches: after compaction, before the vapor retarder. Soil moved or rained on later: treat it again. No stakes or chair legs through the retarder.',
                                            'Trench and trap pit of the shower: permanent plastic or metal forms. Porch slab: treat the soil just before its pour. After final grading: a barrier down the outside of the edge.', 'Certificate to the building department. Or a bait system: contract signed before the pour.']),
        ('PORCH SLAB', [f'4" concrete, 3,000 psi, {fin(-m.PORCH_Z[0])} below FF at wall N, falling 1/4" per ft to the N. A {d.PORCH_FINISH["float"]}; wet cure, no curing compound; stain and water repellent later (A-302). Open outer edges thickened to 12" x 12", (2) #5 in them; a 24" x 24" x 12" pad in the same pour under each post, even with the slab\'s N edge. The N edge is in line with the slab edge of the nook\'s N wall. Its own pour: 1/2" rubber strip between, sealed on top.',
                        'Three joints sawn 1" deep within 12 hours (thin lines).'])])
    sh.notes(100, 1018, 555, 90, [('CORNER POINTS', ['The owner\'s surveyor stakes the six corners to 1/8"; the diagonal K1 to K5 proves the square. Every wall is on the 8" module: a corner 1/4" off shows in every joint (A-102).'])])
    sh.notes(100, 890, 265, 120, [('POURING ORDER', ['Slab and edge in one go. The day after: wet cure on (A-602). Block may start after 3 days, trusses when the beams are 7 days old.'])])
    sh.notes(385, 890, 270, 120, [('SHOWER RECESS', ['Form it 1/8" exact: the liner, topping and trench drain are built into it later (A-501). The recess has the same welded wire, following the step.'])])
    sh.north(1080, 40)
    sh.bar(100, 1135, 48)


# ================================================================ S-102
@sheet('S-102', 'FOUNDATION STEEL', 'Slab, edge, dowels, keep-out zones', Q4, index='Foundation steel and keep-out zones', notes=[
    ('LEGEND', ['Red lines: bars. Red dots: dowels, one for each wall bar. Orange: keep-outs, no steel. Thin colored lines: pipes and conduits. Blue dashes: shower recess.']),
    ('STARTING VALUES', ['Edge bars 3" clear of the soil, 2" clear at the top. Laps in concrete: #4 29", #5 36" (top bars 47"). Corner bars 36" x 36" at every corner.',
                         'The #4 L-bars go in the UPPER half of the slab: the wall stands on the outer half of the edge, so the edge wants to roll outward and pulls on the top of the slab.',
                         'Dowels: #5, hooked in the edge, 30" up into the grouted cell. Set them from S-301 and S-302, not by eye: a dowel in the wrong cell misses its bar.']),
    ('KEEP-OUT ZONES', ['Bars keep 1-1/2" clear of every sleeve. Sleeves are two pipe sizes up, tied before the pour. Nothing else crosses the edge without the EOR.'])])
def s102(sh):
    v = sh.view(98, 790, 48)
    v.poly(m.OUT, w=1.0)
    v.poly(m.grow(m.OUT, -d.EDGE_W), w=.6, dash=DASH)
    P = d.PORCH
    v.box(P['x0'], P['y0'] + .5, P['x1'], P['y1'], w=.7)
    for off in (3.3, 12.7):
        v.poly(m.grow(m.OUT, -off), c=STEEL, w=.8)
    v.line((P['x0'] + 3, P['y1'] - 4), (P['x1'] - 4, P['y1'] - 4), (P['x1'] - 4, P['y0'] + 3), c=STEEL, w=.8)
    v.line((P['x0'] + 3, P['y1'] - 9), (P['x1'] - 9, P['y1'] - 9), (P['x1'] - 9, P['y0'] + 3), c=STEEL, w=.8)
    n = 0
    for w in m.WALLS:
        s = 24.0
        while s < w.L - 12:
            if not (w.name == 'R' or (w.name == 'N' and s < 0)):
                v.line(w.at(s, 4), w.at(s, 45 if w.name not in 'B' else 34), c='#e08080', w=.5)
                n += 1
            s += 24
    for dx in (0, 5):
        v.line((d.NOOK - 32 - dx, d.L + 14 - dx), (d.NOOK + 14 - dx, d.L - 32 - dx), c=STEEL, w=1.2)
    for w in m.WALLS:
        for s, k in m.BARS[w.name]:
            if k != 'gable':
                v.dot(w.at(s, T / 2), 2.7, STEEL, STEEL)
    N = m.W['N']
    for k, q in m.PIER_BARS.items():
        for s in q:
            for t in (2, 5.6):
                v.dot(N.at(s, t), 2.0, STEEL, STEEL)
    recess(v)
    for i in range(18, 340, 12):
        if d.X0 + 14 < i < d.X1 - 14:
            v.line((i, 250), (i, 274), c='#d9a0a0', w=.3)
    for j in (250, 262, 274):
        v.line((24, j), (330, j), c='#d9a0a0', w=.3)
    v.text((230, 262), '6x6-W2.9xW2.9 WELDED WIRE, whole slab', 8, STEEL, d=(0, 0))
    routes = {'KO1': ([(-26, 70), (60, 70)], GREEN), 'KO2': ([(d.X_BED, -26), sv.SERVICE[1]], BLUE), 'KO3': ([(d.W + 22, 180), (253, 180), (253, 188)], PURPLE), 'KO4': ([(d.W + 22, sv.HOB['y']), (d.X_NIC, sv.HOB['y'])], TEAL)}
    for k in sv.EDGE:
        pts, c = routes[k['id']]
        v.line(pts, c=c, w=1.3)
        x, y = (8 if k['wall'] == 'W' else d.W - 8, k['at']) if k['wall'] in 'WE' else (k['at'], 8)
        q = (x - 9, y - 4, x + 9, y + 4) if k['wall'] in 'WE' else (x - 4, y - 9, x + 4, y + 9)
        v.box(*q, c=ORANGE, w=.9)
        v.hatch([(q[0], q[1]), (q[2], q[1]), (q[2], q[3]), (q[0], q[3])], 4, c=ORANGE, w=.5)
        v.text({'W': (-44, y), 'E': (d.W + 34, y), 'S': (x, -36)}[k['wall']], k['id'], 8.5, ORANGE, True)
    v.lead((60, 3.3), (70, -26), 'SLAB EDGE, all round:\n(2) #5 bottom, (2) #5 top', c=STEEL)
    v.lead((264, 40), (232, 90), '#4 L-bars @ 24", 3\'-0" into the slab,\nin its upper half', c=STEEL)
    v.lead((d.NOOK - 10, d.L - 8), (90, 322), 'INSIDE CORNER K4: (2) #4 x 4\'-0"', c=STEEL)
    v.lead(m.W['W'].at(212, T / 2), (40, 216), 'DOWEL at each wall bar (S-301, S-302)', c=STEEL)
    v.lead(N.at(94, 4), (160, 300), 'POURED PIERS: (4) dowels each', c=STEEL)
    v.lead((140, 40), (110, 112), 'SHOWER RECESS: the steel\ngoes down with the slab', c=BLUE)
    v.done()
    rows = [[k['id'], k['what'], f"{k['wall']}, {fi(k['at'])} {'E' if k['wall'] == 'S' else 'N'}", fi(-k['z']), k['size'], k['doing'], k['sheet']] for k in sv.EDGE]
    y = 58
    sh.table(700, y, 'KEEP-OUTS IN THE EDGE (N or E from K1, S-101)', ['KO', 'WHAT', 'PLACE', 'BELOW FF', 'WHAT THE STEEL DOES', 'SEE'], [[r[0], r[1] + ', ' + r[4], r[2], r[3], r[5], r[6]] for r in rows], widths=[44, 104, 70, 62, 106, 54])
    edge_ft = m.PERIM / 12
    sh.notes(700, 420, 430, 300, [
        ('STEEL IN THE FOUNDATION, ABOUT', [f'#5 in the edge: 4 x {edge_ft:.0f} ft = {4 * edge_ft:.0f} ft, plus corner bars (24) and laps.', f'#4 L-bars: {n}, 4\'-0" long.', f'Dowels: {m.DOWELS}, #5, 4\'-9" with the hook.', f"Welded wire: {m.AREAS['inside']:.0f} SF and laps, in flat sheets."]),
        ('UNDER THE EDGE', ['KO2, KO3, KO4 pass under the whole edge, then rise inside of it: dig their trenches first, backfill in 8" lifts, compacted, then dig the edge. Only the drain KO1 passes through the edge.', 'Pipes and levels: P-104.']),
        ('CONDUITS IN THE EDGE', ['None. The outlets in the block walls are wired from the attic, down open cells (S-301).'])])
    sh.north(1080, 40)
    sh.bar(100, 1135, 48)


# ================================================================ S-201
@sheet('S-201', 'ROOF FRAMING', 'Trusses, bracing, porch and nook', Q4, index='Roof framing: trusses, bracing, nook and porch rafters', notes=[
    ('TRUSSES', ['Metal-plate connected wood trusses, 24" apart, wall W to wall E: no bearing in between. Designed and sealed by the truss maker\'s engineer for the loads on S-001; the EOR reviews the drawings before they are built.',
                 'Heel 6" at the outside face of the block. Pitch 4 in 12; T2: ceiling 2-1/2 in 12.', 'The truss yard brings them and sets them with its own boom truck: clear of the root circles and the drainfield (C-102). Brace by BCSI.']),
    ('DECK', ['19/32" plywood, clips between the trusses, blocked edges over walls W and E, nailed as the EOR sets it zone by zone. Roof covering: A-103.']),
    ('TIES', ['A steel tie at both ends of every truss and rafter, sized for the uplift of its zone: S-502, detail 1.']),
    ('TRUSS 15', ['Between it and the flat ceiling of the nook the vault\'s edge lies on 2x4 blocks and a 2x4 frame: A-105, detail 2.']),
    ('LEGEND', ['Brown: trusses and their numbers. Purple: rafters, outlookers. Red dashes: bracing. Heavy: roof edge. Shaded: vaulted.'])])
def s201(sh):
    v = sh.view(86, 790, 48)
    v.box(d.X0, d.Y_MID + d.H6, d.X1, d.Y1, c=None, fill='#ece6f7')
    v.poly(m.OUT, c='#888888', w=.6)
    v.poly(m.INNER, c='#888888', w=.6)
    v.poly(m.ROOF_RING, w=1.6)
    P = d.PORCH
    v.line((m.NOOK_E, P['y1']), (P['x1'], P['y1']), (P['x1'], m.ROOF_N), w=1.6)
    for i, y in enumerate(d.TRUSSES):
        vt = y in m.VAULTED
        v.line((m.EAVE_W, y), (m.EAVE_E, y), c=BROWN, w=1.5)
        v.tag((m.EAVE_E + 12, y), i + 1, c=BROWN, r=8)
    for x in range(0, 353, 24):
        v.line((x, d.TRUSSES[-1]), (x, m.ROOF_N), c=PURPLE, w=.8)
        v.line((x, d.TRUSSES[1]), (x, m.ROOF_S), c=PURPLE, w=.8)
    for y in d.NOOK_RAFTERS + [d.L + d.NOOK - 1]:
        v.line((m.EAVE_W, y), (m.NOOK_E, y), c=PURPLE, w=1.0)
    x = P['x0'] + 2
    while x <= P['x1']:
        v.line((x, P['y0']), (x, P['y1']), c=PURPLE, w=1.0)
        x += P['oc']
    v.line((P['x1'] - 1, P['y0']), (P['x1'] - 1, P['y1']), c=PURPLE, w=1.0)
    py = P['posts'][0][1]
    v.box(P['x0'], py - 1.5, P['x1'], py + 1.5, c=BLUE, w=.9, fill='#dfe9f7')
    for x, y in P['posts']:
        v.box(x - 2.75, y - 2.75, x + 2.75, y + 2.75, w=.9, fill='#ffffff')
    for x in (62, 119, 176, 233, 290):
        for q in ([t for t in d.TRUSSES if t < d.Y_MID], m.VAULTED):  # none between the two: P-MID and the ERV's ducts stand there
            v.line((x, min(q)), (x, max(q)), c=RED, w=.6, dash=DASH)
    for a, b in (((40, 2), (119, 72)), ((312, 2), (233, 72)), ((40, 336), (119, 264)), ((312, 336), (233, 264)), ((119, 2), (176, 48)), ((233, 2), (176, 48))):
        v.line(a, b, c=RED, w=.9, dash=DASH)
    v.line((d.X0, d.Y_MID), (d.X1, d.Y_MID), c='#888888', w=.8, dash=DASHDOT)
    v.text((262, 180), 'wall P-MID: does not touch the trusses', 8, '#555555', halo=True)
    v.text((90, 252), 'T2  VAULTED\n24" apart', 8.5, BROWN, True)
    v.text((90, 108), 'T1  FLAT CEILING\n24" apart', 8.5, BROWN, True)
    v.text((176, 13), 'T1G  GABLE TRUSS on wall S', 8, BROWN, True)
    v.text((196, d.L + 30), 'PORCH: 2x6 @ 24"', 8, PURPLE, True)
    v.lead((200, py), (190, 458), 'porch beam (2) 2x10 PT: hanger on wall R,\ntwo posts; its joint over the W one', c=BLUE, align='left')
    v.lead((20, 396), (-6, 460), 'NOOK: 2x8 rafters @ 24", wall W to beam R', c=PURPLE, align='left')
    v.lead((264, 350), (258, 392), '2x4 outlookers @ 24" over the beam of wall N', c=PURPLE, align='left')
    v.lead((276, -6), (190, -34), '2x4 outlookers @ 24", let into T1G', c=PURPLE, align='left')
    w_ = sv.WALK
    v.box(*w_, c='#888888', w=.8, dash=FINE)
    v.text((215, 84), 'walk boards', 8, '#555555', ang=90, d=(-16, 0), halo=True)
    h = d.HATCH
    v.box(h['x'], h['y'], h['x'] + h['w'], h['y'] + h['h'], w=.8, fill='#ffffff')
    v.text((h['x'] + 15, h['y'] + 11), 'hatch', 8)
    v.done()
    for i, (y, t, s) in enumerate(((48.0, 'T1  FLAT CEILING', f"{sum(1 for y in d.TRUSSES if y not in m.VAULTED) - 1} trusses, 24\" apart: numbers 2 to 8"), (240.0, 'T2  VAULTED', f'{len(m.VAULTED)} trusses, 24" apart: numbers 9 to 15'))):
        e = sh.view(715, 363 + 215 * i, 64, 0, 0)
        for x0, x1 in ((0, T), (d.W - T, d.W)):
            e.box(x0, 78, x1, d.BEAM_TOP, w=.6, fill=BLOCK_F)
            e.box(x0, d.BEAM_TOP, x1, d.BEAM_TOP + d.PLATE, w=.5, fill=WOOD_F)
        for k, a, b in m.truss(y):
            e.line(a, b, c=BROWN, w=2.0 if k != 'web' else 1.1)
        e.dim((0, 86), (d.W, 86), 0, fi(d.W) + ' out to out of block')
        e.dim((d.RIDGE_X, 105.5 if i == 0 else d.vault(176) + .6), (d.RIDGE_X, d.deck_under(176)), 0)
        e.text((70, 153), '4 in 12', 8, d=(0, 0))
        if i:
            e.text((250, 109), 'ceiling 2-1/2 in 12', 8)
        e.done()
        sh.head(690, 120 + 215 * i, t, s + '; 3/16" = 1\'-0"')
    sh.table(690, 560, 'WHAT TO ORDER', ['MARK', 'WHAT', 'COUNT', 'SIZE'], [
        ['T1G', 'gable truss, studs 16" apart, dropped top for the outlookers', '1', fi(d.W) + ' + tails'], ['T1', 'fink truss, 14" tails', str(len(d.TRUSSES) - len(m.VAULTED) - 1), 'same'],
        ['T2', 'vaulted truss, 14" tails', str(len(m.VAULTED)), 'same'], ['R1', 'nook rafter, 2x8', str(len(d.NOOK_RAFTERS) + 1), "8'-6\""], ['R2', 'nook ceiling joist, 2x6', '3', "5'-0\""],
        ['R3', 'porch rafter, 2x6 PT', str(int((P['x1'] - P['x0'] - 2) // P['oc']) + 2), "5'-6\""], ['O1', 'outlooker, 2x4, over wall N', '15', "4'-0\""], ['O2', 'outlooker, 2x4, over T1G', '15', "3'-2\""]], widths=[50, 214, 58, 118])
    sh.notes(690, 830, 440, 312, [
        ('BRACING, PERMANENT', ['2x4 runs along the lower chords and at the web lines the truss drawings call for (red dashes), lapped over two trusses; none from truss 8 to 9, where P-MID and the ERV\'s ducts are. Diagonals at both ends of the house, in the web planes.', 'The S gable\'s braces: S-502, detail 3.']),
        ('NOOK', ['The W slope runs on over the nook on 2x8 rafters from the plate on wall W to the beam of wall R, with 2x6 joists for its flat ceiling. The rafter against wall N hangs from a ledger on the sloping beam.']),
        ('PORCH', ['Its own small roof: ledger 2x8 on wall N, rafters 2x6, beam, two posts. It touches nothing of the main roof.']),
        ('IN THE ATTIC', ['Ducts, pipes and cables lie on or above the lower chords. Never cut, notch or drill a truss; hang only lights from it. Walk boards on 2x6 sleepers, for one person.'])])
    sh.notes(66, 890, 270, 200, [('FIRST NUMBERS', [f'One end of a truss carries {TRIB:.0f} SF of roof: {round(GRAV, -1):,.0f} lb down; {round(UP[0], -1):.0f} to {round(UP[1], -1):.0f} lb up in the inner zone, about double in the end zones (S-001).'])])
    sh.notes(360, 890, 270, 200, [('SPACING', ['Trusses 2 to 15 stand on the grid of 24" from the outside face of wall S; truss 1 stands on that wall. The first tail bays carry the soffit vent (A-103).'])])
    sh.north(1080, 40)
    sh.bar(66, 1135, 48)


# ================================================================ S-301, S-302: every wall from inside, unrolled
def lower_sill(v, o, X):
    """Under a window that stands on the granite counter: its sill course ends lower, the stone lies on it."""
    if o['mark'] in d.BRACKETS:
        v.box(X(o['s']), m.sill_top(o['mark']), X(o['e']), o['sill'], c=None, fill='#ffffff')
        v.box(X(o['s']), o['sill'] - d.GRANITE['t'], X(o['e']), o['sill'], w=.4, fill='#9aa0a6')


def wall_view(v, name, x=0.0, boxes=True, blocks=True):
    """Block wall `name` seen from inside, its start corner at x: blocks, bars, beam, holes, boxes."""
    w = m.W[name]
    X = lambda s: x + s
    if name in 'WES':
        v.box(X(0), d.BLOCK_H, X(w.L), d.BEAM_TOP, c=None, fill='#d9d9d9')
    for c, z, row in m.COURSES[name]:
        for a, b in row:
            v.box(X(max(a, 0)), z, X(min(b, w.L)), z + 8, c='#b9b9b9', w=.25, fill='#d9d9d9' if m.beam_unit(name, a, b, z) else '#ffffff')
    for o in d.OPENINGS:
        if o['wall'] == name and o['kind'] not in ('round', 'door'):    # the grouted sill course
            a, b = max(0, o['s'] - 16), min(w.L, o['e'] + 16)
            v.box(X(a), o['sill'] - 8, X(b), o['sill'], c='#b9b9b9', w=.25, fill='#d9d9d9')
            lower_sill(v, o, X)
            v.line((X(a + 2), o['sill'] - 4), (X(b - 2), o['sill'] - 4), c=STEEL, w=1.2)
    if name == 'N':                                                   # the cells that hold the counter's brackets
        for mk, at in d.BRACKETS.items():
            for s in at:
                v.box(X(s - 2.6), 24, X(s + 2.6), m.sill_top(mk), c=None, fill='#d9d9d9', op=.8)
    for q in d.GROUTS:                                                # for the porch roof: the ledger's two courses, the cell of the beam's hanger
        if q['wall'] == name:
            for i in range(round((q['z1'] - q['z0']) / 8)):
                v.box(X(q['s0']), q['z0'] + 8 * i, X(q['s1']), q['z0'] + 8 * i + 8, c='#b9b9b9', w=.25, fill='#d9d9d9')
            for z in q['bars']:
                v.line((X(q['s0'] + 2), z), (X(q['s1'] - 2), z), c=STEEL, w=1.2)
    # beams
    n = int(w.L // 8)
    lo = []
    for i in range(n):
        z = m.beam_bottom(name, i * 8 + 4)
        lo += [(X(i * 8), z), (X(i * 8 + 8), z)]
    hi = [(X(w.L), m.beam_top(name, w.L)), (X(0), m.beam_top(name, 0))]
    if name == 'N':
        hi = [(X(w.L), m.beam_top(name, w.L)), (X(d.RIDGE_X - d.NOOK), m.beam_top(name, d.RIDGE_X - d.NOOK)), (X(0), m.beam_top(name, 0))]
    if name in 'WES':                                                 # the tie beam, of block: two bars in each course, and in the third one over a window, with stirrups; the corners K2, K5 are poured
        for a, b in {'W': [(w.L - 8, w.L)], 'E': [(0, 8)], 'S': []}[name]:
            v.box(X(a), d.BLOCK_H, X(b), d.BEAM_TOP, w=.8, fill=CONC_F)
        v.line((X(0), d.BEAM_TOP), (X(w.L), d.BEAM_TOP), w=.8)
        for z in (d.BLOCK_H, d.BLOCK_H + 8):
            v.line((X(2), z + 3.5), (X(w.L - 2), z + 3.5), c=STEEL, w=1.1)
        for o in d.OPENINGS:
            if o['wall'] == name:
                a, b = o['s'] - d.BEAM_LAP + 2, o['e'] + d.BEAM_LAP - 2
                v.line((X(a), d.WIN_HEAD + 3.2), (X(b), d.WIN_HEAD + 3.2), c=STEEL, w=1.1)
                for i in range(int(o['w'] // 8)):
                    v.line((X(o['s'] + 4 + 8 * i), d.WIN_HEAD + 2), (X(o['s'] + 4 + 8 * i), d.BEAM_TOP - 2), c=STEEL, w=.5)
    else:
        v.poly(lo + hi, w=.8, fill=CONC_F)
        v.line([(p[0], p[1] - 2.5) for p in reversed(hi)], c=STEEL, w=1.1)
        v.line([(p[0], p[1] - (13 if name in 'NB' else m.beam_top('R', 0) - d.R_BLOCK - 2.5)) for p in reversed(hi)], c=STEEL, w=1.1)
    for p in d.POURS:
        if p['wall'] == name:
            v.poly([(X(s), z) for s, z in m.pour(p)], w=.7, fill=CONC_F)
    if name == 'N':
        for s in (s for q in m.PIER_BARS.values() for s in q):
            v.line((X(s), 0), (X(s), 93), c=STEEL, w=1.1)
        for z in (82.5, 93.5):
            v.line((X(2), z), (X(d.POURS[2]['s1'] - 2), z), c=STEEL, w=1.1)
        v.box(X(m.OPEN['D1']['s']), 80, X(m.OPEN['D1']['e']), 82.5, w=.5, fill='#ffffff')
    for s, k in m.BARS[name]:
        zt = m.beam_top(name, min(max(s, 0), w.L)) - 3
        if k == 'sill':
            zt = [o['sill'] for o in d.OPENINGS if o['wall'] == name and o['s'] < s < o['e']][0] - 2
        z0 = 84 if k == 'gable' else 0
        if 0 <= s <= w.L:
            v.box(X(s - 2.6), max(z0, 96 if z0 else 0), X(s + 2.6), zt, c=None, fill='#d9d9d9', op=.8)
            v.line((X(s), z0), (X(s), zt), c=STEEL, w=1.5)
            if k != 'gable' or not any(q == s and t != 'gable' for q, t in m.BARS[name]):
                v.text((X(s), -6), fi(s), 8, '#444444', ang=90, d=(0, -12), halo=False)
    for o in d.OPENINGS:
        if o['wall'] != name:
            continue
        if o['kind'] == 'round':
            c = (X(o['s'] + 12), (o['sill'] + o['head']) / 2)
            v.circle(c, 12, w=.9, fill='#ffffff')
        else:
            v.box(X(o['s']), o['sill'], X(o['e']), o['head'], w=.9, fill='#ffffff')
        v.text((X(o['s'] + o['w'] / 2), (o['sill'] + o['head']) / 2 + (0 if o['kind'] == 'round' else 8)), o['mark'], 8.5, BLUE, True)
        if o['kind'] != 'round':
            v.text((X(o['s'] + o['w'] / 2), 24 if o['kind'] == 'door' else (o['sill'] + o['head']) / 2 - 6), f"{fin(o['w'])} x {fin(o['h'])}", 8, BLUE)
    for h in sv.HOLES:
        if h['wall'] == name:
            p, r = (X(sv.wall_at(name, h['at'])), h['z']), max(h['dia'] / 2, 1.4)
            v.circle(p, r, c=ORANGE, w=1.1, fill='#ffe9d2')
            v.text(p, h['id'], 8, ORANGE, True, d=(0, r * 1.5 + 8))
    if boxes:
        for i, s, z, out in sv.boxes(name):
            v.box(X(s) - 1.6, z - 2.2, X(s) + 1.6, z + 2.2, c=PURPLE, w=.9, dash=FINE if out else None, fill='#f3e9fb')
            v.text((X(s), z), i, 8, PURPLE, d=(0, -12) if i in ('22', '30') else (0, 11))
    v.line((X(-6), 0), (X(w.L + 6), 0), w=1.2)
    v.text((X(w.L / 2), -40), f'WALL {name}   {fi(w.L)}', 9, bold=True)


STEEL_NOTES = [('LEGEND', ['Seen from INSIDE the building, unrolled; distances run left to right from the start corner of each wall (clockwise in plan), along the outside block face.',
                           'Red: bars. Grey: grouted cell or course. Tan: poured concrete. Orange: holes. Purple: electrical boxes (dashed: outside). Under a wall: start corner to the middle of each bar\'s cell.']),
               ('STARTING VALUES', ['(1) #5 in each grouted cell, slab edge to the top course of the beam: corners, jambs, then 48" apart at most. Hook both ends, lap 30".', '(1) #5 in the grouted course under each window sill, 16" past the jambs.',
                                    '9 gauge ladder wire in every second bed joint, at 8", 24", 40" ... AFF.']),
               ('SLEEVES AND BOXES', ['Set each one as the block is laid. The cell a sleeve passes stays open: no bar, no grout. Never drill a grouted cell, the lintel or a beam.'])]


def hole_rows(walls):
    return [[h['id'], h['what'][0].upper() + h['what'][1:], h['wall'], fi(sv.wall_at(h['wall'], h['at'])), fi(h['z']), fin(h['dia']), h['sheet']] for h in sv.HOLES if h['wall'] in walls]


def box_rows(walls):
    out = []
    for w in walls:
        for i, s, z, o in sorted(sv.boxes(w), key=lambda b: b[1]):
            pour = any(p['wall'] == w and p['s0'] <= s <= p['s1'] and p['z0'] <= z <= p['z1'] for p in d.POURS)
            out.append([i, w, fi(s), fi(z), 'in the pour' if pour else 'open cell', 'yes' if o else ''])
    return out


@sheet('S-301', 'WALL STEEL: W, B, R, N', 'Bars, holes, boxes, from inside', Q4, index='Wall steel, holes and boxes: walls W, B, R, N', notes=STEEL_NOTES + [('THE REST', ['Walls E, S: S-302. Details: S-501, S-502.'])])
def s301(sh):
    v = sh.view(70, 235, 48, 0, 0)
    wall_view(v, 'W')
    wall_view(v, 'B', 474)
    wall_view(v, 'R', 584)
    v.text((653, 82), 'the cell 1\'-0"\nfrom K3 is\ngrouted from\n5\'-4" up, no\nbar: the porch\nbeam hangs on\nit outside', 8, '#444444', align='left')
    v.done()
    v = sh.view(70, 615, 48, 0, 0)
    wall_view(v, 'N')
    v.lead((68, 88), (30, 176), 'poured lintel 16" deep over W1, D1 and W2, one pour with the two piers', c='#000000', align='left')
    v.lead((232, m.beam_top('N', 232) - 8), (262, 158), 'sloping beam, 12" deep at least, over\nblock stepped 8" every 24"', c='#000000')
    v.done()
    sh.table(560, 420, 'HOLES THROUGH THESE WALLS', ['', 'WHAT', 'WALL', 'AT', 'AFF', 'HOLE', 'SEE'], hole_rows('WBRN'), widths=[56, 186, 48, 70, 62, 64, 60])
    b = box_rows('WBRN')
    n = (len(b) + 1) // 2
    sh.table(40, 735, 'BOXES IN THESE WALLS (E-101 to E-103)', ['', 'WALL', 'AT', 'AFF', 'WHERE', 'OUTSIDE'], b[:n], widths=[50, 50, 72, 62, 86, 68])
    sh.table(445, 735, 'AND', ['', 'WALL', 'AT', 'AFF', 'WHERE', 'OUTSIDE'], b[n:], widths=[50, 50, 72, 62, 86, 68])
    sh.notes(850, 612, 282, 515, [
        ('WIRES TO THE BOXES', ['From the attic: a 1" sleeve set upright in the beam over the box\'s cell, then one piece of 3/4" flexible plastic conduit (ENT) down the open cell to the box. Set sleeve, conduit and box as the work goes up. No grout in that cell.',
                                'Boxes in the two piers: 2-1/2" deep, in the form between two ties, with conduit in the pour up to the attic.']),
        ('GROUT', ['Fill the marked cells and sill courses, full height, in lifts of 5\'-4" at most; stop 1-1/2" under the top of a course.', 'A mesh in the bed joint under the beams keeps the open cells open.', 'Under W1 grout three cells from 2\'-0" AFF up to the sill, for the through bolts of the counter\'s brackets (A-302).']),
        ('WALL N', [f"The block goes up to the roof in steps: {fi(m.beam_bottom('N', 0))} at corner K4, {fi(max(m.beam_bottom('N', s) for s in range(0, 288, 8)))} under the ridge, {fi(m.beam_bottom('N', 284))} at corner K5. Brace it until the beam and the roof are on.",
                    'Over the lintel: (5) #5, from the lintel up into the beam. RW1: a 24" round form in the poured panel, 48" x 32", (1) #5 each side (S-501, detail 5). The panel stands on the two grouted courses over the lintel and runs up into the sloping beam.'])])
    a, b = d.GROUTS
    step = next(s for s in range(0, 288, 8) if m.beam_bottom('N', s + 4) < a['z1'])      # from here the beam takes the place of the upper course
    low = m.OPEN['W1']['sill'] - m.sill_top('W1')
    sh.notes(40, 975, 372, 165, [
        ('UNDER W1: A LOWER SILL COURSE', [f"Between the jambs of W1 the grouted sill course ends at {fi(m.sill_top('W1'), 8)}, {fin(low, 8)} lower than a full course: on it lies the granite counter, 1-1/4\" thick on a 1/8\" bed, its top at {fi(m.OPEN['W1']['sill'])} (A-302). Cut {fin(low, 8)} off the top of these units, or form and pour the strip. Every other window stands on a full course."])])
    sh.notes(432, 975, 398, 165, [
        ('FOR THE PORCH ROOF', [f"Wall N: the two courses right on the lintel, {fi(a['z0'])} to {fi(a['z1'])} AFF, every cell grouted from K4 to the lintel's E end, (1) #5 in each. The bolts of the ledger go into them from outside (S-502, detail 5). First bring the conduits of the two piers up through them. From {fi(step)} on the sloping beam takes the place of the upper one.",
                                f"Wall R: the cell {fi((b['s0'] + b['s1']) / 2)} from K3 grouted from {fi(b['z0'])} AFF up to the beam, no bar: for the hanger of the porch beam."])])
    sh.bar(900, 1145, 48)


@sheet('S-302', 'WALL STEEL: E, S', 'Bars, holes, boxes, from inside', Q4, index='Wall steel, holes and boxes: walls E, S', notes=STEEL_NOTES + [('THE REST', ['Walls W, B, R, N: S-301. Details: S-501, S-502.'])])
def s302(sh):
    v = sh.view(70, 235, 48, 0, 0)
    wall_view(v, 'E')
    v.done()
    v = sh.view(70, 560, 48, 0, 0)
    wall_view(v, 'S')
    v.done()
    sh.table(660, 60, 'HOLES THROUGH THESE WALLS', ['', 'WHAT', 'WALL', 'AT', 'AFF', 'HOLE', 'SEE'], hole_rows('ES'), widths=[54, 150, 48, 66, 58, 58, 48])
    sh.table(660, 330, 'BOXES IN THESE WALLS (E-101 to E-103)', ['', 'WALL', 'AT', 'AFF', 'WHERE', 'OUTSIDE'], box_rows('ES'), widths=[50, 50, 80, 72, 96, 72])
    rows = [[w.name, fi(w.L), str(sum(k == 'full' for _, k in m.BARS[w.name])), str(sum(k == 'sill' for _, k in m.BARS[w.name]))] for w in m.WALLS]
    _, h = sh.table(660, 700, 'WALL BARS, ALL WALLS', ['WALL', 'LENGTH', 'FULL HEIGHT', 'UNDER A SILL'], rows, widths=[60, 90, 130, 140])
    sh.notes(660, 700 + h + 16, 420, 100, [('COUNTING', [f'{m.DOWELS} dowels in all, the poured piers with them. A corner bar counts for both walls.'])])
    sh.notes(60, 690, 270, 400, [
        ('THE TIE BEAM OF WALLS W, E, S', ['Block, no wood forms: the two top courses are bond beam units, their webs knocked out, (2) #5 in each, grouted solid in one go with the wall bars hooked into them. Bolts and truss ties are set in the wet grout. Corner bars at K1 and K6.',
                                           'The last 8" at the corners K2 (wall W) and K5 (wall E) are poured with the sloping beams they meet: the beam\'s bars run 36" into them, tied before both pours.']),
        ('IT IS THE LINTEL TOO', [f'Every window in walls W, E and S has its head one course under the beam. Over it a third course joins in: U-shaped units, closed below, laid on a shore, {fin(d.BEAM_LAP)} or more past both jambs, with (2) #5 and #3 stirrups @ 8" up into the beam. No precast lintel anywhere.',
                                  'Over the 72" windows WV and WB it carries two truss ends each. The shore stays until the grout is 7 days old.'])])
    sh.notes(350, 690, 270, 400, [('BARS UNDER THE WIDE WINDOWS', ['One short bar under WV and one under WB, up to the sill course.']), ('BEHIND THE SHOWER', ['Wall S between 14\'-1" and 20\'-11" from K6 is tiled inside: no box, no hole there but WM. The hose bibb BIB-1 and the line set LS-3 pass the wall inside P-BED and P-SIDE, just past the two ends of the tile.'])])
    sh.bar(900, 1135, 48)


# ================================================================ S-501
@sheet('S-501', 'STEEL DETAILS 1', 'Foundation and masonry', 'AS NOTED', index='Steel details: foundation and masonry', notes=[
    ('WHERE THEY APPLY', ['1: all round. 2: every window in walls W, E, S. 3: wall N. 4: KO1, wall W. 5: wall N. 6: slab edge and beams alike, all outside corners. 7: the piers on both sides of D1. 8: every block wall.']),
    ('UNDER W1', [f"Detail 3: between its jambs the grouted sill course ends at {fi(m.sill_top('W1'))}, {fin(m.OPEN['W1']['sill'] - m.sill_top('W1'))} lower than under W2. The granite counter lies on it (S-301, A-302)."]),
    ('SEE', ['Plan S-102. Walls S-301, S-302. Roof and beams S-502.'])])
def s501(sh):
    # 1
    v = sh.view(192, 180, 12, 0, 0)
    slab(v, 48)
    course(v, 0, 2, grout=True)
    v.line((T / 2 + 1, 16), (T / 2 + 1, 1), c=STEEL, w=2.2)
    v.line((T / 2, 16), (T / 2, -18), (12, -18), c=STEEL, w=2.2)
    L = v.lead
    L((T / 2 + 1, 13), (14, 13), '#5 wall bar, lap 30"', c=STEEL)
    L((30, -1.6), (30, 6), '#4 L @ 24", upper half of the slab', c=STEEL)
    L((44, -2.2), (51, -4), '6x6-W2.9\nwire', c=STEEL)
    L((45, -d.FF_GROUND), (51, -d.FF_GROUND), "today's\nground", c='#8a6d3b')
    L((12.7, -3.3), (22, -11), '(2) #5 top', c=STEEL)
    L((12.7, -18.6), (22, -18), '(2) #5 bottom, 3" cover', c=STEEL)
    L((T / 2, -13), (-6, -30), '#5 dowel, hooked', c=STEEL, align='right')
    v.dim((0, -22), (16, -22), -7, '16"', above=False)
    v.done()
    sh.head(30, 34, 'SLAB EDGE', '1" = 1\'-0"', no='1')
    # 2 sill and head at a jamb, elevation
    v = sh.view(580, 374, 24, 0, 0)
    for z in range(0, 88, 8):
        for a in ((0, 16), (16, 24)) if z % 16 == 0 else ((0, 8), (8, 24)):
            v.box(a[0], z, a[1], z + 8, c='#b0b0b0', w=.35, fill='#ffffff')
        if z < 24:
            for a in (24, 40):
                v.box(a, z, a + 16, z + 8, c='#b0b0b0', w=.35, fill='#ffffff')
    v.box(17.4, 0, 22.6, 88, c=None, fill='#d9d9d9')
    v.box(8, 16, 56, 24, w=.4, fill='#d9d9d9')
    v.line((10, 20), (56, 20), c=STEEL, w=1.6)
    v.line((20, 0), (20, 101), c=STEEL, w=1.8)
    for z, xs in ((80, (8, 24, 40, 56)), (88, (-4, 0, 16, 32, 48, 56)), (96, (-4, 8, 24, 40, 56))):          # the beam's two courses and the third one over the window
        for a, b in zip(xs, xs[1:]):
            v.box(a, z, b, z + 8, c='#8a8a8a', w=.4, fill='#d9d9d9')
    v.line((-4, 104), (56, 104), w=.9)
    for z in (91.5, 99.5):
        v.line((-4, z), (56, z), c=STEEL, w=1.6)
    v.line((10, 83.2), (56, 83.2), c=STEEL, w=1.6)
    for x in (28, 36, 44, 52):
        v.line((x, 82), (x, 102), c=STEEL, w=.9)
    v.line((20, 60), (20, 101), c=STEEL, w=1.8)
    v.box(24, 24, 56, 80, w=.9, fill='#ffffff')
    v.text((40, 54), 'window', 8, BLUE)
    v.lead((20, 60), (62, 66), '#5 in the jamb cell, grouted', c=STEEL)
    v.lead((50, 20), (62, 12), '(1) #5 in the sill course', c=STEEL)
    v.lead((50, 99.5), (62, 101), 'tie beam: two courses, (2) #5\nin each, grouted solid', c=STEEL)
    v.lead((50, 83.2), (62, 84), 'third course, over the window:\nU-block, (2) #5, #3 stirrups @ 8"', c=STEEL)
    v.dim((8, 8), (24, 8), 0, '16"')
    v.dim((8, 76), (24, 76), 0, '16"')
    v.done()
    sh.head(568, 34, 'WINDOW: JAMB, SILL, HEAD', '1/2" = 1\'-0", from inside; walls W, E, S; shore the head 7 days', no='2')
    # 3 the frame of the door and the two windows
    v = sh.view(85, 700, 48, 0, 0)
    for c, z, row in m.COURSES['N']:
        if z < 80:
            for q0, q1 in row:
                v.box(max(q0, 0), z, min(q1, 288), z + 8, c='#b0b0b0', w=.3, fill='#ffffff')
    for k in ('W1', 'W2'):
        o = m.OPEN[k]
        a, b = (o['s'] - 16, o['e']) if k == 'W1' else (o['s'], o['e'] + 16)
        v.box(a, 32, b, 40, w=.3, fill='#d9d9d9')
        lower_sill(v, o, lambda s: s)
        v.line((a + 2, 36), (b - 2, 36), c=STEEL, w=1)
    for s, k in m.BARS['N']:
        if k != 'gable':
            zt = 38 if k == 'sill' else 93
            v.box(s - 2.6, 0, s + 2.6, min(zt, 80), c=None, fill='#d9d9d9')
            v.line((s, 0), (s, zt), c=STEEL, w=1.2)
    for p in d.POURS[:3]:
        v.poly(m.pour(p), c=None, fill=CONC_F)
    D1 = m.OPEN['D1']
    v.line((0, 96), (0, 80), (16, 80), w=.9)
    a, b, e = D1['s'], D1['e'], d.POURS[2]['s1']
    w1, w2 = m.OPEN['W1'], m.OPEN['W2']
    v.line((0, 96), (e, 96), (e, 80), (w2['s'], 80), (w2['s'], 0), (b, 0), (b, 82.5), (a, 82.5), (a, 0), (w1['e'], 0), (w1['e'], 80), (16, 80), w=.9)
    v.box(D1['s'], 79.5, D1['e'], 82.5, c=None, fill='#ffffff')
    v.line((a, 79), (a, 82.5), (b, 82.5), (b, 79), w=.9)
    for s in (s for q in m.PIER_BARS.values() for s in q):
        v.line((s, 1), (s, 93.5), c=STEEL, w=1.2)
    for z in (84.5, 93.5):
        v.line((2, z), (e - 2, z), c=STEEL, w=1.2)
    for x in range(6, int(e), 8):
        v.line((x, 83 if not a - 2 < x < b + 2 else 84), (x, 94), c=STEEL, w=.4)
    for p in d.POURS[:2]:
        for z in range(4, 80, 8):
            v.line((p['s0'] + 1.6, z), (p['s1'] - 1.6, z), c=STEEL, w=.4)
    for k in ('W1', 'W2'):
        o = m.OPEN[k]
        v.box(o['s'], 40, o['e'], 80, w=.9, fill='#ffffff')
        v.text((o['mid'][0] - d.NOOK, 60), f'{k}\n72" x 40"', 8.5, BLUE, True)
    v.text(((a + b) / 2, 44), 'D1\n44" x\n82-1/2"', 8.5, BLUE, True)
    for p, q in zip(cuts := (0, w1['s'], w1['e'], a, b, w2['s'], w2['e'], m.W['N'].L), cuts[1:]):
        v.dim((p, 0), (q, 0), -9, f'{q - p:.0f}"' if q - p < 20 else fi(q - p), above=False)
    v.dim((0, 96), (e, 96), 7, f"lintel {fi(e)}, 7-5/8\" x 16\": (4) #5, #3 ties @ 8\"")
    v.dim((w2['e'], 96), (e, 96), 7, '16"')
    v.text((-8, 48), 'corner K4', 8, ang=90)
    v.done()
    sh.head(30, 440, 'WALL N, DOOR AND WINDOWS: TWO PIERS, LINTEL IN ONE POUR', '1/4" = 1\'-0", from inside; shore the lintel 7 days', no='3')
    # 4 drain through the edge
    v = sh.view(590, 700, 16, 0, 0)
    v.box(-4, 0, 44, 16, w=.5, fill='#ffffff')
    v.line((-4, 8), (44, 8), w=.4)
    v.box(-4, -22, 44, 0, w=.8, fill=CONC_F)
    v.line((-4, GL), (44, GL), w=1.2)
    for z in (-3.3, -18.6):
        v.line((-4, z), (44, z), c=STEEL, w=1.8)
    v.circle((20, -11.5), 2.75, c=ORANGE, w=1.2, fill='#ffe9d2')
    v.circle((20, -11.5), 1.75, c=GREEN, w=1.2, fill='#ffffff')
    for x in (12.5, 27.5):
        v.line((x, -2.5), (x, -19.5), c=STEEL, w=1.0)
    v.lead((22.3, -11), (50, -12), '5" sleeve for the 3" drain,\nbars straight, 2" clear')
    v.lead((27.5, -7), (50, -3), 'extra #3 tie each side', c=STEEL)
    v.dim((-4, -22), (20, -22), -4, "5'-10\" N of K1", above=False)
    v.done()
    sh.head(568, 580, '3" DRAIN THROUGH THE EDGE', '3/4" = 1\'-0", from outside, wall W', no='4')
    # 5 round window
    v = sh.view(942, 642, 24, 0, 104)
    q = d.GROUTS[0]
    v.box(-8, q['z0'] - 6, 56, q['z0'], w=.7, fill=CONC_F)
    for z, x0 in ((96, 0), (104, -8), (112, None), (120, None), (128, None)):
        if x0 is not None:
            for x in range(x0 - 16, 56, 16):
                v.box(max(x, -8), z, min(x + 16, 56), z + 8, c='#b0b0b0', w=.35, fill='#d9d9d9')
        else:
            for x in (-8, 48):
                v.box(x, z, x + 8, z + 8, c='#b0b0b0', w=.35, fill='#ffffff')
    for z in q['bars']:
        v.line((-8, z), (56, z), c=STEEL, w=1.5)
    top = lambda s: m.beam_top('N', s + 88)
    v.poly([(-8, 136), (0, 136), (0, 112), (48, 112), (48, 136), (56, 136), (56, top(56)), (24, top(24)), (-8, top(-8))], w=.9, fill=CONC_F)
    v.line((0, 136), (8, 136), (8, 144), (40, 144), (40, 136), (48, 136), w=.5, dash=DASH)
    o = m.OPEN['RW1']
    c = (24, (o['sill'] + o['head']) / 2)
    v.circle(c, 12, w=.9, fill='#ffffff')
    for x in (4, 44):
        v.line((x, 92), (x, top(x) - 3), c=STEEL, w=1.5)
    v.dim((0, 90), (48, 90), -5, '48"', above=False)
    v.lead((-6, 106), (-14, 140), 'two courses over the lintel,\nevery cell grouted, (1) #5 in\neach: for the porch ledger\n(S-502, detail 5)', align='right')
    v.dim((56, 112), (56, c[1]), -4, fin(c[1] - 112))
    v.text(c, 'RW1\n24" round', 8, BLUE)
    v.text((24, 152), 'sloping beam', 8)
    v.done()
    sh.head(880, 420, 'ROUND WINDOW RW1', '1/2" = 1\'-0"; (1) #5 each side', no='5')
    # 6 corner bars
    v = sh.view(90, 1108, 16, 0, 0)
    v.poly([(0, 0), (0, 44), (T, 44), (T, T), (44, T), (44, 0)], w=.8, fill=CONC_F)
    for q in (2.1, T - 2.1):
        v.line((q, 44), (q, q), (44, q), c=STEEL, w=1.2)
        v.line((q + .7, 38), (q + .7, q + .7), (38, q + .7), c=STEEL, w=2.0)
    v.dim((2, 0), (38, 0), -6, "3'-0\" legs", above=False)
    v.done()
    sh.head(30, 860, 'CORNER BARS, IN PLAN', '3/4" = 1\'-0"; one L per bar, top and bottom', no='6')
    # 7 pier
    v = sh.view(430, 1010, 8, 0, 0)
    v.box(0, 0, 14, T, w=1.0, fill=CONC_F)
    v.box(1.5, 1.5, 12.5, T - 1.5, c=STEEL, w=1.2)
    for p in ((2.2, 2.2), (11.8, 2.2), (2.2, T - 2.2), (11.8, T - 2.2)):
        v.dot(p, 3.2, STEEL, STEEL)
    v.box(4.2, T - 2.6, 9.8, T, c=PURPLE, w=1.0, fill='#f3e9fb')
    v.circle((7, 3.9), .55, c=PURPLE, w=1.1)
    v.line((7, 4.45), (7, T - 2.6), c=PURPLE, w=.8)
    v.text((-4, 3.8), 'W1', 8.5, BLUE, True)
    v.text((18, 3.8), 'D1', 8.5, BLUE, True)
    v.line((7, T - 1), (7, 10.2), c=PURPLE, w=.45)
    v.text((7, 11.8), 'switches, 4\'-0" AFF; under them outlet 22,\n3\'-4"; over them, outside, the light Xd', 8, PURPLE)
    v.dim((0, 0), (14, 0), -3.2, '14"', above=False)
    v.text((7, -5.8), 'OUTSIDE', 8)
    v.text((7, -9.6), 'E pier alike, with one box: outlet 29, 1\'-6" AFF.\nConduits in the pour, up to the attic', 8, PURPLE)
    v.done()
    sh.head(370, 860, 'PIERS BESIDE D1, IN PLAN', '1-1/2" = 1\'-0"; the W pier drawn', no='7')
    # 8 sleeves and boxes
    v = sh.view(690, 1010, 8, 0, 0)
    for x in (0, 16, 32):
        v.box(x, 0, x + 15.6, T, w=.7, fill='#e2e2e2')
        for a in (1.3, 8.45):
            v.box(x + a, 1.3, x + a + 5.85, T - 1.3, w=.5, fill='#ffffff')
    for x in (1.3, 40.45):
        v.box(x, 1.3, x + 5.85, T - 1.3, w=.5, fill=CONC_F)
        v.dot((x + 2.9, T / 2), 3.2, STEEL, STEEL)
    v.box(9.1, -2, 13.6, T + 1, c=ORANGE, w=1.2, fill='#ffe9d2')
    v.box(25.4, T - 2.8, 29.4, T, c=PURPLE, w=1.1, fill='#f3e9fb')
    v.circle((27.4, 3.0), .55, c=PURPLE, w=1.1)
    v.lead((11.4, T + .5), (6, 13), 'sleeve in an open cell', c=ORANGE, align='left')
    v.lead((27.4, T - .5), (27, 13), 'box', c=PURPLE, align='left')
    v.lead((27.4, 3.0), (24, -5), '3/4" conduit, up to the attic', c=PURPLE, align='left')
    v.lead((4.2, T / 2), (-2, -5), 'grout + bar', c=STEEL, align='left')
    v.done()
    sh.head(670, 860, 'SLEEVES, BOXES IN BLOCK, IN PLAN', '1-1/2" = 1\'-0"; the cell of a sleeve or a box carries no bar', no='8')


# ================================================================ S-502
@sheet('S-502', 'STEEL DETAILS 2', 'Roof, beams, wall heads, porch', 'AS NOTED', index='Steel details: trusses on the beam, gables, wall heads, porch', notes=[
    ('TRUSSES ON THE BEAM', ['A 1-1/2" treated plate, bolted to the beam on sill sealer, carries every truss. The tie goes from the beam\'s grout to the truss: embedded, or screwed to the beam\'s face, never to the plate alone.']),
    ('THE ROOF IS ONE PLATE', ['The plywood ties the four walls together at the top. Blocks between the trusses over walls W and E carry its edge into the plate; leave the vent path open over them (A-301).']),
    ('INSIDE WALLS', ['None carries the roof. Clips with slots let the trusses move up and down and hold the walls upright (detail 4).']),
    ('SEE', ['Plan S-201. Walls S-301, S-302. Layers A-301.'])])
def s502(sh):
    f = (1 + d.PITCH ** 2) ** .5
    u = d.deck_under
    # 1
    v = sh.view(130, 285, 8, 0, 104)
    bond(v, 88)
    v.box(0, 104, 7.25, 105.5, w=.8, fill=WOOD_F)
    v.box(0, 105.5, 18, 109, w=.8, fill=WOOD_F)
    chord(v, -10, 18, u)
    v.poly([(-10, u(-10)), (18, u(18)), (18, u(18) + .62), (-10, u(-10) + .62)], w=.6, fill=PLY_F)
    v.line((4.4, 105.5), (4.4, 98), (5.6, 98), c='#444444', w=2.6)
    v.box(3.6, 105.5, 5.2, 105.9, w=.6, fill='#444444')
    v.line((1.4, 96.5), (1.4, 109.8), w=2.2, c='#888888')
    v.line((1.4, 96.5), (2.8, 96.5), w=2.2, c='#888888')
    v.lead((1.4, 103), (21, 99), 'steel tie, every truss, set in the\ngrout or anchored to the beam')
    v.lead((4.4, 101), (21, 94), '5/8" bolt @ 24", 7" in')
    v.lead((5.2, 91), (21, 89), 'two courses of bond beam block,\n(2) #5 in each, grouted solid')
    v.lead((6.5, 104.8), (21, 104.6), 'PT 2x8 plate on sill sealer')
    v.lead((14, 107), (21, 109), 'truss, by its maker; heel 6"')
    v.lead((14, u(14) + .3), (21, 116.5), 'plywood; blocks between the\ntrusses over the plate, 1" vent gap;\nnone in the bay of the ERV ducts')
    v.done()
    sh.head(30, 34, 'TRUSS ON THE TIE BEAM', '1-1/2" = 1\'-0"; walls W, E', no='1')
    # 2
    v = sh.view(690, 330, 8, 0, 112)
    v.box(0, 100, T, 104, w=.7, fill='#e2e2e2')
    beam(v, 104, 117)
    v.box(.2, 117, 7.45, 118.5, w=.8, fill=WOOD_F)
    v.box(-12, 118.5, 20, 122, w=.8, fill=WOOD_F)
    v.box(20, 106, 21.5, 122, w=.8, fill=WOOD_F)
    v.box(-13.5, 117.8, -12, 122, w=.8, fill=WOOD_F)
    v.box(-13.5, 122, 24, 122.6, w=.6, fill=PLY_F)
    v.line((4, 118.5), (4, 111), (5.2, 111), c='#444444', w=2.6)
    v.line((1.4, 109), (1.4, 122), w=2.2, c='#888888')
    v.box(9.2, 118.5, 10.7, 122, w=.6, fill='#d8b06a')
    v.lead((15, 120), (25, 118.5), '2x4 outlooker on edge, 24" apart')
    v.lead((10, 119.5), (25, 114.5), 'block between them, nailed\nthrough the plywood')
    v.lead((4, 114), (25, 110), 'bolt 5/8" @ 24", steel tie at\nevery outlooker')
    v.lead((5, 106), (25, 105), 'sloping beam: (4) #5,\nties @ 24"')
    v.done()
    sh.head(600, 34, 'ROOF ON WALL N (AND B)', '1-1/2" = 1\'-0"; cut square to the slope', no='2')
    # 3 S gable brace
    v = sh.view(150, 730, 16, 0, 104)
    bond(v, 88)
    v.box(0, 104, 7.25, 105.5, w=.7, fill=WOOD_F)
    v.box(.5, 105.5, 2, 133, w=.7, fill=WOOD_F)
    v.box(0, 105.5, .5, 133, w=.6, fill=PLY_F)
    for y in (24, 48):
        v.box(y - .75, 105.5, y + .75, 136.5, w=.7, fill=WOOD_F)
        v.box(y - .75, 105.5, y + .75, 109, w=.7, fill='#d8b06a')
    v.box(-14, 136.5, 56, 137.2, w=.6, fill=PLY_F)
    v.box(-12.5, 133, 23.2, 136.5, w=.7, fill=WOOD_F)
    v.box(2, 105.5, 54, 107, w=.6, fill=WOOD_F)
    v.box(24.75, 133, 47.2, 136.5, w=.6, fill='#d8b06a')
    v.poly([(2, 109), (4, 107), (46.5, 130.6), (45, 133)], w=.7, fill=WOOD_F)
    v.box(T, d.CEILING, 56, d.CEILING + .62, w=.5, fill='#f4f4f4')
    v.lead((24, 120), (60, 126), '2x4 brace @ 4 ft, 45 deg or flatter,\nto a block between trusses 2 and 3')
    v.lead((40, 106.2), (60, 112), '2x4 flat along the lower chords,\n@ 4 ft, over three trusses')
    v.lead((1.2, 118), (60, 104), 'gable truss T1G, studs 16" apart;\nplywood outside, nailed to the plate')
    v.lead((30, d.CEILING + .2), (60, 95), 'gypsum: helps hold the beam\nstraight (question 7)')
    v.done()
    sh.head(30, 470, 'S GABLE, BRACED', '3/4" = 1\'-0", looking W', no='3')
    # 4 wall heads
    v = sh.view(745, 730, 8, 0, 98)
    v.box(-2.75, 92, 2.75, 101.4, w=.7, fill='#fbf5e8')
    v.box(-2.75, 101.4, 2.75, 102.9, w=.8, fill=WOOD_F)
    v.box(-2.75, 102.9, 2.75, 104.4, w=.8, fill=WOOD_F)
    v.box(-3.25, 92, -2.75, 104.2, w=.6, fill=PLY_F)
    v.box(2.75, 92, 3.25, 104.2, w=.6, fill=PLY_F)
    v.box(-10, d.CEILING, -3.3, d.CEILING + .62, w=.6, fill='#f4f4f4')
    v.box(3.3, d.CEILING, 14, d.CEILING + .62, w=.6, fill='#f4f4f4')
    v.box(-10, 105.5, 14, 109, w=.8, fill=WOOD_F)
    v.line((1, 104.4), (1, 108), w=2.2, c='#777777')
    v.line((1, 104.4), (2.4, 104.4), w=2.2, c='#777777')
    v.dot((1, 106.8), 2, '#000000', '#ffffff')
    v.line((-5.6, d.CEILING + .8), (-2.75, d.CEILING + .8), w=2, c='#777777')
    v.lead((1, 107), (17, 108), 'slotted clip, nail in the middle\nof the slot')
    v.lead((2.4, 104.7), (17, 103), '1/2" gap, mineral wool')
    v.lead((-4.6, d.CEILING + .8), (17, 98), 'ceiling clip on the plate carries the\ngypsum edge; first screw into a truss\n16" from the wall', c='#333333')
    v.done()
    sh.head(600, 470, 'HEAD OF AN INSIDE WALL', '1-1/2" = 1\'-0"; P-MID over the ceiling: note below', no='4')
    sh.notes(600, 800, 530, 100, [('P-MID ABOVE THE FLAT CEILING', ['Its studs run on, 2x6 @ 16", up to the vault, 6" S of truss 9. Living side: the owner\'s plywood, as below it. Attic side: mineral wool batts, R-23, and a 1/2" board, taped (air barrier). At the flat ceiling line a row of 2x6 blocks, sealed. The top meets a 2x6 along the vault with the same slotted clips.'])])
    # 5 porch
    P = d.PORCH
    top = P['under'] + 5.55                                           # the rafters' top at the wall; the ledger's too
    v = sh.view(110, 1085, 16, 0, 74)
    q, bolts = d.GROUTS[0], d.LEDGER_BOLTS['z']
    v.box(-T, 66, 0, q['z0'], w=.7, fill=CONC_F)                      # pier and lintel
    for zc in (q['z0'], q['z0'] + 8):
        v.box(-T, zc, 0, zc + 8, w=.6, fill='#d9d9d9')
    for zc in q['bars']:
        v.dot((-T / 2, zc), 2.4, STEEL, STEEL)
    v.box(-T, q['z1'], 0, 118, w=.7, fill=CONC_F)
    v.box(0, top - 7.25, 1.5, top, w=.8, fill=WOOD_F)
    for zc in bolts:
        v.line((-4.6, zc), (2.6, zc), w=1.8, c='#444444')
    z = lambda y: top - y * P['slope']
    D, b = P['y1'] - d.L, P['posts'][0][1] - d.L
    v.poly([(1.5, z(1.5)), (D, z(D)), (D, z(D) - 5.55), (1.5, z(1.5) - 5.55)], w=.7, fill=WOOD_F)
    v.box(b - 1.5, z(b) - 14.8, b + 1.5, z(b) - 5.55, w=.8, fill=WOOD_F)
    v.box(b - 2.75, 66, b + 2.75, z(b) - 14.8, w=.8, fill=WOOD_F)
    v.line((b - 2.75, z(b) - 11), (b - 2.75, z(b) - 20), w=2.4, c='#777777')
    v.line((2, z(0) - 5.9), (6, z(4) - 6.0), w=2.4, c='#777777')
    v.lead((-2.4, bolts[1]), (14, 115), 'ledger 2x8 PT, its top level with the rafters\'; 1/2"\nanchors @ 16", staggered, one row in each of the two\ngrouted courses; foam cut out, flashed (A-303, detail 8)', align='left')
    v.lead((4, z(4) - 6.0), (10, 84), 'hanger, each rafter', align='left')
    v.lead((b, z(b) - 9), (b + 14, 92), '(2) 2x10 PT; ties at\nrafters and post')
    v.lead((b, 70), (b + 14, 77), '6x6 PT posts, two')
    v.text((-T / 2, 120), 'RW1', 8, BLUE)
    v.text((28, z(28) + 2.2), '1 in 12', 8)
    v.done()
    sh.head(30, 850, 'PORCH ROOF', '3/4" = 1\'-0", looking W; the beam\'s W end hangs on a grouted cell of wall R', no='5')
    # 6 nook
    v = sh.view(630, 1100, 16, 0, 92)
    v.box(0, 86, T, 88, w=.6, fill='#e2e2e2')
    bond(v, 88)
    v.box(0, 104, 7.25, 105.5, w=.7, fill=WOOD_F)
    v.box(56.4, 86, 64, 104, w=.6, fill='#e2e2e2')
    beam(v, d.R_BLOCK, d.R_BEAM_TOP, 56.4)
    v.box(56.7, d.R_BEAM_TOP, 63.8, d.R_BEAM_TOP + 1.5, w=.7, fill=WOOD_F)
    chord(v, -12.5, 73, u, 7.25)
    v.box(T, 105.5, 56.4, 111, w=.7, fill=WOOD_F)
    v.box(T, d.CEILING, 56.4, d.CEILING + .6, w=.5, fill='#f4f4f4')
    v.lead((30, u(30) - 3), (76, 127), '2x8 rafters @ 24", tied\nat both ends')
    v.lead((40, 108), (76, 111), '2x6 joists: W on the plate,\nE on hangers')
    v.lead((60, 113), (76, 97), 'wall R: 13 courses, then its\npoured beam up to the rafters')
    v.done()
    sh.head(600, 920, 'NOOK ROOF', '3/4" = 1\'-0", looking N', no='6')
