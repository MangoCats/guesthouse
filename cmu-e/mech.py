"""M-101 to M-103: fresh air and exhaust, heat pumps, water heater."""
import design as d
import model as m
import plan
import services as sv
from arch import quarter
from book import sheet
from details import T
from plumbing import KEEP, key
from sheet import *                                                   # noqa: F401,F403

Q4 = '1/4" = 1\'-0"'
AIR = {'OA': GREEN, 'EA': BROWN, 'SA': BLUE, 'RA': RED}


def erv(v, c='#000000'):
    v.box(*sv.ERV_BOX, c=c, w=1.1, fill='#eef3f6')
    b = sv.ERV_BOX
    v.text(((b[0] + b[2]) / 2, (b[1] + b[3]) / 2), 'ERV', 8.5, bold=True)


# ================================================================ M-101
@sheet('M-101', 'FRESH AIR, EXHAUST', 'ERV, ducts, grilles, hood and dryer vents', Q4, index='Fresh air: ERV, ducts, grilles, range hood and dryer vents', notes=[
    ('LEGEND', ['Green OA: outdoor air in. Brown EA: exhaust out. Blue SA: supply to the rooms. Red RA: air from the baths. SR: supply grille, EG: exhaust grille, both in the ceiling. T-3: makeup air for the dryer.']),
    ('AIRFLOW', ['Always on: 40 cfm in, 40 out, balanced (FBC-R M1507.4; M1507.3 asks 24 cfm, 32 if the office counts as a bedroom). BOOST: 100 cfm for 20 minutes, a timer at each bath (E-102).', 'Dampers behind the five grilles. Set and TESTED at start-up: the energy code route needs it (G-003).']),
    ('DUCTS', ['Smooth metal, joints sealed with mastic, R-8 in the attic, lying on the lower chords under the R-38. OA and EA: insulated with a jacket all the way, falling to their hoods. At the unit: 6" of flexible duct, then 2\'-0" straight.']),
    ('HOODS', ['Fresh air: bird screen, no flap. Exhaust: flap. OA to EA: 10\'-8" (10\'-0" at least, M1506). All 3\'-0" and more from windows that open.']), KEEP])
def m101(sh):
    v = quarter(sh)
    plan.base(v)
    for k, size, pts in sv.DUCTS:
        w = 6 if size == '6"' else 4
        v.line(pts, c=AIR[k], w=w + 1.6)
        v.line(pts, c='#ffffff', w=w)
    for k, size, pts in sv.DUCTS:
        v.line(pts, c=AIR[k], w=.5, dash=FINE)
    erv(v)
    for k, size, pts in sv.CLOSET_DUCTS:
        v.line(pts, c=AIR[k], w=7)
        v.line(pts, c='#ffffff', w=5.2)
        v.arrow(*((pts[0], pts[1]) if k == 'OA' else (pts[-2], pts[-1])), c=AIR[k])
    for i, x, y, t, a, b in sv.GRILLES:
        c = BLUE if i[0] == 'S' else RED
        v.box(x - 5, y - 5, x + 5, y + 5, c=c, w=1.1, fill='#ffffff')
        v.line((x - 5, y - 5), (x + 5, y + 5), c=c, w=.5)
        v.line((x - 5, y + 5), (x + 5, y - 5), c=c, w=.5)
        v.text((x, y), f'{i}, {a} cfm', 8, c, True, d={'EG-1': (0, 14), 'EG-2': (-2, -14), 'SR-2': (32, 12), 'SR-1': (0, 20)}.get(i, (0, 14)))
    v.box(96, d.Y_MID - 3.6, 110, d.Y_MID + 3.6, c=TEAL, w=1, fill='#d9eef2')
    v.text((103, d.Y_MID), 'T-3', 8, TEAL, d=(0, -13))
    for i, s, side in (('HV', 'range hood', -1), ('DV', 'dryer', -1)):
        h = next(q for q in sv.HOLES if q['id'] == i)
        v.line((14, 318 if i == 'HV' else h['at']), (14, h['at']), (-4, h['at']), c=ORANGE, w=3)
        v.text((-8, h['at']), f'{i}\n{s}', 8, ORANGE, True, d=(-22, 0))
    v.lead((d.W + 2, 20), (d.W + 9, -14), 'OA hood', c=GREEN)
    v.lead((228, -3), (250, -20), 'EA hood', c=BROWN)
    plan.rooms_faint(v, skip=('BEDROOM', 'CLOSET', 'MASTER BATH', 'OFFICE'))
    v.text((46, 30), 'OFFICE', 8, '#777777', True)
    v.done()
    h = sh.table(712, 24, 'AIR, CFM', ['GRILLE', 'ROOM', 'DUCT', 'ALWAYS', 'BOOST'], [[i, t.capitalize(), '4"', str(a), str(b)] for i, x, y, t, a, b in sv.GRILLES] + [['OA, EA', 'outside', '6"', '40', '100']], widths=[70, 130, 60, 76, 76])[1]
    y = 24 + h + 30
    # closet, looking S
    e = sh.view(748, y + 300, 32, 0, 0)
    f = lambda x: 345 - x
    x0, x1 = d.X_BED + d.H6, d.X1
    e.box(f(x1), 0, f(x0), d.CEILING, w=1.1)
    e.box(f(x1) - T, 0, f(x1), 96, w=.7, fill=BLOCK_F)
    b = sv.ERV_BOX
    e.box(f(b[2]), 72, f(b[0]), 82, w=1.1, fill='#eef3f6')
    e.text((f((b[0] + b[2]) / 2), 77), 'ERV', 8, bold=True)
    e.box(f(x1) - T - 4, 73, f(b[2]), 79, c=GREEN, w=1, fill='#ffffff')
    e.box(f(341), 84, f(224), 90, c=BROWN, w=1, fill='#ffffff')
    e.box(f(231), 73, f(225), 84, c=BROWN, w=1, fill='#ffffff')
    e.circle((f(228), 76), 3.25, c=BROWN, w=1.2, fill='#ffffff')
    for x, c in ((303, BLUE), (296, RED)):
        e.box(f(x + 3), 78 if c == BLUE else 74, f(x - 3), 104, c=c, w=1, fill='#ffffff')
    e.box(f(310), 73.5, f(293), 77.5, c=RED, w=.8, fill='#ffffff')
    for x in (b[0] + 2, b[2] - 2):
        e.line((f(x), 82), (f(x), d.CEILING), w=.6)
    e.line((f(x0), 68), (f(x1), 68), c=BROWN, w=1, dash=DASH)
    e.text((f(262), 64), 'clothes rod, shelf over it', 8, BROWN)
    e.dim((f(320), 0), (f(320), 72), 0, "6'-0\"")
    e.lead((f(303), 100), (f(292), 110), 'SA, RA up into the attic')
    e.lead((f(250), 87), (f(262), 40), 'EA back over the unit,\ndown, out at 6\'-4" AFF', c=BROWN)
    e.done()
    sh.head(712, y, 'CLOSET, LOOKING S', '3/8" = 1\'-0"; E at the left')
    y += 325
    sh.notes(712, y, 418, 1125 - y, [
        ('ERV', [f"{d.ERV['name']}, {fin(d.ERV['w'], 8)} x {fin(d.ERV['d'])} x {fin(d.ERV['h'])}, 51 lb, or equal. Hung flat from two 2x4 rails on the closet's walls, NOT from the trusses; its filter door faces down, reached from the door D8. By the owner, set by the contractor. Plug: outlet 31."]),
        ('RANGE HOOD VENT', ['6" smooth steel, 38" N along wall W in a painted cover, out through HV, 6\'-4" AFF: flapped cap. 400 cfm at most: no makeup air system needed (M1503.6).']),
        ('DRYER VENT', ['4" straight out through DV, 31" AFF: A-402.']),
        ('AIR UNDER THE DOORS', ['D4 of the half bath 3/4", D2 of the office 3/4", D3 of the laundry 1". The barn door D6 is open at its edges.'])])
    sh.notes(100, 878, 550, 240, [
        ('ORDER OF WORK', ['Ducts after the trusses, before the gypsum. Grille boxes sealed to the gypsum: G-003. Pressure test of the ducts: not required, they carry fresh air only and no heat pump air.']),
        ('NO OTHER FAN', ['Neither bath needs a fan of its own: their air leaves through EG-1 and EG-2 all day, faster on BOOST. 20 cfm continuous each is what M1507.4 asks.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1135, 48)


# ================================================================ M-102
@sheet('M-102', 'HEAT PUMPS', 'Three systems, one outdoor unit each', Q4, index='Heat pumps: heads, line sets, outdoor units, condensate', notes=[
    ('SYSTEMS', ['Three single-zone heat pumps. Each head hangs on an outside wall with its outdoor unit (ODU) right behind it: line sets under 15 ft, nothing in the attic, no pump.',
                 '6,000 BTU/h office, 6,000 bedroom, 12,000 kitchen and living: 24,000 in all. Manual J by room and Manual S confirm them BEFORE ORDERING.']),
    ('ENERGY CODE (G-003)', ['Each system at least 16.5 SEER2 and 8.2 HSPF2, no electric heat strips.']),
    ('CONDENSATE', ['By gravity through the same sleeve, 1/4" per ft, down behind the line cover to 6" above grade, 12" off the slab edge, away from the walk. Drains and vents: P-102.']),
    ('POWER', ['Three 240 V circuits (E-101); a disconnect within sight of each ODU; an outlet within 25 ft: 32, 33, 26 side (NEC 210.63).']), KEEP])
def m102(sh):
    v = quarter(sh)
    plan.base(v)
    for h in sv.HEADS:
        b, o = sv.head_box(h), sv.ODU_BOX[h['odu']]
        v.box(*b, c=TEAL, w=1.2, fill='#d9eef2')
        v.box(*o, c=TEAL, w=1.2, fill='#d9eef2')
        s = 1 if h['wall'] == 'E' else -1
        hole = next(q for q in sv.HOLES if q['id'] == 'LS-' + h['id'][-1])
        x = d.W + 4 if s == 1 else -4
        xi = d.X1 - 4 if s == 1 else d.X0 + 4
        v.line((xi, h['y']), (xi, hole['at']), (x, hole['at']), (x, (o[1] + o[3]) / 2), (o[0] if s == 1 else o[2], (o[1] + o[3]) / 2), c=ORANGE, w=1.4)
        v.lead((x, hole['at']), (x + s * 14, hole['at'] + (14 if h['id'] != 'HP-3' else 26)), hole['id'], c=ORANGE)
        v.text(((b[0] + b[2]) / 2 - s * 16, h['y']), h['id'], 8.5, TEAL, True, ang=90)
        v.text(((o[0] + o[2]) / 2, (o[1] + o[3]) / 2), h['odu'], 8, TEAL, True, ang=90, halo=False)
        v.arrow((b[0] - 4 if s == 1 else b[2] + 4, h['y'] - 14), (b[0] - 34 if s == 1 else b[2] + 34, h['y'] - 14), c=TEAL)
    for n, p in (('T1', (246 + 14, d.Y_MID + 6)), ('T2', (240, d.Y_MID - 7)), ('T3', (90, 132))):
        v.box(p[0] - 5, p[1] - 4, p[0] + 5, p[1] + 4, w=.8, fill='#fff1a8')
        v.text(p, n, 8, halo=False)
    plan.rooms_faint(v, skip=())
    v.done()
    rows = []
    for h in sv.HEADS:
        a, b, c = d.SPLITS[h['room']]
        rows.append([h['id'], h['room'].capitalize() if h['room'] != 'LIVING' else 'Kitchen, living', a, f"{fi(h['z'] - d.HEAD['h'] / 2)}", f"{b}; {h['odu']}: {c}"])
    hh = sh.table(712, 24, 'UNITS: MITSUBISHI, OR EQUAL (G-001)', ['HEAD', 'ROOM', 'BTU/H', 'BOTTOM', 'MODEL INSIDE; OUTSIDE'], rows, widths=[48, 76, 58, 66, 170])[1]
    y = 24 + hh + 24
    e = sh.view(800, y + 350, 24, d.W - 24, -14)
    e.box(d.W - T, 0, d.W, 80, w=.8, fill=BLOCK_F)
    e.box(d.W - T, 80, d.W, 96, w=.8, fill=CONC_F)
    e.box(d.W, -3, d.W + 1.5, 100, w=.4, fill=FOAM_F)
    e.box(d.W + 1.5, -3, d.W + 2, 100, w=.4, fill=EIFS_F)
    e.box(d.W - 30, -4, d.W, 0, w=.7, fill=CONC_F)
    e.box(d.W - 16, -14, d.W, -4, w=.1, fill=CONC_F)
    e.line((d.W + 2, -9), (d.W + 50, -9), w=1)
    e.line((d.W - 30, d.CEILING), (d.W - T, d.CEILING), w=1)
    h = sv.HEADS[1]
    e.box(d.X1 - 9.75, h['z'] - 6, d.X1, h['z'] + 6, c=TEAL, w=1.2, fill='#d9eef2')
    ox = d.W + d.SKIN + 6
    e.box(ox - 2, -9, ox + 13.5, -6, w=.8, fill='#cccccc')
    e.box(ox, -6, ox + d.ODU['d'], -6 + d.ODU['h'], c=TEAL, w=1.2, fill='#d9eef2')
    e.line((d.X1 - 3, 78), (d.X1, 77.5), (d.W + 4, 77), (d.W + 4, 8), (ox, 8), c=ORANGE, w=2)
    e.line((d.W + 6.5, 76), (d.W + 6.5, -3), c=BLUE, w=1, dash=DASH)
    e.text((d.X1 - 26, h['z']), h['id'], 8.5, TEAL, True)
    e.lead((d.W - 4, 77.2), (d.W + 16, 86), 'sleeve in an open cell, falls out')
    e.lead((d.W + 4, 50), (d.W + 16, 60), 'line cover, fastened to the block')
    e.lead((d.W + 6.5, 32), (d.W + 16, 38), 'condensate')
    e.lead((ox + 6, 14), (d.W + 30, 18), 'ODU on a 3" pad,\nstraps to the pad (wind)')
    e.dim((d.W + 2, 26), (ox, 26), 0, '6"')
    e.dim((d.X1 - 17, 0), (d.X1 - 17, h['z'] - 6), 0)
    e.done()
    sh.head(712, y, 'HP-2 AND ITS OUTDOOR UNIT, LOOKING N', '1/2" = 1\'-0"; the other two the same')
    y += 390
    sh.notes(712, y, 418, 1125 - y, [
        ('CONTROLLERS T1, T2, T3', ['One wireless, programmable controller for each, on a bracket 4\'-0" AFF, out of the sun and of the head\'s air (G-003).']),
        ('LOADS FOR MANUAL J', ['Two people sleep here; up to 6 share a meal in the late afternoon. Later a 24" ice maker, 2,500 BTU/h into the kitchen. Induction range, hood 400 cfm at most, vented dryer. ERV 40 cfm, 100 on boost. Kitchen and living room: vault, 7,000 cu ft in the whole house.'.replace('7,000', f'{round(m.VOLUME, -2):,.0f}')]),
        ('SIZE', [f"Heads {fin(d.HEAD['w'])} x {fin(d.HEAD['d'])} x {fin(d.HEAD['h'])} high; outdoor units {fin(d.ODU['w'])} x {fin(d.ODU['d'])} x {fin(d.ODU['h'])} high. Larger ones may not fit. 24\" clear in front of each ODU."])])
    sh.notes(100, 878, 550, 240, [
        ('WHERE THE AIR GOES', ['HP-1 hangs over the bedroom window and blows W over the foot of the bed. HP-2, beside the view window, blows the length of the living room into the kitchen, over the sofa. HP-3 blows E across the office.', 'Laundry, baths: no head. Their air follows the exhaust (M-101).']),
        ('VIEW WINDOW', ['Head and lines stay N of WV and out of the way of a roll-down screen in front of it (A-601).']),
        ('FASTEN', ['Heads: sleeve anchors into the face shells or grouted cells of the block. Never into the foam.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1135, 48)


# ================================================================ M-103
@sheet('M-103', 'WATER HEATER', 'The nook behind wall P-WH', 'AS NOTED', index='Water heater: nook, panel, pan, pump', notes=[
    ('WATER HEATER', ['Plain electric, SUPPLIED BY THE OWNER, set by the contractor: 240 V, 30 A. Drawn as a usual 50 gal tank, 21" x 59": get its data sheet before the rough-in.']),
    ('ACCESS (M1305.1)', ['The panel is screwed on, never glued or caulked. Behind the shelves\' end 30" x 30" of level floor stay clear in front of it. The shelf unit is loose: move it aside, and the heater comes out through the opening.']),
    ('PAN', ['Metal or plastic, 24" across at least, under the heater; its 1" drain leaves through PAN, 12" above grade. The pipe of the relief valve ends over the ground outside, through TP: 6" to 24" above grade, no thread at its end, never reduced (P2804.6.1).']),
    ('THE ROOM', ['Unfinished: bare block, no paint; the owner tests paint and limewash there. Lamp with a pull chain.']), KEEP])
def m103(sh):
    S = 16
    v = sh.view(80, 400, S, 0, 348)
    v.poly([(0, 348), (T, 348), (T, d.L + d.NOOK - T), (d.XN, d.L + d.NOOK - T), (d.XN, 348), (d.NOOK, 348), (d.NOOK, d.L + d.NOOK), (0, d.L + d.NOOK)], w=.8, fill=BLOCK_F)
    y = d.Y_WH
    v.box(d.X0, y - 2.25, 23, y + 2.25, w=.7, fill=WOOD_F)
    v.box(53.4, y - 2.25, d.XN, y + 2.25, w=.7, fill=WOOD_F)
    v.box(20, y - 2.9, 55.4, y - 2.35, w=1, fill=PLY_F)
    v.circle((42, 401), 10.5, w=1.2, fill='#ffffff')
    v.circle((42, 401), 12.8, w=.7, dash=DASH)
    v.text((42, 401), 'WH', 9, bold=True)
    v.box(*d.FIX['PANTRY']['box'], w=.8)
    v.text((16.6, 368), 'shelves', 8, ang=90)
    v.box(25.9, 350.5, 55.9, 380.5, c=PURPLE, w=.9, dash=DOT)
    v.text((41, 365), '30" x 30"\nclear floor', 8, PURPLE)
    v.line((32, 408), (T - 12, 412), c=TEAL, w=1.6)
    v.line((33, 396), (T - 12, 396), c=ORANGE, w=1.6)
    v.text((-6, 412), 'PAN', 8, TEAL, True, d=(-14, 0))
    v.text((-6, 396), 'TP', 8, ORANGE, True, d=(-14, 0))
    v.text((-6, 404), 'BIB-2', 8, BLUE, True, d=(-18, 0))
    v.line((36, 408), (20, 404), (T - 12, 404), c=BLUE, w=1.2)
    v.dim((23, y + 6), (53.4, y + 6), 0, '30-3/8" opening')
    v.dim((60, y + 2.25), (60, d.L + d.NOOK - T), 8)
    v.done()
    sh.head(30, 34, 'PLAN', '3/4" = 1\'-0"', no='1')
    # looking N at the panel, and with it off
    for ox, off, t, n in ((60, False, 'WALL P-WH FROM THE KITCHEN', '2'), (400, True, 'THE SAME, PANEL OFF', '3')):
        v = sh.view(ox, 960, S, d.X0, 0)
        v.box(d.X0, 0, d.XN, d.CEILING, w=1.1)
        if not off:
            v.box(20, 1, 55.4, 80, w=1.1, fill=PLY_F)
            for z in (6, 28, 52, 75):
                for x in (22, 53.4):
                    v.dot((x, z), 1.6)
            v.text((37.7, 60), 'panel: one sheet\n1/2" plywood,\nabout 30 lb,\ntwo pulls', 8, halo=False)
            for x in (30, 45):
                v.box(x - 2, 40, x + 2, 41, w=.8, fill='#777777')
            b = d.FIX['PANTRY']['box']
            for z in (6, 24, 42, 60, 72):
                v.box(b[0], z, b[2], z + 1, w=.6, fill='#dddddd')
        else:
            for a, b in ((d.X0, 9.1), (20, 21.5), (21.5, 23), (53.4, 54.9), (54.9, d.XN)):
                v.box(a, 1.5 if a < 53 else 0, b, 95, w=.6, fill=WOOD_F)
            v.box(d.X0, 95, d.XN, 96.5, w=.6, fill=WOOD_F)
            v.box(21.5, 78, 54.9, 81.5, w=.6, fill=WOOD_F)
            v.box(d.X0, 0, 23, 1.5, w=.6, fill=WOOD_F)
            v.box(31.5, 3, 52.5, 62, w=1.1, fill='#ffffff')
            v.box(29.2, 0, 54.8 - 1.5, 2.6, w=.9, fill='#dddddd')
            v.text((42, 34), 'WH, 50 gal', 8.5, bold=True)
            for x, c in ((36, HOT_), (47, BLUE)):
                v.line((x, 62), (x, 96), c=c, w=1.8)
            v.line((40.5, 96), (40.5, 70), (36, 70), c=ORANGE, w=1.4, dash=DASH)
            v.circle((40.5, 84), 2.6, w=1, fill='#ffffff')
            v.lead((40.5, 84), (64, 88), 'pump, check valve, its\ncontrol; plug: 30')
            v.lead((47, 70), (64, 74), 'stop, union, expansion\ntank on the cold', c=BLUE)
            v.lead((36, 66), (64, 60), 'stop, union on the hot', c=RED)
            v.lead((50, 1.4), (64, 10), 'pan', c=TEAL)
            v.lead((50, 20), (64, 26), "covers face the panel")
            v.dim((d.X0 + 6, 0), (d.X0 + 6, 78), 0, "6'-6\"")
        v.done()
        sh.head(ox - 30, 485, t, '3/4" = 1\'-0"', no=n)
    sh.notes(420, 60, 700, 380, [
        ('WALL P-WH', ['2x4 studs, plywood on the kitchen side. The panel covers an opening 30-3/8" wide and 6\'-6" high, with no plate on the floor: slab and polish run through level. Screws 12" apart into the studs.']),
        ('WATER LINES', ['Hot, return and cold come over the ceiling from the S and down behind the panel. The heater\'s cold also feeds the hose bibb BIB-2. Heat traps on both nipples. Hot and return: 1" foam, cold 1/2" (P-101).']),
        ('ELECTRICAL', ['Disconnect WHD on wall W, 5\'-0" AFF, within sight of the heater. Outlet 30, 4\'-0" AFF, for the pump. Both in open cells, wired from the attic (E-101).']),
        ('RECIRCULATION PUMP', ['Bronze or stainless, ECM, with a built-in thermostat that stops it when hot water comes back; started only by the buttons BT1, BT2 (E-103).']),
        ('LATER: A HEAT PUMP HEATER', ['Not in the contract. The nook holds about 85 cu ft: such a heater needs louvers in the panel or a duct. The circuit and the pan drain fit it.'])])


HOT_ = RED
