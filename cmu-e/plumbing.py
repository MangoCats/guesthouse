"""P-101 to P-104: water, drains and vents, shower and hose bibb piping, everything under the slab."""
import design as d
import model as m
import plan
import services as sv
from arch import quarter
from book import sheet
from details import T, beam, course, eifs
from inside import device, studs_elev
from sheet import *                                                   # noqa: F401,F403

Q4 = '1/4" = 1\'-0"'
HOT, COLD, RET = RED, BLUE, ORANGE
KEEP = ('NEVER DRILL', ['The tie beam, a lintel, a sill course or a grouted cell (S-301, S-302). Seal every hole in an outside wall to the air barrier (A-303, G-002).'])


def key(sh, x, y, title, rows, widths, head=('NO.', 'WHAT', 'HOW')):
    return sh.table(x, y, title, list(head), rows, widths=widths)[1]


def water_plan(v):
    o = {'hot': -sv.LANE, 'ret': 0.0, 'cold': sv.LANE}
    col = {'hot': HOT, 'ret': RET, 'cold': COLD}

    def shift(pts, k):
        out = []
        for i, p in enumerate(pts):
            a, b = pts[max(i - 1, 0)], pts[min(i + 1, len(pts) - 1)]
            dx = dy = 0.0
            for q, r in ((a, p), (p, b)):
                if q == r:
                    continue
                if abs(q[0] - r[0]) > abs(q[1] - r[1]):
                    dy = k if r[0] > q[0] else -k
                else:
                    dx = -k if r[1] > q[1] else k
            out.append((p[0] + dx, p[1] + dy))
        return out
    for n in o:
        v.line(shift(sv.TRUNK, o[n]), c=col[n], w=1.5, dash=DASH if n == 'ret' else None)
    v.line(sv.COLD_MAIN, c=COLD, w=1.5)
    v.line(sv.SERVICE, c=COLD, w=2.4, dash=DASHDOT)
    drops = [((149, d.Y_WET), (138, d.Y_WET + 7.5), 'hc'), ((161.9, d.Y_WET), (138, 110), 'c'), ((113.6, d.Y_WET), (113.6, 103), 'c'), ((d.X_SIDE, 38), (d.X_SIDE, 38), 'hc')]
    for n, k, i in (('hot', HOT, 0), ('cold', COLD, 1)):              # kitchen: W off the trunk, N of P-MID; laundry: N off it, over P-LAU
        (a, b), (x, y) = sv.KIT_TEE, sv.KIT_DROP
        v.line((a + o[n], b + 1 - 2 * i), (x + 1.5 * i, b + 1 - 2 * i), (x + 1.5 * i, y), c=k, w=1)
        x, y = sv.LAU_DROP
        v.line((x + 1.5 * i, sv.TRUNK[1][1] + o[n]), (x + 1.5 * i, y), c=k, w=1)
    for p in (sv.KIT_DROP, sv.LAU_DROP):
        v.dot(p, 3, '#000000', '#ffffff')
    for p, q, k in drops:
        if k == 'hc':
            v.line((q[0], q[1] + 1), (p[0], q[1] + 1), (p[0], p[1]), c=HOT, w=1)
        v.line((q[0], q[1] - 1), (p[0] + 1.5, q[1] - 1), (p[0] + 1.5, p[1]), c=COLD, w=1)
        v.dot(p, 3, '#000000', '#ffffff')
    for i, (c, x) in enumerate(((HOT, 9.4), (COLD, 12.0))):           # on the face of wall W, behind the refrigerator
        v.line((28 + 1.5 * i, 189), (28 + 1.5 * i, 192.5 + i), (x, 192.5 + i), (x, 268 + 3 * i), c=c, w=1)
    v.line((48, 398), (18, 404), (-6, 404), c=COLD, w=.8)
    (x, y), b = sv.SERVICE[1], next(q['at'] for q in sv.HOLES if q['id'] == 'BIB-1')
    v.dot((x, y), 3, '#000000', '#ffffff')
    v.line((x, y), (b, y), (b, -6), c=COLD, w=.8)


# ================================================================ P-101
@sheet('P-101', 'PLUMBING: WATER', 'Cold, hot, hot-water return', Q4, index='Water supply: cold, hot, hot-water return', notes=[
    ('LEGEND', ['Red: hot. Blue: cold. Orange, dashed: return. Dash-dot: the service, under the ground and the slab. White dots: drops inside a stud wall. Everything else runs in the attic.']),
    ('PIPE', ['PEX-A, listed for drinking water: 1" service, 3/4" trunks, 1/2" branches, 3/8" to one faucet or toilet. No joints under the slab or inside a wall but the stub fittings.', 'Stubs and stops: set for the owner\'s 1/2" plywood (G-004).']),
    ('IN THE ATTIC', ['On the ceiling side: lying on the trusses\' lower chords, UNDER the 5-1/2" layer of wool, never above it. Beside P-MID over the ERV\'s duct EA (M-101), still under that layer. 2\'-0" and more from the eaves. Straps every 32". R-6 (1" foam) on hot and return, 1/2" foam on cold. Slope to the drops where it is easy; an air vent at the high point.']),
    ('TEST', ['Before insulation: 100 psi water, or by the code (FBC-P 312). Photographs of every wall.']), KEEP])
def p101(sh):
    v = quarter(sh)
    plan.base(v)
    water_plan(v)
    x, y = 42, 401
    tags = [((210, -32), 1), ((206, 16), 2), ((62, 340), 3), ((20, 222), 4), ((112, 172), 5), ((170, 104), 6), ((86, 60), 7), ((70, 404), 8), ((-18, 418), 9), ((166, -16), 10), ((200, 74), 11), ((48, 284), 12)]
    for p, n in tags:
        v.tag(p, n)
    for a, b in (((204, -32), (188, -32)), ((200, 16), (190, 16)), ((57, 340), (52, 340)), ((-14, 414), (-7, 406)), ((172, -13), (183, -5)), ((42, 284), (31, 282))):
        v.line(a, b, w=.4)
    plan.rooms_faint(v, skip=('KITCHEN', 'WATER HEATER', 'LAUNDRY', 'HALF BATH'))
    v.text((112, 300), 'KITCHEN', 8, '#777777', True)
    v.done()
    y = key(sh, 712, 24, 'KEY', [
        [1, 'Service, 1"', "From the residence's plan SE corner (C-101); under the slab edge 24\" below FF (KO2), sleeved"], [2, 'Riser, main shutoff', 'P-BED, at its S end, 2\'-0" AFF, behind a 12" x 16" panel in the closet; pressure reducer if over 80 psi'],
        [3, 'Trunks: hot, return, cold', 'Side by side in the attic, wall W side, to the heater'], [4, 'Kitchen drop', 'Down P-MID at its W end, out 20" AFF; then on the face of wall W behind the refrigerator and under the counter, foam, clamps'],
        [5, 'Laundry drop', 'P-LAU: washer box 43" AFF; back to back the half bath sink, 21" AFF'], [6, 'Bath drop', 'P-WET: master bath sink 21" AFF, both toilets 8" AFF'], [7, 'Shower drop', 'P-SIDE: valve 3\'-8" AFF; end of the loop (P-103)'],
        [8, 'Water heater', 'Stops, unions, expansion tank, pump, check valve (M-103)'], [9, 'Hose bibb BIB-2', 'From the heater\'s cold (P-103)'],
        [10, 'Hose bibb BIB-1', 'From the riser through wall S (P-103)'], [11, 'Cold main, 3/4"', 'Attic, over P-BED and the master bath, to the trunks'], [12, 'Kitchen sink', 'Stops hot and cold; cold stops for the refrigerator (1/4") and, capped, for the open bay under the counter (3/8", filter)']], [34, 126, 258])
    y2 = sh.table(712, 24 + y + 14, 'WATER SUPPLY FIXTURE UNITS', ['FIXTURE', 'HOT', 'COLD', 'BRANCH', 'WSFU'], [
        ['Kitchen sink', 'yes', 'yes', '1/2"', '1.4'], ['Refrigerator, counter bay', '', 'yes', '1/4", 3/8"', '1.4'], ['Washer', 'yes', 'yes', '1/2"', '1.4'], ['Half bath sink', 'yes', 'yes', '3/8"', '0.7'], ['Toilets, two', '', 'yes', '3/8"', '4.4'],
        ['Shower', 'yes', 'yes', '1/2"', '1.4'], ['Master bath sink', 'yes', 'yes', '3/8"', '0.7'], ['Hose bibbs, two', '', 'yes', '1/2"', '3.5'], ['TOTAL', '', '', '', '14.9']], widths=[160, 50, 50, 90, 60])[1]
    y = 24 + y + 14 + y2 + 20
    v = sh.view(712, 1088, 48, 0, 0)
    v.line((20, 78), (258, 78), c=HOT, w=1.6)
    v.line((258, 78), (258, 50), (20, 50), c=RET, w=1.6, dash=DASH)
    v.line((20, 50), (20, 78), c=HOT, w=1.6)
    v.box(4, 48, 36, 80, w=1, fill='#ffffff')
    v.text((20, 64), 'heater', 8)
    v.circle((62, 50), 5, w=1, fill='#ffffff')
    v.text((62, 38), 'pump, check', 8)
    for x, s in ((78, 'KITCHEN'), (138, 'WASHER\nHB SINK'), (196, 'MB SINK'), (252, 'SHOWER')):
        v.line((x, 78), (x, 92), c=HOT, w=1.2)
        v.text((x, 104 if '\n' in s else 98), s, 8)
    v.done()
    sh.head(712, y + 12, 'HOT WATER LOOP', 'not to scale; about 85 ft round')
    sh.notes(100, 878, 550, 240, [
        ('HOT WATER ON DEMAND', ['The pump starts only when someone pushes the button BT1 (kitchen) or BT2 (master bath), and stops by itself when hot water comes back (FBC-EC R403.5.1.1). Never on a clock. Hot water then waits within a few feet of every faucet; the kitchen branch is about 20 ft of 1/2" pipe. Buttons: E-103.']),
        ('WASHER BOX', ['One box, at most 10" wide, 9" high and 3-5/8" deep: quarter-turn valves with hammer arrestors, a 2" drain. Example: FIR-WMOB.']),
        ('OPEN BAY UNDER THE COUNTER', ['A provision (G-003): in it a 3/8" cold stop with a filter, capped, and a drain connection on the kitchen sink\'s tailpiece, above the trap, for a small pumped drain with an air gap, capped. Both are tested with the rest.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1135, 48)


# ================================================================ P-102
def drain_plan(v, w=(3.0, 2.0), c=GREEN):
    for pts, size in sv.DRAIN_LINES:
        v.line(pts, c='#cfd8d2', w=9)
    for pts, size in sv.DRAIN_LINES:
        v.line(pts, c=c, w=w[0] if size == 3 else w[1])


@sheet('P-102', 'PLUMBING: DRAINS, VENTS', 'Drains, vents, cleanouts, sewer', Q4, index='Drains, vents, cleanouts, building sewer', notes=[
    ('LEGEND', ['Solid green: drains, under the slab; thick 3", thin 2". Dashed green: vents, in the walls and the attic. Dash-dot: 4" building sewer. White dots: risers. CO: cleanout.']),
    ('BUILDING DRAIN', ['One straight 3" main, W under the baths and the office to the tank (C-101). It falls 1/4" per ft, 15" below FF where it leaves the block. 14 drainage fixture units; it may carry 42 (FBC-P 710.1). Positions, levels: P-104.', 'NOT FINAL: the owner\'s septic contractor sets the height at CO-1 first.']),
    ('VENTS', ['One outlet, no hole in the roof, no air admittance valve. V1 is the dry vent of the main, which wet-vents both baths (912), with one toilet upstream of it. The laundry joins downstream; V3 vents the washer and the half bath sink. The kitchen sink: a combination drain and vent (915). Vents fall back to the drains (905.2).']),
    ('TEST', ['PVC Schedule 40 DWV. 10 ft of water on it before the pour, no air (312).']), KEEP])
def p102(sh):
    v = quarter(sh)
    plan.base(v)
    drain_plan(v)
    for q in sv.VENT_LINES:
        v.line(q, c=GREEN, w=1.3, dash=DASH)
    v.line([(-30, 70), (-62, 70)], c=GREEN, w=3.5, dash=DASHDOT)
    for n in (1, 2, 4, 8, 10, 13):
        v.dot(sv._n[n], 3.4, GREEN, '#ffffff')
    v.circle((-30, 70), 4, c=GREEN, w=1.6, fill='#ffffff')
    v.dot(sv.VENT, 3.4, GREEN, '#ffffff')
    for h in sv.HEADS:
        v.line(h['drain'], c=BLUE, w=1.2, dash=DASH)
    for p, n in (((160, 196), 13), ((-30, 88), 1), ((84, 82), 2), ((172, 55), 3), ((176, 112), 4), ((156, 88), 5), ((119, 52), 6), ((148, 16), 7), ((112, 160), 8), ((44, 281), 9), ((86, -17), 10), ((-22, 416), 12), ((104, 34), 11)):
        v.tag(p, n, c=GREEN)
    v.line((-8, 412), (22, 412), c=TEAL, w=1.2, dash=DASH)
    plan.rooms_faint(v, skip=('HALF BATH', 'MASTER BATH', 'LAUNDRY', 'WATER HEATER'))
    v.done()
    h = key(sh, 712, 24, 'KEY', [
        [1, 'CO-1, two-way, to grade', 'Here the owner\'s septic contractor takes over: 4" sewer to the tank, 1/8" per ft at least'], [2, 'Main, 3"', 'Through the slab edge in a 5" sleeve (KO1, S-501 detail 4)'], [3, 'CO-2, 3"', 'End of the main, in the dry part of the bath floor; flush brass cover'],
        [4, 'Half bath toilet, 3"', 'Alone upstream of V1'], [5, 'Master bath sink, 2"', 'Down P-WET; the vent V1, 2", goes up from the same fitting'], [6, 'Master bath toilet, 3"', 'Wet vented by the main'], [7, 'Shower trap, 2"', 'Trap pit, seal, liner: A-501. Its arm is 4 ft long (8 allowed)'],
        [8, 'Washer, half bath sink, 2"', 'Down P-LAU; vent V3, 2", up into the attic to V1'], [9, 'Kitchen sink, 2"', 'Riser under the sink; 2" all the way, no vent of its own'], [10, 'Vent outlet', 'Out through the S gable, past the edge of the roof (detail)'],
        [11, 'Vents in the attic', 'V1 S and W over the bath; over the batts, hung from the trusses, falling back 1/8" per ft'], [12, 'Heater pan drain, relief pipe', 'Through wall W, open ends (M-103)'], [13, 'Condensate, blue dashes', 'Heat pumps, 3/4", in the stud walls: to the washer box and the master bath sink (M-102)']], [34, 146, 238])
    h2 = sh.table(712, 24 + h + 14, 'DRAINAGE', ['FIXTURE', 'TRAP', 'DRAIN', 'DFU', 'VENTED BY'], [
        ['Kitchen sink', '1-1/2"', '2"', '2', 'its drain (915)'], ['Washer, standpipe', '2"', '2"', '2', 'V3'], ['Half bath sink', '1-1/4"', '1-1/2"', '1', 'V3'], ['Half bath toilet', 'in it', '3"', '3', 'the main (912)'],
        ['Master bath sink', '1-1/4"', '2"', '1', 'V1'], ['Shower', '2"', '2"', '2', 'the main (912)'], ['Master bath toilet', 'in it', '3"', '3', 'the main (912)'], ['TOTAL', '', '3" main', '14', '']], widths=[140, 62, 72, 44, 112])[1]
    y = 24 + h + 14 + h2 + 24
    # vent through the gable, looking W
    e = sh.view(860, y + 235, 24, -17, 126)
    e.poly([(-19, d.roof_top(sv.VENT[0]) - 4.5), (24, d.roof_top(sv.VENT[0]) - 4.5), (24, d.roof_top(sv.VENT[0]) - 1.2), (-19, d.roof_top(sv.VENT[0]) - 1.2)], w=.8, fill='#cfd6db')
    zt = d.roof_top(sv.VENT[0])
    e.box(-2, 112, -.5, zt - 4.5, w=.6, fill=EIFS_F)
    e.box(-.5, 112, 0, zt - 4.5, w=.6, fill=PLY_F)
    e.box(0, 112, 3.5, zt - 4.5, w=.6, fill=WOOD_F)
    y0, z0 = -d.OH - 3, sv.VENT_Z[0]
    e.line((30, z0 + .7), (y0, z0), (y0, zt + 8), c=GREEN, w=7)
    e.line((30, z0 + .7), (y0, z0), (y0, zt + 8), c='#ffffff', w=5)
    e.box(-19, zt - 9, -17.4, zt - 1, w=.7, fill='#dddddd')
    e.lead((y0, zt + 7), (-34, zt + 6), 'open end, screen', align='right')
    e.lead((y0 - 1, zt - 12), (-34, zt - 14), 'PVC, painted, clamp\nto the fascia', align='right')
    e.lead((-1.2, z0 - 1.6), (-20, z0 - 13), 'sleeve, sealed', align='right')
    e.lead((16, z0 + .4), (30, z0 - 8), 'V1, 2", in the attic')
    e.lead((14, zt - 2), (28, zt + 6), 'the roof is not cut')
    e.dim((-24, zt), (-24, zt + 8), 0, '8"')
    e.done()
    sh.head(712, y, 'VENT AT THE GABLE S, LOOKING W', f'1/2" = 1\'-0"; 16 ft and more from the lot line, {fi(sv.VENT_Z[1] + d.FF_GRADE)} above grade')
    sh.notes(100, 878, 550, 240, [
        ('ORDER OF WORK', ['Dig the trenches after the fill is compacted. Lay the main dead straight from CO-1, check its fall with a level at every joint, bed it in clean sand. Risers: braced, capped, checked against strings for the inside walls (P-104).', 'Trap pit of the shower: open until the trench drain is set (A-501), then filled, treated, closed with concrete.']),
        ('AHJ TO ACCEPT', ['The wet vent (912), the combination drain and vent of the kitchen sink (915), the vent outlet through the gable (903).']),
        ('CONDENSATE', ['HP-2 and HP-3 drip into the washer\'s standpipe through an air gap, HP-1 into a wye on the tailpiece of the master bath sink, above its trap (FBC-P 314.2.1.1; the AHJ confirms it for the 9th Edition). A few gallons a day in summer: tell the septic contractor.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1145, 48)


# ================================================================ P-103
@sheet('P-103', 'SHOWER, HOSE BIBB PIPING', 'Valve, rain head, hand shower, hose bibbs', 'AS NOTED', index='Shower piping, hose bibbs', notes=[
    ('SHOWER HEAD', [f'{d.SHOWER_HEAD}, or equal: 1/2" thread, 2.5 gpm at most, about 8 lb. STRAIGHT DOWN FROM THE CEILING on an arm about 20" long, never from the wall, cut or ordered so that its bottom hangs 7\'-0" above the shower\'s edge. Level, square to the walls.',
                     'Elbow with ears, screwed up into a 2x6 between two trusses. It carries the head, not a person.']),
    ('SHOWER LINES', ['1/2" PEX in P-SIDE, no joints between the valve and the elbows. All rough-in before the backer board. The hand shower has backflow protection. Hot on the left, cold on the right.']),
    ('HOSE BIBBS', ['Brass, quarter turn, with a vacuum breaker (ASSE 1011) that lets them drain. Fastened to the BLOCK through a solid spacer in the foam, never to the EIFS. Hole through an open cell: S-301, S-302.']),
    ('FREEZE', ['Each outside line has its own stop-and-drain valve INSIDE: close it, open the bibb, open the drain port over a cup.'])])
def p103(sh):
    S = d.SHOWER
    a, b = d.Y0, d.Y_WET - d.H6
    v = sh.view(60, 562, 16, a, 0)
    studs_elev(v, 'P-SIDE', lambda y: y, a, b, lambda y: d.BEAM_TOP + .5)
    v.box(a, 29.4, b, 38.6, c=BROWN, w=.8, fill='#f3e4c4')
    v.box(S['valve'][0] - 8, 40, S['valve'][0] + 8, 47, c=BROWN, w=.8, fill='#f3e4c4')
    vy, hy = S['valve'][0], S['hand'][0]
    v.line((vy - 1.8, 108), (vy - 1.8, 45), c=HOT, w=2)
    v.line((vy + 1.8, 108), (vy + 1.8, 45), c=COLD, w=2)
    v.line((vy, 46), (vy, 60), (27.6, 60), (27.6, 108), c=PURPLE, w=2)
    v.line((vy - 2, 43), (hy, 43), c=PURPLE, w=2)
    v.line((vy + 5, 108), (vy + 5, 78), (vy - 1.8, 78), c=RET, w=1.4, dash=DASH)
    v.circle((vy, 44), 3.4, w=1.4, fill='#ffffff')
    v.dot((hy, 43), 4, PURPLE, '#ffffff')
    v.dim((a, 14), (hy, 14), 0, "12\"")
    v.dim((hy, 14), (vy, 14), 0)
    v.dim((vy, 14), (S['edge'], 14), 0)
    v.line((S['edge'], 0), (S['edge'], 84), w=.8, dash=DASH)
    v.dim((60, 0), (60, 44), 0, "3'-8\"")
    v.lead((vy + 3, 45), (64, 54), 'VALVE with diverter')
    v.lead((hy, 43), (24, 26), 'outlet of the\nhand shower')
    v.lead((27.6, 88), (64, 88), 'to the rain head, over the ceiling', c=PURPLE)
    v.lead((vy + 5, 82), (64, 78), 'return: the end of the hot loop', c='#a05000')
    v.lead((72, 34), (76, 24), '2x10 blocking', c=BROWN)
    v.text((S['edge'] + 2, 6), 'edge line', 8, align='left')
    v.done()
    sh.head(30, 34, 'WALL P-SIDE FROM THE SHOWER, FACE REMOVED', '3/4" = 1\'-0"; S at the left', no='1')
    # head section, looking N
    v = sh.view(620, 448, 24, d.X_SIDE - 8, 0)
    v.box(d.X_SIDE - 3.25, 0, d.X_SIDE + 3.25, 104.5, w=.7, fill=WOOD_F)
    v.box(d.X_BW, 0, d.X_BE, 104.5, w=.7, fill=WOOD_F)
    v.box(d.X_SIDE - 6, 105.5, d.X_BED + 6, 109, w=.7, fill=WOOD_F)
    v.box(d.X_SIDE + 3.25, d.CEILING, d.X_BW, 105.5, w=.6, fill='#f4f4f4')
    v.box(d.X_SIDE - 6, 109, d.X_BED + 6, 118, c=None, fill='#f8e3ec')
    hx, hy_, hz = S['head']
    v.line((d.X_SIDE, 44), (d.X_SIDE, 110.5), (hx, 110.5), (hx, 85), c=PURPLE, w=2)
    v.box(hx - 8, hz - .4, hx + 8, hz + 1, w=1, fill='#cccccc')
    v.box(d.X_SIDE - 3.25, -4, d.X_BE, 0, w=.7, fill=CONC_F)
    v.circle((d.X_SIDE + 3.4, 44), 2.4, w=1, fill='#ffffff')
    v.dim((hx, 0), (hx, hz), 0, "7'-0\"")
    v.dim((d.X_SIDE + 3.25, 20), (hx, 20), 0, "2'-0\"")
    v.dim((hx, 20), (d.X_BW, 20), 0)
    v.lead((hx, 108), (hx + 14, 126), '2x6 between two trusses,\nelbow with ears')
    v.lead((hx, 92), (hx + 14, 88), 'arm, seal round it')
    v.lead((hx + 6, hz), (hx + 14, 74), '16" head')
    v.text((d.X_SIDE + 16, 113), 'batts, R-38', 8, '#a03060')
    v.done()
    sh.head(590, 34, 'SECTION AT THE HEAD, LOOKING N', '1/2" = 1\'-0"', no='2')
    # hose bibb at wall S, looking W: N at the right
    v = sh.view(175, 880, 8, 0, 20)
    course(v, 8, 4)
    v.box(-1.5, 8, 0, 40, w=.5, fill=FOAM_F)
    v.box(-2, 8, -1.5, 40, w=.5, fill=EIFS_F)
    v.box(d.WALL_T, 8, d.WALL_T + 1.5, 40, w=.7, fill=WOOD_F)
    v.line((16, 8), (16, 40), c=COLD, w=3)
    v.line((16, 24.3), (-2, 23.9), c=COLD, w=2.4)
    v.box(-5.5, 22.6, -2, 25.4, w=1.1, fill='#d9b45a')
    v.poly([(-5.5, 24.4), (-8, 23), (-8, 20.6), (-6.6, 20.6), (-5.5, 22.6)], w=1.1, fill='#d9b45a')
    v.line((-4, 25.4), (-4, 27.4), w=1.4)
    v.line((-5.6, 27.4), (-2.4, 27.4), w=2)
    v.box(-1.9, 21.6, 0, 26.4, w=.8, fill=WOOD_F)
    v.box(10.4, 22.8, 13, 25.8, w=1.0, fill='#ffffff')
    v.box(14.6, 31, 17.4, 35, w=1.0, fill='#ffffff')
    v.lead((8.4, 38.6), (22, 40.5), 'end stud of P-BED: 3/4" hole,\nsteel plate on its closet side')
    v.lead((17.2, 33), (22, 35), 'main shutoff on the service')
    v.lead((12.4, 24.4), (22, 29), 'stop-and-drain valve; both behind\nthe panel in the closet')
    v.lead((4, 24), (22, 21), 'one 1-1/2" hole through an open\ncell, sealed, falls outward')
    v.lead((-1, 22), (22, 13), 'spacer: solid plastic, screwed\nto the block', align='left')
    v.lead((-5, 25), (-8, 33), 'quarter-turn\nbibb, vacuum\nbreaker', align='right')
    v.done()
    sh.head(30, 600, 'HOSE BIBB BIB-1 AND THE WATER SERVICE, LOOKING W', '1-1/2" = 1\'-0"; in wall P-BED; BIB-2 alike, in the nook', no='3')
    rows = [[h['id'], f"{h['wall']}, {fi(h['at'])} {'N' if h['wall'] == 'W' else 'E'} of K1", f"{fi(h['z'] + d.FF_GRADE)}", w, t] for h, w, t in
            ((next(q for q in sv.HOLES if q['id'] == i), w, t) for i, w, t in (('BIB-1', 'cold', 'P-BED, closet side, beside the main shutoff'), ('BIB-2', 'cold', 'nook, behind the heater\'s panel')))]
    _, h = sh.table(590, 560, 'OUTSIDE FAUCETS', ['NO.', 'WALL', 'ABOVE GRADE', 'WATER', 'STOP-AND-DRAIN VALVE'], rows, widths=[54, 134, 84, 72, 196])
    sh.notes(590, 560 + h + 24, 540, 460, [
        ('BIB-1', ['Out of wall P-BED straight through its end stud and wall S, E of the shower\'s tile: no pipe shows inside. It runs 7/8" behind the stud\'s closet side: a steel plate there, before the plywood is screwed on. The water service rises in the same stud bay.']),
        ('ORDER OF WORK', ['Mark the cells on the wall before the EIFS. Core from outside, sloping out 1/8". Pipe, sealant, spacer, then the EIFS up to the spacer with a sealant joint round it (A-303, detail 5). Bibbs last.']),
        ('SHOWER, IN ORDER', ['Blocking, valve at the depth of the finished tile (backer board, membrane, mortar, tile: about 1-1/4" in front of the stud), elbows, pressure test, photographs, wool, board, membrane, tile. Test twice: before the board and after the last screw.']),
        ('WHO CAN REACH WHAT', ['The valve is reached from the dry side: 1 ft from the edge line. The hand shower hangs on a slide bar, 3\'-6" to 5\'-10" AFF, its hose 5\'-0" long: it reaches the whole shower, also for someone who sits.'])])


# ================================================================ P-104
@sheet('P-104', 'UNDER THE SLAB', 'Pipes and conduits: positions and levels', Q4, index='Under the slab: positions and levels of pipes and conduits', notes=[
    ('NOT FINAL', ['LAY NO DRAIN AND POUR NO SLAB BEFORE THE OWNER CONFIRMS THIS SHEET: the levels hang on the drainfield\'s (C-101), and the owner\'s septic contractor gives the height at CO-1 first.']),
    ('SETTING OUT', ['Toilets: 1\'-6" from the FINISHED side wall (plywood, in the master bath too) to the middle of the drain. E and N: from K1, the SW corner of the block (S-101), to the middle of the pipe. Minus: W or S of K1.', 'Drains: the level is the INSIDE BOTTOM of the pipe, below the finished floor. Others: the middle.']),
    ('RISERS', ['The slab is the finished floor: a pipe that misses its wall means cutting polished concrete. String the inside walls (A-104) over the pipes and measure every riser again before the pour. Brace and cap them.']),
    ('COVER', ['Pipes lie in the sand, at least 3" of it between them and the slab. The main passes N of the shower\'s recess (A-501). Over the feeder 18" of ground, beside the wall too (NEC 300.5).']),
    ('ELSEWHERE', ['Vents, cleanouts, test: P-102. Sleeves and steel: S-102. Trap pit: A-501. Power: E-101. Data: E-103.'])])
def p104(sh):
    v = quarter(sh)
    plan.base(v, fix=False)
    drain_plan(v)
    w = [('WP', [(d.X_BED, -30), sv.SERVICE[1]], BLUE), ('FP', [(d.W + 30, 180), (246, 180), (246, 186)], PURPLE), ('DP', [(d.W + 30, sv.HOB['y']), (d.X_NIC, sv.HOB['y'])], TEAL)]
    v.line([(-30, 70), (-62, 70)], c=GREEN, w=3.5, dash=DASHDOT)
    off = {1: (12, -14), 2: (15, 8), 3: (15, 8), 4: (16, 10), 5: (6, -14), 6: (16, 0), 7: (-4, -15), 8: (-14, 10), 9: (0, -15), 10: (16, 6), 11: (-15, 4), 12: (-7, -15), 13: (16, 8), 14: (15, -4), 15: (0, -15), 16: (4, 15), 17: (0, 16)}
    for n, what, size, x, y, z in sv.DRAINS:
        v.dot((x, y), 2.4, '#000000', '#ffffff')
        v.text((x, y), str(n), 8, GREEN, True, d=off[n])
    rows = []
    for k, pts, c in w:
        v.line(pts, c=c, w=1.8)
        for i, p in enumerate(pts):
            q = p if i else (p[0], 0) if k == 'WP' else (d.W, p[1])
            v.dot(q, 2.4, c, '#ffffff')
            v.text(q, f'{k}{i + 1}', 8, c, True, d=(18, -6 if i == 0 else 7) if k == 'WP' else (17, 9) if i == 0 else (-16, 0) if k == 'DP' else (-2, -12) if i == 1 else (0, 12))
    v.dim((0, 100), (sv._lx, 100), 0, at=.4)
    for (x, y), w_, k in ((sv._hb, d.X_BW, 14), (sv._mb, d.X_SIDE + d.H6, -36)):
        v.dim((min(x, w_), y + k), (max(x, w_), y + k), 0, '1\'-6"')
    v.dim((18, 0), (18, 70), 0)
    v.text((-6, -8), 'K1', 8.5, RED, True)
    v.dot((0, 0), 2.6, RED, RED)
    v.box(136, 17, 148, 31, c=ORANGE, w=1, dash=DASH)
    v.lead((148, 29), (196, 34), 'trap pit 12" x 14"', c=ORANGE)
    plan.rooms_faint(v, skip=('HALF BATH', 'MASTER BATH', 'CLOSET', 'OFFICE'))
    v.done()
    _, h = sh.table(712, 24, 'DRAINS', ['NO.', 'WHAT', 'SIZE', 'E', 'N', 'BELOW FF'], [[n, t, z, fi(x, 8), fi(y, 8), fin(b, 8)] for n, t, z, x, y, b in sv.DRAINS], widths=[32, 150, 40, 74, 68, 54])
    y = 24 + h + 14
    e = {k['id']: k for k in sv.EDGE}
    _, h = sh.table(712, y, 'WATER, POWER, DATA', ['NO.', 'WHAT', 'E', 'N', 'BELOW FF'], [
        ['WP1', 'Water service 1", outside of wall S', fi(d.X_BED, 8), fi(0), fin(-e['KO2']['z'])], ['WP2', 'riser, up into P-BED', fi(d.X_BED, 8), fi(sv.SERVICE[1][1]), 'rises'],
        ['FP1', 'Feeder, 2" conduit, wall E', fi(d.W), fi(180), fin(-e['KO3']['z'])], ['FP2', 'bend, 2 ft radius', fi(246), fi(180), 'rising'], ['FP3', 'riser, into the panel', fi(246), fi(186), 'rises'],
        ['DP1', 'Data, 1-1/2" conduit, wall E', fi(d.W), fi(sv.HOB['y']), fin(-e['KO4']['z'])], ['DP2', 'riser, up into P-NIC', fi(d.X_NIC, 8), fi(sv.HOB['y']), 'rises']], widths=[44, 172, 74, 68, 60])
    y += h + 20
    sh.notes(712, y, 418, 1128 - y, [('CROSSINGS', ['Water from the S, power and data from the E pass under the slab edge; the drain passes through it. Water and drain never cross under the slab. The data conduit passes under the drains of the laundry and of the half bath toilet, 8" and more below them.'])])
    sh.notes(100, 878, 550, 240, [
        ('ORDER OF WORK', ['1. WP, FP, DP in one trench each, under the edge, backfilled and compacted. 2. The drains, tested. 3. Termite treatment, vapor retarder, every pipe taped to it. 4. Measure all risers again; the owner is there. 5. Steel, pour.']),
        ('PULL STRINGS', ['In the feeder and data conduits, both ends capped.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1135, 48)
