"""E-101 to E-103: power, lighting, alarms and data."""
import design as d
import links
import model as m
import plan
import services as sv
from arch import quarter
from book import sheet
from plumbing import KEEP
from sheet import *                                                   # noqa: F401,F403

Q4 = '1/4" = 1\'-0"'
V, Y = PURPLE, '#a07000'
OUT_DIR = {'W': (1, 0), 'E': (-1, 0), 'R': (1, 0), 'S': (0, 1), 'N': (0, -1), 'B': (0, -1)}      # block walls: into the room
FROM = {'W': 'W', 'E': 'E', 'S': 'S', 'N': 'N', 'R': 'R'}


def way(w, wp=False):
    """The direction from a box's face into its room (outside boxes: out)."""
    if w in OUT_DIR:
        x, y = OUT_DIR[w]
        return (-x, -y) if wp else (x, y)
    return {'N': (0, 1), 'S': (0, -1), 'E': (1, 0), 'W': (-1, 0)}[w.split()[1]]


def outlet(v, x, y, u, s, kind='duplex', tag=True):
    c = RED if kind in ('range', 'dryer') else V
    p = (x + u[0] * 4, y + u[1] * 4)
    v.line((x, y), (x + u[0] * 7, y + u[1] * 7), c=c, w=.7)
    v.circle(p, 3.0, c=c, w=1, fill='#ffffff' if kind not in ('gfci', 'wp', 'washer') else '#e5d3f5')
    if tag:
        v.text(p, s, 8, c, True, d=(u[0] * (7 + 3.2 * len(s)) + 0, u[1] * 12))


# ================================================================ E-101
KIND = {1: 'GF', 2: 'GF', 5: 'LK', 6: 'GF', 9: 'GF', 10: 'GF', 13: 'DF', 14: 'DF', 15: 'DF', 16: 'DF', 17: 'DF', 18: 'GF', 19: 'AF', 20: 'AF', 21: 'AF', 22: 'AF', 23: 'AF', 24: 'AF', 25: 'AF', 26: 'GF', 27: 'DF'}


@sheet('E-101', 'POWER', 'Panel, outlets, circuits', Q4, index='Power: panel, outlets, circuits, load', notes=[
    ('LEGEND', ['Circle with a line: outlet, its number (table). Shaded: GFCI. Red: 240 V. Square: fixed connection. Black box: panel; dashed: its clear space, 30" x 36" (NEC 110.26). Lights: E-102. Data, alarms: E-103.']),
    ('WIRING', ['From the panel up P-MID into the attic, over the ERV\'s duct, on webs and boards, 1-1/2" and more below the roof plywood (R803.3), then down. Stud walls: cable. BLOCK WALLS: 1/2" or 3/4" ENT from the attic through a sleeve set in the tie beam before it is filled, down the open cell to a deep masonry box, laid with the block (S-301, S-302). Nothing in the slab but the feeder.']),
    ('PROTECTION (NEC 2023)', ['Breaker types: GF GFCI, AF AFCI, DF both in one. LK: plain, with a lock-off device that stays on it, the heater\'s disconnect (422.31(B), 110.25).', 'GFCI: baths, kitchen with its 240 V, laundry, outdoors, heat pumps (210.8). AFCI: 120 V in the living spaces, kitchen, laundry, closets (210.12). Tamper-resistant everywhere (406.12). Outside: weather-resistant, covers that close over a plug.']),
    ('PLYWOOD', ['The owner\'s 1/2" plywood goes on after the rough inspections: set the boxes of stud walls for it (G-004).']), KEEP])
def e101(sh):
    v = quarter(sh)
    plan.base(v)
    P = sv.PANEL
    v.box(P['x'] + P['w'] / 2 - 30, d.Y_MID + d.H6, P['x'] + P['w'] / 2, d.Y_MID + d.H6 + 36, c='#000000', w=.7, dash=DASH)
    v.box(P['x'] - 7.2, d.Y_MID - 2.6, P['x'] + 7.2, d.Y_MID + 3.2, w=1, fill='#000000')
    v.text((P['x'], d.Y_MID + 18), 'PANEL\n125 A', 8, bold=True, d=(0, 0))
    v.line([(d.W + 38, 180), (P['x'], 180), (P['x'], 184)], c=V, w=1.8, dash=DASHDOT)
    v.text((262, 161), 'feeder, under the slab (P-104)', 8, V)
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if no == 35 and z > sv.NICHE_Z[0]:                            # six, one over the other
            continue
        if no != 36:                                                  # over 27, in the same cell
            outlet(v, x + (14 if no == 32 else 0), y, way(w, k == 'wp'), str(no), k)      # 32: drawn beside AC1, it stands under it
        else:
            v.text((x, y), '+36', 8, V, True, d=(-14, 12))
    for i, x, y, w, z, c, what in sv.FIXED:
        s = way(w, i.startswith(('AC', 'ED')))
        p = (x + s[0] * 3.5, y + s[1] * 3.5)
        v.box(p[0] - 3.5, p[1] - 3.5, p[0] + 3.5, p[1] + 3.5, c=RED, w=1, fill='#ffffff')
        v.text(p, i, 8, RED, True, d=(6, 13) if i == 'WHB' else (-15, 0) if i == 'VS' else (s[0] * (9 + 3.2 * len(i)), 14 * s[1]))
    plan.rooms_faint(v, skip=('WATER HEATER',))
    v.done()
    who = {}
    for no, *_r in sv.OUTLETS:
        if str(no) not in who.setdefault(_r[4], []):
            who[_r[4]].append(str(no))
    for i, x, y, w, z, c, what in sv.FIXED:
        who.setdefault(c, []).append(i)
    rows = []
    for n, (t, a, poles, awg) in sv.CIRCUITS.items():
        rows.append([f'{n}-{n + 2}' if poles == 2 else str(n), t, f"{a} A{' 2P' if poles == 2 else ''}, #{awg}", KIND[n], ', '.join(who.get(n, ['E-102']))])
    h = sh.table(712, 24, 'PANEL: 125 A MAIN, 40 SPACES', ['CKT', 'LOAD', 'BREAKER', 'TYPE', 'OUTLETS'], rows, widths=[48, 126, 86, 46, 112])[1]
    y = 24 + h + 16
    ed = next(q[4] for q in sv.FIXED if q[0] == 'ED')
    sh.notes(712, y, 418, 1128 - y, [
        ('SERVICE', [f'Feeder from the residence\'s panel: out at its plan SE corner, underground, 24" deep, by the route still to be mapped (C-101), to the EMERGENCY DISCONNECT (ED) on wall E, {fi(ed + d.FF_GRADE)} above grade, marked as 225.41 asks; 30" x 36" clear in front of it. Then under the slab edge and up into the panel. Neutral and ground separate. Type 2 surge protector in the panel (225.42).']),
        ('LOAD (220.82), ABOUT', ['General 950 SF x 3 VA and three 1,500 VA circuits 7.4 kVA; range 8.4, dryer 5.6, heater 4.5, other 1.5: 27.4 kVA, of it 10 + 40% of the rest = 17.0. Heat pumps, each at its highest input, 1.8 + 1.8 + 2.1 = 5.7. Together 22.7 kVA, 95 A. The electrician checks it with the real units, and the residence\'s service with it.'])])
    # outlet heights
    out = {no: z for no, x, y_, w, z, c, k in sv.OUTLETS if k == 'wp'}
    z6 = fi(next(z for no, x, y_, w, z, *_ in sv.OUTLETS if no == 6))
    fix = [[i, f"{fi(z)}", what] for i, x, y_, w, z, c, what in sv.FIXED]
    sh.notes(100, 878, 270, 250, [('HEIGHTS (AFF)', [f'All outlets 1\'-6" but: 8, 10, 18, 21: 3\'-8". 6, over the dryer: {z6}. 22: 3\'-4". 7, 17, 30: 4\'-0". 20 (range): 6". 35, in the niche, one in the middle of each space under, between and over the shelves: {", ".join(fi(z, 8) for z in sv.NICHE_Z)}. 36: 6\'-8", a provision (G-003). There is no 1, 14, 31, 33. Outside: 32 {fi(out[32])}; 34 {fi(out[34])}, in the course over the counter of W1.', 'Fixed: RH hood 5\'-10"; WHB, cable box of the heater, 5\'-0"; AC1 to AC3 3\'-0"; ED 3\'-9"; VS, the ERV\'s switch, 8\'-2", over the dropped ceiling, beside the hatch.'])])
    sh.notes(390, 878, 270, 250, [('WHERE THEY COUNT', ['Kitchen: 18, 21, 22 at counter height (210.52(C)); 19 in the open bay under the counter. Living, bedroom, office: no point of a wall over 6 ft from an outlet (210.52(A)); Bedroom: 13 to 15 and 15 to 16 under 12 ft of wall. Outside (210.52(E)): 34 in front, 32 behind, for ODU-1, 2, 3 too (210.63).', 'On block walls the numbers are cells: place them from S-301, S-302.']), ('AC1 AND 32', ['One sleeve, one cell, one 3/4" ENT for both: through the deep box behind AC1, down to 32.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1135, 48)


# ================================================================ E-102
@sheet('E-102', 'LIGHTING', 'Lights, switches', Q4, index='Lighting: lights and switches', notes=[
    ('LEGEND', ['Round: 11" surface light on the ceiling, small in the closet; dashed: in the attic. Bar: 24" light over a sink. Letters: the switch of each light. $ in a box: switches, 4\'-0" AFF. 3: three-way.']),
    ('LIGHTS', ['All LED, 45 lumens per watt at least (FBC-EC R404.1), all set to 3000 K, dimmable. Surface boxes only: no can lights through the gypsum. In the vault the boxes sit flat on the slope.']),
    ('THREE-WAY', ['a (kitchen): at the entry D1 and E of D3. b (living): at D1 and E of D5, on the living room\'s side: 6" from the bedroom\'s door, two steps from the half bath\'s. d (laundry): at both of its doors. The rest: one switch.']),
    ('BOOST', ['A timer for the ERV\'s high speed (M-101) in its own box under $f and under $gh, 3\'-6" AFF: Panasonic FV-SWLV1060, 18/4 cable.']),
    ('REQUIRED (NEC 210.70)', ['Every room, both baths, the laundry and the outside door have a switched light. The heater\'s nook: a lamp with a pull chain, W1; the attic another, T1, over its access hatch.'])])
def e102(sh):
    v = quarter(sh)
    plan.base(v)
    for i, x, y, k, s in sv.LIGHTS:
        if k == 'bar':
            b = (x, y - 12, x + 4, y + 12) if i == 'H1' else (x - 12, y - 4, x + 12, y)
            v.box(*b, c=Y, w=1.1, fill='#fff1a8')
            v.link(*b, links.URL['LIGHT_BAR'])
            v.text(((b[0] + b[2]) / 2, (b[1] + b[3]) / 2), f'{i} {s}', 8, Y, True, d=(18, 0) if i == 'H1' else (0, -12))
        elif k == 'wall':
            v.box(x - 5.5, d.L + d.SKIN, x + 5.5, d.L + d.SKIN + 4, c=Y, w=1.1, fill='#fff1a8')
            v.link(x - 5.5, d.L + d.SKIN, x + 5.5, d.L + d.SKIN + 4, links.URL['LIGHT_ROUND'])
            v.text((x, d.L + 8), f'{i} {s}', 8, Y, True, d=(0, 9))
        else:
            v.circle((x, y), 3.75 if k == 'small' else 5.5, c=Y, w=1.1, fill='#ffffff' if k == 'attic' else '#fff1a8', **({'dash': DASH} if k == 'attic' else {}))
            if k == 'round':
                v.link(x - 5.5, y - 5.5, x + 5.5, y + 5.5, links.URL['LIGHT_ROUND'])
            v.text((x, y), f'{i} {s}'.strip(), 8, Y, True, d=(0, -12 if k == 'small' else -15))
    three = 'abd'
    for x, y, w, s in sv.SWITCHES:
        u = way(w)
        t = '$' + ''.join(c + ('3' if c in three else '') for c in s)
        n = 3.6 * len(t) + 3
        q = (x + u[0] * (n / 1.5 + 2), y + u[1] * 7)
        v.box(q[0] - n / 1.5, q[1] - 4.4, q[0] + n / 1.5, q[1] + 4.4, c=Y, w=.8, fill='#ffffff')
        v.text(q, t, 8, '#5f4300', True, halo=False)
    plan.rooms_faint(v, skip=('WATER HEATER', 'HALF BATH', 'MASTER BATH', 'LAUNDRY', 'KITCHEN', 'BEDROOM', 'CLOSET'))
    v.text((112, 262), 'KITCHEN', 8, '#777777', True)
    v.text((268, 108), 'BEDROOM', 8, '#777777', True)
    v.done()
    where = {'a': 'Kitchen', 'b': 'Living', 'c': 'Entry, outside', 'd': 'Laundry', 'e': 'Office', 'f': 'Half bath', 'g': 'Master bath', 'h': 'Shower', 'i': 'Bedroom', 'j': 'Closet', '': 'Heater nook; attic'}
    by = {}
    for i, x, y, k, s in sv.LIGHTS:
        by.setdefault(s, []).append(i)
    at = {'a': 'D1; D3', 'b': 'D1; E of D5', 'c': 'D1', 'd': 'D2; D3', 'e': 'D2', 'f': 'D4, inside', 'g': 'D6, inside', 'h': 'D6, inside', 'i': 'D5, inside', 'j': 'D5, inside', '': 'pull chains'}
    h = sh.table(712, 24, 'SWITCHES', ['', 'ROOM', 'LIGHTS', 'SWITCH AT'], [['$' + s if s else '-', where[s], ', '.join(by[s]), at[s]] for s in where], widths=[34, 100, 144, 140])[1]
    y = 24 + h + 14
    n = sum(1 for q in sv.LIGHTS if q[3] == 'round')
    h = sh.table(712, y, 'LIGHTS', ['TYPE', 'EXAMPLE, OR EQUAL', 'HOW MANY', 'LUMENS'], [['Round, wet-listed', d.LIGHT_ROUND + ', 11", 3-5/8" deep', f'{n} + Xd', '1,000'], ['Small round, closed lens', 'Surface LED disk, 7-1/2" across at most, 1-1/2" deep', '2', '800'], ['Bar', d.LIGHT_BAR, '2', '1,690']], widths=[106, 182, 72, 58])[1]
    y += h + 20
    sh.notes(712, y, 418, 1128 - y, [
        ('C1, C2, CLOSET', ['One behind the middle of each opening, D7 and D8, 1\'-10" N of the back wall\'s face: 6" clear of the shelf and of what stands on it (410.16(C)).']),
        ('K AND L', ['Switch apart: one side of the big room can be dark while the other is lit.']),
        ('XD, ENTRY', ['On wall N, W of the door, at the lock\'s side, 6\'-0" over FF, over the switches, its box in the same poured pier: the open door does not hide it; the mounting block goes in with the foam (A-303). It is the light of the outside door (210.70(A)(2)); none in the porch soffit.']),
        ('M3, SHOWER', ['Listed for WET locations (410.10(D)), its box sealed to the gypsum. The bars H1 and M1: middle 6\'-8" AFF over the sinks.'])])
    sh.notes(100, 878, 550, 240, [
        ('BOXES IN THE CEILING', ['Between two trusses on a bar hanger, airtight, sealed to the gypsum; wiring above them, stapled to the trusses; the lower batts are split round wires and cut close round boxes (A-105). Circuits 23 and 24 (E-101).']),
        ('LAY OUT ON THE SITE', ['Mark all lights on the floor with the owner before the gypsum, shift them up to 6" to stand clear of truss chords, keep each row straight.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1135, 48)


# ================================================================ E-103
@sheet('E-103', 'ALARMS, DATA', 'Smoke and CO alarms, data, pump buttons', Q4, index='Smoke and CO alarms, data, hot water buttons', notes=[
    ('LEGEND', ['S: alarm. Diamond: data jack. PB: pull box. Blue: data cables, in the attic. Dash-dot: data conduit under the slab. Green: hot water buttons.']),
    ('ALARMS', ['Hardwired on circuit 24, battery backup, interconnected, photoelectric (FBC-R R314). On the ceiling, 3\'-0" and more from a head, a grille and a bath door, 10\'-0" from the range. S1 in the vault: 28" from the ridge, 4" to 6" under it.', 'CO is not required in an all-electric house without a garage (R315): S1 and S2 have it all the same.']),
    ('DATA CONDUIT', ['1-1/2" PVC from the residence\'s plan SE corner (C-101), 24" deep, beside the feeder where the two run together, under the slab edge (KO4, S-102) into P-NIC, the wall behind the office\'s niche. Sweeps; a pull tape left in.']),
    ('CABLES', ['Cat 6, solid copper, indoor and outdoor rated, in one run each from the niche. 12" from power where side by side.'])])
def e103(sh):
    v = quarter(sh)
    plan.base(v)
    hub = (d.X_NIC, sv.HOB['y'])
    v.line([(d.W + 38, hub[1]), hub], c=TEAL, w=1.8, dash=DASHDOT)
    for i, x, y, z, t in sv.DATA[1:]:
        v.line([hub, (x, y)] if i == 'J2' else [hub, (hub[0], 150), (x, 150), (x, y)], c=BLUE, w=.7, dash=DOT)
    for i, x, y, t in sv.EAVES:
        run = 158 if y > 100 else 30
        if i == 'J8':                                                 # N over the living room, then E: the ERV's fresh air comes in through the eave at wall E
            v.line([hub, (hub[0], run), (318, run), (318, 342), (x, 342), (x, y)], c=BLUE, w=.5, dash=DOT)
            continue
        v.line([hub, (hub[0], run), (x, run), (x, y)], c=BLUE, w=.5, dash=DOT)
    for i, x, y, z, t in sv.DATA:
        v.poly([(x, y - 5), (x + 5, y), (x, y + 5), (x - 5, y)], c=BLUE, w=1, fill='#ffffff')
        v.text((x, y), i, 8, BLUE, True, d={'J1': (-15, 10), 'J2': (-14, 0)}.get(i, (0, 14 if i != 'J4' else -14)))
    for i, x, y, t in sv.EAVES:
        v.box(x - 4, y - 4, x + 4, y + 4, c=BLUE, w=1, fill='#ffffff')
        v.text((x, y), i, 8, BLUE, True, d=(-16, 0) if x < 100 else (16, 0))
    x, y, q = sv.HOB['x'], sv.HOB['y'], d.NICHE
    v.box(x - q['deep'], q['at'], x, q['at'] + q['ro'], c=BROWN, w=.7, dash=DASH)
    v.box(x - 1, y - 6, x + 3.25, y + 6, c=TEAL, w=1.2, fill='#d9eef2')
    v.text((x, y), 'PB', 8, TEAL, True, d=(18, -9))
    for i, x, y, t in sv.ALARMS:
        v.circle((x, y), 6, c=RED, w=1.2, fill='#ffffff')
        v.text((x, y), 'S', 8, RED, True, halo=False)
        v.text((x, y), i, 8, RED, True, d=(17, 0))
    for i, x, y, z in sv.PUMP_BUTTONS:
        u = (0, 1) if i == 'BT1' else (-1, 0)
        v.dot((x + u[0] * 4, y + u[1] * 4), 3.6, GREEN, GREEN)
        v.text((x + u[0] * 4, y + u[1] * 4), i, 8, GREEN, True, d=(0, 12))
    plan.rooms_faint(v, skip=('CLOSET', 'WATER HEATER', 'MASTER BATH', 'OFFICE'))
    v.text((56, 60), 'OFFICE', 8, '#777777', True)
    v.done()
    h = sh.table(712, 24, 'ALARMS', ['NO.', 'WHERE, WHAT', 'HEIGHT'], [[i, t.capitalize().replace('co', 'CO'), 'ceiling, ' + fi(d.vault(x) if y > d.Y_MID else d.CEILING, 4)] for i, x, y, t in sv.ALARMS], widths=[40, 200, 178])[1]
    y = 24 + h + 14
    rows = [[i, t[0].upper() + t[1:], f'{fi(z)} AFF' if z else 'ceiling box, for a Wi-Fi point'] for i, x, y_, z, t in sv.DATA] + [[i, 'Eave: ' + t, 'box in the soffit, weatherproof cover'] for i, x, y_, t in sv.EAVES]
    h = sh.table(712, y, 'DATA', ['NO.', 'WHERE', 'BOX'], rows, widths=[40, 200, 178])[1]
    y += h + 20
    sh.notes(712, y, 418, 1128 - y, [
        ('NETWORK NICHE', [f'In the office, in wall P-SIDE behind the door D2: {fin(d.NICHE["ro"])} wide, 6\'-8" high, {fin(d.X_NIC - d.X_SIDE, 4)} deep, five shelves (A-403). At its back, in wall P-NIC: plate J1 with ten jacks, 3\'-6" AFF, and the outlets 35: six duplexes on circuit 25, one over the other, in the middle of each space between floor, shelves and head (E-101). Under the lowest shelf the pull box PB, 12" x 12" x 4", 16" AFF, flush, screwed cover. Close the door D2 to reach all of it. Every run starts here: up in P-NIC, over into the stud bay of P-OFF beside it, up into the attic, clear of the condensate pipe of HP-3.']),
        ('EAVES J6 TO J10', ['A provision (G-003): 3/4" flexible conduit from the attic, sealed at the ceiling line, cable, box with its cover, both ends on jacks, tested.']),
        ('HOT WATER BUTTONS', ['BT1 beside the laundry door, kitchen side, and BT2 in the master bath, under the switches, 3\'-6" AFF. A push on either starts the pump (P-101); it stops by itself. Low-voltage cable through the attic to the pump\'s control in the heater nook. Wireless buttons: ask the owner; then no cable.'])])
    sh.notes(100, 878, 550, 240, [
        ('ROOM IN THE CONDUIT', ['A provision (G-003): beside its data cable the conduit keeps room for two more cables to the residence. Leave the pull tape in it.']),
        ('TEST', ['Alarms: one pressed, all sound. Data: certified Cat 6, a printout for each run. Tape labels on both ends of every cable.'])])
    sh.north(1050, 1080)
    sh.bar(100, 1135, 48)
