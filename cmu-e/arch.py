"""A-101 to A-106, A-201, A-202, A-301 to A-303: plans, elevations, sections, outside details."""
import math

import design as d
import links
import model as m
import plan
import services as sv
from book import sheet
from sheet import *                                                   # noqa: F401,F403

Q4 = '1/4" = 1\'-0"'


def quarter(sh, ox=112, oy=800):
    return sh.view(ox, oy, 48)


def outer_dims(v, off=30.0, walls='WBRNES'):
    for w in m.WALLS:
        if w.name in walls:
            v.dim(w.a, w.b, off, f'{w.name}  {fi(w.L)}')


NAMES = {1: 'Refrigerator', 2: 'Range, 24" induction', 3: 'Range hood', 4: 'Hood cover, pine shelf', 5: 'Counter, 30"', 6: 'Kitchen sink, faucet', 7: 'Work table, 24"',
         8: 'Work table, 60"', 9: 'Wire shelving, loose, two', 10: 'Window counter, outside', 11: 'Water heater', 12: 'Dryer, pedestal', 13: 'Washer, pedestal', 14: 'Half bath sink, faucet',
         15: 'Toilets, with seats', 16: 'Master bath sink, faucet', 17: 'Linen shelves', 18: 'Shower: valve, hand shower, rain head', 19: 'Shower trench drain',
         20: 'Hose bibbs, two', 21: 'Heat pump heads, three', 22: 'Outdoor units, three', 23: 'ERV (fresh air unit)', 24: 'Network niche: shelves', 25: 'Closet: shelf and rod'}

def room_dims(v):
    """The clear room dimensions, measured on the model."""
    boxes = [b for p in d.PARTITIONS for b in m.solids(p)]
    for p in d.PARTITIONS:                                            # doorways count as wall
        boxes.append(p['box'])
    for (x, y), a, at in d.SPANS:
        lo = [d.X0 if a == 0 else (d.Y0)]
        hi = [d.X1 if a == 0 else (d.Y1 if x > d.XN else d.YN)]
        if a == 0 and y > d.Y1:
            hi = [d.XN]
        for x0, y0, x1, y1 in boxes:
            if a == 0 and y0 < y < y1:
                (lo if x1 <= x else hi).append(x1 if x1 <= x else x0)
            if a == 90 and x0 < x < x1:
                (lo if y1 <= y else hi).append(y1 if y1 <= y else y0)
        p, q = max(lo), min(hi)
        if a == 0:
            v.dim((p, y), (q, y), 0, at=at)
        else:
            v.dim((x, p), (x, q), 0, at=at)


# tags of the fixtures on A-101: id -> where the number stands
TAGS = {'REF': (26, 212), 'CTR': (14, 245), 'SINK': (28, 293), 'RANGE': (19.6, 318), 'TBL': (19.6, 343), 'PANTRY': (32, 366), 'TABLE': (116, 340), 'SHELVES': (117.6, 198),
        'WH': (38, 404), 'DRYER': (28, 165), 'WASHER': (103, 165), 'HB SINK': (140, 172), 'HB WC': (162.8, 121), 'LINEN': (120, 120), 'MB WC': (119.1, 72), 'MB SINK': (149, 84)}


@sheet('A-101', 'FLOOR PLAN', 'Rooms, clear dimensions, marks', Q4, index='Floor plan: rooms, dimensions, window and door marks', notes=[
    ('LEGEND', ['Grey: block. Tan: concrete poured with the wall. Pink: 1-1/2" foam. Dark grey: EIFS coats. Light brown: stud walls.',
                'Green: clear room dimensions, finish to finish: bare block, plywood on studs. A doorway counts as wall.',
                'Dash-dot: roof edge above.']),
    ('FLOOR AREA', [f"{m.AREAS['eifs']:.1f} SF, to the outside of the walls (EIFS). {m.AREAS['block']:.1f} SF to the block's outside face, {m.AREAS['inside']:.1f} SF inside the block.",
                    'Limit: 950 SF (RA-26-01, G-001).']),
    ('CEILINGS', [f"Flat at {fi(d.CEILING)} S of the wall P-MID. Vaulted over the kitchen and living room: {fi(d.CEILING)} at walls W and E, {fi(d.vault(d.RIDGE_X))} under the ridge. Half bath: {fi(d.LOW_CEILING)}, the ERV over it (A-105)."]),
    ('WHERE TO LOOK', ['Blue marks: windows and outside doors, sizes and types on A-601; inside doors D2 to D8, A-104.', 'Block layout: A-102. Corner points: S-101. Finishes, paint: A-602. Fixtures: A-603.',
                       'ESCAPE: the bedroom window (R310).', 'Inside plywood and other work by the owner: G-004.'])])
def a101(sh):
    v = quarter(sh)
    plan.roof_edge(v)
    plan.porch(v)
    plan.skin(v)
    plan.block(v)
    for p in d.POURS:
        if p['z0']:
            continue
        w = m.W[p['wall']]
        v.poly([w.at(p['s0']), w.at(p['s1']), w.at(p['s1'], d.WALL_T), w.at(p['s0'], d.WALL_T)], w=.6, fill=CONC_F)
    plan.openings(v)
    plan.studs(v)
    plan.doors(v)
    plan.fixtures(v)
    plan.closet(v)
    for o in (m.OPEN[k] for k in d.BRACKETS):
        v.box(o['a'][0], d.L + d.SKIN, o['b'][0], d.L + 18, w=.6, fill='#ffffff')
    for h in sv.HEADS:
        v.box(*sv.head_box(h), w=.5, dash=FINE)
    for k, b in sv.ODU_BOX.items():
        v.box(*b, w=.6, fill='#ffffff')
    v.box(*sv.ERV_BOX, w=.5, dash=FINE)
    room_dims(v)
    v.dim((d.X_SIDE + d.H6, 59.5), (sv._mb[0], 59.5), 0)                    # the toilets, from the finished side walls
    v.dim((sv._hb[0], 133), (d.X_BW, 133), 0)
    plan.names(v)
    outer_dims(v, 32)
    v.dim((0, -58), (d.W, -58), 0, f'{fi(d.W)} block; {fi(d.W + 2 * d.SKIN)} finished')
    v.dim((-62, 0), (-62, d.L + d.NOOK), 0, f'{fi(d.L + d.NOOK)} block; {fi(d.L + d.NOOK + 2 * d.SKIN)} finished')
    for f in d.FIXTURES:
        if f['id'] in TAGS and f['no']:
            v.tag(TAGS[f['id']], f['no'], c=BROWN)
    for p, n in (((36, 326), 3), ((36, 343), 4), ((90, 370), 10), ((108, 34), 18), ((130, 23.5), 19), ((-24, 404), 20), ((200, -12), 20), ((217.7, 62), 21), ((208.75, 216), 21), ((66.75, 124), 21),
                 ((228, -16), 22), ((368, 217), 22), ((76, -16), 22), ((176.5, 121), 23), ((88, 120), 24), ((333, 20), 25)):
        v.tag(p, n, c=BROWN)
    for o in d.OPENINGS:
        w = m.W[o['wall']]
        v.tag(w.at(o['s'] + o['w'] / 2, d.WALL_T / 2 if o['mark'] != 'RW1' else -18), o['mark'], r=11)      # RW1 is over the entry
    for o in d.DOORS:
        v.tag((o['mid'], o['c']) if o['ew'] else (o['c'], o['mid']), o['mark'], r=11)
    v.text((d.W - 12, 96), 'ESCAPE', bold=True, c=RED, align='right')
    x, y = d.PORCH['x1'], d.L + 36
    v.text((150, d.L + 50), 'PORCH', 8.5, bold=True)
    sh.north(1080, 70)
    sh.bar(850, 1120, 48)
    sh.table(742, 108, 'FIXTURES (A-603)', ['NO.', 'ITEM'], [[k, s] for k, s in NAMES.items()], width=380, pages={(i, 1): links.BY_NO.get(k) for i, k in enumerate(NAMES)})
    y = 640
    rows = [[r['name'].capitalize(), f"{m.ROOM_SF[r['name']]:.0f}"] for r in d.ROOMS if r['box']]
    sh.table(742, y, 'ROOMS, CLEAR', ['ROOM', 'SF'], rows, width=380)
    sh.notes(742, 870, 390, 230, [('HOW THE HOUSE WORKS', [
        f'The front door opens into the living room; the kitchen line stands on wall W, with work space at both sides of the range. In front of it {fi(m.aisle("CTR", "SHELVES"), 1)} are free at the counter, {fi(m.aisle("TBL", "TABLE"), 8)} between the tables (A-404).',
        'The office is behind two walls and the laundry, away from the living room.',
        'WV, the large E window, is the view from the sofa, the round table and the kitchen.',
        'A 5\'-0" circle turns in the master bath, over the shower\'s edge: the floor has no step (A-501).'])])
    v.circle(d.SHOWER['circle'], 30, c=PURPLE, w=.5, dash=DOT)
    v.done()


# ================================================================ A-102 masonry plan
def course_plan(v, c):
    """Course c (0: the first) of every wall, block by block."""
    plan.skin(v)
    v.poly(m.OUT, c=None, fill='#ffffff')
    v.poly(m.INNER, c=None, fill='#ffffff')
    for w in m.WALLS:
        for q0, q1 in m.COURSES[w.name][c][2]:
            a, b = q0 + (d.JOINT / 2 if q0 > 0 else 0), q1 - (d.JOINT / 2 if q1 < w.L else 0)
            v.poly([w.at(a), w.at(b), w.at(b, d.WALL_T), w.at(a, d.WALL_T)], w=.5, fill=BLOCK_F if q1 - q0 > 8 else '#bcd8ee')
        for p in d.POURS:
            q = [(p['s0'], p['s1'])] if p['wall'] == w.name and p['z0'] <= 8 * c < p['z1'] else []
            if q:
                a, b = min(k[0] for k in q) + .2, max(k[1] for k in q) - .2
                v.poly([w.at(a), w.at(b), w.at(b, d.WALL_T), w.at(a, d.WALL_T)], w=.6, fill=CONC_F)


@sheet('A-102', 'MASONRY PLAN', 'Block layout, courses 1 and 2', '3/16" = 1\'-0"', index='Masonry plan: block layout, courses 1 and 2', notes=[
    ('LEGEND', ['Grey: whole block 8x8x16 (actual 7-5/8 x 7-5/8 x 15-5/8). Light blue: half block. Tan: concrete poured with the wall. Pink: 1-1/2" foam. Dark grey: EIFS coats.']),
    ('ON THE MODULE', ['Every wall is a whole number of 8" modules, every corner is square, every opening in the block starts and ends on the module.',
                       f'Whole and half blocks do it all; the beams of walls W, E and S are of block too, bond beam units of the same size (S-302). Only one course is cut: the sill course under W1 ends {fin(m.OPEN["W1"]["sill"] - m.sill_top("W1"))} lower (S-301).',
                       'Odd courses as the left plan, even courses as the right one. At each corner the two walls take turns running through.',
                       'Head joints 3/8". Openings between blocks measure the nominal size + 3/8".']),
    ('UP THE WALL', ['Course heights, sills, steps and bars: S-301, S-302. The block sits level with the floor.', 'Corner points: S-101. Windows and doors: A-601.'])])
def a102(sh):
    for c, ox in ((0, 78), (1, 640)):
        v = sh.view(ox, 640, 64)
        course_plan(v, c)
        for w in m.WALLS:
            v.dim(w.a, w.b, 22, f'{w.name}  {fi(w.L)}', c=BLUE)
        for i, (k, p) in enumerate(d.CORNERS):
            q = {'K1': (18, 18), 'K2': (18, -18), 'K3': (-19, -18), 'K4': (-10, -20), 'K5': (-19, -18), 'K6': (-19, 18)}[k]
            v.text((p[0] + q[0], p[1] + q[1]), k, 8, RED, True)
        o = m.OPEN['D1']
        v.text((o['mid'][0], d.Y1 - 12), 'D1', 8, BLUE, True)
        v.done()
        sh.head(ox + 120, 690, f'COURSE {c + 1}', 'and every ' + ('odd' if c == 0 else 'even') + ' course')
    rows, tot = [], [0] * 4
    for w in m.WALLS:
        r = []
        for c in (0, 1):
            q = [b - a for a, b in m.COURSES[w.name][c][2]]
            r += [sum(x == 16 for x in q), sum(x == 8 for x in q)]
        tot = [a + b for a, b in zip(tot, r)]
        rows.append([w.name, fi(w.L)] + r)
    rows.append(['ALL', fi(m.PERIM)] + tot)
    sh.table(60, 760, 'BLOCKS IN EACH WALL', ['WALL', 'LENGTH', '1: WHOLE', 'HALF', '2: WHOLE', 'HALF'], rows)
    n = m.count_blocks()
    sh.notes(540, 758, 270, 330, [('READING IT', ['Lengths: outside face of the block. 1, 2: course number.',
                                                  f"In all walls together, openings taken out: {n['whole']} whole blocks and {n['half']} half ones, and for the beams of walls W, E and S and over their windows {n['beam whole']} whole bond beam units and {n['beam half']} half ones (S-302). Order lintel, sash and corner units and the usual waste on top."])])
    sh.notes(840, 758, 290, 330, [('POURED WITH THE WALL', [f"{p['what'][0].upper()}{p['what'][1:]}: {fi(p['s0'] + d.NOOK)} to {fi(p['s1'] + d.NOOK)} E of K2, {fi(p['z0'])} to {fi(p['z1'])} up." for p in d.POURS] +
                                   ['Forms and steel: S-501.'])])
    sh.north(1080, 40)
    sh.bar(900, 1130, 64)


# ================================================================ A-103 roof plan
R_PTS = [('R1', m.ROOF_RING[0]), ('R2', m.ROOF_RING[1]), ('R3', m.ROOF_RING[2]), ('R4', m.ROOF_RING[3]), ('R5', (d.RIDGE_X, m.ROOF_N)), ('R6', m.ROOF_RING[4]), ('R7', m.ROOF_RING[5]), ('R8', (d.RIDGE_X, m.ROOF_S))]


@sheet('A-103', 'ROOF PLAN', 'Seen from above', Q4, index='Roof plan: slopes, eaves, ridge vent, porch roof', notes=[
    ('ROOF', [f"Gable, 4:12, ridge N-S. {(m.area(m.ROOF_W) + m.area(m.ROOF_E)) / 144:.0f} SF in plan, {m.ROOF_SF:.0f} SF on the slope; porch roof {m.PORCH_SF:.0f} SF, 1:12.",
              'Trusses, spans, bracing: S-201. Layers: A-301. Edges, ridge, wall joint: A-303.',
              'The W slope runs on over the nook. No valley, no skylight, no pipe through the roof.']),
    ('OVERHANG', ['12" past the finished wall all round (14" past the block).']),
    ('ROOF METAL', ['Standing seam, BARE GALVALUME steel (ASTM A792, AZ55), clear acrylic coat, no paint: panels, edges, ridge and trim alike.',
                    'Panel, gauge and clips: by its Florida approval, for this deck and the EOR\'s pressures, and for the porch\'s slope of 1:12.',
                    'Seams of a profile that standard clamps hold, with no screw through the metal: a provision of G-003. The trusses are made for it (S-001).',
                    'No copper or lead on it or draining onto it. A barrier between it and treated wood. Rinse off wet mortar and EIFS base coat.']),
    ('LEGEND', ['Heavy: roof edge. Dashed: finished walls. Blue dots: the edges where the roof\'s water falls off.'])])
def a103(sh):
    v = quarter(sh, 130, 800)
    y = m.ROOF_S + 8
    while y < m.ROOF_NOOK:
        v.line((m.EAVE_W, y), (d.RIDGE_X if y < m.ROOF_N else m.NOOK_E, y), c='#c9c9c9', w=.3)
        if y < m.ROOF_N:
            v.line((d.RIDGE_X, y), (m.EAVE_E, y), c='#c9c9c9', w=.3)
        y += 16
    x = d.PORCH['x0'] + 8
    while x < d.PORCH['x1']:
        if x > m.NOOK_E:
            v.line((x, m.ROOF_N), (x, d.PORCH['y1']), c='#c9c9c9', w=.3)
        x += 16
    v.poly(m.SKIN, c='#666666', w=.6, dash=DASH)
    v.poly(m.ROOF_RING, w=1.8)
    v.line((m.NOOK_E, d.PORCH['y1']), (d.PORCH['x1'], d.PORCH['y1']), (d.PORCH['x1'], m.ROOF_N), w=1.8)
    v.line((d.RIDGE_X - 2, m.ROOF_S), (d.RIDGE_X - 2, m.ROOF_N), w=.8)
    v.line((d.RIDGE_X + 2, m.ROOF_S), (d.RIDGE_X + 2, m.ROOF_N), w=.8)
    for a, b in (((m.EAVE_W - 3, m.ROOF_S), (m.EAVE_W - 3, m.ROOF_NOOK)), ((m.EAVE_E + 3, m.ROOF_S), (m.EAVE_E + 3, m.ROOF_N)), ((m.NOOK_E, d.PORCH['y1'] + 3), (d.PORCH['x1'], d.PORCH['y1'] + 3))):
        v.line(a, b, c=BLUE, w=2.2, dash=DOT)                         # the water falls off here
    v.arrow((130, 150), (60, 150), c=BLUE, w=1.4, head=10)
    v.text((95, 160), '4:12 DOWN', 8.5, BLUE, True)
    v.arrow((222, 150), (292, 150), c=BLUE, w=1.4, head=10)
    v.text((257, 160), '4:12 DOWN', 8.5, BLUE, True)
    v.arrow((186, 382), (186, 404), c=BLUE, w=1.2)
    v.text((212, 393), '1:12 DOWN', 8, BLUE, True)
    v.text((d.RIDGE_X, 262), 'RIDGE, with a ridge vent', 8, bold=True, ang=90, d=(-12, 0))
    v.text((d.RIDGE_X, 262), f'top of the seams {fi(d.roof_top(d.RIDGE_X))} above FF', 8, ang=90, d=(13, 0))
    v.lead((40, m.ROOF_NOOK), (100, 470), 'W slope runs on over the nook')
    v.dim((m.EAVE_W, m.ROOF_S), (d.RIDGE_X, m.ROOF_S), -34)
    v.dim((d.RIDGE_X, m.ROOF_S), (m.EAVE_E, m.ROOF_S), -34)
    v.dim((m.EAVE_W, m.ROOF_S), (m.EAVE_W, m.ROOF_NOOK), 30)
    v.dim((m.EAVE_E, m.ROOF_S), (m.EAVE_E, m.ROOF_N), -34)
    v.dim((m.EAVE_W, m.ROOF_NOOK), (m.NOOK_E, m.ROOF_NOOK), 28)
    v.dim((m.NOOK_E, d.PORCH['y1']), (d.PORCH['x1'], d.PORCH['y1']), 24)
    v.dim((d.PORCH['x1'], m.ROOF_N), (d.PORCH['x1'], d.PORCH['y1']), -14)
    off = dict(R1=(-20, -12), R2=(-20, 12), R3=(18, 12), R4=(-16, -12), R5=(18, 10), R6=(18, 12), R7=(20, -12), R8=(20, -12))
    for k, p in R_PTS:
        v.dot(p, 2.4, RED, RED)
        v.text(p, k, 8, RED, True, d=off[k])
    v.circle(sv.VENT, 1.6, c=GREEN, w=1.2, fill='#ffffff')
    v.lead(sv.VENT, (56, -64), 'PLUMBING VENT past the edge, no hole in the roof (P-102)', c=GREEN, align='left')
    for x, a in ((m.EAVE_W - 3, 90), (m.EAVE_E + 3, 90)):
        v.text((x + (-7 if x < 0 else 7), 60), 'water falls free', 8, BLUE, ang=a)
    v.done()
    sh.table(760, 90, 'ROOF CORNERS, FROM K1 (S-101)', ['', 'E', 'N', 'TOP OF SEAM'], [[k, fi(p[0], 4), fi(p[1], 4), fi(d.roof_top(p[0]), 16 if p[0] == d.RIDGE_X else 4)] for k, p in R_PTS], width=360)
    L = [m.ROOF_NOOK - m.ROOF_S, m.ROOF_N - m.ROOF_S, d.PORCH['x1'] - d.NOOK - d.SKIN]
    y = sh.notes(760, 330, 372, 560, [
        ('ROOF WATER', [f'It falls free from three edges, 12" and a little more outside the finish: the W eave, {fi(L[0], 1)} long, with {m.area(m.ROOF_W) / 144:.0f} SF of roof in plan, the E eave, {fi(L[1], 1)}, with {m.area(m.ROOF_E) / 144:.0f} SF, and the porch\'s N edge, {fi(L[2], 1)}, with {m.PORCH_SF:.0f} SF. Under each lies a strip of clean stone: A-302, detail 3. The ground beyond it: C-101.']),
        ('ROOF VENTS', [f"The attic is open to the air: a continuous slot in the soffits of the W and E eaves and the ridge vent. {m.AREAS['inside']:.0f} SF of ceiling needs {m.AREAS['inside'] / 300:.1f} SF of free opening (1 in 300, FBC-R R806.2): half of it low, half high.",
                        f"Ridge: 9 sq in per ft x {(m.ROOF_N - m.ROOF_S) / 12 - 2:.0f} ft = {9 * ((m.ROOF_N - m.ROOF_S) / 12 - 2) / 144:.1f} SF. Eaves: 9 sq in per ft on both sides, without the {4 * sv.EAVE_SHUT / 12:.0f} ft closed at the ERV's soffit caps (M-101) = {9 * ((L[0] + L[1]) / 12 - 4 * sv.EAVE_SHUT / 12) / 144:.1f} SF.",
                        'Baffles keep a 1" air path over the insulation at every truss bay (A-301). Over the vault the path runs from eave to ridge in each bay; the bays behind the closed soffit draw from the open attic beside them.',
                        'Corrosion resistant mesh, 1/8" openings. Ridge vent: a type tested for wind-driven rain (TAS 100A).']),
        ('EAVES', ['Behind the fascia of the W and E eaves and of the porch\'s N edge a solid, straight 2x6, its face plumb, joints on rafter tails: a provision of G-003.',
                   'Fascia of the roof\'s metal over the whole face of the board; its top lapped under the drip edge, its bottom turned under. The drip edge stands 1/2" off it (A-303, detail 6).',
                   'Soffits: 5/16" fiber cement, vented strip at W and E, closed at the gables and the porch. Painted to match the EIFS (A-602). Stainless or hot-dip galvanized fasteners.'])])
    sh.north(1080, 40)
    sh.bar(900, 1130, 48)


# ================================================================ A-104 doors
@sheet('A-104', 'DOOR PLAN', 'Openings, barn door, closet shelf', Q4, index='Door plan: opening widths and positions, barn door, closet shelf', notes=[
    ('DIMENSIONS', ['Green: inside door openings (RO, the framed rough opening) and their places, from finish face to edge. Finish: the bare block, 1/2" plywood on studs. Allow for the plywood when setting out studs.',
                    'RO = leaf + 2-1/2" (jambs, shims): check against the prehung units before framing. Height of D2 to D5: 82-1/2" from the finished floor.',
                    'Brown: names of the inside walls, as on all sheets.']),
    ('OUTSIDE DOOR', ['D1 stands between poured jambs, 44" apart, and opens out: A-601, S-501.']),
    ('UNDER THE DOORS', ['No thresholds. D3 hangs 1", D4 3/4", D2 3/4" over the finished floor: the air of the exhaust grilles and of the dryer comes in under them (M-101, A-402).']),
    ('THE CLOSET', ['D7, D8: no door, the closet is open. Each opening is 5\'-0" x 6\'-8" between its casings, plumb, square, its head level: a provision of G-003.',
                    'SHELF AND ROD (25) along its back wall, by the owner (G-004), the shelf finished before it goes up: detail 3. Their W ends are screwed to the blocking in P-BED (A-106), the E ends to the block.'])])
def a104(sh):
    v = quarter(sh, 100, 800)
    plan.base(v, faint=False, fix=False)
    plan.fixtures(v, 'faint')
    plan.closet(v)
    v.lead((322, 13), (310, -20), 'shelf and rod: detail 3', align='right')
    pw = d.PORCH
    for o in d.DOORS:
        p, h = m.PART[o['wall']], o['t'] / 2
        e = o['at'] + o['ro']
        if o['ew']:
            y = o['c'] + {'D2': -17, 'D3': 17, 'D4': 17, 'D5': -17, 'D7': 12, 'D8': 12}[o['mark']]
            v.dim((o['at'], y), (e, y), 0)
        else:
            v.dim((o['c'] + 17, o['at']), (o['c'] + 17, e), 0, at=.66)
    q = lambda a, b, y, **k: v.dim((a, y), (b, y), 0, **k)
    D = m.DOOR
    y = d.Y_OFF + 10
    q(d.X0, D['D2']['at'], y)
    q(D['D2']['at'] + 38.5, d.X_LAU - d.H6, y)
    y = d.Y_MID + 28
    q(d.X0, D['D3']['at'], y)
    q(D['D3']['at'] + 38.5, D['D4']['at'], y)
    q(D['D4']['at'] + 38.5, D['D5']['at'], y, s=fin(7.5))
    q(D['D5']['at'] + 38.5, d.X1, y)
    y = d.Y_CLO + 24
    q(d.X_BE, D['D7']['at'], y - 12, s=fin(D['D7']['at'] - d.X_BE), d=(4, 0))
    q(D['D7']['at'] + 62.5, D['D8']['at'], y, s=fin(10.5))
    q(D['D8']['at'] + 62.5, d.X1, y, s=fin(d.X1 - D['D8']['at'] - 62.5))
    v.dim((d.X_BE + 24, d.Y0), (d.X_BE + 24, 49), 0, at=.22)
    v.dim((d.X_BE + 24, 86), (d.X_BE + 24, d.Y_MID - d.H6), 0)
    for o in d.DOORS:
        v.tag((o['mid'], o['c']) if o['ew'] else (o['c'], o['mid']), o['mark'], c=RED, r=11)
    v.tag((m.OPEN['D1']['mid'][0], d.L - 4), 'D1', c=RED, r=11)
    for p, at in (('P-MID', (300, d.Y_MID)), ('P-OFF', (28, d.Y_OFF)), ('P-LAU', (d.X_LAU, 164)), ('P-SIDE', (d.X_SIDE, 50)), ('P-NIC', (d.X_NIC, 119.5)), ('P-WET', (150, d.Y_WET)), ('P-BED', (d.X_BED, 128)), ('P-WH', (32, d.Y_WH)), ('P-CLO', (300, d.Y_CLO - 9))):
        v.text(at, p, 8, BROWN, True, ang=90 if p in ('P-LAU', 'P-SIDE', 'P-NIC', 'P-BED') else 0)
    v.text((62, 172), 'LAUNDRY', 8, bold=True)
    plan.names(v, skip=('LAUNDRY', 'MASTER BATH', 'OFFICE', 'CLOSET', 'HALF BATH', 'WATER HEATER', 'BEDROOM'))
    v.text((46, 60), 'OFFICE', 8.5, bold=True)
    v.text((296, 100), 'BEDROOM', 8.5, bold=True)
    v.text((144, 34), 'MASTER BATH', 8, bold=True)
    v.text((238, 27), 'CLOSET', 8.5, bold=True)
    v.text((140, 130), 'HALF\nBATH', 8, bold=True)
    v.done()
    rows = [['D1', 'Entry, living', '42"', '44" RO', 'hinge E, OUT, onto the porch']]
    for o in d.DOORS:
        op = {'barn': 'barn door on the bedroom side, parks N', '': 'no door: open'}.get(o['hinge']) or f"hinge {o['hinge']}, into the " + \
            {'D2': 'office', 'D3': 'kitchen', 'D4': 'living room', 'D5': 'bedroom'}[o['mark']]
        rows.append([o['mark'], o['where'], '-' if not o['leaf'] else fin(o['leaf']) + (' slab' if o['mark'] == 'D6' else ''), fi(o['ro']) + ' RO', op])
    sh.table(690, 62, 'DOORS', ['MARK', 'WHERE', 'LEAF', 'OPENING', 'OPERATION'], rows, widths=[52, 128, 62, 82, 118])
    # the barn door from the bedroom, 3/8" = 1'-0"
    B, o = d.BARN, D['D6']
    e = sh.view(830, 760, 32, 0, 0)
    X = lambda y: -(y - 86)                                           # seen from the bedroom, looking W: N is at the right
    X = lambda y: y - 86
    e.line((-60, 0), (62, 0), w=1.2)
    e.box(X(49), 0, X(86), B['ro_h'], w=.7, dash=DASH)
    e.box(X(86.5), B['gap'], X(86.5) + 38, B['gap'] + 84, w=1.1, fill='#e6ebf2')
    e.box(X(48.5), B['gap'], X(48.5) + 38, B['gap'] + 84, w=.7, dash=DASHDOT)
    e.box(X(48), 83.6, X(48) + 79, 89.1, w=.5, fill=WOOD_F)
    e.box(X(48), 85.4, X(48) + 79, 86.9, w=.8, fill='#555555')
    for i in range(5):
        e.dot((X(48) + 7.5 + 16 * i, 86.1), 2, '#000000', '#ffffff')
    e.line((-60, d.CEILING), (62, d.CEILING), w=1.0)
    e.text((-56, d.CEILING + 5), f'ceiling {fi(d.CEILING)}', align='left')
    e.dim((X(48), 97), (X(48) + 79, 97), 8, "track 6'-7\"")
    e.dim((X(48) - 5, 0), (X(48) - 5, 86.1), 0, "7'-2 1/8\" to the track")
    e.text((X(106), 48), 'open:\n38" x 84" slab,\n1-3/8" thick', 8)
    e.text((X(68), 48), 'closed:\ndash-dot', 8)
    e.dim((X(49), 0), (X(86), 0), -12, "opening 3'-1\", lined to 36\"")
    e.done()
    sh.head(690, 460, 'D6, FROM THE BEDROOM', '3/8" = 1\'-0"', no='1')
    # head and foot, 1-1/2" = 1'-0"
    e = sh.view(815, 1118, 8, 0, 0)
    z = lambda q: q if q < 8 else q - 66                              # the middle is left out
    for x0, x1, f in ((-1.75, 1.75, WOOD_F), (-2.25, -1.75, PLY_F), (1.75, 2.25, PLY_F)):
        e.box(x0, z(81), x1, z(94.5), w=.6, fill=f)
    e.line((-1.75, z(88.25)), (1.75, z(88.25)), w=.5)
    e.text((0, z(84.6)), 'header', halo=False)
    e.box(2.25, z(83.6), 3.0, z(89.1), w=.6, fill=WOOD_F)
    e.box(3.6, z(85.4), 3.85, z(86.9), w=.6, fill='#555555')
    e.line((3.85, z(86.1)), (.9, z(86.1)), w=1.2)
    e.box(4.4, z(84.75) - 2.6, 5.8, z(84.75), w=.7, fill='#e6ebf2')
    e.line((4.1, z(84.75) - 2), (4.1, z(87.6)), (3.7, z(87.6)), w=1.2)
    e.box(4.4, .75, 5.8, 5.5, w=.7, fill='#e6ebf2')
    e.box(-9, -1.4, 13, 0, w=.7, fill=CONC_F)
    e.box(4.75, 0, 5.45, 1.4, w=.6, fill='#555555')
    e.lead((2.7, z(88)), (12, z(91)), '1x6 board, screwed\nto studs and header')
    e.lead((3.7, z(86)), (12, z(86.6)), 'flat track, 5/16" lags\nat 16", 1-1/2" into wood')
    e.lead((5.7, 4), (12, 7), 'slab 1-3/8", 3/4" over\nthe floor')
    e.lead((5.4, .8), (12, 1.6), 'floor guide, screwed\nbeside the opening')
    e.text((-6, 4), 'BATH', 8, bold=True)
    e.done()
    sh.head(690, 814, 'D6, HEAD AND FOOT', '1-1/2" = 1\'-0"', no='2')
    sh.notes(100, 905, 540, 230, [('BARN DOOR (D6)', [
        f"Rough opening 3'-1\" x 6'-9\", lined to 36\" x 80\". Open, the slab stands N of the opening against wall P-BED, y {fi(86.5)} to {fi(124.5)} from the S wall's outside face: no switch, outlet or picture there.",
        'The slab laps the opening about 1" all round when closed. A soft-close kit for a 38" x 84" slab, track 6\'-7". Its lags go into the header and into 2x6 blocking between the studs N of the opening (A-106).',
        'Finish: as the other inside doors (A-602).']),
        ('CLEAR WIDTH', ['D1: 39" clear, 32" needed (R311.2). Inside doors: 34" clear and more.'])], cols=2)
    # the closet's shelf and rod, 1" = 1'-0"
    q, y = d.CLOSET, d.Y0
    (ry, rz, rd), zt = q['rod'], q['z']
    e = sh.view(392, 1120, 12, 2.5, 57)
    e.box(2.5, 57, y, 76, w=.7, fill=BLOCK_F)
    for j in (64, 72):
        e.line((2.5, j), (y, j), w=.4)
    e.box(y, zt - q['t'] - q['cleat'], y + .75, zt - q['t'], w=.6, fill=WOOD_F)
    e.line((y + .95, zt - q['t'] - .2), (y + .95, 60.5), c='#555555', w=1.8)
    e.line((y + .95, zt - q['t'] - .2), (y + ry, zt - q['t'] - .2), (y + ry, rz + rd / 2), c='#555555', w=1.8)
    e.line((y + .95, 61.2), (y + ry - 2.5, zt - q['t'] - .3), c='#555555', w=1.8)
    e.box(y, zt - q['t'], y + q['deep'], zt, w=.8, fill=WOOD_F)
    e.circle((y + ry, rz), rd / 2, w=1.0, fill='#dddddd')
    e.text((5.1, 74), 'S', 8, bold=True)
    e.lead((16, zt - .4), (22.5, 75.6), f'pine {fin(q["t"])} x {fin(q["deep"])}, {fi(d.X1 - d.X_BE, 2)} long,\ntop {fi(zt, 4)} AFF')
    e.lead((y + ry, rz), (22.5, 69.9), f'steel rod {fin(rd)}, its middle\n{fi(rz, 4)} AFF, a cup at each end')
    e.lead((y + 5.2, 65.9), (22.5, 64.2), f'{["no", "one", "two", "three", "four"][q["brackets"]]} steel brackets, {fi(m.CLOSET_BRACKETS[1] - m.CLOSET_BRACKETS[0], 1)}\napart, screwed into the block')
    e.lead((y + .4, zt - q['t'] - 3), (22.5, 58.5), '1x4 cleat, concrete screws\n16" apart')
    e.done()
    sh.head(381, 980, 'CLOSET SHELF, LOOKING W', '1" = 1\'-0"', no='3')
    sh.north(1060, 34)
    sh.bar(100, 1145, 48)


# ================================================================ A-105 ceilings
@sheet('A-105', 'CEILINGS', 'Flat ceiling, vault, dropped ceiling', Q4, index='Ceilings: flat, vaulted, dropped; hatches', notes=[
    ('READING IT', ['Seen from below through the plan: heights above the finished floor. Purple shade: the vault. Grey shade: the half bath\'s dropped ceiling. Everything else is flat.',
                    'Lights: E-102. Grilles: M-101. Alarms: E-103.']),
    ('THE VAULT', ['Its slope is 2-1/2 in 12 under the roof\'s 4 in 12: vaulted (scissor) trusses, seven of them, 24" apart (S-201).',
                   'No beam, no post, no tie shows. The gypsum turns sharp at the ridge: tape with a flexible paper-faced metal corner.']),
    ('GYPSUM', ['5/8" on every ceiling, screwed to the trusses, painted (A-602). It is part of the air barrier: seal it to the beam and to wall P-MID, and seal every box and grille (G-002).']),
    ('TRUSSES MOVE', ['Inside walls carry nothing. Fasten the gypsum to clips on the wall heads, not to the trusses, within 16" of an inside wall (S-502, detail 4): trusses rise a little in winter.'])])
def a105(sh):
    v = quarter(sh, 100, 780)
    plan.base(v)
    shade = lambda x0, y0, x1, y1, c: v.poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], c=None, fill=c, op=.45)
    shade(d.X0, d.Y_MID + d.H6, d.X1, d.Y1, '#d9ccf0')
    for b in d.LOW_BOX:
        shade(*b, '#bbbbbb')
    for i, x in enumerate(range(16, 352, 16)):
        if d.X0 < x < d.X1:
            v.line((x, d.Y_MID + d.H6), (x, d.Y1), c='#d9cfee', w=.4)
    v.line((d.RIDGE_X, d.Y_MID + d.H6), (d.RIDGE_X, d.Y1), c=PURPLE, w=1.4)
    v.text((d.RIDGE_X, 250), f'RIDGE  {fi(d.vault(d.RIDGE_X))}', 8.5, PURPLE, True, ang=90, d=(-11, 0))
    for x in (62, 119, 233, 290):
        v.text((x, 292), fi(d.vault(x)), 8, PURPLE)
    for x in (d.X0 + 14, d.X1 - 14):
        v.text((x, 292), fi(d.CEILING), 8, PURPLE, True, ang=90)
    v.arrow((150, 225), (90, 225), c=PURPLE)
    v.arrow((202, 225), (262, 225), c=PURPLE)
    v.text((120, 233), '2-1/2 in 12', 8, PURPLE)
    v.text((232, 233), '2-1/2 in 12', 8, PURPLE)
    for p in ((50, 60), (62, 165), (150, 60), (282, 86), (262, 22), (30, 400)):
        v.text(p, fi(d.CEILING), 8, bold=True)
    h = d.ERV_HATCH
    for x in d.LOW_JOISTS:
        y = d.Y_OFF - d.H6 if x < d.X_LAU + d.H6 else d.Y_MID - d.H6
        v.line((x, d.Y_WET + d.H6), (x, y), c='#777777', w=.5, dash=DASH)
    v.text((172, 104), fi(d.LOW_CEILING), 8, bold=True)
    v.box(h['x'], h['y'], h['x'] + h['w'], h['y'] + h['h'], w=1.0, fill='#ffffff')
    v.text((h['x'] + h['w'] / 2, h['y'] + h['h'] / 2), 'ERV\nhatch', 8, halo=False)
    h = d.HATCH
    v.box(h['x'], h['y'], h['x'] + h['w'], h['y'] + h['h'], w=1.0, fill='#ffffff')
    v.line((h['x'], h['y']), (h['x'] + h['w'], h['y'] + h['h']), w=.4)
    v.lead((h['x'] + h['w'], h['y'] + 11), (238, 128), 'ATTIC HATCH 30" x 22-1/2"')
    for h in sv.HEADS:
        v.box(*sv.head_box(h), w=.8, c='#1f7f86', fill='#d9eef2')
        v.text((h['at'], h['y'] + h['out'] * 5), h['id'], 8, '#1f7f86', True, halo=False)
    v.dim((d.X0, d.Y1 - 40), (d.X1, d.Y1 - 40), 0, at=.33)
    v.text((186, d.L + 30), f"porch soffit {fi(d.PORCH['under'])} to {fi(m.porch_under(d.PORCH['y1']))}", 8)
    v.done()
    # section through the vault, looking N
    e = sh.view(695, 330, 64)
    ceil = [(d.X0, d.CEILING), (d.RIDGE_X, d.vault(d.RIDGE_X)), (d.X1, d.CEILING)]
    for x0, x1 in ((0, d.X0), (d.X1, d.W)):
        e.box(x0, 0, x1, d.BLOCK_H, w=.7, fill=BLOCK_F)
        e.box(x0, d.BLOCK_H, x1, d.BEAM_TOP, w=.7, fill='#d9d9d9')        # the beam: block, grouted
        e.line((x0, d.BLOCK_H + 8), (x1, d.BLOCK_H + 8), w=.4)
    e.poly([(-d.OH, d.deck_under(-d.OH)), (d.RIDGE_X, d.deck_under(d.RIDGE_X)), (d.W + d.OH, d.deck_under(-d.OH)), (d.W + d.OH, d.roof_top(-d.OH)), (d.RIDGE_X, d.roof_top(d.RIDGE_X)), (-d.OH, d.roof_top(-d.OH))], w=.7, fill='#cfd6db')
    for k, a, b in m.truss(240.0):
        e.line(a, b, c=BROWN, w=.8)
    e.line(ceil, w=1.2)
    e.poly([(d.X0, 0), (d.X1, 0), (d.X1, -4), (d.X0, -4)], w=.7, fill=CONC_F)
    e.dim((60, 0), (60, d.vault(60)), 0)
    e.dim((d.RIDGE_X, 0), (d.RIDGE_X, d.vault(d.RIDGE_X)), 0)
    e.dim((290, 0), (290, d.vault(290)), 0)
    e.text((118, 60), 'KITCHEN', 8, bold=True)
    e.text((234, 60), 'LIVING', 8, bold=True)
    e.done()
    sh.head(690, 60, 'THE VAULT, LOOKING N', '3/16" = 1\'-0"', no='1')
    sh.notes(690, 480, 440, 350, [
        ('DROPPED CEILING, HALF BATH', [f"The whole half bath, {fi(d.LOW_CEILING)}: 5/8\" gypsum on 2x4 joists on edge, N-S, {fin(d.LOW_JOISTS[1] - d.LOW_JOISTS[0])} apart (dashed: two frame the hatch, and the boxes and low pipe of the ERV lie between them), on ledgers, not on the trusses. The flat ceiling over it is finished and sealed first: it stays the air barrier. Between the two: the ERV and the ducts inside the house (M-101). Hatch {d.ERV_HATCH['w']:.0f}\" x {d.ERV_HATCH['h']:.0f}\" under the ERV: plywood lid, painted, on a frame with a gasket, four turn latches, no insulation."]),
        ('NOTHING ELSE HANGS', ['No soffit, cove or boxed duct in any other room but the kitchen and living room: there the range hood\'s duct cover and the pine strip (A-404). In the closet, the slim cover of the bedroom heat pump\'s lines (M-102).'])])
    # where the vault meets the nook's flat ceiling, looking W: N at the right
    x, g, c_ = 40.0, d.GYP, d.CEILING
    zv, zd, hi = d.vault(x), d.deck_under(x), d.vault(d.XN) - d.CEILING
    e = sh.view(700, 905, 16, 330, 98)
    w_ = sum(d.WOOL)
    e.box(330, zv + g, 353, zv + g + w_, c='#e4a9c2', w=.4, fill=INS_F)
    e.box(353, c_ + g, 384, c_ + g + w_, c='#e4a9c2', w=.4, fill=INS_F)
    e.box(330, zd, 384, zd + d.DECK, w=.6, fill=PLY_F)
    e.box(335.25, zd - 3.7, 336.75, zd, w=.6, fill=WOOD_F)
    e.box(335.25, zv + g, 336.75, zv + g + 3.6, w=.6, fill=WOOD_F)
    e.box(336.75, zv + g, 356.5, zv + g + 3.5, w=.6, fill=WOOD_F)
    e.box(353, c_ + g + 1.5, 356.5, zv + g - 1.5, w=.6, fill='#fbf5e8')
    for z in (c_ + g, zv + g - 1.5):
        e.box(353, z, 356.5, z + 1.5, w=.6, fill=WOOD_F)
    y = d.NOOK_RAFTERS[0]
    e.box(y - .75, zd - 7.6, y + .75, zd, w=.6, fill=WOOD_F)
    e.box(y + .75, c_ + g, y + 2.25, c_ + g + 5.5, w=.6, fill=WOOD_F)
    for b in ((330, zv, d.Y1, zv + g), (d.Y1, c_, d.Y1 + g, zv + g), (d.Y1 + g, c_, 384, c_ + g)):
        e.box(*b, w=.7, fill='#f4f4f4')
    e.line((380, 115.9), (360.5, 115.9), (352.5, 122.9), c=TEAL, w=1.1)
    e.arrow((352.5, 122.9), (338.5, 122.9), c=TEAL, w=1.1)
    e.text((340, 101), 'KITCHEN', 8, bold=True)
    e.text((370, 101), 'NOOK', 8, bold=True)
    e.text((343, 118), 'R-38', 8, '#a03060')
    e.text((376, 112), 'R-38', 8, '#a03060')
    e.lead((336, zd - 2), (387, 127.6), 'truss 15, the last one')
    e.lead((346, zv + g + 2), (387, 122.4), '2x4 blocks @ 16" from it to the\nframe carry the vault\'s edge')
    e.lead((376, 115.9), (387, 115.6), 'left open to the attic: air\nfor the roof over the nook', c=TEAL)
    e.lead((354.8, c_ + g + 2.6), (387, 108.8), '2x4 frame across the opening,\nscrewed to walls W and R')
    e.lead((d.Y1 + .3, c_ + 1.6), (387, 101.6), f'5/8" gypsum, nothing high at\nwall W, {fin(hi, 8)} at corner K4')
    e.done()
    sh.head(690, 742, 'THE VAULT AT THE NOOK, LOOKING W', f'3/4" = 1\'-0"; cut {fi(x)} E of K1', no='2')
    sh.notes(690, 925, 440, 205, [('THE TRIANGLE OVER THE NOOK\'S OPENING', [
        f"The kitchen's ceiling climbs, the nook's stays flat at {fi(c_)}. Between them, in line with the inside face of wall N, a triangle is left, {fi(d.XN - d.X0)} long. Close it with gypsum on a 2x4 frame, tape it to both ceilings and seal it to the block: it is part of the air barrier (G-002). Painted as the kitchen's ceiling (A-602).",
        'The batts of the nook run up against its back. Close nothing over them: the air under that roof has no other way out.'])])
    sh.notes(100, 870, 265, 235, [('HEIGHTS', [f"Flat ceiling: tie beam {fi(d.BEAM_TOP)}, treated plate 1-1/2\", gypsum 5/8\" below the trusses: {fi(d.CEILING)}. The gypsum stops on the block; the crack is sealed.",
                                               f"Vault: the same height at walls W and E, {fi(d.vault(d.RIDGE_X))} under the ridge."])])
    sh.notes(385, 870, 285, 255, [('THE WALL UNDER THE VAULT', ['P-MID and wall N reach up to the vault. Above the flat ceiling, P-MID stands between the living room and the attic: its triangle, ' + f'{(d.X1 - d.X0) * (d.vault(d.RIDGE_X) - d.CEILING) / 288:.0f}' + ' SF, gets mineral wool batts, R-23, in the studs and a board on the attic side (S-502, detail 4).']),
                                  ('ATTIC HATCH', ['In the bedroom, between two trusses, 30" of headroom over it (R807.1). A lid of plywood with R-38 on it, gasketed, with latches; a 10" high dam of plywood round the opening holds the batts back. Beside it a light with a pull chain (E-102) and walk boards (S-201).'])])
    sh.north(1050, 40)
    sh.bar(100, 1135, 48)


# ================================================================ A-106 framing
FR = {'FR1': ('2x6 @ 16"', "8'-8\" to 11'-7\""), 'FR2': ('2x6 @ 16"', "8'-8\""), 'FR3': ('2x4 @ 16"', "8'-8\""), 'FR4': ('2x4 @ 16", panel', "8'-8\""), 'FR5': ('2x6 @ 16"', "6'-8\"")}


def stud_list(p):
    """Middles of the studs of stud wall p along it: 16" apart from its start, a pair at each door jamb, one at each end."""
    x0, y0, x1, y1 = p['box']
    lo, hi = (x0, x1) if p['ew'] else (y0, y1)
    gaps = [(a, b) for a, b, _ in m.gaps(p)]
    out = {lo + .75, hi - .75}
    s = p.get('grid', lo) + 16                                        # P-NIC: in line with the studs of P-SIDE
    while s < lo + 2:
        s += 16
    while s < hi - 2:
        if not any(a - 3.8 < s < b + 3.8 for a, b in gaps):
            out.add(s)
        s += 16
    for a, b in gaps:
        out |= {a - .75, a - 2.25, b + .75, b + 2.25}
    if p['id'] == 'P-MID':                                            # the panel stands between two studs
        a, b = sv.PANEL['x'] - sv.PANEL['w'] / 2, sv.PANEL['x'] + sv.PANEL['w'] / 2
        out = {s for s in out if not a - 3 < s < b + 3} | {a - .75, b + .75}
    return sorted(q for q in out if lo <= q <= hi)


@sheet('A-106', 'FRAMING PLAN', 'Stud walls: types, positions, sound, fire', Q4, index='Framing plan: stud walls, sound insulation, fireblocking', notes=[
    ('READING IT', ['Brown: the studs, without the owner\'s plywood. Green: bare block face to stud face, stud face to stud face. FR1 to FR5: the wall types in the table. Zigzag: mineral wool for sound.']),
    ('NO WALL CARRIES THE ROOF', ['The trusses span from wall W to wall E. Every stud wall stands on the plain 4" slab.']),
    ('SETTING OUT', ['P-MID first, then the others from it; check against the block. Door positions: A-104, from the plywood.',
                     'Where pipes and boxes fix the stud bays: A-403. Blocking in the bath walls, behind the sinks and at the barn door before the wool: A-401, A-403, A-104.']),
    ('SILLS, ENDS', ['Pressure treated 2x on sill sealer, 1/4" concrete screws 24" apart, 1-1/4" into the slab, clear of the conduits (P-104). End studs on block: the same screws into the face shells.',
                     'Fasteners for treated wood: hot-dip galvanized or stainless.'])])
def a106(sh):
    v = quarter(sh, 112, 800)
    plan.base(v, fix=False)
    for p in d.PARTITIONS:
        dep = (p['t'] - 1) / 2
        for b in m.solids(p):
            q = (b[0], b[1] + .5, b[2], b[3] - .5) if p['ew'] else (b[0] + .5, b[1], b[2] - .5, b[3])
            v.box(*q, w=.5, fill='#fbf5e8')
        for s in stud_list(p):
            c = p['a'][1] if p['ew'] else p['a'][0]
            v.box(*((s - .75, c - dep, s + .75, c + dep) if p['ew'] else (c - dep, s - .75, c + dep, s + .75)), w=.35, fill='#c98f3f')

    def wool(a, b, h=2.2):
        L, n = math.dist(a, b), int(math.dist(a, b) / 3)
        u = m.unit(a, b)
        v.line([(a[0] + u[0] * L * i / n - u[1] * (h if i % 2 else -h), a[1] + u[1] * L * i / n + u[0] * (h if i % 2 else -h)) for i in range(n + 1)], c=RED, w=.5)
    wool((d.X0, d.Y_OFF), (47.5, d.Y_OFF))
    wool((86, d.Y_OFF), (d.X_LAU - 3, d.Y_OFF))
    wool((d.X0, d.Y_MID), (47.5, d.Y_MID))
    wool((86, d.Y_MID), (143, d.Y_MID))
    wool((d.X_BED, 90), (d.X_BED, d.Y_MID - 3), 1.6)
    wool((d.X_NIC, d.Y_WET + 4), (d.X_NIC, d.Y_OFF - 4))
    s5 = .5
    v.dim((60, d.Y0), (60, d.Y_OFF - d.H6 + s5), 0)
    v.dim((60, d.Y_OFF + d.H6 - s5), (60, d.Y_MID - d.H6 + s5), 0)
    v.dim((60, d.Y_MID + d.H6 - s5), (60, d.Y1 + 0), 0)
    v.dim((d.X0, 100), (d.X_SIDE - d.H6 + s5, 100), 0)
    v.dim((d.X_SIDE + d.H6 - s5, 60), (d.X_BW + s5, 60), 0)
    v.dim((d.X_BE - s5, 100), (d.X1, 100), 0)
    v.dim((d.X0, 163), (d.X_LAU - d.H6 + s5, 163), 0, at=.62)
    v.dim((d.X_LAU + d.H6 - s5, 160), (d.X_BW + s5, 160), 0)
    v.dim((116, d.Y0), (116, d.Y_WET - d.H6 + s5), 0)
    v.dim((147, d.Y_WET + d.H6 - s5), (147, d.Y_MID - d.H6 + s5), 0, at=.4)
    v.dim((d.X_NIC + d.H6 - s5, 122), (d.X_BW + s5, 122), 0, at=.62)
    v.dim((216, d.Y0), (216, d.Y_CLO - 1.75), 0)
    v.dim((262, d.Y_CLO + 1.75), (262, d.Y_MID - d.H6 + s5), 0, at=.2)
    v.dim((d.X0 + 26, d.Y_WH + 1.75), (d.X0 + 26, d.YN), 0)
    for p, at in (('P-MID', (290, 176)), ('P-OFF', (26, 134)), ('P-LAU', (112, 174)), ('P-SIDE', (87, 40)), ('P-NIC', (122, 131)), ('P-WET', (158, 105)), ('P-BED', (200, 140)), ('P-WH', (84, 372)), ('P-CLO', (300, 48))):
        q = m.PART[p]
        v.text(at, f"{p}\n{q['type']}" if p in ('P-LAU', 'P-SIDE', 'P-BED', 'P-NIC') else f"{p}  {q['type']}", 8, BROWN, True)
    for o in d.DOORS:
        v.tag((o['mid'], o['c']) if o['ew'] else (o['c'], o['mid']), o['mark'], c=RED, r=11)
    plan.names(v, c='#777777', size=8, skip=('MASTER BATH', 'HALF BATH', 'LAUNDRY', 'WATER HEATER', 'OFFICE', 'CLOSET'))
    v.done()
    rows = []
    for t, (st, h) in FR.items():
        ws = [p for p in d.PARTITIONS if p['type'] == t]
        rows.append([t, ', '.join(p['id'] for p in ws), st, h, {'FR1': 'Double plate; studs run up to the vault', 'FR2': 'Double plate, gap', 'FR3': 'Double plate, gap', 'FR4': 'Screwed panel: M-103', 'FR5': 'One plate, 6\'-8" up'}[t]])
    sh.table(700, 74, 'WALL TYPES', ['TYPE', 'WALLS', 'STUDS', 'HEIGHT', 'TOP'], rows, widths=[46, 124, 84, 72, 114])
    n = sum(len(stud_list(p)) for p in d.PARTITIONS)
    y = sh.notes(700, 326, 440, 800, [
        ('HEADERS', ['Nothing rests on these walls. D2 to D5: (2) 2x6, also the backing for grilles and boxes over the doors; over the middle of D3 two cripples 14-1/2" apart, for the grille T-3 (A-402). D6, in a 2x4 wall: (2) 2x8 with 1/2" plywood between them, it carries the barn door\'s track (A-104). D7, D8: one 2x4 flat, cripples over it. The niche in P-SIDE: one 2x6 flat at 6\'-8", cripples over it.',
                     'Where the four 4" pipes of the ERV pass P-SIDE, P-BED, P-MID and P-WET: an open bay, a 2x block over and under each grille (M-101).',
                     'Rough openings 82-1/2" high from the finished floor, D6 81".']),
        ('THE GAP AT THE CEILING', ['Leave 1/2" between the top plate and the trusses and tie the wall with slotted clips: S-502, detail 4. The gypsum hides it.']),
        ('SOUND', ['Mineral wool batts, unfaced, friction fit, floor to plates: 5-1/2" in P-OFF, in P-MID between kitchen and laundry and half bath, in P-NIC and over the niche in P-SIDE; 3-1/2" in P-BED beside the half bath. Cut round pipes and boxes, never pressed flat. Irregular gaps they leave: the owner\'s loose sheep\'s wool, pushed in lightly, but not where fireblocking goes.',
                   'Gloves, long sleeves, eye protection, dust mask. No boxes back to back in one bay there; seal boxes and holes with acoustic sealant. The office door D2: solid core, soft seals at the jambs.']),
        ('FIREBLOCKING (R302.11)', [f'The plates close the stud bays at the floor and at 8\'-8". A row of blocks as deep as the studs: in P-MID at the flat ceiling line, and in every wall of the half bath at its dropped ceiling, {fi(d.LOW_CEILING)}. Holes of pipes and wires through plates and blocks: fire-rated sealant or mineral wool, never sheep\'s wool.',
                                    'The 1/2" plywood is not a fire rating: none is needed here (one dwelling, no garage).']),
        ('THE NICHE, P-NIC', [f'A second stud wall, {fi(d.X_LAU - d.X_NIC)} W of P-LAU, middle to middle, 6\'-8" high with its plate, its studs in line with those of P-SIDE. P-SIDE is open in front of it, {fin(d.NICHE["ro"])} wide and 6\'-8" high: the office gets a niche {fin(d.X_NIC - d.X_SIDE, 4)} deep for routers and computers, the half bath its shelves (A-401, A-403).']),
        ('BLOCKING', [f'2x10 flat in the bath walls and behind both sinks (A-401), 2x6 for the barn door\'s track N of D6, 2x6 for the linen shelves and towel bars. In P-BED, closet side, 2x10 from wall S to 2\'-0" N, its middle {fi(d.CLOSET["rod"][1])} up: for the W end of the closet\'s shelf and rod (A-104). Take photographs with a tape in the picture before the plywood goes on.']),
        ('COUNT', [f"{n} studs with the pairs at the door jambs; the corner and tee studs come on top. {sum(p['L'] for p in d.PARTITIONS) / 12:.0f} ft of wall."])])
    sh.notes(100, 905, 560, 200, [('BEFORE THE PLYWOOD', ['Rough plumbing, wiring, ducts inspected; pressure test held; wool in; photographs taken (G-003). The owner then puts up 1/2" plywood on both sides of every stud wall, except inside the shower and on the water heater\'s panel (G-004).']),
                                  ('AT THE BLOCK', ['The end stud of each wall stands on a strip of sill sealer against the bare block. The plywood stops 1/8" short of the block; the owner caulks the line.'])], cols=2)
    sh.north(1050, 40)
    sh.bar(100, 1135, 48)
