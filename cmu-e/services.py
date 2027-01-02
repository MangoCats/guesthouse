"""Pipes, ducts, sleeves, equipment, boxes, lights: where they are.  The wall steel, the elevations, the P, M and E sheets and the 3D model read this file.

Block walls are hollow: a sleeve or a box takes one open cell.  The cells' middles stand at 4", 12", 20" ... along every wall; check() proves that no
sleeve or box meets a grouted cell or course, a poured part or a window, and that each stays inside its cell."""
import math

import design as d
import model as m

o_ = d.ODU
# ---------------------------------------------------------------- roof water, vent
DOWNSPOUTS = [dict(id='DS1', at=(-d.SKIN - 2.5, d.L + d.NOOK - 5)), dict(id='DS2', at=(d.W + d.SKIN + 2.5, d.L - 8)), dict(id='DS3', at=(d.NOOK - 6, d.L + d.NOOK + d.SKIN + 2.5))]
VENT = (106.0, -d.OH - 3.0)                                           # the plumbing vent rises past the S rake
VENT_Z = (134.0, 162.0)                                               # out through the S gable; its open end

# ---------------------------------------------------------------- heat pumps, ERV
# every head hangs on a stud wall, over a door or an opening: none on the tie beam, the block or a pour.  at: its middle along x; out: the way it faces; z: its middle AFF;
# side: the end where the lines leave, seen from the front (the condensate leaves at the other); line: their way in plan to the hole in the outside wall;
# cover: what covers them inside (x0, y0, z0, x1, y1, z1), none where they run inside the stud walls; drain: the condensate's way in plan, in the stud walls
_c, _m = d.Y_CLO - d.T4 / 2, d.Y_MID + d.H6
LS1_X = 268.0                                                         # the bedroom's line set crosses the closet under its ceiling here, behind the pier between its two openings, and goes out through wall S
BOX_Y = 160.0                                                         # the condensate comes down into the washer box here, in P-LAU
HEADS = [
    dict(id='HP-1', room='BEDROOM', wall='P-CLO', over='closet opening D7', at=217.7, y=d.Y_CLO + d.T4 / 2, out=1, z=94.0, odu='ODU-1', side='left', line=[(234.6, 41.1), (234.6, _c - 1.4), (LS1_X, _c - 1.4), (LS1_X, d.Y0)],
         cover=[(232.8, _c - 2.8, 88.2, 236.4, _c, d.CEILING - 3.6), (232.8, _c - 2.8, d.CEILING - 3.6, LS1_X + 1.8, _c, d.CEILING), (LS1_X - 1.8, d.Y0, d.CEILING - 3.6, LS1_X + 1.8, _c - 2.8, d.CEILING), (LS1_X - 1.8, d.Y0, 74.0, LS1_X + 1.8, d.Y0 + 2.8, d.CEILING - 3.6)],
         drain=[(201.9, 41.1), (201.9, d.Y_CLO), (d.X_BED, d.Y_CLO), (d.X_BED, d.Y_WET), (138.0, d.Y_WET)], fall=1 / 8, to='tailpiece of the master bath sink'),
    dict(id='HP-2', room='LIVING', wall='P-MID', over='door D5', at=208.75, y=_m, out=1, z=94.0, odu='ODU-2', side='left', line=[(223.19, _m), (223.19, d.Y_MID + .6), (d.X1, d.Y_MID + .6)], cover=[],
         drain=[(195.84, _m), (195.84, d.Y_MID), (d.X_LAU, d.Y_MID), (d.X_LAU, BOX_Y)], fall=1 / 4, to='washer standpipe'),
    dict(id='HP-3', room='OFFICE', wall='P-OFF', over='door D2', at=66.75, y=d.Y_OFF - d.H6, out=-1, z=94.0, odu='ODU-3', side='right', line=[(82.58, d.Y_OFF - d.H6), (82.58, d.Y_OFF), (d.X_SIDE, d.Y_OFF), (d.X_SIDE, d.Y0)], cover=[],
         drain=[(82.58, d.Y_OFF - d.H6), (82.58, d.Y_OFF), (d.X_LAU, d.Y_OFF), (d.X_LAU, BOX_Y)], fall=1 / 4, to='washer standpipe'),
]
LINE = {h['id']: d.SPLITS[h['room']][3] for h in HEADS}               # the line of heat pumps each one is from: FX, JX
LINE.update({h['odu']: LINE[h['id']] for h in HEADS})
# the outdoor units: 10 ft and more from the dryer's hood, clear of the disconnects and of the escape window
_x = d.SKIN + o_['gap']
_wm = m.OPEN['WM']['mid'][0]                                           # ODU-1 and ODU-3 stand alike on both sides of the master bath's window
ODU_BOX = {'ODU-1': (2 * _wm - 60.0 - o_['w'], -_x - o_['d'], 2 * _wm - 60.0, -_x), 'ODU-2': (d.W + _x, 201.0, d.W + _x + o_['d'], 201.0 + o_['w']), 'ODU-3': (60.0, -_x - o_['d'], 60.0 + o_['w'], -_x)}


def odu_wall(k):
    """The wall that unit k stands at."""
    x0, y0, x1, y1 = ODU_BOX[k]
    return 'E' if x0 > d.W else 'W' if x1 < 0 else 'S'


def odu_span(k):
    """(lo, hi) of unit k along its wall, x on wall S, y on the others, with its valves: they stand at its right end, seen from the front."""
    x0, y0, x1, y1 = ODU_BOX[k]
    q = o_['valve'][LINE[k]]
    return {'E': (y0, y1 + q), 'W': (y0 - q, y1), 'S': (x0, x1 + q)}[odu_wall(k)]


def valve(k):
    """Where the lines join unit k: (x, y)."""
    x0, y0, x1, y1 = ODU_BOX[k]
    q = o_['valve'][LINE[k]] / 2
    return {'E': (x0 + 6.7, y1 + q), 'W': (x1 - 6.7, y0 - q), 'S': (x1 + q, y1 - 6.7)}[odu_wall(k)]


# over the half bath's dropped ceiling, long side N-S, its cord and display side W: the outdoor ports at its N end, as its maker sets them, the indoor ports at its S end, where office and bedroom lie
# straight W and E
ERV_AT = (151.5, 125.5)                                               # middle of its width, S end
ERV_BOX = (ERV_AT[0] - d.ERV['d'] / 2, ERV_AT[1], ERV_AT[0] + d.ERV['d'] / 2, ERV_AT[1] + d.ERV['w'])
ERV_Z = 93.25                                                         # its bottom; on four chains from two flat 2x4 rails
CHAINS = [(ERV_AT[0] + s * d.ERV['chain'][1] / 2, (ERV_BOX[1] + ERV_BOX[3] + t * d.ERV['chain'][0]) / 2) for t in (-1, 1) for s in (-1, 1)]
RAILS = [(d.LOW_BOX[1][0], CHAINS[0][1]), (d.LOW_BOX[0][0], CHAINS[2][1])]      # the face of the wall at their W end, P-SIDE and P-LAU; their middle.  Both run E to P-BED
PORT_Z = ERV_Z + d.ERV['h'] / 2                                       # middle of its four ports, and of every supply pipe
PORT_W, PORT_E = ERV_AT[0] - d.ERV['ports'] / 2, ERV_AT[0] + d.ERV['ports'] / 2      # EA and SA; OA and RA


def head(h):
    """The maker's data of a head."""
    return d.HEAD[LINE[h['id']]]


def head_box(h):
    H = head(h)
    a, b = sorted((h['y'], h['y'] + h['out'] * H['d']))
    return (h['at'] - H['w'] / 2, a, h['at'] + H['w'] / 2, b)


LINE_Z = 91.0                                                         # middle of the line sets inside the stud walls, over the door headers


def way(pts):
    return sum(math.dist(p, q) for p, q in zip(pts, pts[1:]))


def line_length(h):
    """Inches of line set from the head to its outdoor unit: inside, through the wall, down and along it, to the valves."""
    hole = next(q for q in HOLES if q['id'] == 'LS-' + h['id'][-1])
    lo, top = h['z'] - head(h)['h'] / 2 + 2, max([c[5] - 1.8 for c in h['cover']] + [LINE_Z])
    vx, vy = valve(h['odu'])
    wall = d.X0 + d.SKIN + 1.4
    return way(h['line']) + abs(top - lo) + top - hole['z'] + wall + hole['z'] + d.FF_GRADE - 9 + abs((vx if hole['wall'] == 'S' else vy) - hole['at']) + d.ODU['gap'] + 6


def drain_z(h, k):
    """Middle of the condensate pipe at point k of its way, AFF."""
    return h['z'] - head(h)['h'] / 2 + head(h)['hole'][0] - way(h['drain'][:k + 1]) / 12 * h['fall']


# ---------------------------------------------------------------- holes through the outside walls: at = plan y on walls W, R, E; plan x on N, S
HOLES = [
    dict(id='LS-3', what='line set, office', wall='S', at=98.625, z=76.0, dia=3.0, sheet='M-102'),
    dict(id='DV', what='dryer vent, 4"', wall='W', at=164.0, z=31.0, dia=4.5, sheet='A-402'),
    dict(id='HV', what='range hood vent, 6"', wall='W', at=348.0, z=76.0, dia=6.5, sheet='M-101'),
    dict(id='TP', what='heater relief valve pipe', wall='W', at=396.0, z=10.0, dia=1.5, sheet='M-103'),
    dict(id='BIB-2', what='hose bibb', wall='W', at=404.0, z=24.0, dia=1.5, sheet='P-103'),
    dict(id='PAN', what='heater pan drain', wall='W', at=412.0, z=3.0, dia=1.5, sheet='M-103'),
    dict(id='LS-1', what='line set, bedroom', wall='S', at=LS1_X, z=76.0, dia=3.0, sheet='M-102'),
    dict(id='BIB-1', what='hose bibb', wall='S', at=186.0, z=24.0, dia=1.5, sheet='P-103'),
    dict(id='LS-2', what='line set, living room', wall='E', at=188.0, z=76.0, dia=3.0, sheet='M-102'),
]
# the ERV's two outdoor ducts leave through the eaves, over the tie beam and down through the soffit: no hole in the block
EAVE_Y, EAVE_SHUT = 175.75, 72.0                                      # the middle of the 14" between truss 8 and wall P-MID; the soffit vent is closed this far to each side
CAPS = [dict(id='EA', what='ERV exhaust, through the soffit', wall='W', at=(-8.0, EAVE_Y), sheet='M-101'), dict(id='OA', what='ERV fresh air, through the soffit', wall='E', at=(d.W + 8.0, EAVE_Y), sheet='M-101')]
# ---------------------------------------------------------------- pipes and conduits in the slab edge: at along the wall, z of the middle, below FF negative; the feeder with 18" of ground over it (NEC 300.5)
EDGE = [
    dict(id='KO1', what='3" building drain', wall='W', at=70.0, z=-13.5, size='5" sleeve', doing='through the edge, between its top and bottom bars (S-501, detail 4)', sheet='P-102'),
    dict(id='KO2', what='1" water service', wall='S', at=d.X_BED, z=-24.0, size='2" sleeve', doing='under the edge, up into wall P-BED, at its S end', sheet='P-101'),
    dict(id='KO3', what='electric feeder', wall='E', at=180.0, z=-28.5, size='2" conduit', doing='under the edge, along P-MID, up into the panel', sheet='E-101'),
    dict(id='KO4', what='data conduit', wall='E', at=112.0, z=-24.5, size='1-1/2" conduit', doing='under the edge, straight W under the drains, up into P-NIC', sheet='E-103'),
]

# ---------------------------------------------------------------- outlets and boxes: (no, x, y, wall it is in, AFF, circuit, kind)
# wall: a block wall's letter, or a stud wall's name with the side it faces
R_ = 18.0
_gap = [0.0, *[z for t in d.NICHE['shelves'] for z in (t - d.NICHE['t'], t)], d.NICHE['h']]      # the niche: the open spaces between floor, shelves and head
NICHE_Z = [round(4 * (a + b)) / 8 for a, b in zip(_gap[::2], _gap[1::2])]      # outlet 35: one in the middle of each space, to 1/8"
OUTLETS = [
    (2, d.X_SIDE - d.H6, 16, 'P-SIDE W', R_, 22, 'duplex'), (3, d.X0, 28, 'W', R_, 22, 'duplex'), (4, 37.5, d.Y_OFF - d.H6, 'P-OFF S', R_, 22, 'duplex'),
    (5, d.X_SIDE - d.H6, 80, 'P-SIDE W', R_, 22, 'duplex'),
    (6, 24, d.Y_MID - d.H6, 'P-MID S', 62, 2, 'dryer'), (7, d.X_LAU - d.H6, 172, 'P-LAU W', 48, 17, 'washer'),
    (8, d.X_LAU + d.H6, 180, 'P-LAU E', 44, 18, 'gfci'), (9, 134, d.Y_WET + d.H6, 'P-WET N', R_, 18, 'gfci'),
    (10, 134, d.Y_WET - d.H6, 'P-WET S', 44, 18, 'gfci'), (11, 106, d.Y_WET - d.H6, 'P-WET S', R_, 18, 'gfci'),
    (12, d.X_BE, 137, 'P-BED E', R_, 21, 'duplex'), (13, 236, d.Y_MID - d.H6, 'P-MID S', R_, 21, 'duplex'), (14, 326, d.Y_MID - d.H6, 'P-MID S', R_, 21, 'duplex'),
    (15, d.X1, 164, 'E', R_, 21, 'duplex'), (16, 341.2, d.Y_CLO + d.T4 / 2, 'P-CLO N', R_, 21, 'duplex'),
    (17, d.X0, 204, 'W', 48, 15, 'gfci'), (18, d.X0, 244, 'W', 44, 14, 'gfci'), (19, d.X0, 252, 'W', R_, 16, 'gfci'), (20, d.X0, 316, 'W', 6, 1, 'range'),
    (21, d.X0, 340, 'W', 44, 13, 'gfci'), (22, 158, d.Y1, 'N', 40, 13, 'gfci'), (23, 115, d.Y_MID + d.H6, 'P-MID N', R_, 20, 'duplex'),
    (24, 262, d.Y_MID + d.H6, 'P-MID N', R_, 20, 'duplex'), (25, 326, d.Y_MID + d.H6, 'P-MID N', R_, 20, 'duplex'),
    (26, d.X1, 220, 'E', R_, 19, 'duplex'), (27, d.X1, 340, 'E', R_, 19, 'duplex'), (28, 316, d.Y1, 'N', R_, 19, 'duplex'), (29, 217, d.Y1, 'N', R_, 19, 'duplex'),
    (30, d.X0, 388, 'W', 48, 27, 'duplex'),
    (32, 292, 0, 'S', 24, 26, 'wp'), (34, d.NOOK, 372, 'R', 44, 26, 'wp'), *[(35, d.X_NIC - d.H6, 127.5, 'P-NIC W', z, 25, 'duplex') for z in NICHE_Z],
    (36, d.X1, 340, 'E', 80, 19, 'duplex'),                           # a provision (G-003), over outlet 27 in the same cell
]
# fixed connections: id, x, y, wall, AFF, circuit, what
FIXED = [('RH', d.X0, 324, 'W', 70, 16, 'range hood'), ('WHB', d.X0, 388, 'W', 60, 5, 'water heater: cable box'), ('AC1', 292, 0, 'S', 36, 6, 'ODU-1 disconnect'),
         ('AC2', d.W, 156, 'E', 36, 9, 'ODU-2 disconnect'), ('AC3', 108, 0, 'S', 36, 10, 'ODU-3 disconnect'), ('ED', d.W, 180, 'E', 45, 0, 'emergency disconnect'),
         ('VS', d.X_LAU + d.H6, 152, 'P-LAU E', 98, 25, 'ERV: switch, over the dropped ceiling')]
PANEL = dict(x=246.0, y=d.Y_MID + d.H6, w=14.5, z=(33.0, 66.0))
T3 = dict(x=66.75, z=94.0, w=14.0, h=8.0)                             # the dryer's air: a grille on each face of P-MID over the door D3, above its header, the bay open between them
HOB = dict(x=d.X_NIC - d.H6, y=112.0, z=16.0)                         # the data pull box, at the back of the office's niche under its lowest shelf, in wall P-NIC between two of its studs

CIRCUITS = {
    1: ('Range, 24" induction', 40, 2, '8'), 2: ('Dryer', 30, 2, '10'), 5: ('Water heater', 30, 2, '10'), 6: ('Heat pump, bedroom', 15, 2, '12'), 9: ('Heat pump, living room, 120 V', 20, 1, '12'),
    10: ('Heat pump, office', 15, 2, '12'), 13: ('Kitchen counters: N end, W1 table', 20, 1, '12'), 14: ('Kitchen counter, S end', 20, 1, '12'), 15: ('Refrigerator', 20, 1, '12'),
    16: ('Range hood, outlet 19', 20, 1, '12'), 17: ('Washer', 20, 1, '12'), 18: ('Both baths', 20, 1, '12'), 19: ('Living room, N and E', 20, 1, '12'),
    20: ('Living room, S', 20, 1, '12'), 21: ('Bedroom', 15, 1, '14'), 22: ('Office', 20, 1, '12'), 23: ('Lights: kitchen, living, porch', 15, 1, '14'),
    24: ('Lights: other rooms; alarms', 15, 1, '14'), 25: ('ERV, attic light, network niche', 15, 1, '14'), 26: ('Outside outlets', 20, 1, '12'), 27: ('Hot water pump', 20, 1, '12'),
}

# ---------------------------------------------------------------- lights: id, x, y, kind, switch; round: ceiling; bar: on a wall, AFF of its middle
LIGHTS = [
    ('K1', 62, 326, 'round', 'a'), ('K2', 62, 262, 'round', 'a'), ('K4', 122, 300, 'round', 'a'),
    ('L1', 214, 322, 'round', 'b'), ('L2', 304, 322, 'round', 'b'), ('L3', 304, 240, 'round', 'b'), ('L4', 214, 226, 'round', 'b'),
    ('Xd', 159, d.L, 'wall', 'c'),
    ('U1', 62, 165, 'round', 'd'), ('O1', 48, 44, 'round', 'e'), ('O2', 48, 112, 'round', 'e'),
    ('H1', d.X_LAU + d.H6, 162.5, 'bar', 'f'), ('H2', 132.4, 112, 'round', 'f'), ('M1', 149, d.Y_WET - d.H6, 'bar', 'g'), ('M3', 150, 28, 'round', 'h'),
    ('B1', 232, 72, 'round', 'i'), ('B2', 304, 72, 'round', 'i'), ('B3', 232, 146, 'round', 'i'), ('B4', 304, 146, 'round', 'i'), ('C1', 232.25, 29.5, 'small', 'j'), ('C2', 305.25, 29.5, 'small', 'j'), ('W1', 20, 401, 'round', ''), ('T1', 215, 152, 'attic', ''),
]
BAR_Z = 80.0
# switch places: (x, y, wall, letters)
SWITCHES = [(159, d.Y1, 'N', 'abc'), (234, d.Y_MID + d.H6, 'P-MID N', 'b'), (91, d.Y_MID + d.H6, 'P-MID N', 'ad'), (42, d.Y_OFF - d.H6, 'P-OFF S', 'e'), (91, d.Y_OFF + d.H6, 'P-OFF N', 'd'),
            (138, d.Y_MID - d.H6, 'P-MID S', 'f'), (d.X_BW, 92, 'P-BED W', 'gh'), (233.5, d.Y_MID - d.H6, 'P-MID S', 'ij')]
ALARMS = [('S1', 148, 228, 'LIVING, smoke + CO'), ('S2', 268, 112, 'BEDROOM, smoke + CO'), ('S3', 70, 78, 'OFFICE, smoke')]


# ---------------------------------------------------------------- drains: inside bottom of the pipe, inches below FF; the 3" main runs W along y = MAIN_Y
MAIN_Y, MAIN_END = 70.0, 176.0


def main_inv(x):
    """The main falls 1/4" per ft to the W and passes the outside of wall W 15" below FF."""
    return 15.0 - x / 12 * 0.25


def branch(x, length):
    return main_inv(x) - length / 12 * 0.25


_mid = lambda k: (d.FIX[k]['box'][0] + d.FIX[k]['box'][2]) / 2
WYE = dict(sink=142.0, shower=134.0, mbwc=_mid('MB WC'), laundry=100.0, kitchen=31.0)      # where each one joins the main; the laundry's keeps W of the data riser in P-NIC
# (no, what, size, x, y, below FF)
_hb, _mb = (_mid('HB WC'), 110.75), (_mid('MB WC'), 80.25)
_lx = WYE['laundry']
_ly = 157.0 - (d.X_LAU - _lx)                                         # the 45 degree bend under the laundry's wall
_ll = math.hypot(d.X_LAU - _lx, 157.0 - _ly)
DRAINS = [
    (1, 'CO-2, up to the floor', '3"', MAIN_END, MAIN_Y, main_inv(MAIN_END)),
    (2, 'Half bath toilet', '3"', *_hb, branch(_hb[0], _hb[1] - MAIN_Y)),
    (3, 'toilet drain joins the main', '3"', _hb[0], MAIN_Y, main_inv(_hb[0])),
    (4, 'Master bath sink, vent V1', '2"', 142.0, d.Y_WET, branch(142.0, d.Y_WET - MAIN_Y)),
    (5, 'sink joins the main', '2"', 142.0, MAIN_Y, main_inv(142.0)),
    (6, 'Shower trap, its outlet', '2"', 142.0, 28.9, branch(134.0, 44.0)),
    (7, 'shower joins the main', '2"', 134.0, MAIN_Y, main_inv(134.0)),
    (8, 'Master bath toilet', '3"', *_mb, branch(_mb[0], _mb[1] - MAIN_Y)),
    (9, 'toilet joins the main', '3"', _mb[0], MAIN_Y, main_inv(_mb[0])),
    (10, 'Washer, half bath sink, V3', '2"', d.X_LAU, 157.0, branch(_lx, _ly - MAIN_Y + _ll)),
    (11, 'bend, 45 degrees', '2"', _lx, _ly, branch(_lx, _ly - MAIN_Y)),
    (12, 'laundry joins the main', '2"', _lx, MAIN_Y, main_inv(_lx)),
    (13, 'Kitchen sink', '2"', 20.0, 271.0, branch(31.0, 205.0)),
    (14, 'bend, 45 degrees', '2"', 31.0, 260.0, branch(31.0, 190.0)),
    (15, 'kitchen joins the main', '2"', 31.0, MAIN_Y, main_inv(31.0)),
    (16, 'Wall W, outside of the block (KO1)', '3"', 0.0, MAIN_Y, main_inv(0.0)),
    (17, 'CO-1; 4" sewer from here', '3"', -30.0, MAIN_Y, main_inv(-30.0)),
]
_n = {q[0]: (q[3], q[4]) for q in DRAINS}
DRAIN_LINES = [([_n[1], _n[17]], 3), ([_n[2], _n[3]], 3), ([_n[4], _n[5]], 2), ([(142.0, 23.5), _n[6], (142.0, 62.0), _n[7]], 2), ([_n[8], _n[9]], 3), ([_n[10], _n[11], _n[12]], 2), ([_n[13], _n[14], _n[15]], 2)]
V1_AT, V3_AT = (142.0, d.Y_WET), (d.X_LAU, 153.0)
VENT_LINES = [[V1_AT, (142.0, 64.0), (VENT[0], 64.0), VENT], [V3_AT, (d.X_LAU, 64.0)]]      # in the attic

# ---------------------------------------------------------------- water: attic trunks (plan), drops in the walls
SERVICE = [(d.X_BED, -38.0), (d.X_BED, 16.0)]                         # it rises in P-BED; the main shutoff there, behind a panel in the closet
TRUNK = [(48.0, 398.0), (48.0, 159.0), (138.0, 159.0), (138.0, 103.0), (d.X_SIDE, 103.0), (d.X_SIDE, 38.0)]      # hot, return and cold side by side, LANE apart; W-E between the vent V3 and the light U1
LANE, LAGGED = 3.0, dict(hot=1.45, ret=1.45, cold=0.95)               # middle to middle; the radius of each in its foam
COLD_MAIN = [(d.X_BED, 16.0), (d.X_BED, 103.0), (138.0, 103.0)]
KIT_DROP, KIT_TEE = (28.0, d.Y_MID), (48.0, 204.0)                    # its branch leaves the trunk N of P-MID
LAU_DROP = (d.X_LAU, 166.0)                                           # S of truss 8

# ---------------------------------------------------------------- fresh air.  The supply goes level through the walls: a lined box S of the ERV, from it a straight pipe W to the office, one E to the bedroom
SR_Y = dict(bedroom=107.5, office=113.5)                              # both in one stud bay of P-BED and of P-SIDE; 6" apart, so that no voice goes straight through the box
SR_X = 131.5                                                          # the living room's pipe, off the office's, N along P-LAU, in a stud bay of P-MID
SA_BOX = (PORT_W - 5, 104.5, PORT_W + 5, 120.0)                       # the supply's box
RISER_Y, ELBOW = 178.25, 6.0                                          # where OA and EA turn up into the attic, then W and E; the radius of their bends
RA_BOX, RA_Z = (PORT_E - 5, 110.0, PORT_E + 5, 120.0), 93.875         # the exhaust's box, over EG-1; its pipe to EG-2 lies low, between two joists, under the bedroom's supply
BOX_TOP, LINED = 102.0, 22.0                                          # top of both boxes; the last part of the pipes to office and bedroom, lined
GRILLE = (6.0, 6.0)                                                   # every grille in a wall, w x h; the lined ends have its size, 4 x 4 inside
LINED_ENDS = [(d.X_SIDE - d.H6, SR_Y['office'] - 3, d.X_SIDE - d.H6 + LINED, SR_Y['office'] + 3), (d.X_BE - LINED, SR_Y['bedroom'] - 3, d.X_BE, SR_Y['bedroom'] + 3)]
# grilles (id, x, y, what, cfm, boost); all but EG-1 stand in a wall: its face, AFF
GRILLES = [('SR-1', d.X_SIDE - d.H6, SR_Y['office'], 'office', 10, 25), ('SR-2', d.X_BE, SR_Y['bedroom'], 'bedroom', 20, 50), ('SR-3', SR_X, d.Y_MID + d.H6, 'living', 10, 25), ('EG-1', PORT_E, 114.0, 'half bath', 20, 50), ('EG-2', PORT_E, d.Y_WET - d.H6, 'master bath', 20, 50)]
GRILLE_WALL = {'SR-1': ('P-SIDE W', PORT_Z), 'SR-2': ('P-BED E', PORT_Z), 'SR-3': ('P-MID N', PORT_Z), 'EG-2': ('P-WET S', RA_Z)}
# ducts: in the attic (kind, size, points), straight from the riser to the eave beside P-MID, in R-8 with a vapor jacket; over the dropped ceiling, inside the house (kind, size, points, AFF).  UP: where they pass through the flat ceiling
DUCTS = [('OA', '6"', [(PORT_E, RISER_Y), (d.W + 8.0, EAVE_Y)]), ('EA', '6"', [(PORT_W, RISER_Y), (-8.0, EAVE_Y)])]
JACKET, FOAM = 5.0, 1.0                                               # a 6" duct in R-8: its radius over all; the foam board round its flat piece
LOW_DUCTS = [
    ('OA', '6"', [(PORT_E, ERV_BOX[3]), (PORT_E, RISER_Y)], PORT_Z), ('EA', '6"', [(PORT_W, ERV_BOX[3]), (PORT_W, RISER_Y)], PORT_Z),
    ('RA', '4"', [(PORT_E, RA_BOX[1]), (PORT_E, d.Y_WET - d.H6)], RA_Z), ('RA', '6"', [(PORT_E, ERV_BOX[1]), (PORT_E, RA_BOX[3])], PORT_Z),
    ('SA', '6"', [(PORT_W, ERV_BOX[1]), (PORT_W, SA_BOX[3])], PORT_Z), ('SA', '4"', [(SA_BOX[0], SR_Y['office']), (d.X_SIDE - d.H6, SR_Y['office'])], PORT_Z),
    ('SA', '4"', [(SA_BOX[2], SR_Y['bedroom']), (d.X_BE, SR_Y['bedroom'])], PORT_Z), ('SA', '4"', [(SR_X, SR_Y['office']), (SR_X, d.Y_MID + d.H6)], PORT_Z),
]
UP = [('OA', PORT_E, RISER_Y), ('EA', PORT_W, RISER_Y)]


def supply_run(i):
    """Inches from the ERV to supply grille i along the pipe's middle, and its bends (the turn in the box counts as one)."""
    x, y = next(g[1:3] for g in GRILLES if g[0] == i)
    u = SR_Y['bedroom' if i == 'SR-2' else 'office']
    return (ERV_BOX[1] - u + PORT_W - SR_X + y - u, 2) if i == 'SR-3' else (ERV_BOX[1] - u + abs(x - PORT_W), 1)


FLAT, FLAT_FROM = (10.0, 3.25), 36.0                                   # the two outdoor ducts near the eaves: a flat piece, w x h, a stock size as large as the 6" pipe, from this far inside the block's outside face, where the roof gets too low for the jacket
WALK = (207.0, 24.0, 223.0, 168.0)                                    # the boards in the attic, over the wool


PUMP_BUTTONS = [('BT1', 91, d.Y_MID + d.H6, 42.0), ('BT2', d.X_BW, 92, 42.0)]
DATA = [('J1', HOB['x'], 112, 42.0, 'niche, in the office'), ('J2', 94.6, 24, 18.0, 'office, P-SIDE'), ('J3', 268, d.Y_MID + d.H6, 18.0, 'living room, P-MID'), ('J4', 244, d.Y_MID - d.H6, 18.0, 'bedroom, P-MID'), ('J5', 212, 300, 0.0, 'living room ceiling')]
EAVES = [('J6', 40, d.L + d.NOOK + 8, 'nook, NW corner'), ('J7', 322, 366, 'N, E of the porch'), ('J8', d.W + 8, 366, 'NE corner'), ('J9', -8, -8, 'SW corner'), ('J10', d.W + 8, -8, 'SE corner')]


def wall_at(kind, at):
    """Distance along block wall `kind` of the plan coordinate at (y on W, R, E; x on N, S, B)."""
    w = m.W[kind]
    return abs(at - (w.a[1] if kind in 'WRE' else w.a[0]))


def boxes(wall):
    """Boxes in block wall `wall`: (label, distance along it, AFF, outside?)."""
    out = []
    for no, x, y, w, z, c, k in OUTLETS:
        if w == wall:
            out.append((str(no), wall_at(wall, y if wall in 'WRE' else x), z, k == 'wp'))
    for i, x, y, w, z, c, what in FIXED:
        if w == wall:
            out.append((i, wall_at(wall, y if wall in 'WRE' else x), z, i.startswith(('AC', 'ED'))))
    for x, y, w, s in SWITCHES:
        if w == wall:
            out.append(('$' + s, wall_at(wall, x), 48.0, False))
    for i, x, y, k, s in LIGHTS:
        if k == 'wall' and wall == 'N':
            out.append((i, wall_at('N', x), 72.0, True))
    return out


def check_heat_pumps():
    """The maker's clearances, the beams, the dryer's hood, room at the disconnects, the alarms."""
    hood = next(h for h in HOLES if h['id'] == 'DV')
    for h in HEADS:
        H, (x0, y0, x1, y1) = head(h), head_box(h)
        lo, hi = h['z'] - H['h'] / 2, h['z'] + H['h'] / 2
        assert H['low'] <= lo <= H['high'], (h['id'], 'height')
        assert all((d.vault(x) if y0 > d.Y_MID else d.CEILING) - hi >= H['over'] for x in (x0, x1)), (h['id'], 'too close to the ceiling')
        q = next(b for r in d.ROOMS if r['name'] in (h['room'], 'KITCHEN + ' + h['room']) for b in r['box'])
        west, east = (H['left'], H['right']) if h['out'] < 0 else (H['right'], H['left'])      # seen from the front: P-OFF has W at the left
        assert x0 - q[0] >= west and q[2] - x1 >= east, (h['id'], 'too close to a side wall')
        assert h['wall'] not in m.W, (h['id'], 'on a block wall')
        for k, (p, q) in enumerate(zip(h['drain'], h['drain'][1:])):  # the condensate runs over the headers of the doors it passes
            for o in m.DOOR.values():
                w = next(r for r in d.PARTITIONS if r['id'] == o['wall'])
                i = 0 if w['a'][1] == w['b'][1] else 1
                if abs(p[1 - i] - w['a'][1 - i]) < .1 and abs(q[1 - i] - w['a'][1 - i]) < .1 and min(p[i], q[i]) < o['at'] + o['ro'] and max(p[i], q[i]) > o['at']:
                    top = d.BARN['ro_h'] + 7.25 if o['hinge'] == 'barn' else d.DOOR_RO_H + 5.5
                    end = min(max(o['at'] if q[i] < p[i] else o['at'] + o['ro'], min(p[i], q[i])), max(p[i], q[i]))
                    assert drain_z(h, k) - abs(end - p[i]) / 12 * h['fall'] - .53 > top, (h['id'], 'condensate cuts the header of', o['mark'])
        assert 16 * 12 <= line_length(h) <= 25 * 12, (h['id'], 'line set', line_length(h) / 12)
        hole = next(q for q in HOLES if q['id'] == 'LS-' + h['id'][-1])
        assert m.beam_bottom(hole['wall'], wall_at(hole['wall'], hole['at'])) - hole['z'] - hole['dia'] / 2 >= 8 and lo + H['hole'][0] > hole['z'], (hole['id'], 'a course under the beam, and falling')
        for i, x, y, t in ALARMS:
            assert math.hypot(max(x0 - x, 0, x - x1), max(y0 - y, 0, y - y1)) >= 36, (i, 'too close to', h['id'])
    for k in ODU_BOX:
        side, (a, b) = odu_wall(k), odu_span(k)
        i_ = 0 if side == 'S' else 1
        if side == hood['wall']:
            away = max(a - hood['at'], hood['at'] - b)
        else:
            away = math.dist(m.W[hood['wall']].at(wall_at(hood['wall'], hood['at'])), ((a + b) / 2, 0) if side == 'S' else (d.W, (a + b) / 2)) - (b - a) / 2
        assert away - hood['dia'] / 2 >= 120, (k, 'less than 10 ft from the dryer hood')
        for o in d.OPENINGS:
            assert o['wall'] != side or not (a < o['mid'][i_] + o['w'] / 2 and b > o['mid'][i_] - o['w'] / 2), (k, 'in front of', o['mark'])
        for i, x, y, w, z, c, what in FIXED:                          # 30" x 36" of free floor in front of a switch, the switch anywhere within the 30"
            if w == side and i[:2] in ('AC', 'ED'):
                s = (x, y)[i_]
                assert s - 3 >= b or s + 3 <= a, (i, 'behind', k)
                spans = [odu_span(r) for r in ODU_BOX if odu_wall(r) == side]
                assert any(not any(s + q < hi and s + q + 30 > lo for lo, hi in spans) for q in range(-27, 0)), (i, 'no room in front')


def strip():
    """The free way W-E in the attic beside P-MID: the N face of the truss before it, the board on the wall's attic side."""
    return max(y for y in d.TRUSSES if y < EAVE_Y) + .75, d.Y_MID - d.H6


def apart(p, a, b):
    """From the point p to the line a-b."""
    n = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2
    t = 0 if n == 0 else min(1, max(0, ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / n))
    return math.dist(p, (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))


def check_attic():
    """The ERV's two outside ducts beside P-MID: one bend each, room for jacket and foam, and nothing else in their way."""
    s, n = strip()
    for k, size, pts in DUCTS:
        assert len(pts) == 2, (k, 'more than one bend in the attic')
        assert all(s <= y - JACKET and y + JACKET <= n + .5 for x, y in pts), (k, 'its jacket meets the truss or P-MID')
        assert s <= EAVE_Y - FLAT[0] / 2 - FOAM and EAVE_Y + FLAT[0] / 2 + FOAM <= n, (k, 'its flat piece meets the truss or P-MID')
        for x, y in [q for v in VENT_LINES for q in v] + [q[1:3] for q in LIGHTS if q[3] == 'attic']:
            assert apart((x, y), *pts) >= JACKET + 1.25, (k, 'on the way of a vent or a lamp', x, y)
        for a, b in zip(TRUNK, TRUNK[1:]):                            # the water lines cross one of them once, at a right angle; no line runs beside it
            assert abs(a[0] - b[0]) < .1 or min(abs(a[1] - y) for _, y in pts) >= JACKET + LANE + LAGGED['hot'], (k, 'on the way of the water lines')
        assert max(WALK[3], d.HATCH['y'] + d.HATCH['h']) <= min(y for _, y in pts) - JACKET, (k, 'over the boards or the hatch')
        assert d.deck_under(FLAT_FROM) - 1.5 - (m.DUCT_Z + JACKET) >= 3.5, (k, 'no room for wool over its jacket under the roof')
        for w in 'WE':                                                # the conduits that come down through the tie beam under it
            assert all(abs(m.W[w].at(b[1])[1] - EAVE_Y) >= FLAT[0] / 2 + FOAM + .5 for b in boxes(w) if b[0] != 'ED'), (k, 'over the conduit of a box in wall', w)
    y, u = TRUNK[1][1], next(q for q in LIGHTS if q[0] == 'U1')
    assert y - LANE - LAGGED['hot'] >= V3_AT[1] + 1.19 and y + LANE + LAGGED['cold'] <= u[2] - 2, 'the water lines W-E pass between the vent V3 and the box of the light U1'
    assert abs(LAU_DROP[1] + .75 - min(d.TRUSSES, key=lambda t: abs(t - LAU_DROP[1]))) >= .75 + .3, 'the laundry drop comes up into a truss'


def check():
    for o in d.OPENINGS:                                              # no box in the grouted course under a window
        if o['kind'] not in ('round', 'door'):
            bad = [b[0] for b in boxes(o['wall']) if o['s'] - 16 < b[1] < o['e'] + 16 and o['sill'] - 9 < b[2] < o['sill'] + 1
                   and not any(p['wall'] == o['wall'] and p['s0'] <= b[1] <= p['s1'] for p in d.POURS)]
            assert not bad, (o['mark'], 'box in its sill course', bad)
            bad = [b[0] for b in boxes(o['wall']) if o['s'] < b[1] < o['e'] and b[2] < o['head']]
            assert not bad, (o['mark'], 'box under it: no conduit gets down to there', bad)
    inv = [main_inv(x) for x in (0, 31, MAIN_END)]
    assert inv[0] > inv[1] > inv[2] > 4 + 3.5 + 3, inv                  # under the 4" slab, and under the shower's recess
    ea, oa = (c['at'] for c in CAPS)
    assert math.dist(ea, oa) >= 120, 'fresh air cap too close to the exhaust cap'
    for o in d.OPENINGS:                                              # 3 ft from the exhaust to a window that opens, 10 ft from any outlet to the fresh air
        if o['kind'] != 'fixed':
            assert math.dist(ea, o['mid']) - o['w'] / 2 >= 36, (o['mark'], 'too close to the exhaust cap')
    assert all(math.dist(oa, m.W[h['wall']].at(wall_at(h['wall'], h['at']))) >= 120 for h in HOLES if h['id'] in ('DV', 'HV')) and math.dist(oa, VENT) >= 120
    check_attic()
    x0, y0, x1, y1 = next(r['box'] for r in d.ROOMS if r['name'] == 'HALF BATH')[0]
    assert x0 <= ERV_BOX[0] and ERV_BOX[2] <= x1 and y1 >= ERV_BOX[3] and ERV_Z + d.ERV['h'] + 1.5 <= d.CEILING and ERV_Z >= d.LOW_CEILING + d.GYP, 'the ERV does not fit over the dropped ceiling'
    joist, plate = d.LOW_CEILING + d.GYP + d.LOW_FRAME, d.BEAM_TOP + .5 - 3      # top of the dropped ceiling's joists; under the walls' top plates
    assert PORT_Z - 3 >= joist and PORT_Z + GRILLE[1] / 2 <= plate, 'the supply pipes pass between the joists and the top plates'
    assert PORT_E + 2 < LINED_ENDS[1][0] and LINED_ENDS[0][2] < SR_X - 2 - 6, 'the lined ends stand clear of the exhaust pipe and of the branch to the living room'
    assert d.LOW_CEILING + d.GYP <= RA_Z - 2 and RA_Z + 2 < PORT_Z - 2 and RA_BOX[1] >= SR_Y['bedroom'] + 2 and RA_BOX[3] < ERV_BOX[1], 'the exhaust pipe passes under the supply pipe'
    assert all(min(abs(q - j) for j in d.LOW_JOISTS) >= .75 + r for q, r in ((PORT_W, 5), (PORT_E, 5), (next(q[1] for q in LIGHTS if q[0] == 'H2'), 3))), 'boxes, pipe and light lie between the joists'
    assert math.dist(next(q[1:3] for q in LIGHTS if q[0] == 'H2'), (SA_BOX[0], 112)) >= 5.5, 'the light H2 under the supply box'
    assert RISER_Y - ELBOW - ERV_BOX[3] >= 18 and RISER_Y + 3 + 1.5 <= y1, '18 in. of straight duct at the ports OA and EA, and room for the jacket'
    h, c = d.ERV_HATCH, (d.ERV['over'] - d.ERV['w']) / 2
    assert min(ERV_BOX[1] - c - h['y'], h['y'] + h['h'] - ERV_BOX[3] - c) >= .75, 'the ERV with its ports does not come straight down through its hatch'
    assert all(h['x'] + .75 <= x <= h['x'] + h['w'] - .75 and h['y'] + .75 <= y <= h['y'] + h['h'] - .75 for x, y in CHAINS), 'the plates of its chains meet the frame of the hatch'
    assert {h['x'] - .75, h['x'] + h['w'] + .75} <= set(d.LOW_JOISTS) and h['y'] - 1.5 >= RA_BOX[3], 'the frame of the hatch: two joists, and a piece across, clear of the boxes'
    assert ERV_Z + d.ERV['h'] <= d.CEILING - 1.5 and RAILS[0][1] - 1.75 >= RA_BOX[3] and RAILS[1][1] + 1.75 <= RISER_Y - 3, 'the rails pass over the ERV, clear of boxes and risers'
    y = next(g[2] for g in GRILLES if g[0] == 'EG-1')
    assert RA_BOX[1] <= y - 3.5 and y + 3.5 <= RA_BOX[3], 'EG-1 is in the floor of its box'
    for h in (d.HATCH, d.ERV_HATCH):                                  # nothing on the ceiling reaches over a hatch or its trim: the lid has to open
        for i, x, y, r in [(q[0], q[1], q[2], {'round': 5.5, 'small': 3.75}[q[3]]) for q in LIGHTS if q[3] in ('round', 'small')] + [(q[0], q[1], q[2], 2.8) for q in ALARMS] + [(q[0], q[1], q[2], 5.7) for q in GRILLES if q[0] not in GRILLE_WALL]:
            away = math.hypot(max(h['x'] - x, 0, x - h['x'] - h['w']), max(h['y'] - y, 0, y - h['y'] - h['h']))
            assert away >= r + 2.5, (i, 'over the edge of a hatch')
    for i, x, y, t in ALARMS:                                         # 3 ft from any supply grille
        assert all(math.dist((x, y), g[1:3]) >= 36 for g in GRILLES if g[0][0] == 'S'), (i, 'too close to a supply grille')
    check_heat_pumps()
    assert abs(_lx - d.X_NIC) >= 6, 'the data riser in P-NIC meets the laundry drain'
    ls, p = next(h for h in HOLES if h['id'] == 'LS-3'), m.PART['P-SIDE']['box']      # inside the wall's studs, clear of the shower's tile
    assert p[0] + d.PLY < ls['at'] - ls['dia'] / 2 and ls['at'] + ls['dia'] / 2 < p[2] - d.PLY, 'LS-3 is not inside P-SIDE'
    for w in m.WALLS:
        grout = [s for s, k in m.BARS[w.name] if k != 'gable']
        things = [(h['id'], wall_at(w.name, h['at']), h['z'], h['dia'] / 2) for h in HOLES if h['wall'] == w.name] + [(b[0], b[1], b[2], 2.0) for b in boxes(w.name)]
        for i, s, z, r in things:
            pour = [p for p in d.POURS if p['wall'] == w.name and p['s0'] <= s <= p['s1'] and p['z0'] <= z <= p['z1']]
            assert z + r <= m.beam_bottom(w.name, s), (w.name, i, 'in the tie beam')
            for o in d.OPENINGS:
                assert o['wall'] != w.name or not (o['s'] - 2 < s < o['e'] + 2 and o['sill'] - 8 - r < z < o['head'] + r), (w.name, i, 'in opening or sill course', o['mark'])
            if pour:
                continue
            off = abs((s - 4 + 4) % 8 - 4)                                # from the middle of its cell, which is 5.85" wide between the webs
            assert off < .01 or (any(h['id'] == i for h in HOLES) and off + r <= 2.92), (w.name, i, s, 'not inside one cell')
            assert all(abs(s - g) > 4 for g in grout), (w.name, i, s, 'in a grouted cell', grout)
            assert not any(q['wall'] == w.name and q['s0'] < s + r and q['s1'] > s - r and q['z0'] < z + r and q['z1'] > z - r for q in d.GROUTS), (w.name, i, 'in block grouted for the porch')
    o, h = m.DOOR['D3'], T3
    assert o['at'] <= h['x'] - h['w'] / 2 and h['x'] + h['w'] / 2 <= o['at'] + o['ro'] and h['z'] - h['h'] / 2 >= d.DOOR_RO_H + 5.5 and h['z'] + h['h'] / 2 <= d.CEILING - 3, 'grille T-3 over the door D3'
    return True


if __name__ == '__main__':
    print(check())
