"""The house: every size and position that the drawings, the report and the 3D model use.

EDIT THIS FILE, then run  python cmu-e/gen_cmue.py   (see README.md)

Units: INCHES.  Axes: x = plan east (right), y = plan north (up), z = up from the finished floor (FF).
Origin: the SW corner of the concrete block, outside face.  Everything outside is on the 8" block module.

A one-story accessory dwelling: a 29'-4" x 30'-0" rectangle of 8" block with a 5'-4" square nook at its NW corner (water
heater and pantry), square corners only, a gable roof on trusses with the ridge N-S, vaulted over the kitchen and living
room.  What each choice is for: NOTES.md.
"""


def ft(feet, inches=0.0):
    return feet * 12.0 + inches


NAME = 'CMU-E'
DATE = '2027-01-02'

# ---------------------------------------------------------------- block walls
WALL_T = 7.625                      # 8" block, actual; joints 3/8"
JOINT = 0.375
W, L = ft(29, 4), ft(30)            # the main rectangle
NOOK = ft(5, 4)                     # the nook, square, N of the NW corner
FOAM_T, COATS_T = 1.5, 0.5          # EIFS: foam board R-5.7; glue, base coat, mesh, finish
SKIN = FOAM_T + COATS_T             # block face to finished face

# corners, clockwise from the SW; walls between them, named by the side they face (B: the nook's N wall, R: its E return)
CORNERS = [('K1', (0.0, 0.0)), ('K2', (0.0, L + NOOK)), ('K3', (NOOK, L + NOOK)), ('K4', (NOOK, L)), ('K5', (W, L)), ('K6', (W, 0.0))]
WALLS = ['W', 'B', 'R', 'N', 'E', 'S']      # wall i runs from corner i to corner i + 1

X0, Y0 = WALL_T, WALL_T             # inside faces
X1, Y1 = W - WALL_T, L - WALL_T
XN, YN = NOOK - WALL_T, L + NOOK - WALL_T   # the nook's inside faces, E and N

# ---------------------------------------------------------------- heights
FF_GRADE = 7.0                      # finished floor above the finished ground at the walls
RAISE = 8.0                         # the ground is raised this much at the walls and falls back to today's: that makes the fall of 6" in the first 10 ft (R401.3)
FF_GROUND = FF_GRADE + RAISE        # finished floor above today's ground; the surveyor's levels settle it
BANK = dict(flat=24.0, fall=1.0, slope=3.0, porch=16.0)      # the raised ground: a strip beside the walls and its fall, then 1 in `slope` down to today's ground; porch: only this far from the porch's N edge, because of tree T6
BLOCK_H = 88.0                      # 11 courses; the tie beam sits on them
WIN_HEAD = 80.0                     # head of every window: one course below the beam, which is a course deeper over each window in walls W, E and S
BEAM_H = 16.0                       # W, E, S: level, two courses of bond beam block, grouted solid
BEAM_LAP = 16.0                     # its third course, over a window, runs on this far past each jamb, at least
BEAM_TOP = BLOCK_H + BEAM_H         # 8'-8": the trusses' bearing
BEAM_MIN = 12.0                     # the sloping beam on walls N and B, poured in forms like R's: least depth over the stepped block
PLATE = 1.5                         # treated plate on the beam
GYP = 0.625
CEILING = BEAM_TOP + PLATE - GYP    # 8'-8 7/8"

# ---------------------------------------------------------------- slab and ground
SLAB_T = 4.0
EDGE_W, EDGE_D = 16.0, 22.0         # thickened edge: width at the bottom from the block's outside face; finished floor to its bottom
PORCH_SLAB = dict(top=-4.0, slope=0.25 / 12, t=4.0, edge=(12.0, 12.0), joint=0.5)  # top at wall N; falls N; as large as PORCH; its open edges thickened
# its face: float swirls, the color of the floor inside, a water repellent in the pores.  The stain comes first: it is water based and does not enter concrete that turns water away
PORCH_FINISH = dict(float='light swirl finish, made with a magnesium float', cure=28, stain='SureCrete Eco-Stain in "Safari Tan", diluted 1:1 with water', repellent='penetrating silane/siloxane water repellent, such as Prosoco Siloxane PD or Ghostshield Siloxa-Tek 8500')

# ---------------------------------------------------------------- roof
PITCH, VAULT = 4 / 12, 2.5 / 12     # the roof; the ceiling over the kitchen and living room
RIDGE_X = W / 2
HEEL = 6.0                          # the trusses' height at the outside face of the block, plate to top
DECK = 19 / 32
SEAM = 1.5                          # standing seams
OVERHANG = 12.0                     # past the finished wall, all round
OH = OVERHANG + SKIN                # past the block
TRUSS_OC = 24.0
TRUSSES = [2.0] + [TRUSS_OC * i for i in range(1, 15)]     # y of each truss's middle; the first is the S gable's, on the beam of wall S
RAFTER = (1.5, 7.25)                # the nook: 2x8 rafters, wall W to wall R, 24" apart
NOOK_RAFTERS = [362.0, 384.0, 408.0]
OUTLOOKER = 3.5                     # 2x4 on edge over the sloping beam, carries the N overhang
R_BLOCK = 104.0                     # wall R: 13 courses, then its beam up to the rafters
DRIP = OH + 1.15                    # the drip edge at the eaves, out from the block: the water falls off here
STONE = dict(t=3.0, size='3/4" to 1-1/2"')      # washed stone under it, in the top of the raised ground, m.STONE: its depth, its size
DOWN = (4.0, 'round PVC')           # X-6: downspouts
GUTTER = dict(w=6.0, h=5.0, fall=1 / 16, hanger=16.0)      # X-6; fall: in. per ft
PORCH = dict(x0=NOOK, x1=308.0, y0=L, y1=L + NOOK, under=102.0, slope=1 / 12, rafter=(1.5, 5.5), oc=24.0,
             posts=[(217.0, L + NOOK - 12.0), (304.0, L + NOOK - 12.0)], post_w=5.5, beam=(3.0, 9.25))      # the middle post stands between D1 and W2; slab and roof end even with the nook's N wall and slab edge; under: its soffit at wall N; it falls N, to 8'-0 5/8"
LANDING = dict(w=60.0, deep=36.0, t=5.0)      # by the owner: pavers on top of today's ground, N of the porch, in line with D1; t: in all
HATCH = dict(x=192.0, y=121.0, w=30.0, h=22.5)             # attic hatch, in the bedroom ceiling between two trusses, clear of the light B3


LOW_CEILING = 91.0                  # 7'-7": the half bath's dropped ceiling, with the ERV and its inside ducts over it
LOW_FRAME = 3.5                     # its 2x4 joists, on edge, N-S
LOW_JOISTS = tuple(108.75 + 14.25 * i for i in range(6))     # their middles along x: two frame the hatch, the boxes and pipes of the ERV lie between them
ERV_HATCH = dict(x=138.0, y=122.25, w=27.0, h=36.0)         # the clear opening in it, under the ERV: room for its ports and for the plates it hangs on
WOOL = (3.5, 5.5)                   # attic: mineral wool batts, R-15 between the chords, R-23 across them


def deck_under(x):
    """Underside of the roof plywood over the plan point x, AFF."""
    return BEAM_TOP + PLATE + HEEL + PITCH * (x if x <= RIDGE_X else W - x)


def roof_top(x):
    """Top of the seams."""
    return deck_under(x) + DECK * (1 + PITCH ** 2) ** 0.5 + SEAM


def rake_beam_top(x):
    """Top of the sloping beam on walls N and B: under the plate and the outlookers."""
    return deck_under(x) - (OUTLOOKER + PLATE) * (1 + PITCH ** 2) ** 0.5


R_BEAM_TOP = deck_under(NOOK) - RAFTER[1] * (1 + PITCH ** 2) ** 0.5 - PLATE


def vault(x):
    """The kitchen and living room ceiling, AFF."""
    return CEILING + VAULT * max(0.0, min(x - X0, X1 - x))


# ---------------------------------------------------------------- openings in the block
# wall, start: along the wall clockwise to its first jamb (block module); w x h: opening; sill, head: AFF
OPENINGS = [
    dict(mark='WO', wall='W', s=48.0, w=32.0, sill=24.0, head=80.0, room='Office', kind='casement', note='opens'),
    dict(mark='WK', wall='W', s=264.0, w=40.0, sill=48.0, head=80.0, room='Kitchen, over the sink', kind='awning', note='opens; over the sink'),
    dict(mark='W1', wall='N', s=16.0, w=72.0, sill=40.0, head=80.0, room='Kitchen, over the table', kind='slider',
         note='both sashes slide, either side opens; stands on the granite counter (A-302); NO insect screen; safety glass'),
    dict(mark='W2', wall='N', s=160.0, w=72.0, sill=40.0, head=80.0, room='Living, E of the entry', kind='slider',
         note='both sashes slide, no counter; insect screen; safety glass'),
    dict(mark='D1', wall='N', s=102.0, w=44.0, sill=0.0, head=82.5, room='ENTRY, living', kind='door', note='42" leaf, opens out, hinges E; poured jambs'),
    dict(mark='RW1', wall='N', s=100.0, w=24.0, sill=114.0, head=138.0, room='Living, high, over the entry', kind='round', note='fixed; in a panel poured with the wall, its middle under the ridge, 12" W of the middle of D1; the porch roof meets the wall just under it (A-303, detail 8)'),
    dict(mark='WV', wall='E', s=48.0, w=72.0, sill=24.0, head=80.0, room='Living, the view', kind='fixed',
         note='one lite, no mullions; about 250 lb: glass lifter or three people'),
    dict(mark='WB', wall='E', s=216.0, w=72.0, sill=24.0, head=80.0, room='Bedroom', kind='twin casement',
         note='ESCAPE WINDOW: each sash 5.7 SF clear, 20" x 24" at least (R310); screens lift out by hand'),
    dict(mark='WM', wall='S', s=184.0, w=32.0, sill=40.0, head=80.0, room='Master bath, shower', kind='casement',
         note='obscure safety glass, in the shower wall (A-501)'),
]
# poured with the wall: s0, s1 along the wall, z0, z1.  One frame: a pier on each side of D1 and one lintel over D1 and the two windows, 16" past both on grouted block;
# the round window's panel, up to the sloping beam
POURS = [
    dict(id='PIER W', wall='N', s0=88.0, s1=102.0, z0=0.0, z1=80.0, what='poured pier W1 / D1, 14"'),
    dict(id='PIER E', wall='N', s0=146.0, s1=160.0, z0=0.0, z1=80.0, what='poured pier D1 / W2, 14"'),
    dict(id='LINTEL', wall='N', s0=0.0, s1=248.0, z0=80.0, z1=96.0, what='poured lintel over W1, D1 and W2, 20\'-8" x 16"'),
    dict(id='PANEL', wall='N', s0=88.0, s1=136.0, z0=112.0, z1=144.0, what='poured panel round RW1, 48" x 32"'),
]
# block with every cell grouted full, for the porch roof: s0, s1 along the wall, z0, z1; bars: the middle heights of the level ones in it
GROUTS = [
    dict(wall='N', s0=0.0, s1=248.0, z0=96.0, z1=112.0, bars=(99.0, 108.5), what="the bolts of the porch roof's ledger"),
    dict(wall='R', s0=8.0, s1=16.0, z0=64.0, z1=104.0, bars=(), what='the hanger of the porch beam'),
]
LEDGER_BOLTS = dict(z=(102.25, 105.5), oc=16.0)      # 1/2" anchors in two rows, one in each of the two grouted courses, every 16", staggered

BRACKETS = {'W1': (28.0, 52.0, 76.0)}      # under the granite counter: s of the grouted cells that hold them
GRANITE = dict(t=1.25, out=20.0, into=1.0, bed=0.125)          # thick, past the block outside, past it inside; its bed of sealant; honed
FRAME_AT = (1.25, 4.5)              # every window frame: its front and its back, in from the block's outside face: the screws through it stand clear of the block's edge
SILLS = dict(at=('WO', 'WK', 'W2', 'WV', 'WB'), wet='WM', gap=0.125, t=0.75, into=1.0, stock=(6.0, 74.0))      # the inside sills, honed marble, cut from stock pieces: from the frame's back to 1" past the block; short of each jamb by gap.  wet: in the shower, one sloped piece

# ---------------------------------------------------------------- stud walls: centerlines; none carries the roof
PLY = 0.5                           # plywood each face, by the owner
T6, T4 = 5.5 + 2 * PLY, 3.5 + 2 * PLY
H6 = T6 / 2
Y_MID = 186.0                       # P-MID: kitchen and living room / the rooms S of it
Y_OFF = Y_MID - 2 * H6 - 36.0       # P-OFF: laundry / office; the laundry is 36" clear
X_BW = X1 - 161.5                   # P-BED, baths / bedroom, a 2x4 wall: its face to the baths
X_BE = X_BW + T4                    # and to the bedroom, which is 13'-1" clear
X_BED = (X_BW + X_BE) / 2
X_LAU = X_BW - H6 - 54.0            # P-LAU: laundry / half bath
X_SIDE = 97.85                      # P-SIDE: office / baths
X_NIC = X_LAU - 18.0                # P-NIC: the office's niche / the half bath's shelves, which are 18" deep up to P-LAU's line
NIC_H = 80.0                        # its height, and the niche's
Y_WET = Y_MID - 2 * H6 - 84.0       # P-WET: half bath / master bath, with both toilets on it
Y_CLO = Y0 + 29.0 + T4 / 2          # P-CLO: the closet's front
Y_WH = 378.375                      # P-WH: removable panel, shelves / water heater; its face 1" from the shelves

PARTITIONS = [
    dict(id='P-MID', a=(X0, Y_MID), b=(X1, Y_MID), t=T6, doors=['D3', 'D4', 'D5'], what='kitchen and living / laundry, half bath, bedroom', type='FR1'),
    dict(id='P-OFF', a=(X0, Y_OFF), b=(X_LAU - H6, Y_OFF), t=T6, doors=['D2'], what='laundry, half bath / office', type='FR2'),
    dict(id='P-LAU', a=(X_LAU, Y_OFF - H6), b=(X_LAU, Y_MID - H6), t=T6, doors=[], what='laundry / half bath', type='FR2'),
    dict(id='P-SIDE', a=(X_SIDE, Y0), b=(X_SIDE, Y_OFF - H6), t=T6, doors=[], what='office / half bath, master bath', type='FR2'),
    dict(id='P-NIC', a=(X_NIC, Y_WET + H6), b=(X_NIC, Y_OFF - H6), t=T6, doors=[], h=NIC_H, grid=Y0, what='the niche of the office / shelves of the half bath', type='FR5'),
    dict(id='P-WET', a=(X_SIDE + H6, Y_WET), b=(X_BW, Y_WET), t=T6, doors=[], what='half bath / master bath', type='FR2'),
    dict(id='P-BED', a=(X_BED, Y0), b=(X_BED, Y_MID - H6), t=T4, doors=['D6'], what='baths / bedroom, closet', type='FR3'),
    dict(id='P-CLO', a=(X_BE, Y_CLO), b=(X1, Y_CLO), t=T4, doors=['D7', 'D8'], what='closet / bedroom', type='FR3'),
    dict(id='P-WH', a=(X0, Y_WH), b=(XN, Y_WH), t=T4, doors=[], what='pantry / water heater', type='FR4'),
]
# the niche: an opening in P-SIDE, y from `at`, as deep as the room between the office's face of P-SIDE and P-NIC; shelves: their tops AFF, how deep
NICHE = dict(wall='P-SIDE', at=Y_WET + H6 + 3.0, ro=Y_OFF - Y_WET - 2 * H6 - 6.0, h=NIC_H, shelves=(26.0, 37.0, 48.0, 59.0, 70.0), deep=9.0, t=0.75)
# the half bath's shelves: tops AFF of the 18" ones, and of the deep one that runs on over P-NIC, back to P-SIDE
LINEN = dict(z=(15.0, 31.0, 47.0, 63.0), deep=NIC_H + .75, t=0.75)
# the closet's pine shelf and rod along wall S, end to end: its top AFF, depth, thickness; cleat: the 1x4 under it on the block; rod: off the wall, its middle AFF, diameter; brackets between its ends
CLOSET = dict(z=70.75, deep=12.0, t=0.75, cleat=3.5, rod=(11.5, 68.0, 1.25), brackets=3)
# inside doors: at = the rough opening's low end along x (or y), RO width.  hinge: which end; swing: the side it opens to
DOORS = [
    dict(mark='D2', wall='P-OFF', at=47.5, ro=38.5, leaf=36, hinge='E', swing='S', where='Laundry / office'),
    dict(mark='D3', wall='P-MID', at=47.5, ro=38.5, leaf=36, hinge='W', swing='N', where='Kitchen / laundry'),
    dict(mark='D4', wall='P-MID', at=143.5, ro=38.5, leaf=36, hinge='W', swing='N', where='Living / half bath'),
    dict(mark='D5', wall='P-MID', at=189.5, ro=38.5, leaf=36, hinge='W', swing='S', where='Living / bedroom'),
    dict(mark='D6', wall='P-BED', at=49.0, ro=37.0, leaf=38, hinge='barn', swing='E', where='Bedroom / master bath'),
    dict(mark='D7', wall='P-CLO', at=201.0, ro=62.5, leaf=0, hinge='', swing='', where='Closet, W: open'),
    dict(mark='D8', wall='P-CLO', at=274.0, ro=62.5, leaf=0, hinge='', swing='', where='Closet, E: open'),
]
DOOR_H, DOOR_RO_H = 80.0, 82.5
BARN = dict(slab=(38.0, 84.0, 1.375), gap=0.75, ro_h=81.0, track=79.0, off=1.5)

# ---------------------------------------------------------------- rooms: name, where the name stands, clear boxes (x0, y0, x1, y1)
_m, _o = Y_MID - H6, Y_OFF - H6
ROOMS = [
    dict(name='KITCHEN', at=(112, 300), box=[]),
    dict(name='LIVING', at=(270, 318), box=[]),
    dict(name='KITCHEN + LIVING', at=None, box=[(X0, Y_MID + H6, X1, Y1), (X0, Y1, XN, Y_WH - T4 / 2)]),
    dict(name='OFFICE', at=(46, 84), box=[(X0, Y0, X_SIDE - H6, _o)]),
    dict(name='LAUNDRY', at=(62, 173), box=[(X0, Y_OFF + H6, X_LAU - H6, _m)]),
    dict(name='HALF BATH', at=(150, 146), box=[(X_LAU + H6, Y_OFF - H6, X_BW, _m), (X_NIC + H6, Y_WET + H6, X_BW, _o)]),
    dict(name='MASTER BATH', at=(158, 64), box=[(X_SIDE + H6, Y0, X_BW, Y_WET - H6)]),
    dict(name='BEDROOM', at=(284, 76), box=[(X_BE, Y_CLO + T4 / 2, X1, _m)]),
    dict(name='CLOSET', at=(262, 29), box=[(X_BE, Y0, X1, Y_CLO - T4 / 2)]),
    dict(name='WATER HEATER', at=(17, 410), box=[(X0, Y_WH + T4 / 2, XN, YN)]),
]
# clear dimensions on A-101: a point, the direction (0: E-W, 90: N-S), where along it the figure stands (0 to 1)
SPANS = [((166, 233), 0, .37), ((146, 240), 90, .80), ((56, 62), 0, .40), ((78, 80), 90, .55), ((60, 152), 0, .40), ((80, 165), 90, .28),
         ((150, 130), 0, .24), ((156, 158), 0, .36), ((172, 150), 90, .86), ((149, 50.5), 0, .22), ((179, 66), 90, .24),
         ((278, 52), 0, .55), ((222, 64), 90, .50), ((300, 11.5), 0, .42), ((222, 22), 90, .5), ((40, 388), 0, .36), ((54, 402), 90, .5)]
LOW_BOX = [(X_LAU + H6, Y_OFF - H6, X_BW, _m), (X_SIDE + H6, Y_WET + H6, X_BW, _o)]      # the dropped ceiling: on over P-NIC to P-SIDE

# ---------------------------------------------------------------- products (examples; "or equal")
REF = dict(name='LG LRDCS2603S', w=32.75, d=35.0, h=69.875)
KSINK = dict(name='Advance Tabco FS-1-1818-24R', w=45.0, d=24.0, bowl=18.0, rim=37.0, h=43.0, gauge=14)      # chosen for its thick steel and its high rim
KSINK_LOW = dict(name='Regency 60S1181824RX', w=44.5, d=23.5, bowl=18.0, rim=34.75, h=43.75, gauge=16)        # the lower cost alternative: thinner steel, a lower rim; not drawn
KFAUCET = 'Advance Tabco K-1X: chrome, 8" centers, 12" spout'
RANGE = dict(name='IKEA ÖRMINGE 005.910.93, 24" induction', w=23.625, d=23.625, h=35.875)
ICE = dict(name='Hoshizaki KM-116BAK', w=23.75, d=24.0, h=33.0)
CTR = dict(w=30.0, d=28.0, z=(34.5, 36.0))
TBL24, TBL60 = 'Regency 600TSSB2424S', 'Regency 600TSSB2460S'
WASHER = dict(name='LG WM9901HBA', w=29.0, d=31.125, h=40.75, gap=4.0)
DRYER = dict(name='LG DLEX9900B, vented, electric', w=29.0, d=31.5, h=40.875, gap=5.0, port=17.375)
PEDESTAL = dict(name='WDP8B', h=13.625)
TOILET = dict(name='Glacier Bay N2428E-17', w=18.0, d=29.5, h=32.8, rough=12.0, gap=1.0)
HB_SINK = dict(name='Swiss Madison Chateau SM-WS325', w=29.9375, d=17.75, h=5.125, rim=34.0)
MB_SINK = dict(name='Miuara 22 x 15 pedestal', w=22.0, d=15.0, h=33.25)
FAUCET = 'Homewerks waterfall faucet: one hole, matte black, 1.2 gpm'
SHELVING = dict(name='The Shelving Store, chrome wire, 18" x 48", 5 shelves', w=48.0, d=18.0, h={'PANTRY': 74.0, 'SHELVES': 86.0})      # posts come from 54" to 96"
SHOWER_HEAD = 'SR SUN RISE 16" square, 304 stainless, brushed nickel'
WH = dict(name='Electric, 50 gal, 4,500 W; the owner\'s', w=21.0, h=59.0, stand=3.5, alarm=(14.0, 80.0))      # stand: a frame of treated 2x4s on edge, so that its pan drains out through the wall; alarm: the water alarm's box on the panel's face, x and AFF, over the loose shelves
# ports: the two on each short end, middle to middle; over: its length with them.  Both fans blow out (EA, SA) on the long side with its cord and display, OA and RA are on the other; each stream
# crosses to the other end.  Which end is the outdoor one depends on a damper and a shutter inside.  chain: the holes of its maker's L plates at the four lower corners, along it and across it
ERV = dict(name='Panasonic FV-11ES1', w=28.625, d=20.5, h=10.0, ports=12.875, over=33.375, chain=(31.0, 24.625))
# heat pumps, from the maker's data sheets; two lines: FX in the two small rooms, JX in the big one.  Heads: over, left, right: room round one, seen from the front (over: at the
# JX as its lines leave at the left); hole: the middle of its wall hole, up from the bottom and in from its left and right end
HEAD = {'FX': dict(w=39.28125, d=9.75, h=12.0, over=4.0, left=0.78, right=1.19, low=71.0, high=90.0, hole=(2.0, 2.78, 3.81)),
        'JX': dict(w=33.0, d=9.25, h=11.03125, over=4.91, left=0.78, right=1.19, low=71.0, high=90.0, hole=(1.69, 2.06, 3.59))}
ODU = dict(w=31.5, d=11.25, h={'FX': 28.125, 'JX': 21.625}, valve={'FX': 3.19, 'JX': 2.75}, pad=3.0, gap=8.0, side=14.0)      # gap: to the finish (4" at least); side: room at the valves; valves: its right end, seen from the front
SPLITS = {'OFFICE': ('6,000', 'MSZ-FX06NL', 'MUZ-FX06NLHZ', 'FX'), 'BEDROOM': ('6,000', 'MSZ-FX06NL', 'MUZ-FX06NLHZ', 'FX'),
          'LIVING': ('12,000', 'MSZ-JX12WL', 'MUZ-JX12WL', 'JX')}      # the last: its line; the JX runs on 115 V
LIGHT_BAR = 'Lithonia FMVCCLS 24IN, matte black'
LIGHT_ROUND = 'Sunlite 81384-SU, black, wet-listed'
FIBERGLASS = ('WO', 'WK', 'WV', 'WB', 'WM')
WINDOW_BASIS = 'Pella Impervia, fiberglass, impact glass, white'
SLIDER_BASIS = 'Wincore 8800 double slider, impact, white vinyl (FL16092.7)'      # W1, W2: no fiberglass slider with an approval for impact was found
RW1_BASIS = 'GIG Series 21000 fixed circle, bent aluminum frame, white (FL42324)'
DOOR_BASIS = 'Plastpro Smooth Series, solid, impact, FL15209.3 (R7)'

# ---------------------------------------------------------------- finishes
EIFS_COLOR = dict(brand='James Alexander Limewash', name='Marinia', sku='LWG028', rgb='#cdd3c4')
LIMEWASH = dict(brand='James Alexander Limewash Paint', name='Montagna Rossa', sku='LWG031', rgb='#a4604c')
WHITE = dict(name='Ghiaccio', rgb='#eceae4')
DOOR_COLOR = dict(name='Blu Notte', paint='Sherwin-Williams Emerald Urethane Trim Enamel, satin', rgb='#2f3f56')
BATH_PAINT = 'Benjamin Moore Aura Bath & Spa (532), matte'
STRIP = dict(z=84.0, h=11.25, t=0.75, wood='1x12 pine')      # on the block walls W, R, N and E of the kitchen and living room: its bottom 4" over the window heads
SPRING_WHITE = STRIP['z'] + STRIP['h']      # those walls: limewash color up to the strip, the ceiling's color above it
HOOD_BOX = dict(z=(73.0, 80.0), d=8.0, shelf=(12.0, 0.75))      # the cover over the range hood's duct: heights, depth; the pine shelf on it: depth, thickness
SCREEN = dict(name='Elite Screens Spectrum ELECTRIC128X2', w=121.7, d=3.1, drop=77.9, case=3.25, image=(108.5, 67.8))      # by the owner, after move-in: over all, lowered; the case's height is a guess

# ---------------------------------------------------------------- fixtures: kind, box (x0, y0, x1, y1), the side its front faces, number on A-101; later: may come after move-in (X-5)
SOFA = dict(name='IKEA STOCKHOLM, 3 seats', w=83.125, d=34.625, seat=(62.25, 23.25), cushions=3)
ARMCHAIR = dict(name='IKEA HAVBERG, swivels', w=26.0, d=39.0, seat=(25.25, 21.25), x=311.0)      # x: its middle, by wall N, clear of W2 and of the view window
OTTOMAN = 25.25                     # the chair's footstool, square, 3" in front of it
_kit = Y_MID + H6 + 6.5             # the refrigerator's door needs 6-1/2" at the wall
_ctr = _kit + REF['w'] + 1.0
_snk = _ctr + CTR['w'] + 1.0
_rng = _snk + KSINK['w'] + 1.0
_tbl = _rng + RANGE['w'] + 1.0
FIXTURES = [
    dict(id='REF', kind='ref', box=(X0 + 2, _kit, X0 + REF['d'], _kit + REF['w']), face='E', no=1),
    dict(id='CTR', kind='counter', box=(X0, _ctr, X0 + CTR['d'], _ctr + CTR['w']), face='E', no=5),
    dict(id='ICE', kind='ice', box=(X0 + 4, _ctr + 3, X0 + 4 + ICE['d'], _ctr + 3 + ICE['w']), face='E', no=0, later=True),
    dict(id='SINK', kind='ksink', box=(X0, _snk, X0 + KSINK['d'], _snk + KSINK['w']), face='E', no=6),
    dict(id='RANGE', kind='range', box=(X0, _rng, X0 + RANGE['d'], _rng + RANGE['w']), face='E', no=2),
    dict(id='TBL', kind='table', box=(X0, _tbl, X0 + 24, _tbl + 24), face='E', no=7),
    dict(id='PANTRY', kind='shelves', box=(X0 + .375, _tbl + 26, X0 + 48.375, _tbl + 44), face='S', no=9),
    dict(id='TABLE', kind='table', box=(86, Y1 - 24, 146, Y1), face='S', no=8),
    dict(id='SHELVES', kind='shelves', box=(93.6, Y_MID + H6, 141.6, Y_MID + H6 + 18), face='N', no=9),
    dict(id='WH', kind='wh', box=(42 - 10.5, 401 - 10.5, 42 + 10.5, 401 + 10.5), face='S', no=11),
    dict(id='DRYER', kind='dryer', box=(X0 + 5, 149.5, X0 + 5 + 31.5, 178.5), face='E', no=12),
    dict(id='WASHER', kind='washer', box=(X_LAU - H6 - 4 - 31.125, Y_OFF + H6 + 1, X_LAU - H6 - 4, Y_OFF + H6 + 30), face='W', no=13),
    dict(id='HB SINK', kind='hbsink', box=(X_LAU + H6, 147.5, X_LAU + H6 + 17.75, 147.5 + 29.94), face='E', no=14),
    dict(id='HB WC', kind='wc', box=(X_BW - 27, Y_WET + H6 + 1, X_BW - 9, Y_WET + H6 + 30.5), face='N', no=15),
    dict(id='LINEN', kind='linen', box=(X_NIC + H6, Y_WET + H6, X_NIC + H6 + 18, _o), face='E', no=17),
    dict(id='MB WC', kind='wc', box=(X_SIDE + H6 + 9, Y_WET - H6 - 30.5, X_SIDE + H6 + 27, Y_WET - H6 - 1), face='S', no=15),
    dict(id='MB SINK', kind='mbsink', box=(138, Y_WET - H6 - 15, 160, Y_WET - H6), face='S', no=16),
    dict(id='SHOWER', kind='shower', box=(X_SIDE + H6, Y0, X_BW, Y0 + 40), face='N', no=18),
    dict(id='DESK', kind='desk', box=(X0 + 1.5, Y0, X0 + 85.5, Y0 + 30), face='N', no=0),
    dict(id='DESK CHAIR', kind='deskchair', box=(40, Y0 + 32, 64, Y0 + 56), face='S', no=0),
    dict(id='BED', kind='bed', box=(230, _m - 94, 310, _m), face='S', no=0),
    dict(id='DAYBED', kind='daybed', box=(X1 - 90.5, Y_MID + H6, X1 - 5.5, Y_MID + H6 + 42), face='N', no=0),
    dict(id='SOFA', kind='sofa', box=(211, 276 - SOFA['w'] / 2, 211 + SOFA['d'], 276 + SOFA['w'] / 2), face='E', no=0),
    dict(id='ARMCHAIR', kind='armchair', box=(ARMCHAIR['x'] - ARMCHAIR['w'] / 2, Y1 - 1 - ARMCHAIR['d'], ARMCHAIR['x'] + ARMCHAIR['w'] / 2, Y1 - 1), face='S', no=0),
    dict(id='OTTOMAN', kind='ottoman', box=(ARMCHAIR['x'] - OTTOMAN / 2, Y1 - 4 - ARMCHAIR['d'] - OTTOMAN, ARMCHAIR['x'] + OTTOMAN / 2, Y1 - 4 - ARMCHAIR['d']), face='S', no=0),
    dict(id='ROUND TABLE', kind='round', box=(96, 250, 128, 282), face='N', no=0),
]
FIX = {f['id']: f for f in FIXTURES}
# the owner's round table and four captain's chairs: the top's width and height and the cushions' height are taped, all else is measured in photos against the top, to about 1/2"
ROUND = dict(h=30.0, t=1.1, foot=13.6, foot_at=10.0)           # height, thickness of the top, reach and direction of the crossed feet
CHAIR = dict(                                                   # x to the side, y from its back; pad and arm: half outlines
    w=23.1, d=21.2, mid=13.0,                                   # overall; y of the cushion's middle
    pad=[(0, 21.0), (3.1, 20.7), (6.7, 20.8), (8.2, 20.4), (9.2, 19.2), (9.2, 17.3), (8.5, 14.9), (8.6, 12.4), (8.4, 10.1), (7.6, 7.8), (5.8, 6.1), (3.8, 5.7), (0, 5.5)],
    arm=[(9.8, 17.8), (9.3, 15.3), (9.9, 13.0), (10.5, 10.8), (10.5, 8.6), (10.0, 6.7), (8.8, 4.8), (6.6, 3.3)], arm_w=2.1,
    crest=(14.4, 1.0, 0.5), seat_z=19.0, arm_z=(24.3, 25.1), crest_z=(29.6, 32.9))      # the rail: long, thick, bow; tops of cushion and arm; the rail's bottom and top
# as people leave them, not pushed in: the cushion's middle from the table's, and the way the chair faces, degrees from E; the whole group, feet of the
# table too, is turned by `turn` so that the ways past it and the circles of X-3 stay open
CHAIRS = dict(turn=76.0, at=[(-17.4, 14.8, -34.7), (3.5, 13.4, -111.8), (-10.3, -19.7, 67.4), (11.8, -13.4, 133.2)])

# ---------------------------------------------------------------- shower (A-501).  recess: of the slab, at the edge line and at the trench.  tile_w, tile_e: how far N the wall tile runs, on P-SIDE two whole tiles, on P-BED to the opening of D6
SHOWER = dict(edge=Y0 + 40.0, trench=(22.0, 25.0), outlet_x=142.0, fall=5 / 16, step=0.375, bath_fall=1 / 8, recess=(2.25, 3.125),
              tile_top=84.0, tile_w=Y0 + 48.0, tile_e=49.0, head=(X_SIDE + H6 + 24.0, Y0 + 20.0, 84.0), valve=(Y0 + 28.0, 44.0), hand=(Y0 + 12.0, 44.0), circle=(150.0, 40.5))

# ---------------------------------------------------------------- the lot: feet along the S property line from its W end (a), and in from it (n)
SITE_W_FT, SITE_S_FT = 38.0 + 7.75 / 12, 18.25       # the finished walls to the W line (at the SW corner, along the S line) and to the S line: 5' + trench 3' + 2' + trench 3' + 5' and 3" to spare, 1" in each gap
TRUE_N = 41.0                       # true north, degrees clockwise from plan north, by the survey's arrow
W_LINE = (0.22433, 0.97451)         # the W property line's direction, from the parcel's SW corner
RESIDENCE = (86.795, 46.482)        # the primary residence's nearest corner, in plan its SW one
RES_E, RES_F = (.2307, .9730), (-.9730, .2307)      # its directions, from the survey: along the side that faces the ADU, and out from it toward the ADU
RES_SIDE, RES_DEPTH = 28.2, 14.4    # ft of that side; of the next one, as far as it is drawn
RES_SE = 32.0                       # ft of the whole S side, to its plan SE corner: water, power and data come from there
PATIO = [(0.0, 9.86), (11.1, 9.86), (11.1, 13.86), (17.0, 13.86), (17.0, 9.86), (28.2, 9.86)]      # the concrete patio on that side: (along RES_E, along RES_F) from the corner, scaled off the survey
TREES = [
    dict(id='T1', name='Cedar', dbh=25.1, at=(17.756, 43.859)),
    dict(id='T2', name='Red maple', dbh=14.6, at=(80.458, 40.831)),
    dict(id='T3', name='Cedar, small', dbh=5.0, at=(80.689, 19.859)),
    dict(id='T6', name='Chinese tallow', dbh=14.3, at=(60.868, 62.813), hold=7.0),      # hold: no digging nearer to the bark, ft: the roots that hold it up
]
OAK = dict(id='T4', name='Oak, dead', dbh=36.0, at=(24.0, 0.0))
PALM = dict(id='T5', name='Palm', at=(32.13, 11.509), r=3.152)
SEPTIC = dict(gpd=200, fill=6.0, tank=(26.0, 15.05, 7.57, 5.0), gal=900, w=3.0,
              trench=dict(L1=(9.35, 5.333, 18.2), L2=(9.35, 10.333, 18.2), L3=(9.36, 15.333, 14.0), L4=(29.15, 5 + 1 / 12, 18.2)),
              reserve=dict(R1=(49.1, 5 + 1 / 12, 18.2), R2=(69.05, 5 + 1 / 12, 18.2), R3=(35.5, 10 + 1 / 6, 18.2), R4=(55.45, 10 + 1 / 6, 18.2)), credit=257, need=250)


def site(p):
    """Plan inches -> feet (a, n) on the lot."""
    return SITE_W_FT + (p[0] + SKIN) / 12, SITE_S_FT + (p[1] + SKIN) / 12


def res(u, v):
    """A point u ft along the residence's side and v ft out from it, on the lot."""
    return RESIDENCE[0] + RES_E[0] * u + RES_F[0] * v, RESIDENCE[1] + RES_E[1] * u + RES_F[1] * v
