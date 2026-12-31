"""CMU2 ADU design definition: EDIT THIS FILE, then run  python cmu2/gen_cmu2.py

Source: "11910 Hood Landing Rd. - IFP - 11.29.2026.pdf" sheets A100
(foundation plan, p10) and A200 (dimensioned floor plan, p12), with the
edits from cmu2/changeNotes.txt applied.  Values were taken from the PDF's
vector linework (scale 1/2" = 1'-0"), which agrees between the two sheets
within about 0.05".  Where the dimension text disagrees with the linework,
see README.md -> "PDF discrepancies".

Units: INCHES.  Use fi(feet, inches) for ft-in values and blk(n) for n 8"
modules, so  fi(7, 4) == blk(11) == 88.

Plan axes: +x = plan east (right on the sheet), +y = plan north (up).
Origin: the SW exterior block corner (office SW corner).

Anything with change='...' differs from the PDF.  The text says what
changed, and the drawing highlights it.
"""
import math

from cmu2_model import (SOLVE, Arc, Corner, Line, Opening, Partition, Room,
                       WallItem)


def fi(feet, inches=0.0):
    """feet + inches -> inches"""
    return feet * 12.0 + inches


def blk(n):
    """n nominal 8" CMU modules -> inches"""
    return n * 8.0


WALL_T = 7.625          # ACTUAL 8" CMU: 7-5/8" block (8" module = block + 3/8"
                        # joint).  Runs, openings and courses stay on the 8"
                        # module; the exterior block face is the stake line,
                        # so every interior block face sits 7-5/8" in from it.
# Interior block faces of the straight runs used to place partitions and
# casework (exterior faces: W x 0, N y 328, NT y 88, NE x 200)
W_IN = 0.0 + WALL_T             # W wall inside face (x)
N_IN = 328.0 - WALL_T           # N wall inside face (y)
NT_IN = 88.0 + WALL_T           # notch N wall (half bath S wall) inside face (y)
NE_IN = 200.0 + WALL_T          # notch E wall inside face (x)
DT = 8.0 - WALL_T               # how much further out a face is than at 8"
# Monolithic slab (owner, 2026-12-24): slab and thickened edge in one pour, the
# only foundation in the set; the EOR may propose another.  The edge's outside
# face is the exterior block face; its inside face is vertical, or slopes 45 deg at most where no pipe is near (S-101).
EDGE_W = 16.0           # thickened edge, from the exterior block face inward
EDGE_D = 22.0           # finished floor to the bottom of the edge
FF_GRADE = 9.0          # finished floor above finished grade (owner, 2026-12-28; 8" before).  The edge stays 22" deep: 13" into
#                         the ground, 12" the least (FBC-R R403.1.4)
# Poured concrete slabs fill the entry alcove (N) and the notch (S), wall to wall (owner, 2026-12-26, CMU2-19;
# pavers before): DOOR_SLAB_TOP at the back wall, falling away from it to DOOR_SLAB_PAST beyond the roof edge;
# the open outer edges thickened against washout.  Their own pour, never tied to the house slab.  gen_cmu2.door_slabs.
DOOR_SLAB_TOP = -5.0            # top at the back wall, from FF
DOOR_SLAB_SLOPE = 0.25 / 12      # 2.1%: the 2% minimum of FBC-R R401.3 (2023), to the next 1/4" per ft (owner, 2026-12-26)
DOOR_SLAB_PAST = 12.0
DOOR_SLAB_T = 4.0
DOOR_SLAB_EDGE = (12.0, 12.0)   # thickened edge: width at the bottom (also how far it runs on past the wall corners), depth from the slab's top
# Hose bibbs (owner, 2026-12-27): 4'-0" above grade; the rinse station's 4'-0" above the notch slab.  HB_UP: 0 while the
# sleeves of HB-1 and HB-2 clear the ladder wire in the joint 40" AFF: they lie 1" under it with FF 9" above grade (1" up with 8")
HB_ABOVE, HB_UP = 48.0, 0.0
DOOR_SLAB_JOINT = 0.5           # rubber strip against the house slab, sealed on top
# Exterior finish: EIFS (synthetic stucco) glued to the block, in place of 1/2" cement
# stucco on lath over the same foam (owner, 2026-12-25, CMU2-6).
INSUL_T = 1.5           # its foam: standard EPS board, R-5.7 (R-4 asked outside a block wall)
EIFS_T = 0.5            # allowance for glue bed, leveling, base coat, both meshes and finish
EMERG_Z = (48.0, 64.0)  # emergency disconnect's box above grade: its handle, 4" over the middle, at 5'-0"
EIFS_HI = 72.0          # ultra-high-impact mesh from the bottom edge up to here, above grade
# Its color, mixed into the finish coat, matched to a limewash the owner likes (owner, 2026-12-26)
EIFS_COLOR = dict(name='James Alexander Limewash', color='Marinia', sku='LWG028',      # A-301
                  url='https://jamesalexanderpaint.com/products/limewash-wall-paint-marinia-blue-green')
# Interior finishes: limewash straight on the bare block and CIP walls, no skim
# coat (owner, 2026-12-26, CMU2-12; it was a 1/4" cement skim coat, painted);
# nominal 1/2" plywood both faces of every stud partition.
# Room dimensions are finish face to finish face.
INT_SKIM = 0.0          # interior skim coat on concrete / CMU: none, the finish face is the block
LIMEWASH = dict(name='James Alexander Limewash Paint', color='Montagna Rossa', sku='LWG031',      # A-602
                collection='https://jamesalexanderpaint.com/collections/signature-limewash-color-collection',
                url='https://jamesalexanderpaint.com/products/limewash-wall-paint-montagna-rossa')
# The ceiling, and the block walls from the top of a cove up to it (owner, 2026-12-27, CMU2-23): in the kitchen and living room
# down to the level coves' tops, LEVEL_COVE (CMU2-36), and on the N walls to trim T's (CMU2-37); on P-WH's plywood too, kitchen face, over C1 and T
# (owner, 2026-12-31, CMU2-39: LIMEWASH_HIGH['wood']); all other plywood stays matte clear
LIMEWASH_HIGH = dict(color='Ghiaccio', range='Light & Airy',
                     url='https://jamesalexanderpaint.com/products/white-designer-limewash-paint?variant=49860557668628',
                     wood='P-WH')
# Master bath (owner, 2026-12-27): no limewash; bath paint in the same two colors: LIMEWASH on the bare block, LIMEWASH_HIGH
# on the ceiling and above the shower tile.  Primer: for masonry of pH 6 to 13; not a block filler, which hides the block
BATH_PAINT = dict(name='Benjamin Moore Aura Bath & Spa', no='532', finish='matte',
                  url='https://media.benjaminmoore.com/WebServices/prod/assets/stage/datasheets/TDS_0532/20200902%20532%20TDS%20US%20OKF.pdf',
                  primer='Sherwin-Williams Loxon Concrete & Masonry Primer/Sealer')
# Shower wall tile (owner, 2026-12-27, CMU2-23): laid flat, stacked, whole courses from the lowest floor up to the
# count given here; gen_sheets.shower_tile.  A "12 inch" tile is 11.81 to 12.  board: the backer;
# level: mortar that levels the block, so that the frame end's board finishes flush with it
SHOWER_TILE = dict(courses=7, w=24.0, h=(11.8125, 12.0), joint=0.125, board=0.42, level=0.25)
PLY_T = 0.5             # plywood skin over the studs, each face

# Precast lintels over every window and door in a block run (not the round
# window, which is above the plan cut and detailed at its elevation, and not
# penetrations).  The lintel sits on the jamb block at the opening's `head`
# and fills one 8" course.  Door lintels have a 2-1/2" recess (notch) in the
# underside across the full block opening, centred between equal bearings (a
# stock piece); a jamb pour runs up into the notch.  The notch takes the
# frame head, so a door's frame
# head is head + LINTEL_NOTCH (80 + 2-1/2 = 82-1/2" AFF).  Window lintels are
# flush: the rough opening tops out at head (80").
# Openings whose block pier between them is shorter than 2 x bearing share
# one lintel.
LINTEL_H = 8.0          # nominal height: one course
LINTEL_BEARING = 8.0    # nominal bearing each end: one half block
LINTEL_NOTCH = 2.5      # recess in the underside, over the opening
LINTEL_NOTCH_KINDS = ('door',)   # windows get flush lintels: RO head = head
# openings whose head is the CIP tie beam itself (the beam drops to the head;
# no precast lintel).  They keep their L# in the lintel schedule.
TIE_LINTEL = ('W3-MB',)
LINTEL_TYPE = '8x8 precast lintel (doors: 2-1/2" recess; windows: flush)'

# Roof / tie beam (elevations, cmu2/gen_elev.py).  Monoslope 2:12 rising to
# plan north (A300: low eave S, high eave N).  The CIP tie beam caps every
# block wall; its top is the roof bearing plane.  At the S (office south)
# wall the block is S_WALL_CMU high with a TIE_MIN beam on it; everywhere
# else the block stops at the highest whole course that keeps >= TIE_MIN of
# beam above it (stepping at 8" module joints).  Heights are taken at the
# exterior block face.
ROOF_SLOPE = 2 / 12
S_WALL_CMU = 80.0       # 6'-8" = 10 courses at the S wall
S_WALL_TIE = fi(1, 2 + 11 / 16) + 0.15 + 1.0   # 15.8375": clears L1 / L8 and
                                         # the 12" min. beam over the W3-MB head
                                         # (L7); +1" (Dec 19) raises the whole
                                         # tie-beam top / roof plane 1"
TIE_MIN = 12.0          # CIP tie beam, minimum depth everywhere
# No beam over the entry recess (CMU2-33, owner, 2026-12-29): the rafters bear on wall N and run on to the roof's
# N edge, gen_struct.entry_tails.  EOR to agree (S-001, question 6)
# Notch beam (Dec 24, owner; replaces the 10" aluminum beam): CIP, as wide as the
# block (8" nominal), flush with the office S block face, from the office SE block
# corner to the BD block face.  `depth` is at its S (low roof) face; its underside
# is level, so it is deeper at its N face.
NOTCH_BEAM = dict(depth=12.0)
# Roof (CMU2-7; was a 10-1/4" insulated panel), bottom to top.  Its lowest layer, the
# gypsum ceiling, has its face on the tie-beam top plane, so every inside height stays:
# the plates under the rafters stand RAFTER_SEAT proud of that plane.  R-20: 5-1/2" of
# open-cell foam (R-3.7 per in) sprayed on the underside of the deck, no roof vents.
# The energy code takes R-20 only on the conditions on G-003; if they fail, ROOF_R39.
ROOF_LAYERS = [('gypsum ceiling', 0.625), ('2x10 rafters', 9.25), ('plywood deck', 19 / 32)]
ROOF_T = sum(t for _, t in ROOF_LAYERS)            # 10.47": ceiling face to deck top
ROOF_BUILD = '5/8" gypsum + 2x10 rafters + 19/32" plywood'
RAFTER_SEAT = ROOF_LAYERS[0][1]
RAFTER_W, RAFTER_OC = 1.5, 16.0
ROOF_FOAM, ROOF_R = 5.5, 20
# the energy route the R-20 roof depends on (FBC-EC 9th Ed. R402.1 Exception 3, R407; G-003, M-102)
ENERGY = dict(ach50=3.0, seer2=16.5, hspf2=8.2, credits=dict(heat_pump=9, ductless=4), need=10,
              win_u=0.65, win_shgc=0.25)
# the fallback: same rafters, R-30 batts between them, an insulated nail base over the deck.
# `rise`: how much higher the roof top gets.  `inside`: closed-cell foam added under the R-20
# from below (in.), when only the last blower door test fails
ROOF_R39 = dict(batt=30, base_r=9.2, base=2.0, rise=2.0, u=0.027, inside=3.75)
ROOF_SEAM = 1.5         # standing-seam metal on top (seam height, assumed)
# its metal (owner, 2026-12-26, CMU2-16): bare, no paint.  AZ55 is the coating sold for bare use (painted: AZ50)
ROOF_METAL = dict(name='bare Galvalume', spec='ASTM A792, AZ55', finish='clear acrylic coat, no paint',
                  brackish='Julington Creek, 1.4 miles S')      # A-103; the nearest: notes/envelope.md
SOFFIT_T = 0.3125       # fiber cement under every overhang, the entry recess and the notch, painted EIFS_COLOR (A-103)
# Gutter on the low roof edges (owner, 2026-12-26, CMU2-18): S, BD and S2, all falling to the BD / S2 corner,
# the roof's lowest.  `fall`: in. per ft along the S edge, the only level one; BD's gutter runs parallel to its
# sloping edge, S2's leaves its own by the same amount, so the lips meet.  w x h: 6" K-style; lip: its back
# below the deck's top at the high ends; ds: downspout, 4" round PVC like the
# buried pipe (owner, 2026-12-26): od; `outlet`: the gutter's own, aluminum, its
# middle `out` from the gutter's back, an adapter under the fascia.  gen_cmu2.gutter.
GUTTER = dict(w=6.0, h=5.0, lip=0.5, fall=1 / 8, hanger=16.0, ds=4.0, od=4.5, outlet=(3.0, 4.0), out=1.9, gap=1.0,
              # its run (owner, 2026-12-27, CMU2-21): from an elbow `elbow` below the adapter's top, E along S2 under the
              # eave, its middle `off` the EIFS, clear of the ERV exhaust hood (ERV_HOOD), falling `fall` in. per ft; down at
              # the S2 / E corner, at `s` on S2, the middle of the corner cell.  `brackets`: s of the arms that carry it, each on
              # a grouted cell or the tie beam, 48" apart at most
              run=dict(elbow=6.5, off=8.75, fall=1 / 8, s=4.0, brackets=(52.0, 100.0, 148.0, 188.0), arm=12.0),
              # its foot, for now (CMU2-20): an elbow turned `turn` deg from straight out toward E, `reach` of pipe, its
              # middle z above grade at both ends, onto a splash block (w, l, h).  A rubber coupling at `joint` above
              # grade lets the foot come off for the later pipe
              foot=dict(reach=24.0, turn=45.0, z=(6.5, 5.5), joint=(13.0, 17.0), block=(12.0, 30.0, 3.0)),
              # LATER (owner, 2026-12-26, CMU2-20; X-5): the drain pipe: size; from the downspout straight out to
              # `off` the EIFS; from there `run` more to an open end in the bamboo grove, `end_s` from the S line, its opening
              # `up` above the ground.  Kept for it now: a strip `keep` wide, other lines `cross` deep or more in it
              pipe=4.0, pipe_off=20.0, pipe_run=300.0, pipe_end_s=240.0, pipe_up=6.0, keep=36.0, cross=18.0)
# the largest ERV exhaust hood that fits behind the downspout's run (CMU2-21, A-302 detail 6); its make is open.
# w x h flange, middle on the sleeve; d: out from the EIFS; it opens down
ERV_HOOD = dict(w=8.0, h=8.0, d=5.5)
# Where the corner stakes stand, by the owner's tapes of 2026-12-28 (gen_site.CORNER_TAPES).  Before: 13.0 and 25.5
# (2026-12-27); 11.5 and 25.5 in RA-26-01
SITE_S_FT = 12 + 10 / 12    # S2's EIFS face to the 216.73' S property line, parallel (2026-12-31: the stakes tape 13'-0 1/2", 13'-2")
SITE_W_FT = 23.78           # nearest EIFS to the 275.08' W line
WALL_GAP, HEAD_PLATE = 0.75, 1.5   # inside walls that do not carry the roof: slip gap between the
                        # head plate on the roof framing and the wall's own top plates (S-502/7)
ROOF_OVERHANG = 12.0    # past the EIFS face, everywhere except:
# Straight roof edges (offset line A extended to meet offset line B, skipping
# the walls between): N edge straight across N, 12" beyond B; S edge
# straight from the S wall over to BD (roofing the notch).
ROOF_STRAIGHT = [('W', 'B'), ('BD', 'S')]
ROOF_SHARP = True       # eave corners over any curved wall: straight edges
                        # run on to a sharp corner (no rounded eaves)
# plan run labels moved further out (in) where the roof edge runs close
# what the plans and elevations call a sleeve
PEN_NAMES = {'ERV-IN': 'ERV fresh air', 'ERV-OUT': 'ERV exhaust', 'RANGE-VENT': 'range hood vent',
             'DRYER-VENT': 'dryer vent', 'PLBG-VENT': ''}      # PLBG-VENT: the pipe has its own label
RUN_LABEL_SHIFT = {'S': 6, 'BD': 17, 'WN': 10, 'S2': 12}      # S2: off the CIP corner's label too
RUN_LABEL_ALONG = {'BD': -28, 'NE': -9, 'NT': 3, 'WR': -7}   # on the ANSI C plans: slid along the wall, clear of their neighbours
# sharp CIP corner labels: centre this far back from the block run's end (default 26)
CIP_LABEL_BACK = {'C_A7': 25}       # clear of the notch room name

# Chain walk starts here, walking CLOCKWISE (building interior on the right).
START = dict(x=0.0, y=0.0, heading=90.0)   # SW block corner, heading plan-north

# --------------------------------------------------------------------------
# Exterior block face, clockwise.  Arc.r = EXTERIOR-face radius.
# turn 'R' = right turn = convex corner; 'L' = left turn = concave corner.
# All Arcs are cast-in-place (CIP) concrete; Lines are CMU unless mat='CIP'.
# Two Line lengths are SOLVE: the closure solver finds them.
# --------------------------------------------------------------------------
# Master bath wall (K13-K18).  The A6 / A7 sweeps were DERIVED once and
# hardcoded: with E and S2 held at their previous lengths (K9-K13 moved 1/4"
# east by B) and NE
# extended to 4'-0" with K19 fixed, A6 (R20) / BD / A7 (R15) were solved to
# close the outline (BD came out 6'-8 1/2").  BD was then set to 6'-0" with
# the sweeps kept, then 6'-8" (8" of block added south of the window), then
# solved so E comes out exactly 41 modules (328", no CIP fill at A5): the
# extra 0.30" is a CIP sliver at the A6 end of BD (K15).  Then N went to
# 12'-8" (19 modules, D1 a true 4'-0"), moving K5-K12 2" west with B, E
# unchanged; the A6 / A7 split and the BD sliver were re-solved so S2 is
# exactly 16'-0" (no CIP at K13) with K18 / K19 fixed.  E and S2 (SOLVE)
# then come out 27'-4" / 16'-0".  A6 + A7 sweep = 120 deg.
# Then K18 / K19 moved 8" west (NE line x 208 -> 200, NT 6'-0" -> 5'-4") and
# A7 went to R24, with K1-K13 and K20-K22 fixed and A6 (so BD's angle)
# kept: BD was solved to put the A7 / NE tangent on the new NE line, 6'-8
# 5/16" -> 7'-2 5/16" (+6.02"); NE (K18 -> K19) came out 3'-1 1/4".
# Then A6 went to R24 and BD to exactly 6'-8" (10 modules), K1-K13, K19
# and the NE line fixed: the A6 / A7 split was solved so the A7 / NE
# tangent lands on the NE line (A6 69.068 -> 68.616 deg); NE came out
# 3'-5 3/8" (BD and NE 80" / 40" together would need the NE line 1.10" east).
A6_SWEEP = 68.61596050941358     # was 75
A7_SWEEP = 120.0 - A6_SWEEP
BD_LEN = fi(6, 8)                # 10 modules; 6'-11 5/16" in the PDF
# Dec 20 (owner): the A6 R24 curve -> a sharp cast-in-place corner.  S2 and BD
# keep their lines; each runs on to the intersection of the two exterior
# faces (A6's tangent length T past the old tangent points).  The block in
# each goes A6_BLOCK (8", one module) further; the rest of T on each side is
# a CIP leg poured with the corner (the corner itself turns A6_SWEEP).
A6_T = 24 * math.tan(math.radians(A6_SWEEP / 2))     # 16.38": old tangent -> corner
A6_BLOCK = 8.0
A6_CIP = A6_T - A6_BLOCK                             # 8.38" CIP leg each side
NE_LEN = 41.34394070793499       # 3'-5 3/8": the old A7 tangent -> K19 (y 88)
# Dec 24 (owner): the A7 R24 curve -> a sharp cast-in-place corner too, both
# wall lines unmoved.  BD is 8'-0" and NE 4'-0" of whole blocks.  BD's block
# (with its window) sits BD_SHIFT nearer the A6 corner than centring A6 would
# put it: half the 3 3/16" of BD's inside face that is poured there, which
# opens the BD / NE corner.
A7_T = 24 * math.tan(math.radians(A7_SWEEP / 2))     # 11.55": old tangent -> corner
BD_BLOCK, NE_BLOCK = fi(8, 0), fi(4, 0)
BD_SHIFT = (A6_CIP - WALL_T * math.tan(math.radians(A6_SWEEP / 2))) / 2      # 1.59"
BDC_CIP = A6_CIP - BD_SHIFT                          # 6.79" BD leg at A6
BDN_CIP = BD_LEN + A6_BLOCK + A7_T + BD_SHIFT - BD_BLOCK     # 5.13" BD leg at A7
NEC_CIP = NE_LEN + A7_T - NE_BLOCK                   # 4.89" NE leg at A7

# office E wall exterior face (x): 3/8" W of the 8" module (Dec 20, owner):
# S runs between two outside corners (its block came out 3/8" short) and NT
# between two inside corners (3/8" long), so S - 3/8" and NT + 3/8" make every
# head joint in both exactly 3/8"; NE, E, S2 and the footprint W of OE stay put
OE_X = 136.0 - 0.375

# HPWH option 1 (Dec 24, owner): the water heater alcove is square block, not
# an R24 CIP curve, and 8" wider to the E.  Its N face stays on the old curve's
# top (y 368, the line of B).  N_X0: plan x of N's start; things on N are placed
# at plan x - N_X0, so they stay put.
WH_N = fi(30, 8)              # y of the alcove's N face: 46 modules
N_X0 = 56.0                   # was 48

# NE bump corners (Dec 24, owner; branch HPWH): the A4 R24 curve -> a square block
# corner, and the A5 R24 curve (B / E, 120 deg inside) -> a sharp cast-in-place
# corner.  No wall line moves.  B and E each take A5_BLOCK (one module) more block;
# the rest of A5's tangent length is a poured leg.  B_X0: plan x of B's start.
# E_S0: how far E's start moved NW; add it to an s once measured from A5's tangent.
A5_T = 24 * math.tan(math.radians(60.0 / 2))         # 13.86": old tangent -> corner
A5_BLOCK = 8.0
A5_CIP = A5_T - A5_BLOCK                             # 5.86" CIP leg each side
B_X0, B_END = 200.0, 280.0                           # x: B's start; the old B / A5 tangent
E_S0 = A5_BLOCK

CHAIN = [
    Line('W', WH_N, 'West wall (office / laundry / kitchen / WH alcove)',
         change='HPWH option 1: 28\'-8" -> 30\'-8", replaces the A1 curve'),
    Corner('C_WHW', 'R', name='WH alcove NW corner', flip=True),
    Line('WN', N_X0, 'WH alcove north wall (block)',
         change='HPWH option 1: replaces the A1 R24 curve; 4\'-0" -> 4\'-8" (8" E)'),
    Corner('C_WHE', 'R', name='WH alcove NE corner', flip=True),
    Line('WR', WH_N - 328.0, 'WH alcove east return (block)',
         change='HPWH option 1: 8" E; 1\'-4" -> 3\'-4"'),
    # corner flips chosen for the bond: W, WN, WR and N lay with no cut block
    # and no stacked joint, WN and WR all full blocks
    Corner('C_NW', 'L', name='WH alcove / north wall inside corner', flip=False),
    Line('N', 200.0 - N_X0, 'North wall (W1 + front door D1)',
         change='HPWH option 1: 12\'-8" -> 12\'-0" (18 modules), the alcove takes 8" at its '
                'W end; W1, D1 and HW1-HW3 unmoved'),
    Corner('C_NB', 'L', name='North wall / NE bump inside corner', flip=True),
    Line('NB', WH_N - 328.0, 'NE bump west return (block)',
         change='replaces the R16 curve K5-K7 with a square block corner; 1\'-4" -> '
                '3\'-4": the A4 R24 curve is a square block corner too'),
    Corner('C_A4', 'R', name='NE bump NW corner'),
    # B: 5'-3 3/4" CIP flat in the PDF, then 4'-8" of CMU between the curves
    Line('B', B_END + A5_BLOCK - B_X0, 'NE bump flat (block; round window RW1 above)',
         change='PDF 3\'-10 1/16" CIP -> 4\'-8" CMU -> 7\'-4" (11 modules): 2\'-0" W to '
                'the square corner, 8" E into the sharp CIP corner; RW1 centred to the nearest block'),
    Line('BC', A5_CIP, 'B CIP leg at the NE bump / east wall corner', mat='CIP',
         change='new: A5 R24 curve -> sharp CIP corner (B block +8")'),
    Corner('C_A5', 'R', angle=60.0, name='NE bump / east wall corner (CIP, sharp)'),
    Line('EC', A5_CIP, 'E CIP leg at the NE bump / east wall corner', mat='CIP',
         change='new: A5 R24 curve -> sharp CIP corner (E block +8")'),
    Line('E', SOLVE, 'East wall (living / bedroom)'),
    Corner('C_SE', 'R', name='SE corner (bedroom) - stake reference'),
    Line('S2', SOLVE, 'South-east wall (bedroom / closet)'),
    Line('S2C', A6_CIP, 'S2 CIP leg at the master bath S corner', mat='CIP',
         change='new: A6 R24 curve -> sharp CIP corner (S2 block +8")'),
    Corner('C_A6', 'R', angle=A6_SWEEP, name='Master bath S corner (CIP, sharp)'),
    Line('BDC', BDC_CIP, 'BD CIP leg at the master bath S corner', mat='CIP',
         change='new: A6 R24 curve -> sharp CIP corner (BD block +8")'),
    Line('BD', BD_BLOCK, 'Master bath diagonal',
         change='6\'-11 5/16" at 45 deg -> 6\'-8" (10 modules) at 141.4 deg (6.4 deg off 45): '
                'A6 / A7 R24 with NE 8" west; window and 40" block at the A7 end; '
                '+8" block into the sharp CIP S corner (Dec 20), +8" into the sharp '
                'CIP N corner (Dec 24): 8\'-0"'),
    Line('BDN', BDN_CIP, 'BD CIP leg at the master bath N corner', mat='CIP',
         change='new: A7 curve -> sharp CIP corner (BD block +8")'),
    Corner('C_A7', 'R', angle=A7_SWEEP, name='Master bath N corner (CIP, sharp)'),
    Line('NEC', NEC_CIP, 'NE CIP leg at the master bath N corner', mat='CIP',
         change='new: A7 curve -> sharp CIP corner (NE block to 4\'-0")'),
    Line('NE', NE_BLOCK, 'Notch east wall (hose bibb/rinse station)',
         change='3\'-0" -> 4\'-0" (6 modules): 8" west (K19); sharp CIP N corner'),
    Corner('C_N1', 'L', name='Notch NE inside corner'),
    Line('NT', 200.0 - OE_X, 'Notch north wall (half-bath south wall)',
         change='5\'-8" -> 5\'-4" (8 modules): K19 8" west; half bath stays 7\'-6"; '
                '+3/8" (OE 3/8" W) for 3/8" head joints in real block'),
    # flip: NT runs through in course 2, OE in course 1, so NT (64") and OE
    # (88") both lay whole blocks corner to corner (no half block as the C_N2
    # corner unit, no stacked joint 8" from OE's N corner)
    Corner('C_N2', 'L', name='Notch NW inside corner', flip=True),
    Line('OE', fi(7, 4), 'Office east wall',
         change='7\'-2" -> 7\'-4" (8" module); half-bath shelf 1\'-4" -> 1\'-2"'),
    Corner('C_OSE', 'R', name='Office SE corner'),
    Line('S', OE_X, 'Office south wall',
         change='11\'-4" -> 11\'-3 5/8": OE 3/8" W for 3/8" head joints in real block'),
    Corner('C_SW', 'R', name='SW corner (office) - origin'),
]

# Point all other coordinates (stake-out table) are reported from.
STAKE_REF = 'C_SE'

# Corner stakes (out/cmu2_stakes.svg/.pdf): the 9 corners requested on
# "...IFP - 11.29.2026 - Corner Stake location requests.png", each the exact
# intersection of two extended wall faces of THIS design.  A ref is a Line id
# or 'ARC@heading' (tangent to the arc where the clockwise walk has that
# heading).  (id, description, ref_a, ref_b)
CORNER_STAKES = [
    ('ST1', 'NW: WH alcove NW corner', 'W', 'WN'),
    ('ST2', 'NE: bump flat x east wall', 'B', 'E'),
    ('ST3', 'SE: east wall x south-east wall (bedroom)', 'E', 'S2'),
    ('ST4', 'master bath S: SE wall x bath diagonal', 'S2', 'BD'),
    ('ST5', 'master bath N: bath diagonal x notch E wall', 'BD', 'NE'),
    ('ST6', 'notch NE inside corner', 'NE', 'NT'),
    ('ST7', 'notch NW inside corner', 'NT', 'OE'),
    ('ST8', 'office SE corner', 'OE', 'S'),
    ('ST9', 'office SW corner', 'S', 'W'),
]
CORNER_STAKE_REF = 'ST3'

# --------------------------------------------------------------------------
# Laundry appliances (owner, Dec 25): LG SIGNATURE WM9901HBA washer and DLEX9900B vented electric
# dryer, each on a WDP8B storage pedestal; the models may vary (owner, 2026-12-27), these large ones keep room for large ones.
#  Sizes are LG's spec sheets; gap = behind the machine
# (LG: washer 4" at least, dryer 5"), APPL_SIDE = the least beside it (LG 1").  The laundry is 36"
# clear N-S, between the wall faces at y 110 (office) and 146 (kitchen).  notes/interiors.md
PEDESTAL = dict(model='WDP8B', w=29.0, d=29.5, h=13.625)
# open / drawer: how far the door, and the pedestal's drawer, reach from the machine's back.
# min: LG's clearances; top = over the washer, over = to a shelf above the dryer, cord = how far
# from a side its receptacle may be, drain = the drain hose's top, above the washer's base
_LG = 'https://www.lg.com/us/support/products/documents/'
# url: the page a click on the machine opens; spec: LG's sheet, the sizes' source
_BB = 'https://www.bestbuy.com/product/lg-signature-'
WASHER = dict(model='WM9901HBA', w=29.0, d=31.125, h=40.75, gap=4.0, open=54.3125, drawer=44.75,
              min=dict(back=4.0, side=1.0, top=0.25, cord=60.0, drain=24.0),
              spec=_LG + 'WM9900HSA_WM9901HBA_LG_SIGNATURE_Spec_Sheets.pdf',
              url=_BB + '5-8-cu-ft-high-efficiency-stackable-smart-front-load-washer-with-steam-and-'
                  'ezdispense-brushed-black-steel/JJ8VPZWS2L/sku/6643766')
DRYER = dict(model='DLEX9900B', w=29.0, d=31.5, h=40.875, gap=5.0, open=53.375, drawer=45.5625,
             min=dict(back=5.0, side=1.0, front=1.0, over=18.0, cord=24.0),
             spec=_LG + 'DLEX9900S_DLGX9901S_DLEX9900B_DLGX9901B_LG_SIGNATURE_Spec_Sheets_Dryer.pdf',
             url=_BB + '9-0-cu-ft-stackable-smart-electric-dryer-with-turbosteam-and-ai-sensor-dry-'
                 'brushed-black-steel/JJ8VPZWHTL')
APPL_SIDE = 1.0
# The dryer's rear exhaust port: its centre `north` of the dryer's centre line and `up` above the
# bottom of the cabinet.  LG prints neither for this model: scaled from the rear view in its owner's
# manual, agreeing with LG's answer for the DLEX4000B (3-3/4" up).  Measure the dryer before coring
DRYER_PORT = dict(north=0.75, up=3.75)
# The dryer stands as far N as it may, 1" off the kitchen wall, which brings its port nearest an
# open cell (owner: the straightest duct)
DRYER_S = 149.25 - 6.5 / 2 - APPL_SIDE - DRYER['w'] / 2            # W run s (= y)
# the washer 1" off the office wall, leaving 6" at the switches beside the kitchen door
WASHER_S = 29.875                                                  # P-HALL-E s (y 125.5)
# The core for the 4" rigid duct: 4-1/2", inside the cell centred 11'-0" (5.2" clear), as near the
# port's line as it can be without cutting a web.  Its centre is 3/8" below the port, so the duct
# falls outward (owner: 1/4" at least); it crosses the bed joint at 16"
DRYER_VENT = dict(s=131.625, z=17.0, d=4.5)
# The passive transfer duct, office to kitchen across the laundry (M-101, T-1 / T-2): its centre
# AFF.  Over the dryer, so clear of LG's 18" above it, and under the office smoke alarm that
# shares the office face of P-OFF-N (A-402)
XFER = dict(dia=6.0, z=84.0)
# Laundry makeup air (owner, Dec 25; FBC-R 9th Ed. M1502.6.1: as the dryer's maker says, and LG
# asks a closet with doors for 48 sq in at 6'-0" or higher and 24 sq in within 1'-0" of the floor).
# High: T-3, a grille on each face of P-KIT-S centred over D4, the stud bay open between.  It
# sits between D4's header and the kitchen face's pipe cove box.  Low: the gap under D4
# (gen_sheets.D4_GAP).  LH_D4_Z: the laundry light over D4, on the header, under the grille
T3 = dict(w=20.0, h=6.0, z=96.5)
LAUNDRY_VENT_MIN = dict(high=48.0, high_z=72.0, low=24.0)             # sq in, sq in, AFF
LH_D4_Z = 87.0

# --------------------------------------------------------------------------
# Openings.  offset is measured on the EXTERIOR block face:
#   ref='start'/'end'  from that end of the run (corner or curve tangent
#                      point) to the nearest jamb
#   ref='center'       from the run's midpoint to the opening's center
# Run direction is clockwise: W runs S->N, N runs W->E, E runs NW->SE,
# S2 runs NE->SW, BD runs SE->NW, NE runs S->N, NT runs E->W, OE runs N->S.
# sill / head are rough-opening heights above finished floor (head 80" is
# assumed where the PDF does not say otherwise).
# --------------------------------------------------------------------------
# W1's counter and window (owner, 2026-12-26, CMU2-13; it was 2" mahogany and an OXXO unit).
# n is measured in from the outside block face, s from the W jamb.  Granite in one piece on flat
# stainless bars that lie on the grouted sill course: the block carries it, no brackets show.
# 1/2" x 4" bars: 250 lb on the outer edge over ONE bar is 3,200 in-lb; that bar takes 4,500
# (b t^2 / 6 at 0.9 x 30 ksi), a 3/8" x 3" one 1,900.  EOR to confirm bars and bolts
W1_CTR = dict(sill=40.0, bar_t=0.5, bar_w=4.0, bar_n=(-12.0, 7.0), bar_s=(8.0, 32.0, 56.0),
              bolts_n=(2.5, 5.5), stone=1.25, n=(-14.0, WALL_T + 2), joint=0.25, fall=0.125)
W1_CTR['top'] = W1_CTR['sill'] + W1_CTR['bar_t'] + W1_CTR['stone']        # 41-3/4" AFF, at the window
WIN_FRAME_D = 3.25      # a window frame's depth: W1's product; the others are drawn alike
W1_WIN = dict(name='Wincore 8800 Double Slider (XX), impact', approval='FL16092.4', frame_d=WIN_FRAME_D,
              max=(74.0, 63.0), u=0.29, shgc=0.25)
# centred in the finished wall: EIFS face to the inside face of the block
W1_WIN['n'] = (WALL_T - INSUL_T - EIFS_T - W1_WIN['frame_d']) / 2          # outside of the frame
W1_WIN['h'] = 80.0 - W1_CTR['top'] - 0.5                                  # stands on the counter

# Entry door D1 (owner, 2026-12-27: solid, 42", this approval).  frame: the widest the approval allows; dp: psf in,
# out, inswing; shim: its most, each side, so the rough opening is at most frame + 2 shim.  notes/envelope.md
ENTRY_DOOR = dict(name='Plastpro Smooth Series', approval='FL15209.3', rev='R7', frame=43.5, dp=(60, 65), shim=0.25,
                  url='https://www.floridabuilding.org/upload/PR_Instl_Docs/FL15209_R7_II_(f)%20Inst%2015209.3.pdf')
# Office door D2-OE: glazed, impact; read as 65 psf in notes/envelope.md, its drawing (size, swing) not read
D2_DOOR = dict(name='Plastpro fiberglass door, 3/4 lite of impact safety glass', approval='FL15210.4')
# Paint of the two outside doors (owner, 2026-12-27): the color of a limewash, in a hard washable enamel, NOT limewash
DOOR_PAINT = dict(name='Sherwin-Williams Emerald Urethane Trim Enamel', finish='satin', primer='Insl-X Stix', color='Blu Notte',
                  url='https://www.sherwin-williams.com/homeowners/products/emerald-urethane-trim-enamel',
                  color_url='https://jamesalexanderpaint.com/collections/blue-limewash-colors/products/limewash-paint-blu-notte-blue')
# Inside doors D3 to D6 and the barn door's slab D9 (owner, 2026-12-28, CMU2-27): solid core, for the sound, in DOOR_PAINT.
# lb: a solid MDF leaf, 36" x 80" and 38" x 84" x 1-3/8" at 48 lb/ft3, rounded up; a particle core is lighter
INT_DOOR = dict(h=80.0, ro_h=82.5, core='MDF or similar', t=1.375, lb=110, barn_lb=125, track_lb=200)
# Glass in a block-wall door (owner, 2026-12-27: the office door is 3/4 lite, fixed): w, h, and z, its foot
# above the door's bottom.  Typical 3/4 lite on a 30" slab; the maker's size counts
DOOR_LITE = {'D2-OE': dict(w=18.0, h=48.0, z=25.0)}

OPENINGS = [
    Opening('W3-OW', 'W', 'start', fi(3, 4), fi(2, 8), sill=24, head=80,
            label='W3 office W',
            change='RO 3\'-0" -> 2\'-8"; 3\'-2" -> 3\'-4" from S block face'),
    Opening('W3-K', 'W', 'start', fi(3, 4) + fi(2, 8) + fi(12, 8), fi(3, 4),
            sill=48, head=80, label='W3 kitchen',
            change='RO 3\'-0" -> 3\'-4"; 16" N (Dec 24), over the sink: '
                   '12\'-8" above office window'),
    Opening('W1', 'N', 'start', 64 - N_X0, fi(5, 4), sill=40, head=80, label='W1',
            note='24" deep granite counter on stainless bars, top @ 41-3/4" AFF, 2" inside interior face; '
                 'window stands on it, centred in the wall (A-302)',
            change='RO sill 40" AFF; add counter; 8" west (16" pier to D1); '
                   '6\'-0" -> 5\'-4": 8" more wall on the west side'),
    Opening('D1', 'N', 'start', 144 - N_X0, fi(4, 0), kind='door', sill=0, head=80,
            label='D1 entry', hand='LH', swing='in', leaf=fi(3, 6),
            cast=(2.0, 2.0), pier=(fi(1, 4), 0.0),
            note='4\'-0" (3 x 16") block opening; jamb pours 2" each side '
                 '(hinges on the east pour\'s face) -> 44" RO for a 42" '
                 'door; the 16" block pier to W1 and the 2" west pour are one '
                 '18" poured pier (W1 RO to D1 RO); insulation and EIFS run '
                 'across the pours',
            change='3\'-6" RO -> 4\'-0" masonry / 3\'-8" RO, cast jambs; '
                   '18" poured pier W1 / D1 (same ROs)'),
    Opening('RW1', 'B', 'start', blk(4), 24, kind='round', label='24" round fixed',
            high=24,
            note='on the block module nearest the middle of B; high: top ~12-16" below interior ceiling; '
                 'block wall now: opening + support detailed at its elevation',
            change='new'),
    Opening('W2-BR', 'E', 'end', fi(6, 8), fi(6, 0), sill=24, head=80,
            label='W2 bedroom', change='6\'-9" -> 6\'-8" from S block face'),
    Opening('W2-LV', 'E', 'end', fi(6, 8) + fi(6, 0) + fi(7, 4), fi(6, 0),
            sill=24, head=80, label='W2 living',
            change='8\'-0 1/2" -> 7\'-4" from bedroom window'),
    Opening('W3-MB', 'BD', 'end', fi(4, 8), fi(2, 8), sill=40, head=80,
            label='W3 master bath',
            change='RO 3\'-0" -> 2\'-8"; 56" block to the N corner, 8" block '
                   'to the S corner (both sharp CIP)'),
    Opening('D2-OE', 'OE', 'end', fi(3, 4), fi(2, 8), kind='door', sill=0, head=80,
            label='D2-OE office E', hand='RH', swing='out', leaf=fi(2, 6),
            note='30" door in the old W3 2\'-8" RO; opens into the notch, '
                 'hinges on the north jamb',
            change='W3 window -> 30" door, RH outswing (same RO and position)'),
    # High windows (Elevation-with-high-windows sheet): 2'-0" square fixed,
    # head just below the tie beam (the beam is their lintel).  Three evenly
    # spaced (48" centers) and centered on N (HW4, on W, dropped Dec 24).
    # Jambs on the 8" module.
    Opening('HW1', 'N', 'start', 64 - N_X0, fi(2, 0), high=24, label='HW1 high',
            change='new: high window'),
    Opening('HW2', 'N', 'start', 112 - N_X0, fi(2, 0), high=24, label='HW2 high',
            change='new: high window'),
    Opening('HW3', 'N', 'start', 160 - N_X0, fi(2, 0), high=24, label='HW3 high',
            change='new: high window'),
    # ERV sleeves, each centred on one block cell (owner, Dec 25: both hoods stay, the
    # exhaust duct doubles back over the unit; M-101).  Fresh air: in line with the unit's
    # port, course 11 (84" AFF).  Exhaust: S2 s 124, in the top course; 10'-4 1/2" from the
    # fresh air sleeve, corner to corner (FBC-R M1506: 10'-0")
    Opening('ERV-IN', 'E', 'end', 12 - 3, 6, kind='penetration', course=11,
            label='ERV fresh air', note='6" sleeve, east end of the bedroom closet, on a cell, in '
                                    'line with the ERV port',
            change='new; 11" S and one course down (Dec 25)'),
    Opening('ERV-OUT', 'S2', 'center', 24, 6, kind='penetration',
            label='ERV exhaust', note='6" sleeve on a cell, 2\'-0" SW of the S2 midpoint: '
                                      '>= 10\'-0" from ERV-IN',
            change='new; moved SW for the 10\' intake separation'),
    # appliance vents: the dryer's straight out from its port (DRYER_VENT), the range's behind the
    # range
    Opening('DRYER-VENT', 'W', 'start', DRYER_VENT['s'] - DRYER_VENT['d'] / 2, DRYER_VENT['d'], kind='penetration',
            z=DRYER_VENT['z'], note='4-1/2" core for the 4" rigid dryer duct, straight out from the port', change='new'),
    # range hood vent: straight out behind the range, course 15, until the kitchen cove became level (CMU2-36, 2026-12-31) and
    # crossed the duct's way up.  Now in course 12, right under the cove, 2'-1 1/2" N of the hood's outlet (HOOD_DUCT): the next
    # cell N that is 3'-0" (FBC-R M1506) from the operable W3-K (s 224-264, head 80").  A 6" duct; the hood 400 cfm at most (M1503.6).
    Opening('RANGE-VENT', 'W', 'start', 308.0 - 3, 6, kind='penetration',
            course=12, note='6" sleeve right under the cove, N of the range, on a cell; 3\'-0" '
                            'clear of W3-K; hood by the owner',
            change='one course under the level cove, 25-7/16" N (CMU2-36)'),
    # the one plumbing vent outlet (owner, Dec 25: no vent through the roof, and out on the W side):
    # the 2" pipe leaves the laundry on the face of P-KIT-S, in a sleeve cast in the tie beam midway
    # between its top and bottom bars (EOR), under the roof overhang, and turns up past the
    # roof's W edge (gen_sheets.vent_routes)
    Opening('PLBG-VENT', 'W', 'start', 144.5 - 1.75, 3.5, kind='penetration',
            z=112.6, note='3" sleeve in the tie beam for the 2" plumbing vent (P-102)', change='new'),
]

# --------------------------------------------------------------------------
# Things positioned along a wall run.  n0..n1 = distance inward from the
# exterior block face (negative = outside).
# --------------------------------------------------------------------------
WALL_ITEMS = [
    # Panasonic FV-11ES1 (basis of design), hung flat, 28-5/8" x 20-1/2" x 10" (maker's sheet):
    # 2'-0" or more of straight duct at all four ports (M-101)
    WallItem('ERV', 'S2', 'start', 45, 28.625, 10.25, 30.75,
             label='ERV', lbl_at=(-8.0, 20.5),
             note='hung in the bedroom closet, 2-3/8" off S2; label in the '
                  'box\'s E part (the closet depth dimension crosses its W part); Panasonic '
                  'FV-11ES1, 28-5/8 x 20-1/2 x 10 (basis of design), named in the M-101 notes',
             change='new; real size, 25" SW (Dec 25)'),
    WallItem('CTR', 'N', 'start', 64 - N_X0, fi(5, 4), *W1_CTR['n'],
             label='W1 counter (A-302)', lbl_at=(0, -3),   # outdoors: the 60 x 24 table is inside
             change='new; follows W1'),
    WallItem('SHWR', 'NE', 'end', 25, 6, -6, -2, label='hose bibb',   # same centre; a hose bibb since Dec 27
             lbl_at=(-8, -22)),                  # out in the notch, S of the NE dim
]

# --------------------------------------------------------------------------
# Interior wood partitions (centerlines, plan inches), from A200.
# These are NOT tied to the exterior chain.  If you move an exterior wall,
# move the partitions that meet it too.  doors = [(s0, s1)] along the
# polyline from its first point.
# Everything east of the half bath has been moved +4" in x (NT 5'-8" -> 6'-0").
# --------------------------------------------------------------------------
# finished thickness: 2x6 / 2x4 studs + PLY_T plywood each face
T6, T4 = 5.5 + 2 * PLY_T, 3.5 + 2 * PLY_T
KIT_Y = 149.25                       # kitchen / laundry N wall
# half bath door (Dec 19, 2): the east end of its rough opening is HB_DOOR_OFF
# from P-HB-E's plywood face: the front of the half bath toilet (TOILET_GAP +
# TOILET['d'], below; Dec 24 (2): 2-1/2" W with the 29.5" toilet).  Interior door openings are drawn at leaf + 1"; a prehung 36" unit's
# rough opening is DOOR_RO_EXTRA wider (3/4" each side).
HB_DOOR_OFF = 30.5
DOOR_RO_EXTRA = 1.5
# laundry / half bath wall (Dec 20 owner): its laundry / office face flush
# with the office's E wall finish (OE inside face)
HALL_X = OE_X - WALL_T - INT_SKIM + T6 / 2
# half bath / bedroom wall (Dec 20 owner): half bath 7'-6" finish to finish
HB_W = 90.0
HB_E_X = HALL_X + T6 + HB_W
HB_DOOR_RO_E = HB_E_X - T6 / 2 - HB_DOOR_OFF          # x of the RO east end
HB_DOOR = (HB_DOOR_RO_E - DOOR_RO_EXTRA / 2 - W_IN - 37, HB_DOOR_RO_E - DOOR_RO_EXTRA / 2 - W_IN)
# laundry doors: measured from the partitions' W ends (the W block face);
# + DT keeps them where they were with the 8" wall
# Dec 24 (3) owner: each off the centre of the W wall / half bath wall space
# (finish to finish): D4 laundry / kitchen 2" E of it, D3 office / laundry 2" W
_LAUN_C = (INT_SKIM + HALL_X - T6 / 2 - W_IN) / 2
LAUNDRY_DOOR = (_LAUN_C + 2 - 18.5, _LAUN_C + 2 + 18.5)          # D4
OFFICE_DOOR = (_LAUN_C - 2 - 18.5, _LAUN_C - 2 + 18.5)           # D3
# office mini-split head centre on P-OFF-N (Dec 20 (2), owner): back over the
# office / laundry door's centre.  Heads sit centred over doors: clear access
# for filters and service, nothing furnished under them.  The
# office smoke alarm is high on P-OFF-N's office face at its W end, 36" clear
# of the head's W edge (Dec 20 (10) owner).
# Dec 24 (3): 2-3/16" E of D3's centre, still over its opening: farther W the alarm would run into
# the W wall.  Dec 28: 2-3/4" more E for the wider head.
OFFICE_HEAD_S = 62.75 + DT
# Mini-splits (owner, 2026-12-28): 6k office, 6k bedroom, 12k kitchen / living, BTU/h.  models: examples; heads and
# outdoor units are drawn at their size (makers' sheets): head w, d, h; odu w, d, h.  head_z: a head's bottom AFF
MINISPLIT = dict(size={'BEDROOM': 6, 'LIVING': 12, 'OFFICE': 6}, name='Mitsubishi', head=(39.28, 9.75, 12.0), head_z=92.0, odu=(31.5, 11.25, 28.125),
                 models={6: ('MSZ-FX06NL', 'MUZ-FX06NLHZ'), 12: ('MSZ-FX12NL', 'MUZ-FX12NLHZ')}, pad=3.0)
OFFICE_HEAD_W = MINISPLIT['head'][0]
# master bath N wall (half bath / master bath): 107.75 -> 108.75 (Dec 19,
# 1" north).  The bath / bedroom leg keeps its line (60 deg off plan E,
# parallel to E) and its barn door keeps its place on the ground.
MB_Y = 108.75
# Dec 20 (owner): bedroom 13'-0" wide finish to finish: the bath / bedroom leg
# moves BR_W_SHIFT toward the bath, square to itself (rotation kept; its barn
# door moves with it).  Closet 2'-4" deep: the closet front moves CLO_SHIFT
# toward the bedroom, and the living / bedroom wall the same, so the bedroom
# keeps 11'-8" (rotations kept).
BR_W_SHIFT = 156.0 - 155.62598771414454
CLO_SHIFT = 28.0 - 27.62469445581978
_C30, _S30 = math.cos(math.radians(30)), math.sin(math.radians(30))
_TO_BATH = (-_C30, -_S30)                             # square to the leg
_TO_LV = (-_S30, _C30)                                # square to P-LV-BR / P-CLO
_L2A, _L2B = ((251.557 + _TO_BATH[0] * BR_W_SHIFT, 107.75 + _TO_BATH[1] * BR_W_SHIFT),
              (316.362 + _TO_BATH[0] * BR_W_SHIFT, -4.452 + _TO_BATH[1] * BR_W_SHIFT))
# bath / bedroom leg line
# (_L2B: the S2 inside face at 8"; the leg runs on DT to the 7-5/8" face)
_L2L = math.dist(_L2A, _L2B)
_L2U = ((_L2B[0] - _L2A[0]) / _L2L, (_L2B[1] - _L2A[1]) / _L2L)
_L2T = (MB_Y - _L2A[1]) / _L2U[1]                     # < 0: corner moves back
MB_CORNER = (_L2A[0] + _L2U[0] * _L2T, MB_Y)
MB_DOOR = (47.773 - _L2T, 84.773 - _L2T)              # barn door, from MB_CORNER
# living / bedroom wall: start and direction (30 deg).  The kitchen wall runs
# east until its living (north) face meets this wall's living face.
LV_U = (_C30, _S30)
# moved CLO_SHIFT square to itself, then slid along itself back to y 149.618
LV_P0 = (232.817 + _TO_LV[0] * CLO_SHIFT - LV_U[0] * _TO_LV[1] * CLO_SHIFT / LV_U[1],
         149.618)
_lam = (KIT_Y + T6 / 2 - (LV_P0[1] + LV_U[0] * T6 / 2)) / LV_U[1]
KIT_E = LV_P0[0] - LV_U[1] * T6 / 2 + LV_U[0] * _lam
# master bath stub: bath face flush with the NE wall's skim face (x 208)
MB_X = NE_IN + INT_SKIM - T6 / 2
# Water heater access (Dec 24, owner): the opening in P-WH is >= 30" clear, to the
# floor, no sill plate, so the 30" x 30" working space in front of the heater runs
# through the wall.  With the wider alcove (HPWH option 1) a 2x6 each side, flat on
# the bare block (5-1/2" along it, 1-1/2" proud), leaves 37-3/4".  The 1/2" panel on
# their front edges is flush with the N wall's finish (owner, 83).  Everything behind
# the panel is unfinished: bare CMU, no skim coat, no skin on the wall's heater side.
WH_E_IN = N_X0 - WALL_T       # inside block face of WR (x)
WH_JAMB = 1.5                 # 2x6 furring, flat on the block
# CMU2-5: for first occupancy the panel is one 1/2" plywood sheet; the sound seal described
# next comes with the heat pump heater (WH_LATER)
WH_PANEL_H = 84.0             # underside of the header
WH_SPACE = 30.0               # working space, square (M1305.1, FBC-P 502.5)
# The panel also keeps the heater's fan noise out of the kitchen (owner, Dec 25): two
# plywood layers with a vinyl sound barrier between, the inner layer a plug inside the
# opening, gaskets all round, in two pieces for their weight (X-8)
WH_MLV_T = 0.125              # mass-loaded vinyl, 1 lb/SF
WH_PANEL_SPLIT = 42.0         # joint between the two pieces, AFF
WH_FRONT_MIN = 7.0            # GE: air space in front of the heater
# Partitions butting another partition end on its finish (plywood) face.
PARTITIONS = [
    Partition('P-OFF-N', [(W_IN, 106.75), (HALL_X - T6 / 2, 106.75)], T6,
              doors=[OFFICE_DOOR], note='office / laundry'),
    Partition('P-HALL-E', [(HALL_X, NT_IN), (HALL_X, KIT_Y - T6 / 2)], T6, status='changed',
              note='laundry / office face flush with the office E wall finish'),
    Partition('P-KIT-S', [(W_IN, KIT_Y), (KIT_E, KIT_Y)], T6,
              doors=[LAUNDRY_DOOR, HB_DOOR], note='kitchen / laundry, half bath'),
    Partition('P-HB-E', [(HB_E_X, MB_Y + T6 / 2), (HB_E_X, KIT_Y - T6 / 2)], T6,
              status='changed',
              note='half bath east wall: half bath 7\'-6" wide'),
    Partition('P-MB-N', [(MB_X, NT_IN), (MB_X, MB_Y), MB_CORNER,
                         (_L2B[0] + _L2U[0] * DT, _L2B[1] + _L2U[1] * DT)], T6,
              doors=[tuple(MB_Y - NT_IN + MB_CORNER[0] - MB_X + t for t in MB_DOOR)],
              status='changed', note='stub 8" west with NE (bath face flush with '
                                     'the NE inside face, x 208); N leg longer, '
                                     'bath/bedroom leg and its door unmoved; ends at '
                                     'the S2 interior face'),
    # (its E end on the bare block since CMU2-12: 0.22" longer)
    Partition('P-LV-BR', [LV_P0, (366.041 + LV_U[0] * (DT + 0.22) + _TO_LV[0] * CLO_SHIFT,
                              226.532 + LV_U[1] * (DT + 0.22) + _TO_LV[1] * CLO_SHIFT)], T6,
              doors=[(4.30, 41.30)], note='living / bedroom'),
    # (its W end on the bath wall's bedroom plywood face, doors centred)
    Partition('P-CLO', [(438.810 + LV_U[0] * DT + _TO_LV[0] * CLO_SHIFT,
                         100.535 + LV_U[1] * DT + _TO_LV[1] * CLO_SHIFT),
                        (303.882 + 0.5 * _C30 + _TO_LV[0] * CLO_SHIFT + _TO_BATH[0] * BR_W_SHIFT,
                         22.643 + 0.5 * _S30 + _TO_LV[1] * CLO_SHIFT + _TO_BATH[1] * BR_W_SHIFT)],
              T4,
              doors=[(11.15 + DT / 2 + BR_W_SHIFT / 2, 72.15 + DT / 2 + BR_W_SHIFT / 2),
                     (83.15 + DT / 2 + BR_W_SHIFT / 2, 144.15 + DT / 2 + BR_W_SHIFT / 2)],
              status='changed',
              note='bedroom closet front; follows S2 and E (N 12\'-8" moved them), '
                   'doors centered'),
    # studs inset so the kitchen plywood face is flush with the N wall's
    # skim-coat face (y N_IN - INT_SKIM)
    Partition('P-WH', [(W_IN, N_IN - INT_SKIM + T6 / 2),
                       (WH_E_IN, N_IN - INT_SKIM + T6 / 2)],
              T6, status='changed',
              note='WH enclosure: square end against the new block return WR; '
                   '2x6, kitchen plywood face flush with the N wall skim face, none on the '
                   'heater side; bare CMU behind it; '
                   'removable plywood panel for WH access (kitchen side), '
                   'no sill plate (M-103)',
              panel=(WH_JAMB, WH_E_IN - W_IN - WH_JAMB), panel_h=WH_PANEL_H),
    Partition('P-KIT-W', [(9.75, 152.5), (9.75, 320.5)], T4, status='removed',
              note='3.5" wall behind kitchen deleted: exposed pipes/conduit'),
]

# Interior LOAD-BEARING partitions (roof mid-span support), in order along
# one continuous bearing line W wall -> E wall: kitchen / laundry + half bath,
# then living / bedroom.  Each gets a thickened-slab footing BEARING_FTG_W
# wide x BEARING_FTG_D deep (below the slab underside), centred under the
# wall and tied into the thickened slab edge at both ends (A-102).  Doors in
# them need headers (see the A-102 notes).
BEARING_WALLS = ('P-KIT-S', 'P-LV-BR')
BEARING_FTG_W, BEARING_FTG_D = 16.0, 12.0

# Cove in P-KIT-S, open to the living side (Dec 25, owner): one full 14-1/2" stud bay, its
# centre midway between the half bath door's RO and the 150 deg corner; no stud is cut.
# bay: the stud faces, s along P-KIT-S.  z AFF: the framed opening, block to block.  Its
# lowest `panel` inches are a lined space for plugs and power supplies behind a removable
# panel, then the shelf, then the open cove.  The back is the half bath's plywood.
_RO_E = HB_DOOR[1] + DOOR_RO_EXTRA / 2
_COVE_C = (_RO_E + KIT_E - W_IN) / 2
COVE = dict(part='P-KIT-S', bay=(_COVE_C - 7.25, _COVE_C + 7.25), z=(30.0, 64.5),
            panel=10.0, shelf=0.75, lining=0.5,
            back=(1.5, 30.375, 39.625))        # flat 2x10 at the back of the lined space (thick, z0, z1):
                                               # blocking for the half bath's N grab bar (HB_BAR_N)
HB_SWITCH_S = _RO_E + 7.0      # half bath $i $m: 2-gang box between the king stud and the cove's stud

# TEMPORARY marks on the rooms view: circles of diameter d tangent to the
# room-side faces of two partition legs (partition id, leg index along pts).
# Angular dimensions (arc sweep) on the course 1 / 2 plans: (arc id,
# dimension-arc radius past the exterior block face).
ANGLE_DIMS = ()         # no arcs left (A5 was the last)

# Drawn on X-4 only.  Off the rooms view since Dec 18: restore there by assigning
# TEMP_CIRCLES = MB_TURNING_CIRCLE.
MB_PED_S = 40 + 3 / 16 + 24   # master bath sink: its PEDESTAL's centre along BD, 24" N of the
                              # W3-MB rough opening (40 nominal + 3/16"); owner, Dec 28 (16" before)
MB_REC_S = 49.0               # its receptacle, on the face of the block between the window and the sink, 3 ft and more
                              # from the shower (NEC 406.9(C)); clear of rafter 15, for its conduit (CMU2-29)
# LATER master bath fan (owner, 2026-12-28, CMU2-26; a capped sleeve in wall BD before): in the ceiling, between rafters 13
# and 14.  Now: its duct over BD's tie beam, capped at both ends, and a blank box in the ceiling where the fan will be.
# at: the fan's middle, plan; housing (square), depth, grille; x: the duct's line, plan; duct: 4" oval, wide x high; cut: the
# hole for it in the 2x10 block over BD, square to the duct; out: y of the soffit outlet's middle, over the notch;
# body: the outlet's w (E-W), l (N-S), h; round: its grille.  gen_sheets.fan_facts checks the fit
LATER_FAN = dict(at=(216.5, 44.0), housing=10.25, depth=3.375, grille=13.0, x=215.3, duct=(5.0, 3.0), cut=(5.5, 3.5),
                 out=12.6, body=(8.0, 9.4, 5.875), round=7.65, cfm=(50, 100),
                 name='Panasonic WhisperValue DC, FV-0510VS1', outlet='Panasonic EZSV14',
                 url='https://www.hvacquick.com/catalog_files/Panasonic_WhisperValue_DC_Catalog.pdf',
                 outlet_url='https://iaq.na.panasonic.com/ventilation/accessories/ezsoffit')
# The bedroom and living room supply from the ERV, over the ceiling (CMU2-34, owner, 2026-12-29; in coves on the E wall before):
# no: the rafters it runs between; duct: a flat one as far as the bedroom register, small: 4" oval from there on, as the fan's,
# through a cut in the block over P-LV-BR (length, height); reg: the two registers, long side across the bay; sr2, sr3: their y
ERV_BAY = dict(no=(20, 21), duct=(10.0, 3.25), small=LATER_FAN['duct'], cut=LATER_FAN['cut'], reg=(8.0, 4.0), sr2=92.0, sr3=250.0)
MB_LAV_S = MB_PED_S - 7.95 + 22 / 2     # the sink's overall centre (MB_SINK: ped, w)
# the light over it, on the block (owner, 2026-12-28, CMU2-28), at the half bath's height.  Its wire and the receptacle's come
# through the frame walls, along a rafter bay each, and down the block in painted EMT (owner, CMU2-29; under the slab before).
# emt: outside diameter; off: its middle from the block; box: round, depth
MB_LIGHT = dict(s=MB_LAV_S, z=80.0, box=(4.0, 1.5))
MB_EMT = dict(size='1/2"', od=0.706, off=0.6)
MB_TURNING_CIRCLE = [
    dict(label='5\'-0" turning circle', d=60.0, room='MASTER BATH',
         label_dy=(9.0, 4.0),                          # N of the shower's edge line
         tangent=(('run', 'NE'), ('P-MB-N', 2))),      # W block wall, E (diagonal) wall
]
TEMP_CIRCLES = []
# X-4 only (Dec 24, owner): 3'-0" circle in the half bath, midway between the
# front lip of the toilet and the front of the sink's bowl (kinds on P-HB-E /
# P-HALL-E).  note replaces the wall check's words on the plan.
HB_CLEAR_CIRCLE = [dict(label='3\'-0" circle', d=36.0, between=('P-HB-E', 'P-HALL-E'),
                        label_dy=(9.0, 4.0),       # over the centre mark, clear of the 7'-6" dimension
                        note='toilet to sink')]
# X-4 only (Dec 25, owner): 3'-0" circles on the kitchen / living side.  door =
# (partition, door index, side): centred on the door, touching its line (the
# dashed one, the wall's centreline).  front = (fixture kind, run): touching that
# fixture's front edge at its middle, or opposite the drain of the sink of kind
# drain.
DOOR_CIRCLES = [dict(label='3\'-0"', d=36.0, door=dr, label_dy=(9.0, 4.0), note=nt)
                for dr, nt in ((('P-LV-BR', 0, 'L'), 'to bedroom'),
                               (('P-KIT-S', 1, 'L'), 'to half bath'),
                               (('P-KIT-S', 0, 'L'), 'to laundry'))]
KIT_CIRCLES = [dict(label='3\'-0"', d=36.0, front=('worktable', 'N'),
                    label_dy=(9.0, 4.0), note='W1 table'),
               dict(label='3\'-0"', d=36.0, front=('counter', 'W'), drain='sink1',
                    label_dy=(9.0, 4.0), note='sink drain')]

# Extra dimension lines on the rooms view: from a corner of an opening's
# rough opening (jamb 'start' | 'end' in run order, face 'in' = interior
# block face | 'out'), from the middle of a run's face (run id, face), from
# (or its point s), the middle of a corner arc (arc id, face) or a corner's point (corner id, face), or
# from the middle of a partition leg face (part=(id, leg index)),
# parallel to a wall run, to the near face of a partition leg (partition
# id, leg index along pts) or the interior face of a run (run id).  Or a
# clear span: through point span=(x, y) along heading (deg), wall face to
# wall face (as the room dimensions measure); it starts behind the point.
EXTRA_DIMS = [
    dict(opening='W3-MB', jamb='start', face='in', parallel='S2',
         to=('P-MB-N', 2)),       # master bath window SE corner -> bath/closet wall
    dict(corner='C_A7', face='in', parallel='S2',
         to=('P-MB-N', 2)),       # master bath width: inside BD / NE corner -> bath/closet wall
    dict(part=('P-MB-N', 1), parallel='E',
         to='S2'),                # master bath depth: middle of N wall -> S2 inside
    dict(run='B', s=252 - B_X0, face='in', parallel='E',
         to=('P-LV-BR', 0)),      # from B's inside face at plan x 252 -> living / bedroom wall
    dict(span=(217, 128), heading=90),    # master bath N wall -> half bath / living
                                          # wall, mid of the N wall's half bath face
]

DIM_X_W = 93.89       # office / laundry / kitchen N-S dimensions line up here
# living (from B, parallel to E), bedroom and closet depth dimensions on
# one line: its coordinate along the 30 deg room axis (from (252, WH_N - WALL_T))
DIM_30_E = 252 * math.cos(math.radians(30)) + (WH_N - WALL_T - INT_SKIM) * math.sin(math.radians(30))
# bedroom width on the same line as the master bath width (the BD / NE corner's
# inside face, parallel to S2): its coordinate across the 30 deg room axis
DIM_30_N = -70.2297        # (-70.3834 at the middle of the old A7 curve)
ROOMS = [
    Room('OFFICE', 64, 52, d_at=DIM_X_W), Room('LAUNDRY', 68, 128, d_at=DIM_X_W),
    Room('HALF BATH', 178, 128, d_at=137),
    Room('KITCHEN', 66, 236, dims='d', d_at=DIM_X_W), Room('LIVING', 256, 290, d_at=226.25, w_at=250.42), Room('BEDROOM', 309.1, 131.3, 30, d_at=DIM_30_E, w_at=DIM_30_N),
    Room('CLOSET', 369.8, 38.7, 30, dims='d', d_at=DIM_30_E, rot=True), Room('MASTER BATH', 255, 31, dims=''), Room('WH', 24, 340, d_at=41.6, w_at=328.3),
    Room('(ext. notch)', 167, 22),
]

# --------------------------------------------------------------------------
# Furnished plan (out/cmu2_plan_furnished_letter.pdf, cmu2/gen_furnish.py):
# appliances, plumbing fixtures, furniture and door swings.  This list is
# their only definition.
# Each fixture: kind, at = anchor, w = width (across), d = depth (back to
# front), url (optional) = product page, a link over the fixture in the set
# PDF.  Anchors:
#   ('xy', x, y)             footprint CENTRE at a plan point; face= is the
#                            heading (deg) its front faces
#   ('run', id, s)           back-centre on a run's interior block face, s
#                            along the run's exterior face from its start;
#                            faces into the room
#   ('part', id, s, side)    back-centre on a partition face, s along its
#                            centreline polyline, side 'L' | 'R' of the
#                            polyline direction; faces away from the wall
# --------------------------------------------------------------------------
# King sleigh bed, frame overall (headboard / footboard included).  The
# reference bed (Wayfair: Lark Manor Citronelle Sleigh Bed, King) could not be
# read (site blocks automated requests): placeholder = Lark Manor's Ashyla
# king sleigh bed footprint, 85" W x 94" L.  Replace with the Citronelle's
# listed overall W x L.
KING_BED_W, KING_BED_L = 85.0, 94.0
DAYBED_W, DAYBED_D = 85.0, 42.0     # Twin XL daybed frame overall (typical)
SOFA_W, SOFA_D = 83.125, 34.625    # IKEA Stockholm sofa, overall
SOFA_SEAT = (62.25, 23.25)          # its seat width, seat depth
CHAIR_W, CHAIR_D = 26.0, 39.0       # IKEA HAVBERG swivel easy chair, overall
CHAIR_SEAT = (25.25, 21.25)         # its seat width, seat depth
# Kitchen round table and its 4 captain's chairs, the owner's own (Dec 31): the top is 36" across (owner); all
# else is measured in three photos of 12-30 against that circle, but the heights of the top and the cushions are
# taped (owner, Dec 31), and the chairs' other heights are the photos' x 19 / 22.3.  The photos' own heights were
# 34.5 and 22.3: with the taped ones they mean a top of about 31", not 36".  Open: tape it again, and a chair's
# width; plan sizes would shrink alike.  Table centre: KIT_TABLE, below.
KIT_TABLE_D = 36.0
KIT_TABLE_H = 30.0                  # taped
KIT_TABLE_T = 1.25                  # the top's thickness
KIT_TABLE_FOOT = 15.3               # the crossed feet reach this far from the centre
# one chair: x to the side, y from its back.  pad, arm: half outlines, the other half mirrored
KIT_CHAIR = dict(
    w=26.0, d=23.8, mid=14.6,       # overall; y of the cushion's middle
    pad=[(0, 23.6), (3.5, 23.3), (7.5, 23.4), (9.2, 23.0), (10.4, 21.6), (10.3, 19.5), (9.6, 16.8), (9.7, 14.0),
         (9.5, 11.4), (8.6, 8.8), (6.5, 6.9), (4.3, 6.4), (0, 6.2)],
    arm=[(11.0, 20.0), (10.5, 17.2), (11.1, 14.6), (11.8, 12.2), (11.8, 9.7), (11.3, 7.5), (9.9, 5.4), (7.4, 3.7)],
    arm_w=2.4, crest=(16.2, 1.1, 0.6),                      # crest rail: long, thick, bow
    seat_z=19.0, arm_z=(24.0, 24.8), crest_z=(29.1, 32.3))  # tops of the cushion (taped) and the arm (front, back); the rail
# the chairs as they stood in the photos, not pushed in square (eased 0.6" at most, so that no arms touch): the cushion's middle from the table's, and the
# heading; one foot of the table is at KIT_GROUP_FOOT.  The whole group is turned by KIT_GROUP_TURN to keep clear
# of the walk between the shelves and the sink and of the 3'-0" circles of X-4
KIT_GROUP = [(-19.6, 16.7, -34.7), (3.9, 15.1, -111.8), (-11.6, -22.2, 67.4), (13.3, -15.1, 133.2)]
KIT_GROUP_FOOT = 10.0
KIT_GROUP_TURN = 276.0
FOOTSTOOL = 25.25                   # HAVBERG footstool, square
# middle of the line between the open D1 / half bath leaf edges, then slid
# SOFA_SLIDE SE along the sofa's length and SOFA_BACKOFF back, away from
# the E wall it faces
SOFA_SLIDE = 2.5 + 3.0
SOFA_BACKOFF = 6.0
SOFA_BACK = (196.0 + SOFA_SLIDE * math.sin(math.radians(30))
             - SOFA_BACKOFF * math.cos(math.radians(30)),
             233.0 - SOFA_SLIDE * math.cos(math.radians(30))
             - SOFA_BACKOFF * math.sin(math.radians(30)))
SOFA_AT = (SOFA_BACK[0] + math.cos(math.radians(30)) * SOFA_D / 2,
           SOFA_BACK[1] + math.sin(math.radians(30)) * SOFA_D / 2)
# master bath toilet: s along S2 (its centreline 18" from the bath face of
# P-MB-N leg 2) and the gap behind it (back of tank to the S2 skim face)
MB_TOILET_S = 188.0 + BR_W_SHIFT      # follows the bath / closet leg (Dec 20)
# shower edge end: on the bath face of the bath / bedroom leg, flush with the
# barn door opening's N jamb (Dec 19; was 3" short of it)
SHOWER_END = (MB_CORNER[0] + _L2U[0] * MB_DOOR[0] + _L2U[1] * T6 / 2,
              MB_CORNER[1] + _L2U[1] * MB_DOOR[0] - _L2U[0] * T6 / 2)
# half bath toilet (Dec 25, owner): centred between the side walls, 17" to each finish face
# (1" S of where it was).  s along P-HB-E from its S end.
HB_TOILET_S = (KIT_Y - MB_Y - T6) / 2
# its future side bars, 18", flange centres from the E wall's finish: the S wall ends 23-3/8" from it, at the
# corner beside the notch; on the N wall the D5 casing (3" at most) starts at HB_DOOR_OFF - 2"
HB_BAR_S, HB_BAR_N = (3.0, 21.0), (8.0, 26.0)
TOILET_GAP = 1.0        # both toilets: back of tank to the finish face (12" rough-in)
# Refrigerator (Dec 24, owner): LG LRDCS2603S, from LG's builder sheet (10/23):
# 32-3/4" wide; case 29" deep, 33" with the door, 34-7/8" with the handle;
# 68-5/8" case, 69-7/8" to the top hinge; 2" behind; 62-3/4" deep with the door
# open 90 deg.  (LG's manual: 34" with the door, 63-1/4" open.)  Shipped hinged
# on the right; the door is reversed to hinge on the LEFT (S) (manual p. 18-20).
# side: clear to the counter (owner).  hinge_gap: clear to the kitchen S wall.  LG's
# 4-1/4" (handle; 2" without) is for 90 deg only: the handle would touch at about 91.
# At 6-1/2" it touches at about 95; swing, the angle drawn, leaves 1/2" (81, owner:
# 91+ deg).
# d: wall to the door face, the 2" included.
FRIDGE = dict(kind='ref', w=32.75, d=35.0, gap=2.0, case_d=29.0, handle=1.875, open_d=62.75,
              h=69.875, case_h=68.625, side=1.0, hinge_gap=6.5, swing=94.0, hinge='left', label='REF',
              name='LG LRDCS2603S, 25.5 cu ft, bottom freezer, ice maker',
              url='https://www.lowes.com/pd/LG-25-5-cu-ft-Bottom-Freezer-Refrigerator-with-Ice-Maker-'
                  'Fingerprint-Resistant-Printproof-Stainless-Steel-ENERGY-STAR/1002543648')
KIT_REF_S = KIT_Y + T6 / 2 + FRIDGE['hinge_gap'] + FRIDGE['w'] / 2          # W run s (centres)
# Kitchen sink (Dec 24: linked): Advance Tabco FS-1-1818-24R, 45 x 24, 18 x 18 x
# 14 bowl at the S / left end, 24" right drainboard, 8" faucet centres.  Maker's
# FS series sheet: rim 37" AFF, 43" to the backsplash top, drain mid-bowl.
KIT_CTR_Z = (34.5, 36.0)            # the 30" counter's underside and top, AFF
KSINK = dict(kind='sink1', w=45.0, d=24.0, bowl=18.0, rim=37.0, h=43.0,
             name='Advance Tabco FS-1-1818-24R',
             url='https://www.webstaurantstore.com/advance-tabco-fs1181824r-45-fabricated-one-'
                 'compartment-sink-with-24-right-drainboard-18-x-18-x-14-bowl/109FS1R241818.html')
# Range (Dec 24 (81), owner): IKEA Orminge 005.910.93, freestanding, from IKEA's page
# and manual (AA-2503610-5): 23-5/8" wide and deep (manual: 23-1/2"), 35-7/8" to 36-7/8"
# high installed, 120/240 V, 9.8 kW, 40 A minimum, wired in (whip 6 ft at most), anti-tip
# bracket.  Knobs on the front.  ASSUMED: the handle's depth.  Elements: (x from the
# left, y from the back) placed by eye, diameters printed
RANGE = dict(kind='range', w=23.625, d=23.625, handle=2.0, h=35.875,
             elements=((6.6, 15.8, 8.25), (6.6, 6.2, 5.7), (17.0, 13.5, 10.25)),
             name='IKEA \u00d6RMINGE 005.910.93, 24" freestanding induction',
             url='https://www.ikea.com/us/en/p/oerminge-range-with-induction-cooktop-stainless-steel-'
                 '00591093/')
KIT_CTR_S = KIT_REF_S + FRIDGE['w'] / 2 + FRIDGE['side']               # counter's S end, 190.5
# Under the 30" counter: a 24" ice maker, the owner's (2026-12-28; an open space until then, CMU2-24), on a cold stop and
# circuit 10's outlet.  Example, maker's sheet: 39" high on its 6" legs, 33" without them; air in and out at the front;
# drain pump optional; heat: BTU/h into the room while it makes ice.  Its fixture is 'dw'
ICE = dict(name='Hoshizaki KM-116BAK', w=23.75, d=24.0, h=33.0, legs=6.0, pump='HS-5061', heat=2500,
           url='https://www.hoshizakiamerica.com/product/km-116bak/')
KIT_CTR_W, KIT_CTR_D, KIT_GAP = 30.0, 28.0, 1.0         # counter; gaps N of it (owner)
KIT_DW_S = KIT_CTR_S + KIT_CTR_W / 2
KIT_SINK_S = KIT_CTR_S + KIT_CTR_W + KIT_GAP + KSINK['w'] / 2
KIT_RANGE_S = KIT_SINK_S + KSINK['w'] / 2 + KIT_GAP + RANGE['w'] / 2
# Work table (Dec 24 (81), owner): Regency 600TSSB2424S, from the maker's sheet: 24 x 24,
# top at 34", 4" x 1" backsplash (38"), 1-5/8" legs; leg centres 3-1/4" in from the ends,
# 4-1/16" from the front and back; undershelf height scaled.  Not fixed: it is lifted out
# for WH access.  Centred between the range and P-WH's kitchen face
SST = dict(kind='worktable', w=24.0, d=24.0, h=34.0, splash=(4.0, 1.0), leg=1.625, legs=(3.25, 4.0625),
           shelf=10.0, label='TBL', name='Regency 600TSSB2424S, 24" x 24" work table',
           url='https://www.webstaurantstore.com/regency-spec-line-24-x-24-14-gauge-stainless-steel-'
               'commercial-work-table-with-4-backsplash-and-undershelf/600TSSB2424S.html')
KIT_SST_S = (KIT_RANGE_S + RANGE['w'] / 2 + next(p for p in PARTITIONS if p.id == 'P-WH').pts[0][1] - T6 / 2) / 2
# Second work table (Dec 25, owner): Regency 600TSSB2460S, same series, 60 x 24, its back
# on the N wall, centred under W1 (x 66 to 126; 34-1/8" E of the corner table).  Backsplash top 38" + feet (1-5/16" to 2-3/4") under the W1 counter
# (its underside 40-1/2" up).
# Leg positions as the 24 x 24's sheet
SST60 = dict(SST, w=60.0, label='TABLE', name='Regency 600TSSB2460S, 60" x 24" work table',
             url='https://www.webstaurantstore.com/regency-spec-line-24-x-60-14-gauge-stainless-steel-'
                 'commercial-work-table-with-4-backsplash-and-undershelf/600TSSB2460S.html')
# Kitchen S wall (Dec 25, owner): chrome wire shelving, 5 shelves, 18 x 60 x 96 high (owner's
# size; the maker's page was not readable), centred between the D4 and D5 rough openings
# (3-3/32" to each).  Post diameter, shelf thickness and levels assumed (posts at the corners)
SHELF = dict(kind='shelving', w=60.0, d=18.0, h=96.0, post=1.0, shelf_t=1.5, z0=6.0, n=5,
             label='SHELVES', label_x=-4.8, name='chrome wire shelving, 5 shelves, 18" x 60" x 96"',
             url='https://theshelvingstore.com/products/18d-x-60w-chrome-wire-shelving-w-5-shelves')
KIT_SHELF_S = (LAUNDRY_DOOR[1] + HB_DOOR[0]) / 2         # P-KIT-S s (centre)
# round table (Dec 25, owner): plan E-W midway between the DW counter's E edge and the middle
# of the sofa's back (W side); N-S midway between the W1 table's S face and the shelving's N face
KIT_TABLE = ((W_IN + INT_SKIM + KIT_CTR_D + SOFA_BACK[0]) / 2,
             (N_IN - INT_SKIM - SST60['d'] + KIT_Y + T6 / 2 + SHELF['d']) / 2)


def kit_chairs():
    """The kitchen chairs in plan: [(x, y of the middle of its w x d box, heading in degrees)]."""
    t, off, out = math.radians(KIT_GROUP_TURN), KIT_CHAIR['d'] / 2 - KIT_CHAIR['mid'], []
    for x, y, h in KIT_GROUP:
        a = math.radians(h)
        x, y = x + off * math.cos(a), y + off * math.sin(a)
        out.append((KIT_TABLE[0] + x * math.cos(t) - y * math.sin(t), KIT_TABLE[1] + x * math.sin(t) + y * math.cos(t),
                    (h + KIT_GROUP_TURN) % 360))
    return out


KIT_SST60_S = next(o.offset + o.width / 2 for o in OPENINGS if o.id == 'W1')      # N run s (centre)
# Water heater for first occupancy (CMU2-2, CMU2-3): plain electric, supplied by the owner.
# Its model is not known yet: a usual tall 50 gal, 4,500 W, 240 V tank is drawn
WH = dict(kind='wh', w=21.0, d=21.0, h=59.0, name='Electric water heater, owner-supplied, 50 gal assumed')
# LATER, not installed now: heat pump water heater (Dec 24 (79), owner; branch HPWH): GE
# GeoSpring 50, from GE's sheet (6/25): 24" dia. x 68-1/4"; 7" clear at the sides and behind;
# GE's page says the model is no longer made.  shroud_z scaled from GE's drawing.
WH_LATER = dict(kind='wh', w=24.0, d=24.0, h=68.25, shroud_z=44.0,
          name='GE Profile GeoSpring PH50S10BPY, 50 gal',
          url='https://www.geappliances.com/appliance/GE-Profile-GEOSPRING-Smart-Hybrid-Heat-Pump-'
              'Water-Heater-50-gallon-240V-FlexCapacity-PH50S10BPY')
# centred in the alcove, WH_REAR off its bare back wall (80, owner: 7-5/8" with a
# 1/4" skim coat there; none since 83, the heater did not move):
# its front is then 35-1/8" from the range.  The heater set now has the same centre
WH_REAR = 7.875
WH_AT = ((W_IN + WH_E_IN) / 2, WH_N - WALL_T - WH_REAR - WH_LATER['d'] / 2)
# Ducts of WH_LATER (gen_hpwh.routes), not installed now (CMU2-4): the cove, the framed openings
# over P-WH's header and the lines are built ready for them.  dia: GE's kit PH10VK; max_ft: GE's limit, both ducts
# together.  hood_top (the intake collar) and outlet_z (rear outlet centre) are scaled
# from the kit's drawings.  riser, flat, alcove: inside sizes (wide, high), each about
# equal to 10" round or more: flat in the cove, alcove past the intake riser.  intake_x: the
# open end, at NB.  Exhaust end (Dec 25, owner; before, a slot behind the refrigerator): out =
# the grille (long, high) in the cove's front, aim = its blades, deg (N of E, up); free = the
# open part of a grille; last = the length of duct that comes off at the kitchen tees.
WH_DUCT = dict(dia=10.0, max_ft=216.0, hood_top=74.0, outlet_z=55.0, riser=(18.0, 5.0), flat=(11.5, 8.0),
               alcove=(9.0, 10.5), insul=1.0, intake_x=200.0, grille=14.0, out=(30.0, 8.0), aim=(18.0, 15.0),
               free=0.7, last=42.0,
               url='https://www.geappliances.com/appliance/GE-Profile-GEOSPRING-Heat-Pump-Water-Heater-'
                   'Duct-Accessory-Kit-PH10VK')
# The coves on the block walls, kitchen W and living room E (C1, C4): level, bottom and top AFF (owner, 2026-12-31, CMU2-36;
# before, their tops were 1'-0" below the ceiling and rose with it).  "Initially": the owner may still move them
LEVEL_COVE = (96.0, 108.0)
WH_COVE_W, WH_COVE_H = 18.0, LEVEL_COVE[1] - LEVEL_COVE[0]      # C1, its cove on the kitchen W wall, strip a on top: built now
# the range hood's duct: s of its way up (1" N of the range's centre), its middle off the block; then N under C1 to RANGE-VENT.
# cover: round it, depth off the block, height under the cove
HOOD_DUCT = dict(s=282.5625, off=7.0, cover=(11.0, 8.0))
HOOD_Z = 65.0           # the hood's bottom AFF: 5'-4" to 5'-6" (owner, 2026-12-31, CMU2-37), 29" over the cooktop; its maker's least height rules
# Trim T: a thin band on the N block walls, LEVEL_COVE's heights, the coves' plywood and clear finish; the block is white above it
# (owner, 2026-12-31, CMU2-37), and on P-WH's plywood as far as C1 (CMU2-38).  joint: its joint on wall N, plan x, where the window cable's raceway comes down (gen_sheets.PIER_SWITCH_X)
TRIM_T = dict(t=0.5, walls=('N', 'NB', 'B'), joint=140.0)
WH_OPEN = dict(intake=(12.0, 12.0), exhaust=(14.0, 13.0))   # framed now over P-WH's header, covered
# C2 and C3, the coves on the bearing wall (P-KIT-S, P-LV-BR; A-105): bottom level, at LEVEL_COVE's top, where C1, C4 and trim T end; up to the
# ceiling (owner, 2026-12-31, CMU2-38; 11" x 7-1/2", 1'-0" below the ceiling before).  C4 is as deep
KIT_COVE_D = 12.0
# Water lines in that cove (Dec 24 (84), owner: inside, not on top; hot and recirc R-6
# all the way).  Stacked H, R, C on the wall, behind the duct (Dec 25, owner; before, on its
# room side).  (pipe OD, foam wall):
# 3/4" and 1/2" PEX; 1" of flexible foam, k 0.27, is R-6.3 / R-7.0 on the outer surface
WATER = dict(H=(0.875, 1.0), R=(0.625, 1.0), C=(0.875, 0.5))
WATER_OD = {k: a + 2 * b for k, (a, b) in WATER.items()}
WATER_CHASE = (7.0, 3.5)               # the kitchen H + C drop: along W, off the wall; 1/2" plywood, painted as the wall, LIMEWASH (owner, 2026-12-31, CMU2-40)
WATER_CHASE_S = KIT_REF_S + 16.5       # its S side: just N of the refrigerator
# Master bath shower (CMU2-35, owner, 2026-12-29; until then the head hung from a 3" stainless tube across the shower, the valve was
# on the bath / bedroom wall).  Plan inches, z AFF; gen_shower.layout runs the lines, gen_shower.check their clearances.
# head on a stock arm from a block between rafters 14 and 15: at, side of its square, arm; neck (assumed) and plate under the arm.
# Nobody is meant to hang from it: the arm would bend (accepted by the owner)
PEX_OD = 0.625                         # 1/2" PEX or copper, outside
SHOWER_DROP = dict(at=(234.7, 83.25), side=16.0, arm=18.0, neck=2.0, plate=0.8)
# valve and hand shower on the N wall, over the trench; trim and body assumed.  At the E end: beside the spray, not behind it
SHOWER_VALVE = dict(x=242.0, z=44.0, trim=7.0, body=5.0)
SHOWER_HAND = dict(x=235.5, z=46.0, bar=(48.0, 66.0))
# the hose bibb/rinse station's cold line: x of its drop outside, foam; its shutoff in the half bath's S wall, beside the
# toilet: down leg, up leg (from there on S over the notch's E wall), y and z of the valve; panel: x0, x1, z0, z1 (8 x 8)
BIBB_LINE = dict(x=196.6, foam=0.375, down=210.4, up=205.4, y=109.2, z=52.0, panel=(203.9, 211.9, 48.0, 56.0))
# Master bath sink (Dec 24, owner): Miuara 22" x 15" vitreous china pedestal
# sink, from the maker's dimensioned photo.  Printed there: 22 x 15 x 33-1/4
# (basin 6-1/2 over a 26-3/4 pedestal), 1-3/8" faucet hole, 1-5/8" drain,
# pedestal 6-1/2" wide, open at the back (4-1/2" channel), two wall-mount
# holes (optional).  Scaled off it (about 1/4"): everything else.
# (x, y) = in. from the back left corner as you face the sink, y out from the
# wall: the bowl is on the left (S, window side), a shelf on the right.
MB_SINK = dict(kind='lav', style='pedestal', w=22, d=15, h=33.25,
               # free edge, left end of the back round to its right end
               rim=[(0, 0), (0, 8.2), (0.9, 11.2), (3.4, 13.9), (7.7, 15.0),
                    (12.0, 13.8), (14.6, 11.2), (15.7, 8.4), (16.9, 6.9),
                    (19.4, 6.2), (21.1, 4.8), (21.8, 2.6), (22, 0)],
               bowl=(8.1, 8.9, 14.3, 11.4),              # centre x, y; width, depth
               faucet=(5.4, 2.1, 1.375), drain=(7.6, 6.7, 1.625),   # x, y, dia.
               ped=(7.95, 6.5, 4.8, 9.7),                # centre x, width; back, front y
               bolts=((7.95, 30.5), (14.5, 30.5)),       # wall-mount holes: x, AFF
               name='Miuara 22" x 15" pedestal sink, vitreous china, white',
               url='https://www.lowes.com/pd/Miuara-22-in-x-15-in-Vitreous-China-White-'
                   'Pedestal-Sink-Combo-for-Bathroom-or-Laundry-or-Aisle-or-Restroom-or-'
                   'Outdoor-1-Faucet-Hole-and-1-Overflow-Hole/106261074')
# Half bath sink (Dec 24, owner): Swiss Madison Chateau SM-WS325, wall hung,
# from the maker's spec sheet.  Printed there: 29-15/16 x 17-3/4 x 5-1/8, bowl
# 15-3/4 dia. (1-3/4" off the wall, 9-13/16" from the left end), 1-3/4" drain,
# 1-3/8" faucet hole (edges 2-3/4" off the wall, 3-1/8" from the right end),
# two wall bolts 24-7/16" apart, 44 lb.  The drain is printed 11-5/8" off the
# wall; the bowl's own figures make it 9-5/8" (the sheet's drawing and the
# product photo scale to 9-1/2" and 9"): 9-5/8" used.  Scaled: the depth of
# the straight part, the bolts' ends and height.  rim: AFF, 34" is the ADA
# maximum (voluntary).  (x, y) as MB_SINK: the shelf is on the left (S).
HB_SINK = dict(kind='lav', style='offset', w=29.9375, d=17.75, h=5.125, rim=34.0,
               shelf_d=13.9, bowl=(17.6875, 9.625, 15.75),            # centre x, y; dia.
               faucet=(26.125, 3.4375, 1.375), drain=(17.6875, 9.625, 1.75),
               bolts=((2.8, 31.8), (27.2375, 31.8)),                  # x, AFF
               name='Swiss Madison Chateau SM-WS325, wall mount, white',
               url='https://www.fergusonhome.com/product/summary/1871600')
# Chosen by the owner, 2026-12-28 (CMU2-27), each one "or similar"; url: the owner's page, spec: the maker's sheet.
# Bath faucet, both baths: both sinks have one 1-3/8" hole, so its deck plate stays in the box.  Shower head: 1/2" thread,
# 7.2 lb by the sellers' pages, flow not stated there.  Kitchen faucet, maker's sheet: 8" centers, splash mount, 12" swing
# spout, 1.0 gpm, chrome.  Washer box: sizes not seen; the design's needs are on P-101
BATH_FAUCET = dict(name='Homewerks waterfall faucet', about='one hole, matte black, 1.2 gpm',
                   url='https://www.lowes.com/pd/Homewerks-Worldwide-Matte-Black-Single-Hole-1-handle-WaterSense-Waterfall-'
                       'Bathroom-Sink-Faucet-with-Drain-and-Deck-Plate/5014904359')
SHOWER_HEAD = dict(name='SR SUN RISE 16" square', about='304 stainless, brushed nickel', lb=7.2, gpm=2.5,
                   url='https://www.lowes.com/pd/SR-SUN-RISE-16-Inch-Extra-Large-Rain-Shower-Head-Brushed-Nickel-304-Stainless-'
                       'Steel-High-Pressure-Rainfall-Showerhead-Ultra-Thin-Water-Saving/5024421392')
KIT_FAUCET = dict(name='Advance Tabco K-1X', about='chrome, 8" centers, 12" spout',
                  url='https://www.katom.com/009-K1X.html', spec='https://advancetabco.com/specs/K-1.pdf')
WASHER_BOX = dict(name='FIR-WMOB', url='https://supplyonline.com/fir-wmob-1-4-turn-f1807-pex.html')
# Lights, the owner's choice of 2026-12-28, "or equal": one bar for both baths and the laundry, one round light for the
# shower and both outside doors.  Bar: length and watts by its maker's sheet, height by a sister model's; damp-listed.
# Round: all by its maker's sheet, listed for wet locations.  Color: a switch in each light, set to LIGHT_K.  La is open
LIGHT_BAR = dict(name='Lithonia FMVCCLS 24IN', full='FMVCCLS 24IN MVOLT 30K35K40K 90CRI MB M6', w=22.375, h=4.5, watts=18.12, lm=1690,
                 url='https://homedepot.com/p/Lithonia-Lighting-22-38-in-Black-Integrated-LED-Vanity-Light-Bar-with-Selectable-'
                     'Color-Temperature-FMVCCLS-24IN-MVOLT-30K35K40K-90CRI-MB-M6/309791401')
LIGHT_ROUND = dict(name='Sunlite 81384-SU', w=11.0, h=11.0, d=3.625, watts=20.0, lm=1000,
                   url='https://lightbulbsurplus.com/content/81384-SU-Spec%20Sheet.pdf')
LIGHT_K = 3000
HB_SINK_N = 4.0           # its N end to the kitchen wall's half bath face (Dec 24, owner)
# its drain, along P-HALL-E (2-1/8" N of the washer box / lav stud bay's centre)
HB_DRAIN_S = KIT_Y - T6 / 2 - NT_IN - HB_SINK_N - HB_SINK['w'] + HB_SINK['drain'][0]
# Both toilets (Dec 24, owner): Glacier Bay N2428E-17, from the maker's
# dimensioned photo.  Printed there: 18" wide tank, 29.5" overall depth, 32.8"
# overall height, floor to rim 17", seat 0.5", 12" rough-in; trip lever at the
# left front of the tank.  Not printed, so scaled / typical (check against the
# unit): tank depth and underside, bowl width, foot (width, length).
TOILET = dict(kind='toilet', w=18.0, d=29.5, h=32.8, rim_z=17.0, seat=0.5, rough_in=12.0,
              tank_d=7.6, tank_z=16.5, bowl_w=14.2, foot=(10.25, 20.25),
              name='Glacier Bay N2428E-17, 2-piece, elongated, 1.28 GPF, white',
              url='https://www.homedepot.com/p/Glacier-Bay-12-in-Rough-In-2-Piece-1-28-GPF-'
                  'Single-Flush-Elongated-Toilet-in-White-Seat-Included-N2428E-17/336961030')
FIXTURES = [
    # kitchen, from the west block face
    # W wall, S to N: refrigerator, 30" x 28" counter, open below, sink, range;
    # then the stainless work table in front of the WH wall, lifted out for WH access
    dict(kind='counter', at=('run', 'W', KIT_DW_S), w=KIT_CTR_W, d=KIT_CTR_D),
    dict(SST, at=('run', 'W', KIT_SST_S)),
    dict(SST60, at=('run', 'N', KIT_SST60_S)),                              # under W1
    dict(SHELF, at=('part', 'P-KIT-S', KIT_SHELF_S, 'L')),                  # between D4 and D5
    dict(FRIDGE, at=('run', 'W', KIT_REF_S)),
    # under the counter, its front in line with the counter's: the 4" behind it takes the surface
    # box of circuit 10, water and drain hose (CMU2-9)
    dict(kind='dw', at=('run', 'W', KIT_DW_S), w=24, d=KIT_CTR_D, gap=KIT_CTR_D - 24, label='ICE'),
    dict(KSINK, at=('run', 'W', KIT_SINK_S)),                               # bowl under W3-K
    dict(RANGE, at=('run', 'W', KIT_RANGE_S)),
    # 36" round table between the DW counter and the sofa, 4 captain's chairs as they really stand
    dict(kind='table', at=('xy', *KIT_TABLE), face=KIT_GROUP_FOOT + KIT_GROUP_TURN, w=KIT_TABLE_D, d=KIT_TABLE_D),
    *[dict(kind='chair', face=h, w=KIT_CHAIR['w'], d=KIT_CHAIR['d'], at=('xy', x, y)) for x, y, h in kit_chairs()],
    # living
    # sofa: IKEA Stockholm 3-seat, 83 1/8" W x 34 5/8" D, seat 62 1/4" W x
    # 23 1/4" D; faces square to the E wall (front heading 30, its long side
    # parallel to E).  Back midpoint at SOFA_BACK: the middle of the line
    # between the free edges of the D1 and half bath leaves open 90 deg
    # ((192, 278) and (200, 188)), slid 5.5" SE along the sofa's length and
    # 6" back from the E wall
    dict(kind='sofa', at=('xy', *SOFA_AT), face=30, w=SOFA_W, d=SOFA_D,
         seat=SOFA_SEAT, seats=3, label=f'SOFA 83 1/8 x 34 5/8'),
    # swivel easy chair + footstool: IKEA HAVBERG (chair 26" W x 39" D, seat
    # 25 1/4" W x 21 1/4" D; footstool 25 1/4" x 25 1/4").  Chair back kept
    # at y 353.5 in the NE bump, facing south; footstool 3" in front of it;
    # the pair 6" east of the old chair centre (x 260.7) to keep ~12" between
    # the footstool and the sofa front
    dict(kind='armchair', at=('xy', 266.7, 353.5 - CHAIR_D / 2), face=-90,
         w=CHAIR_W, d=CHAIR_D, seat=CHAIR_SEAT),
    dict(kind='ottoman', at=('xy', 266.7, 353.5 - CHAIR_D - 3 - FOOTSTOOL / 2),
         w=FOOTSTOOL, d=FOOTSTOOL),
    dict(kind='arclamp', at=('xy', 235.6, 327.6), to=(219.4, 347.2), w=9.6, d=9.6),
    # Twin XL daybed: 38 x 80 mattress in a DAYBED_W x DAYBED_D frame (3"
    # back rail on the wall, 2 1/2" arms, 1" front rail); back on the
    # living face of the living / bedroom wall, east arm 1/2" off the E wall
    # face (153.8" along P-LV-BR), pillow at the east end
    dict(kind='daybed', at=('part', 'P-LV-BR', 153.3 - DAYBED_W / 2, 'L'),
         w=DAYBED_W, d=DAYBED_D, mattress=(38, 80), back=3.0, front=1.0,
         pillow=-1, label='TWIN XL DAYBED'),
    # electrical panel working clearance (grey hatch, west of the
    # daybed on the living face of the bedroom wall): 30" wide x 36" deep,
    # against the daybed's west end
    dict(kind='clearance', at=('part', 'P-LV-BR', 153.3 - DAYBED_W - 15, 'L'),
         w=30, d=36, label='PANEL CLR', label_x=6, label_y=30.5),    # clear of X-4's door circle
    # wall mini-split heads (high on the wall).  Bedroom and living heads
    # back to back, centred over the bedroom door (door 4.30-41.30 along
    # P-LV-BR: centre 22.80)
    dict(kind='ms', at=('part', 'P-LV-BR', 22.8, 'L'), w=MINISPLIT['head'][0], d=MINISPLIT['head'][1]),
    dict(kind='ms', at=('part', 'P-LV-BR', 22.8, 'R'), w=MINISPLIT['head'][0], d=MINISPLIT['head'][1]),
    # office head over the office / laundry door (OFFICE_HEAD_S)
    dict(kind='ms', at=('part', 'P-OFF-N', OFFICE_HEAD_S, 'R'), w=OFFICE_HEAD_W, d=MINISPLIT['head'][1]),
    # bedroom: king sleigh bed (frame overall KING_BED_W x KING_BED_L, 76 x 80
    # mattress), head on the living wall, its west side 2" east of the
    # bedroom door's east jamb (41.3" along P-LV-BR; E wall face at 153.8")
    dict(kind='bed', at=('part', 'P-LV-BR', 41.3 + 2 + KING_BED_W / 2, 'R'),
         w=KING_BED_W, d=KING_BED_L, mattress=(76, 80), sleigh=True,
         label=f'KING {KING_BED_W:g} x {KING_BED_L:g}'),
    # laundry
    # laundry: dryer at the west wall, washer on the half bath wall (swapped), both on pedestals
    # (h: the top of the machine)
    dict(kind='dryer', at=('run', 'W', DRYER_S, DRYER['gap']), w=DRYER['w'], d=DRYER['d'],
         h=PEDESTAL['h'] + DRYER['h'], label='D', url=DRYER['url']),
    dict(kind='washer', at=('part', 'P-HALL-E', WASHER_S, 'L', WASHER['gap']), w=WASHER['w'], d=WASHER['d'],
         h=PEDESTAL['h'] + WASHER['h'], label='W', url=WASHER['url']),
    # half bath
    dict(HB_SINK, at=('part', 'P-HALL-E',
                      HB_DRAIN_S - HB_SINK['drain'][0] + HB_SINK['w'] / 2, 'R')),
    dict(TOILET, at=('part', 'P-HB-E', HB_TOILET_S, 'L', TOILET_GAP)),
    # master bath: curbless shower in the north end (edge line from the NE
    # face to the bath / bedroom wall), pedestal sink on BD's N pier,
    # toilet on S2: centre 18" from the bath face of the bath / closet wall
    # (P-MB-N leg 2), held TOILET_GAP off the S2 finish face so its back
    # tank 1" off the wall (12" rough-in): the S corner is sharp now (Dec 20)
    # drain: 3" wide trench unit, 3" south of the bath N wall face (y 105:
    # P-MB-N leg 1), from the NE face (x 208) to the bath face of the bath /
    # bedroom wall (P-MB-N leg 2, side R) at the trench's north edge
    # edge (Dec 20): square to the bath / bedroom leg from the barn door's N
    # jamb, across to the block face (lands on NE just past the BD corner);
    # the floor is one plane falling parallel to that leg to the trench
    # Dec 20 (2): edge turned clockwise about the jamb half way to plan E-W
    # (edge_rot 0.5); the floor falls square to the turned edge
    dict(kind='shower', edge_from=SHOWER_END, edge_square_to=('P-MB-N', 2), edge_rot=0.5,
         trench=dict(north=MB_Y - T6 / 2, off=3.0, w=3.0, west=NE_IN + INT_SKIM,
                     east=('P-MB-N', 2, 'R')),
         label='SHOWER', label_at=(234, 94), head=(*SHOWER_DROP['at'], SHOWER_DROP['side'])),
    dict(MB_SINK, at=('run', 'BD', MB_LAV_S)),   # clear of MB_TURNING_CIRCLE
    dict(TOILET, at=('run', 'S2', MB_TOILET_S, TOILET_GAP)),
    # office
    dict(kind='desk', at=('run', 'S', 68), w=84, d=30),
    dict(kind='deskchair', at=('xy', 68, 52), face=-90, w=24, d=24),
    # water heater
    dict(WH, at=('xy', *WH_AT)),    # WH room label names it
]

# Interior door swings on the furnished plan: door = index into the
# partition's doors; hinge = 0 (the door's start jamb) | 1 (end jamb) |
# 'pair'; side = 'L' | 'R' of the polyline direction the leaf swings to;
# leaf = opening - 1" (each leaf of a pair: (opening - 1") / 2).
# kind 'barn': a surface sliding door on that side, parked toward park.
# later: only the framed opening is built; the entry is the door it is sized for.
# A-104: dashed continuation of a door's swing arc past 90 deg (degrees
# beyond open-square), to show a wide opening.  Key: an exterior door
# Opening id, or (partition, door index) of a DOOR_SWINGS entry
# (half bath: hinged W since Dec 20 (2); the kitchen counter W of it stops the
# leaf at 90 deg, so no wide swing)
WIDE_SWINGS = {'D1': 45}                          # entry

DOOR_SWINGS = [
    dict(part='P-KIT-S', door=0, hinge=0, side='L'),      # laundry: into kitchen
    dict(part='P-KIT-S', door=1, hinge=0, side='L'),      # half bath: W (sink) hinge, into kitchen
    dict(part='P-OFF-N', door=0, hinge=1, side='L'),      # office: east hinge, into laundry
    dict(part='P-LV-BR', door=0, hinge=1, side='R'),      # bedroom: into bedroom, hinged E
    dict(part='P-CLO', door=0, hinge='pair', side='R', later=True),   # closet: pairs into bedroom, later
    dict(part='P-CLO', door=1, hinge='pair', side='R', later=True),
    dict(part='P-MB-N', door=0, kind='barn', side='L', park=0),   # master bath
]

# The closet's two openings (owner, Dec 26, CMU2-17): framed for standard prehung 5'-0" x 6'-8" pairs,
# no doors or jambs now.  Rough opening's head AFF, and the owner's plywood strips over its raw edges
CLOSET_RO_H, CLOSET_STRIP = INT_DOOR['ro_h'], PLY_T

# The barn door (MB_DOOR, on the bedroom face; Dec 25, owner): stock parts.  z AFF, t along the
# bath / bedroom leg from MB_CORNER, depths off the wall's plywood face.  Open, the slab clears
# the whole finished opening; closed, it laps it `lap` each side.  The track's holes, 16" apart
# as kits come, land on the studs at t 17.35 and 33.35 (gen_sheets.MB2_STUDS) and on the header:
# no lag goes into a stud bay, where water lines may run
BARN = dict(
    slab=(38.0, 84.0, 1.375),             # w, h, thickness
    gap=0.75,                             # under it, over the bedroom floor (owner: 1/2" to 1")
    opening=(36.0, 80.0), jamb=0.5,       # finished opening; jamb liners, and the head's (+ 1/2" shim)
    ro_h=81.0, header=7.25,               # rough opening's head; (2) 2x8 over it
    lap=1.0,
    board=(0.75, 83.5, 89.0),             # 1x6 on the plywood: thickness, z0, z1
    off=1.5,                              # the slab's back: 3/4" clear of the board and the 1x4 casing
    track=dict(t0=9.85, L=79.0, h=1.5, t=0.25, spacer=1.125, cc=16.0, n=5,
               up=1.375),                 # its centre over the slab's top (kits: about 1-1/4" to 2-1/2")
    guide=1.5)                            # floor guide, along the wall, ends at the finished opening

# Room label positions on the furnished plan (default: the ROOMS position)
FURNISHED_LABELS = {
    'OFFICE': (102, 72), 'HALF BATH': (172, 103), 'LIVING': (300, 268),
    'LAUNDRY': (88.5, 128, 90),      # between the open office leaf and the washer
    'MASTER BATH': (264, 38), 'BEDROOM': (292.6, 100.1, 30),
    'KITCHEN': (117, 286),           # north of the round table
}

# ERV hanging (Dec 25, owner): two rails between a ledger on the S2 tie beam and one on the
# studs of P-CLO, the unit hung under them; nothing is fastened to the roof.  The doubled
# back exhaust and the bedroom / living supply lie on the rails (M-101).
# unit, rail: z AFF; at: the rails, from the unit's E end (the maker's hanging points, 31"
# apart, just past the unit's ends); hang: n of the maker's L plates, at the unit's bottom
# corners, 23-3/4" apart; eye: n of the chains' tops on the rails, clear of the S2 ledger;
# plate: the L plates over the unit's bottom; port: n of the ports, 12-7/8" apart, door side
# down, controls toward the closet front: OA + EA at the E end, RA + SA at the W end
ERV_HANG = dict(unit=(81.5, 91.5), rail=(90.75, 94.25), at=(-1.1875, 29.8125), past=3.5, t=1.5,
                hang=(8.625, 32.375), eye=(10.4, 30.6), plate=1.0, port=(14.0625, 26.9375))
