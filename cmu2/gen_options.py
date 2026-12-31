"""Layout options (owner's question, 2026-12-29): simpler floor plans with the same rooms, placed on the lot against the
trees and a gravity septic system.  A study: nothing here feeds the drawing set, and design.py is not changed.

    python cmu2/gen_options.py      # out/cmu2_layout_options.pdf, and the figures of notes/layout-options.md

Site frame, ft: a along the S line from the parcel's SW corner, n inside it (as gen_septic.py).
Plan frame, in.: each option's own axes, y toward its N wall; walls by their block faces.
Areas and overlaps are counted on a grid; the grid gives the published figures of the present design (check_base).
"""
import math
import os

import numpy as np
from matplotlib.path import Path

import design as d
import gen_septic as gp
import gen_site as si
import gen_trees as gt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
WT, T6, T4, SKIN = d.WALL_T, d.T6, d.T4, d.INSUL_T + d.EIFS_T
C30, S30 = math.sqrt(3) / 2, 0.5
DUG = 2.0                       # working room round the house, ft (notes/site-septic.md)
SET = si.SEPTIC_SETBACK
UW = (0.22433, 0.97451)         # the W line's direction in the site frame
RES = (86.795, 46.482)          # the residence's SW corner, site frame
PALM, PALM_R = (32.13, 11.509), 3.152

# ------------------------------------------------------------------ the septic system, one layout for all the options (D, E: L3 a pair of chambers shorter)
TR_L, TR_W, ROW = 18.2, 3.0, 5.0            # X-9's trench: four pairs of Equalizer 24 HD, 68.6 SF; rows 5' apart
HX = 28.2                                   # its header, between L1 to L3 and L4
TRENCH = {f'L{i + 1}': (HX - 0.65 - TR_L, 5.333 + ROW * i) for i in range(3)}
TRENCH.update(L4=(HX + 0.95, 5.333), R1=(HX + 0.95 + TR_L + 1.75, 5.333), R2=(HX + 0.95 + 2 * (TR_L + 1.75), 5.333))
TRENCH_SF = 4 * 2 * gp.CH['sf']


def rect(x, y, w, h):
    return [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]


def box(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]


# ------------------------------------------------------------------ option A: five walls, today's axes
A_X, A_Y0, A_E = 32.785, 0.0, 336.0         # W wall's block face; S wall's (today's); length of E
SEC = (464.785, 71.943)                     # C_SE, unmoved
A_N, A_NE = SEC[1] + A_E * C30, SEC[0] - A_E * S30
A_S2 = (SEC[1] - A_Y0) / S30
A_OUT = [(A_X, A_Y0), (SEC[0] - A_S2 * C30, A_Y0), SEC, (A_NE, A_N), (A_X, A_N)]


def _plan_a(p):
    """Today's plan inches -> site ft, with the house 6" N of its stakes (as X-10)."""
    ox, on = 30.64 + SKIN / 12 * (C30 + S30), 27.11 + SKIN / 12 * (C30 - S30) + 0.5
    return ox + (p[0] * C30 + p[1] * S30) / 12, on + (-p[0] * S30 + p[1] * C30) / 12


def _square(w, a_e, n_s):
    """A plan square to the S line: its E face at a_e, its S face at n_s (both EIFS)."""
    return lambda p: (a_e - (w + SKIN - p[0]) / 12, n_s + (p[1] + SKIN) / 12)


xi, yi = A_X + WT, A_Y0 + WT
_k = d.KIT_Y
_hall, _mbw = 165.0, 165.0
_leg = lambda y: d._L2A[0] + (y - d._L2A[1]) / d._L2U[1] * d._L2U[0]
_p = next(p for p in d.PARTITIONS if p.id == 'P-CLO')
_clo = (_p.pts[0], (-C30, -S30), [q[0] for q in _p.doors])
A = dict(
    key='A', name='FIVE WALLS', sub="today's angles, notch and bumps taken out", out=A_OUT, site=_plan_a, true_n=11.0, view=60.0,
    walls=[([(xi, _k), (d.KIT_E, _k)], T6), ([d.LV_P0, (366.041 + d._TO_LV[0] * d.CLO_SHIFT + 1, 226.532 + d._TO_LV[1] * d.CLO_SHIFT + .6)], T6),
           ([(xi, 106.75), (_hall, 106.75)], T6), ([(_hall, yi), (_hall, _k)], T6),
           ([(d.HB_E_X, 69.5), (d.HB_E_X, _k)], T6), ([(_hall, 69.5), (d.HB_E_X, 69.5)], T4),
           ([(d.HB_E_X, d.MB_Y), d.MB_CORNER, (_leg(yi), yi)], T6),
           (_p.pts, T4),
           ([(xi, 317.0), (81.0, 317.0)], T4), ([(81.0, 314.75), (81.0, A_N - WT)], T4)],
    wing=box(A_X, A_N, A_X + WT, A_N + 48), porch=box(A_X + WT, A_N, 230, A_N + 48), post=(226, A_N + 44),
    win=[((88, A_N), (152, A_N), 'W1'), ((A_X, 48), (A_X, 80), ''), ((A_X, 224), (A_X, 264), ''),
         ((232, A_Y0), (264, A_Y0), ''), ((A_NE + 24 * S30, A_N - 24 * C30), (A_NE + 96 * S30, A_N - 96 * C30), 'VIEW'),
         ((A_NE + 184 * S30, A_N - 184 * C30), (A_NE + 256 * S30, A_N - 256 * C30), '')],
    ext=[((168, A_N), (216, A_N), (216, A_N - WT), (216, A_N - WT - 42))],
    doors=[((82, _k), 37, 0, 'L', 0), ((172, _k), 37, 0, 'L', 0), ((82, 106.75), 37, 0, 'R', 0), ((238, 152.4), 37, 30, 'R', 0),
           ((d.MB_CORNER[0] + d._L2U[0] * 47.8, d.MB_CORNER[1] + d._L2U[1] * 47.8), 37, -60, 'S', 0)],
    gap=[(tuple(_clo[0][i] + t * _clo[1][i] for i in (0, 1)), 61, 210) for t in _clo[2]],
    rooms={'KITCHEN + LIVING': (180, 200), 'OFFICE': (98, 62), 'LAUNDRY': (101, 131), 'HALF BATH': (204, 97), 'MASTER BATH': (247, 58),
           'BEDROOM': (352, 118), 'CLOSET': (385, 55), 'WH': (60, 345)},
    fix=[('REF', xi + 1, 159, 35, 33), ('ICE', xi, 193, 28, 30), ('SINK', xi, 224, 24, 45), ('RANGE', xi, 270, 24, 24), ('', xi, 295, 24, 18),
         ('TABLE', 90, A_N - WT - 24, 60, 24), ('D', xi + 1, 113, 36, 30), ('W', 124, 113, 36, 30), ('DESK', 60, yi + 1, 84, 24),
         ('SHOWER', 170, yi, 43, 58), ('SHELVES', 124, 153, 44, 18)],
    rot=[('BED', 328, 144, 85, 94, 30), ('SOFA', 218, 240, 83, 35, -60), ('DAYBED', 315, 227, 85, 42, 30)],
    wc=[(d.HB_E_X - T6 / 2, 129, 180), (266, yi, 90)], lav=[(_hall + T6 / 2, 84, 16, 24), (217, yi, 24, 16)], tbl=[(136, 236)])

# ------------------------------------------------------------------ option B: a bar 24'-0" x 37'-4"
B_W, B_L = d.fi(24), d.fi(37, 4)
x0, x1, y0, y1 = WT, B_W - WT, WT, B_L - WT
s1 = y0 + 140 + T6 / 2                                      # bearing wall over the S rooms
s2 = s1 + T6 / 2 + 72 + T6 / 2                              # bearing wall under the living space
_l, _h1, _h2 = x0 + 73 + T6 / 2, x0 + 73 + T6 + 54 + T4 / 2, x0 + 73 + T6 + 54 + T4 + 36 + T4 / 2
_o = x0 + 82 + T6 / 2
_c = _o + T6 / 2 + 28 + T4 / 2
B = dict(
    key='B', name='LONG BAR', sub='square to the S line; a band of service rooms between living and quiet', out=box(0, 0, B_W, B_L),
    site=_square(B_W, 66.5, 13.333), true_n=41.0, view=90.0,
    walls=[([(x0, s2), (x1, s2)], T6), ([(x0, s1), (x1, s1)], T6), ([(_l, s1), (_l, s2)], T6), ([(_h1, s1), (_h1, s2)], T4), ([(_h2, s1), (_h2, s2)], T4),
           ([(_o, y0), (_o, s1)], T6), ([(_c, y0), (_c, s1)], T4), ([(x0, y1 - 38), (48, y1 - 38)], T4), ([(48, y1 - 40.25), (48, y1)], T4)],
    wing=box(0, B_L, WT, B_L + 48), porch=box(WT, B_L, 200, B_L + 48), post=(196, B_L + 44),
    win=[((56, B_L), (120, B_L), 'W1'), ((0, 40), (0, 72), ''), ((0, 304), (0, 344), ''), ((B_W, 256), (B_W, 320), 'VIEW'),
         ((B_W, 344), (B_W, 408), 'VIEW'), ((B_W, 44), (B_W, 116), ''), ((B_W, 176), (B_W, 200), '')],
    ext=[((136, B_L), (184, B_L), (184, y1), (184, y1 - 42))],
    doors=[((_l - T6 / 2 - 37, s2), 37, 0, 'L', 0), ((_l + T6 / 2 + 9, s2), 37, 0, 'L', 0), ((_h1 + 1.7, s2), 37, 0, 'R', 1), ((_l - T6 / 2 - 37, s1), 37, 0, 'R', 0),
           ((_h1 + 1.7, s1), 37, 0, 'O', 0), ((_h2 + 5, s1), 37, 0, 'S', 0)],
    gap=[((_c, 22), 50, 90), ((_c, 84), 50, 90)],
    rooms={'KITCHEN + LIVING': (112, 284), 'OFFICE': (50, 84), 'LAUNDRY': (62, 188), 'HALF BATH': (113, 214), 'HALL': (_h1 + 14, 200),
           'MASTER BATH': (212, 172), 'BEDROOM': (160, 130), 'CLOSET': (_c - 19, 74), 'WH': (28, y1 - 18)},
    fix=[('REF', x0 + 1, s2 + 10, 35, 33), ('ICE', x0, s2 + 44, 28, 30), ('SINK', x0, s2 + 75, 24, 45), ('RANGE', x0, s2 + 121, 24, 24),
         ('TABLE', 58, y1 - 24, 60, 24), ('W', x0 + 1, s1 + 6, 35, 30), ('D', x0 + 1, s1 + 38, 35, 30), ('DESK', x0 + 2, y0 + 1, 66, 24),
         ('SHOWER', 240, s1 + T6 / 2, 40, 72), ('DAYBED', 190, s2 + T6 / 2, 85, 42), ('BED', 168, y0, 85, 94)],
    rot=[('SOFA', 168, 322, 83, 35, -90)], wc=[(203, s2 - T6 / 2, 270), (_l + 20, s1 + T6 / 2, 90)],
    lav=[(218, s2 - T6 / 2 - 16, 20, 16), (_h1 - T4 / 2 - 14, s1 + 34, 14, 20)], tbl=[(100, 322)])

# ------------------------------------------------------------------ option C: a compact box 27'-4" x 32'-8"
C_W, C_L = d.fi(27, 4), d.fi(32, 8)
x0, x1, y0, y1 = WT, C_W - WT, WT, C_L - WT
t1 = y0 + 192.25 + T6 / 2                                   # the one bearing wall
t2 = t1 - T6 / 2 - 66 - T6 / 2                              # office / laundry and master bath / half bath
_w, _e = x0 + 101 + T6 / 2, x0 + 101 + T6 + 61 + T6 / 2
C = dict(
    key='C', name='COMPACT BOX', sub='square to the S line; one bearing wall, all plumbing in one block', out=box(0, 0, C_W, C_L),
    site=_square(C_W, 66.5, 13.333), true_n=41.0, view=90.0,
    walls=[([(x0, t1), (x1, t1)], T6), ([(x0, t2), (_e, t2)], T6), ([(_w, y0), (_w, t1)], T6), ([(_e, y0), (_e, t1)], T6),
           ([(_e, y0 + 28 + T4 / 2), (x1, y0 + 28 + T4 / 2)], T4)],
    wing=box(0, C_L, WT, C_L + 48), porch=box(WT, C_L, 184, C_L + 48), post=(180, C_L + 44),
    win=[((40, C_L), (104, C_L), 'W1'), ((0, 48), (0, 80), ''), ((0, 264), (0, 304), ''), ((C_W, 224), (C_W, 288), 'VIEW'), ((C_W, 304), (C_W, 368), 'VIEW'),
         ((C_W, 72), (C_W, 144), ''), ((136, 0), (160, 0), '')],
    ext=[((120, C_L), (168, C_L), (168, y1), (168, y1 - 42))],
    doors=[((x0 + 36.5, t1), 37, 0, 'L', 1), ((_w + 10, t1), 37, 0, 'L', 1), ((x0 + 36.5, t2), 37, 0, 'R', 0), ((C_W - WT - 42, t1), 37, 0, 'R', 1),
           ((_e, 51.5), 37, 90, 'S', 0)],
    gap=[((_e + 12, y0 + 28 + T4 / 2), 55, 0), ((_e + 76, y0 + 28 + T4 / 2), 55, 0)],
    rooms={'KITCHEN + LIVING': (146, 252), 'OFFICE': (56, 88), 'LAUNDRY + WH': (80, 182), 'HALF BATH': (148, 184), 'MASTER BATH': (145, 88),
           'BEDROOM': (250, 60), 'CLOSET': (250, 25)},
    fix=[('REF', x0 + 1, t1 + 10, 35, 33), ('ICE', x0, t1 + 44, 28, 30), ('SINK', x0, t1 + 75, 24, 45), ('RANGE', x0, t1 + 121, 24, 24),
         ('TABLE', 42, y1 - 24, 60, 24), ('W', x0 + 1, t2 + 5, 35, 30), ('D', x0 + 1, t2 + 36, 35, 30), ('DESK', x0 + 2, y0 + 1, 84, 24),
         ('SHOWER', _w + T6 / 2, y0, 61, 43), ('BED', _e + T6 / 2, 88, 94, 85), ('DAYBED', 190, t1 + T6 / 2, 85, 42)],
    rot=[('SOFA', 196, 302, 83, 35, -90)], wc=[(_e - T6 / 2, 107, 180), (_e - T6 / 2, 152, 180)],
    lav=[(_w + T6 / 2, 62, 16, 24), (_w + T6 / 2, 176, 14, 20)], tbl=[(104, 292)], wh=(x0 + 88, t2 + 20))

# ------------------------------------------------------------------ option D (owner's comments on C, 2026-12-31): C's square house,
# 29'-4" x 30'-0", with a 5'-4" square bump at its NW corner: water heater and pantry inside, shade for W1 outside
D_W, D_L, D_B = d.fi(29, 4), d.fi(30), d.fi(5, 4)
x0, x1, y0, y1 = WT, D_W - WT, WT, D_L - WT
_h = T6 / 2
t1 = 186.0                                                  # the one bearing wall
_lo = t1 - _h - 36 - _h                                     # laundry, 36" clear / office
_bw = x1 - 155 - _h                                         # bedroom's W wall: 155" along the bed's wall, as now
_hw = _bw - _h - 54 - _h                                    # half bath's W wall
_oe = 97.85                                                 # office E wall
_hm = t1 - _h - 84 - _h                                     # half bath / master bath: one wet wall, both toilets on it
_cl = y0 + 29 + T4 / 2
_ph = 383.0                                                 # panel between pantry shelves and water heater
_wy = 240.0                                                 # living room window, S jamb
D = dict(
    key='D', name='SQUARE HOUSE WITH A PANTRY BUMP', sub='square to the S line; one straight bearing wall; W1 shaded by the bump beside it',
    out=[(0, 0), (D_W, 0), (D_W, D_L), (D_B, D_L), (D_B, D_L + D_B), (0, D_L + D_B)], site=_square(D_W, 67.0, 13.333), true_n=41.0, view=90.0,
    walls=[([(x0, t1), (x1, t1)], T6), ([(x0, _lo), (_hw, _lo)], T6), ([(_hw, _lo), (_hw, t1)], T6), ([(_oe, y0), (_oe, _lo)], T6),
           ([(_oe, _hm), (_bw, _hm)], T6), ([(_bw, y0), (_bw, t1)], T6), ([(_bw, _cl), (x1, _cl)], T4), ([(x0, _ph), (D_B - WT, _ph)], T4)],
    porch=box(D_B, D_L, 214, D_L + 54), fin=D_B,
    roof=[(-14, -14), (D_W + 14, -14), (D_W + 14, D_L + 14), (214, D_L + 14), (214, D_L + 54), (D_B + 14, D_L + 54), (D_B + 14, D_L + D_B + 14), (-14, D_L + D_B + 14)],
    win=[((72, D_L), (136, D_L), 'W1'), ((0, 48), (0, 80), ''), ((0, 264), (0, 304), ''), ((D_W, _wy), (D_W, _wy + 72), 'VIEW'),
         ((D_W, 64), (D_W, 136), ''), ((136, 0), (160, 0), '')],
    ext=[((152, D_L), (200, D_L), (200, y1), (200, y1 - 42))],
    doors=[((47.5, t1), 37, 0, 'L', 1), ((143.5, t1), 37, 0, 'L', 1), ((47.5, _lo), 37, 0, 'R', 1), ((191.5, t1), 37, 0, 'R', 0), ((_bw, 41.5), 37, 90, 'S', 0)],
    gap=[((_bw + 14, _cl), 61, 0), ((_bw + 88, _cl), 61, 0)],
    rooms={'KITCHEN + LIVING': (171, 294), 'OFFICE': (56, 80), 'LAUNDRY': (64, 170), 'HALF BATH': (154, 149), 'MASTER BATH': (149, 64),
           'BEDROOM': (278, 66), 'CLOSET': (300, 26), 'WH': (42, 408)},
    fix=[('REF', x0 + 1, 195.7, 35, 32.8), ('ICE', x0, 229.5, 28, 30), ('SINK', x0, 260, 24, 45), ('RANGE', x0, 306, 24, 24), ('TABLE', x0, 331, 24, 24),
         ('PANTRY', x0, 355.5, 18, 25), ('TABLE', 74, y1 - 24, 60, 24), ('SHELVES', 89, t1 + _h, 48, 18),
         ('D', x0 + 5, 150.5, 31.5, 29), ('W', _hw - _h - 35.1, 150.5, 31.1, 29), ('DESK', x0 + 1.5, y0, 84, 30), ('LINEN', _oe + _h, _hm + _h, 18, _lo - _hm - T6),
         ('SHOWER', _oe + _h, y0, 81.8, 40), ('DAYBED', x1 - 85, t1 + _h, 85, 42), ('BED', 232, t1 - _h - 94, 85, 94), ('CHAIR', 284, y1 - 39, 26, 39)],
    rot=[('SOFA', 220.3, _wy + 36, 83, 34.6, -90)], wc=[(_hw + _h + 27, _hm + _h, 90), (_oe + _h + 18.5, _hm - _h, 270)],
    lav=[(_hw + _h, 147.5, 17.75, 30), (145, _hm - _h - 15, 22, 15)], tbl=[(112, 266)], wh=(23, 401.5), circle=(148, 38),
    short=dict(L3=14.0),                                    # trench L3 is three pairs long, so that the tank fits beside it
    dims=[((x0 + 24, 340), (74, 340)), ((x0 + 18, 368), (D_B - WT, 368)), ((x0 + 24, 250), (90, 250)), ((134, 266), (203, 266)), ((237.6, _wy + 54), (x1, _wy + 54)),
          ((221, t1 + _h), (221, _wy - 5.5)), ((90, t1 + _h + 18), (90, y1 - 24)), ((81, _lo - _h), (81, t1 + _h)), ((_hw + _h + 17.75, 177), (_bw - _h, 177)),
          ((179, _hm + _h + 30.5), (179, t1 - _h)), ((112, _hm - _h - 30.5), (112, y0)), ((162, _hm - _h - 15), (162, y0)), ((14, y0 + 30), (14, _lo - _h)),
          ((317, 120), (x1, 120)), ((238, _cl + T4 / 2), (238, t1 - _h - 94)), ((_bw + _h, 122), (232, 122)), ((305, t1 + _h + 42), (305, y1 - 39))])
_t, _u, _v = C['walls'][0][0][0][1], C['walls'][2][0][0][0] + T6 / 2, C['walls'][3][0][0][0] - T6 / 2
C['circle'] = (_u + 30.5, 38)
C['dims'] = [((20, _t + 145), (20, C_L - WT)), ((WT + 24, 290), (82, 290)), ((213, 330), (C_W - WT, 330)), ((275, _t + 24), (C_W - WT, _t + 24)),
             ((100, C['walls'][1][0][0][1] - _h), (100, _t + _h)), ((_u, 152), (_v - 30.5, 152)), ((_u, 107), (_v - 30.5, 107)), ((_u + 16, 66), (_v, 66)), ((14, 32), (14, C['walls'][1][0][0][1] - _h))]

# ------------------------------------------------------------------ option E (owner, 2026-12-31): D's floor plan under a gable-end roof.  The ridge
# runs N-S over the middle of the house, so that no slope drains onto W1 and the entry; the W slope runs on over the bump; a low porch roof.
# Vaulted (scissor) trusses over the kitchen and living room; wall N is block up to the roof, so that its beam follows the slope and clears the
# high round window (owner, 2026-12-31)
E_PITCH, E_RIDGE, E_BEAR, E_HEEL = 4 / 12, D_W / 2, d.S_WALL_CMU + d.S_WALL_TIE, 6.0
E_PORCH = (108.0, 2 / 12)                                   # the porch roof: underside at wall N, AFF; its fall outward
E_VAULT, E_ROUND = 2 / 12, (236.0, 92.0, 12.0)              # the vault's slope; the round window: plan x, middle AFF, radius
E = dict(D, key='E', name="D'S FLOOR PLAN, GABLE ROOF", sub='the same walls, rooms and place on the lot as D; trusses with the ridge N-S, vaulted over the kitchen and living room',
         roof=[(-14, -14), (D_W + 14, -14), (D_W + 14, D_L + 14), (D_B + 14, D_L + 14), (D_B + 14, D_L + D_B + 14), (-14, D_L + D_B + 14)],
         cover=D['roof'], low=box(D_B, D_L, 214, D_L + 54), ridge=((E_RIDGE, -14), (E_RIDGE, D_L + 14)), post=(210, D_L + 50))

# Clear room dimensions as on A-101: x, y, direction of a line through the room, and where on it its figure stands (0 to 1)
A['span'] = [(150, 268, 0, .4), (163, 260, 90, .72), (300, 262, -60, .25), (98, 44, 0, .5), (62, 70, 90, .72), (100, 115, 0, .5), (79.5, 128, 90, .5), (200, 78, 0, .5), (191, 120, 90, .72),
             (240, 42, 0, .55), (246, 40, 90, .82), (375, 118, -60, .3), (330, 90, 30, .5), (385, 44, 30, .28), (432, 72, -60, .5), (60, 325, 0, .42), (75, 340, 90, .66)]
B['span'] = [(150, 262, 0, .45), (129, 300, 90, .62), (50, 62, 0, .5), (84, 80, 90, .5), (62, 164, 0, .6), (77, 180, 90, .8), (113, 188, 0, .5), (92, 200, 90, .3), (_h1 + 20, 162, 0, .5), (_h1 + 33, 190, 90, .6),
             (216, 187, 0, .3), (238, 180, 90, .14), (160, 112, 0, .3), (270, 100, 90, .6), (_c - 16, 14, 0, .5), (_c - 7, 70, 90, .75), (28, B_L - WT - 31, 0, .42), (42, B_L - WT - 16, 90, .66)]
C['span'] = [(150, 273, 0, .45), (138, 252, 90, .82), (56, 64, 0, .5), (94, 88, 90, .45), (78, 162, 0, .5), (50, 180, 90, .62), (148, 170, 0, .45), (171, 184, 90, .75), (150, 54, 0, .35), (172, 87, 90, .28),
             (250, 44, 0, .5), (300, 60, 90, .3), (250, 12, 0, .4), (305, 20, 90, .5)]
D['span'] = E['span'] = [(166, 232, 0, .4), (139.5, 240, 90, .87), (56, 60, 0, .4), (89, 78, 90, .55), (61, 151, 0, .5), (47, 165, 90, .5), (150, 134, 0, .3), (156, 162, 0, .55), (169, 150, 90, .27), (149, 52, 0, .3), (179, 66, 90, .2),
                         (278, 48, 0, .55), (222, 64, 90, .36), (300, 12, 0, .4), (222, 22, 90, .5), (40, 390, 0, .36), (52, 400, 90, .5)]
OPTIONS = (A, B, C, D, E)


def e_ceiling(x):
    """E's ceiling over the kitchen and living room, AFF, at plan x."""
    return E_BEAR + .9 + E_VAULT * min(x - WT, D_W - WT - x)


assert min(math.hypot(x - E_ROUND[0], e_ceiling(x) - E_ROUND[1]) for x in range(190, 290)) - E_ROUND[2] > 10
#            the tank, site frame ft: a, n, w, h.  7'-0" x 4'-6": the smallest 900 gal one on DEP's list (notes/site-septic.md)
TANK_AT = dict(A=(35.6, 9.85, 7.0, 4.5), B=(29.1, 14.85, 8.0, 5.5), C=(29.1, 14.85, 4.5, 7.0), D=(25.0, 14.85, 7.0, 4.5), E=(25.0, 14.85, 7.0, 4.5))
# today, site frame (EIFS) and its room areas, SF
NOW = [(30.64, 27.11), (46.14, 53.96), (50.47, 51.46), (48.81, 48.57), (58.91, 42.74), (60.58, 45.63), (67.58, 41.58), (67.58, 12.83), (49.93, 12.83),
       (46.58, 21.39), (48.74, 25.13), (44.39, 27.65), (40.72, 21.3)]
NOW_SLABS = [[(48.579, 48.512), (51.329, 53.275), (61.721, 47.275), (58.971, 42.512)],
             [(44.325, 27.874), (48.971, 25.191), (46.768, 21.374), (49.743, 13.776), (39.575, 19.647)]]
NOW_ROOMS = {'KITCHEN + LIVING': 389.9, 'OFFICE': 80.6, 'LAUNDRY': 29.2, 'HALF BATH': 28.4, 'MASTER BATH': 50.8, 'BEDROOM': 153.6, 'CLOSET': 30.3, 'WH': 9.4}


# ------------------------------------------------------------------ geometry
def area(p):
    return abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(p, p[1:] + p[:1]))) / 2


def grow(poly, r):
    """A convex or concave ring (counter-clockwise) with every side moved out by r, corners sharp."""
    out = []
    for p, q, s in zip(poly[-1:] + poly[:-1], poly, poly[1:] + poly[:1]):
        u, v = si._unit(p, q), si._unit(q, s)
        k = r / (1 + u[0] * v[0] + u[1] * v[1])
        out.append((q[0] + k * (u[1] + v[1]), q[1] - k * (u[0] + v[0])))
    return out


class Grid:
    def __init__(self, x0, x1, y0, y1, h):
        self.h = h
        self.X, self.Y = np.meshgrid(np.arange(x0, x1, h) + h / 2, np.arange(y0, y1, h) + h / 2)
        self.p = np.c_[self.X.ravel(), self.Y.ravel()]

    def inside(self, poly):
        return Path(poly).contains_points(self.p).reshape(self.X.shape)

    def dist(self, poly, closed=True):
        best = np.full(len(self.p), 1e9)
        for a, b in zip(poly, poly[1:] + (poly[:1] if closed else [])):
            a, b = np.array(a), np.array(b)
            v = b - a
            t = np.clip(((self.p - a) @ v) / (v @ v), 0, 1)
            best = np.minimum(best, np.hypot(*(self.p - a - t[:, None] * v).T))
        out = best.reshape(self.X.shape)
        if closed:
            out[self.inside(poly)] = 0
        return out

    def disc(self, c, r):
        return np.hypot(self.X - c[0], self.Y - c[1]) <= r

    def sf(self, mask):
        return float(mask.sum()) * self.h ** 2


SITE = Grid(-12, 112, -6, 80, 0.25)


def roots(bldg, slabs=()):
    """Per tree: SF of its root circle dug for the house and door slabs with 2' round them, and its share in percent."""
    dug = SITE.dist(bldg) <= DUG
    for s in slabs:
        dug |= SITE.dist(s) <= DUG
    out = {}
    for t in gt.TREES:
        sf = SITE.sf(dug & SITE.disc(t['at'], t['dbh']))
        out[t['id']] = (sf, 100 * sf / (math.pi * t['dbh'] ** 2))
    return out


def check_base():
    """The grid gives the figures of notes/site-septic.md for the design as staked: 163 SF and 35 SF."""
    r = roots(NOW, NOW_SLABS)
    assert abs(r['T1'][0] - 163) < 1.5 and abs(r['T2'][0] - 35) < 1.5, r
    return r


def rooms(o):
    """Room areas, SF, between finish faces (doorways counted as wall, as A-101)."""
    xs, ys = [p[0] for p in o['out']], [p[1] for p in o['out']]
    g = Grid(min(xs) - 5, max(xs) + 5, min(ys) - 5, max(ys) + 5, 1.0)
    free = g.inside(grow(o['out'], -WT))
    for pts, t in o['walls']:
        free &= g.dist(list(pts), closed=False) > t / 2
    lab, out = np.zeros(free.shape, int), {}
    for i, (name, (x, y)) in enumerate(o['rooms'].items(), 1):
        j, k = int((y - g.Y[0, 0]) + .5), int((x - g.X[0, 0]) + .5)
        assert free[j, k] and not lab[j, k], (o['key'], name, 'its label is in a wall, or in room', lab[j, k])
        todo = [(j, k)]
        lab[j, k] = i
        while todo:
            r, c = todo.pop()
            for q in ((r + 1, c), (r - 1, c), (r, c + 1), (r, c - 1)):
                if free[q] and not lab[q]:
                    lab[q] = i
                    todo.append(q)
        out[name] = (lab == i).sum() / 144
    return out


def seg_poly(p, ring):
    return min(si._seg_dist(p, a, b) for a, b in zip(ring, ring[1:] + ring[:1]))


def ring_dist(a, b):
    return min(min(seg_poly(p, b) for p in a), min(seg_poly(p, a) for p in b))


def disc_dist(c, r, ring):
    return (0 if Path(ring).contains_point(c) else seg_poly(c, ring)) - r


def facts(o):
    """Areas, tree and septic figures of one option; asserts every clearance the study claims."""
    ring = [o['site'](p) for p in grow(o['out'], SKIN)]
    porch = [o['site'](p) for p in o['porch']]
    tr = {k: rect(*q, o.get('short', {}).get(k, TR_L), TR_W) for k, q in TRENCH.items()}
    tank = rect(*TANK_AT[o['key']])
    c1, r1 = gt.TREES[0]['at'], gt.TREES[0]['dbh']
    to_w = lambda q: q[0] * UW[1] - q[1] * UW[0]
    clear = dict(
        trench_house=min(ring_dist(t, ring) for t in tr.values()), tank_house=ring_dist(tank, ring),
        tank_trench=min(ring_dist(tank, t) for t in tr.values()), trench_palm=min(disc_dist(PALM, PALM_R, t) for t in tr.values()),
        tank_palm=disc_dist(PALM, PALM_R, tank), trench_cedar=min(disc_dist(c1, r1, t) for t in tr.values()), tank_cedar=disc_dist(c1, r1, tank),
        w=min(to_w(q) for t in [*tr.values(), tank] for q in t), s=min(q[1] for t in [*tr.values(), tank] for q in t),
        small_cedar=min(disc_dist(gt.TREES[2]['at'], gt.TREES[2]['dbh'], t) for t in tr.values()))
    need = dict(trench_house=SET, tank_house=SET, tank_trench=1.5, trench_palm=0, tank_palm=0, trench_cedar=0, tank_cedar=-1.0, w=SET, s=SET, small_cedar=0)
    for k, v in need.items():
        assert clear[k] >= v - 0.005, (o['key'], k, round(clear[k], 2), 'needs', v)
    credit = sum(int((q[1][0] - q[0][0] + .1) // 4.0) * 2 * gp.CH['sf'] if k == 'L3' and 'short' in o else TRENCH_SF for k, q in tr.items() if k[0] == 'L')
    assert credit >= si.septic_required(gp.LOADING, 0.0), (o['key'], credit)
    block = o['out']
    per = sum(math.dist(a, b) for a, b in zip(block, block[1:] + block[:1])) / 12
    roof = (area(o.get('cover', o['roof'])) if 'roof' in o else area(grow(block, SKIN + d.ROOF_OVERHANG)) + area(o['porch']) * (1 - (SKIN + d.ROOF_OVERHANG) / 48)) / 144      # the porch past the eave
    return dict(credit=credit, ring=ring, porch=porch, tr=tr, tank=tank, clear=clear, rooms=rooms(o), roots=roots(ring, [porch] + [[o['site'](p) for p in o[k]] for k in ('wing',) if k in o]), block=area(block) / 144,
                eifs=area(grow(block, SKIN)) / 144, inside=area(grow(block, -WT)) / 144, per=per, corners=len(block), roof=roof,
                to_res=seg_poly(RES, ring), north=max(q[1] for q in ring[-3:-1]), south=min(q[1] for q in ring), west=min(to_w(q) for q in ring))


def w1_sun(face, over, up, fin=0.0, off=0.0):
    """Hours of afternoon sun at the middle of W1's counter on Jun 21, Aug 22 and Sep 22; trees are not counted.  face: true
    bearing the wall faces; roof `over` ft past it, `up` ft over the counter; a wall on its W side `fin` ft long, `off` ft away."""
    la, out = math.radians(30.15), []
    for day in (172, 234, 265):
        dec, t = math.radians(23.45) * math.sin(2 * math.pi * (284 + day) / 365), 0
        for i in range(12 * 60, 20 * 60):
            w = math.radians(15 * (i / 60 - 12))
            alt = math.asin(math.sin(la) * math.sin(dec) + math.cos(la) * math.cos(dec) * math.cos(w))
            az = math.degrees(math.atan2(-math.cos(dec) * math.sin(w), (math.sin(dec) - math.sin(alt) * math.sin(la)) / math.cos(la)))
            dl = math.radians((az - face + 180) % 360 - 180)
            lit = alt > math.radians(3) and abs(dl) < math.pi / 2 and over * math.tan(alt) / math.cos(dl) < up
            t += lit and not (dl < 0 and fin * math.tan(-dl) >= off)
        out.append(t / 60)
    return out


def sun(o=None):
    """w1_sun of an option, or of today's W1 between the water heater's bump and the entry."""
    if o is None:
        return w1_sun(349, 4.33, 8.7, 3.33, 3.33)
    a, b, _ = o['win'][0]
    if 'fin' in o:
        return w1_sun(360 - o['true_n'], 4.5, 8.7, (o['out'][4][1] - a[1]) / 12, ((a[0] + b[0]) / 2 - o['fin']) / 12)
    return w1_sun(360 - o['true_n'], 4, 8.7, 4, ((a[0] + b[0]) / 2 - o['wing'][1][0]) / 12)


def now_reserve(north):
    """Least distance, ft, of the two reserve trenches from today's house moved `north` ft N of its stakes."""
    ring = [(a, n + north) for a, n in NOW]
    return min(ring_dist(rect(*TRENCH[k], TR_L, TR_W), ring) for k in ('R1', 'R2'))


if __name__ == '__main__':
    import options_draw
    options_draw.main()
