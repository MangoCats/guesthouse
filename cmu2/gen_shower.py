"""P-103: the master bath shower's water lines and the hose bibb/rinse station's (CMU2-35, owner, 2026-12-29): the valve on the
N wall over the trench, the head on an arm from the ceiling between rafters 14 and 15, and the notch's hose bibb fed over the wall
between rafters 12 and 13, its shutoff behind a panel in the half bath's S wall.  Until then a 3" stainless tube across the shower
carried the head and the bibb's line.

Plan inches, z AFF, as everywhere.  Studs are assumed; check() has every clearance the layout rests on.
"""
import math

import fitz

import design as d
import gen_cmu2
import gen_furnish as gf
import gen_sheets as gs
import titleblock as tb
from cmu2_model import Model, fmt_fi
from titleblock import U, new_sheet

PEX = d.PEX_OD
SKIN = d.PLY_T                                  # board on each face of the stud wall
VALVE, HAND, DROP, BIBB = d.SHOWER_VALVE, d.SHOWER_HAND, d.SHOWER_DROP, d.BIBB_LINE
# the N wall's studs, x.  It runs through to the corner beside the notch; the stub to the notch butts into it from the S.
# BACK: a 2x4 laid flat at the shower side, for the boards of the inside corner there: 4" are left behind it for the shutoff
STUDS = ((201.625, 203.125), (214.5, 216.0), (230.5, 232.0), (246.5, 248.0))
BACK = (207.125, 210.625)
# the three lines past the duct to EG-2, W of it; they swing E to the valve under it, behind the slide bar blocking
RISE = dict(H=234.2, M=236.0, C=237.9)
LANE_Y = 106.65                                 # bath side of the trunks; behind the blocking lower down
RUN_Y = 109.5                                   # there
BLOCK_Z = (2.0, 3.5)                            # 2x6 between the rafters, over the ceiling's face
LINE_Z = 1.3                                    # lines in the rafter bays, over the ceiling's face
COLD_Y, COLD_Z = 110.9, 95.0                    # the bibb's branch W past V1, on the half bath side
LEVER = 1.5                                     # the shutoff's lever, off its middle (assumed)


def layout(m: Model, pts=None):
    """The lines as [(x, y, z)], and what they pass.  pts: gen_sheets.plumb_points', if at hand."""
    import gen_struct as st
    raf = {r['no']: (r['xs'] - d.RAFTER_W / 2, r['xs'] + d.RAFTER_W / 2) for r in st.rafters(m)}
    top = lambda x, y: m.tie_top((x, y))
    hx, hy = DROP['at']
    by = (pts or gs.plumb_points(m)[0])['xshower'][1]
    v, zt = VALVE, dict(zip('HRC', gs.HBE_PIPE_Z))
    b = v['body'] / 2
    H = [(RISE['H'], LANE_Y, zt['H']), (RISE['H'], LANE_Y, 87), (RISE['H'], RUN_Y, 82), (v['x'] - b - 0.6, RUN_Y, 60),
         (v['x'] - b - 0.6, RUN_Y, v['z']), (v['x'] - b, RUN_Y, v['z'])]
    C = [(RISE['C'], LANE_Y, zt['C']), (RISE['C'], LANE_Y, 87), (RISE['C'], RUN_Y, 82), (v['x'] + b + 0.6, RUN_Y, 60),
         (v['x'] + b + 0.6, RUN_Y, v['z']), (v['x'] + b, RUN_Y, v['z'])]
    zc = lambda x, y: top(x, y) + LINE_Z
    M = [(v['x'], RUN_Y, v['z'] + b), (v['x'], RUN_Y, 60), (RISE['M'], RUN_Y, 82), (RISE['M'], LANE_Y, 87), (RISE['M'], LANE_Y, 105),
         (RISE['M'], d.MB_Y, 108), (RISE['M'], d.MB_Y, zc(hx, d.MB_Y)), (hx, d.MB_Y - 8, zc(hx, d.MB_Y - 8)), (hx, hy, zc(hx, hy))]
    hand = [(v['x'], RUN_Y, v['z'] - b), (v['x'], RUN_Y, 40.8), (HAND['x'], RUN_Y, 40.8), (HAND['x'], RUN_Y, HAND['z'])]
    q = BIBB
    xd, xu, ys, zs = q['down'], q['up'], q['y'], q['z']
    B = [(226.15, 107.15, COLD_Z), (224.0, COLD_Y, COLD_Z), (STUDS[1][0] - 0.5, COLD_Y, COLD_Z), (xd, ys, COLD_Z), (xd, ys, zs), (xu, ys, zs),
         (xu, ys, zc(xu, ys)), (xu, by, zc(xu, by)), (q['x'], by, zc(q['x'], by)), (q['x'], by, gs.rinse_z(m))]
    ceil = top(hx, hy)
    under = ceil + 0.6 - DROP['arm'] - DROP['neck'] - DROP['plate']     # the arm screws 0.6 into the elbow over the ceiling's face
    return dict(raf=raf, top=top, H=H, C=C, M=M, hand=hand, B=B, head=(hx, hy), ceil=ceil, under=under, bibb_y=by, zt=zt,
                cups=(zc(xu, ys) - zs) / 12 * 0.0092 * 16)


def check(m: Model):
    """Clearances, in.: every one has to be over 0, or the layout does not work."""
    f, r = layout(m), PEX / 2
    raf, duct = f['raf'], next(q for q in gs.erv_ducts(m) if q['id'] == 'EG-2')
    dx, dz = duct['pts'][-1][0], duct['pts'][-1][2]
    v1 = gs.vent_routes(m)['V1'][0]
    cav = (d.MB_Y - d.T6 / 2 + SKIN, d.MB_Y + d.T6 / 2 - SKIN)              # the stud space, y
    bay, vb = (STUDS[2][1], STUDS[3][0]), VALVE['body'] / 2
    od = d.WATER_OD
    wall = m.pt('NE', 10, -(d.INSUL_T + d.EIFS_T))[0]                       # the notch E wall's finish
    rb = r + BIBB['foam']
    p, e_wall = BIBB['panel'], d.HB_E_X - d.T6 / 2
    foam = d.RAFTER_SEAT + d.ROOF_LAYERS[1][1] - d.ROOF_FOAM                # its underside over the ceiling's face
    a, b = gen_cmu2.leg_face(gf.part_by_id('P-MB-N'), 1, 1)
    out = {
        'line past the duct to EG-2': dx - duct['od'] / 2 - RISE['C'] - r,
        'line past the foam of H': d.MB_Y - od['H'] / 2 - LANE_Y - r,
        'line off the backer board': LANE_Y - r - cav[0],
        'lines behind the 1-1/2" blocking': RUN_Y - r - cav[0] - 1.5,
        'lines off the bedroom plywood': cav[1] - RUN_Y - r,
        'C over the duct': f['zt']['C'] - od['C'] / 2 - dz - duct['od'] / 2,
        'first line off the stud': RISE['H'] - r - bay[0],
        'between two lines': min(RISE['M'] - RISE['H'], RISE['C'] - RISE['M']) - PEX,
        'valve body off the studs': min(VALVE['x'] - vb - 0.6 - r - bay[0], bay[1] - VALVE['x'] - vb - 0.6 - r),
        'trim plate off the angled wall': b[0] - VALVE['x'] - VALVE['trim'] / 2,
        'riser inside rafter bay 14-15': min(RISE['M'] - raf[14][1], raf[15][0] - RISE['M']) - r,
        'head block under the roof foam': foam - BLOCK_Z[1],
        'cold line past vent V1': COLD_Y - r - v1[1] - gs.VENT_OD['V1'] / 2,
        'cold line off the half bath plywood': cav[1] - COLD_Y - r,
        'cold line over the box of Wk': COLD_Z - r - gs.LIGHT_Z['Wk'] - 2.0,
        'panel between the studs': min(p[0] - STUDS[0][1], STUDS[1][0] - p[1]),
        'shutoff lines inside the panel': min(BIBB['up'] - p[0], p[1] - BIBB['down']) - r,
        'shutoff off the 2x4 behind it': BIBB['y'] - r - cav[0] - 1.5,
        'shutoff lever behind the panel': cav[1] - BIBB['y'] - LEVER,
        'panel over the later grab bar, less 12"': p[2] - 35.25 - 12.0,
        'later grab bar inside its wall': e_wall - d.HB_BAR_S[1] - 1.5 - gen_cmu2.leg_face(gf.part_by_id('P-MB-N'), 1, -1)[0][0],
        'bibb line inside rafter bay 12-13': min(BIBB['up'] - raf[12][1], raf[13][0] - BIBB['up']) - rb,
        'drop off rafter 12': BIBB['x'] - rb - raf[12][1],
        'drop off the wall finish': wall - BIBB['x'] - rb,
        'bibb line under the roof foam': foam - LINE_Z - rb}
    return out


COL = dict(H=gs.C_HW, C=gs.C_CW, R=gs.C_RC, M=gs.C_MIX)
WOOD = dict(fill='#f3e3c3', stroke='#8e5a2b', sw=0.7)
BLK = dict(fill='#f6d7a7', stroke='#b07800', sw=0.6, extra='stroke-dasharray="6 4"')


def _lab(det, p, q, lines, end=False, dz=2.35):
    det.leader(p, q, lines[0], anchor='end' if end else 'start')
    for i, s in enumerate(lines[1:], 1):
        det.text((q[0] + (-0.3 if end else 0.3), q[1] - dz * i - 0.55), s, 8, anchor='end' if end else 'start', fill='#333')


def _circ(det, x, z, r, **k):
    det.poly([(x + r * math.cos(math.pi * i / 16), z + r * math.sin(math.pi * i / 16)) for i in range(32)], **k)


def wall_det(m: Model, f):
    """1: the N wall from the shower, board and tile off, looking N: E at the right."""
    det = gs.Det(16)
    x0, x1 = 201.6, 249.6
    top = f['top'](220, d.MB_Y)
    R = det.rect
    R(x0, -3, x1, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    R(x0, 0, x1, 1.5, **WOOD)
    wt = top - d.HEAD_PLATE - d.WALL_GAP
    R(x0, wt - 3, x1, wt, **WOOD)
    R(x0, top - d.HEAD_PLATE, x1, top, fill='#d9b779', stroke='#8e5a2b', sw=0.7)
    for a, b in (*STUDS, BACK):
        R(a, 1.5, b, wt - 3, **WOOD)
    R(BACK[1], 30, STUDS[3][0], 40, **BLK)
    R(BACK[1], 60, STUDS[3][0], 84, **BLK)
    R(STUDS[2][1], 41, STUDS[3][0], 48, **BLK)
    ln = lambda pts, k, sw=2.4, **e: det.line([(p[0], p[2]) for p in pts], stroke=COL[k], sw=sw, **e)
    xe = 227.75
    for k in 'HRC':
        z, w = f['zt'][k], d.WATER_OD[k] / 2
        R(xe, z - w, x1, z + w, fill='#eeeeee', stroke='#aaa', sw=0.5)
        det.line([(xe, z), (x1, z)], stroke=COL[k], sw=2.4, extra='stroke-dasharray="7 4"' if k == 'R' else '')
    xv = gs.DWV_V1_X
    R(xv - 1.19, 0, xv + 1.19, 107, fill='#e4efe9', stroke=gs.C_VNT, sw=1.0)
    ln(f['B'][:7], 'C')
    _circ(det, 222.0, gs.LIGHT_Z['Wk'], 2.0, fill='#fff', stroke='#b07800', sw=1.0)
    q = next(q for q in gs.erv_ducts(m) if q['id'] == 'EG-2')
    _circ(det, q['pts'][-1][0], q['pts'][-1][2], q['od'] / 2, fill='#fbe3dc', stroke='#c0392b', sw=1.4)
    for k in 'HCM':
        ln(f[k][:7], k)
    ln(f['hand'], 'M')
    v = VALVE
    R(v['x'] - 2.5, v['z'] - 2.5, v['x'] + 2.5, v['z'] + 2.5, fill='#fff', stroke='#333', sw=1.0)
    _circ(det, v['x'], v['z'], v['trim'] / 2, stroke='#333', sw=1.0)
    _circ(det, HAND['x'], HAND['z'], 0.9, fill='#fff', stroke=gs.C_MIX, sw=1.4)
    R(HAND['x'] - 0.5, *HAND['bar'][:1], HAND['x'] + 0.5, HAND['bar'][1], fill='#3d4b5c', stroke='none')
    xl, xr = 198.0, 252.0
    for p, z, s in (((xv - 0.6, 24), 24, ['vent V1, 2"']), ((212, 35), 38, ['2x10, later', 'grab bar']), ((208.8, 14), 12, ['2x4 laid flat,', 'shower side']), ((211, 72), 72, ['2x10 band']),
                    ((220.4, 91), 87, ['light Wk: box']), ((210, COLD_Z), 97, ['cold to the hose', 'bibb\'s shutoff (2),', 'half bath side'])):
        _lab(det, p, (xl, z), s, True, 3.2)
    for p, z, s in (((RISE['M'], 110), 114, ['mixed line up into', 'rafter bay 14-15']),
                    ((246, f['zt']['H']), 104.5, ['H, R, C trunks; the 3', 'lines pass them (3)']),
                    ((242.6, 91), 92, ['4" duct to grille EG-2']),
                    ((RISE['C'], 89), 83, ['H, mixed, cold: W of', 'the duct, then behind', 'the blocking']),
                    ((v['x'] + 3.3, v['z'] + 1), 50, [f'VALVE {fmt_fi(v["z"])} AFF,', 'with diverter']),
                    ((HAND['x'] + 0.4, 57), 64, ['hand shower, slide bar']),
                    ((HAND['x'] + 0.6, HAND['z'] - 0.6), 36, ['hand shower outlet'])):
        _lab(det, p, (xr, z), s, False, 3.2)
    det.dim((v['x'], 0), (b_end(), 0), (0, -6), gs.fin(b_end() - v['x']))
    det.dim((HAND['x'], -6), (v['x'], -6), (0, -6), gs.fin(v['x'] - HAND['x']))
    det.dim((d.NE_IN, 0), (HAND['x'], 0), (0, -6), gs.fin(HAND['x'] - d.NE_IN))
    return det


def b_end():
    """x of the N wall's E end, bath face."""
    return gen_cmu2.leg_face(gf.part_by_id('P-MB-N'), 1, 1)[1][0]


def head_det(m: Model, f):
    """5: section N-S at the head, looking W: N at the right."""
    det = gs.Det(24)
    hx, hy = f['head']
    y0, y1 = 62.0, 116.0
    c = lambda y: f['top'](hx, y)
    g, fo, h = d.RAFTER_SEAT, d.ROOF_FOAM, d.ROOF_LAYERS[1][1]
    band = lambda a, b, ya=y0, yb=y1, **k: det.poly([(ya, c(ya) + a), (yb, c(yb) + a), (yb, c(yb) + b), (ya, c(ya) + b)], **k)
    band(g, g + h, fill='#faf1df', stroke='#8e5a2b', sw=0.6)
    band(g + h - fo, g + h, fill='#f7e9a8', stroke='#b8a030', sw=0.5)
    band(g + h, g + h + 0.6, fill='#d9b779', sw=0.6)
    band(0, g, fill='#ececec', stroke='#555', sw=0.6)
    band(BLOCK_Z[0], BLOCK_Z[1], hy - 2.75, hy + 2.75, **WOOD)
    det.rect(y0, -3, y1, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    n, s = d.MB_Y + d.T6 / 2, d.MB_Y - d.T6 / 2
    det.poly([(s, 0), (n, 0), (n, c(n)), (s, c(s))], **WOOD)
    for a, b in ((30, 40), (60, 84)):
        det.rect(s + 0.5, a, s + 2.0, b, **BLK)
    for k in 'HRC':
        _circ(det, d.MB_Y, f['zt'][k], d.WATER_OD[k] / 2, fill='#eee', stroke=COL[k], sw=1.2)
    det.line([(p[1], p[2]) for p in f['M']], stroke=gs.C_MIX, sw=2.4)
    t = f['ceil'] + 0.6
    det.rect(hy - 0.42, t - DROP['arm'], hy + 0.42, t, fill='#cfd4da', stroke='#333', sw=0.8)
    det.rect(hy - 0.5, t - DROP['arm'] - DROP['neck'], hy + 0.5, t - DROP['arm'], fill='#cfd4da', stroke='#333', sw=0.6)
    det.rect(hy - 8, f['under'], hy + 8, f['under'] + DROP['plate'], fill='#555', stroke='#000', sw=0.8)
    det.poly([(hy - 1.6, c(hy - 1.6)), (hy + 1.6, c(hy + 1.6)), (hy + 1.6, c(hy) - 0.7), (hy - 1.6, c(hy) - 0.7)], fill='#fff', sw=0.9)
    _circ(det, s - 0.6, VALVE['z'], 1.0, fill='#fff', stroke='#333', sw=1.0)
    x = 58.0
    for p, z, w in (((hy - 2.0, c(hy) + 2.7), 112, ['2x6 between rafters', '14, 15; elbow with ears']),
                    ((hy - 1.4, c(hy) - 0.4), 100, ['trim block cut to the', '2:12 ceiling, sealed']),
                    ((hy - 0.4, 95), 88, [f'{DROP["arm"]:g}" stock ceiling arm']),
                    ((hy - 7.8, f['under'] + 0.4), 80, ['16" head']),
                    ((100, c(100) + LINE_Z), 126, ['mixed line in the bay, under', 'the foam; no rafter drilled'])):
        _lab(det, p, (x, z), w, True, 4.8)
    det.dim((hy, 0), (hy, f['under']), (0.001, 0), f'about {fmt_fi(round(f["under"] * 2) / 2)}')
    det.dim((hy, 0), (s, 0), (0, -6), gs.fin(s - hy))
    _lab(det, (s - 0.8, VALVE['z']), (101, 52), ['valve'], True, 4.8)
    det.text((88, 30), 'SHOWER', 8, fill='#555')
    return det


def lane_det(m: Model, f):
    """3: the N wall cut at the lines, where it is tightest, looking W."""
    det = gs.Det(6)
    s, n = d.MB_Y - d.T6 / 2, d.MB_Y + d.T6 / 2
    z0, z1 = 78.0, 107.0
    for a, b in ((s, s + SKIN), (n - SKIN, n)):
        det.rect(a, z0, b, z1, fill='#e4e4e4', stroke='#555', sw=0.7)
    det.rect(s + SKIN, z0, s + SKIN + 1.5, 84, **BLK)
    q = next(q for q in gs.erv_ducts(m) if q['id'] == 'EG-2')
    zd, r = q['pts'][-1][2], q['od'] / 2
    det.rect(s, zd - r, n, zd + r, fill='#fbe3dc', stroke='#c0392b', sw=1.0, extra='stroke-dasharray="5 3"')
    for k in 'HRC':
        _circ(det, d.MB_Y, f['zt'][k], d.WATER_OD[k] / 2, fill='#eee', stroke='#888', sw=0.8)
        _circ(det, d.MB_Y, f['zt'][k], d.WATER[k][0] / 2, fill=COL[k], stroke='none')
    pts = [(p[1], p[2]) for p in f['M'] if 70 < p[2] < 108]
    pts = [(RUN_Y, z0)] + pts[:-1] + [(pts[-2][0] + (pts[-1][0] - pts[-2][0]) * 2 / 3, 107.0)]
    det.line(pts, stroke=gs.C_MIX, sw=PEX * det.Q, extra='stroke-linejoin="round" stroke-opacity="0.75"')
    x = n + 1.5
    for p, z, w in (((d.MB_Y + 1.2, f['zt']['H']), 104, ['H, R-6 foam']), ((d.MB_Y + 1.1, f['zt']['R']), 99.5, ['return, R-6 foam']),
                    ((d.MB_Y + 0.8, f['zt']['C']), 95.5, ['C']), ((n - 1.5, zd - 1), 90, ['duct, beyond:', '3/4" beside the', 'nearest line']),
                    ((s + 1.6, 81), 82, ['2x10 blocking'])):
        _lab(det, p, (x, z), w, False, 1.3)
    w = math.floor((d.MB_Y - d.WATER_OD['H'] / 2 - s - SKIN) * 16) / 16
    _lab(det, (LANE_Y, 106.2), (x, 106.2), [f'5/8" line in a {gs.fin(w)} lane'], False, 1.3)
    det.text((s - 0.5, 88), 'SHOWER', 8, anchor='middle', fill='#555', rot=90)
    return det


def hb_det(m: Model, f):
    """2: the half bath's S wall beside the toilet, plywood off, looking S: E at the left."""
    det = gs.Det(16)
    xe = d.HB_E_X - d.T6 / 2                                                # the E wall's finish
    X = lambda x: xe - x
    end = gen_cmu2.leg_face(gf.part_by_id('P-MB-N'), 1, -1)[0][0]           # the corner's finish
    top = f['top'](208, d.MB_Y + d.T6 / 2)
    R = lambda x0, x1, z0, z1, **k: det.rect(X(x1), z0, X(x0), z1, **k)
    x0, x1 = end, xe + 3.0
    wt = top - d.HEAD_PLATE - d.WALL_GAP
    R(x0 - 4, x1, -3, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    R(x0 + SKIN, x1, 0, 1.5, **WOOD)
    R(x0 + SKIN, x1, wt - 3, wt, **WOOD)
    R(x0 + SKIN, x1, top - d.HEAD_PLATE, top, fill='#d9b779', stroke='#8e5a2b', sw=0.7)
    R(*BACK, 1.5, wt - 3, fill='#faf1df', stroke='#8e5a2b', sw=0.6, extra='stroke-dasharray="6 4"')
    for a, b in STUDS[:2]:
        R(a, b, 1.5, wt - 3, **WOOD)
    det.line([(X(end), 0), (X(end), top)], sw=1.4)
    det.line([(0, 0), (0, top)], sw=1.0)
    for a, b in ((STUDS[0][1], STUDS[1][0]), (STUDS[1][1], x1)):
        R(a, b, 30, 39.25, **BLK)
    xv = gs.DWV_V1_X
    R(xv - 1.19, xv + 1.19, 0, 107, fill='#e4efe9', stroke=gs.C_VNT, sw=1.0)
    t = d.TOILET                                                            # in front of it: only its outline
    g, dash = d.TOILET_GAP, dict(stroke='#777', sw=0.8, extra='stroke-dasharray="3 3"')
    det.rect(g, t['tank_z'], g + t['tank_d'], t['h'], **dash)
    det.rect(g + t['tank_d'], 0, g + t['d'], t['rim_z'] + t['seat'], **dash)
    det.line([(X(p[0]), p[2]) for p in f['B'][:7]], stroke=gs.C_CW, sw=2.6, extra='stroke-linejoin="round"')
    p, zs, xm = BIBB['panel'], BIBB['z'], (BIBB['up'] + BIBB['down']) / 2
    R(xm - 1.4, xm + 1.4, zs - 0.9, zs + 0.9, fill='#fff', stroke=gs.C_CW, sw=1.4)
    R(p[0], p[1], p[2], p[3], fill='none', stroke='#000', sw=2.0)
    a, b = d.HB_BAR_S
    det.rect(a, 33.75, b, 35.25, fill='#c8d2dc', stroke='#3d4b5c', sw=1.0, extra='stroke-dasharray="5 3"')
    for q in (a, b):
        _circ(det, q, 34.5, 1.5, stroke='#3d4b5c', sw=1.0)
    xl, xr = -5.0, X(end) + 6
    for q, z, w in (((X(BIBB['up']), 100), 108, ['up into rafter', 'bay 12-13 (4)']),
                    ((X(p[0]), p[3] - 1), 68, ['8 x 8 PANEL,', 'hinged at its', 'E edge; middle', f'{fmt_fi(zs)} AFF']),
                    ((X(xm - 1.4), zs), 52, ['shutoff; drain', 'port on the', 'up leg\'s side']),
                    ((b + 1.5, 34.5), 33, ['later 18" bar']),
                    ((g + t['d'], 9), 14, ['toilet'])):
        _lab(det, q, (xr, z), w, False, 3.2)
    for q, z, w in (((X(219), COLD_Z), 100, ['cold, past', 'V1; steel', 'plate at', 'the stud']), ((X(xv + 0.6), 70), 72, ['vent V1']), ((X(222), 38), 44, ['2x10'])):
        _lab(det, q, (xl, z), w, True, 3.2)
    det.dim((a, 0), (b, 0), (0, -6), gs.fin(b - a))
    det.dim((0, 0), (a, 0), (0, -6), gs.fin(a))
    det.dim((0, -6), (X(end), -6), (0, -6), gs.fin(X(end)))
    det.dim((b - 3, 35.25), (b - 3, p[2]), (0.001, 0), gs.fin(p[2] - 35.25))
    return det


def bibb_det(m: Model, f):
    """4: the bibb's line, N-S, looking E: N at the left."""
    det = gs.Det(24)
    xu, q = BIBB['up'], BIBB
    Y = lambda y: 118.0 - y
    c = lambda y: f['top'](xu, y)
    g, h, fo = d.RAFTER_SEAT, d.ROOF_LAYERS[1][1], d.ROOF_FOAM
    ya, yb = 122.0, 50.0
    band = lambda a, b, **k: det.poly([(Y(ya), c(ya) + a), (Y(yb), c(yb) + a), (Y(yb), c(yb) + b), (Y(ya), c(ya) + b)], **k)
    band(g, g + h, fill='#faf1df', stroke='#8e5a2b', sw=0.6)
    band(g + h - fo, g + h, fill='#f7e9a8', stroke='#b8a030', sw=0.5)
    slab = gen_cmu2.door_slabs(m)[1]['z']
    fin_y = m.pt('NT', 1, -(d.INSUL_T + d.EIFS_T))[1]                       # the notch N wall's finish
    n, s_, st_ = d.MB_Y + d.T6 / 2, d.MB_Y - d.T6 / 2, d.NT_IN
    det.rect(Y(ya), -4, Y(fin_y), 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    det.poly([(Y(fin_y), slab(fin_y)), (Y(yb), slab(yb)), (Y(yb), slab(yb) - 4), (Y(fin_y), slab(fin_y) - 4)], fill='#d9d9d9', stroke='#555', sw=0.6)
    det.poly([(Y(fin_y), slab(fin_y)), (Y(yb), slab(yb)), (Y(yb), c(yb)), (Y(fin_y), c(fin_y))], fill='#f3f0ea', stroke='#555', sw=0.8)
    det.poly([(Y(st_), 0), (Y(fin_y), 0), (Y(fin_y), c(fin_y)), (Y(st_), c(st_))], fill='#cfcfcf', stroke='#000', sw=0.9)
    det.poly([(Y(s_), 0), (Y(st_), 0), (Y(st_), c(st_)), (Y(s_), c(s_))], fill='#faf1df', stroke='#8e5a2b', sw=0.6)
    det.poly([(Y(n), 0), (Y(s_), 0), (Y(s_), c(s_)), (Y(n), c(n))], **WOOD)
    det.line([(Y(p[1]), p[2]) for p in f['B'][4:]], stroke=gs.C_CW, sw=2.6)
    _circ(det, Y(q['y']), q['z'], 1.3, fill='#fff', stroke=gs.C_CW, sw=1.6)
    p = q['panel']
    det.rect(Y(n) - 0.7, p[2], Y(n), p[3], fill='#000')
    _circ(det, Y(n + 2.25), 34.5, 0.75, fill='#c8d2dc', stroke='#3d4b5c', sw=0.8)
    by, bz = f['bibb_y'], f['B'][-1][2]
    _circ(det, Y(by), bz, 1.6, fill='#fff', stroke=gs.C_CW, sw=1.8)
    for a, z, w in (((Y(q['y']), c(q['y']) + LINE_Z), 124, ['high point: the line', 'falls both ways']),
                    ((Y(n) - 0.7, 54), 76, ['8 x 8 panel in the', 'half bath, shutoff', 'behind it (2)']),
                    ((Y(n + 3), 34.5), 30, ['later grab bar'])):
        _lab(det, a, (-7, z), w, True, 4.8)
    for a, z, w in (((Y(80), c(80) + LINE_Z), 124, ['rafter bay 12-13, over', 'the notch\'s E wall']),
                    ((Y(by), c(by) + LINE_Z), 106, ['out through the closure', 'board, then straight', 'down: copper, foam']),
                    ((Y(by) + 1, bz), 50, ['HOSE BIBB, vacuum', 'breaker; lowest point', 'of the line'])):
        _lab(det, a, (Y(yb) + 4, z), w, False, 4.8)
    det.dim((Y(fin_y), slab(fin_y) - 4), (Y(by), slab(fin_y) - 4), (0, -7), gs.fin(fin_y - by))
    det.dim((Y(by), slab(by)), (Y(by), bz), (0.001, 0), fmt_fi(d.HB_ABOVE))
    det.text((Y(76), 60), 'NOTCH', 8, anchor='middle', fill='#555')
    det.text((0, 14), 'HALF BATH', 8, anchor='middle', fill='#555', rot=90)
    return det


def plan(m: Model, f):
    v = gs.plan_base(m, kinds=('shower',), label_at={'SHOWER': (232, 62), 'HALF BATH': (178, 160), 'MASTER BATH': (264, 30), 'BEDROOM': (380, 190)})
    for n in (12, 13, 14, 15):
        a, b = f['raf'][n]
        v.poly([(a, 48), (b, 48), (b, 132), (a, 132)], fill='none', stroke='#8e5a2b', sw=0.8, extra='stroke-dasharray="6 4"')
        v.text(((a + b) / 2, 51), str(n), size=gs.PX8, fill='#8e5a2b', weight='bold', halo=True)
    hx, hy = f['head']
    for k, pts in (('C', f['B']), ('H', f['H']), ('C', f['C']), ('M', f['M']), ('M', f['hand'])):
        v.pline([p[:2] for p in pts], stroke=COL[k], sw=2.4 if k != 'H' else 2.0)
    x, y = f['B'][-1][:2]
    face = d.MB_Y - d.T6 / 2
    for (px, py), col in (((x, y), gs.C_CW), ((hx, hy), gs.C_MIX), ((VALVE['x'], face - 1.5), '#333'), ((HAND['x'], face - 1.5), gs.C_MIX)):
        v.add(f'<circle cx="{v.X(px):.2f}" cy="{v.Y(py):.2f}" r="{1.6 * gs.S:.2f}" fill="#fff" stroke="{col}" stroke-width="1.6"/>')
    p = BIBB['panel']
    v.pline([(p[0], d.MB_Y + d.T6 / 2), (p[1], d.MB_Y + d.T6 / 2)], stroke='#000', sw=3.2)
    gs.callout(v, (VALVE['x'], face - 1.5), (244, 121), 'valve')
    gs.callout(v, (hx + 7, hy - 7), (250, 72), 'head')
    gs.callout(v, (sum(p[:2]) / 2, d.MB_Y + d.T6 / 2), (203, 124), 'panel', anchor='end')
    gs.callout(v, (x, y), (198, 70), 'bibb', anchor='end')
    return v


def write_shower_piping(m: Model, doc, sheet_of):
    """P-103."""
    f, c = layout(m), check(m)
    assert min(c.values()) > 0, {k: round(q, 2) for k, q in c.items() if q <= 0}
    hd = d.SHOWER_HEAD
    sh = new_sheet(doc, gs.fields('P-103', sheet_of, 'SHOWER PIPING', 'Master bath shower, hose bibb/rinse station',
                                  scale='As noted', file='cmu2/gen_shower.py'), notes=[
        ('SHOWER HEAD', [
            f'{hd["name"]} or equal: {hd["about"]}, 1/2" thread, {hd["gpm"]:g} gpm at most, about {math.ceil(hd["lb"])} lb. '
            f'On a stock {DROP["arm"]:g}" ceiling arm. Level, square to the block wall.',
            'Elbow with ears, screwed up into the 2x6; plumb the arm before the gypsum. It carries the head, not a person.']),
        ('FRAMER', [
            'N wall studs as in details 1 and 2: 14-1/2" clear at the valve, 11-3/8" at the shutoff. The N wall runs through to the corner beside '
            'the notch; a 2x4 laid flat for the inside corner.',
            '2x6 between rafters 14 and 15, tight, underside level. The cable to light Lj passes over it.']),
        ('SHOWER LINES', [
            'Past H, R and C on the shower side, bare, 1/2" PEX; one at a time, no joints there. All rough-in before the backer board. '
            'Hand shower: backflow protection.',
            'Top plates: 1" holes, pipe loose: the roof may sag 1/2" (S-502/7).',
            'The router shelf is behind this wall: test the lines before it closes.']),
        ('HOSE BIBB/RINSE STATION', [
            f'COLD ONLY. A standard hose bibb, {fmt_fi(d.HB_ABOVE)} above the slab, with a vacuum breaker '
            '(ASSE 1011) that lets the line drain.',
            '1/2" PEX, 3/8" foam from the top plates on. Outdoors copper (no PEX in sunlight), foam in a UV jacket, clamps '
            'and bibb fixed to the block. Closure board: 1-1/2" hole, sloped out, sealed.'])])
    pen, dr = sh['pen'], sh['draw']
    g = 8 * U
    W, Hh = dr.width, dr.height
    box = lambda a, b, p, q: fitz.Rect(dr.x0 + W * a + g, dr.y0 + Hh * b + g, dr.x0 + W * p, dr.y0 + Hh * q)
    top, low = 0.545, 0.575
    gs.place_det(sh, wall_det(m, f), box(0, 0, 0.43, top), '1  N WALL FROM THE SHOWER, FACE REMOVED', '. E at right. Studs assumed', align='top', halign='left')
    gs.place_det(sh, hb_det(m, f), box(0.44, 0, 0.75, top), '2  HALF BATH S WALL, PLYWOOD OFF', '. E at left', align='top', halign='left')
    gs.place_det(sh, lane_det(m, f), box(0.755, 0, 1, top), '3  N WALL CUT AT THE LINES', '. Looking W', align='top', halign='left')
    gs.place_det(sh, bibb_det(m, f), box(0, low, 0.41, 0.99), '4  THE HOSE BIBB\'S LINE, LOOKING E', '. N at left', align='top', halign='left')
    gs.place_det(sh, head_det(m, f), box(0.40, low, 0.73, 0.99), '5  SECTION AT THE HEAD, LOOKING W', '. N at right', align='top', halign='left')
    v, out = plan(m, f), {}
    r = box(0.752, low, 1, 0.95)
    ratio = 24
    gs.place_crop(sh['page'], gs.crop_svg(v.out, v, 180, 46, 269, 131), fitz.Rect(r.x0, r.y0, r.x1, r.y1), 72 / ratio / gs.S, out=out)
    pr = out['rect']
    pen.text((pr.x0, pr.y1 + 14 * U), '6  PLAN', 10, 'tbb')
    pen.text((pr.x0, pr.y1 + 26 * U), tb.scale_label(ratio, '. Dashes: rafters'), 8)
    rest = tb.notes_block(pen, box(0.755, 0.39, 0.995, 0.57), [
        ('SHUTOFF OF THE HOSE BIBB', [
            f'One 1/2" quarter-turn stop-and-drain valve, {fmt_fi(BIBB["z"])} AFF, tagged, behind an 8" x 8" hinged flush panel in the '
            'half bath, S of the toilet, over the later grab bar (2).',
            f'FREEZE: close it, open the hose bibb (the lowest point), then the drain port over a cup: under {math.ceil(f["cups"])} cup.'])])
    assert not rest and not sh['overflow'], (rest, sh['overflow'])
    gs.choice_links(sh['page'], 'SHOWER_HEAD')
    return sh


if __name__ == '__main__':
    for k_, q_ in check(Model(d)).items():
        print(f'{q_:6.2f}  {k_}')
