"""A-105: every cove box, ledge and soffit on one sheet for the carpenter (plan, sections, sizes),
and A-403: the two stud walls that carry every trade, and the niche in the living room wall.

rows(m) is the only list of the coves' sizes; the other sheets point to A-105."""
import math

import fitz

import design as d
import gen_cmu2
import gen_furnish as gf
import gen_sheets as gs
from cmu2_model import Model, fmt_fi
from titleblock import U, new_sheet, notes_block, table_block

FILE = 'cmu2/gen_coves.py'
PLY, LEDGE_T = gs.COVE_PLY, 0.75
SOFFIT_D = (14.0, 8.0)              # soffits: along P-MB-N; the office supply's way round the half bath
SOFFIT_UNDER = 3.75                 # bedroom soffit: its underside below the duct's centre (6" duct, 1/4", plywood)
HB_SOFFIT_Z = gs.ERV_BATH_Z - 5.0 - PLY            # half bath: under EG-1's grille
CABLE = (0.45, 0.2)                 # 12/2 cable, laid flat: width, height
CABLES = dict(C1=6, C2=10, C3=10, C4=2)              # drawn in the sections: as many as each holds at its fullest (E-101)
DATA = dict(C2=4, C3=1)             # data cables to the eaves in them (gen_data)
DROP = dict(w=7.0, d=8.0, z=gs.ERV_E2[1] - 3.0)    # box round EG-2's way down, in the bedroom's notch
VENT_LEDGE_D = 9.0                  # the ledge's return along P-HB-E, under V1
WOOD, EDGE = '#f6e7c8', '#7a5200'


def bedroom_soffit_z():
    """Underside of the soffit along the bath wall: at P-CLO, at the N end."""
    return gs.ERV_CLO_Z[0] - SOFFIT_UNDER, gs.ERV_BATH_Z - SOFFIT_UNDER


def shapes(m: Model):
    """{tag: ring} in plan inches, each against its wall's finish."""
    out = {}
    front = {r[0]: r for r in gs.cove_runs(m)}
    lv, kit = gf.part_by_id('P-LV-BR'), gf.part_by_id('P-KIT-S')
    wall = {'C1': ('KITCHEN W', front['KITCHEN W'][2], front['KITCHEN W'][3] + 12.0, 12.0),
            'C2': ('KITCHEN S', 0.0, math.dist(*kit.pts), 0.0),
            'C3': ('LIVING LV', 0.0, front['LIVING LV'][3], 0.0),
            'C4': ('LIVING E', gs.living_e_corner_s(m), gs.living_e_face_s(m), 0.0)}
    for tag, (name, a, b, more) in wall.items():
        _n, w, s0, s1, _z = front[name]
        sd, off = gs.STRIP_SIDE.get(name, 'R'), gs.COVE_FRONT[name]
        out[tag] = [gs.strip_pts(m, w, s, q, sd) for s, q in ((a, 0), (b, 0), (s1 + more, off), (s0, off))]
    mb, clo, hb, hall = (gf.part_by_id(k) for k in ('P-MB-N', 'P-CLO', 'P-HB-E', 'P-HALL-E'))
    y1, ys = d.MB_Y + mb.t / 2, d.KIT_Y - kit.t / 2                    # N face of leg 1; half bath face of P-KIT-S
    xw, xe, xb = hall.pts[0][0] + hall.t / 2, d.HB_E_X - hb.t / 2, d.HB_E_X + hb.t / 2
    D, D2 = SOFFIT_D
    out['L1'] = [(xw, ys), (xe, ys), (xe, ys - gs.LEDGE), (xw, ys - gs.LEDGE)]
    out['L2'] = [(xe - VENT_LEDGE_D, y1 + D), (xe, y1 + D), (xe, ys - gs.LEDGE), (xe - VENT_LEDGE_D, ys - gs.LEDGE)]
    u, n = d._L2U, (-gs.MB_NB[0], -gs.MB_NB[1])                        # along leg 2; into the bedroom
    face = lambda q, y: (lambda p: gs.add(p, u, (y - p[1]) / u[1]))(gs.add(d.MB_CORNER, n, mb.t / 2 + q))
    end = lambda q: (lambda p, c: gs.add(p, u, (c[0] - p[0]) * u[0] + (c[1] - p[1]) * u[1] - clo.t / 2))(
        gs.add(d.MB_CORNER, n, mb.t / 2 + q), clo.pts[1])
    out['F1'] = [end(0), end(D), face(D, y1 + D), (xb, y1 + D), (xb, y1), face(0, y1)]
    x0, y0 = d.MB_X - mb.t / 2, d.NT_IN + d.INT_SKIM                   # leg 0's half bath face; the notch wall's
    out['F2'] = [(xe, y1), (xe, y1 + D), (x0 - D2, y1 + D), (x0 - D2, y0 + D2), (xw, y0 + D2), (xw, y0), (x0, y0), (x0, y1)]
    x = gs.ERV_E2[0]
    out['F3'] = [(x - DROP['w'] / 2, y1), (x + DROP['w'] / 2, y1), (x + DROP['w'] / 2, y1 + DROP['d']),
                 (x - DROP['w'] / 2, y1 + DROP['d'])]
    return out


def trim(m: Model):
    """Trim T (d.TRIM_T): [(wall, ring)] in plan, from C1's front over P-WH's plywood (CMU2-38), then round the N walls to C4's front;
    a joint where plywood and block meet, and one on wall N, the window cable's raceway between the two lengths."""
    t, half = d.TRIM_T['t'], gs.SM_RACEWAY[0] / 2 + 1 / 16
    (_x, yn), (xb, _y), (_x2, yb) = (m.pt(w, 0.0, m.t_in) for w in ('N', 'NB', 'B'))
    xe, xj = shapes(m)['C4'][3][0], d.TRIM_T['joint']
    box = lambda x0, y0, x1, y1: [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
    return [('P-WH', box(shapes(m)['C1'][2][0], yn - t, d.WH_E_IN, yn)), ('N', box(d.WH_E_IN, yn - t, xj - half, yn)), ('N', box(xj + half, yn - t, xb + t, yn)),
            ('NB', box(xb, yn, xb + t, yb)), ('B', box(xb + t, yb - t, xe, yb))]


def trim_len(m: Model):
    return sum(max(abs(q[1][0] - q[0][0]), abs(q[2][1] - q[1][1])) for _w, q in trim(m))


def rows(m: Model):
    """[(tag, where, what it holds, size, height AFF, length)]."""
    fr = {r[0]: r for r in gs.cove_runs(m)}
    sh = shapes(m)
    level = f'level, {fmt_fi(d.LEVEL_COVE[0])} to {fmt_fi(d.LEVEL_COVE[1])}'
    top = lambda name: 'top ' + ' to '.join(dict.fromkeys(fmt_fi(z) for z in sorted(fr[name][4](s) for s in fr[name][2:4])))
    L = lambda tag: fmt_fi(round(math.dist(*sh[tag][:2])))
    inch = lambda x: gs.fmt_in(x) if x != int(x) else f'{x:.0f}"'
    hd = lambda *q: ' x '.join(inch(x) for x in q)
    up = lambda tag: [m.tie_top(p) - d.LEVEL_COVE[1] for p in sh[tag][:2]]            # C2, C3: heights at the wall, their two ends
    big = lambda tag: f'{inch(d.KIT_COVE_D)} x ' + ' to '.join(dict.fromkeys(fmt_fi(round(h)) for h in up(tag)))
    lid = f'{fmt_fi(d.LEVEL_COVE[1])} to the ceiling'
    b0, b1 = bedroom_soffit_z()
    return [
        ('C1', 'Kitchen, W wall', 'water, cables; clear space (M-103)', hd(d.WH_COVE_W, d.WH_COVE_H), level, L('C1')),
        ('C2', 'Kitchen, P-KIT-S', 'water (P-101), cables; LS-3 (M-102)', big('C2'), lid, L('C2')),
        ('C3', 'Living, P-LV-BR', 'three line sets (M-102), cables', big('C3'), lid, L('C3')),
        ('C4', 'Living, E wall', 'cables (S-302); line sets, up into C3', hd(gs.C4_COVE['d'], gs.C4_COVE['h']), level, L('C4')),
        ('T', 'P-WH, N, NB, B', 'trim: a flat band on the wall', hd(d.TRIM_T['t'], d.LEVEL_COVE[1] - d.LEVEL_COVE[0]), level, fmt_fi(round(trim_len(m)))),
        ('LG1', 'Half bath, P-KIT-S', 'vent V1 (P-102); J2-J3 cable (E-103)', hd(gs.LEDGE, LEDGE_T), top('HALF BATH'), L('L1')),
        ('LG2', 'Half bath, P-HB-E', 'vent V1, from F2 to LG1', hd(VENT_LEDGE_D, LEDGE_T), 'top as LG1', L('L2')),
        ('F1', 'Bedroom, P-MB-N', '6" exhaust, 4" supply ducts (M-101)', f'{inch(SOFFIT_D[0])} deep',
         f'underside {fmt_fi(round(b0))} to {fmt_fi(round(b1))}', 'as drawn'),
        ('F2', 'Half bath, S side', '4" ducts, grille EG-1 in its underside', f'{inch(SOFFIT_D[0])}, then {inch(SOFFIT_D[1])} deep',
         f'underside {fmt_fi(HB_SOFFIT_Z)}', 'as drawn'),
        ('F3', 'Bedroom, under F1', '4" duct down to EG-2', hd(DROP['w'], DROP['d']), f'underside {fmt_fi(DROP["z"])}', '-')]


# ---- sections, 1:12: the wall at the left, 0 = the top of the box (or the soffit's underside)
def _ring(det, x, z, r, **k):
    det.poly([(x + r * math.cos(math.pi * i / 12), z + r * math.sin(math.pi * i / 12)) for i in range(24)], **k)


def _sec(t, block, depth, h, slope, ceil, soffit=False):
    """The wall, the ceiling (ceil over 0 at the wall's finish, rising by slope; None: too far up, not drawn) and the box."""
    far = ceil is None
    ceil = 5.0 if far else ceil
    det = gs.Det(12, Q=20)
    det.tick = 0.6
    lo = -3.5 if soffit else -h - 6.0
    c = lambda x: ceil + slope * x
    W = depth + 5.0
    det.poly([(-t, lo), (0, lo), (0, c(0)), (-t, c(-t))], fill='#e4e4e4' if block else '#f3e3c3',
             stroke='#555' if block else '#8e5a2b', sw=0.7)
    det.line([(-t - (far and 1.0), c(-t)), (0.0 + 1.0 if far else W, c(W))], sw=0.7 if far else 1.6, extra='stroke-dasharray="4 2"' if far else '')
    box = lambda *q: det.rect(*q, fill=WOOD, stroke=EDGE, sw=0.9)
    if soffit:
        box(0, 0, depth, PLY)
        g = d.WALL_GAP
        det.poly([(depth - PLY, 0), (depth, 0), (depth, c(depth) - g), (depth - PLY, c(depth) - g)], fill=WOOD, stroke=EDGE, sw=0.9)
    elif h <= 1.0:
        box(0, -h, depth, 0)
    else:
        det.rect(0, -h, depth, 0, fill='#fffdf6', stroke='none')
        for q in ((0, -PLY, depth, 0), (0, -h, depth, PLY - h), (depth - PLY, PLY - h, depth, -PLY)):
            box(*q)
    y = 0.0 if soffit else -h
    det.dim((0, y), (depth, y), (0, -2.6), gs.fin(depth))
    if not soffit:
        if h > 1.0:
            det.dim((depth, -h), (depth, 0), (2.4, 0), gs.fin(h))
        if not far:
            det.dim((depth, 0), (depth, c(depth)), (2.4, 0), '')
        if far:
            det.text((depth / 2, -h - 5.4), f'top {fmt_fi(d.LEVEL_COVE[1])} AFF, level', 8, anchor='middle', fill='#0b5d3b', weight='bold')
        else:
            det.text((depth + 3.0, c(depth) - 3.0), fmt_fi(gs.STRIP_DROP), 8, fill='#0b5d3b', weight='bold')
    return det


def _labels(det, x, items):
    for p, z, lines in items:
        det.leader(p, (x, z), lines[0])
        for i, s in enumerate(lines[1:]):
            det.text((x + 0.5, z - 2.35 * (i + 1) - 0.6), s, 8, fill='#333')


def sections(m: Model):
    """[(tag, title, det)]."""
    import gen_hpwh as gh
    T, od = d.T6, d.WATER_OD
    drop = gs.STRIP_DROP
    foam = dict(fill='#e9e4f2', stroke='#777', sw=0.6)
    ls = dict(fill='#cfe7ea', stroke=gs.C_LS, sw=0.8)

    def pipe(det, k, x, z):
        _ring(det, x, z, od[k] / 2, **foam)
        _ring(det, x, z, d.WATER[k][0] / 2, fill=gh.PIPE_C[k], stroke='none')

    def cables(det, tag, x, z, per=6):
        """12/2 cables flat in one or two layers, from x off the wall; z: the lowest layer's underside."""
        w_, h_ = CABLE
        for i in range(CABLES[tag]):
            a_ = x + (i % per) * (w_ + 0.08)
            b_ = z + (i // per) * (h_ + 0.06)
            det.rect(a_, b_, a_ + w_, b_ + h_, fill=gs.C_EL, stroke='none')
        return x + w_, z + h_ / 2
    out = []
    # C1
    r, w = gh.routes(m), gh.water(m)
    y, x0 = d.KIT_REF_S, gh.routes(m)['w_face']
    zt = r['cove_bot'](y) + d.WH_COVE_H
    det = _sec(d.WALL_T, True, d.WH_COVE_W, d.WH_COVE_H, 0.0, None)
    a, e = r['xc'] - r['w'] / 2 - r['ins'] - x0, r['h'] / 2 + r['ins']
    zc = r['zx'](y) - zt
    det.rect(a, zc - e, a + r['w'] + 2 * r['ins'], zc + e, fill='#fff', stroke='#999', sw=0.7, extra='stroke-dasharray="6 3"')
    det.text((a + r['w'] / 2 + r['ins'], zc + 0.4), 'KEEP CLEAR', 8, anchor='middle', weight='bold')
    det.text((a + r['w'] / 2 + r['ins'], zc - 2.0), f'{gs.fin(r["w"] + 2 * r["ins"])} x {gs.fin(2 * e)}', 8, anchor='middle')
    for k, (x, z, _q) in w.items():
        pipe(det, k, x - x0, z(y) - zt)
    q = lambda k: (w[k][0] - x0, w[k][1](y) - zt)
    _labels(det, d.WH_COVE_W + 6.5, [
        (q('H'), 1.6, ['hot 3/4", R-6']), (q('R'), -1.8, ['hot water return 1/2", R-6']), (q('C'), -5.2, ['cold 3/4", 1/2" foam']),
        ((d.WH_COVE_W - 0.2, -10.0), -9.0, ['front and bottom:', 'screws, no glue']),
        (cables(det, 'C1', 0.1, -PLY - CABLE[1] - 0.1), 5.0, ['cables, over the hot line'])])
    _ring(det, 0.55, 0.47, 0.46, fill='#ddd', stroke=gs.C_EL, sw=1.0)
    out.append(('C1', 'C1  KITCHEN, W WALL', det))
    # C2, C3
    D = d.KIT_COVE_D
    c2, c3 = ([m.tie_top(p) - d.LEVEL_COVE[1] for p in shapes(m)[t][:2]] for t in ('C2', 'C3'))

    def data(det, tag, ceil):
        for i in range(DATA[tag]):
            _ring(det, 0.5, ceil - 2.2 - 0.75 * i, 0.27, fill=gs.C_DATA, stroke='none')
        return 0.5, ceil - 2.2

    def tall(det, h, txt):
        det.dim((D, 0), (D, h + det_slope * D), (2.4, 0), '')
        det.text((D + 3.0, h / 2 + 5.4), txt, 8, fill='#0b5d3b', weight='bold')
        det.text((D / 2, -5.4), f'bottom {fmt_fi(d.LEVEL_COVE[1])} AFF, level', 8, anchor='middle', fill='#0b5d3b', weight='bold')
    det_slope = d.ROOF_SLOPE
    det = _sec(T, False, D, 0, det_slope, c2[0], soffit=True)
    at = dict(C=(1.6, 5.4), H=(4.6, 5.4), R=(7.8, 5.4))
    tall(det, c2[0], gs.fin(round((c2[0] + det_slope * D) * 4) / 4))
    for k, p in at.items():
        pipe(det, k, *p)
    _ring(det, 9.6, PLY + 1.4, 1.25, **ls)
    _labels(det, D + 8.0, [(data(det, 'C2', c2[0]), 15.0, ['data']), (at['H'], 7.6, ['hot, return: R-6']), (at['C'], 4.2, ['cold']),
                           (cables(det, 'C2', 0.15, PLY + 0.1), 0.8, ['cables']),
                           ((9.6, PLY + 1.4), -2.8, ['LS-3, E of the', 'half bath wall'])])
    out.append(('C2', 'C2  KITCHEN, P-KIT-S', det))
    det_slope = d.ROOF_SLOPE * math.cos(math.radians(30))
    det = _sec(T, False, D, 0, det_slope, c3[0], soffit=True)
    tall(det, c3[0], f'E end: {fmt_fi(round(c3[1] - c3[0]))} higher')
    for x in (3.4, 6.2, 9.0):
        _ring(det, x, PLY + 1.4, 1.25, **ls)
    _labels(det, D + 8.0, [(data(det, 'C3', c3[0]), 15.0, ['data']), (cables(det, 'C3', 0.15, 6.0), 4.6, ['cables']),
                           ((6.2, PLY + 1.4), 0.4, ['three line sets,', 'each in its', 'insulation'])])
    out.append(('C3', 'C3  LIVING, P-LV-BR', det))
    # C4
    D, h = gs.C4_COVE['d'], gs.C4_COVE['h']
    det = _sec(d.WALL_T, True, D, h, 0.0, None)
    _labels(det, D + 4.5, [(cables(det, 'C4', 0.1, -PLY - CABLE[1] - 0.1), 1.0, ['cables']),
                           ((0.0, 98.0 - d.LEVEL_COVE[1]), -4.0, ['behind it: the conduit', 'holes in the block', '(S-302)'])])
    out.append(('C4', 'C4  LIVING, E WALL', det))
    # L1
    vr = gs.VENT_OD['V1'] / 2
    zl = next(r_[4](r_[2]) for r_ in gs.strip_runs(m) if r_[0] == 'HALF BATH')
    v1 = gs.vent_routes(m)['V1']
    z = [p for p in v1 if abs(p[1] - v1[4][1]) < 0.01][0][2] - zl
    off = d.KIT_Y - T / 2 - v1[4][1]
    det = _sec(T, False, gs.LEDGE, LEDGE_T, -d.ROOF_SLOPE, drop)
    _ring(det, off, z, vr, fill='#fff', stroke=gs.C_VNT, sw=1.2)
    _ring(det, 4.6, 0.25, 0.25, fill=gs.C_DATA, stroke='none')
    _labels(det, gs.LEDGE + 8.0, [((off, z), 7.6, ['vent V1, 2"']), ((4.6, 0.25), 3.2, ['data cable']),
                                  ((5.0, -LEDGE_T / 2), -3.0, [f'{gs.fin(LEDGE_T)} plywood', 'on brackets'])])
    out.append(('LG1', 'LG1  HALF BATH LEDGE', det))
    # F1, F2: 0 = the underside
    D = SOFFIT_D[0]
    p = gs.add(d.MB_CORNER, d._L2U, 60.0)                          # half way along
    z0 = sum(bedroom_soffit_z()) / 2
    ducts = {q['id']: q for q in gs.erv_ducts(m)}
    f1 = shapes(m)['F1']
    pm = ((f1[0][0] + f1[5][0]) / 2, (f1[0][1] + f1[5][1]) / 2)
    det = _sec(T, False, D, 0, d.ROOF_SLOPE / 2, m.tie_top(pm) - z0, soffit=True)
    for x, r_, col in ((gs.ERV_RA_OFF, 3.0, gs.C_RA), (gs.ERV_SA_OFF, 2.0, gs.C_SA)):
        _ring(det, x, SOFFIT_UNDER, r_, fill='#fff', stroke=col, sw=1.2)
    _labels(det, D + 4.0, [((gs.ERV_RA_OFF, SOFFIT_UNDER), 9.0, ['6" exhaust']), ((gs.ERV_SA_OFF, SOFFIT_UNDER), 5.0, ['4" supply']),
                           ((D - 0.25, 2.0), 1.0, ['front up to', f'{gs.fin(d.WALL_GAP)} under', 'the ceiling'])])
    out.append(('F1', 'F1  BEDROOM SOFFIT', det))
    y1 = d.MB_Y + T / 2
    det = _sec(T, False, D, 0, d.ROOF_SLOPE, m.tie_top((gs.ERV_E1_X, y1)) - HB_SOFFIT_Z, soffit=True)
    ze, zv = gs.ERV_BATH_Z - HB_SOFFIT_Z, v1[3][2] - HB_SOFFIT_Z
    ea = gs.ERV_RA_OFF
    det.rect(ea - 2, PLY, ea + 2, ze + 2, fill='#fff', stroke=gs.C_RA, sw=1.2)
    det.rect(ea - 4, -0.5, ea + 4, 0, fill='#fff', stroke=gs.C_RA, sw=1.0)
    _ring(det, gs.ERV_SA_OFF, ze, 2.0, fill='#fff', stroke=gs.C_SA, sw=1.2)
    _ring(det, v1[3][1] - y1, zv, vr, fill='#fff', stroke=gs.C_VNT, sw=1.2)
    _labels(det, D + 4.0, [((v1[3][1] - y1, zv), 11.0, ['vent V1, crossing']), ((gs.ERV_SA_OFF, ze), 6.8, ['4" to the office']),
                           ((ea, 1.6), 2.6, ['EG-1, in the', 'underside'])])
    out.append(('F2', 'F2  HALF BATH SOFFIT', det))
    assert ducts['SA4']['od'] == 4.0
    return out


def cable_room(m: Model):
    """C1: height left over the hot line for the cables, less two layers of them (in.)."""
    import gen_hpwh as gh
    y = d.KIT_REF_S
    top = gh.routes(m)['cove_bot'](y) + d.WH_COVE_H - PLY
    return top - (gh.water(m)['H'][1](y) + d.WATER_OD['H'] / 2) - 2 * CABLE[1]


def checks(m: Model):
    """Each >= 0: a duct or pipe stays inside its box (in.)."""
    b0, b1 = bedroom_soffit_z()
    duct = {q['id']: q for q in gs.erv_ducts(m)}
    x0, y0 = d.MB_X - d.T6 / 2, d.NT_IN + d.INT_SKIM
    sa = duct['SA4']['pts']
    v1 = gs.vent_routes(m)['V1']
    return dict(
        f1_deep=SOFFIT_D[0] - PLY - gs.ERV_SA_OFF - 2.0, f1_low=min(gs.ERV_CLO_Z[0] - 3.0 - b0, gs.ERV_BATH_Z - 3.0 - b1) - PLY,
        f2_w=min(p[0] for p in sa if abs(p[0] - gs.ERV_HB_X) < 0.01) - 2.0 - (x0 - SOFFIT_D[1] + PLY),
        f2_s=(y0 + SOFFIT_D[1] - PLY) - sa[-1][1] - 2.0, f2_low=gs.PHE_SA_Z - 2.0 - HB_SOFFIT_Z - PLY,
        f3=min(DROP['w'] / 2 - PLY - 2.0, DROP['d'] - PLY - gs.ERV_RA_OFF - 2.0, gs.ERV_E2[1] - 2.0 - DROP['z'] - PLY),
        l2=VENT_LEDGE_D - (d.HB_E_X - d.T6 / 2 - v1[4][0]) - gs.VENT_OD['V1'] / 2,
        c2=d.KIT_COVE_D - PLY - sum(d.WATER_OD.values()), c1_cable=cable_room(m),
        c23=min(m.tie_top(p) for t in ('C2', 'C3') for p in shapes(m)[t]) - d.LEVEL_COVE[1] - 12.0)


def write_coves(m: Model, doc, sheet_of):
    """A-105: coves, ledges and soffits."""
    bad = {k: v for k, v in checks(m).items() if v < 0}
    assert not bad, bad
    v = gs.plan_base(m, label_at={'BEDROOM': (372, 128, 30), 'KITCHEN': (128, 262), 'LIVING': (268, 285), 'HALF BATH': (160, 112), 'LAUNDRY': (58, 130, 90)})
    sh_ = shapes(m)
    for tag, q in sh_.items():
        if tag != 'F3':
            v.poly(q, fill=WOOD if tag[0] != 'F' else '#dfe7d2', stroke='none', extra='fill-opacity="0.8"')
    for tag, q in sh_.items():
        v.poly(q, fill='none' if tag != 'F3' else '#c9d6b4', stroke=EDGE if tag[0] != 'F' else '#4f6b2a', sw=1.2)
    for _w, q in trim(m):
        v.poly([gs.add(p, (0, 0)) for p in q], fill='#c98a2b', stroke='#7a5200', sw=1.6)
    gs.wall_names(v)
    mid = lambda q, a=0, b=2: ((q[a][0] + q[b][0]) / 2, (q[a][1] + q[b][1]) / 2)
    for tag, p, q, an in (('C1', (20.0, 262.0), (64, 262), 'start'), ('C2', (150.0, 158.0), (150, 186), 'middle'),
                          ('C3', mid(sh_['C3']), (262, 236), 'end'), ('C4', mid(sh_['C4']), (318, 262), 'end'), ('T', (112.0, 320.2), (112, 296), 'middle'),
                          ('LG1', (160.0, 142.0), (160, 128), 'middle'),
                          ('LG2', mid(sh_['L2']), (196, 131), 'end'), ('F1', mid(sh_['F1'], 0, 3), (322, 112), 'start'),
                          ('F2', (150.0, 99.6), (150, 84), 'middle'), ('F3', mid(sh_['F3']), (262, 142), 'start')):
        gs.callout(v, p, q, tag, '#5b3a00' if tag[0] != 'F' else '#35521a', an, size=gs.PX8 + 3)
    sh = new_sheet(doc, gs.fields('A-105', sheet_of, 'COVES, LEDGES, SOFFITS', 'Plan, sections and sizes',
                                  scale='As noted', file=FILE), notes=[
        ('READING IT', [
            'C: cove box. T: trim. LG: ledge. F: soffit, green. By the contractor. Sizes: depth off the wall x height, outside. White above: A-602. Clear finish: G-002.']),
        ('HOW', [
            f'Boxes and soffits of 1/2" plywood, ledges {gs.fin(LEDGE_T)}. Fasten to the WALLS ONLY, nothing to the ceiling or the '
            'rafters: the roof moves (S-502 detail 7).',
            f'ONE LEVEL LINE round the room, {fmt_fi(d.LEVEL_COVE[1])} AFF: C1, C4 and trim T end there ({fmt_fi(d.LEVEL_COVE[0])} to {fmt_fi(d.LEVEL_COVE[1])}), C2 and C3 start there. '
            'C2 stands on C1\'s S end, C3 on C4\'s: cut openings between them, for the pipes, line sets and cables (M-102, P-101).',
            'C2, C3: the ceiling\'s gypsum first, taped, over them to the wall. '
            f'Fronts of C2, C3 and the soffits end {gs.fin(d.WALL_GAP)} under the ceiling; sealant in that gap. F1 rises with the ceiling; ledges 1\'-0" below it.',
            'Trim T: the coves\' plywood. Joints: at C1, at P-WH\'s E end, on N at the window cable\'s raceway (E-102), its boxes over T.',
            'Close nothing before the rough inspections, the pressure test of the water lines (P-101) and the photos.']),
        ('C1', [
            'Bottom and front SCREWED ON, no glue; the top on its own brackets. '
            f'The last {fmt_fi(d.WH_DUCT["last"])} of front at the refrigerator comes off by itself (tees). '
            'No wire, pipe, block or brace in the clear space. At the conduit holes of K-A and K-B (S-301) hold the cold '
            'line 3/4" off the block, for the cable.'])])
    assert not sh['overflow'], sh['overflow']
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 8 * U
    secs = sections(m)
    tab = rows(m)
    th = gs.table_h(len(tab)) + 14 * U
    y3 = dr.y1 - th - g                                       # the table
    y2 = y3 - 230                                             # the row of sections
    gs.place_plan(sh, v, rect=fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x0 + 780, y2 - 6 * U), valign='top',
                  arrow_at=(dr.x1 - 205, dr.y1 - 22 * U))
    xr = dr.x0 + 800
    # the rects are wider than the drawings: a label's box allows more room than its text takes
    for i, (_tag, title, det) in enumerate(secs[:3]):
        y = dr.y0 + g + 221 * i
        gs.place_det(sh, det, fitz.Rect(xr, y, xr + 430, y + 216), title, align='top', halign='left')
    for i, (_tag, title, det) in enumerate(secs[3:]):
        x = dr.x0 + g + 285 * i
        gs.place_det(sh, det, fitz.Rect(x, y2, x + 330, y3 - 4 * U), title, align='top', halign='left')
    w, h = table_block(pen, dr.x0 + g, y3, 'SIZES', ('TAG', 'WHERE', 'HOLDS', 'SIZE', 'HEIGHT AFF', 'LENGTH'), tab)
    assert dr.x0 + g + w < dr.x1 - 225, (w,)
    rest = notes_block(pen, fitz.Rect(dr.x1 - 296, y3 - 40 * U, dr.x1 - 6 * U, dr.y1 - 64 * U), [
        ('CABLES IN C1 TO C4', [
            'To the kitchen, the water heater and the living room\'s E wall (E-101); to the pump buttons (E-103). In the corner drawn, '
            'strapped to the wall, flat, one or two layers, no bundles: groups of 4 cables at most, 1" apart (NEC 310.15(C)(1)).',
            'On top of C1, against the wall: the range\'s conduit, the high windows\' cable (E-102). In C2 and C3, high, against the wall: '
            'data cables to the eaves (E-103), 2" from the others.'])])
    assert not rest, rest
    return sh


def write_stud_bays(m: Model, doc, sheet_of):
    """A-403: P-HALL-E and P-HB-E with everything in them, and the niche in the living room wall."""
    sh = new_sheet(doc, gs.fields('A-403', sheet_of, 'WALLS WITH EVERY TRADE', 'Stud bays; the wall niche',
                                  scale='As noted', file=FILE), notes=[
        ('WHAT THIS IS FOR', [
            'Two inside walls carry water, drains, vents, ducts, line sets, wires and data at once, and one bearing wall holds the wall niche. '
            'Agree the order of work here before drilling.',
            'P-HALL-E: between the laundry and the half bath. P-HB-E: between the half bath and the bedroom. '
            'Where they are: A-104, A-105.']),
        ('RULES', [
            'Studs 2x6. Holes at most 60% of the stud, 5/8" from its edges; steel plates where a pipe or wire is '
            'within 1-1/4" of a face (FBC-R R602.6, P2603.2.1).' ,
            'Boxes and stubs allow for the owner\'s 1/2" plywood (G-002). It goes on after the rough inspections and the photos.']),
        ('BLOCKING IN THESE WALLS', [
            f'Half bath sink: 2x8, both sides of the plumbing bay (P-HALL-E, 10). Rim {fmt_fi(d.HB_SINK["rim"])} AFF.',
            'Grab bars, half bath: 2x10 centred 34" AFF on P-HB-E and P-KIT-S (A-401). In the niche\'s bay it is '
            'at the back of the lined space.']),
        ('WALL NICHE', ['P-KIT-S, living room face, between the half bath door and the bedroom corner. Bearing wall: no stud is cut. '
                  'Plywood lining by the contractor, the wall\'s plywood by the owner.'])])
    assert not sh['overflow'], sh['overflow']
    dr, g = sh['draw'], 6 * U
    h = 262 * U
    a = gs.place_det(sh, gs.phe_elev(m), fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x0 + 1000, dr.y0 + g + h),
                     'P-HALL-E STUD BAYS (laundry / half bath wall)', '. From the half bath; laundry / office face boxes dashed',
                     align='top', halign='left')
    b = gs.place_det(sh, gs.hbe_elev(m), fitz.Rect(dr.x0 + 508, dr.y0 + g, dr.x0 + 1500, dr.y0 + g + 420),
                     'P-HB-E STUD BAYS (half bath / bedroom wall)', '. From the bedroom; half bath face boxes dashed',
                     align='top', halign='left', title_x=dr.x0 + 580)
    y = max(a.y1, b.y1) + 56 * U
    gs.place_det(sh, gs.cove_det(m), fitz.Rect(dr.x0 + g, y, dr.x1 - g, dr.y1 - g),
                 'LIVING: WALL NICHE IN THE HALF BATH WALL (P-KIT-S)', '', align='top')
    return sh
