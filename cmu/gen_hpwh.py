"""M-103 heat pump water heater ducts (branch HPWH): the GE GeoSpring 50 in the
alcove, its intake duct high along the N wall and its exhaust in a cove along
the W wall, down to a slot behind the refrigerator.

routes(m) is the only definition of the ducts: M-103, the strip on the cove
(E-102) and the Blender model (blend_model.hpwh_ducts) use it.  Sizes are in
design.WH_DUCT, the heater in design.WH."""
import math

import fitz

import design as d
import gen_cmu
import gen_furnish as gf
import gen_sheets as gs
from cmu_model import Model, fmt_fi
from titleblock import BLACK, U, body_svg, new_sheet, notes_block, scale_bar, table_block

C_IN, C_EX = '#1f6fd1', '#8e5a2b'
WH_LINK = gf.WH_LINK
KIT_LINK = 'open the duct kit page'


PIPE_C = {'H': gs.C_HW, 'R': gs.C_RC, 'C': gs.C_CW}


def routes(m: Model):
    """Plan inches and heights of both ducts."""
    q, wh = d.WH_DUCT, next(f for f in d.FIXTURES if f['kind'] == 'wh')
    cx, cy = wh['at'][1:]
    ceil = lambda y: m.tie_top((cx, y))                   # panel underside
    r = q['dia'] / 2
    n_face = d.N_IN - d.INT_SKIM                          # N wall finish (y)
    w_face = d.W_IN + d.INT_SKIM                          # W wall finish (x)
    # intake: up off the hood, S over P-WH's header, E just over the high windows
    zi = max(o.head for o in m.openings if o.run == 'N' and o.high) + 1.0 + r
    yi = n_face - 0.25 - r
    intake = [(cx, cy - 1.5, q['hood_top']), (cx, cy - 1.5, zi), (cx, yi, zi), (q['intake_x'], yi, zi)]
    # exhaust: shallow boot behind the heater, flat riser, W, then S in the cove
    w, h = q['flat']                                      # inside sizes
    ins = q['insul']
    xc = w_face + ins + w / 2
    zx = lambda y: ceil(y) - gs.STRIP_DROP - 0.5 - ins - h / 2     # duct centre
    back = cy + wh['d'] / 2
    rw, rd = q['riser']
    yr = back + 0.5 + ins + rd / 2
    ys = d.KIT_REF_S - q['slot'][0] / 2                   # drop + slot, centred on the refrigerator
    yn = ys + q['slot'][0]
    bot = lambda y: ceil(y) - gs.STRIP_DROP - d.WH_COVE_H
    return dict(cx=cx, cy=cy, ceil=ceil, intake=intake, ri=r, zi=zi, yi=yi,
                xc=xc, zx=zx, w=w, h=h, ins=ins, back=back, yr=yr, rw=rw, rd=rd,
                w_face=w_face, n_face=n_face, back_wall=d.WH_N - d.WALL_T,
                ys=ys, yn=yn, slot_z=q['slot_z'], slot=q['slot'], cove_bot=bot,
                cove_y=(d.KIT_Y + d.T6 / 2, gf.part_by_id('P-WH').pts[0][1] - d.T6 / 2))


def water(m: Model):
    """The H, R, C lines in the cove: {kind: (x, z(y), outside radius)}."""
    r, D = routes(m), d.WATER_OD
    x = r['w_face'] + r['w'] + 2 * r['ins'] + 0.25 + max(D.values()) / 2
    g = (d.WH_COVE_H - 1.0 - sum(D.values())) / (len(D) + 1)             # even gaps between the 1/2" lids
    out, down = {}, 0.5
    for k in 'HRC':
        down += g + D[k] / 2
        out[k] = (x, lambda y, q=down: r['ceil'](y) - gs.STRIP_DROP - q, D[k] / 2)
        down += D[k] / 2
    return out


def budget(m: Model):
    """Equivalent feet of 10" rigid duct: [(what, ft)], total.  A fitting's loss
    coefficient K is worth K D / f feet (f 0.0245, galvanized, about 30,000 Re),
    scaled by (10" area / its area) squared.  The K values are textbook-type
    allowances, not maker's data."""
    r, q = routes(m), d.WH_DUCT
    D, f = q['dia'] / 12, 0.0245
    A = math.pi * q['dia'] ** 2 / 4
    eq = lambda K, a=A: K * D / f * (A / a) ** 2
    L = lambda pts: sum(math.dist(a, b) for a, b in zip(pts, pts[1:])) / 12
    y1 = (r['ys'] + r['yn']) / 2
    ex = [(r['cx'], r['yr'], q['outlet_z']), (r['cx'], r['yr'], r['zx'](r['yr'])),
          (r['xc'], r['yr'], r['zx'](r['yr'])), (r['xc'], y1, r['zx'](y1)),
          (r['xc'], y1, r['slot_z'])]
    g = q['grille']
    rows = [('Intake grille 14 x 14, screened', eq(1.5, 0.7 * g * g)),
            (f'Intake duct, {fmt_fi(L(r["intake"]) * 12)}', L(r['intake'])),
            ('Intake elbows, 2 long-radius', 2 * eq(0.24)),
            ('Exhaust boot behind the heater', eq(0.9)),
            (f'Exhaust duct and drop, {fmt_fi(L(ex) * 12)}', L(ex)),
            ('Exhaust elbows, 2 with turning vanes', 2 * eq(0.33)),
            ('Drop and slot, 33 x 2', eq(1.15, r['slot'][0] * r['slot'][1]))]
    return rows, sum(v for _, v in rows)


def checks(m: Model):
    """Clearances (in.): each must be >= 0."""
    r = routes(m)
    rv = next(o for o in m.openings if o.id == 'RANGE-VENT')
    y0 = m.pt('W', m.op_s['RANGE-VENT'][0])[1]
    ref = d.FRIDGE
    W = water(m)
    # the cove's top front corner under the intake's leg over the P-WH header
    dx = r['cx'] - (r['w_face'] + d.WH_COVE_W)
    top = r['ceil'](r['cove_y'][1]) - gs.STRIP_DROP
    return dict(
        intake_cove=r['zi'] - math.sqrt(max(r['ri'] ** 2 - dx ** 2, 0)) - top,
        water_front=r['w_face'] + d.WH_COVE_W - 0.5 - max(x + q for x, _z, q in W.values()),
        water_gap=min(W[a][1](0) - W[a][2] - W[b][1](0) - W[b][2] for a, b in ('HR', 'RC')),
        intake_ceiling=r['ceil'](r['yi'] - r['ri']) - (r['zi'] + r['ri']),
        intake_exhaust=(r['cx'] - r['ri']) - (r['xc'] + r['w'] / 2 + r['ins']),
        cove_vent=r['cove_bot'](y0) - (m.pen_z(rv) + 3.0),
        boot_wall=r['back_wall'] - (r['yr'] + r['rd'] / 2 + r['ins']),
        slot_ref=r['slot_z'] - ref['h'],
        side=min(r['cx'] - 12 - d.W_IN, d.WH_E_IN - r['cx'] - 12) - 7.0,
        rear=r['back_wall'] - r['back'] - 7.0,
        budget=d.WH_DUCT['max_ft'] - budget(m)[1])


def _west(m, r):
    """W wall from the kitchen: N at right (y to the right), heights from FF."""
    det = gs.Det(24)
    T = lambda y: r['ceil'](y)
    y0, y1 = r['cove_y'][0], d.WH_N - d.WALL_T
    pw0, pw1 = r['cove_y'][1], r['cove_y'][1] + d.T6 - d.PLY_T          # no skin on the heater side
    det.rect(y0 - 7, -3, y1 + 7.6, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    det.rect(y1, 0, y1 + 7.6, T(y1), fill='#e4e4e4', stroke='#555', sw=0.6)
    det.rect(y0 - d.T6, 0, y0, T(y0), fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    det.line([(y0 - 7, T(y0 - 7)), (y1 + 7.6, T(y1 + 7.6))], sw=1.4)
    det.text((224, T(224) + 3), 'roof panel underside, 2:12', 8, rot=math.degrees(math.atan(1 / 6)), fill='#555')
    # things on / in front of the wall
    lo, hi = m.op_s['W3-K']
    o = next(x for x in m.openings if x.id == 'W3-K')
    det.rect(lo, o.sill, hi, o.head, fill='#eaf3fd', stroke='#555', sw=0.7)
    det.text(((lo + hi) / 2, o.sill + 12), 'W3-K', 8, anchor='middle', fill='#555')
    F, R = d.FRIDGE, d.RANGE
    box = lambda c, w, h, t: (det.rect(c - w / 2, 0, c + w / 2, h, fill='#fff', stroke='#555', sw=0.9),
                              det.text((c, h / 2), t, 8, anchor='middle', fill='#555'))
    box(d.KIT_REF_S, F['w'], F['h'], 'REF')
    box(d.KIT_RANGE_S, R['w'], R['h'], 'RANGE')
    box(d.KIT_SST_S, d.SST['w'], d.SST['h'], 'TABLE')
    rv = next(x for x in m.openings if x.id == 'RANGE-VENT')
    vy, vz = sum(m.op_s['RANGE-VENT']) / 2, m.pen_z(rv)
    circ = lambda x, z, q, **k: det.poly([(x + q * math.cos(math.pi * i / 16), z + q * math.sin(math.pi * i / 16))
                                          for i in range(32)], **k)
    circ(vy, vz, 3, fill='#fff', stroke='#555', sw=0.9)
    # P-WH, cut
    det.rect(pw0, d.WH_PANEL_H, pw1, T(pw0), fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    det.rect(pw0, 0, pw1, d.WH_PANEL_H, stroke='#8e5a2b', sw=0.6, extra='stroke-dasharray="5 3"')
    # cove (kitchen) with the duct dashed in it
    c0, c1 = r['cove_y']
    top = lambda y: T(y) - gs.STRIP_DROP
    det.poly([(c0, r['cove_bot'](c0)), (c1, r['cove_bot'](c1)), (c1, top(c1)), (c0, top(c0))],
             fill='#f6e7c8', stroke='#7a5200', sw=1.0)
    yb = r['yr'] + r['rd'] / 2 + r['ins']
    e = r['h'] / 2
    det.poly([(r['ys'], r['zx'](r['ys']) - e), (yb, r['zx'](yb) - e), (yb, r['zx'](yb) + e), (r['ys'], r['zx'](r['ys']) + e)],
             stroke=C_EX, sw=1.2, extra='stroke-dasharray="6 3"')
    # drop + slot
    det.poly([(r['ys'], r['slot_z']), (r['yn'], r['slot_z']), (r['yn'], r['cove_bot'](r['yn'])),
              (r['ys'], r['cove_bot'](r['ys']))], fill='#ecd9c0', stroke=C_EX, sw=1.2)
    det.rect(r['yn'], 36, r['yn'] + d.WATER_CHASE, r['cove_bot'](r['yn']), fill='#fff', stroke='#7a5200', sw=0.9)
    for y, c in ((r['yn'] + 2.0, gs.C_CW), (r['yn'] + 5.0, gs.C_HW)):              # kitchen H + C
        det.line([(y, 36), (y, r['cove_bot'](y))], stroke=c, sw=1.4)
    for i in (1, 2, 3):
        x = r['ys'] + r['slot'][0] * i / 4
        det.line([(x, r['slot_z'] - 1), (x, r['slot_z'] - 9), (x - 1.4, r['slot_z'] - 6.5)], stroke=C_EX, sw=1.2)
        det.line([(x, r['slot_z'] - 9), (x + 1.4, r['slot_z'] - 6.5)], stroke=C_EX, sw=1.2)
    for z, s in ((92, 'exhaust drop to'), (86.5, 'a 33 x 2 slot')):
        det.text(((r['ys'] + r['yn']) / 2, z), s, 8, anchor='middle', fill='#333')
    # heater, boot, riser
    W, q = d.WH, d.WH_DUCT
    f0 = r['cy'] - W['d'] / 2
    det.rect(f0, 0, r['back'], W['h'], fill='#fff', stroke='#000', sw=1.0)
    det.line([(f0, W['shroud_z']), (r['back'], W['shroud_z'])], sw=0.7)
    det.text((r['cy'], 30), 'GE 50', 8, anchor='middle', weight='bold')
    det.poly([(f0, W['h']), (r['back'] - 5, W['h']), (r['back'] - 7, q['hood_top']), (f0 + 5, q['hood_top'])],
             fill='#eef4fc', stroke=C_IN, sw=0.9)
    det.rect(r['back'], q['outlet_z'] - 5, r['yr'] + r['rd'] / 2, q['outlet_z'] + 5, fill='#ecd9c0', stroke=C_EX, sw=1.0)
    det.rect(r['yr'] - r['rd'] / 2, q['outlet_z'] + 5, r['yr'] + r['rd'] / 2, r['zx'](r['yr']) - e, fill='#ecd9c0', stroke=C_EX, sw=1.0)
    # intake: riser and the S leg, then its end going E (circle)
    a, b, c, _ = r['intake']
    ri = r['ri']
    det.rect(a[1] - ri, a[2], a[1] + ri, b[2] - ri, fill='#dbe8fb', stroke=C_IN, sw=1.0)
    det.rect(c[1], c[2] - ri, a[1] + ri, c[2] + ri, fill='#dbe8fb', stroke=C_IN, sw=1.0)
    circ(c[1], c[2], ri, fill='#dbe8fb', stroke=C_IN, sw=1.2)
    det.line([(a[1] - ri, a[2] + 4), (a[1] + ri, a[2] + 4)], stroke=C_IN, sw=0.7)
    det.line([(a[1] - ri, a[2] + 28), (a[1] + ri, a[2] + 28)], stroke=C_IN, sw=0.7)
    det.dim((r['yn'], 0), (r['yn'], r['slot_z']), (12, 0), fmt_fi(r['slot_z']))
    ym = 219.0
    det.dim((ym, 0), (ym, r['cove_bot'](ym)), (-6, 0), fmt_fi(r['cove_bot'](ym)))
    for p, t, lines, an in (
            ((r['yn'] + 5, 40), (230, 36), ['kitchen H + C', 'in a chase'], 'start'),
            ((vy - 3, vz), (vy - 10, vz - 15), ['range vent sleeve'], 'end'),
            ((a[1] - ri, a[2] + 16), (a[1] - 27, a[2] + 24), ['24" removable', 'section: filters'], 'end')):
        det.leader(p, t, lines[0], anchor=an)
        for i, s in enumerate(lines[1:]):
            det.text((t[0] + (0.8 if an == 'start' else -0.8), t[1] - 5.0 * (i + 1) - 1.0), s, 8, anchor=an, fill='#333')
    det.text((250, r['zx'](250) - 1.4), 'exhaust 12 x 8 in the cove, falls 2:12', 8, anchor='middle', fill=C_EX,
             weight='bold', rot=math.degrees(math.atan(1 / 6)))
    return det


def _north(m, r):
    """N wall from the kitchen / living: W at left (plan x), heights from FF."""
    det = gs.Det(36)
    y = r['n_face']
    top = r['ceil'](y)
    x0, x1 = d.W_IN, 214.0
    det.rect(x0 - 7.6, -3, x1, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    det.rect(x0 - 7.6, 0, x0, top, fill='#e4e4e4', stroke='#555', sw=0.6)
    det.line([(x0 - 7.6, top), (x1, top)], sw=1.4)
    det.rect(x0, 0, d.WH_E_IN, top, fill='#f9f2e2', stroke='#8e5a2b', sw=0.6)
    a, b = gs.wh_panel_facts()['open']
    det.rect(a, 0, b, d.WH_PANEL_H, stroke='#a05a00', sw=1.0, extra='stroke-dasharray="6 4"')
    det.text(((a + b) / 2, 44), 'P-WH panel', 8, anchor='middle', fill='#a05a00')
    xe = 200.0 + d.WALL_T
    det.line([(xe, 0), (xe, top)], sw=1.0)                 # NB: the wall turns N here
    for o in m.openings:
        if o.run != 'N' or o.kind == 'penetration':
            continue
        lo, hi = (m.pt('N', s)[0] for s in m.op_s[o.id])
        z0 = o.head - 24 if o.high else o.sill or 0
        det.rect(lo, z0, hi, o.head, fill='#eaf3fd', stroke='#555', sw=0.7)
        det.text(((lo + hi) / 2, (z0 + o.head) / 2 - 1), o.id, 8, anchor='middle', fill='#555')
    # cove end, exhaust in it
    c1 = r['cove_y'][1]
    z1 = r['ceil'](c1) - gs.STRIP_DROP
    det.rect(r['w_face'], z1 - d.WH_COVE_H, r['w_face'] + d.WH_COVE_W, z1, fill='#f6e7c8', stroke='#7a5200', sw=0.9)
    det.rect(r['xc'] - r['w'] / 2, r['zx'](c1) - r['h'] / 2, r['xc'] + r['w'] / 2, r['zx'](c1) + r['h'] / 2,
             fill='#ecd9c0', stroke=C_EX, sw=0.9)
    for k, (x, z, q) in water(m).items():
        det.poly([(x + q * math.cos(math.pi * i / 8), z(c1) + q * math.sin(math.pi * i / 8)) for i in range(16)],
                 fill=PIPE_C[k], stroke='none')
    ri, zi, xi = r['ri'], r['zi'], d.WH_DUCT['intake_x']
    det.rect(r['cx'] - ri, zi - ri, xi, zi + ri, fill='#dbe8fb', stroke=C_IN, sw=1.2)
    det.rect(xi, zi - 5.5, xi + 1.5, zi + 5.5, fill='#fff', stroke=C_IN, sw=1.2)
    det.text((112, zi - 1.6), 'intake 10" round', 8, anchor='middle', fill=C_IN, weight='bold')
    det.dim((140, 0), (140, zi - ri), (0.01, 0), fmt_fi(zi - ri))
    det.leader((xi + 1, zi - 4), (190, 104), 'intake opening', anchor='end')
    det.text((188.8, 94.5), 'at NB, faces E', 8, anchor='end', fill='#333')
    det.leader((r['xc'], r['zx'](c1) - 3), (58, 104), 'exhaust, W wall cove')
    return det


def _section(m, r):
    """Cut across the W wall at the refrigerator, looking N: 1:12."""
    det = gs.Det(12)
    yc = d.KIT_REF_S
    T = r['ceil'](yc)
    x0 = r['w_face']
    z0 = 54.0
    det.rect(0, z0, x0, T, fill='#e4e4e4', stroke='#555', sw=0.6)
    det.line([(0, T), (47, T)], sw=1.4)
    zt = T - gs.STRIP_DROP
    zb = r['cove_bot'](yc)
    det.rect(x0, zb, x0 + d.WH_COVE_W, zt, fill='#f6e7c8', stroke='#7a5200', sw=1.0)
    xa, xb = r['xc'] - r['w'] / 2, r['xc'] + r['w'] / 2
    zc = r['zx'](yc)
    s, zs, ins = r['slot'][1], r['slot_z'], r['ins']
    det.poly([(x0, zs), (x0 + s + ins, zs), (xb + ins, zb), (xb + ins, zc + r['h'] / 2 + ins), (x0, zc + r['h'] / 2 + ins)],
             fill='#f3ead9', stroke='#999', sw=0.6)
    det.poly([(x0, zs), (x0 + s, zs), (xb, zb), (xb, zc + r['h'] / 2), (xa, zc + r['h'] / 2), (xa, zb)],
             fill='#ecd9c0', stroke=C_EX, sw=1.2)
    gap = d.FRIDGE['gap']
    det.poly([(x0 + gap, z0), (x0 + gap, d.FRIDGE['case_h']), (x0 + gap + d.FRIDGE['case_d'], d.FRIDGE['case_h']),
              (x0 + gap + d.FRIDGE['case_d'], z0)], fill='#fff', stroke='#555', sw=0.9)
    det.text((x0 + 18, 60), 'REFRIGERATOR', 8, anchor='middle', fill='#555')
    det.line([(x0 + 1, zs - 1), (x0 + 1, zs - 11)], stroke=C_EX, sw=1.6)
    det.line([(x0 + 0.2, zs - 9), (x0 + 1, zs - 11), (x0 + 1.8, zs - 9)], stroke=C_EX, sw=1.6)
    xs = x0 + d.WH_COVE_W - 1.5
    det.rect(xs - 0.9, zt, xs + 0.9, zt + 0.7, fill='#e0a000', stroke='#7a5200', sw=0.6)
    W = water(m)
    ring = lambda x, z, q, **kw: det.poly([(x + q * math.cos(math.pi * i / 12), z + q * math.sin(math.pi * i / 12))
                                           for i in range(24)], **kw)
    for k, (x, z, q) in W.items():                         # foam, pipe
        ring(x, z(yc), q, fill='#e9e4f2', stroke='#777', sw=0.6)
        ring(x, z(yc), d.WATER[k][0] / 2, fill=PIPE_C[k], stroke='none')
    tx = 30.0
    for p, z, lines in (((xs, zt + 0.6), zt + 7.0, ['LED strip a, up']),
                        ((W['H'][0], W['H'][1](yc)), zt + 2.0, ['hot 3/4", R-6']),
                        ((W['R'][0], W['R'][1](yc)), zt - 2.2, ['recirc 1/2", R-6']),
                        ((W['C'][0], W['C'][1](yc)), zt - 6.4, ['cold 3/4", 1/2" foam']),
                        ((xb - 1, zc - 3), zt - 10.6, ['exhaust 12 x 8 inside,', '1" wrap, vapor jacket']),
                        ((x0 + 6, 86), 86, ['tapered drop, 1" wrap']),
                        ((x0 + s, zs + 0.4), 76.5, [f'slot 33 x 2, {fmt_fi(zs)} AFF'])):
        det.leader(p, (tx, z), lines[0])
        for i, t in enumerate(lines[1:]):
            det.text((tx + 0.5, z - 2.5 * (i + 1) - 0.6), t, 8, fill='#333')
    return det


def write_hpwh(m: Model, doc, sheet_of):
    r, q, W = routes(m), d.WH_DUCT, d.WH
    bad = {k: v for k, v in checks(m).items() if v < 0}
    assert not bad, bad
    rows, tot = budget(m)
    sh = new_sheet(doc, gs.fields('M-103', sheet_of, 'MECHANICAL: WATER HEATER DUCTS',
                                  'Heat pump water heater, intake and exhaust', scale='As noted',
                                  file='cmu/gen_hpwh.py'), notes=[
        ('HEATER', [
            f'{W["name"]}: {W["w"]:g}" dia. x {fmt_fi(W["h"])}, 240 V, 30 A. {WH_LINK}.',
            'GE lists this model as no longer made: confirm stock, or re-check this sheet for its replacement.',
            f'Duct kit PH10VK (10"): {KIT_LINK}. Single-room use only: both ends are in the open kitchen / living room.',
            f'Sides {gs.fin(checks(m)["side"] + 7)} or more and {gs.fin(checks(m)["rear"] + 7)} behind (GE: 7"). The boot '
            'takes up the space behind: make it removable. ASK GE to accept it.']),
        ('INTAKE (blue)', [
            '10" round rigid, bare. Up off the kit\'s hood, S over the P-WH header, E along the N wall 1" over the '
            'high windows, open end at NB, 14 x 14 screened grille set low and S to clear the wall and ceiling. '
            '24" removable section over the '
            'hood for filter cleaning.']),
        ('EXHAUST (brown)', [
            'Rear outlet to a shallow fabricated boot (a round 10" elbow does not fit), 18 x 5 riser, then 12 x 8 (equal '
            'to 10" round) in a cove on the W wall, falling 2:12 with the roof. 1" wrap, sealed vapor jacket: '
            'the air is cold. Strip a moves to the cove\'s front edge (E-102).',
            'Drop to a 33 x 2 open slot, two straight vanes, blowing down the 2" gap behind the refrigerator. '
            'Slot removable for cleaning.']),
        ('WATER LINES', [
            f'Inside the cove, stacked on the room side of the duct (P-101). Hot and recirc R-6: 1" foam, '
            f'{gs.fin(d.WATER_OD["H"])} and {gs.fin(d.WATER_OD["R"])} outside; cold 1/2" foam.',
            'No fittings in the cove but the kitchen tees; make its front removable there. Kitchen H + C come '
            'down in a chase beside the exhaust drop.']),
        ('DUCT LIMIT', [
            f'GE: at most {q["max_ft"]:g} ft of equivalent 10" rigid duct, both ducts together (8": 68 ft). '
            f'Estimate {tot:.0f} ft. GE publishes no airflow or fitting losses: HVAC contractor to verify.']),
        ('OPEN', [
            'Heights of the hood and the rear outlet are scaled from GE\'s drawings. Drains: P-102.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 8 * U
    # row 1: plan crop (1:36), W wall (1:24)
    v = gs.plan_base(m, label_at={'KITCHEN': (128, 205)})
    ex = [(r['cx'], r['yr']), (r['xc'], r['yr']), (r['xc'], r['ys'])]
    gs.duct(v, ex, r['w'], C_EX)
    v.poly([(r['w_face'], r['ys']), (r['w_face'] + 2, r['ys']), (r['w_face'] + 2, r['yn']), (r['w_face'], r['yn'])],
           fill=C_EX, stroke=C_EX, sw=1.0)
    ip = [p[:2] for p in r['intake'][1:]]
    gs.duct(v, ip, q['dia'], C_IN)
    e = ip[-1]
    v.pline([(e[0], e[1] - 7), (e[0], e[1] + 5)], stroke=C_IN, sw=2.4)
    v.poly([(r['w_face'], r['cove_y'][0]), (r['w_face'] + d.WH_COVE_W, r['cove_y'][0]),
            (r['w_face'] + d.WH_COVE_W, r['cove_y'][1]), (r['w_face'], r['cove_y'][1])], fill='none',
           stroke='#7a5200', sw=1.0, extra='stroke-dasharray="5 3"')
    for p, t, s, col in (((120, ip[-1][1]), (112, 292), 'INTAKE 10", over the\nhigh windows', C_IN),
                         ((e[0], e[1] - 5), (150, 262), 'opening at NB', C_IN),
                         ((r['xc'], 262), (64, 262), 'EXHAUST 12 x 8\nin the W wall cove', C_EX),
                         ((r['w_face'] + 1.5, r['ys'] + 4), (64, 196), 'SLOT, down behind\nthe refrigerator', C_EX)):
        gs.callout(v, p, t, s, col)
    k = gs.PLAN_K / gs.S
    x_split = dr.x0 + 6.1 * 72
    h1 = 7.35 * 72
    out = {}
    gs.place_crop(page, gs.crop_svg(v.out, v, -6, 146, 206, 380), fitz.Rect(dr.x0 + g, dr.y0 + g, x_split, dr.y0 + h1),
                  k, out=out)
    pr = out['rect']
    pen.text((pr.x0, pr.y1 + 14 * U), 'PLAN', 10, 'tbb')
    pen.text((pr.x0, pr.y1 + 26 * U), '1:36 on ANSI C. Plan N is up.', 8)
    gs.place_det(sh, _west(m, r), fitz.Rect(x_split + g, dr.y0 + g, dr.x1 - g, dr.y0 + h1 + 30 * U),
                 'W WALL, FROM THE KITCHEN', '1:24 on ANSI C. N at right; the alcove is cut open.', align='top')
    y2 = dr.y0 + h1 + 36 * U
    pr = gs.place_det(sh, _north(m, r), fitz.Rect(dr.x0 + g, y2, dr.x0 + 6.4 * 72, dr.y1 - g),
                      'N WALL, FROM THE KITCHEN', '1:36 on ANSI C. The roof is cut at the wall.', align='top')
    left = notes_block(pen, fitz.Rect(pr.x0, pr.y1 + 40 * U, dr.x0 + 6.05 * 72, dr.y1 - 4 * U), [('SOUND', [
        'The long ducts stir the air of the kitchen / living room and keep the fan noise in the alcove.',
        'Panel: two layers, gaskets all round (A-601). Over its header: plywood on both sides, mineral wool between; '
        'seal round every duct and pipe, none touching the framing.',
        'Flexible collar, 10" long at most, at the hood and at the boot. Rubber pads under the heater.',
        'The 24" removable section: 1" lined, 10" inside, 12" outside. No lining in the exhaust: cold, can get wet.'])])
    assert not left, left
    gs.place_det(sh, _section(m, r), fitz.Rect(dr.x0 + 7.05 * 72, y2, dr.x0 + 11.25 * 72, dr.y1 - g),
                 'SECTION AT THE REFRIGERATOR', '1:12 on ANSI C, looking N', align='top')
    _w, th = table_block(pen, dr.x0 + 11.4 * 72, y2 + 10 * U, '10" DUCT, EQUIVALENT FT (EST.)', ('PART', 'FT'),
                [(a, f'{b:.0f}') for a, b in rows] + [('TOTAL', f'{tot:.0f}'), ('GE limit', f'{q["max_ft"]:g}')])
    for words, url in ((WH_LINK, W['url']), (KIT_LINK, q['url'])):
        hits = page.search_for(words)
        assert hits, words
        for h in hits:
            page.insert_link({'kind': fitz.LINK_URI, 'from': h, 'uri': url})
            page.draw_line(h.bl - (0, 1.5), h.br - (0, 1.5), color=(0.05, 0.25, 0.7), width=0.7)
    if sh['overflow']:
        gs.overflow_box(pen, sh, fitz.Rect(dr.x0 + 11.4 * 72, y2 + th + 44 * U, dr.x1 - g, dr.y1 - g))
    return sh
