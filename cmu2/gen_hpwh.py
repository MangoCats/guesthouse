"""M-103, now: the owner's electric heater (design.WH), the kitchen W wall cove, the framed openings
over P-WH's header and the water lines.  X-6, LATER, reference only: the heat pump water heater and
its ducts, not installed for first occupancy (CMU2-2 to CMU2-5): a GE GeoSpring 50 (design.WH_LATER) in the
alcove, its intake duct high along the N wall and its exhaust in a cove along
the W wall, in front of the water lines, to a grille in the cove's front.

routes(m) is the only definition of the ducts: X-6, the strip on the cove
(X-7) and the Blender model (blend_model.hpwh_ducts) use it.  Sizes are in
design.WH_DUCT, the heater in design.WH_LATER."""
import math

import fitz

import design as d
import gen_cmu2
import gen_furnish as gf
import gen_sheets as gs
import titleblock as tb
from cmu2_model import Model, fmt_fi
from titleblock import BLACK, U, body_svg, new_sheet, notes_block, scale_bar, table_block

PART_RATIO = 48                  # partial plans and wall views on M-103, X-6, X-8

C_IN, C_EX = '#1f6fd1', '#8e5a2b'
LATER = 'stroke-dasharray="6 3"'
WH_LINK = 'open the water heater page'
KIT_LINK = 'open the duct kit page'


PIPE_C = {'H': gs.C_HW, 'R': gs.C_RC, 'C': gs.C_CW}


def routes(m: Model):
    """Plan inches and heights of both ducts."""
    q, wh, (cx, cy) = d.WH_DUCT, d.WH_LATER, d.WH_AT
    ceil = lambda y: m.tie_top((cx, y))                   # ceiling
    r = q['dia'] / 2
    n_face = d.N_IN - d.INT_SKIM                          # N wall finish (y)
    w_face = d.W_IN + d.INT_SKIM                          # W wall finish (x)
    # intake: up off the hood, S over P-WH's header, E just over the high windows
    zi = max(o.head for o in m.openings if o.run == 'N' and o.high) + 1.0 + r
    yi = n_face - 0.25 - r
    intake = [(cx, cy - 1.5, q['hood_top']), (cx, cy - 1.5, zi), (cx, yi, zi), (q['intake_x'], yi, zi)]
    # exhaust: shallow boot behind the heater, flat riser, W, then S in the cove to its grille.
    # The water lines are on the wall, so the duct's W side stands off it by them; past the
    # intake riser it is narrower and higher, and changes to the cove's size from there to the
    # cove's N end, inside P-WH
    w, h = q['flat']                                      # inside sizes
    wa, ha = q['alcove']
    ins = q['insul']
    xw = w_face + 2 * PIPE_GAP + max(d.WATER_OD.values()) + ins            # inside of its W side
    zx = lambda y: d.LEVEL_COVE[1] - 0.5 - ins - h / 2             # duct centre: level, as the cove (CMU2-36)
    back = cy + wh['d'] / 2
    rw, rd = q['riser']
    yr = back + 0.5 + ins + rd / 2
    cove_y = (d.KIT_Y + d.T6 / 2, gf.part_by_id('P-WH').pts[0][1] - d.T6 / 2)
    y0 = cove_y[0] + 13.0                                 # grille: S end, 1" for its frame clear of C2's front, over it
    bot = lambda y: d.LEVEL_COVE[0]
    return dict(cx=cx, cy=cy, ceil=ceil, intake=intake, ri=r, zi=zi, yi=yi,
                xw=xw, xc=xw + w / 2, zx=zx, w=w, h=h, wa=wa, ha=ha, ins=ins, back=back, yr=yr, rw=rw, rd=rd,
                w_face=w_face, n_face=n_face, back_wall=d.WH_N - d.WALL_T,
                out_y=(y0, y0 + q['out'][0]), front=w_face + d.WH_COVE_W, taper_y=(cove_y[1], cy - 1.5 - r - 0.5),
                joint_y=y0 + q['last'], cove_bot=bot, cove_y=cove_y)


PIPE_GAP = 0.25                                           # wall to pipe foam, foam to duct wrap


def water(m: Model):
    """The H, R, C lines in the cove, on the wall: {kind: (x, z(y), outside radius)}."""
    r, D = routes(m), d.WATER_OD
    g = (d.WH_COVE_H - 1.0 - sum(D.values())) / (len(D) + 1)             # even gaps between the 1/2" lids
    out, down = {}, 0.5
    for k in 'HRC':
        down += g + D[k] / 2
        out[k] = (r['w_face'] + PIPE_GAP + D[k] / 2, lambda y, q=down: d.LEVEL_COVE[1] - q, D[k] / 2)
        down += D[k] / 2
    return out


def exhaust_ring(r):
    """The exhaust in plan, inside faces: the cove, the taper, the alcove, W to the riser."""
    a, b, wa = r['xw'], r['yr'] + r['rd'] / 2, r['wa']            # the leg W is full size, over the heater
    (t0, t1), e = r['taper_y'], r['cx'] + r['rw'] / 2
    return [(a, r['out_y'][0]), (a + r['w'], r['out_y'][0]), (a + r['w'], t0), (a + r['wa'], t1),
            (a + wa, b - wa), (e, b - wa), (e, b), (a, b)]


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
    y1 = sum(r['out_y']) / 2
    ex = [(r['cx'], r['yr'], q['outlet_z']), (r['cx'], r['yr'], r['zx'](r['yr'])),
          (r['xc'], r['yr'], r['zx'](r['yr'])), (r['xc'], y1, r['zx'](y1))]
    g, flat, out = q['grille'], r['w'] * r['h'], q['out']
    rows = [('Intake grille 14 x 14, screened', eq(1.5, q['free'] * g * g)),
            (f'Intake duct, {fmt_fi(L(r["intake"]) * 12)}', L(r['intake'])),
            ('Intake elbows, 2 long-radius', 2 * eq(0.24)),
            ('Exhaust boot behind the heater', eq(0.9)),
            (f'Exhaust duct, {fmt_fi(L(ex) * 12)}', L(ex)),
            ('Exhaust elbows, 2 with turning vanes', 2 * eq(0.33)),
            ('Taper in P-WH', eq(0.1, flat)),
            ('Turn out to the grille, vaned', eq(0.8, flat)),
            (f'Exhaust grille {out[0]:g} x {out[1]:g}', eq(1.5, q['free'] * out[0] * out[1]))]
    return rows, sum(v for _, v in rows)


def checks(m: Model):
    """Clearances (in.): each must be >= 0."""
    r = routes(m)
    rv = next(o for o in m.openings if o.id == 'RANGE-VENT')
    W = water(m)
    # the cove's top front corner under the intake's leg over the P-WH header
    dx = r['cx'] - r['front']
    top = d.LEVEL_COVE[1]
    return dict(
        intake_cove=r['zi'] - math.sqrt(max(r['ri'] ** 2 - dx ** 2, 0)) - top,
        water_wall=min(x - q for x, _z, q in W.values()) - r['w_face'],
        water_duct=r['xw'] - r['ins'] - max(x + q for x, _z, q in W.values()),
        duct_front=r['front'] - 0.5 - (r['xw'] + r['w'] + r['ins']),
        water_gap=min(W[a][1](0) - W[a][2] - W[b][1](0) - W[b][2] for a, b in ('HR', 'RC')),
        intake_ceiling=r['ceil'](r['yi'] - r['ri']) - (r['zi'] + r['ri']),
        intake_exhaust=(r['cx'] - r['ri']) - (r['xw'] + r['wa'] + r['ins']) - 0.5,          # 1/2" at least
        cove_vent=d.LEVEL_COVE[0] - (m.pen_z(rv) + 3.0),
        leg_intake=(r['yr'] + r['rd'] / 2 - r['wa'] - r['ins']) - (r['cy'] - 1.5 + r['ri']),
        boot_wall=r['back_wall'] - (r['yr'] + r['rd'] / 2 + r['ins']),
        grille_cove=r['out_y'][0] - 1.0 - (r['cove_y'][0] + d.KIT_COVE_D),                    # 1" frame
        grille_high=d.WH_COVE_H - 1.0 - (d.WH_DUCT['out'][1] + 2.0),
        tees=r['joint_y'] - (d.WATER_CHASE_S + d.WATER_CHASE[0]),
        side=min(r['cx'] - 12 - d.W_IN, d.WH_E_IN - r['cx'] - 12) - 7.0,
        rear=r['back_wall'] - r['back'] - 7.0,
        budget=d.WH_DUCT['max_ft'] - budget(m)[1])


def _west(m, r, later):
    """W wall from the kitchen: N at right (y to the right), heights from FF.  later: with the ducts (X-6)."""
    det = gs.Det(24)
    T = lambda y: r['ceil'](y)
    y0, y1 = r['cove_y'][0], d.WH_N - d.WALL_T
    pw0, pw1 = r['cove_y'][1], r['cove_y'][1] + d.T6 - d.PLY_T          # no skin on the heater side
    det.rect(y0 - 7, -3, y1 + 7.6, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    det.rect(y1, 0, y1 + 7.6, T(y1), fill='#e4e4e4', stroke='#555', sw=0.6)
    det.rect(y0 - d.T6, 0, y0, T(y0), fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    det.line([(y0 - 7, T(y0 - 7)), (y1 + 7.6, T(y1 + 7.6))], sw=1.4)
    det.text((224, T(224) + 3), 'ceiling, 2:12', 8, rot=math.degrees(math.atan(1 / 6)), fill='#555')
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
    # cove (kitchen), later with the duct dashed in it
    c0, c1 = r['cove_y']
    top = lambda y: d.LEVEL_COVE[1]
    det.poly([(c0, r['cove_bot'](c0)), (c1, r['cove_bot'](c1)), (c1, top(c1)), (c0, top(c0))],
             fill='#f6e7c8', stroke='#7a5200', sw=1.0)
    det.poly([(c0, top(c0)), (c0 + d.KIT_COVE_D, top(c0)), (c0 + d.KIT_COVE_D, T(c0 + d.KIT_COVE_D)), (c0, T(c0))],
             fill='#fbf3e0', stroke='#7a5200', sw=1.0)                                             # C2, cut
    det.text((c0 + d.KIT_COVE_D / 2, top(c0) + 5.0), 'C2', 8, anchor='middle', fill='#7a5200')
    yb = r['yr'] + r['rd'] / 2 + r['ins']
    e, ea = r['h'] / 2, r['ha'] / 2
    g0, g1 = r['out_y']
    t0, t1 = r['taper_y']
    zx = r['zx']
    if later:
        det.poly([(g0, zx(g0) - e), (t0, zx(t0) - e), (t1, zx(t1) - ea), (yb, zx(yb) - ea),
                  (yb, zx(yb) + ea), (t1, zx(t1) + ea), (t0, zx(t0) + e), (g0, zx(g0) + e)],
                 stroke=C_EX, sw=1.2, extra='stroke-dasharray="6 3"')
    # the grille in the cove's front; the joint of the duct that comes off
    band = lambda a, b, lo, hi, **k: det.poly([(a, zx(a) + lo), (b, zx(b) + lo), (b, zx(b) + hi), (a, zx(a) + hi)], **k)
    if later:
        band(g0 - 1, g1 + 1, -e - 1, e + 1, fill='#fff', stroke=C_EX, sw=1.0, extra=LATER)
        band(g0, g1, -e, e, fill='#ecd9c0', stroke=C_EX, sw=1.0, extra=LATER)
        for i in range(1, 8):
            det.line([(g0, zx(g0) - e + i * r['h'] / 8), (g1, zx(g1) - e + i * r['h'] / 8)], stroke=C_EX, sw=0.6)
    yj = r['joint_y']
    det.line([(yj, r['cove_bot'](yj)), (yj, top(yj))], stroke='#000', sw=1.2)
    ch0, ch1 = d.WATER_CHASE_S, d.WATER_CHASE_S + d.WATER_CHASE[0]
    det.poly([(ch0, 36), (ch1, 36), (ch1, r['cove_bot'](ch1)), (ch0, r['cove_bot'](ch0))], fill='#fff', stroke='#7a5200', sw=0.9)
    for y, c in ((ch0 + 2.0, gs.C_CW), (ch0 + 5.0, gs.C_HW)):              # kitchen H + C
        det.line([(y, 36), (y, r['cove_bot'](y))], stroke=c, sw=1.4)
    # heater, boot, riser
    W, q = d.WH_LATER, d.WH_DUCT
    f0 = r['cy'] - W['d'] / 2
    if later:
        det.rect(f0, 0, r['back'], W['h'], fill='#fff', stroke='#555', sw=0.8, extra=LATER)
    det.rect(r['cy'] - d.WH['d'] / 2, 0, r['cy'] + d.WH['d'] / 2, d.WH['h'], fill='#fff', stroke='#000', sw=1.2)
    det.text((r['cy'], 34), 'NOW:' if later else 'WATER', 8, anchor='middle', weight='bold')
    det.text((r['cy'], 28.5), 'electric' if later else 'HEATER', 8, anchor='middle', weight='normal' if later else 'bold')
    a, b, c, _ = r['intake']
    ri = r['ri']
    if later:
        det.text((r['cy'], W['h'] - 6.2), 'later: GE 50', 8, anchor='middle', fill='#555')
        det.poly([(f0, W['h']), (r['back'] - 5, W['h']), (r['back'] - 7, q['hood_top']), (f0 + 5, q['hood_top'])],
                 fill='#eef4fc', stroke=C_IN, sw=0.9, extra=LATER)
        det.rect(r['back'], q['outlet_z'] - 5, r['yr'] + r['rd'] / 2, q['outlet_z'] + 5, fill='#ecd9c0', stroke=C_EX, sw=1.0, extra=LATER)
        det.rect(r['yr'] - r['rd'] / 2, q['outlet_z'] + 5, r['yr'] + r['rd'] / 2, zx(r['yr']) - ea, fill='#ecd9c0', stroke=C_EX, sw=1.0, extra=LATER)
        # intake: riser and the S leg, then its end going E (circle)
        det.rect(a[1] - ri, a[2], a[1] + ri, b[2] - ri, fill='#dbe8fb', stroke=C_IN, sw=1.0, extra=LATER)
        det.rect(c[1], c[2] - ri, a[1] + ri, c[2] + ri, fill='#dbe8fb', stroke=C_IN, sw=1.0, extra=LATER)
        circ(c[1], c[2], ri, fill='#dbe8fb', stroke=C_IN, sw=1.2, extra=LATER)
        det.line([(a[1] - ri, a[2] + 4), (a[1] + ri, a[2] + 4)], stroke=C_IN, sw=0.7)
        det.line([(a[1] - ri, a[2] + 28), (a[1] + ri, a[2] + 28)], stroke=C_IN, sw=0.7)
    ym = 219.0
    det.dim((ym, 0), (ym, r['cove_bot'](ym)), (-6, 0), fmt_fi(r['cove_bot'](ym)))
    now = (((ch0 + 5, 40), (230, 36), ['kitchen H + C, straight', 'down in a chase, red'], 'start'),
           ((vy - 3, vz), (vy - 10, vz - 15), ['range vent sleeve'], 'end'))
    for p, t, lines, an in now + ((
            (((g0 + g1) / 2, zx((g0 + g1) / 2) - e + 1), (153.5, 86), [f'later: grille {d.WH_DUCT["out"][0]:g} x {d.WH_DUCT["out"][1]:g},',
                                                          f'centre {fmt_fi(zx((g0 + g1) / 2))} AFF'], 'start'),
            ((yj, r['cove_bot'](yj) + 0.5), (225, 93), [f'the last {fmt_fi(d.WH_DUCT["last"])} of cove front', '(later: and duct) comes off (tees)'], 'start'),
            ((a[1] - ri, a[2] + 26), (a[1] - 27, a[2] + 47), ['24" removable', 'section: filters'], 'end')) if later else (
            ((yj, r['cove_bot'](yj) + 0.5), (225, 93), [f'the last {fmt_fi(d.WH_DUCT["last"])} of cove front', 'comes off (tees)'], 'start'),
            ((pw0 + 1, T(pw0) - 13), (pw0 - 6, T(pw0) - 20), ['two framed openings', 'over the header,', 'covered (N wall view)'], 'end'))):
        det.leader(p, t, lines[0], anchor=an)
        for i, s in enumerate(lines[1:]):
            det.text((t[0] + (0.8 if an == 'start' else -0.8), t[1] - 5.0 * (i + 1) - 1.0), s, 8, anchor=an, fill='#333')
    det.text((255, zx(255) - 1.4), 'cove: now. Exhaust 11-1/2 x 8 in it: later' if later else
             f'COVE {d.WH_COVE_W:g} x {d.WH_COVE_H:g}: water lines, clear space', 8, anchor='middle', fill=C_EX,
             weight='bold')
    return det


def _north(m, r, later):
    """N wall from the kitchen / living: W at left (plan x), heights from FF.  later: with the ducts (X-6)."""
    det = gs.Det(PART_RATIO)
    y = r['n_face']
    top = r['ceil'](y)
    x0, x1 = d.W_IN, 214.0
    det.rect(x0 - 7.6, -3, x1, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    det.rect(x0 - 7.6, 0, x0, top, fill='#e4e4e4', stroke='#555', sw=0.6)
    det.line([(x0 - 7.6, top), (x1, top)], sw=1.4)
    det.rect(x0, 0, d.WH_E_IN, top, fill='#f9f2e2', stroke='#8e5a2b', sw=0.6)
    det.rect(x0, d.LEVEL_COVE[1], d.WH_E_IN, top, fill='#ffffff', stroke='#8e5a2b', sw=0.6)     # white over C1 and T (CMU2-39, A-602)
    a, b = gs.wh_panel_facts()['open']
    det.rect(a, 0, b, d.WH_PANEL_H, stroke='#a05a00', sw=1.0, extra='stroke-dasharray="6 4"')
    det.text(((a + b) / 2, 44), 'P-WH panel', 8, anchor='middle', fill='#a05a00')
    xe = 200.0 + d.WALL_T
    det.line([(xe, 0), (xe, top)], sw=1.0)                 # NB: the wall turns N here
    det.rect(r['w_face'] + d.WH_COVE_W, d.LEVEL_COVE[0], xe, d.LEVEL_COVE[1], fill='#fbf3e0', stroke='#7a5200', sw=0.6)         # trim T (A-105)
    for o in m.openings:
        if o.run != 'N' or o.kind == 'penetration':
            continue
        lo, hi = (m.pt('N', s)[0] for s in m.op_s[o.id])
        z0 = o.head - 24 if o.high else o.sill or 0
        det.rect(lo, z0, hi, o.head, fill='#eaf3fd', stroke='#555', sw=0.7)
        det.text(((lo + hi) / 2, (z0 + o.head) / 2 - 1), o.id, 8, anchor='middle', fill='#555')
    # cove end, exhaust in it
    c1 = r['cove_y'][1]
    z1 = d.LEVEL_COVE[1]
    det.rect(r['w_face'], z1 - d.WH_COVE_H, r['w_face'] + d.WH_COVE_W, z1, fill='#f6e7c8', stroke='#7a5200', sw=0.9)
    if later:
        det.rect(r['xc'] - r['w'] / 2, r['zx'](c1) - r['h'] / 2, r['xc'] + r['w'] / 2, r['zx'](c1) + r['h'] / 2,
                 fill='#ecd9c0', stroke=C_EX, sw=0.9, extra=LATER)
    for k, (x, z, q) in water(m).items():
        det.poly([(x + q * math.cos(math.pi * i / 8), z(c1) + q * math.sin(math.pi * i / 8)) for i in range(16)],
                 fill=PIPE_C[k], stroke='none')
    ri, zi, xi = r['ri'], r['zi'], d.WH_DUCT['intake_x']
    if not later:                                          # the openings, their covers; the band kept clear
        for (w, h), x, z in ((d.WH_OPEN['intake'], r['cx'], zi),
                             (d.WH_OPEN['exhaust'], max(r['xc'], d.W_IN + 1.5 + d.WH_OPEN['exhaust'][0] / 2), r['zx'](c1))):
            det.rect(x - w / 2, z - h / 2, x + w / 2, z + h / 2, stroke='#c62828', sw=1.4)
        det.rect(r['cx'] + 8, zi - ri, xi, zi + ri, fill='none', stroke=C_IN, sw=0.9, extra=LATER)
        det.text((116, zi - 1.6), 'KEEP CLEAR', 8, anchor='middle', fill=C_IN, weight='bold')
        det.dim((140, 0), (140, zi - ri), (0.01, 0), fmt_fi(zi - ri))
        det.leader((r['cx'] + 4, zi - 6), (58, 91), 'two framed openings,', col='#c62828')
        det.text((59, 82.5), 'plywood covers', 8, fill='#c62828')
        det.leader((r['w_face'] + 3, z1 - d.WH_COVE_H + 0.5), (22, 98), '', col='#333')
        det.text((19, 92), 'cove', 8, fill='#333')
        return det
    det.rect(r['cx'] - ri, zi - ri, xi, zi + ri, fill='#dbe8fb', stroke=C_IN, sw=1.2, extra=LATER)
    det.rect(xi, zi - 5.5, xi + 1.5, zi + 5.5, fill='#fff', stroke=C_IN, sw=1.2, extra=LATER)
    det.text((112, zi - 1.6), 'later: intake 10" round', 8, anchor='middle', fill=C_IN, weight='bold')
    det.dim((140, 0), (140, zi - ri), (0.01, 0), fmt_fi(zi - ri))
    det.leader((xi + 1, zi - 4), (190, 104), 'later: intake end', anchor='end')
    det.text((188.8, 94.5), 'at NB, faces E', 8, anchor='end', fill='#333')
    det.leader((r['xc'], r['zx'](c1) - 3), (58, 104), 'W wall cove (now)')
    return det


def _section(m, r):
    """X-6: cut across the W wall at the refrigerator, looking N, 1:12, with the later exhaust.  Without it: A-105, C1."""
    det = gs.Det(12)
    yc = d.KIT_REF_S
    T = r['ceil'](yc)
    x0 = r['w_face']
    z0 = 54.0
    det.rect(0, z0, x0, T, fill='#e4e4e4', stroke='#555', sw=0.6)
    det.line([(0, T), (47, T)], sw=1.4)
    zt = d.LEVEL_COVE[1]
    zb = r['cove_bot'](yc)
    det.rect(x0, zb, x0 + d.WH_COVE_W, zt, fill='#f6e7c8', stroke='#7a5200', sw=1.0)
    xa, xb = r['xc'] - r['w'] / 2, r['xc'] + r['w'] / 2
    zc = r['zx'](yc)
    e, ins, xf = r['h'] / 2, r['ins'], r['front']
    det.rect(xa - ins, zc - e - ins, xb + ins, zc + e + ins, fill='#f3ead9', stroke='#999', sw=0.6)
    det.rect(xa, zc - e, xb, zc + e, fill='#ecd9c0', stroke=C_EX, sw=1.2, extra=LATER)
    # its E side is open to the grille: neck, frame, blades tilted up
    det.rect(xb, zc - e, xf, zc + e, fill='#ecd9c0', stroke='none')
    for z in (zc - e, zc + e):
        det.line([(xb, z), (xf, z)], stroke=C_EX, sw=1.2)
    for z in (zc - e - 1, zc + e):
        det.rect(xf, z, xf + 0.5, z + 1, fill='#fff', stroke=C_EX, sw=0.8, extra=LATER)
    up = math.tan(math.radians(d.WH_DUCT['aim'][1]))
    for i in range(1, 8):
        z = zc - e + i * r['h'] / 8
        det.line([(xf - 0.8, z - 0.65 * up), (xf + 0.5, z + 0.65 * up)], stroke=C_EX, sw=1.0)
    for z in (zc - 2.5, zc + 2.5):
        q = (xf + 14, z + 13 * up)
        t = math.radians(d.WH_DUCT['aim'][1])
        det.line([(xf + 1, z), q], stroke=C_EX, sw=1.6)
        det.line([(q[0] - 2 * math.cos(t + s_), q[1] - 2 * math.sin(t + s_)) if k else q
                  for s_, k in ((0.45, 1), (0, 0), (-0.45, 1))], stroke=C_EX, sw=1.6)
    gap = d.FRIDGE['gap']
    det.poly([(x0 + gap, z0), (x0 + gap, d.FRIDGE['case_h']), (x0 + gap + d.FRIDGE['case_d'], d.FRIDGE['case_h']),
              (x0 + gap + d.FRIDGE['case_d'], z0)], fill='#fff', stroke='#555', sw=0.9)
    det.text((x0 + 16.5, 60), 'REFRIGERATOR', 8, anchor='middle', fill='#555')
    xs = x0 + d.WH_COVE_W - 1.5
    det.rect(xs - 0.9, zt, xs + 0.9, zt + 0.7, fill='#e0a000', stroke='#7a5200', sw=0.6)
    W = water(m)
    ring = lambda x, z, q, **kw: det.poly([(x + q * math.cos(math.pi * i / 12), z + q * math.sin(math.pi * i / 12))
                                           for i in range(24)], **kw)
    for k, (x, z, q) in W.items():                         # foam, pipe
        ring(x, z(yc), q, fill='#e9e4f2', stroke='#777', sw=0.6)
        ring(x, z(yc), d.WATER[k][0] / 2, fill=PIPE_C[k], stroke='none')
    o, aim = d.WH_DUCT['out'], d.WH_DUCT['aim']
    for p, (tx, z), lines in (((xs, zt + 0.6), (28.0, zt + 5.0), ['LED strip a:', 'X-7']),
            ((xb - 4, zc - 3), (19.5, 95.0), ['later:', 'exhaust', f'{gs.fin(r["w"])[:-1]} x {r["h"]:g},', '1" wrap']),
            ((xf + 0.4, zc - e + 0.6), (30.0, 101.0), ['front: blank now,', f'grille {o[0]:g} x {o[1]:g} later'])):
        det.leader(p, (tx, z), lines[0])
        for i, t in enumerate(lines[1:]):
            det.text((tx + 0.5, z - 2.5 * (i + 1) - 0.6), t, 8, fill='#333')
    for p, (tx, z), lines in (
            ((W['H'][0], W['H'][1](yc)), (12.5, zt + 5.0), ['hot 3/4", R-6']),
            ((W['C'][0], W['C'][1](yc)), (11.0, 78.0), ['cold 3/4", 1/2" foam']),
            ((W['R'][0] + 0.6, W['R'][1](yc) - 0.6), (13.0, 84.0), ['recirc 1/2", R-6']),
            ((x0 + d.WH_COVE_W - 1.5, zb + 0.25), (29.5, 93.5), ['bottom: screwed on,', 'no glue'])):
        det.leader(p, (tx, z), lines[0])
        for i, t in enumerate(lines[1:]):
            det.text((tx + 0.5, z - 2.5 * (i + 1) - 0.6), t, 8, fill='#333')
    return det


def write_hpwh(m: Model, doc, sheet_of, later=False):
    """M-103: the cove, the covered openings and the water lines.  later: X-6, the heat pump heater and its ducts."""
    r, q, W = routes(m), d.WH_DUCT, d.WH_LATER
    bad = {k: v for k, v in checks(m).items() if v < 0}
    assert not bad, bad
    rows, tot = budget(m)
    oi, oe = d.WH_OPEN['intake'], d.WH_OPEN['exhaust']
    now = [
        ('WATER HEATER', [
            'Plain electric, SUPPLIED BY THE OWNER, set by the contractor: 240 V, 30 A circuit. Drawn as a usual '
            f'50 gal tank, {d.WH["w"]:g}" x {d.WH["h"]:g}": get its data sheet before the rough-in.',
            'Unions and stops at the heater, 28" pan (P-101, P-102).']),
        ('COVE', [
            f'C1, {d.WH_COVE_W:g} x {d.WH_COVE_H:g} outside, level, top {fmt_fi(d.LEVEL_COVE[1])} AFF. How it is built, its section: A-105.',
            f'Keep the space beside the water lines clear from end to end: {gs.fin(r["w"] + 2 * r["ins"])} x {gs.fin(r["h"] + 2 * r["ins"])}. No wire, '
            'pipe, block or brace in it. The kitchen\'s cables lie flat over the hot line, outside this space (A-105).']),
        ('WATER LINES', [
            f'On the W wall, strapped every 32"; they cross low in P-WH. Hot, recirc: 1" foam, {gs.fin(d.WATER_OD["H"])}, '
            f'{gs.fin(d.WATER_OD["R"])} outside; cold 1/2" foam. Test before the cove is closed. No joints but the kitchen tees.',
            f'Kitchen drop: a chase of 1/2" plywood, {d.WATER_CHASE[0]:g} x {gs.fin(d.WATER_CHASE[1])}, C1 to the counter, painted like the wall: {d.LIMEWASH["color"]} and its sealer (A-602).']),
        ('KEPT READY FOR A HEAT PUMP HEATER', [
            'Not in contract: that heater, its ducts, grilles and sound seal.',
            f'Two framed openings over the P-WH header, {oi[0]:g} x {oi[1]:g} (E) and {oe[0]:g} x {oe[1]:g} (W, in line with the cove), '
            '1/2" plywood covers screwed on.',
            'A spare condensate line through the W wall, capped (P-102).',
            'N wall over the high windows: nothing in the 10" band under the ceiling.'])]
    ref = [
        ('STATUS', ['Reference only. Put off: not in the contract or the permit set. It can go in any time after move-in.']),
        ('BUILT NOW, READY FOR IT', [
            'The cove at full size with an empty space in it (M-103); two covered openings over the P-WH header; 240 V, 30 A '
            'circuit; stops, unions, 28" pan; a capped condensate line (P-102); the N wall over the high windows is clear.']),
        ('TO ADD IT', [
            'Drain the electric heater, undo the unions, lift the work table out, take the panel off. Set the new heater, uncap the condensate line.',
            'Take off the cove\'s front and bottom and the two covers, hang the ducts, cut the grille into the cove\'s front. '
            'Then the sound seal (X-8).']),
        ('HEATER', [
            f'{W["name"]}: {W["w"]:g}" x {fmt_fi(W["h"])}, 240 V, 30 A. {WH_LINK}. '
            'No longer made: re-check this sheet for the one bought.',
            f'Duct kit PH10VK: {KIT_LINK}. '
            f'Sides {gs.fin(checks(m)["side"] + 7)}, behind {gs.fin(checks(m)["rear"] + 7)} (GE: 7"); the boot there '
            'must come off, GE to accept.']),
        ('INTAKE (blue)', [
            '10" round rigid. Off the kit\'s hood, S over the P-WH header, E 1" over the '
            'high windows to NB; 14 x 14 screened grille. 24" removable section over the hood for filters. The living room alarm is '
            f'{gs.living_alarm_to_intake(m):.0f}" from that grille (E-103): no code distance, some makers ask for 36".']),
        ('EXHAUST (brown)', [
            'Shallow boot (a 10" elbow does not fit), 18 x 5 riser, '
            f'{r["wa"]:g} x {gs.fin(r["ha"])[:-1]} past the intake riser ({gs.fin(checks(m)["intake_exhaust"] + 0.5)} clear), '
            f'taper in P-WH, {gs.fin(r["w"])[:-1]} x {r["h"]:g} in the cove. '
            '1" wrap, sealed vapor jacket: cold air.',
            f'{q["out"][0]:g} x {q["out"][1]:g} double-deflection grille, blades '
            f'{q["aim"][1]:g} deg up, {q["aim"][0]:g} deg N of E. Duct table: HVAC contractor to verify; heights scaled from GE\'s drawings.'])]
    sh = new_sheet(doc, gs.fields('X-6', sheet_of, 'LATER: HEAT PUMP WATER HEATER', 'Its ducts',
                                  scale='As noted', file='cmu2/gen_hpwh.py') if later else
                   gs.fields('M-103', sheet_of, 'MECHANICAL: WATER HEATER', 'Alcove, access panel, kitchen W wall',
                             scale='As noted', file='cmu2/gen_hpwh.py'), notes=ref if later else now)
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 8 * U
    # row 1: plan crop (PART_RATIO), W wall (1:24)
    v = gs.plan_base(m, label_at={'KITCHEN': (128, 205)})
    (g0, g1), xf = r['out_y'], r['front']
    ip = [p[:2] for p in r['intake'][1:]]
    if later:
        v.poly(exhaust_ring(r), fill=C_EX, stroke='none', extra='fill-opacity="0.28"')
        v.poly(exhaust_ring(r), stroke=C_EX, sw=1.0, extra=LATER)
        v.pline([(xf, g0), (xf, g1)], stroke=C_EX, sw=3.0)
        t = math.radians(q['aim'][0])
        for y in (g0 + 5, (g0 + g1) / 2, g1 - 5):                             # the air, out of the grille
            e = (xf + 28 * math.cos(t), y + 28 * math.sin(t))
            v.pline([(xf + 1, y), e], stroke=C_EX, sw=1.4)
            v.pline([(e[0] - 5 * math.cos(t + 0.4), e[1] - 5 * math.sin(t + 0.4)), e,
                     (e[0] - 5 * math.cos(t - 0.4), e[1] - 5 * math.sin(t - 0.4))], stroke=C_EX, sw=1.4)
        gs.duct(v, ip, q['dia'], C_IN)
        e = ip[-1]
        v.pline([(e[0], e[1] - 7), (e[0], e[1] + 5)], stroke=C_IN, sw=2.4)
    v.poly([(r['w_face'], r['cove_y'][0]), (r['w_face'] + d.WH_COVE_W, r['cove_y'][0]),
            (r['w_face'] + d.WH_COVE_W, r['cove_y'][1]), (r['w_face'], r['cove_y'][1])], fill='none',
           stroke='#7a5200', sw=1.0, extra='stroke-dasharray="5 3"')
    e = ip[-1]
    for p, t, s, col in (((120, ip[-1][1]), (112, 292), 'LATER: INTAKE 10",\nover the high windows', C_IN),
                         ((e[0], e[1] - 5), (150, 262), 'later: open end', C_IN),
                         ((r['xc'], 262), (64, 262), f'LATER: EXHAUST\n{gs.fin(r["w"])[:-1]} x {r["h"]:g} in the cove', C_EX),
                         ((xf, g1 - 1), (64, 214), f'LATER: GRILLE {q["out"][0]:g} x {q["out"][1]:g}\nin its front', C_EX)) if later else (
                         ((r['w_face'] + d.WH_COVE_W, 262), (64, 262), f'COVE {d.WH_COVE_W:g} x {d.WH_COVE_H:g}, full length:\nwater lines on the wall', C_EX),
                         ((r['cx'] + 4, r['cove_y'][1] + 3), (72, 292), 'two framed openings over\nthe header, covered', '#c62828')):
        gs.callout(v, p, t, s, col)
    k = 72 / PART_RATIO / gs.S
    x_split = dr.x0 + 6.1 * 72
    h1 = 7.35 * 72
    out = {}
    gs.place_crop(page, gs.crop_svg(v.out, v, -6, 146, 206, 380), fitz.Rect(dr.x0 + g, dr.y0 + g, x_split, dr.y0 + h1),
                  k, out=out)
    pr = out['rect']
    pen.text((pr.x0, pr.y1 + 14 * U), 'PLAN', 10, 'tbb')
    pen.text((pr.x0, pr.y1 + 26 * U), tb.scale_label(PART_RATIO, '. Plan N is up.'), 8)
    gs.place_det(sh, _west(m, r, later), fitz.Rect(x_split + g, dr.y0 + g, dr.x1 - g, dr.y0 + h1 + 30 * U),
                 'W WALL, FROM THE KITCHEN', '. N at right; the alcove is cut open.', align='top')
    y2 = dr.y0 + h1 + 36 * U
    if later:
        pen.text((dr.x0 + g, y2 - 7 * U), 'BLUE AND BROWN DUCTS, DASHED HEATER: LATER. NOT INSTALLED FOR FIRST OCCUPANCY.',
                 9.5, 'tbb', color=(0.78, 0.16, 0.16))
    pr = gs.place_det(sh, _north(m, r, later), fitz.Rect(dr.x0 + g, y2, dr.x0 + 6.4 * 72, dr.y1 - g),
                      'N WALL, FROM THE KITCHEN', '. The roof is cut at the wall.', align='top')
    left = [] if not later else notes_block(pen, fitz.Rect(pr.x0, pr.y1 + 40 * U, dr.x0 + 6.05 * 72, dr.y1 - 4 * U), [('SOUND', [
        'The long ducts stir the air of the kitchen / living room and keep the fan noise in the alcove.',
        'Panel: two layers, gaskets all round (X-8). Over its header: plywood on both sides, mineral wool between; '
        'seal round every duct and pipe, none touching the framing.',
        'Flexible collar, 10" long at most, at the hood and at the boot. Rubber pads under the heater.',
        'The 24" removable section: 1" lined, 10" inside, 12" outside. No lining in the exhaust: cold, can get wet.'])])
    assert not left, left
    if later:
        gs.place_det(sh, _section(m, r), fitz.Rect(dr.x0 + 7.05 * 72, y2, dr.x0 + 11.25 * 72, dr.y1 - g),
                     'SECTION AT THE REFRIGERATOR', ', looking N', align='top')
    else:
        gs.place_det(sh, gs.wh_panel_det(m), fitz.Rect(pr.x1 + 2 * g, y2, dr.x1 - 4, dr.y1 - g),
                     'WATER HEATER ACCESS PANEL (P-WH)', '. Right: plan', align='top', halign='left')
    th = -10 * U
    if later:
        _w, th = table_block(pen, dr.x0 + 11.4 * 72, y2 + 10 * U, '10" DUCT, EQUIVALENT FT (EST.)', ('PART', 'FT'),
                    [(a, f'{b:.0f}') for a, b in rows] + [('TOTAL', f'{tot:.0f}'), ('GE limit', f'{q["max_ft"]:g}')])
        for words, url in ((WH_LINK, W['url']), (KIT_LINK, q['url'])):
            hits = page.search_for(words)
            assert hits, words
            for h in hits:
                page.insert_link({'kind': fitz.LINK_URI, 'from': h, 'uri': url})
                page.draw_line(h.bl - (0, 1.5), h.br - (0, 1.5), color=(0.05, 0.25, 0.7), width=0.7)
    if sh['overflow']:
        gs.overflow_box(pen, sh, fitz.Rect(dr.x0 + 11.4 * 72, y2 + th + 30 * U, dr.x1 - g, dr.y1 - g))
    return sh
