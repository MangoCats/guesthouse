"""A-402, the laundry: the washer and dryer on their pedestals, the dryer duct and its
core in the W wall, and the clearances LG asks for.  Sizes and positions are design.py's
(PEDESTAL, WASHER, DRYER, DRYER_VENT, XFER); reasons and sources: cmu2/notes/interiors.md.

Plan inches: x east, y north (= s along the W wall); z AFF."""
import re

import fitz

import design as d
import gen_furnish as gf
import gen_sheets as gs
from cmu2_model import Model, fmt_fi
from titleblock import U, link_words, new_sheet, table_block

BLOCK, FOAM, EIFS, SKIM, WOOD = '#d4d4d4', '#f6d9e2', '#bdb6a8', '#efe9da', '#f3e3c3'
BODY, PED, DUCT = '#e9eef5', '#cfd8e6', '#c7ccd4'
C_OPEN, C_EL, C_WTR = '#7a5200', '#c0392b', '#1f6fd1'
DOOR_RO_H = 82.5                                # interior door rough opening, AFF
HEADER_D = 9.25                                 # (2) 2x10 over it, in the bearing walls (S-502)
COVE_H = 7.5                                    # the P-KIT-S pipe cove box's height (P-101)
GRILLE_FLANGE = 0.875                           # a grille's face past its opening, each side
DASH = 'stroke-dasharray="5 3"'
DOTS = 'stroke-dasharray="1.5 2.5"'
XS = -(d.INSUL_T + d.EIFS_T)                  # outside face of the EIFS (x)


def inch(v):
    """Inches as the trades write them, to 1/16."""
    whole, num = divmod(round(v * 16), 16)
    den = 16
    while num and num % 2 == 0:
        num, den = num // 2, den // 2
    if not num:
        return f'{whole}"'
    return f'{whole}-{num}/{den}"' if whole else f'{num}/{den}"'


def link(det, url, x0, z0, x1, z1):
    """A PDF link over a rectangle of a detail (titleblock.svg_links)."""
    det.out.append('<g class="fixlink" data-url="{}" data-box="{:.2f},{:.2f},{:.2f},{:.2f}"></g>'.format(
        url, x0 * det.Q, -z1 * det.Q, x1 * det.Q, -z0 * det.Q))


def facts(m: Model):
    """Everything A-402 draws and states, from the model."""
    off, kit, hall = (gf.part_by_id(i) for i in ('P-OFF-N', 'P-KIT-S', 'P-HALL-E'))
    f = dict(x0=d.W_IN + d.INT_SKIM, x1=hall.pts[0][0] - hall.t / 2,
             y0=off.pts[0][1] + off.t / 2, y1=kit.pts[0][1] - kit.t / 2,
             off=off, kit=kit, hall=hall)
    for fx in d.FIXTURES:
        if fx['kind'] in ('washer', 'dryer'):
            pts = gf.Local(*gf.frame(m, fx)).pts(gf.rect(-fx['w'] / 2, 0, fx['w'] / 2, fx['d']))
            xs, ys = zip(*pts)
            f[fx['kind']] = dict(x0=min(xs), x1=max(xs), y0=min(ys), y1=max(ys), h=fx['h'])
    o = next(q for q in m.openings if q.id == 'DRYER-VENT')
    f['core'] = dict(y=m.pt('W', sum(m.op_s[o.id]) / 2, 0.0)[1], z=m.pen_z(o), d=d.DRYER_VENT['d'])
    f['port'] = dict(y=d.DRYER_S + d.DRYER_PORT['north'], z=d.PEDESTAL['h'] + d.DRYER_PORT['up'])
    ro = {q['mark']: tuple(off.pts[0][0] + s for s in q['s'])
          for q in gs.door_openings(m) if q['mark'] in ('D3', 'D4')}
    f['d3'], f['d4'] = ro['D3'], ro['D4']
    ds = next(x for x in d.DOOR_SWINGS if (x['part'], x['door']) == ('P-OFF-N', 0))
    f['swing'] = gf.part_door_swing(ds, 0, 90)[0]                 # hinge, open tip, arc
    s0, s1, z0, z1, depth = gs.PHE_BOX
    f['box'] = dict(y0=hall.pts[0][1] + s0, y1=hall.pts[0][1] + s1, z0=z0, z1=z1, depth=depth)
    f['rec_w'] = (f['x1'], hall.pts[0][1] + gs.PHE_REC12_S)
    f['rec_d'] = (off.pts[0][0] + gs.DRYER_REC_S, f['y0'])
    f['xfer_x'] = gs.erv_routes(m)['tr'][0][0]
    # T-3, centred over D4, between the header and the cove box on the kitchen face
    cx, t = sum(f['d4']) / 2, d.T3
    f['t3'] = dict(x0=cx - t['w'] / 2, x1=cx + t['w'] / 2, z0=t['z'] - t['h'] / 2, z1=t['z'] + t['h'] / 2)
    f['cove_z'] = m.tie_top((cx, kit.pts[0][1] + kit.t / 2)) - gs.STRIP_DROP - COVE_H
    f['leaf'] = f['d3'][1] - f['d3'][0] - d.DOOR_RO_EXTRA - 1.0          # D4's too: 36"
    # the core's edge to the nearest door or window in the W wall (FBC-R M1502.3: 3 ft)
    ends = [m.op_s[q.id] for q in m.openings if q.run == 'W' and q.kind in ('window', 'door')]
    s = sum(m.op_s[o.id]) / 2
    f['to_opening'] = min(max(a - s, s - b) for a, b in ends) - d.DRYER_VENT['d'] / 2
    return f


def clearance_rows(f):
    """[(what, LG minimum, as drawn)], and the numbers checked: [(what, min, got)]."""
    w, dr = f['washer'], f['dryer']
    lw, ld = d.WASHER['min'], d.DRYER['min']
    over = d.XFER['z'] - d.XFER['dia'] / 2 - dr['h']
    nums = [('dryer back', ld['back'], dr['x0'] - f['x0']),
            ('dryer side N', ld['side'], f['y1'] - dr['y1']),
            ('dryer side S', ld['side'], dr['y0'] - f['y0']),
            ('dryer front', ld['front'], w['x0'] - dr['x1']),
            ('over dryer', ld['over'], over),
            ('washer back', lw['back'], f['x1'] - w['x1']),
            ('washer side S', lw['side'], w['y0'] - f['y0']),
            ('washer side N', lw['side'], f['y1'] - w['y1'])]
    t3, v = f['t3'], d.LAUNDRY_VENT_MIN
    low = (f['d4'][1] - f['d4'][0] - d.DOOR_RO_EXTRA - 1.0) * gs.D4_GAP
    n = dict((k, got) for k, _, got in nums)
    drain = d.PEDESTAL['h'] + lw['drain']
    rows = [('Dryer, behind', inch(ld['back']), inch(n['dryer back'])),
            ('Dryer, sides (N, S)', inch(ld['side']),
             f'{inch(n["dryer side N"])}, {inch(n["dryer side S"])}'),
            ('Dryer, in front', inch(ld['front']), inch(n['dryer front'])),
            ('Over the dryer', f'{inch(ld["over"])} (shelf)', f'{inch(over)} to T-1'),
            ('Washer, behind', inch(lw['back']), inch(n['washer back'])),
            ('Washer, sides (S, N)', inch(lw['side']),
             f'{inch(n["washer side S"])}, {inch(n["washer side N"])}'),
            ('Over the washer', inch(lw['top']), 'open to ceiling'),
            ('Dryer receptacle', f'{inch(ld["cord"])} from a side',
             inch(dr['y0'] - f['rec_d'][1])),
            ('Washer receptacle', f'{inch(lw["cord"])} from a side', 'behind it'),
            ('Washer drain, AFF', f'{inch(drain)} min.', f'box from {inch(f["box"]["z0"])}'),
            ('Hood to openings', '36" (FBC-R)', f'{f["to_opening"]:.0f}"'),
            ('Vent high, 6\' up', f'{v["high"]:g} sq in', f'T-3, {inch(d.T3["w"])} x {inch(d.T3["h"])}'),
            ('Vent low, under 1\'', f'{v["low"]:g} sq in', f'D4 gap, {low:g} sq in')]
    return rows, nums + [('drain', drain, f['box']['z0']), ('hood', 36.0, f['to_opening']),
                         ('vent high area', v['high'], d.T3['w'] * d.T3['h']),
                         ('vent high height', v['high_z'], t3['z0']),
                         ('vent low area', v['low'], low),
                         ('grille over the header', 0.5, t3['z0'] - GRILLE_FLANGE - DOOR_RO_H - HEADER_D),
                         ('grille under the cove', 0.5, f['cove_z'] - t3['z1'] - GRILLE_FLANGE)]


def plan_det(m: Model, f):
    """Detail 1: plan, 1:16."""
    det = gs.Det(16, Q=10)
    w, dr, x0, x1, y0, y1 = f['washer'], f['dryer'], f['x0'], f['x1'], f['y0'], f['y1']
    off, kit, hall = f['off'], f['kit'], f['hall']
    ya, yb = y0 - off.t, y1 + kit.t                     # outer faces of the two partitions
    lo, hi = ya - 4.0, yb + 4.0
    # W wall: EIFS, foam, block, skim
    for a, b, c in ((XS, -d.INSUL_T, EIFS), (-d.INSUL_T, 0.0, FOAM), (0.0, d.W_IN, BLOCK),
                    *([(d.W_IN, x0, SKIM)] if d.INT_SKIM else [])):
        det.rect(a, lo, b, hi, fill=c, stroke='#555', sw=0.5)
    # partitions, their door openings cut
    for a, b, (j0, j1) in ((ya, y0, f['d3']), (y1, yb, f['d4'])):
        for p, q in ((x0, j0), (j1, x1)):
            det.rect(p, a, q, b, fill=WOOD, stroke='#000', sw=0.8)
    det.rect(x1, lo, x1 + hall.t, yb, fill=WOOD, stroke='#000', sw=0.8)
    h, tip, arc = f['swing']
    det.line([h, tip], sw=1.4)
    det.line(arc, sw=0.6, extra=DASH)
    det.text((h[0] - 1.5, y0 + 5.0), 'D3 open', 8, anchor='end')
    det.text((sum(f['d4']) / 2, y1 - 4.0), f'D4: into the kitchen, {inch(gs.D4_GAP)} gap', 8, anchor='middle')
    t3 = f['t3']                                                    # overhead, both faces
    det.rect(t3['x0'], y1, t3['x1'], yb, fill='#efe3fb', stroke=gs.C_TR, sw=1.2, extra=DASH)
    det.leader((sum(f['d4']) / 2, yb), (sum(f['d4']) / 2, yb + 10),
               f'T-3 grille {inch(d.T3["w"])} x {inch(d.T3["h"])}, {fmt_fi(d.T3["z"])} AFF', col=gs.C_TR,
               anchor='middle')
    # machines: cabinet, pedestal front, door and drawer open
    for q, nm, sg, spec in ((dr, 'DRYER', 1, d.DRYER), (w, 'WASHER', -1, d.WASHER)):
        back = q['x0'] if sg > 0 else q['x1']
        det.rect(q['x0'], q['y0'], q['x1'], q['y1'], fill=BODY, stroke='#000', sw=1.2)
        px = back + sg * d.PEDESTAL['d']
        det.line([(px, q['y0']), (px, q['y1'])], stroke='#555', sw=0.7, extra=DASH)
        cx, cy = (q['x0'] + q['x1']) / 2, (q['y0'] + q['y1']) / 2
        det.text((cx, cy + 4.0), nm, 10, anchor='middle', weight='bold')
        det.text((cx, cy - 0.5), f'{inch(spec["w"])} x {inch(spec["d"])}', 8, anchor='middle')
        det.text((cx, cy - 4.5), 'on pedestal', 8, anchor='middle')
        link(det, spec['url'], q['x0'], q['y0'], q['x1'], q['y1'])
        front = q['x1'] if sg > 0 else q['x0']
        for key, extra, lab, dy in (('open', DASH, 'door open', 2.0), ('drawer', DOTS, 'drawer', -5.0)):
            e = back + sg * spec[key]
            det.line([(front, q['y0'] + 0.3), (e, q['y0'] + 0.3), (e, q['y1'] - 0.3),
                      (front, q['y1'] - 0.3)], stroke=C_OPEN, sw=0.8, extra=extra)
            det.text((e - sg * 0.8, cy + dy), lab, 8, anchor='end' if sg > 0 else 'start',
                     fill=C_OPEN)
    # T-1 overhead, the dryer duct and its core, the washer box, receptacles, switches
    t, r = f['xfer_x'], d.XFER['dia'] / 2
    for a in (t - r, t + r):
        det.line([(a, ya), (a, yb)], stroke=gs.C_TR, sw=0.9, extra=DASH)
    det.text((t + 0.6, ya - 3.0), f'T-1 6" duct, {fmt_fi(d.XFER["z"])} AFF', 8, fill=gs.C_TR)
    c, p = f['core'], f['port']
    det.rect(XS, c['y'] - c['d'] / 2, x0, c['y'] + c['d'] / 2, fill='#fff', stroke='#000', sw=0.8)
    det.poly([(dr['x0'], p['y'] - 2), (XS, c['y'] - 2), (XS, c['y'] + 2), (dr['x0'], p['y'] + 2)],
             fill=DUCT, stroke='#000', sw=0.7)
    det.poly([(XS, c['y'] - 4), (XS - 4, c['y'] - 3), (XS - 4, c['y'] + 3), (XS, c['y'] + 4)],
             fill=DUCT, stroke='#000', sw=0.8)
    b = f['box']
    det.rect(x1, b['y0'], x1 + b['depth'], b['y1'], fill='#dbe8fb', stroke=C_WTR, sw=1.0)
    det.leader((x1 + b['depth'] / 2, b['y1'] - 1), (x1 - 2, yb + 4), 'washer box', col=C_WTR, anchor='end')
    for (rx, ry), (nx, ny) in ((f['rec_d'], (0, 1)), (f['rec_w'], (-1, 0))):
        q = (rx + nx * 1.2, ry + ny * 1.2)
        det.poly([(q[0] - 1.2, q[1]), (q[0], q[1] + 1.2), (q[0] + 1.2, q[1]), (q[0], q[1] - 1.2)],
                 fill=C_EL, stroke=C_EL, sw=0.8)
    det.leader((f['rec_d'][0], y0 + 1.2), (f['rec_d'][0] + 9, lo - 2.0), 'receptacle 9-11 (240 V)',
               col=C_EL)
    det.leader((x1 - 1.2, f['rec_w'][1]), (x1 - 2, ya - 8), 'receptacle 12', col=C_EL, anchor='end')
    sx = kit.pts[0][0] + gs.SW_D4_S
    det.rect(sx - 2.5, y1 - 0.8, sx + 2.5, y1, fill=C_EL, stroke='none')
    det.leader((sx, y1 - 0.8), (sx - 3, y1 + 11), '$h $3a, 48" AFF', col=C_EL, anchor='end')
    # across: back, machine, aisle, machine, back
    yy = lo - 9.0
    for a, b_, lab in ((x0, dr['x0'], inch(dr['x0'] - x0)), (dr['x0'], dr['x1'], inch(d.DRYER['d'])),
                       (dr['x1'], w['x0'], inch(w['x0'] - dr['x1'])),
                       (w['x0'], w['x1'], inch(d.WASHER['d'])), (w['x1'], x1, inch(x1 - w['x1']))):
        det.dim((a, yy), (b_, yy), (0.0, 0.0), lab)
    for a in (x0, dr['x0'], dr['x1'], w['x0'], w['x1'], x1):
        det.line([(a, yy - 0.8), (a, y0)], stroke='#0b5d3b', sw=0.3, extra=DOTS)
    det.dim((x0, yy - 6.0), (x1, yy - 6.0), (0.0, 0.0), fmt_fi(x1 - x0))
    # along the W wall: the gaps beside each machine
    for q, x in ((dr, dr['x1'] - 3.0), (w, w['x0'] + 3.0)):
        for a, b_ in ((y0, q['y0']), (q['y1'], y1)):
            if b_ - a > 2:
                det.dim((x, a), (x, b_), (0.0, 0.0), inch(b_ - a))
    det.leader((dr['x0'] + 14, (dr['y1'] + y1) / 2), (dr['x0'] + 20, yb + 4), f'{inch(y1 - dr["y1"])} gap',
               col='#0b5d3b')
    det.leader((w['x1'] - 8, (y0 + w['y0']) / 2), (w['x1'] - 14, ya - 4), f'{inch(w["y0"] - y0)} gap',
               col='#0b5d3b', anchor='end')
    det.dim((h[0], y0 + 3.5), (w['x0'], y0 + 3.5), (0.0, 0.0), inch(w['x0'] - h[0]))
    det.leader((XS - 2, c['y']), (XS - 4, yb + 9), f'{inch(c["d"])} dryer core (details 3, 4)')
    return det


def elev_det(m: Model, f):
    """Detail 2: the room looking N, cut through both machines, 1:16."""
    det = gs.Det(16, Q=10)
    w, dr, x0, x1, c, p, b = (f[k] for k in ('washer', 'dryer', 'x0', 'x1', 'core', 'port', 'box'))
    H, E = 104.0, x1 + f['hall'].t
    det.line([(XS - 6, -d.FF_GRADE), (XS, -d.FF_GRADE)], sw=1.4)
    det.text((XS - 6, -d.FF_GRADE - 4.0), 'grade', 8)
    det.rect(XS, -4.0, E, 0.0, fill=BLOCK, stroke='#000', sw=0.8)
    for a, b_, col in ((XS, -d.INSUL_T, EIFS), (-d.INSUL_T, 0.0, FOAM), (0.0, d.W_IN, BLOCK),
                       *([(d.W_IN, x0, SKIM)] if d.INT_SKIM else [])):
        det.rect(a, 0.0, b_, H, fill=col, stroke='#555', sw=0.5)
    for k in range(1, int(H // 8)):
        det.line([(0.0, 8.0 * k), (d.W_IN, 8.0 * k)], stroke='#555', sw=0.5)
        if k % 2:                                                 # ladder wire
            det.line([(1.0, 8.0 * k), (d.W_IN - 1.0, 8.0 * k)], stroke='#000', sw=1.6)
    det.rect(x1, 0.0, E, H, fill=WOOD, stroke='#000', sw=0.8)
    # D4 beyond: its opening, header, leaf hung off the floor, the light on the header, T-3
    (j0, j1), cx = f['d4'], sum(f['d4']) / 2
    det.rect(j0, 0.0, j1, DOOR_RO_H, fill='none', stroke='#999', sw=0.7, extra=DASH)
    det.rect(j0 - 1.5, DOOR_RO_H, j1 + 1.5, DOOR_RO_H + HEADER_D, fill='none', stroke='#999', sw=0.7,
             extra=DOTS)
    det.text((j1 + 3.0, DOOR_RO_H + 3.0), 'header', 8, fill='#777')
    det.rect(cx - f['leaf'] / 2, gs.D4_GAP, cx + f['leaf'] / 2, gs.D4_GAP + 80.0, fill='none', stroke='#555',
             sw=0.9)
    det.leader((cx + 10, gs.D4_GAP / 2), (cx + 8, -9.0), f'{inch(gs.D4_GAP)} gap under D4', col=gs.C_TR)
    det.text((cx, 62.0), 'D4 beyond', 8, anchor='middle', fill='#777')
    det.rect(cx - 4, d.LH_D4_Z - 2.5, cx + 4, d.LH_D4_Z + 2.5, fill='#fff3c4', stroke='#7a5200', sw=1.0)
    det.text((cx - 6, d.LH_D4_Z - 1.5), 'Lh', 8, anchor='end', fill='#7a5200')
    t3 = f['t3']
    det.rect(t3['x0'], t3['z0'], t3['x1'], t3['z1'], fill='#efe3fb', stroke=gs.C_TR, sw=1.4)
    for k in range(1, int(d.T3['h'])):
        det.line([(t3['x0'] + 0.6, t3['z0'] + k), (t3['x1'] - 0.6, t3['z0'] + k)], stroke=gs.C_TR, sw=0.6)
    det.text((t3['x1'] + 3.0, t3['z0'] + 2.0),
             f'T-3 {inch(d.T3["w"])} x {inch(d.T3["h"])}, centre {fmt_fi(d.T3["z"])}', 8, fill=gs.C_TR)
    # washer box, supply and drain
    det.rect(x1, b['z0'], x1 + b['depth'], b['z1'], fill='#dbe8fb', stroke=C_WTR, sw=1.0)
    det.line([(x1, b['z0'] + 3), (w['x1'] + 1.5, b['z0'] + 3), (w['x1'] + 1.5, 20.0), (w['x1'], 20.0)],
             stroke=C_WTR, sw=1.0)
    # machines on their pedestals
    ph = d.PEDESTAL['h']
    for q, spec, sg, nm in ((dr, d.DRYER, 1, 'DRYER'), (w, d.WASHER, -1, 'WASHER')):
        back = q['x0'] if sg > 0 else q['x1']
        front = q['x1'] if sg > 0 else q['x0']
        px = back + sg * d.PEDESTAL['d']
        det.rect(min(back, px), 0.0, max(back, px), ph, fill=PED, stroke='#000', sw=1.0)
        det.rect(q['x0'], ph, q['x1'], q['h'], fill=BODY, stroke='#000', sw=1.2)
        cx = (q['x0'] + q['x1']) / 2
        link(det, spec['url'], q['x0'], 0.0, q['x1'], q['h'])
        det.text((cx, ph + 22), nm, 10, anchor='middle', weight='bold')
        det.text((cx, ph + 16), spec['model'], 8, anchor='middle')
        det.text((cx, ph / 2 - 1.5), d.PEDESTAL['model'], 8, anchor='middle')
        # door and drawer at their open reach
        for key, z0, z1, extra in (('open', ph + 2, q['h'] - 6, DASH), ('drawer', 2.0, ph - 1.5, DOTS)):
            e = back + sg * spec[key]
            det.line([(front if key == 'open' else px, z0), (e, z0), (e, z1),
                      (front if key == 'open' else px, z1)], stroke=C_OPEN, sw=0.8, extra=extra)
    det.text((dr['x1'] + 2, q['h'] - 4), 'door open', 8, fill=C_OPEN)
    det.text((dr['x1'] + 16, 4.0), 'drawer open', 8, fill=C_OPEN)
    # duct: port to hood, falling outward
    det.rect(XS, c['z'] - c['d'] / 2, x0, c['z'] + c['d'] / 2, fill='#fff', stroke='#000', sw=0.8)
    det.poly([(dr['x0'], p['z'] - 2), (XS, c['z'] - 2), (XS, c['z'] + 2), (dr['x0'], p['z'] + 2)],
             fill=DUCT, stroke='#000', sw=0.7)
    det.poly([(XS, c['z'] + 3), (XS - 4.5, c['z'] - 2), (XS - 4.5, c['z'] - 4), (XS, c['z'] - 3)],
             fill=DUCT, stroke='#000', sw=0.8)
    det.text((XS - 5.0, c['z'] + 6), 'hood', 8, anchor='middle')
    # T-1 over the dryer, LG's 18"
    t, r, z = f['xfer_x'], d.XFER['dia'] / 2, d.XFER['z']
    det.poly([(t + r * a, z + r * b_) for a, b_ in ((1, 0), (.7, .7), (0, 1), (-.7, .7), (-1, 0),
                                                    (-.7, -.7), (0, -1), (.7, -.7))],
             fill='#efe3fb', stroke=gs.C_TR, sw=1.2)
    det.text((t - r, z - r - 4.5), f'T-1 duct, {fmt_fi(z)}', 8, fill=gs.C_TR)
    zs = dr['h'] + d.DRYER['min']['over']
    det.line([(dr['x0'], zs), (dr['x1'], zs)], stroke=C_OPEN, sw=0.8, extra=DASH)
    det.text((dr['x1'] + 2, zs - 1.5), f'LG: {inch(d.DRYER["min"]["over"])} clear over the dryer', 8,
             fill=C_OPEN)
    det.dim((dr['x0'] + 4, dr['h']), (dr['x0'] + 4, z - r), (0.0, 0.0), inch(z - r - dr['h']))
    # heights: dryer side (left), washer side (right)
    for off_, z1 in ((-5.0, ph), (-10.0, dr['h']), (-15.0, z)):
        det.dim((XS, 0.0), (XS, z1), (off_, 0.0), fmt_fi(z1) if z1 >= 24 else inch(z1))
    for off_, z1 in ((4.0, b['z0']), (9.0, b['z1'])):
        det.dim((E, 0.0), (E, z1), (off_, 0.0), inch(z1))
    det.text(((x0 + x1) / 2, H + 2), f'ceiling {fmt_fi(m.tie_top((x0, 128.0)))} here, rising to the N', 8,
             anchor='middle', fill='#555')
    return det


def duct_det(m: Model, f):
    """Detail 3: a cut through the duct, looking N, 1:12."""
    det = gs.Det(12, Q=10)
    c, p, dr, x0 = f['core'], f['port'], f['dryer'], f['x0']
    E, H = dr['x0'] + 6.0, 34.0
    det.line([(XS - 6, -d.FF_GRADE), (XS, -d.FF_GRADE)], sw=1.4)
    det.rect(XS, -4.0, E, 0.0, fill=BLOCK, stroke='#000', sw=0.8)
    shell = 1.25
    det.rect(XS, 0.0, -d.INSUL_T, H, fill=EIFS, stroke='#555', sw=0.5)
    det.rect(-d.INSUL_T, 0.0, 0.0, H, fill=FOAM, stroke='#555', sw=0.5)
    if d.INT_SKIM:
        det.rect(d.W_IN, 0.0, x0, H, fill=SKIM, stroke='#555', sw=0.5)
    det.rect(shell, 0.0, d.W_IN - shell, H, fill='#f4f4f4', stroke='#999', sw=0.5)      # the cell
    for a in (0.0, d.W_IN - shell):
        det.rect(a, 0.0, a + shell, H, fill=BLOCK, stroke='#000', sw=0.8)
        for k in range(1, 5):
            det.rect(a, 8.0 * k - 0.375, a + shell, 8.0 * k, fill='#8a8a8a', stroke='none')
    for k in (1, 3):
        for a in (shell / 2, d.W_IN - shell / 2):
            det.rect(a - 0.2, 8.0 * k - 0.3, a + 0.2, 8.0 * k - 0.08, fill='#000', stroke='#000', sw=0.8)
    det.rect(XS, c['z'] - c['d'] / 2, x0, c['z'] + c['d'] / 2, fill='#fff', stroke='#000', sw=1.0)
    # dryer back on its pedestal (broken off)
    det.rect(dr['x0'], 0.0, E, d.PEDESTAL['h'], fill=PED, stroke='#000', sw=0.8)
    det.rect(dr['x0'], d.PEDESTAL['h'], E, H - 6, fill=BODY, stroke='#000', sw=1.0)
    det.text((dr['x0'] + 0.6, d.PEDESTAL['h'] + 1.0), 'dryer', 8)
    link(det, d.DRYER['url'], dr['x0'], 0.0, E, H - 6)
    det.poly([(dr['x0'], p['z'] - 2), (XS, c['z'] - 2), (XS, c['z'] + 2), (dr['x0'], p['z'] + 2)],
             fill=DUCT, stroke='#000', sw=0.9)
    det.poly([(XS, c['z'] + 3.2), (XS - 4.5, c['z'] - 1.5), (XS - 4.5, c['z'] - 3.8), (XS, c['z'] - 3.2)],
             fill=DUCT, stroke='#000', sw=0.9)
    for q, z, s in (((shell / 2, 24.0), 32.0, 'ladder wire at 8", 24"'),
                    ((-0.75, c['z'] + c['d'] / 2), 27.0, f'{inch(c["d"])} core, sealed'),
                    ((10.5, p['z'] + 2), 22.0, '4" rigid metal'),
                    ((XS - 3.5, c['z'] - 3.3), 6.0, 'hood + damper')):
        det.leader(q, (E + 2, z), s)
    det.dim((x0, 34.5), (dr['x0'], 34.5), (0.0, 0.0), inch(dr['x0'] - x0))
    det.dim((XS, 0.0), (XS, c['z']), (-7.0, 0.0), inch(c['z']))
    det.text((E + 2, 15.0), f'port {inch(p["z"])} AFF,', 8)
    det.text((E + 2, 11.5), f'core {inch(c["z"])}', 8)
    return det


def wall_det(m: Model, f):
    """Detail 4: the W wall from inside (N at right): the core in one block cell, 1:12."""
    det = gs.Det(12, Q=10)
    c, p, dr = f['core'], f['port'], f['dryer']
    lo, hi, H = f['y0'] - 2.0, f['y1'] + 6.0, 40.0
    for z0 in range(0, int(H), 8):
        for pc in m.course_pieces('W', z0):
            for u in pc.units:
                a, b = max(u.b0, lo), min(u.b1, hi)
                if b - a > 0.2:
                    det.rect(a, z0, b, z0 + 7.625, fill='#f1f1f1', stroke='#555', sw=0.8)
    for k in range(int((lo - 4) // 8) + 1, int((hi - 4) // 8) + 1):
        s = 4.0 + 8.0 * k                                          # cells: 5.2" between webs
        if lo < s - 2.6 and s + 2.6 < hi:
            det.rect(s - 2.6, 0.0, s + 2.6, H - 0.375, fill='none', stroke='#999', sw=0.5, extra=DOTS)
    for k in (1, 3):
        det.line([(lo, 8.0 * k - 0.2), (hi, 8.0 * k - 0.2)], stroke='#000', sw=2.6)
    det.rect(dr['y0'], 0.0, dr['y1'], H - 0.01, fill='none', stroke='#1d2b3c', sw=0.8, extra=DASH)
    det.line([(dr['y0'], d.PEDESTAL['h']), (dr['y1'], d.PEDESTAL['h'])], stroke='#1d2b3c', sw=0.8, extra=DASH)
    det.text((dr['y0'] + 0.8, H - 4), 'dryer', 8)
    link(det, d.DRYER['url'], dr['y0'], d.PEDESTAL['h'], dr['y1'], H)
    for q, r, kw in ((c, c['d'] / 2, dict(fill='#fff', stroke='#000', sw=1.4)),
                     (p, 2.0, dict(fill='none', stroke=C_EL, sw=1.6, extra=DASH))):
        det.poly([(q['y'] + r * a, q['z'] + r * b) for a, b in
                  ((1, 0), (.92, .38), (.7, .7), (.38, .92), (0, 1), (-.38, .92), (-.7, .7), (-.92, .38),
                   (-1, 0), (-.92, -.38), (-.7, -.7), (-.38, -.92), (0, -1), (.38, -.92), (.7, -.7),
                   (.92, -.38))], **kw)
    det.rect(f['y1'], 0.0, hi, H, fill=WOOD, stroke='#000', sw=0.8)
    det.text((hi - 1.5, H / 2), 'kitchen wall', 8, anchor='middle', rot=90)
    det.dim((c['y'], H + 3), (f['y1'], H + 3), (0.0, 0.0), inch(f['y1'] - c['y']))
    det.line([(c['y'], c['z']), (c['y'], H + 4)], stroke='#0b5d3b', sw=0.4, extra=DOTS)
    det.dim((lo, 0.0), (lo, c['z']), (-4.0, 0.0), inch(c['z']))
    det.line([(lo - 4, c['z']), (c['y'], c['z'])], stroke='#0b5d3b', sw=0.4, extra=DOTS)
    det.text((lo, -5.0), f'core {inch(c["d"])}; port (red) {inch(c["y"] - p["y"])} S, {inch(p["z"] - c["z"])} up', 8)
    det.text((lo, -9.0), 'heavy joints: ladder wire', 8)
    return det


def write_laundry(m: Model, doc, sheet_of):
    """A-402: laundry plan, elevation, dryer duct."""
    f = facts(m)
    rows, nums = clearance_rows(f)
    assert all(got >= least - 1e-6 for _, least, got in nums), nums
    sh = new_sheet(doc, gs.fields('A-402', sheet_of, 'LAUNDRY', 'Washer, dryer, dryer duct', scale='As noted',
                                  file='cmu2/gen_laundry.py'), notes=[
        ('MACHINES (LG)', [
            f'Washer {d.WASHER["model"]}: {inch(d.WASHER["w"])} W x {inch(d.WASHER["h"])} H x '
            f'{inch(d.WASHER["d"])} D, 217 lb, 120 V.',
            f'Dryer {d.DRYER["model"]} (electric): {inch(d.DRYER["w"])} W x {inch(d.DRYER["h"])} H x '
            f'{inch(d.DRYER["d"])} D, 240 V, 30 A.',
            f'Each on a {d.PEDESTAL["model"]} pedestal, {inch(d.PEDESTAL["h"])} high, the machine\'s own '
            f'feet fully in: tops {fmt_fi(f["dryer"]["h"])} AFF. In the PDF, click a machine for its page.',
            'Dryer door: hinge it on its S side (left, from the front).']),
        ('DRYER DUCT', [
            '4" rigid smooth metal, straight from the port to the hood, about '
            f'{f["dryer"]["x0"] - XS:.0f}". No screws into the airway, no screen.',
            f'Core {inch(f["core"]["d"])} through one block cell, {inch(f["y1"] - f["core"]["y"])} S of the '
            f'kitchen wall face ({fmt_fi(sum(m.op_s["DRYER-VENT"]) / 2)} along W) and {inch(f["core"]["z"])} AFF. '
            'It cuts no web or block end. Ladder wire in the joints at 8", 24", 40" (S-301).',
            'The port position is estimated (LG gives none): MEASURE THE DELIVERED DRYER BEFORE CORING.']),
        ('ROOM', [
            f'D3 open stands {inch(f["washer"]["x0"] - f["swing"][0][0])} in front of the washer: close it to load.',
            'MAKEUP AIR (FBC-R 9th Ed. M1502.6.1, LG): T-3 over D4, a grille on each face of the wall, the '
            f'bay open between, {d.LAUNDRY_VENT_MIN["high"]:g} sq in free at least each. D4 hung '
            f'{inch(gs.D4_GAP)} off the floor, no threshold. Block neither.',
            f'Lh over D4: on the header, centre {fmt_fi(d.LH_D4_Z)} AFF, under T-3.'])])
    pen, dr = sh['pen'], sh['draw']
    for spec in (d.WASHER, d.DRYER):                         # their model names in the notes
        assert link_words(sh['page'], [re.escape(spec['model'])], spec['url'])
    split, right = dr.y0 + dr.height * 0.40, dr.x0 + dr.width * 0.63
    cols = ('CLEARANCE', 'MINIMUM', 'AS DRAWN')
    w, h = table_block(pen, right, dr.y0 + 10 * U, 'CLEARANCES', cols, rows, size=8)
    top = dr.y0 + 10 * U + h + 30 * U                       # the two details, under the table
    assert w <= dr.x1 - right - 2 * U and top < dr.y0 + dr.height * 0.35, (w, h)
    gs.place_det(sh, plan_det(m, f), fitz.Rect(dr.x0 + 6 * U, dr.y0 + 8 * U, right - 6 * U, split),
                 '1  PLAN', '1:16 on ANSI C (3/4" = 1\'-0")', align='top', halign='left')
    gs.place_det(sh, elev_det(m, f), fitz.Rect(dr.x0 + 6 * U, split + 8 * U, right, dr.y1 - 6 * U),
                 '2  LOOKING N (N WALL BEYOND)', '1:16 on ANSI C (3/4" = 1\'-0")', align='top', halign='left')
    mid = top + (dr.y1 - top) * 0.47
    gs.place_det(sh, duct_det(m, f), fitz.Rect(right, top, dr.x1 - 6 * U, mid),
                 '3  DRYER DUCT, CUT LOOKING N', '1:12 on ANSI C (1" = 1\'-0")', align='top')
    gs.place_det(sh, wall_det(m, f), fitz.Rect(right, mid + 16 * U, dr.x1 - 6 * U, dr.y1 - 6 * U),
                 '4  W WALL FROM INSIDE', '1:12 on ANSI C (1" = 1\'-0")', align='top')
    return sh
