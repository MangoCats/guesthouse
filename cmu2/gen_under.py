"""P-104, everything under the slab, with the position and level of every pipe (owner's sheet review G21, 2026-12-27)."""
import math

import fitz

import design as d
import gen_sheets as gs
from cmu2_model import Model, add, fmt_fi
from titleblock import U, new_sheet, notes_block, table_block

FILE = 'cmu2/gen_under.py'
R3, R2 = 1.55, 1.03                 # centre to inside bottom: 3" and 2" Schedule 40, in.
# On P-104 and P-102, and shorter on C-101 (owner, 2026-12-27)
NOT_FINAL = ('The drains are drawn for the design as it is now. Their route and levels may be revised until the level of the '
             'drainfield\'s base is set (C-101).')
# tag offsets on the plan, in.
TAG = {'1': (14, -10), '2': (-8, -13), '3': (-15, -6), '4': (-13, 6), '5': (-13, 0), '6': (12, 8), '7': (10, 10),
       '8': (-15, -5), '9': (14, -4), '10': (-8, -14), '11': (15, 11), '12': (-3, 17), '13': (-14, 13), '14': (-13, 10),
       '15': (0, -13), '16': (13, 8), '17': (-13, -9), '18': (13, 5), '19': (13, 0),
       'W1': (13, -9), 'W2': (13, 9), 'W3': (15, 9), 'W4': (14, -14), 'S1': (-8, 14),
       'D1': (14, 4), 'D2': (15, 5), 'D3': (15, 5), 'E1': (12, 11), 'E2': (-10, 13), 'E3': (14, -9)}


def drain_points(m: Model):
    """[(no, what, size, (E, N), inside bottom below FF)]: each riser, bend, joint and
    cleanout of the drains, from the upstream end."""
    f = gs.dwv_facts(m)
    r, b = f['routes'], f['routes']['br']
    n, ln = r['main'], gs.pline_len
    up = lambda pts, s=gs.DWV_SLOPE: ln(pts) / 12 * s
    inv = lambda p, i: gs.DWV_INV0 + ln(n[:i + 1] + [p]) / 12 * gs.DWV_MAIN_SLOPE        # p on the main past point i
    lav, wc, sh, kit, v3 = b['lav_mb'], b['wc_hb'], b['shower'], b['kitchen'], b['v3']
    on = lambda i, pts: inv(pts[-1], i) - R3 + R2                    # a 2" branch joins center to center
    co = r['co']
    return [
        ('1', 'Master bath toilet', '3"', n[0], gs.DWV_INV0),
        ('2', 'bend, 22-1/2 degrees', '3"', n[1], inv(n[1], 0)),
        ('3', 'Master bath sink', '2"', lav[0], on(1, lav) - up(lav)),
        ('4', 'sink joins the main', '2"', lav[2], on(1, lav)),
        ('5', 'bend, 45 degrees', '3"', n[2], inv(n[2], 1)),
        ('6', 'CO-3, up to the floor', '3"', co['CO-3'], inv(co['CO-3'], 2)),
        ('7', 'bend, 90 degrees', '3"', n[3], inv(n[3], 2)),
        ('8', 'Shower trap, its outlet', '2"', sh[0], on(3, sh) - up(sh)),
        ('9', 'Vent V1', '2"', sh[2], on(3, sh) - up(sh[2:])),
        ('10', 'shower joins the main', '2"', sh[-1], on(3, sh)),
        ('11', 'Half bath toilet', '3"', wc[0], inv(wc[-1], 3) - up(wc)),
        ('12', 'toilet drain, bend', '3"', wc[1], inv(wc[-1], 3) - up(wc[1:])),
        ('13', 'toilet joins the main', '3"', wc[-1], inv(wc[-1], 3)),
        ('14', 'Washer, half bath sink, V3', '2"', v3[0], on(3, v3) - up(v3)),
        ('15', 'CO-2, up to the floor', '3"', co['CO-2'], inv(co['CO-2'], 3)),
        ('16', 'Kitchen sink', '2"', kit[0], inv(n[4], 3) - up(kit)),
        ('17', 'bend, 90; kitchen joins', '3"', n[4], inv(n[4], 3)),
        ('18', 'S block face (KO1)', '3"', (n[4][0], 0.0), inv((n[4][0], 0.0), 4)),
        ('19', 'CO-1; 4" sewer from here', '3"', co['CO-1'], inv(co['CO-1'], 4))]


def other_points(m: Model):
    """[(no, what, (E, N), level)]: water, condensate, data and power under the slab."""
    import gen_struct as st
    p, L = gs.plumb_points(m)[0], gs.plumb_lines(m)
    data, el, ls = gs.data_service(m)['pts'], gs.elec_service(m)['pts'], gs.ls_routes(m)
    z = {h['what']: gs.fin(round(-h['z'] * 2) / 2) for h in st.foundation_kos(m)}
    hot = L['slab'][0]
    return [
        ('W1', 'Water service 1", bend', p['svc_j'], z['1" water service']),
        ('W2', 'Water service, riser', p['shutoff'], 'rises'),
        ('W3', 'Hot, return, cold: down', hot[0], 'under the slab'),
        ('W4', 'Hot, return, cold: up', hot[-1], 'rises'),
        ('S1', 'Condensate 1/2", to 8', ls['ag'], 'under the slab'),
        ('D1', 'Data 1-1/2", slab edge', gs.add(data[1], (0, 0)), z['data conduit, 1-1/2"']),
        ('D2', 'Data, bend', data[2], 'rising to D3'),
        ('D3', 'Data, riser', data[3], z['data conduit, up into P-HB-E']),
        ('E1', 'Feeder, slab edge', el[1], z['electric feeder']),
        ('E2', 'Feeder, bend', el[2], 'rising to E3'),
        ('E3', 'Feeder, riser', el[3], z['feeder, up into the panel'])]


def crossing(m: Model):
    """Free height between the 4" slab and the toilet's 3" drain where the hot line crosses it, in."""
    (ax, ay), (bx, by) = gs.dwv_routes(m)['main'][1:3]
    (cx, cy), (ex, ey) = gs.plumb_lines(m)['slab'][0][:2]
    (rx, ry), (sx, sy) = (bx - ax, by - ay), (ex - cx, ey - cy)
    den = rx * sy - ry * sx
    t, u = ((cx - ax) * sy - (cy - ay) * sx) / den, ((cx - ax) * ry - (cy - ay) * rx) / den
    assert 0 < t < 1 and 0 < u < 1, (t, u)
    p = (ax + t * rx, ay + t * ry)
    run = gs.pline_len(gs.dwv_routes(m)['main'][:2] + [p])
    return gs.DWV_INV0 + run / 12 * gs.DWV_MAIN_SLOPE - R3 - 3.5 / 2 - gs.SLAB_T


def write_under_slab(m: Model, doc, sheet_of):
    f = gs.dwv_facts(m)
    r, L = f['routes'], gs.plumb_lines(m)
    v = gs.plan_base(m, label_at={'BEDROOM': (372, 128, 30), 'OFFICE': (80, 44), 'KITCHEN': (110, 262), 'LAUNDRY': (82, 140),
                                  'HALF BATH': (168, 113), 'MASTER BATH': (292, 30)})
    line = 'stroke-linejoin="round"'
    v.pline(r['main'][:-1], stroke=gs.C_DWV, sw=3.0, extra=line)
    v.pline(r['main'][-2:], stroke=gs.C_DWV, sw=3.0, extra='stroke-dasharray="9 3"')
    for k, pl in r['br'].items():
        v.pline(pl, stroke=gs.C_DWV, sw=3.0 if k == 'wc_hb' else 2.0, extra=line)
    p = gs.plumb_points(m)[0]
    v.pline([p['svc'], p['svc_j'], p['shutoff']], stroke=gs.C_CW, sw=2.0, extra=line)
    for pl, col in zip(L['slab'], (gs.C_HW, gs.C_RC, gs.C_CW)):
        v.pline(pl, stroke=col, sw=1.4, extra=line)
    ls = gs.ls_routes(m)
    v.pline([ls['ag'], r['trap']], stroke=gs.C_SA, sw=1.2, extra='stroke-dasharray="3 2"')
    v.pline(gs.data_service(m)['pts'], stroke=gs.C_DATA, sw=1.6, extra='stroke-dasharray="7 2 1.5 2"')
    v.pline(gs.elec_service(m)['pts'], stroke=gs.C_EL, sw=1.6, extra='stroke-dasharray="7 3"')
    drains, others = drain_points(m), other_points(m)
    cols = {'W': gs.C_CW, 'S': gs.C_SA, 'D': gs.C_DATA, 'E': gs.C_EL}
    for no, at in [(q[0], q[3]) for q in drains] + [(q[0], q[2]) for q in others]:
        c, q = cols.get(no[0], gs.C_DWV), add(at, TAG[no])
        v.pline([at, q], stroke=c, sw=0.7)
        v.add(f'<circle cx="{v.X(at[0]):.2f}" cy="{v.Y(at[1]):.2f}" r="{1.5 * gs.S:.2f}" fill="#fff" stroke="{c}" stroke-width="1.2"/>')
        dx = 0.0 if abs(TAG[no][0]) < 9 else math.copysign(1.0, TAG[no][0])
        v.text((q[0] + dx, q[1]), no, size=gs.PX8 + 1, fill=c, weight='bold', halo=True,
               anchor='middle' if not dx else 'start' if dx > 0 else 'end', dy=gs.PX8 * (0.35 if dx else 0.9 if TAG[no][1] < 0 else -0.1))
    # the two long legs, off the block faces
    for a, b, t in (((0.0, 74.0), (gs.DWV_MAIN_X, 74.0), (30.0, 74.0)), ((96.0, 0.0), (96.0, gs.DWV_MAIN_Y), (99.0, 74.0))):
        v.pline([a, b], stroke='#0b5d3b', sw=0.8)
        for q in (a, b):
            v.pline([add(q, (-1.6, -1.6)), add(q, (1.6, 1.6))], stroke='#0b5d3b', sw=1.2)
        v.text(t, fmt_fi(math.dist(a, b)), size=gs.PX8 + 1, fill='#0b5d3b', weight='bold', halo=True, anchor='start', dy=gs.PX8 * 0.35)
    v.pline([(0, 0), (-10, 0)], stroke='#c00', sw=0.8)
    v.text((-11, 0), 'K19', size=gs.PX8 + 1, fill='#c00', weight='bold', anchor='end', dy=gs.PX8 * 0.35)
    sh = new_sheet(doc, gs.fields('P-104', sheet_of, 'UNDER THE SLAB', 'Pipes and conduits: positions and levels', file=FILE), notes=[
        ('NOT FINAL', [NOT_FINAL, 'LAY NO DRAIN AND POUR NO SLAB BEFORE THE OWNER CONFIRMS THIS SHEET.']),
        ('SETTING OUT', [
            'E and N: from K19, the SW corner of the block (S-101), to the center of the pipe. Minus N: south of K19.',
            'Drains: the level is the INSIDE BOTTOM of the pipe, below the finished floor. Others: the center.',
            'RISERS come up inside the walls and cabinets: 3 in the sink\'s pedestal, 9 and W3 in P-MB-N, 14 in P-HALL-E, 16 in the sink '
            'cabinet, W2 in P-MB-N, D3 in P-HB-E, E3 in P-LV-BR.',
            f'Main {gs.fin(gs.DWV_MAIN_SLOPE)} per ft, branches {gs.fin(gs.DWV_SLOPE)} per ft.',
            'The slab is the finished floor. A pipe that misses its wall means cutting polished concrete: string the inside walls '
            '(A-104) over the pipes and measure every riser again before the pour. Brace the risers and cap them.'])])
    assert not sh['overflow'], sh['overflow']
    pen, dr = sh['pen'], sh['draw']
    g = 8 * U
    at = lambda q: (fmt_fi(round(q[0] * 2) / 2), fmt_fi(round(q[1] * 2) / 2))
    rows = [(no, w, s, *at(q), gs.fin(round(z * 4) / 4)) for no, w, s, q, z in drains]
    w1, h1 = table_block(pen, dr.x0 + g, dr.y0 + g, 'DRAINS, FROM THE FAR END', ('NO.', 'WHAT', 'SIZE', 'E', 'N', 'BELOW FF'), rows,
                         spacing=1.3)
    w2, h2 = table_block(pen, dr.x0 + 2 * g + w1, dr.y0 + g, 'WATER, CONDENSATE, DATA, POWER', ('NO.', 'WHAT', 'E', 'N', 'BELOW FF'),
                         [(no, w, *at(q), z) for no, w, q, z in others], spacing=1.3)
    assert 2 * g + w1 + w2 <= dr.width - g, (w1, w2, dr.width)
    rest = notes_block(pen, fitz.Rect(dr.x0 + 2 * g + w1, dr.y0 + g + h2 + 12 * U, dr.x1 - g, dr.y0 + 2 * g + h1), [
        ('WATER LINES', [
            'W3 (hot, in the middle) to W4: in sleeves with their foam (P-101), no joints. They cross the toilet\'s 3" drain, with only '
            f'about {gs.fin(math.floor(crossing(m)))} between it and the slab: agree with the plumber how, over it or sleeved under it.']),
        ('ELSEWHERE', [
            'Vents, cleanouts, the test before the pour: P-102. Sleeves and steel: S-102. Trap pit: A-501. '
            'Water: P-101. Condensate: M-102. Power: E-101. Data: E-103.'])], cols=2)
    assert not rest, rest
    gs.place_plan(sh, v, rect=fitz.Rect(dr.x0 + g, dr.y0 + 2 * g + max(h1, h2), dr.x1 - g, dr.y1 - g))
    return sh
