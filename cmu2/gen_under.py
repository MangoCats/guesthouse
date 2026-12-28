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
TAG = {'1': (14, -10), '2': (-8, -13), '3': (-15, -6), '4': (-13, 10), '5': (-13, 0), '6': (12, 8), '7': (10, 10),
       '8': (-15, -5), '9': (14, -4), '10': (-8, -14), '11': (15, 11), '12': (-3, 17), '13': (-14, 13), '14': (-13, 10),
       '15': (0, -13), '16': (13, 8), '17': (-13, -9), '18': (13, 5), '19': (13, 0),
       'WP1': (13, -9), 'WP2': (13, 9), 'WP3': (15, 9), 'WP4': (14, -14), 'CD1': (14, 5),
       'DP1': (14, 4), 'DP2': (15, 5), 'DP3': (15, 9), 'FP1': (12, 11), 'FP2': (12, -11), 'FP3': (14, -9)}
SLAB_CONDUIT_Z = 5.5                # small conduits: centre below FF, just under the 4" slab
RISE_N = 5.1                        # and where they rise in a block cell: off the outside block face, past the edge's outer bar
SLEEVE_R, CROSS_CLEAR = 1.75, 1.0   # the hot, return and cold lines' 3" sleeves; their clear space under the toilet's drain


SMALL_TAG = {('K-A', 'N'): (-3, 12, 'middle'), ('switches', 'N'): (4, 12, 'start'), ('16', 'NB'): (-8, 0, 'end'), ('26', 'NB'): (-8, 0, 'end'),
             ('alarm', 'NB'): (-8, 0, 'end'), ('16', 'B'): (0, 14, 'middle'), ('26', 'OE'): (9, -5, 'start'), ('Xg', 'OE'): (9, 4, 'start'),
             ('14', 'BD'): (-8, -9, 'end'), ('Lj', 'BD'): (-13, -12, 'end')}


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
        ('WP1', 'Water service 1", bend', p['svc_j'], z['1" water service']),
        ('WP2', 'Water service, riser', p['shutoff'], 'rises'),
        ('WP3', 'Hot, return, cold: down', hot[0], gs.fin(sleeve_z(m))),
        ('WP4', 'Hot, return, cold: up', hot[-1], 'rises'),
        ('CD1', 'Condensate 1/2", falls to 8', ls['ag'], gs.fin(8.0)),
        ('DP1', 'Data 1-1/2", slab edge', gs.add(data[1], (0, 0)), z['data conduit, 1-1/2"']),
        ('DP2', 'Data, bend', data[2], 'rising to DP3'),
        ('DP3', 'Data, riser', data[3], z['data conduit, up into P-HB-E']),
        ('FP1', 'Feeder, slab edge', el[1], z['electric feeder']),
        ('FP2', 'Feeder, bend', el[2], 'rising to FP3'),
        ('FP3', 'Feeder, riser', el[3], z['feeder, up into the panel'])]


def conduits(m: Model):
    """The small power conduits under the slab, one for each box in a block wall that is wired from below (gen_struct.WIRE_FROM):
    dicts with tag, size, wall (where it starts), start (E, N), pts (its route), end (E, N: in its box's own cell),
    footing (it passes under the bearing footing)."""
    import gen_struct as st
    lv, mb = gs.gf.part_by_id('P-LV-BR'), gs.gf.part_by_id('P-MB-N')
    todo = {(q['tag'], q['run']): q for q in st.boxes(m) if st.wire_from(q) == 'slab'}
    up = lambda run, s: m.pt(run, s, RISE_N)
    out = []

    def put(tag, run, wall, a, via, s=None, size='3/4"'):
        q = todo.pop((tag, run))
        end = up(run, q['s'] if s is None else s)
        out.append(dict(tag=tag, run=run, size=size, wall=wall, start=a, end=end, pts=[a, *via(end), end],
                        footing=wall == 'P-LV-BR'))
    wh = gs.gf.part_by_id('P-WH').pts[0][1]
    for tag, x, y, size in (('K-A', 32.0, 307.0, '3/4"'), ('switches', 30.0, 305.0, '1"')):
        put(tag, 'N', 'P-WH', (x, wh), lambda e, x=x, y=y: [(x, y), (e[0], y)], size=size)
    nl = gs.gf.side_normal(gs.gf.part_at(lv, 0.0)[1], 'L')
    for tag, run, s, cell, x in (('16', 'NB', 46.8, None, 219.0), ('26', 'NB', 48.2, None, 221.0), ('alarm', 'NB', 49.6, 28.0, 223.0),
                                 ('16', 'B', 51.0, None, None)):
        a = gs.gf.part_at(lv, s)[0]
        if x is None:
            put(tag, run, 'P-LV-BR', a, lambda e, a=a: [add(a, nl, (e[0] - a[0]) / nl[0])])
        else:
            put(tag, run, 'P-LV-BR', a, lambda e, a=a, x=x: [add(a, nl, 14.0), (x, 325.0), (x, e[1])], s=cell)
    yo = gs.gf.part_by_id('P-OFF-N').pts[0][1]
    for tag, x, s in (('26', 112.0, 61.1), ('Xg', 114.0, 58.9)):          # both in one cell of OE
        put(tag, 'OE', 'P-OFF-N', (x, yo), lambda e, x=x: [(x, e[1])], s=s)
    q = todo['14', 'BD']                                     # from $j $k's stud bay
    put('14', 'BD', 'P-MB-N', add(d.MB_CORNER, d._L2U, d.MB_DOOR[1] + 6.7), lambda e, s=q['s']: [m.pt('BD', s, 40.0)])
    # Lj: beside it, round the sink's pipes (they rise at MB_PED_S), past CO-3
    put('Lj', 'BD', 'P-MB-N', add(d.MB_CORNER, d._L2U, d.MB_DOOR[1] + 5.0), lambda e: [m.pt('BD', 56.0, 43.0), m.pt('BD', 73.0, 24.0)])
    assert not todo, todo
    return out


def sleeve_z(m: Model):
    """Center of the hot, return and cold lines' sleeves below FF: under the toilet's 3" drain, CROSS_CLEAR below it."""
    drain = crossing(m) + gs.SLAB_T + 3.5                       # outside bottom of the drain where they cross
    return math.ceil(2 * (drain + CROSS_CLEAR + SLEEVE_R)) / 2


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
                                  'HALF BATH': (168, 113), 'MASTER BATH': (292, 30), '(ext. notch)': (176, 12)})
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
    small = conduits(m)
    for q in small:
        v.pline(q['pts'], stroke=gs.C_EL, sw=0.9, extra='stroke-linejoin="round"')
        for p_, f_ in ((q['start'], gs.C_EL), (q['end'], '#fff')):
            v.add(f'<circle cx="{v.X(p_[0]):.2f}" cy="{v.Y(p_[1]):.2f}" r="{0.9 * gs.S:.2f}" fill="{f_}" stroke="{gs.C_EL}" stroke-width="0.9"/>')
    for i, q in enumerate(small):
        o = SMALL_TAG[q['tag'], q['run']]
        v.text(add(q['end'], o[:2]), q['tag'], size=gs.PX8, fill=gs.C_EL, weight='bold', halo=True, anchor=o[2], dy=gs.PX8 * 0.35)
    cols = {'W': gs.C_CW, 'C': gs.C_SA, 'D': gs.C_DATA, 'F': gs.C_EL}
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
            'RISERS come up inside the walls and cabinets: 3 and WP4 in the sink\'s pedestal, 9, WP2 and WP3 in P-MB-N, 14 in P-HALL-E, 16 in the sink '
            'cabinet, CD1 and DP3 in P-HB-E, FP3 in P-LV-BR.',
            f'Main {gs.fin(gs.DWV_MAIN_SLOPE)} per ft, branches {gs.fin(gs.DWV_SLOPE)} per ft.',
            'The slab is the finished floor. A pipe that misses its wall means cutting polished concrete: string the inside walls '
            '(A-104) over the pipes and measure every riser again before the pour. Brace the risers and cap them.'])])
    assert not sh['overflow'], sh['overflow']
    pen, dr = sh['pen'], sh['draw']
    g = 8 * U
    at = lambda q: (fmt_fi(round(q[0] * 2) / 2), fmt_fi(round(q[1] * 2) / 2))
    rows = [(no, w, s, *at(q), gs.fin(round(z * 4) / 4)) for no, w, s, q, z in drains]
    crow = [(q['tag'], q['run'], q['size'], q['wall'], *at(q['start']), *at(q['end'])) for q in small]
    w1, h1 = table_block(pen, dr.x0 + g, dr.y0 + g, 'DRAINS, FROM THE FAR END', ('NO.', 'WHAT', 'SIZE', 'E', 'N', 'BELOW FF'), rows,
                         spacing=1.3)
    x2, y2 = dr.x0 + 2 * g + w1, dr.y0 + g
    w2, h2 = table_block(pen, x2, y2, 'SMALL POWER CONDUITS, TO BOXES IN BLOCK WALLS',
                         ('BOX', 'WALL', 'SIZE', 'STARTS IN', 'E', 'N', 'RISES AT E', 'N'), crow, spacing=1.3)
    y3 = y2 + h2 + g
    w3, h3 = table_block(pen, x2, y3, 'WATER, CONDENSATE, DATA, POWER', ('NO.', 'WHAT', 'E', 'N', 'BELOW FF'),
                         [(no, w, *at(q), z) for no, w, q, z in others], spacing=1.3)
    assert w1 + max(w2, w3) + 3 * g <= dr.width, (w1, w2, w3, dr.width)
    # the notes stand in the corner that the plan's E wall leaves free
    rest = notes_block(pen, fitz.Rect(dr.x1 - 238 * U, y3 + h3 + 2 * g, dr.x1 - g, dr.y1 - g), [
        ('WATER LINES', [
            f'WP3 (hot, in the middle) to WP4: each in a 3" sleeve with its foam (P-101), no joints. They pass UNDER the toilet\'s 3" drain, '
            f'{gs.fin(CROSS_CLEAR)} clear: over it there are only {gs.fin(math.floor(crossing(m)))} below the slab. Lay them first.']),
        ('SMALL CONDUITS', [
            f'PVC, one for each box, center {gs.fin(SLAB_CONDUIT_Z)} below FF: just under the slab, over the drains.',
            f'Each rises in its box\'s own block cell, {gs.fin(RISE_N)} in from the outside face, between the bars of the slab edge (S-102; '
            'EOR). Check it against S-301 and S-302: in the wrong cell it misses its box.',
            'Those from P-LV-BR dip under its footing and come up between its bars. Pull string in each.']),
        ('ELSEWHERE', [
            'Vents, cleanouts, the test before the pour: P-102. Sleeves and steel: S-102. Trap pit: A-501. '
            'Water: P-101. Condensate: M-102. Power: E-101. Data: E-103.'])])
    assert not rest, rest
    gs.place_plan(sh, v, rect=fitz.Rect(dr.x0 + g + 28, dr.y0 + 2 * g + h1, dr.x0 + 733, dr.y1 - g), valign='bottom',
                  arrow_at=(dr.x1 - 205, dr.y1 - 60 * U))
    return sh
