"""One numbering for every fixture and appliance (A-101, A-603), and the sheets the second sheet review
(2026-12-28, D14) asked for."""
import math
import re

import fitz

import design as d
import gen_cmu2
import gen_coves
import gen_furnish as gf
import gen_sheets as gs
from cmu2_model import Model, add, fmt_fi
from titleblock import MIN_PT, U, link_words, new_sheet, notes_block, table_block

FILE = 'cmu2/gen_build.py'
fin = gs.fin
C_NUM = '#0b3d91'                    # the numbers' circles on A-101
C_SAFE = '#b1410b'                   # escape, safety glass, clear width


def inch(q):
    """32-3/4", the way catalogs print it (fin goes to feet at 24")."""
    n = round(q * 16)
    w, r = divmod(n, 16)
    k = math.gcd(r, 16)
    return f'{w}-{r // k}/{16 // k}"' if r and w else f'{r // k}/{16 // k}"' if r else f'{w}"'


def size3(fx, h=None):
    """'W x D x H' of a fixture."""
    return ' x '.join(inch(q) for q in (fx['w'], fx['d'], fx['h'] if h is None else h))


def fixture_rows(m: Model):
    """The numbered fixtures and appliances: dicts of no, item (short, A-101), where, model, url, size, height,
    by ('Owner' | 'Contractor'), when (on the site by), sheets.  G-002 lists the owner's other purchases."""
    ms, ice, drop = d.MINISPLIT, d.ICE, d.SHOWER_DROP
    odu, hd = ms['odu'], ms['head']
    up = fmt_fi(d.HB_ABOVE + d.HB_UP)
    move, rough, end = 'Move-in', 'Rough-in', 'Finish'
    O, C = 'Owner', 'Contractor'
    raw = [
        ('Refrigerator', 'Kitchen', 'LG LRDCS2603S', d.FRIDGE['url'], size3(d.FRIDGE), 'Floor', O, move, 'A-404, P-101, E-101'),
        ('Range, 24" induction', 'Kitchen', 'IKEA \u00d6RMINGE 005.910.93', d.RANGE['url'], size3(d.RANGE), 'Floor', O, move, 'A-404, E-101'),
        ('Range hood', 'Kitchen', 'Open: 6" duct, 400 cfm at most', '', '24" wide at most', 'By its maker, over the range', O, rough,
         'A-404, M-101, E-101'),
        ('Ice maker', 'Kitchen', ice['name'], ice['url'], size3(ice), 'Floor, without its legs', O, 'Later, or never', 'P-101, P-102, E-101'),
        ('Counter', 'Kitchen', 'Material open', '', f'{inch(d.KIT_CTR_W)} x {inch(d.KIT_CTR_D)}', f'Top {fin(CTR_TOP)}', C, end, 'A-404'),
        ('Kitchen sink, faucet', 'Kitchen', f'Advance Tabco FS-1-1818-24R; faucet {d.KIT_FAUCET["name"]}: {d.KIT_FAUCET["about"]}', d.KSINK['url'],
         size3(d.KSINK), f'Rim {fin(d.KSINK["rim"])}', C, end, 'A-404, P-101, P-102'),
        ('Work table, 24"', 'Kitchen', 'Regency 600TSSB2424S', d.SST['url'], size3(d.SST), 'Floor; not fixed', O, move, 'A-404'),
        ('Work table, 60"', 'Kitchen', 'Regency 600TSSB2460S', d.SST60['url'], size3(d.SST60), 'Floor; not fixed', O, move, 'A-404'),
        ('Wire shelving', 'Kitchen', 'Chrome, 5 shelves', d.SHELF['url'], size3(d.SHELF), 'Floor', O, move, 'A-404'),
        ('Window counter', 'Kitchen, W1', 'Granite, stone open', '', 'A-302', f'Top {fin(d.W1_CTR["top"])}', C, 'Before window W1', 'A-302'),
        ('Water heater', 'WH room', 'Electric, 50 gal', '', f'{inch(d.WH["w"])} dia. x {inch(d.WH["h"])}', 'In a pan', O, rough, 'M-103, P-101, E-101'),
        ('Dryer, pedestal', 'Laundry', f'LG {d.DRYER["model"]}, {d.PEDESTAL["model"]}; may vary', d.DRYER['url'],
         size3(d.DRYER, d.DRYER['h'] + d.PEDESTAL['h']), 'Floor', O, 'Move-in; model before the vent hole', 'A-402, E-101'),
        ('Washer, pedestal', 'Laundry', f'LG {d.WASHER["model"]}, {d.PEDESTAL["model"]}; may vary', d.WASHER['url'],
         size3(d.WASHER, d.WASHER['h'] + d.PEDESTAL['h']), 'Floor', O, move, 'A-402, P-101, P-102'),
        ('Half bath sink, faucet', 'Half bath', f'Swiss Madison SM-WS325; {d.BATH_FAUCET["name"]}, {d.BATH_FAUCET["about"]}', d.HB_SINK['url'],
         size3(d.HB_SINK), f'Rim {fin(d.HB_SINK["rim"])}', C, end, 'A-403, P-101, P-102'),
        ('Toilets, with seats', 'Both baths', 'Glacier Bay N2428E-17', d.TOILET['url'], size3(d.TOILET),
         f'Rim {fin(d.TOILET["rim_z"])}; 12" rough-in', C, end, 'A-401, P-102'),
        ('Master bath sink, faucet', 'Master bath', f'Miuara 22 x 15 pedestal; {d.BATH_FAUCET["name"]}, as in the half bath', d.MB_SINK['url'], size3(d.MB_SINK),
         f'Rim {fin(d.MB_SINK["h"])}', C, end, 'A-401, P-101, P-102'),
        ('Shower valve, hand shower', 'Master bath', 'Open: with slide bar', '', '-', 'A-401', C, rough, 'A-401, A-501, P-103'),
        ('Shower head, ceiling arm', 'Master bath', f'{d.SHOWER_HEAD["name"]}, {d.SHOWER_HEAD["about"]}; stock {inch(drop["arm"])} arm', '',
         f'{inch(drop["side"])} x {inch(drop["side"])}', 'Ceiling', C, rough, 'P-103'),
        ('Shower trench drain', 'Master bath', 'Open: tile-in or slot grate', '', '3" wide, wall to wall', 'Floor', C, 'Before the slab', 'A-501, P-104'),
        ('Hose bibb/rinse station', 'Notch', 'Open: vacuum breaker', '', '-', f'{fmt_fi(d.HB_ABOVE)} above the slab', C, end, 'P-103'),
        ('Hose bibbs, two', 'W wall, S2 wall', 'Open: vacuum breakers', '', '-', f'{up} above grade', C, end, 'P-101'),
        ('Heat pump heads, three', 'Over D3, D6 (both sides)', 'Mitsubishi MSZ-FX06NL, FX12NL', '', size3(dict(w=hd[0], d=hd[1], h=hd[2])),
         'High on the wall', C, rough, 'M-102'),
        ('Outdoor units, three', 'E wall', 'Mitsubishi MUZ-FX06NLHZ, FX12NLHZ', '', size3(dict(w=odu[0], d=odu[1], h=odu[2])),
         f'On {fin(ms["pad"])} pads', C, rough, 'M-102, E-101'),
        ('ERV (fresh air unit)', 'Closet', 'Panasonic FV-11ES1', '', 'M-101', f'Bottom {fmt_fi(d.ERV_HANG["unit"][0])} AFF', O, rough, 'M-101')]
    keys = ('item', 'where', 'model', 'url', 'size', 'height', 'by', 'when', 'sheets')
    return [dict(zip(keys, r), no=i + 1) for i, r in enumerate(raw)]


CTR_TOP = 36.0                       # the 30" counter over the ice maker


HB_SINK_NO = (163.0, 139.0)          # half bath sink's number, plan in.
LABEL_AT = {'WH': (15.5, 353.0, 0.0, 15), 'HALF BATH': (174, 103, 0.0, 18), 'MASTER BATH': (235, 37.5, 0.0, 14), '(ext. notch)': (170, -1, 0.0, 14)}     # A-101 room names


def fixture_marks(m: Model):
    """[(no, at, target or None)]: where A-101 writes each number, plan in.; target: a leader's end."""
    P = lambda kind, k=0, across=0.0, y=None: _in(m, [f for f in d.FIXTURES if f['kind'] == kind][k], across, y)
    ops = {o.id: o for o in m.openings}
    pen = lambda oid: m.pt(ops[oid].run, sum(m.op_s[oid]) / 2, 0)
    env = d.INSUL_T + d.EIFS_T
    out_ = lambda run, s, n: (m.pt(run, s, -env - n), m.pt(run, s, -env - 1))
    (hx, hy), tr = d.SHOWER_DROP['at'], gf.trench_box(next(f for f in d.FIXTURES if f['kind'] == 'shower')['trench'])
    hood = m.pt('W', d.HOOD_DUCT['s'], 0)
    wc = (m.op_s['W1'][0] + m.op_s['W1'][1]) / 2
    marks = [(1, P('ref'), None), (2, P('range'), None), (3, (hood[0] - 26, hood[1]), (hood[0] - 2, hood[1])),
             (4, P('dw', across=5), None), (5, P('dw', across=-7), None), (6, P('sink1', across=-10), None),
             (7, P('worktable'), None), (8, P('worktable', 1, across=22), None), (9, P('shelving'), None),
             (10, m.pt('N', wc + 7, -6), None), (11, P('wh'), None),
             (12, P('dryer'), None), (13, P('washer'), None), (14, (HB_SINK_NO[0], HB_SINK_NO[1]), P('lav', y=14)),
             (15, P('toilet', across=0, y=17), None), (15, P('toilet', 1, y=26), None), (16, P('lav', 1), None),
             (18, (hx, hy), None), (19, (tr[0] + 8, hy + 12), None),
             (20, *out_('NE', m.geo['NE']['L'] - gs.XSHOWER_S, 14)), (21, *out_('W', gs.hb1_s(), 14)),
             (21, *out_('S2', gs.hb2_s(m), 8)), (22, P('ms', 0, across=-13), None), (22, P('ms', 1, across=-13), None), (22, P('ms', 2), None)]
    x = d.SHOWER_VALVE['x']
    marks.append((17, (x + 2, gs.MB_FACE_Y - 14), (x, gs.MB_FACE_Y)))
    for _k, _room, s0, s1 in gs.odus(m):
        marks.append((23, m.pt('E', (s0 + s1) / 2, -env - gs.ODU_STANDOFF - gs.ODU_D / 2), None))
    return marks


def _in(m, fx, across=0.0, y=None):
    return gf.Local(*gf.frame(m, fx))(across, fx['d'] / 2 if y is None else y)


def number(v, p, s, r=5.4, col=C_NUM):
    """A number in a white circle, r plan in."""
    v.add(f'<circle cx="{v.X(p[0]):.2f}" cy="{v.Y(p[1]):.2f}" r="{r * gen_cmu2.S:.2f}" fill="#fff" stroke="{col}" stroke-width="1"/>')
    v.text(p, str(s), size=11, fill=col, weight='bold', dy=4.2)


def draw_fixtures(v, m):
    """A-101's fixtures and inside doors, light, under the room names and dimensions."""
    n0 = len(v.out)
    for fx in sorted(d.FIXTURES, key=gf.fixture_order):
        if fx['kind'] in (*gs.BASE_FIX, 'ms'):
            gf.draw_fixture(v, m, dict(fx, label=''))
    for ds in d.DOOR_SWINGS:
        gf.draw_door(v, ds)
    for i in range(n0, len(v.out)):
        for c in (gf.C_FIX, '#333', '#444'):
            v.out[i] = v.out[i].replace(c, '#9a9a9a')
    env = d.INSUL_T + d.EIFS_T
    for _k, _room, s0, s1 in gs.odus(m):                  # outdoor units, on their pads
        a, b = env + gs.ODU_STANDOFF, env + gs.ODU_STANDOFF + gs.ODU_D
        v.poly([m.pt('E', s0, -a), m.pt('E', s1, -a), m.pt('E', s1, -b), m.pt('E', s0, -b)], stroke='#9a9a9a', sw=0.8)


def mark_plan(v, m):
    """A-101: the fixtures' numbers, and what the plan reviewer looks for: escape, safety glass, clear width."""
    for no, p, q in fixture_marks(m):
        if q:
            v.pline([p, q], stroke=C_NUM, sw=0.6)
        number(v, p, no)
    number(v, m.pt('S2', *ERV_NO), 24)
    env = d.INSUL_T + d.EIFS_T
    up = lambda run: gen_cmu2.upright(m.geo[run]['h'])
    s0, s1 = m.op_s['W2-BR']
    v.text(m.pt('E', (s0 + s1) / 2, -env - 9), 'EGRESS', size=11, fill=C_SAFE, weight='bold', dy=4, halo=True, rot=up('E'))
    for oid, n, ds in (('W1', 14, 15), ('W3-MB', -12, 0), ('D2-OE', 14, -20)):     # after its mark
        run = next(o.run for o in m.openings if o.id == oid)
        s0, s1 = m.op_s[oid]
        v.text(m.pt(run, (s0 + s1) / 2 + ds, n), 'SG', size=11, fill=C_SAFE, weight='bold', dy=4, halo=True, rot=up(run))
    q = next(q for q in gs.door_openings(m) if q['mark'] == 'D9')
    (xa, ya), (xb, yb) = (q['at'](s, 0.0) for s in q['s'])
    v.text(q['at'](sum(q['s']) / 2, -d.T6 - 9), f'{fin(d.BARN["opening"][0])} CLEAR', size=11, fill=C_SAFE, weight='bold', dy=4, halo=True,
           rot=gen_cmu2.upright(math.degrees(math.atan2(yb - ya, xb - xa))))


ERV_NO = (60.0, 26.0)


def fixture_key(pen, x1, y, m):
    """A-101's short key, number and item, its right edge at x1.  Returns its (left edge, foot)."""
    rows = [(r['no'], r['item']) for r in fixture_rows(m)]
    sz = MIN_PT * pen.u
    w = sum(max([pen.width(c[i], 'tbb', sz)] + [pen.width(str(r[i]), 'tb', sz) for r in rows]) + 8 * pen.u
            for c in (('NO.', 'ITEM'),) for i in (0, 1))
    _w, h = table_block(pen, x1 - w, y, 'FIXTURES (A-603)', ('NO.', 'ITEM'), rows, spacing=1.4)
    return x1 - w, y + h


def wrap_table(pen, x, y, head, cols, rows, widths, size=MIN_PT, vpad=2.4):
    """titleblock.table_block with wrapped cells: widths are shares of the whole, in page points.  Returns (width, height)."""
    u, sz = pen.u, size * pen.u
    pad, lead, W = 4 * u, sz * 1.2, sum(widths)

    def wrap(t, w, font):
        out, line = [], ''
        for word in str(t).split():
            q = (line + ' ' + word).strip()
            if line and pen.width(q, font, sz) > w - 2 * pad:
                out.append(line)
                line = word
            else:
                line = q
        assert pen.width(line, font, sz) <= w - 2 * pad + 0.5, (line, w)
        return out + [line]
    yy = y
    if head:
        yy += sz + 2 * u
        pen.text((x, yy), head, size + 1, 'tbb')
        yy += 4 * u
    top = yy
    pen.line((x, top), (x + W, top), 0.8)
    for j, r in enumerate([cols] + list(rows)):
        font = 'tb' if j else 'tbb'
        cells = [wrap(c, w, font) for c, w in zip(r, widths)]
        xx = x
        for c, w in zip(cells, widths):
            for k, ln in enumerate(c):
                pen.text((xx + pad, yy + vpad * u + sz * 0.95 + k * lead), ln, size, font)
            xx += w
        yy += max(map(len, cells)) * lead + 2 * vpad * u
        pen.line((x, yy), (x + W, yy), 0.4 if j else 0.8)
    xx = x
    for w in [0, *widths]:
        xx += w
        pen.line((xx, top), (xx, yy), 0.4)
    return W, yy - y


def write_fixtures(m: Model, doc, sheet_of):
    """A-603: the schedule of fixtures and appliances, numbered as on A-101."""
    rows = fixture_rows(m)
    sh = new_sheet(doc, gs.fields('A-603', sheet_of, 'FIXTURE SCHEDULE', 'Fixtures and appliances, numbered as on A-101',
                                  scale='None', file=FILE), notes=[
        ('HOW TO READ IT', [
            'The models are examples that fit the plans. Equivalents are welcome; the owner approves each one first (G-001).',
            '"Open": no model chosen. The contractor proposes one, the owner approves it.',
            'Sizes: width x depth x height. Heights are above the finished floor (AFF).']),
        ('WHO DOES WHAT', [
            'BY: who buys it and has it on the site in time. The contractor installs and connects all of it but the loose '
            'tables, shelving and what only plugs in.',
            'The owner\'s other purchases, and what is put off: G-002.']),
        ('NOT IN THIS TABLE', [
            f'Washer outlet box: {d.WASHER_BOX["name"]} or equal, P-101. Mirrors: none, the owner hangs framed ones after move-in.',
            'Lights and switches E-102. Outlets E-101. Alarms and data E-103. Doors A-104, A-601. Ducts, grilles, hoods M-101. '
            'Pan, pump, expansion tank M-103, P-101.'])])
    assert not sh['overflow'], sh['overflow']
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 14 * U
    x, y = dr.x0 + g, dr.y0 + g + 2 * U
    cols = ('NO.', 'ITEM', 'WHERE', 'EXAMPLE, OR EQUAL', 'SIZE', 'HEIGHT', 'BY', 'ON SITE BY', 'SHEETS')
    keys = ('no', 'item', 'where', 'model', 'size', 'height', 'by', 'when', 'sheets')
    share = (4, 15, 11, 27, 16, 13, 9, 11, 12)
    k = (dr.width - 2 * g) / sum(share)
    w, h = wrap_table(pen, x, y, 'FIXTURES AND APPLIANCES', cols, [[r[c] for c in keys] for r in rows], [q * k for q in share])
    for r in rows:                                         # the model's page behind its name
        if r['url']:
            link_words(page, [re.escape(r['model'].split(';')[0].split(',')[0])], r['url'], underline=True)
    gs.choice_links(page, 'KIT_FAUCET', 'BATH_FAUCET', 'SHOWER_HEAD', 'WASHER_BOX')
    y += h + 22 * U
    colw = (dr.width - 3 * g) / 2
    for i, sec in enumerate((
            ('BEFORE ORDERING', [
                'Send the data sheet of every item, named or open, before the rough-in: size, power, pipe and duct connections.',
                'Check it against the sheets named in the last column. A different size can move a box, a pipe or a sleeve, and '
                'some of these are in grouted block. Kitchen W wall: A-404.']),
            ('AT INSTALLATION', [
                'Follow the maker\'s instructions; leave them and the warranty papers with the owner.',
                'Range: anti-tip bracket. Washer: arrestors and new hoses. Toilets, sinks: sealed to the wall or floor.',
                'Run every fixture and appliance the contractor connects, with the owner present, before the final payment.']))):
        rest = notes_block(pen, fitz.Rect(x + i * (colw + g), y, x + i * (colw + g) + colw, dr.y1 - g), [sec], size=9)
        assert not rest, rest
    return sh


# ==========================================================================
# A-404 kitchen elevations
# ==========================================================================
HOOD_Z = d.HOOD_Z
C_OUT, C_TXT = '#8a2be2', '#333'
GREY = dict(fill='#fff', stroke='#555', sw=0.9)


def _box(det, x0, x1, z0, z1, label='', no=None, url='', dy=0.0, **k):
    det.rect(x0, z0, x1, z1, **{**GREY, **k})
    if url:
        q = det.Q
        det.out.append(f'<g class="fixlink" data-url="{url}" data-box="{x0 * q:.2f},{-z1 * q:.2f},{x1 * q:.2f},{-z0 * q:.2f}"></g>')
    x, z = (x0 + x1) / 2, (z0 + z1) / 2 + dy
    if no:
        _num(det, (x, z), no)
    if label:
        det.text((x, z - (12.5 if no else 1.5)), label, 8, anchor='middle', fill='#555')


def _num(det, p, no, r=5.4):
    det.poly([(p[0] + r * math.cos(math.pi * i / 16), p[1] + r * math.sin(math.pi * i / 16)) for i in range(32)],
             fill='#fff', stroke=C_NUM, sw=1.0)
    det.text((p[0], p[1] - 2.0), str(no), 8, anchor='middle', fill=C_NUM, weight='bold')


def _outlet(det, x, z, tag, w=2.75, h=4.5, side=0, dz=0.0):
    """A box, its centre at (x, z), with its circuit; side: -1 | 1: the tag beside it, 0: over it."""
    det.rect(x - w / 2, z - h / 2, x + w / 2, z + h / 2, fill='#f3e8ff', stroke=C_OUT, sw=1.0)
    if side:
        det.text((x + side * (w / 2 + 1.2), z - 1.6 + dz), tag, 8, anchor='start' if side > 0 else 'end', fill=C_OUT, weight='bold')
    else:
        det.text((x, z + h / 2 + 1.4 + dz), tag, 8, anchor='middle', fill=C_OUT, weight='bold')


def _heights(det, x, zs, step=0.0):
    """Heights from the floor at x: short ticks on one line, each with its value."""
    det.line([(x, 0), (x, max(zs))], stroke='#0b5d3b', sw=0.7)
    for z in [0, *zs]:
        det.line([(x - 1.6, z - 1.6), (x + 1.6, z + 1.6)], stroke='#0b5d3b', sw=1.0)
        if z:
            det.text((x - 2.2, z - 1.5), fmt_fi(z), 8, anchor='end', fill='#0b5d3b', weight='bold')


def _wall(det, x0, x1, top, ground=4.0):
    """Floor line and the room's outline: top(x) the ceiling."""
    det.rect(x0 - ground, -3, x1 + ground, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    det.poly([(x0, 0), (x1, 0), (x1, top(x1)), (x0, top(x0))], fill='#fafafa', stroke='#000', sw=1.2)


def _recepts(det, m, wall, X, skip=(), side={}):
    """The outlets of gs.MEP_RECEPT on one wall face, each with its circuit and height."""
    for spec, tag, kind in gs.MEP_RECEPT:
        if spec[1] != wall or spec[0] not in ('run', 'part') or (len(spec) > 3 and spec[3] != 'L') or tag in skip:
            continue
        z = gs.SURFACE_RECEPT.get((wall, spec[2]), (None,))[0] or gs.RECEPT_Z.get((wall, spec[2])) or \
            (KIT_WALL_Z if tag.startswith('K-') else 18.0 if tag != '8' else REF_Z)
        sd, dz = side.get(tag, side.get((tag, round(spec[2])), (0, 0)))
        _outlet(det, X(spec[2]), z, f'{tag}  {fmt_fi(z)}', w=4.5 if kind in ('2g', '240') else 2.75, side=sd, dz=dz)


def kitchen_w(m: Model):
    """The kitchen's W wall, seen from the room: S at left."""
    det = gs.Det(KIT_RATIO)
    y0, y1 = d.KIT_Y + d.T6 / 2, d.N_IN - d.INT_SKIM
    top = lambda y: m.tie_top((d.W_IN, y))
    _wall(det, y0, y1, top)
    z0c, z1c = d.LEVEL_COVE
    det.rect(y0, z0c, y1, z1c, fill='#f6e7c8', stroke='#7a5200', sw=0.9)
    det.text((262, z0c + 4.6), 'cove C1, level (A-105)', 8, anchor='middle', fill='#7a5200')
    det.poly([(y0, z1c), (y0 + d.KIT_COVE_D, z1c), (y0 + d.KIT_COVE_D, top(y0 + d.KIT_COVE_D)), (y0, top(y0))], fill='#fbf3e0', stroke='#7a5200', sw=0.9)      # C2, cut
    det.text((y0 + d.KIT_COVE_D / 2, z1c + 5.0), 'C2', 8, anchor='middle', fill='#7a5200')
    op = {o.id: o for o in m.openings}
    a, b = m.op_s['W3-K']
    _box(det, a, b, op['W3-K'].sill, op['W3-K'].head, 'W3-K', fill='#eaf3fd')
    F, K, R, T, I = d.FRIDGE, d.KSINK, d.RANGE, d.SST, d.ICE
    s = d.KIT_REF_S
    _box(det, s - F['w'] / 2, s + F['w'] / 2, 0.8, F['h'], no=1, url=F['url'])
    s = d.KIT_DW_S
    det.rect(s - d.KIT_CTR_W / 2, CTR_TOP - 1.5, s + d.KIT_CTR_W / 2, CTR_TOP, fill='#ddd', stroke='#555', sw=0.9)
    _box(det, s - I['w'] / 2, s + I['w'] / 2, 0.5, I['h'], no=4, url=I['url'], extra='stroke-dasharray="5 3"')
    _num(det, (s, CTR_TOP + 7), 5)
    a, b = d.KIT_SINK_S - K['w'] / 2, d.KIT_SINK_S + K['w'] / 2
    det.rect(a, K['rim'], b, K['h'], **GREY)                                     # splash
    det.rect(a, K['rim'] - 3, b, K['rim'], **GREY)
    det.rect(a + 1.5, K['rim'] - 14, a + 1.5 + K['bowl'], K['rim'] - 3, **GREY)
    for x in (a + 2, b - 3.6):
        det.rect(x, 0, x + 1.6, K['rim'] - (14 if x < a + 5 else 3), **GREY)
    _num(det, (a + 34, 26), 6)
    s = d.KIT_RANGE_S
    _box(det, s - R['w'] / 2, s + R['w'] / 2, 0.5, R['h'], no=2, url=R['url'])
    v = op['RANGE-VENT']
    vy, vz = sum(m.op_s['RANGE-VENT']) / 2, m.pen_z(v)
    q, h = d.HOOD_DUCT['s'], d.HOOD_DUCT['cover'][1]                              # duct cover: up, then N under the cove
    det.poly([(q - 5, HOOD_Z + 6), (q + 5, HOOD_Z + 6), (q + 5, z0c - h), (vy + 5, z0c - h), (vy + 5, z0c), (q - 5, z0c)],
             extra='stroke-dasharray="4 3"', **GREY)
    det.poly([(vy + 3 * math.cos(math.pi * i / 12), vz + 3 * math.sin(math.pi * i / 12)) for i in range(24)], **GREY)
    _box(det, s - 12, s + 12, HOOD_Z, HOOD_Z + 6, no=None)
    _num(det, (s + 5, HOOD_Z + 13), 3)
    s = d.KIT_SST_S
    _table(det, s - T['w'] / 2, s + T['w'] / 2, T, 7)
    _recepts(det, m, 'W', lambda q: q, side=KW_SIDE)
    z = gs.SINK_LIGHT_Z
    det.rect(gs.W3K_C - 6, z - 2.4, gs.W3K_C + 6, z + 2.4, fill='#fff8d6', stroke='#8a6d00', sw=1.0)
    det.text((gs.W3K_C, z + 4), f'light La  {fmt_fi(z)}', 8, anchor='middle', fill='#8a6d00', weight='bold')
    det.rect(gs.BT1_S - 1.4, gs.BT1_Z - 2.3, gs.BT1_S + 1.4, gs.BT1_Z + 2.3, fill='#e7f6ee', stroke='#0b7a4b', sw=1.0)
    det.leader((gs.BT1_S, gs.BT1_Z + 2), (gs.BT1_S - 4, gs.BT1_Z + 14), f'BT1  {fmt_fi(gs.BT1_Z)}', anchor='end', col='#0b7a4b')
    _heights(det, y0 - 14, [CTR_TOP, 48.0, 80.0])
    return det


def _table(det, x0, x1, T, no):
    """A stainless work table: legs, shelf, top, backsplash."""
    det.rect(x0, T['h'], x1, T['h'] + T['splash'][0], **GREY)
    det.rect(x0, T['h'] - 1.5, x1, T['h'], **GREY)
    for x in (x0 + T['legs'][0], x1 - T['legs'][0]):
        det.rect(x - 0.8, 0, x + 0.8, T['h'] - 1.5, **GREY)
    det.rect(x0 + 1, T['shelf'], x1 - 1, T['shelf'] + 1.5, **GREY)
    q = det.Q
    det.out.append(f'<g class="fixlink" data-url="{T["url"]}" data-box="{x0 * q:.2f},{-T["h"] * q:.2f},{x1 * q:.2f},0"></g>')
    _num(det, ((x0 + x1) / 2, 27 if x1 - x0 < 30 else 22), no)


def kitchen_n(m: Model):
    """The N wall, seen from the kitchen: W at left, as far as D1."""
    det = gs.Det(KIT_RATIO)
    y = d.N_IN - d.INT_SKIM
    x0, x1 = d.W_IN, 200.0
    ceil = m.tie_top((60, y))
    _wall(det, x0, x1, lambda x: ceil)
    P = next(p for p in d.PARTITIONS if p.id == 'P-WH')
    a = P.pts[0][0] + P.panel[0]
    det.rect(x0, 0, d.WH_E_IN, ceil, fill='#f9f2e2', stroke='#8e5a2b', sw=0.6)
    det.rect(x0, d.LEVEL_COVE[1], d.WH_E_IN, ceil, fill='#ffffff', stroke='#8e5a2b', sw=0.6)     # white over C1 and T (CMU2-39, A-602)
    det.rect(a, 0, a + P.panel[1], P.panel_h, stroke='#a05a00', sw=1.0, extra='stroke-dasharray="6 4"')
    det.text((a + P.panel[1] / 2, 72), 'water heater', 8, anchor='middle', fill='#a05a00')
    det.text((a + P.panel[1] / 2, 66), 'panel (M-103)', 8, anchor='middle', fill='#a05a00')
    z0, z1 = d.LEVEL_COVE
    det.rect(x0 + d.WH_COVE_W, z0, x1, z1, fill='#f6e7c8', stroke='#7a5200', sw=0.9)
    det.rect(x0, z0, x0 + d.WH_COVE_W, z1, fill='#f6e7c8', stroke='#7a5200', sw=0.9)
    det.text((104, z0 + 4.6), 'trim T, white above it (A-105)', 8, anchor='middle', fill='#7a5200')
    det.text((x0 + 9, z0 + 4.6), 'C1', 8, anchor='middle', fill='#7a5200')
    X = lambda s: m.pt('N', s)[0]
    for o in m.openings:
        if o.run != 'N' or o.kind == 'penetration':
            continue
        lo, hi = map(X, m.op_s[o.id])
        z0 = o.head - 24 if o.high else o.sill or 0
        if o.id == 'W1':
            z0 = d.W1_CTR['top']
        _box(det, lo, hi, z0, o.head, o.id, fill='#f3ede2' if o.kind == 'door' else '#eaf3fd')
    a, b = map(X, m.op_s['W1'])
    det.rect(a, d.W1_CTR['top'] - d.W1_CTR['stone'], b, d.W1_CTR['top'], fill='#ccc', stroke='#333', sw=0.9)
    _num(det, (b - 7, d.W1_CTR['top'] + 7), 10)
    T = d.SST60
    s = X(d.KIT_SST60_S)
    _table(det, s - T['w'] / 2, s + T['w'] / 2, T, 8)
    _recepts(det, m, 'N', X, side=KN_SIDE)
    x, z = gs.PIER_SWITCH_X, 48.0
    det.rect(x - 3.4, z - 2.3, x + 3.4, z + 2.3, fill='#fff8d6', stroke='#8a6d00', sw=1.0)
    det.leader((x, z + 2.3), (x - 1, z + 13), f'switches  {fmt_fi(z)}', col='#8a6d00')
    _heights(det, x0 - 14, [d.W1_CTR['top'], 80.0, 112.0, 136.0])
    return det


def kitchen_s(m: Model):
    """P-KIT-S from the kitchen: E at left, W at right."""
    det = gs.Det(KIT_RATIO)
    part = gf.part_by_id('P-KIT-S')
    L = math.dist(*part.pts)
    X = lambda s: L - s
    y = d.KIT_Y + d.T6 / 2
    ceil = m.tie_top((60, y))
    _wall(det, 0, L, lambda x: ceil)
    z0, z1 = d.LEVEL_COVE
    det.rect(0, z1, L, ceil, fill='#f6e7c8', stroke='#7a5200', sw=0.9)
    det.text((L / 2 + 8, z1 + 4.6), 'cove C2, up to the ceiling (A-105)', 8, anchor='middle', fill='#7a5200')
    det.rect(X(d.WH_COVE_W), z0, L, z1, fill='#fbf3e0', stroke='#7a5200', sw=0.9)                 # C1's end, cut
    det.text((X(d.WH_COVE_W / 2), z0 + 4.6), 'C1', 8, anchor='middle', fill='#7a5200')
    for q in gs.door_openings(m):
        if q['mark'] in ('D4', 'D5'):
            a, b = q['s']
            _box(det, X(b), X(a), 0, 80.0 + 2.5, q['mark'], fill='#f3ede2')
    t = d.T3
    c = X(sum(d.LAUNDRY_DOOR) / 2)
    det.rect(c - t['w'] / 2, t['z'] - t['h'] / 2, c + t['w'] / 2, t['z'] + t['h'] / 2, fill='#fff', stroke='#0b7a4b', sw=1.0)
    det.text((c + t['w'] / 2 + 1.5, t['z'] - 1.6), 'grille T-3', 8, fill='#0b7a4b')
    H = d.SHELF
    s = X(d.KIT_SHELF_S)
    a, b = s - H['w'] / 2, s + H['w'] / 2
    for x in (a, b - H['post']):
        det.rect(x, 0, x + H['post'], H['h'], **GREY)
    for i in range(H['n']):
        z = H['z0'] + i * (H['h'] - H['z0'] - H['shelf_t']) / (H['n'] - 1)
        det.rect(a, z, b, z + H['shelf_t'], **GREY)
    q = det.Q
    det.out.append(f'<g class="fixlink" data-url="{H["url"]}" data-box="{a * q:.2f},{-H["h"] * q:.2f},{b * q:.2f},0"></g>')
    _num(det, (s, 62), 9)
    C = d.COVE
    a, b = X(C['bay'][1]), X(C['bay'][0])
    det.rect(a, C['z'][0], b, C['z'][1], fill='#f6e7c8', stroke='#7a5200', sw=0.9)
    det.line([(a, C['z'][0] + C['panel']), (b, C['z'][0] + C['panel'])], stroke='#7a5200', sw=0.8)
    det.text(((a + b) / 2, 54), 'niche', 8, anchor='middle', fill='#7a5200')
    det.text(((a + b) / 2, 48), 'A-403', 8, anchor='middle', fill='#7a5200')
    F = d.FRIDGE
    s = X(d.FRIDGE['d'] / 2 + F['gap'])
    _box(det, s - F['d'] / 2, s + F['d'] / 2, 0.8, F['h'], no=1, extra='stroke-dasharray="5 3"', fill='none')
    _recepts(det, m, 'P-KIT-S', X, side=KS_SIDE)
    spec = next(q for q, k in gs.STRIP_OUTLETS if k == 'a')
    _outlet(det, X(spec[2]), gs.strip_outlet_z(m, spec), f'$a  {fmt_fi(round(gs.strip_outlet_z(m, spec)))}', side=-1)
    x, z = X(20.0 - d.W_IN), d.XFER['z']                          # T-2, the passive transfer's kitchen end (M-101)
    det.rect(x - 4, z - 4, x + 4, z + 4, fill='#fff', stroke='#0b7a4b', sw=1.0)
    det.text((x - 5.5, z - 1.6), 'T-2', 8, anchor='end', fill='#0b7a4b')
    _heights(det, -14, [C['z'][0], C['z'][1], d.INT_DOOR['ro_h']])
    return det


KIT_RATIO = 32
KIT_WALL_Z, REF_Z = 48.0, 48.0
# where each outlet's tag stands: circuit or (circuit, s) -> (side, up)
KW_SIDE = {'K-A': (-1, 0), '10': (1, -7), '1-3': (0, -13.5)}
KN_SIDE = {'K-A': (0, -13.5), 'K-C': (0, 0)}
KS_SIDE = {('27', round(gs.COVE_LOW_S)): (-1, 0), ('27', round(gs.COVE_REC_S)): (-1, 0), 'K-B': (0, -13.5), 'K-C': (0, -13.5)}


def w_wall_rows():
    """[(no, item, from, to)] along the kitchen's W wall, inches from the S wall's plywood face."""
    y0 = d.KIT_Y + d.T6 / 2
    return [(no, t, inch(s - w / 2 - y0), inch(s + w / 2 - y0)) for no, t, s, w in (
        (1, 'Refrigerator', d.KIT_REF_S, d.FRIDGE['w']), (5, 'Counter, 30"', d.KIT_DW_S, d.KIT_CTR_W),
        (6, 'Kitchen sink', d.KIT_SINK_S, d.KSINK['w']), (2, 'Range', d.KIT_RANGE_S, d.RANGE['w']),
        (7, 'Work table, 24"', d.KIT_SST_S, d.SST['w']))]


def write_kitchen(m: Model, doc, sheet_of):
    """A-404: the three kitchen walls."""
    sh = new_sheet(doc, gs.fields('A-404', sheet_of, 'KITCHEN ELEVATIONS', 'W, N and S walls, heights',
                                  scale=gs.scale_name(KIT_RATIO), file=FILE), notes=[
        ('HOW TO READ IT', [
            'Numbers in circles: the fixtures of A-101 and A-603.',
            'Violet: outlets, circuit and height of the center (E-101). Yellow: light, switches (E-102). Green boxes: pump button (E-103), grilles (M-101).',
            'Green dimensions: heights above the finished floor.',
            'Dashed: behind or in front of what is drawn.']),
        ('ELSEWHERE', [
            'Water lines and chase in the W wall\'s cove: M-103. Coves: A-105. Window counter: A-302. Niche: A-403. Water and drains: P-101, P-102.',
            'Finishes: A-602.'])])
    assert not sh['overflow'], sh['overflow']
    pen, dr = sh['pen'], sh['draw']
    g = 14 * U
    mid = dr.y0 + dr.height * 0.47
    xm = dr.x0 + dr.width * 0.465
    gs.place_det(sh, kitchen_w(m), fitz.Rect(dr.x0 + g, dr.y0 + g, xm, mid), 'W WALL', '. S at left.', title_x=dr.x0 + g + 70 * U)
    gs.place_det(sh, kitchen_n(m), fitz.Rect(xm + g, dr.y0 + g, dr.x1 - g / 2, mid), 'N WALL', '. W at left.', title_x=xm + g + 70 * U)
    r = fitz.Rect(dr.x0 + g, mid + g, dr.x0 + dr.width * 0.56, dr.y1 - g)
    gs.place_det(sh, kitchen_s(m), r, 'S WALL (P-KIT-S)', '. E at left.', title_x=dr.x0 + g + 70 * U)
    x, y = r.x1 + 2 * g, mid + 40 * U
    _w, h = table_block(pen, x, y, 'ALONG THE W WALL, FROM THE S WALL\'S PLYWOOD', ('NO.', 'ITEM', 'FROM', 'TO'), w_wall_rows())
    rest = notes_block(pen, fitz.Rect(x, y + h + 16 * U, dr.x1 - g, dr.y1 - g), [
        ('RANGE HOOD (3)', [
            f'Bottom {fmt_fi(HOOD_Z)}, {HOOD_Z - d.RANGE["h"]:.0f}" over the cooktop: pick one whose maker allows that. Its duct goes up in a cover to '
            'the sleeve in the block (M-101).']),
        ('COUNTER (5)', [
            f'Top {fmt_fi(CTR_TOP)}. On two end panels, screwed to the block; between them, clear: 28" wide and 34" high for the ice maker. '
            'No door, no shelf. Its outlet, stop and drain hose stay in reach from the front.']),
        ('WALL BEHIND', [
            'W and N: limewash on bare block (A-602). The sink and the tables bring their own steel backsplash. '
            'Seal the sink\'s to the block.',
            'S: the owner\'s plywood (G-002).'])], size=9)
    assert not rest, rest
    return sh


# ==========================================================================
# A-106 framing plan
# ==========================================================================
WALL_KIND = {'P-KIT-S': 'FR1', 'P-LV-BR': 'FR1', 'P-OFF-N': 'FR2', 'P-HALL-E': 'FR2', 'P-HB-E': 'FR2', 'P-MB-N': 'FR2',
             'P-CLO': 'FR3', 'P-WH': 'FR4'}
KIND_COL = {'FR1': '#c77a2c', 'FR2': '#e9c58f', 'FR3': '#9dbf7f', 'FR4': '#c9c9c9'}
C_WOOL, C_FIREWOOL = '#b03a7a', '#1d1d1d'
FIRE_WOOL_H = 16.0                   # wool as fireblocking behind a box: at least this high (R302.11.1.2, there for glass fiber)
SCREW_OC = 24.0                      # sills and end studs that carry no roof: 1/4" concrete screws
HEADERS = {'D4': '(2) 2x10', 'D5': '(2) 2x10', 'D6': '(2) 2x10', 'D9': '(2) 2x8', 'D3': '(2) 2x6', 'D7': '2x4, flat', 'D8': '2x4, flat'}
FLAT_MAX = 24.0                      # FBC-R R602.7.4: cripples over a flat header, 8 ft openings at most


def stud_half(p):
    return p.t / 2 - d.PLY_T


def sound_wool():
    """{wall: (s from, s to)}: mineral wool, 5-1/2", floor to plates (owner, 2026-12-28, CMU2-30): between the office and
    the laundry, the office's stub at the half bath, and between the laundry and the kitchen."""
    off, hall = gf.part_by_id('P-OFF-N'), gf.part_by_id('P-HALL-E')
    return {'P-OFF-N': (0.0, gs.pline_len(off.pts)), 'P-HALL-E': (0.0, off.pts[0][1] - hall.pts[0][1]),
            'P-KIT-S': (0.0, hall.pts[0][0] - gf.part_by_id('P-KIT-S').pts[0][0])}


def fire_wool():
    """[(wall, s from, s to, boxes)]: a strip of mineral wool in the stud bays behind the cove boxes and soffits of A-105
    where the bays are not full of it.  Ledges are open, so nothing there."""
    kit, lv, hb, mb, clo = (gf.part_by_id(k) for k in ('P-KIT-S', 'P-LV-BR', 'P-HB-E', 'P-MB-N', 'P-CLO'))
    c, e, u = d.MB_CORNER, clo.pts[1], d._L2U
    s_clo = gs.pline_len(mb.pts[:3]) + (e[0] - c[0]) * u[0] + (e[1] - c[1]) * u[1]          # F1 starts at the closet front
    return [('P-KIT-S', sound_wool()['P-KIT-S'][1], gs.pline_len(kit.pts), 'C2'),
            ('P-LV-BR', 0.0, gs.pline_len(lv.pts), 'C3'),
            ('P-HB-E', 0.0, d.MB_Y + mb.t / 2 + gen_coves.SOFFIT_D[0] - hb.pts[0][1], 'F2'),
            ('P-MB-N', 0.0, s_clo, 'F1, F2, F3')]


def ceilings(m, p):
    """(lowest, highest) ceiling over a wall's line, AFF."""
    zs = [m.tie_top(q) for q in p.pts]
    return round(min(zs)), round(max(zs))


def cripple_h(m, mark):
    """The tallest cripple over a flat header of the closet front, header top to the wall's own top plates."""
    o = next(o for o in gs.door_openings(m) if o['mark'] == mark)
    p = gf.part_by_id('P-CLO')
    return max(m.tie_top(gf.part_at(p, s)[0]) for s in o['s']) - d.HEAD_PLATE - d.WALL_GAP - 3.0 - d.CLOSET_RO_H - 1.5


def framing_dims(m: Model):
    """[(from, to, offset vector, text or None)]: block faces and stud faces, square to the walls."""
    K, O, H, B, MB, LV, CL = (gf.part_by_id(k) for k in ('P-KIT-S', 'P-OFF-N', 'P-HALL-E', 'P-HB-E', 'P-MB-N', 'P-LV-BR', 'P-CLO'))
    h = stud_half(K)
    W, S_, N = d.W_IN, m.pt('S', 0, m.t)[1], m.pt('W', 0, m.t)
    top = max(m.pt('W', 0, m.t)[1], m.pt('W', m.geo['W']['L'], m.t)[1])
    ky, oy, hx, bx = K.pts[0][1], O.pts[0][1], H.pts[0][0], B.pts[0][0]
    mx, my = MB.pts[0][0], MB.pts[1][1]
    out = [((W, 118.0), (hx - h, 118.0)), ((hx + h, 134.0), (bx - h, 134.0)), ((hx + h, 101.0), (mx - h, 101.0)),
           ((90.0, S_), (90.0, oy - h)), ((95.0, oy + h), (95.0, ky - h)), ((100.0, ky + h), (100.0, d.N_IN)),
           ((190.0, my + h), (190.0, ky - h))]
    # square to S2: closet front, living / bedroom wall; square to E: the bath / bedroom wall

    def foot(run, pt):
        """The point of the run's inside face nearest to pt."""
        a, b = m.pt(run, 0.0, m.t), m.pt(run, 100.0, m.t)
        u = ((b[0] - a[0]) / 100, (b[1] - a[1]) / 100)
        t = (pt[0] - a[0]) * u[0] + (pt[1] - a[1]) * u[1]
        return add(a, u, t)

    def off(p, s, toward):
        c, u = gf.part_at(p, s)
        n = gf.side_normal(u, 'L')
        g = 1 if (toward[0] - c[0]) * n[0] + (toward[1] - c[1]) * n[1] > 0 else -1
        return add(c, n, g * stud_half(p))
    s2 = m.pt('S2', m.geo['S2']['L'] / 2, 0)
    a = off(CL, 78.0, s2)
    out.append((foot('S2', a), a))
    a = off(LV, 118.0, s2)
    out.append((foot('S2', a), a))
    e = m.pt('E', m.geo['E']['L'] / 2, 0)
    a = off(MB, gs.pline_len(MB.pts[:3]) + 14.0, e)
    out.append((a, foot('E', a)))
    return out


def write_framing(m: Model, doc, sheet_of):
    """A-106: the stud walls: types, positions of the studs' faces, headers, mineral wool, fireblocking."""
    v = gs.plan_base(m, kinds=(), label_at={
        'LAUNDRY': (46, 138), 'HALF BATH': (166, 122), 'OFFICE': (48, 50), 'KITCHEN': (150, 262), 'LIVING': (262, 262),
        'CLOSET': (410, 58, 30), 'MASTER BATH': (233, 36), 'BEDROOM': (343, 117, 30), '(ext. notch)': (172, -4)})
    k = gs.S
    for p in d.PARTITIONS:
        if p.status == 'removed':
            continue
        col, w = KIND_COL[WALL_KIND[p.id]], 2 * stud_half(p)
        for sub in gen_cmu2.partition_subs(p):
            v.pline(sub, stroke=col, sw=w * k, extra='stroke-linejoin="miter" stroke-linecap="butt"')
        for a, b in p.doors:                                    # the headers, dashed
            for sg in (-1, 1):
                q = [add(gf.part_at(p, s)[0], gf.side_normal(gf.part_at(p, s)[1], 'L'), sg * w / 2) for s in (a, b)]
                v.pline(q, stroke='#7a4a10', sw=1.0, extra='stroke-dasharray="5 3"')
        if p.id in sound_wool():
            s0, s1 = sound_wool()[p.id]
            gaps = [(a - 3, b + 3) for a, b in p.doors]
            zz, s = [], s0 + 1.5
            while s < s1 - 1:
                if any(a < s < b for a, b in gaps):
                    if len(zz) > 1:
                        v.pline(zz, stroke=C_WOOL, sw=0.8)
                    zz = []
                else:
                    c, u = gf.part_at(p, s)
                    zz.append(add(c, gf.side_normal(u, 'L'), (1 if len(zz) % 2 else -1) * (w / 2 - 0.9)))
                s += 2.2
            if len(zz) > 1:
                v.pline(zz, stroke=C_WOOL, sw=0.8)
    for pid, a, b, _box in fire_wool():
        p, s = gf.part_by_id(pid), a + 2.5
        while s < b:
            c = gf.part_at(p, s)[0]
            v.poly([add(c, (math.cos(i * math.pi / 5), math.sin(i * math.pi / 5)), 0.8) for i in range(10)], fill=C_FIREWOOL, stroke='none')
            s += 5.0
    for a, b in framing_dims(m):
        if b[0] < a[0] - 1e-6:
            a, b = b, a
        gen_cmu2.dim_line(v, a, b, (0, 0), fin(math.dist(a, b)), size=gs.PX8 + 1, col=gs.C_DOOR, ext=False)
    for o in gs.door_openings(m):
        if o['kind'] == 'RO':
            v.text(o['at'](sum(o['s']) / 2, -3.25), o['mark'], size=gs.PX8 + 1, fill='#a01818', weight='bold', dy=4, halo=True)
    for pid, q in NAME_AT.items():
        v.text(q[:2], f'{pid}  {WALL_KIND[pid]}', size=gs.PX8 + 0.5, fill=gs.C_WALLNAME, weight='bold', halo=True,
               rot=gen_cmu2.upright(q[2]), dy=4)
    lo, hi = ceilings(m, gf.part_by_id('P-KIT-S'))[0], ceilings(m, gf.part_by_id('P-LV-BR'))[1]
    sh = new_sheet(doc, gs.fields('A-106', sheet_of, 'FRAMING PLAN', 'Stud walls: types, positions, sound, fire', file=FILE), notes=[
        ('READING IT', [
            'Color: the studs only, without plywood. Green: bare block face to stud face, stud face to stud face, square to the walls. '
            'FR1 to FR4: wall types, table below. Zigzag: mineral wool, full height, for sound. Dots: wool strips, fireblocking. Dashed: headers.',
            'The owner\'s 1/2" plywood goes on later: rooms on A-101 are that much smaller at each stud wall. '
            'Door positions: A-104, from the plywood.']),
        ('SETTING OUT', [
            'First P-KIT-S and P-LV-BR: they stand on their footing (S-101). Then the others from them, and check against the block.',
            'Studs 16" apart from the block, one more at each door jamb, corner and wall end. Where pipes and boxes fix the stud bays: '
            'P-HALL-E, P-HB-E and the wall niche A-403; P-MB-N N of the shower P-103.',
            'Blocking for grab bars, sinks and the barn door before the wool: A-401, A-403, A-104.']),
        ('SILLS, ENDS', [
            'Pressure treated wood on sill sealer wherever it touches concrete or block; fasteners for treated wood.',
            f'FR1: bolts and tie-downs, S-102. The others: 1/4" concrete screws, {SCREW_OC:g}" apart, 1-1/4" into the slab, clear of the '
            'conduits (P-104). End studs on block: the same screws into the face shells or grouted cells.'])])
    assert not sh['overflow'], sh['overflow']
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 8 * U
    part = lambda *ids: [gf.part_by_id(i) for i in ids]
    rng = lambda ids: ' to '.join(dict.fromkeys(fmt_fi(z) for z in (min(ceilings(m, p)[0] for p in part(*ids)),
                                                                   max(ceilings(m, p)[1] for p in part(*ids)))))
    ids = {t: [i for i, x in WALL_KIND.items() if x == t] for t in KIND_COL}
    rows = [('FR1', ', '.join(ids['FR1']), 'YES', '2x6 @ 16"', 'Double plate, rafters on it: S-502', 'PT 2x6, 5/8" bolts: S-102', 'Wool: plan'),
            ('FR2', ', '.join(ids['FR2']), 'no', '2x6 @ 16"', 'Double plate, gap: S-502 detail 7', 'PT 2x6, screws', 'Wool: plan'),
            ('FR3', ', '.join(ids['FR3']), 'no', '2x4 @ 16"', 'Double plate, gap: S-502 detail 7', 'PT 2x4, screws', '-'),
            ('FR4', ', '.join(ids['FR4']), 'no', '2x6, flat header', 'M-103', 'None: M-103', '-')]
    cei = {t: rng(ids[t]) for t in ids}
    rows = [(*r[:4], cei[r[0]] if r[0] != 'FR4' else 'M-103', *r[4:]) for r in rows]
    cols = ('TYPE', 'WALLS', 'CARRIES ROOF', 'STUDS', 'CEILING OVER IT', 'TOP', 'SILL', 'IN THE WALL')
    share = (5, 21, 11, 13, 16, 19, 18, 12)
    W = dr.width - 2 * g
    y = dr.y1 - 130 * U
    _w, h = wrap_table(pen, dr.x0 + g, y, 'WALL TYPES', cols, rows, [q * W / sum(share) for q in share])
    assert y + h < dr.y1 - 3 * U, (y + h, dr.y1)
    xr = dr.x1 - 318
    gs.place_plan(sh, v, rect=fitz.Rect(dr.x0 + g, dr.y0 + g, xr - 4 * U, y - 34 * U), valign='center',
                  arrow_at=(dr.x0 + 20 * U, y - 28 * U))
    rest = notes_block(pen, fitz.Rect(xr, dr.y0 + g, dr.x1 - g, y - 6 * U), [
        ('HEADERS', [
            f'D4, D5, D6: {HEADERS["D4"]}. D9: {HEADERS["D9"]} (A-104). D3: {HEADERS["D3"]}, also the backing for the heat pump head over it.',
            f'D7, D8, closet: one {HEADERS["D7"]}. It carries nothing; cripples over it are under {FLAT_MAX:g}" (R602.7.4).',
            f'Rough openings: {inch(d.CLOSET_RO_H)} high from the finished floor, D9 {inch(d.BARN["ro_h"])}.']),
        ('LONG STUDS', [
            f'FR1 stands about {fmt_fi(lo)} to {fmt_fi(hi)} high. The code\'s table for studs that carry a roof ends at 10\'-0" '
            '(Table R602.3(5)): the engineer confirms 2x6 @ 16" (S-001, question 17).']),
        ('SOUND', [
            'Mineral wool, unfaced, 5-1/2", floor to plates, in three places only: all of P-OFF-N; the end of P-HALL-E at the office; '
            'P-KIT-S from the W wall to P-HALL-E (laundry / kitchen). Friction fit; cut round pipes and boxes, not pressed flat. By the contractor, after the rough inspections and the photos, '
            'before the owner\'s plywood.',
            'There: no boxes back to back in one bay; seal boxes and holes with acoustic sealant. The gap at the ceiling: S-502 detail 7.']),
        ('FIREBLOCKING (R302.11)', [
            'Close every way from a stud bay into a cove or soffit, and from bay to ceiling and floor. The plates close the bays; '
            '1/2" plywood alone does not count.',
            f'Dots: behind C2, C3 and F1 to F3 (A-105) a strip of the same wool in every bay, also over the doors: the full 5-1/2", {FIRE_WOOL_H:g}" high or more, '
            'from 2" under the box to 2" over it, or to the plates. Held by a wood strip or wires, packed tight round pipes. '
            'Or solid 2x6 blocks.',
            'Over D4 the bay behind grille T-3 stays open (M-101): a flat 2x6 block right over the grille, wool from there to the plates.',
            'P-CLO: 2x4 blocks above and below the ducts that pass it (M-101).',
            'Holes for pipes, ducts, cables and line sets, in plates and where they enter a box: mineral wool, then fire-rated sealant.',
            'Inspected before the plywood goes on.'])], size=8.5)
    assert not rest, rest
    return sh


# each wall's name and type on A-106, beside the wall: x, y, clockwise heading
NAME_AT = {'P-KIT-S': (125, 160, 0), 'P-LV-BR': (311, 212, 30), 'P-OFF-N': (42, 97, 0), 'P-HALL-E': (121.5, 115, 90), 'P-HB-E': (239, 128, 90),
           'P-MB-N': (259, 66, -60), 'P-CLO': (333, 54, 30), 'P-WH': (30, 311, 0)}


# ==========================================================================
# the floor: joints, flatness, curing, polish (on A-602)
# ==========================================================================
C_JOINT = '#c2185b'
SAW_DEPTH = 1.0                      # a quarter of the 4" slab


def floor_joints(m: Model):
    """[(tag, [plan points], hidden)]: sawn joints in the house slab, to the inside block faces.  Hidden: under
    a stud wall.  They start at the slab's inside corners, where it cracks first."""
    x, y = lambda r, s=0.0: m.pt(r, s, m.t)[0], lambda r, s=0.0: m.pt(r, s, m.t)[1]
    K = gf.part_by_id('P-KIT-S').pts[0][1]
    MB, CL = gf.part_by_id('P-MB-N').pts, gf.part_by_id('P-CLO').pts
    x2, ys = MB[0][0] + stud_half(gf.part_by_id('P-MB-N')) - 0.75, y('NT')
    yj = (K + stud_half(gf.part_by_id('P-KIT-S')) + d.N_IN) / 2
    a, b = m.pt('E', 0.0, m.t), m.pt('E', m.geo['E']['L'], m.t)
    xe = a[0] + (b[0] - a[0]) * (yj - a[1]) / (b[1] - a[1])
    return [('SJ1', [(d.HALL_X, ys), (d.HALL_X, K)], True), ('SJ1', [(d.HALL_X, K), (d.HALL_X, d.N_IN)], False),
            ('SJ2', [(x2, ys), (x2, MB[1][1])], True), ('SJ2', [(x2, MB[1][1]), (x2, K)], False), ('SJ2', [(x2, K), (x2, d.N_IN)], False),
            ('SJ3', [(d.W_IN, yj), (xe, yj)], False),
            ('SJ4', [(d.W_IN, d.N_IN + d.T6 / 2), (d.WH_E_IN, d.N_IN + d.T6 / 2)], True),
            ('SJ5', [(x2, MB[1][1]), MB[2], MB[3]], True), ('SJ6', [CL[0], CL[1]], True)]


FLOOR_SPEC = [
    ('JOINTS', [
        f'Pink: sawn {SAW_DEPTH:g}" deep, 1/8" wide, early-entry saw the day of the pour. Dashed: under a stud wall. '
        'Straight, block to block. SJ1, SJ2, SJ4 start at inside corners; sill screws 1" off a joint. Shower joint: A-501. EOR confirms (S-001).',
        'Fill late, before last polish: semi-rigid polyurea, color to match, shaved flush.']),
    ('POUR AND CURE', [
        'This slab is the finished floor. One mix, one supplier, one day; water/cement 0.50 at most; no calcium chloride, no water added on the site.',
        'Hard steel trowel, no burn marks. Flat to 3/16" under a 10 ft straightedge, level to 1/4" across the house, checked the next day. '
        'Finisher: show a floor that was polished.',
        'Wet cure 7 days under white, non-staining covers. No curing compound, no bare plastic: both leave marks.']),
    ('POLISH', [
        'After 28 days. Grind and densify once the roof is on, before FR2/FR3 walls (A-106). Stain, last polish and stain guard after paint.',
        'Light grind to SALT AND PEPPER (fine sand specks), SATIN, about 400 grit, by hand along block. Wet DCOF 0.42 or more.',
        'STAIN: diluted Warm Oatmeal / Driftwood Taupe water-based stain (e.g. SureCrete Eco-Stain Safari Tan or Direct Colors ColorWave Almond, '
        '1:1 or 1:2 with water) or equal. Translucent warm limestone wash: fine sand stays visible. Blend shower topping (A-501) to match. '
        'Owner\'s OK on a 3 x 3 ft sample in the closet first.']),
    ('PROTECT', [
        'From the pour to the last day: breathable floor board, joints taped to each other, never to the floor.',
        'No steel, wet wood, pipe oil, pencil or paint marks, or lifts without drip pans on it. The contractor repairs stains and chips.'])]


def draw_floor(sh, m: Model, rect):
    """The joint plan at 1/8" = 1'-0" and the floor's notes, in rect of A-602."""
    page, pen = sh['page'], sh['pen']
    v = gs.plan_base(m, kinds=(), labels=False, ratio=96)
    for tag, pts, hid in floor_joints(m):
        v.pline(pts, stroke=C_JOINT, sw=2.6, extra='stroke-dasharray="9 5"' if hid else '')
    for tag, p in (('SJ1', (131, 200)), ('SJ2', (206, 280)), ('SJ3', (62, 236)), ('SJ4', (28, 323)), ('SJ5', (277, 62)), ('SJ6', (372, 62))):
        v.text(p, tag, size=22, fill=C_JOINT, weight='bold', dy=7, halo=True)
    k = 72 / 96 / gs.S
    src, ink, k = gs.plan_ink(v, k)
    pen.text((rect.x0, rect.y0), 'FLOOR: THE SLAB, JOINTS AND POLISH', 10, 'tbb')
    r = gs.place_ink(page, src, ink, k, fitz.Rect(rect.x0, rect.y0 + 8 * U, rect.x0 + ink.width * k, rect.y1 - 16 * U), valign='top')
    assert r.y1 < rect.y1 - 10 * U, (r, rect)
    pen.text((r.x0, rect.y1 - 2 * U), '1/8" = 1\'-0" on ANSI C. Plan north up. Inside walls: A-106.', 8)
    rest = notes_block(pen, fitz.Rect(r.x1 + 14 * U, rect.y0 + 4 * U, rect.x1, rect.y1), FLOOR_SPEC, size=8.5, cols=2, gap=14 * U)
    assert not rest, rest
