"""Checks of the CMU-E design, its drawings and its 3D model.    python -m pytest cmu-e/test_cmue.py -q"""
import math
import os
import re
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import design as d                                                    # noqa: E402
import gen_cmue as g                                                  # noqa: E402
import model as m                                                     # noqa: E402
import services as sv                                                 # noqa: E402

OTHER = re.compile(r'cmu2|cmu/|\bIFP\b|\boption [A-E]\b|\b(previous|earlier|older|former|original) (design|version|plan|drawing|layout)s?\b|\bcost.?down\b|\bused to be\b|\bformerly\b', re.I)


# ------------------------------------------------------------ the design
def test_design_and_services_hold_together():
    assert m.check() and sv.check()


def test_heat_pumps():
    """The maker's sizes; each head on a stud wall, its condensate falling all the way to a trap; 10 ft from each outdoor unit to the dryer's hood."""
    assert (d.HEAD['w'], d.HEAD['d'], d.HEAD['h']) == (pytest.approx(39 + 9 / 32, abs=.01), 9.75, 12) and (d.ODU['w'], d.ODU['d'], d.ODU['h']) == (31.5, 11.25, 28.125)
    studs = {p['id'] for p in d.PARTITIONS}
    ends = {'washer standpipe': (d.X_LAU, sv.BOX_Y), 'tailpiece of the master bath sink': (138.0, d.Y_WET)}
    for h in sv.HEADS:
        assert h['wall'] in studs and h['fall'] >= 1 / 8 and math.dist(h['drain'][-1], ends[h['to']]) < 1, h['id']
        assert sv.drain_z(h, len(h['drain']) - 1) > 36, h['id']                               # still above the standpipe's rim, the sink's trap
    hood = m.W['W'].at(sv.wall_at('W', next(h['at'] for h in sv.HOLES if h['id'] == 'DV')))
    for k, (x0, y0, x1, y1) in sv.ODU_BOX.items():
        assert math.hypot(max(x0 - hood[0], 0, hood[0] - x1), max(y0 - hood[1], 0, hood[1] - y1)) >= 120, k


def test_floor_area_and_setbacks():
    assert m.AREAS['eifs'] <= 950
    ring = m.site_ring(m.SKIN)
    assert min(n for _, n in ring) >= 11.5 and min(map(m.to_w_line, ring)) >= 25.5       # as approved


def test_walls_are_whole_modules_and_close():
    for w in m.WALLS:
        assert w.L % 8 == 0, w.name
    for o in d.OPENINGS:
        if o['mark'] not in ('D1', 'RW1'):
            assert o['s'] % 8 == 0 and o['w'] % 8 == 0, o['mark']
    q, o = next(p for p in d.POURS if p['id'] == 'PANEL'), m.OPEN['RW1']      # the round window: its panel is on the module
    assert q['s0'] % 8 == q['s1'] % 8 == 0 and q['s0'] + q['s1'] == o['s'] + o['e'] and o['sill'] - q['z0'] >= 2 and q['z1'] - o['head'] >= 6
    x = sum(w.u[0] * w.L for w in m.WALLS), sum(w.u[1] * w.L for w in m.WALLS)
    assert abs(x[0]) < 1e-9 and abs(x[1]) < 1e-9


def test_no_course_has_a_joint_over_a_joint():
    for name, cs in m.COURSES.items():
        for (_, _, a), (_, _, b) in zip(cs, cs[1:]):
            low = {e for s in a for e in s} - {s for s, _ in a[:1]} - {e for _, e in a[-1:]}
            up = {e for s in b for e in s} - {s for s, _ in b[:1]} - {e for _, e in b[-1:]}
            ends = {o[k] for o in d.OPENINGS if o['wall'] == name for k in ('s', 'e')} | {p[k] for p in d.POURS if p['wall'] == name for k in ('s0', 's1')}
            inner = {0, m.W[name].L}
            assert len((low & up) - ends - inner) <= 2, (name, sorted((low & up) - ends - inner))


def test_bars_stand_at_most_48_apart_and_beside_every_opening():
    for w in m.WALLS:
        b = sorted(s for s, k in m.BARS[w.name])
        ops = [(o['s'], o['e']) for o in d.OPENINGS if o['wall'] == w.name]
        for p, q in zip(b, b[1:]):
            assert q - p <= 48 or any(p < o[1] and q > o[0] for o in ops), (w.name, p, q)


def test_beam_is_deep_enough_everywhere():
    for w in m.WALLS:
        for s in range(0, int(w.L) + 1, 4):
            assert m.beam_top(w.name, s) - m.beam_bottom(w.name, min(s, w.L - 1)) >= d.BEAM_MIN - 1e-6 or w.name == 'R', (w.name, s)


def test_round_window_over_the_entry():
    """Under the ridge, over the middle of D1's wall, clear of the vault's gypsum and of the porch roof."""
    o, r = m.OPEN['RW1'], m.OPEN['RW1']['w'] / 2
    x, z = d.RIDGE_X, (o['sill'] + o['head']) / 2
    assert d.NOOK + (o['s'] + o['e']) / 2 == x and m.OPEN['D1']['s'] <= x - d.NOOK <= m.OPEN['D1']['e']
    for a in range(0, 360, 5):
        px, pz = x + r * math.cos(math.radians(a)), z + r * math.sin(math.radians(a))
        assert d.vault(px) - pz > 1.5, a
    assert o['sill'] - (d.PORCH['under'] + 9) >= 3                     # the porch roof's top at the wall


def test_beam_reaches_the_window_heads():
    for o in d.OPENINGS:
        if o['wall'] in 'WES':
            assert m.beam_bottom(o['wall'], (o['s'] + o['e']) / 2) == o['head'] == d.WIN_HEAD and d.BEAM_TOP - o['head'] == 24, o['mark']


def test_no_attic_insulation_is_blown_or_sprayed(books):
    """Two crossing layers of batts, R-15 and R-23; the fresh air unit under them, over the half bath."""
    doc, _ = books['set']
    text = ' '.join(p.get_text().replace('\xad', '-').replace('\xa0', ' ').replace('\n', ' ') for p in doc)
    assert 'mineral wool batts' in text and not re.search(r'(?<!no )blown|closed-cell', text, re.I)
    assert d.LOW_CEILING >= 84 and sv.ERV_Z >= d.LOW_CEILING and sv.ERV_Z + d.ERV['h'] < d.CEILING


def test_switches_stand_clear_of_the_loose_shelves():
    x0, _, x1, _ = d.FIX['SHELVES']['box']
    for x, y, w, s in sv.SWITCHES:
        if w == 'P-MID N':
            assert not x0 - 1.3 - .75 * (len(s) - 1) < x < x1 + 1.3 + .75 * (len(s) - 1), s


def test_escape_window_of_the_bedroom():
    o = m.OPEN['WB']
    assert o['sill'] <= 44 and o['h'] >= 24
    x0, _, x1, y1 = d.FIX['BED']['box']
    assert d.X1 - x1 >= 20                                            # room to reach it


def test_bath_spaces():
    for wc, wall, sink in (('MB WC', d.X_SIDE + d.H6, d.FIX['MB SINK']['box'][0]), ('HB WC', None, None)):
        x0, y0, x1, y1 = d.FIX[wc]['box']
        c = (x0 + x1) / 2
        if wall:
            assert c - wall >= 18 and sink - c >= 15
        else:
            assert d.X_BED - d.H6 - c >= 15
    c, r = d.SHOWER['circle'], 30
    x0, x1 = d.X_SIDE + d.H6, d.X_BED - d.H6
    assert c[0] - r >= x0 and c[0] + r <= x1 and c[1] - r >= d.Y0
    for i in ('MB WC', 'MB SINK'):
        b = d.FIX[i]['box']
        near = max(b[0], min(c[0], b[2])), max(b[1], min(c[1], b[3]))
        assert math.dist(near, c) >= r, i


def test_round_table_and_its_chairs():
    """The chairs stand clear of each other, of the other pieces and of the kitchen's circles on X-3; their arms go under the top."""
    import pieces
    x0, y0, x1, y1 = d.FIX['ROUND TABLE']['box']
    c = (x0 + x1) / 2, (y0 + y1) / 2
    assert x1 - x0 == y1 - y0 == 32 and d.CHAIR['arm_z'][1] < d.ROUND['h'] - d.ROUND['t'] - 1.6
    assert d.ROUND['h'] == 30 and d.CHAIR['seat_z'] == 19                                # taped, as the width
    rings = [[p for o in one for p in o] for one in pieces.chair_plans()]
    assert len(rings) == 4
    for k in (slice(1), slice(1, None)):                              # cushions; arms and rails, which may pass over a cushion
        part = [[p for o in one[k] for p in o] for one in pieces.chair_plans()]
        assert min(math.dist(p, q) for i, a in enumerate(part) for b in part[i + 1:] for p in a for q in b) > .3
    assert min(math.dist(p, c) for r in rings for p in r) > 4
    for f in d.FIXTURES:
        a0, b0, a1, b1 = f['box']
        if f['id'] != 'ROUND TABLE':
            assert min(math.hypot(max(a0 - x, 0, x - a1), max(b0 - y, 0, y - b1)) for r in rings for x, y in r) > 24, f['id']
    for o, k in (((104, 309), 18), ((52, 282), 18), ((66, 330), 18), ((62, 300), 30), ((170, 222), 30)):
        assert min(math.dist(p, o) for r in rings for p in r) > k, o
    for f in d.FIXTURES:                                              # the two 5'-0" circles clear every piece
        a0, b0, a1, b1 = f['box']
        for x, y in ((62, 300), (170, 222)):
            assert math.hypot(max(a0 - x, 0, x - a1), max(b0 - y, 0, y - b1)) > 30, f['id']
    for place, one in zip(pieces.places(), pieces.chairs()):
        vs = [v for _, me in one for v in me.verts]
        assert max(v[2] for v in vs) == pytest.approx(d.CHAIR['crest_z'][1]) and all(me.volume() > 0 for _, me in one)
        assert max(math.dist(v[:2], place((0, d.CHAIR['mid']))) for v in vs) < 18


def test_trees_lose_little():
    for r in m.tree_rows():
        assert r['pct'] < 10, r
        assert r['away'] - r['dbh'] / 24 > r.get('hold', 0) + 1, r           # the roots that hold a tree up are left alone


def test_porch_ends_even_with_the_nook():
    assert d.PORCH['y1'] == d.L + d.NOOK == m.OUT[1][1]
    assert min(n for _, n in [m.site_ring(m.DIG)[1]]) == pytest.approx(m.site_ring([(0, d.PORCH['y1'] + 12)])[0][1])      # the porch slab is in the digging


def test_septic_distances():
    import siteplan as sp
    tr, tank = m.septic()
    house, palm = m.site_ring(m.SKIN), d.PALM
    for k, r in {**tr, 'tank': tank}.items():
        assert min(n for _, n in r) >= 5 and min(map(m.to_w_line, r)) >= 5 - 1e-6 and sp.ring_gap(r, house) >= 5 - .01, k
        assert m.ring_dist(palm['at'], r) >= palm['r'] - .02, k
        assert m.ring_dist(d.TREES[0]['at'], r) >= 25, k
    a0, a1, s = min(a for a, _ in house), max(a for a, _ in house), min(n for _, n in house)
    rows = {min(n for _, n in r) for r in tr.values() if max(a for a, _ in r) > a0 and min(a for a, _ in r) < a1 and max(n for _, n in r) < s}
    assert sorted(rows) == pytest.approx([5 + 1 / 12, 10 + 1 / 6]) and s == pytest.approx(18.25)      # two rows between wall S and the lot line, every gap 1" over its least
    span = lambda r, k: (min(p[k] for p in r), max(p[k] for p in r))
    for k, r in tr.items():
        for j, q in tr.items():
            if j < k:
                (r0, r1), (q0, q1) = span(r, 0), span(q, 0)
                beside = r0 < q1 and q0 < r1                                 # side by side, or end to end
                assert sp.ring_gap(r, q) >= (2 - 1e-6 if beside else 1.5), (j, k)
    assert d.SEPTIC['credit'] >= d.SEPTIC['need'] and sum(k[0] == 'R' for k in tr) * 2 >= 4
    assert sp.LV['co1'] <= sp.LV['tin'] < sp.LV['tout'] < sp.LV['head'] < sp.LV['floor'] and sp.LV['floor'] - 11 >= 6


# ------------------------------------------------------------ the sheets
@pytest.fixture(scope='module')
def books():
    return {k: g.book.build(nos, 'x.pdf') for k, nos in (('set', g.book.ORDER), ('reference', g.book.REFERENCE))}


def test_every_sheet_is_registered_and_numbered():
    assert set(g.book.SHEETS) == set(g.book.ORDER) | set(g.book.REFERENCE)


def test_sheets_have_no_words_on_words(books):
    bad = [(s.no, *b) for _, shs in books.values() for s in shs for b in g.sheet.overlaps(s)]
    assert not bad, bad


def test_smallest_print(books):
    for doc, _ in books.values():
        assert g.sheet.min_font_pt(doc) >= g.sheet.MIN_PT - 1e-3


def test_sheet_references_exist(books):
    for doc, _ in books.values():
        for p in doc:
            for no in re.findall(r'\b([GCSAPMEX]-\d{1,3})\b', p.get_text().replace('\xad', '-')):
                assert no in g.book.SHEETS or no in ('R-38', 'E-1'), (p.number, no)


def test_details_named_exist(books):
    """'S-502, detail 4' points at a detail with that number on that sheet."""
    doc, shs = books['set']
    text = {s.no: p.get_text().replace('\xad', '-') for s, p in zip(shs, doc)}
    for no, t in text.items():
        for ref, k in re.findall(r'([SAPM]-\d{3}),? detail (\d)', t.replace('\n', ' ')):
            assert re.search(rf'(?m)^{k}\s+[A-Z]|^{k}$', text[ref]), (no, ref, k)


def test_package_stands_alone(books):
    for doc, shs in books.values():
        for s, p in zip(shs, doc):
            hit = OTHER.search(p.get_text().replace('\xad', '-').replace('\n', ' '))
            assert not hit, (s.no, hit.group())
    for folder, dirs, files in os.walk(HERE):
        dirs[:] = [x for x in dirs if x not in ('__pycache__', 'tour', 'estimate', '.pytest_cache')]
        for f in files:
            assert not OTHER.search(f), f
            if f.endswith(('.py', '.md', '.csv', '.html', '.json', '.txt')) and f != os.path.basename(__file__):
                with open(os.path.join(folder, f), encoding='utf-8') as q:
                    hit = OTHER.search(q.read())
                assert not hit, (f, hit.group())


# ------------------------------------------------------------ the 3D model and the walk
@pytest.fixture(scope='module')
def house():
    import scene
    return scene.build()


def test_solids_are_closed_and_have_a_material(house):
    import look
    import scene
    assert not scene.check(house)
    assert {o['mat'] for o in house.objects} <= set(look.MATERIALS)


def test_no_hole_touches_the_edge_of_its_plate(house):
    """Blender cannot fill such a plate: the hole has to be a notch in the outline."""
    for o in house.objects:
        if 'plate' in o:
            p = o['plate']['outer']
            for h in o['plate']['holes']:
                for (x, z), (u, v) in zip(h, h[1:] + h[:1]):
                    c = (x + u) / 2, (z + v) / 2
                    for a, b in zip(p, p[1:] + p[:1]):
                        q = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2
                        t = min(max(((c[0] - a[0]) * (b[0] - a[0]) + (c[1] - a[1]) * (b[1] - a[1])) / q, 0), 1) if q else 0
                        assert math.dist(c, (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))) > .05, (o['name'], c)


def test_white_paint_starts_at_the_line(house):
    white = [o for o in house.objects if 'plate' in o and o['name'].startswith(('Paint on the beam N', 'Paint in the joints N')) and o['mat'] == 'limewash_high']
    assert len(white) >= 2
    for o in white:
        assert min(z for _, z in o['plate']['outer']) >= d.SPRING_WHITE - .01, o['name']
    assert any(o['name'] == 'Paint on the beam N, low' and o['mat'] == 'limewash' for o in house.objects)


def test_every_window_is_open(house):
    """No wall layer reaches into an opening: block, mortar, beam, paint, foam, finish."""
    def inside(q, ring):
        return sum((a[1] > q[1]) != (b[1] > q[1]) and q[0] < a[0] + (q[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]) for a, b in zip(ring, ring[1:] + ring[:1])) % 2
    seen = set()
    for o in house.objects:
        for w in m.WALLS:
            if 'plate' in o and re.match(rf'(Joints|Tie beam|Sloping beam|EIFS|Foam|Paint in the joints|Air barrier) {w.name}\b|(Pour|Paint on the) (pier|jamb|lintel|panel)', o['name']):
                if o['name'].startswith(('Pour', 'Paint on the')) and w.name != 'N':
                    continue
                seen.add(o['name'])
                for g_ in (g_ for g_ in d.OPENINGS if g_['wall'] == w.name):
                    for i in range(1, 10):
                        for j in range(1, 10):
                            s, z = g_['s'] + g_['w'] * i / 10, g_['sill'] + (g_['head'] - g_['sill']) * j / 10
                            if g_['kind'] == 'round' and math.hypot(i - 5, j - 5) > 4:
                                continue
                            p = o['plate']
                            assert not inside((s, z), p['outer']) or any(inside((s, z), h) for h in p['holes']), (o['name'], g_['mark'], s, z)
    assert len(seen) >= 12, seen


def test_model_agrees_with_the_plan(house):
    c = m.count_blocks()
    assert sum(o['props'].get('blocks', 0) for o in house.objects) == c['whole'] + c['half']
    size = lambda name, k: (min(v[k] for o in house.objects if o['name'].startswith(name) and 'mesh' in o for v in o['mesh'].verts), max(v[k] for o in house.objects if o['name'].startswith(name) and 'mesh' in o for v in o['mesh'].verts))
    assert size('Block wall', 0) == pytest.approx((0, d.W), abs=.01) and size('Block wall', 1) == pytest.approx((0, d.L + d.NOOK), abs=.01)
    assert size('Truss ', 2)[1] <= d.deck_under(d.RIDGE_X) + .01 and size('Nook rafter', 2)[1] <= d.deck_under(m.NOOK_E) + .01    # nothing through the roof
    assert size('Truss ', 0) == pytest.approx((-d.OH, d.W + d.OH), abs=1.5)
    for f in d.FIXTURES:
        if f['kind'] in ('ice', 'shower'):
            continue
        vs = [v for o in house.objects if o['name'].startswith(f['id'].title() + ',') for v in o['mesh'].verts]
        x0, y0, x1, y1 = f['box']
        assert vs and min(v[0] for v in vs) > x0 - 6 and max(v[0] for v in vs) < x1 + 6 and min(v[1] for v in vs) > y0 - 6 and max(v[1] for v in vs) < y1 + 6, f['id']


def test_film_goes_through_the_doors_and_round_the_furniture():
    import tour
    assert not tour.check_path()
    path = [p[0] for k, p, _ in tour.timeline() if k == 'new']
    assert max(math.dist(p, q) for p, q in zip(path, path[1:])) < 12                          # no jump
    at = {k: v[3][:2] for k, v in tour.STOPS.items()}
    for k, room in (('08', 'OFFICE'), ('11', 'BEDROOM'), ('12', 'BEDROOM'), ('13', 'MASTER BATH'), ('14', 'MASTER BATH'), ('05', 'KITCHEN + LIVING'), ('15', 'KITCHEN + LIVING')):
        box = next(r['box'] for r in d.ROOMS if r['name'] == room)
        assert any(x0 < at[k][0] < x1 and y0 < at[k][1] < y1 for x0, y0, x1, y1 in box), k


def test_notes_point_at_files_that_exist():
    for folder in (HERE, os.path.join(HERE, 'notes')):
        for f in os.listdir(folder):
            if f.endswith('.md'):
                with open(os.path.join(folder, f), encoding='utf-8') as q:
                    text = q.read()
                for link in re.findall(r'\]\(([^)#]+)\)', text):
                    assert os.path.exists(os.path.join(folder, link)), (f, link)
                for no in re.findall(r'\b([GCSAPMEX]-\d{1,3})\b', text):
                    assert no in g.book.SHEETS or no in ('R-38',), (f, no)
