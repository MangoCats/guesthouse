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

# what may come after move-in: on X-5 to X-9 only
LATER = re.compile(r'gutter|downspout|splash block|grab bar|\bice\b|projection|projector|solar|photovoltaic|inverter|\bcameras?\b|heat pump (water )?heater|\bramps?\b|screened porch|bifold|(water|leak) sensor|put off|after move-in|\bX-[1-35-9]\b', re.I)
OTHER = re.compile(r'cmu2|cmu/|\bIFP\b|\boption [A-E]\b|\b(previous|earlier|older|former|original) (design|version|plan|drawing|layout)s?\b|\bcost.?down\b|\bused to be\b|\bformerly\b', re.I)


# ------------------------------------------------------------ the design
def test_design_and_services_hold_together():
    assert m.check() and sv.check()


def test_heat_pumps():
    """The maker's sizes, two lines; each head on a stud wall, its condensate falling all the way to a trap; 10 ft from each outdoor unit to the dryer's hood."""
    size = lambda h: tuple(sv.head(h)[k] for k in 'wdh')
    assert {h['id']: size(h) for h in sv.HEADS} == {'HP-1': (39.28125, 9.75, 12), 'HP-2': (33, 9.25, 11.03125), 'HP-3': (39.28125, 9.75, 12)}
    assert (d.ODU['w'], d.ODU['d'], d.ODU['h']) == (31.5, 11.25, {'FX': 28.125, 'JX': 21.625}) and sv.LINE['ODU-2'] == sv.LINE['HP-2'] == d.SPLITS['LIVING'][3] == 'JX'
    assert [k for k, c in sv.CIRCUITS.items() if c[0].startswith('Heat pump, living')] == [9] and sv.CIRCUITS[9][1:3] == (20, 1)      # 115 V: one pole
    assert d.ODU['pad'] - d.FF_GRADE + d.ODU['h']['JX'] <= m.OPEN['WV']['sill'] - 6                                # below the view
    studs = {p['id'] for p in d.PARTITIONS}
    ends = {'washer standpipe': (d.X_LAU, sv.BOX_Y), 'tailpiece of the master bath sink': (138.0, d.Y_WET)}
    for h in sv.HEADS:
        assert h['wall'] in studs and h['fall'] >= 1 / 8 and math.dist(h['drain'][-1], ends[h['to']]) < 1, h['id']
        assert sv.drain_z(h, len(h['drain']) - 1) > 36, h['id']                               # still above the standpipe's rim, the sink's trap
    hood = m.W['W'].at(sv.wall_at('W', next(h['at'] for h in sv.HOLES if h['id'] == 'DV')))
    for k, (x0, y0, x1, y1) in sv.ODU_BOX.items():
        assert math.hypot(max(x0 - hood[0], 0, hood[0] - x1), max(y0 - hood[1], 0, hood[1] - y1)) >= 120, k
    a, c, mid = sv.ODU_BOX['ODU-1'], sv.ODU_BOX['ODU-3'], m.OPEN['WM']['mid'][0]
    assert a[0] - mid == pytest.approx(mid - c[2]) and a[1::2] == c[1::2] and a[3] < 0       # both on wall S, as far from the bath's window


def test_outlets_reach_every_wall():
    """Bedroom and office: no more than 12 ft of wall between two outlets, doorways left out (NEC 210.52(A)).  The niche: one in the middle of each space."""
    at = {q[0]: q[1:5] for q in sv.OUTLETS}
    assert not {1, 33} & set(at) and len(at) + 5 == len(sv.OUTLETS)                          # only the niche's number is there six times
    bed = {'14 to 15': (d.X1 - at[14][0]) + (d.Y_MID - d.H6 - at[15][1]), '15 to 16': (at[15][1] - at[16][1]) + (d.X1 - at[16][0]), '13 to 14': at[14][0] - at[13][0]}
    office = {'2 to 3': (at[2][1] - d.Y0) + (at[2][0] - d.X0) + (at[3][1] - d.Y0), '3 to 4': (d.Y_OFF - d.H6 - at[3][1]) + (at[4][0] - d.X0), '5 to 2': at[5][1] - at[2][1]}
    assert all(0 < v <= 144 for v in {**bed, **office}.values()), (bed, office)
    z = sorted(q[4] for q in sv.OUTLETS if q[0] == 35)
    gaps = list(zip(sv._gap[::2], sv._gap[1::2]))
    assert len(z) == len(d.NICHE['shelves']) + 1 == 6 and all(abs(h - (a + b) / 2) <= 1 / 16 for h, (a, b) in zip(z, gaps))


def test_outside_outlets():
    """32: within 25 ft of every outdoor unit along the walls (210.63), in one cell with AC1.  Each disconnect beside its unit, never behind it.  34 over the porch counter."""
    at, fx = {q[0]: q for q in sv.OUTLETS}, {q[0]: q for q in sv.FIXED}
    (_, x, _, w, z, *_), (_, ax, _, aw, az, *_) = at[32], fx['AC1']
    assert (w, x) == (aw, ax) == ('S', ax) and abs(az - z) >= 8
    for k, (x0, y0, x1, y1) in sv.ODU_BOX.items():
        far = max(abs(x - x0), abs(x - x1)) if y1 < 0 else (d.W - x) + y1                    # round the corner K6 to ODU-2
        assert far <= 300, (k, far)
        n = fx['AC' + k[-1]]
        gap = max(x0 - n[1], n[1] - x1) if n[3] == 'S' else max(y0 - n[2], n[2] - y1)
        assert (n[3] == 'S') == (y1 < 0) and 0 < gap <= 72, (k, gap)
    c = at[34]
    assert c[3] == 'R' and 42 <= c[4] <= 46 and 8 < c[2] - d.L <= 16


def test_porch_slab_finish(books, house):
    """One step of 4" at D1, as in every drawing; floated, stained and then made to repel water."""
    text = words(books['set'])
    assert d.PORCH_SLAB['top'] == m.PORCH_Z[0] == -4 > m.PORCH_Z[1] >= -d.FF_GRADE + 1.5
    for s in ('magnesium float', '28 days', 'Safari Tan', 'Siloxane PD', 'Siloxa-Tek 8500'):
        assert s in text['A-302'], s
    assert text['A-302'].index('Safari Tan') < text['A-302'].index('Siloxane PD') and not [no for no, t in text.items() if 'broom' in t.lower()]
    o = next(o for o in house.objects if o['name'].lower().startswith('porch slab'))
    assert max(v[2] for v in o['mesh'].verts) == pytest.approx(-4, abs=.1)


def test_line_set_of_the_office_passes_inside_its_wall():
    """LS-3 goes through wall S inside P-SIDE, clear of the shower's tile on one side and of the office's plywood on the other."""
    h, (x0, _, x1, _) = next(h for h in sv.HOLES if h['id'] == 'LS-3'), m.PART['P-SIDE']['box']
    assert h['wall'] == 'S' and x0 + d.PLY + .5 <= h['at'] - h['dia'] / 2 and h['at'] + h['dia'] / 2 <= x1 - d.PLY - .1


def test_ground_is_raised_beside_the_house(house):
    """The floor is high enough over today's ground; the ground falls 6" within 10 ft; the slab edge stands in the ground that is there; no fill on the roots that hold T6 up; the feeder is covered."""
    assert d.FF_GROUND - d.FF_GRADE == d.RAISE == 7 and d.FF_GROUND >= 12 and m.BANK_W <= 120
    assert d.EDGE_D - d.FF_GRADE >= 12 and d.EDGE_D > d.FF_GROUND                          # 12" into the finished ground (R403.1.4); through the fill
    bank = m.site_ring(m.BANK_RING)
    for t in d.TREES:
        assert m.ring_dist(t['at'], bank) >= t.get('hold', 0) + t['dbh'] / 24, t['id']
    assert all(r['raised'] < 8 and r['pct'] + r['raised'] < 20 for r in m.tree_rows())
    z = next(e for e in sv.EDGE if e['id'] == 'KO3')['z']
    assert -z - 2.375 / 2 - d.FF_GRADE >= 18                                               # NEC 300.5
    top = lambda name: {round(v[2], 2) for o in house.objects if o['name'] == name for v in o['mesh'].verts}
    assert max(top('Raised ground, strip')) == -d.FF_GRADE and min(top('Raised ground, strip') - {min(top('Raised ground, strip'))}) == -d.FF_GRADE - d.BANK['fall']
    now = next(o for o in house.objects if o['name'] == "Today's ground")['plate']
    assert now['hi'][0] == pytest.approx(-d.FF_GROUND, abs=.1)


def test_level_beams_are_block(books, house):
    """Walls W, E and S: two courses of bond beam units up to the plate, a third one over each window and 16" past it; poured only at the corners K2 and K5, with the sloping beams."""
    assert (d.BEAM_TOP - d.BLOCK_H) / 8 == 2 and d.BLOCK_H - d.WIN_HEAD == 8
    for w in (m.W[k] for k in 'WES'):
        units = {z: sorted(r for r in row if m.beam_unit(w.name, *r, z)) for _, z, row in m.COURSES[w.name]}
        for z in (d.BLOCK_H, d.BLOCK_H + 8):
            r = units[z]
            assert all(p[1] == q[0] for p, q in zip(r, r[1:])) and r[0][0] <= 8 and r[-1][1] >= w.L - 8, (w.name, z)      # from corner to corner: 8" there belong to the next wall, or to a pour
            assert (w.name != 'W' or r[-1][1] == w.L - 8) and (w.name != 'E' or r[0][0] == 8), (w.name, z)
        for o in (o for o in d.OPENINGS if o['wall'] == w.name):
            over = [r for r in units[d.WIN_HEAD] if r[1] > o['s'] - 20 and r[0] < o['e'] + 20]
            assert over[0][0] <= o['s'] - d.BEAM_LAP and over[-1][1] >= o['e'] + d.BEAM_LAP and all(p[1] == q[0] for p, q in zip(over, over[1:])), o['mark']
    assert {o['name'] for o in house.objects if o['name'].startswith('Tie beam')} == {'Tie beam N', 'Tie beam B', 'Tie beam R'}
    for k in 'WES':
        assert max(v[2] for o in house.objects if o['name'] == f'Block wall {k}' for v in o['mesh'].verts) == d.BEAM_TOP, k
    text = words(books['set'])
    assert all('bond beam' in text[no] for no in ('S-001', 'S-302', 'S-502', 'A-102', 'A-301')) and 'U-block' in text['S-501']


def test_ceilings_are_painted_and_block_is_limewashed(house):
    assert {o['mat'] for o in house.objects if o['coll'].startswith('13')} == {'ceiling_paint'}
    assert {o['mat'] for o in house.objects if o['name'].startswith('Paint on block')} == {'limewash', 'limewash_high', 'bath_paint'}


def test_water_alarm(books, house):
    """Its box hangs on the room side of the heater's panel, over the loose shelves, where its battery can be changed."""
    vs = [v for o in house.objects if o['name'] == 'Water alarm' for v in o['mesh'].verts]
    face = d.Y_WH - d.T4 / 2
    assert vs and max(v[1] for v in vs) == face and min(v[1] for v in vs) >= face - 1.5 and min(v[0] for v in vs) > d.X0 and min(v[2] for v in vs) > d.SHELVING['h']['PANTRY']
    assert 'WATER ALARM' in words(books['set'])['M-103']


def test_floor_area_and_setbacks():
    assert m.AREAS['eifs'] <= 950
    ring = m.site_ring(m.SKIN)
    assert min(n for _, n in ring) >= 11.5 and min(map(m.to_w_line, ring)) >= 25.5       # as approved


def test_walls_are_whole_modules_and_close():
    for w in m.WALLS:
        assert w.L % 8 == 0, w.name
    for o in d.OPENINGS:
        if o['mark'] not in ('D1', 'RW1'):
            assert o['s'] % 8 == o['e'] % 8 == 0, o['mark']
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


def test_fresh_air_goes_the_short_way():
    """From the ERV to office and bedroom: level through the walls, under 5'-6", one turn.  Each pipe stands square in a free stud bay, over the joists of the dropped ceiling, under the top plates."""
    import arch
    for i in ('SR-1', 'SR-2'):
        run, turns = sv.supply_run(i)
        assert run <= 66 and turns == 1, i
    assert {q[0] for q in sv.DUCTS} == {q[0] for q in sv.UP} == {'OA', 'EA'}                       # the rooms' air stays out of the attic
    port = {k: next(q[2][0][0] for q in sv.LOW_DUCTS if q[:2] == (k, '6"')) for k in ('OA', 'EA', 'SA', 'RA')}
    assert port['EA'] == port['SA'] == sv.PORT_W and port['OA'] == port['RA'] == sv.PORT_E         # both fans blow out on its cord side, W
    end = {k: next(q[2][0][1] for q in sv.LOW_DUCTS if q[:2] == (k, '6"')) for k in port}
    assert end['OA'] == end['EA'] == sv.ERV_BOX[3] and end['SA'] == end['RA'] == sv.ERV_BOX[1]     # each stream crosses it: in at one end, out at the other
    w, h = sv.GRILLE
    for i, x, y, *_ in sv.GRILLES:
        if i in sv.GRILLE_WALL:
            wall, z = sv.GRILLE_WALL[i]
            p = m.PART[wall.split()[0]]
            k = 0 if p['ew'] else 1
            s, lo, hi = (x, y)[k], p['box'][k], p['box'][k + 2]
            studs = arch.stud_list(p) + [lo + 16 * n for n in range(1, int((hi - lo) / 16) + 1)]   # with the cripples over an opening
            assert min(abs(s - q) for q in studs) >= w / 2 + .75, i
            assert d.LOW_CEILING + d.GYP <= z - 2 and z + h / 2 <= d.BEAM_TOP + .5 - 3, i
            pipe = next(q for q in sv.LOW_DUCTS if q[2][-1] == (x, y))
            assert pipe[3] == z and pipe[2][-2][k] == s, i


def test_outside_ducts_run_straight_beside_the_kitchen_wall():
    """From the riser to the eave with one bend, in the gap between P-MID and the truss before it; the water lines cross one of them, once."""
    s, n = sv.strip()
    assert 12 <= n - s < 24 and n == m.PART['P-MID']['box'][1]
    for k, _, pts in sv.DUCTS:
        assert pts == [next(q[1:] for q in sv.UP if q[0] == k), next(q['at'] for q in sv.CAPS if q['id'] == k)], k
        (x0, y0), (x1, y1) = pts
        assert abs(x1 - x0) <= sv.way(pts) < abs(x1 - x0) + .1, k                                  # straight, no way round
        assert s < min(y0, y1) - 3 and max(y0, y1) + 3 < n, k
    assert sv.FLAT[0] * sv.FLAT[1] >= math.pi * 3 ** 2 and sv.FLAT[0] + 2 * sv.FOAM <= n - s       # as much room for the air as the round one
    legs = [(a, b) for a, b in zip(sv.TRUNK, sv.TRUNK[1:]) if min(a[1], b[1]) < sv.EAVE_Y < max(a[1], b[1])]
    assert len(legs) == 1 and legs[0][0][0] == legs[0][1][0]
    assert sv.KIT_TEE[1] > d.Y_MID + d.H6 and sv.KIT_TEE[0] == legs[0][0][0]                       # the kitchen's branch needs no second crossing


def test_erv_hangs_on_chains_and_comes_out_through_its_hatch():
    """With its ports and the plates of its chains it goes straight up and down through the hatch; the chains hang from rails that reach from wall to wall."""
    h, (x0, y0, x1, y1) = d.ERV_HATCH, sv.ERV_BOX
    assert h['h'] >= d.ERV['over'] + 1.5 and h['w'] >= d.ERV['chain'][1] + 1.5 and d.ERV['over'] > d.ERV['w'] == y1 - y0
    assert h['y'] < (y0 + y1 - d.ERV['over']) / 2 and (y0 + y1 + d.ERV['over']) / 2 < h['y'] + h['h']
    assert len(sv.CHAINS) == 4 and all(h['x'] < x < h['x'] + h['w'] and not (x0 <= x <= x1) and not (y0 <= y <= y1) for x, y in sv.CHAINS)
    assert {y for _, y in sv.RAILS} == {y for _, y in sv.CHAINS}
    for x, y in sv.RAILS:
        for face, w in ((x, 'P-SIDE' if y < d.Y_OFF else 'P-LAU'), (d.X_BW, 'P-BED')):             # a wall stands at each end, and reaches up to the flat ceiling
            a, b, c, e = m.PART[w]['box']
            assert face in (a, c) and b <= y - 1.75 and y + 1.75 <= e and 'h' not in m.PART[w], (w, y)
    assert d.ERV['chain'][0] > d.ERV['w'] and sv.ERV_Z + d.ERV['h'] <= d.CEILING - 1.5


def test_alarms_stand_clear_of_grilles_and_bath_doors():
    """3 ft and more, as E-103 says."""
    for i, x, y, _ in sv.ALARMS:
        for g_ in sv.GRILLES:
            assert math.dist((x, y), g_[1:3]) >= 36, (i, g_[0])
        for o in d.DOORS:
            if 'bath' in o['where'].lower():
                at = (o['mid'], o['c']) if o['ew'] else (o['c'], o['mid'])
                assert math.dist((x, y), at) >= 36, (i, o['mark'])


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
    for wc, wall in (('MB WC', d.X_SIDE + d.H6), ('HB WC', d.X_BW)):           # the middle of each toilet 18" from the finished side wall
        x0, y0, x1, y1 = d.FIX[wc]['box']
        assert abs((x0 + x1) / 2 - wall) == pytest.approx(18), wc
        assert next(q[3] for q in sv.DRAINS if 'toilet' in q[1] and abs(q[3] - wall) < 19 and abs(q[4] - (y0 + y1) / 2) < 10) == pytest.approx((x0 + x1) / 2), wc
    assert d.FIX['MB SINK']['box'][0] - d.FIX['MB WC']['box'][2] >= 6
    c, r = d.SHOWER['circle'], 30
    x0, x1 = d.X_SIDE + d.H6, d.X_BW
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
        assert r['pct'] < 15, r
        assert r['away'] - r['dbh'] / 24 > r.get('hold', 0) + .4, r           # the roots that hold a tree up are left alone


def test_two_wide_windows_with_the_door_between():
    a, b, o = m.OPEN['W1'], m.OPEN['W2'], m.OPEN['D1']
    assert (a['w'], a['sill'], a['head']) == (b['w'], b['sill'], b['head']) == (72, 40, 80)
    assert b['s'] - a['e'] == 72 and a['e'] + b['s'] == o['s'] + o['e']
    assert all(p['s1'] - p['s0'] == 14 for p in d.POURS if p['id'].startswith('PIER')) and set(d.BRACKETS) == {'W1'}
    for k, at in d.BRACKETS.items():                                  # at the middles of cells, under the window
        assert all((s - 4) % 8 == 0 and m.OPEN[k]['s'] < s < m.OPEN[k]['e'] for s in at), k


def test_porch_covers_both_windows():
    P, lap = d.PORCH, [d.NOOK + m.OPEN['W2']['e'], d.NOOK + m.OPEN['D1']['e'], d.NOOK + m.OPEN['W2']['s']]
    assert P['x1'] >= lap[0] + 12 and len(P['posts']) == 2
    assert P['posts'][0][0] == (lap[1] + lap[2]) / 2                  # midway between the door and W2
    xs = [d.NOOK] + [x for x, _ in P['posts']]
    assert max(q - p for p, q in zip(xs, xs[1:])) <= 153 and all(y == P['y1'] - 12 for _, y in P['posts'])


def test_porch_hangs_on_grouted_block():
    """The ledger lies across a bed joint: one row of its bolts in each of the two courses, 1-1/2" and more from the joint and from the ledger's edges; the beam's hanger on a grouted cell."""
    a, b = d.GROUTS
    joint, top, (z0, z1) = (a['z0'] + a['z1']) / 2, d.PORCH['under'] + 5.55, d.LEDGER_BOLTS['z']
    assert a['wall'] == 'N' and a['s0'] <= 0 and a['s1'] >= d.PORCH['x1'] - d.NOOK and len(a['bars']) == 2
    assert a['z0'] + 1.5 <= z0 <= joint - 1.5 and joint + 1.5 <= z1 <= a['z1'] - 1.5 and top - 7.25 + 1.5 <= z0 and z1 <= top - 1.5
    assert b['wall'] == 'R' and m.W['R'].s_of((d.NOOK, d.PORCH['posts'][0][1])) == (b['s0'] + b['s1']) / 2 and b['z0'] < top - 14.8 and b['z1'] > top - 7


def test_dryer_air_and_outlet(house):
    """T-3 over the door D3, on both faces of the wall, clear of the shelves and the refrigerator; the dryer's outlet over the dryer."""
    q, s = sv.T3, d.FIX['SHELVES']['box']
    assert q['x'] + q['w'] / 2 <= s[0] and q['x'] - q['w'] / 2 >= d.FIX['REF']['box'][2] and q['z'] - q['h'] / 2 > d.SHELVING['h']['SHELVES']
    y = [v[1] for o in house.objects if o['name'] == 'Dryer air T-3' for v in o['mesh'].verts]
    assert min(y) < d.Y_MID - d.H6 and max(y) > d.Y_MID + d.H6
    z = next(o[4] for o in sv.OUTLETS if o[-1] == 'dryer')
    assert z - 3 > d.PEDESTAL['h'] + d.WASHER['h']


def test_water_heater_pan_and_disconnect(books):
    """The pan stands higher than its hole in the wall; no switch at the heater, a lock on its breaker."""
    assert d.WH['stand'] > next(h['z'] for h in sv.HOLES if h['id'] == 'PAN')
    assert 'WHD' not in {f[0] for f in sv.FIXED} and 'WHB' in {f[0] for f in sv.FIXED}
    text = words(books['set'])
    assert all('lock-off' in text[no] for no in ('M-103', 'E-101')) and not any('WHD' in t for t in text.values())


def test_loose_shelves_across_the_nook():
    s, t = d.FIX['PANTRY']['box'], d.FIX['TBL']['box']
    assert (s[2] - s[0], s[3] - s[1]) == (48, 18) and s[1] - t[3] == 2
    wall = next(r['box'][0] for r in d.ROOMS if r['name'] == 'WATER HEATER')[1] - d.T4
    assert 1 <= wall - s[3] <= 1.5 and s[0] >= d.X0 and s[2] <= d.XN


def test_lower_cost_sink_fits_where_the_chosen_one_is_drawn(books):
    """The Regency takes no more room than the Advance Tabco and ends under the sill of WK; A-603 says what it gives up, thinner steel and a lower rim."""
    a, b = d.KSINK, d.KSINK_LOW
    assert b['w'] <= a['w'] and b['d'] <= a['d'] and b['bowl'] == a['bowl']
    assert max(a['h'], b['h']) < next(o['sill'] for o in d.OPENINGS if o['mark'] == 'WK') - 1
    assert b['gauge'] > a['gauge'] and b['rim'] < a['rim']                # a higher gauge number is a thinner sheet
    t, fi = words(books['set'])['A-603'], g.sheet.fi
    assert f"{a['gauge']} GAUGE STEEL and its HIGH RIM, {fi(a['rim'])}" in t and f"THINNER STEEL, {b['gauge']} gauge, and a LOWER RIM, {fi(b['rim'])}" in t


def test_shower_tile_and_rain_head(house):
    q = d.SHOWER
    door = m.DOOR['D6']
    assert q['tile_w'] == d.Y0 + 48 and 0 <= door['at'] - q['tile_e'] <= 1
    (x, y, z) = q['head']
    pipe = [v for o in house.objects if o['name'] == 'Shower fittings' for v in o['mesh'].verts if v[2] > z + 1]
    assert max(v[2] for v in pipe) == pytest.approx(d.CEILING) and all(math.hypot(v[0] - x, v[1] - y) < 2 for v in pipe)      # straight down from the ceiling


def test_water_comes_in_at_wall_S_and_data_in_the_office():
    at = {h['id']: h for h in sv.HOLES}
    assert {i for i in at if i.startswith('BIB')} == {'BIB-1', 'BIB-2'} and at['BIB-1']['wall'] == 'S'
    h, (x0, _, x1, _) = at['BIB-1'], m.PART['P-BED']['box']
    assert x0 + d.PLY < h['at'] - h['dia'] / 2 and h['at'] + h['dia'] / 2 < x1 - d.PLY      # inside the stud wall, between the faces of its studs
    edge = {e['id']: e for e in sv.EDGE}
    assert edge['KO2']['wall'] == 'S' and edge['KO2']['at'] == d.X_BED
    assert sv.HOB['x'] == d.X_NIC - d.H6 and edge['KO4']['at'] == sv.HOB['y'] and d.NICHE['at'] < sv.HOB['y'] - 6 and sv.HOB['y'] + 6 < d.NICHE['at'] + d.NICHE['ro'] and sv.HOB['z'] + 6 < d.NICHE['shelves'][0] - 2


def test_niche_and_shelves():
    """P-NIC 18" W of P-LAU, as high as the niche; 18" shelves in front of it, a deep one over it; no stud where the pull box sits."""
    import arch
    n, q = m.PART['P-NIC'], d.NICHE
    assert d.X_LAU - d.X_NIC == 18 and n['h'] == q['h'] == 80 and n['box'][0] - m.PART['P-SIDE']['box'][0] > q['deep']
    assert d.FIX['LINEN']['box'][0] == n['box'][2] and d.FIX['LINEN']['box'][2] == pytest.approx(m.PART['P-LAU']['box'][2])
    assert d.LINEN['deep'] - d.LINEN['t'] == q['h'] and d.LOW_CEILING - d.LINEN['deep'] >= 9
    assert all(abs(s - sv.HOB['y']) > 6.7 for s in arch.stud_list(n)) and max(b - a for a, b in zip(arch.stud_list(n), arch.stud_list(n)[1:])) <= 16.1


def test_closet_shelf_and_rod(books, house):
    """Along wall S from end to end; named on the plan, in the schedule and in its detail, and in the model as drawn."""
    q = d.CLOSET
    assert q['rod'][0] < q['deep'] and q['z'] - q['t'] - q['rod'][1] - q['rod'][2] / 2 >= 1 and len(m.CLOSET_BRACKETS) == q['brackets']
    text = words(books['set'])
    assert '3 CLOSET SHELF' in text['A-104'] and '25 Closet: shelf and rod' in text['A-101'] and '25 Shelf and rod Closet' in text['A-603']
    shelf = next(o for o in house.objects if o['name'] == 'Closet shelf')['mesh'].verts
    assert max(v[2] for v in shelf) == q['z'] and max(v[1] for v in shelf) == d.Y0 + q['deep'] and min(v[0] for v in shelf) == d.X_BE


def test_closet_lights():
    lights = {i: (x, y) for i, x, y, *_ in sv.LIGHTS}
    assert not {'K3', 'P1', 'P2', 'M2'} & set(lights)
    for i, mk in (('C1', 'D7'), ('C2', 'D8')):
        o = m.DOOR[mk]
        assert lights[i][0] == pytest.approx(o['at'] + o['ro'] / 2, abs=.3) and lights[i][1] - 3.75 - (d.Y0 + d.CLOSET['deep']) >= 6, i


def test_existing_patio_is_turned_with_the_residence():
    a = math.degrees(math.atan2(d.RES_E[0], d.RES_E[1]))
    assert 12 < abs(a) < 15
    ring = [d.res(*q) for q in d.PATIO]
    for p, q in zip(ring, ring[1:]):                                  # every side along the residence or square to it
        t = math.degrees(math.atan2(q[1] - p[1], q[0] - p[0])) + a
        assert min(t % 90, 90 - t % 90) < .1, (p, q)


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
    return {k: g.book.build(nos, name) for k, nos, name in (('set', g.book.ORDER, g.SET), ('reference', g.book.REFERENCE, g.REF))}


def plain(t):
    """Text out of a PDF in one line, as it was typed: the font gives some signs back as others that look the same."""
    return ' '.join(t.replace('\xad', '-').replace('\u037e', ';').split())


def words(book):
    """The text of each sheet."""
    return {s.no: plain(p.get_text()) for s, p in zip(book[1], book[0])}


def test_every_sheet_is_registered_and_numbered():
    assert set(g.book.SHEETS) == set(g.book.ORDER) | set(g.book.REFERENCE)


def test_every_sheet_names_its_file(books):
    for k, name in (('set', g.SET), ('reference', g.REF)):
        for p in books[k][0]:
            assert name in p.get_text().replace('\n', '').replace('\xad', '-'), p.number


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


def test_permit_sheets_name_nothing_that_comes_after_move_in(books):
    """It is on X-5 to X-9.  What is built now for it is on the set, in words of its own: the provisions of G-003, in the contract and due at move-in."""
    import general
    import later
    text = {**words(books['set']), **words(books['reference'])}
    for no in g.book.ORDER:
        hit = LATER.search(text[no])
        assert not hit, (no, text[no][max(0, hit.start() - 60):hit.end() + 40])
    assert 'PROVISIONS: IN THE CONTRACT, DUE AT MOVE-IN' in text['G-003']
    for k, (what, sheets) in general.PROVISIONS.items():
        assert f'{general.PROV_NO[k]} {what}' in text['G-003'], k
        assert any('G-003' in text[no] for no in sheets.split(', ')), (k, 'no sheet says that it is a provision')
    assert {k for q in later.LIST for k in q[2]} == set(general.PROVISIONS), 'a provision that serves nothing, or one that does not exist'
    for i, (what, _, _, _, sheets) in enumerate(later.LIST):
        assert f'{i + 1} {what} ' in text['X-5'], what
        for no in sheets.split(', '):
            assert no in g.book.ORDER or no == 'X-4' or re.search(rf'\b{i + 1}\. {what.split()[0].strip(",")}', text[no], re.I), (what, 'is not told on', no)


def test_status_line_stands_out(books):
    """'First pass, not for construction.' and its like: bold, in the middle of the title strip, one size over the normal text, on every sheet."""
    sh = g.sheet
    want = {'S': 'First pass for the EOR: S-001.', 'X': 'Reference, not part of the permit set.'}
    for doc, shs in books.values():
        for s, p in zip(shs, doc):
            line = want.get(s.no[0], 'First pass, not for construction.')
            q, = [q for b in p.get_text('dict')['blocks'] for l in b.get('lines', ()) for q in l['spans'] if plain(q['text']) == line]
            assert 'Bold' in q['font'] and q['size'] == pytest.approx((sh.MIN_PT + 1) * sh.U, abs=.1), (s.no, q['font'], q['size'])
            assert (q['bbox'][0] + q['bbox'][2]) / 2 == pytest.approx((sh.STRIP.x0 + sh.STRIP.x1) / 2, abs=1.5), s.no


def test_ridge_has_one_height(books):
    """Every sheet that gives the ridge gives the same figure, over the floor or over the finished ground."""
    z, fi = d.roof_top(d.RIDGE_X), g.sheet.fi
    text = words(books['set'])
    seen = {(no, h) for no, t in text.items() for h in re.findall(r"""(?<!under the )[Rr]idge,? (\d+'-\d+(?: \d+/\d+)?")""", t)}
    assert {no for no, _ in seen} >= {'G-001', 'C-101', 'A-201', 'A-202'}
    assert {h for _, h in seen} == {fi(z), fi(z + d.FF_GRADE)}, seen
    assert text['A-103'].count(fi(z)) >= 3 and fi(z, 4) not in text['A-103']          # its label and the two ridge corners in the table


def test_details_named_exist(books):
    """'S-502, detail 4' points at a detail with that number on that sheet."""
    doc, shs = books['set']
    text = {s.no: p.get_text().replace('\xad', '-') for s, p in zip(shs, doc)}
    for no, t in text.items():
        for ref, k in re.findall(r'([SAPM]-\d{3}),? detail (\d)', t.replace('\n', ' ')):
            assert re.search(rf'(?m)^{k}\s+[A-Z]|^{k}$', text[ref]), (no, ref, k)


def test_links_open_the_products(books):
    """Every product of links.py opens from both the schedule and the floor plan; names, numbers and drawn fixtures are links in the set and in the reference sheets."""
    import links
    on = {s.no: {k['uri'] for k in p.get_links()} for doc, shs in books.values() for s, p in zip(shs, doc)}
    numbered = set(links.BY_NO.values())
    assert numbered <= on['A-603'] and numbered <= on['A-101']
    assert links.URL['ARMCHAIR'] in on['X-1'] and links.URL['ARMCHAIR'] in on['X-3']
    assert {links.URL[k] for k in ('LIGHT_BAR', 'LIGHT_ROUND')} <= on['E-102'] and links.URL['WASHER_BOX'] in on['P-101']
    missing = {k for k, u in links.URL.items() if not any(u in s for s in on.values())}
    assert not missing, missing
    assert all(u.startswith('https://') for u in links.URL.values())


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
    white = [o for o in house.objects if 'plate' in o and o['name'].startswith('Paint') and o['mat'] == 'limewash_high']
    assert len(white) >= 2
    for o in white:
        assert min(z for _, z in o['plate']['outer']) >= d.SPRING_WHITE - .01, o['name']


def test_pine_strip_hides_the_line(house):
    """4" over the window heads, without a gap round the block walls of the big room, where the two colors meet."""
    assert d.STRIP['z'] == d.WIN_HEAD + 4 and d.SPRING_WHITE == d.STRIP['z'] + d.STRIP['h']
    b = m.STRIP_BOX
    assert set(b) == {'W', 'R', 'N', 'E'} and b['W'][1] == b['E'][1] == d.Y_MID + d.H6
    assert b['R'][3] >= d.Y_WH - d.T4 / 2 and b['N'][0] == d.XN and b['N'][2] == d.X1 and b['N'][3] == d.Y1 and b['E'][3] == b['N'][1]
    for o in house.objects:
        if o['name'].startswith('Pine strip'):
            z = [v[2] for v in o['mesh'].verts]
            assert (min(z), max(z)) == pytest.approx((d.STRIP['z'], d.SPRING_WHITE)), o['name']
    assert sum(o['name'].startswith('Pine strip') for o in house.objects) >= 4


def test_hood_cover_and_shelf(house):
    def span(name, i):
        v = [p[i] for o in house.objects if o['name'] == name for p in o['mesh'].verts]
        return min(v), max(v)
    shelf, over = 'Range hood, pine shelf', 'Range hood, pine over the shelf'
    r = d.FIX['RANGE']['box']
    assert span(shelf, 1)[0] == pytest.approx(r[1], abs=.5)           # the hood's left side, seen from the room
    assert span(shelf, 0)[1] == pytest.approx(d.X0 + 12, abs=.1) and span(over, 1) == span(shelf, 1)
    assert span(over, 2) == pytest.approx((span(shelf, 2)[1], d.STRIP['z']))


def test_entry_door_opens_out_and_clears_the_post(house):
    hinge = (d.NOOK + m.OPEN['D1']['e'], d.L)
    for x, y in d.PORCH['posts']:
        near = math.hypot(max(abs(x - hinge[0]) - 2.75, 0), max(abs(y - hinge[1]) - 2.75, 0))
        assert near >= 44, 'the open leaf touches a post'
    import tour
    assert tour.D1_OPEN < 0


def test_marble_sills_and_the_granite_counter(house):
    """Every square window has a marble sill, each cut from one stock piece; W1 alone has its one stone of granite, sill and counter."""
    mat = {o['name']: o['mat'] for o in house.objects if ' sill ' in o['name'] or o['name'].startswith('Granite')}
    have = {k.split()[-1] for k, v in mat.items() if k.startswith('Marble sill ') and v == 'marble'}
    assert have == set(d.SILLS['at']) | {d.SILLS['wet']} == {o['mark'] for o in d.OPENINGS} - {'D1', 'W1', 'RW1'}
    assert m.sill_size('W2')[1] == d.WALL_T - d.FRAME_AT[1] + d.SILLS['into'] == 4.125
    wide, long_ = d.SILLS['stock']
    assert all(m.sill_size(k)[0] <= long_ and m.sill_size(k)[1] <= wide for k in have)
    assert {k for k, v in mat.items() if v == 'granite'} == {'Granite counter W1'}


def test_window_frames_stand_in_from_the_block_and_w1_on_its_granite(house):
    """Each frame 1-1/4" in, for its screws' distance from the block's edge; under the granite counter the sill course ends lower, by the stone and its bed."""
    at = {o['name']: o for o in house.objects}

    def depth(o, w):                                                  # in from the block's outside face
        if 'plate' in o:
            return o['plate']['lo'][0], o['plate']['hi'][0]
        n = [(w.a[0] - x) * w.n[0] + (w.a[1] - y) * w.n[1] for x, y, _ in o['mesh'].verts]
        return min(n), max(n)
    assert d.FRAME_AT[0] >= 1.25
    for o in d.OPENINGS:
        if o['kind'] != 'door':
            w = m.W[o['wall']]
            assert depth(at[f"Window {o['mark']} frame"], w) == pytest.approx(d.FRAME_AT), o['mark']
            parts = [q for name, q in at.items() if re.match(rf"Window {o['mark']} (sash|glass)", name)]
            assert parts and all(d.FRAME_AT[0] <= depth(q, w)[0] and depth(q, w)[1] <= d.FRAME_AT[1] for q in parts), o['mark']      # sashes and glass inside the frame's depth
    o = m.OPEN['W1']
    assert m.sill_top('W1') + d.GRANITE['bed'] + d.GRANITE['t'] == o['sill'] and all(m.sill_top(q['mark']) == q['sill'] for q in d.OPENINGS if q['mark'] != 'W1')
    block = [z for x, y, z in at['Block wall N']['mesh'].verts if d.NOOK + o['s'] + 1 < x < d.NOOK + o['e'] - 1 and z < o['sill'] + 1]
    assert max(block) == m.sill_top('W1')


def test_screen_fits_over_the_view_window():
    lo, hi = m.SCREEN_Y
    o, day = m.OPEN['WV'], d.FIX['DAYBED']['box']
    assert (lo + hi) / 2 == pytest.approx(o['mid'][1]) and hi - lo > o['w']
    assert hi <= d.Y1 - 6 and lo >= d.Y_MID + d.H6 + 6
    assert day[2] <= m.SCREEN_BOX[0]                                  # it comes down behind the daybed
    assert 12 <= m.SCREEN_Z[0] <= o['sill']
    (_, x, y, w, z, c, k), = [q for q in sv.OUTLETS if q[0] == 36]
    assert w.startswith('E') and hi < y < hi + 12 and z < d.STRIP['z']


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
    assert sum(o['props'].get('blocks', 0) for o in house.objects) == sum(c.values())
    size = lambda name, k: (min(v[k] for o in house.objects if o['name'].startswith(name) and 'mesh' in o for v in o['mesh'].verts), max(v[k] for o in house.objects if o['name'].startswith(name) and 'mesh' in o for v in o['mesh'].verts))
    assert size('Block wall', 0) == pytest.approx((0, d.W), abs=.01) and size('Block wall', 1) == pytest.approx((0, d.L + d.NOOK), abs=.01)
    assert size('Truss ', 2)[1] <= d.deck_under(d.RIDGE_X) + .01 and size('Nook rafter', 2)[1] <= d.deck_under(m.NOOK_E) + .01    # nothing through the roof
    assert size('Truss ', 0) == pytest.approx((-d.OH, d.W + d.OH), abs=1.5)
    ns = lambda name: [f(q[1] for q in next(o for o in house.objects if o['name'] == name)['plate']['outer']) for f in (min, max)]
    assert ns('Ceiling, flat') == pytest.approx([d.Y0, d.Y_MID]) and ns('Ceiling, vault W') == ns('Ceiling, vault E') == pytest.approx([d.Y_MID, d.Y1])     # flat S of P-MID, the vault N of it
    for f in d.FIXTURES:
        if f['kind'] in ('ice', 'shower'):
            continue
        vs = [v for o in house.objects if o['name'].startswith(f['id'].title() + ',') for v in o['mesh'].verts]
        x0, y0, x1, y1 = f['box']
        if f['id'] == 'LINEN':                                         # its top shelf runs on over the low wall P-NIC, to P-SIDE
            x0 = d.X_SIDE + d.H6
            assert min(v[0] for v in vs) == pytest.approx(x0, abs=.3)
        assert vs and min(v[0] for v in vs) > x0 - 6 and max(v[0] for v in vs) < x1 + 6 and min(v[1] for v in vs) > y0 - 6 and max(v[1] for v in vs) < y1 + 6, f['id']


def test_model_shows_the_house_at_move_in(house):
    """Nothing that may come later; the washed stone and the landing are there."""
    from solids import poly_area
    import scene
    hit = [o['name'] for o in house.objects if LATER.search(o['name']) or re.search(r'screen|splash|solar|ramp|closet door', o['name'], re.I)]
    assert not hit, hit
    span = lambda name: [(min(v[i] for v in vs), max(v[i] for v in vs)) for vs in [[v for o in house.objects if o['name'].startswith(name) for v in o['mesh'].verts]] for i in range(3)]
    x0, y0, x1, y1 = m.LANDING
    sx, sy, sz = span('Landing, pavers')
    assert sx == pytest.approx((x0, x1), abs=.2) and sy == pytest.approx((y0, y1), abs=.2) and sz[1] == pytest.approx(d.LANDING['t'] - d.FF_GROUND)
    ground = scene.raised_ground()
    assert not any(scene.within(q, m.LANDING) for _, q, _ in ground)
    for k, q in m.STONE.items():                                      # all the stone that lies outside the finish
        assert span(f'Washed stone {k}')[2][1] == pytest.approx(-d.FF_GRADE, abs=.25), k
    laid = sum(poly_area(scene.within(p, q)) for q in m.STONE.values() for _, p, _ in ground if scene.within(p, q)) / 144
    assert laid == pytest.approx(m.STONE_SF - d.SKIN * sum(m.STONE[k][3] - m.STONE[k][1] for k in 'WE') / 144, abs=1.5)


def test_film_goes_through_the_doors_and_round_the_furniture():
    import tour
    assert not tour.check_path()
    path = [p[0] for k, p, _ in tour.timeline() if k == 'new']
    assert max(math.dist(p, q) for p, q in zip(path, path[1:])) < 12                          # no jump
    at = {k: v[3][:2] for k, v in tour.STOPS.items()}
    for k, room in (('08', 'OFFICE'), ('11', 'BEDROOM'), ('12', 'BEDROOM'), ('13', 'MASTER BATH'), ('14', 'MASTER BATH'), ('05', 'KITCHEN + LIVING'), ('15', 'KITCHEN + LIVING')):
        box = next(r['box'] for r in d.ROOMS if r['name'] == room)
        assert any(x0 < at[k][0] < x1 and y0 < at[k][1] < y1 for x0, y0, x1, y1 in box), k


def test_roof_water_lands_on_stone():
    """The water leaves the three edges more than a foot out from the finish, onto washed stone, over the whole length of each edge but for the landing; outlets and units under it are made for rain."""
    assert d.DRIP - d.SKIN >= 12 and d.OH - d.SKIN >= 6               # R318.5: no gutters are required
    for k, x, (y0, y1) in (('W', -d.DRIP, (m.ROOF_S, m.ROOF_NOOK)), ('E', d.W + d.DRIP, (m.ROOF_S, m.ROOF_N))):
        q = m.STONE[k]
        assert q[0] + 8 <= x <= q[2] - 8 and q[1] <= y0 and q[3] >= y1, k
    a, b, L, P = m.STONE['porch, W part'], m.STONE['porch, E part'], m.LANDING, d.PORCH
    assert a[1] == b[1] == L[1] == P['y1'] and a[3] == b[3] >= P['y1'] + 12                                            # from the slab's edge on
    assert a[0] == d.NOOK + d.SKIN and a[2] == L[0] and L[2] == b[0] and b[2] == P['x1']                              # no gap between them


def test_landing_and_ramp_fit_the_porch():
    """The landing at the foot of the step: in line with the entry, as wide as the door at least and 36" deep (R311.7.6).  Platform and ramp of X-9: clear of the post, 1 in 12, 36" wide at least."""
    import later
    L, o, P = m.LANDING, m.OPEN['D1'], d.PORCH
    assert (L[0] + L[2]) / 2 == pytest.approx(o['mid'][0]) and L[2] - L[0] >= o['w'] and L[3] - L[1] >= 36 and L[1] == P['y1']
    R, post = later.ramp(), P['posts'][0][0] - P['post_w'] / 2
    x0, y0, x1, y1 = R['platform']
    assert x1 <= post and x1 - x0 >= 60 and y1 - y0 >= 60 and x0 <= o['mid'][0] - o['w'] / 2 and x1 >= o['mid'][0] + o['w'] / 2 - 2
    for k, rise in (('pavers', d.FF_GROUND - d.LANDING['t']), ('ground', d.FF_GROUND)):
        a = R[k]
        assert a[2] - a[0] >= 36 and x0 <= a[0] and a[2] <= x1 and a[1] == y1 and (a[3] - a[1]) / rise >= 12, k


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
