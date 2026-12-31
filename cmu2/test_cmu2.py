"""Tests for the CMU2 model.   python -m pytest cmu2/test_cmu2.py"""
import math
import os
import re
import sys
import types

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import design                                                   # noqa: E402
from cmu2_model import (SOLVE, Arc, Corner, Line, Model, Opening,  # noqa: E402
                       fmt_fi)


@pytest.fixture(autouse=True)
def _out_to_tmp(tmp_path, monkeypatch):
    """Standalone drawings written by tests go to a temp folder, not out/."""
    import gen_cmu2, gen_elev, gen_furnish, gen_overlay, gen_roof, gen_stakes
    for g in (gen_cmu2, gen_elev, gen_furnish, gen_overlay, gen_roof, gen_stakes):
        monkeypatch.setattr(g, 'OUT', str(tmp_path))


def test_only_this_folder_is_loaded():
    """cmu/ has modules of the same names (design.py and others).  One pytest run over both
    folders would test one design against the other's code, so it stops here."""
    assert not {'cmu_model', 'gen_cmu', 'test_cmu'} & set(sys.modules), 'run cmu/ and cmu2/ tests in separate pytest runs'
    for f in os.listdir(HERE):
        mod = sys.modules.get(f[:-3]) if f.endswith('.py') else None
        if getattr(mod, '__file__', None):
            assert os.path.samefile(os.path.dirname(mod.__file__), HERE), (f, mod.__file__)


def test_all_writes_the_standalone_drawings(tmp_path, monkeypatch):
    """gen_cmu2.py --all, which no other test runs from end to end."""
    import gen_cmu2
    import titleblock
    monkeypatch.setattr(titleblock, 'write_blank', lambda m: None)      # writes to out/; test_titleblock_ansi_c has it
    gen_cmu2.write_extras(Model(design))
    made = set(os.listdir(tmp_path))
    assert {f'cmu2_{n}.pdf' for n in ('plan_c1', 'plan_c2', 'plan_c1_letter', 'plan_c2_letter', 'plan_rooms_letter',
            'plan_furnished_letter', 'stakes', 'tape_distances', 'elevations', 'elev_north_letter', 'roof')} <= made
    assert all(f.startswith('cmu2_') for f in made), made


def _built(folder=os.path.join(HERE, 'out')):
    """The set with the reference sheets X after it, as one document: page i is sheet i of
    gen_sheets.SHEETS + SUPPLEMENTS."""
    import fitz
    import titleblock as tb
    doc = fitz.open(os.path.join(folder, tb.SET_NAME))
    with fitz.open(os.path.join(folder, tb.REFERENCE_NAME)) as ref:
        doc.insert_pdf(ref)
    return doc


def _drawn(folder):
    """Both drawn now into folder, as _built gives them."""
    import titleblock as tb
    m = Model(design)
    tb.write_set(m, os.path.join(folder, tb.SET_NAME))
    tb.write_reference(m, os.path.join(folder, tb.REFERENCE_NAME))
    return _built(folder)


def test_every_sheet_says_cmu2():
    """The set shares its sheet numbers with cmu/'s: the project line and the FILE box tell them apart."""
    import fitz
    for pg in _built():
        t = ' '.join(pg.get_text().replace('\xad', '-').replace('\xa0', ' ').split())
        assert 'CMU2 ADU PDQ: COST-DOWN' in t and ('cmu2/' in t or 'cmu2_set_ansic.pdf' in t) and 'cmu/' not in t, pg.number


def mk(chain, openings=(), start=None):
    return types.SimpleNamespace(
        WALL_T=8.0, START=start or dict(x=0.0, y=0.0, heading=90.0),
        CHAIN=chain, OPENINGS=list(openings), WALL_ITEMS=[])


def rect(w, h, openings=()):
    return Model(mk([Line('W', h), Corner('c1', 'R'), Line('N', w),
                     Corner('c2', 'R'), Line('E', SOLVE), Corner('c3', 'R'),
                     Line('S', SOLVE), Corner('c4', 'R')], openings))


# ---------------------------------------------------------------- engine
def test_fmt_fi():
    assert fmt_fi(88) == "7'-4\""
    assert fmt_fi(46.0625) == "3'-10 1/16\""
    assert fmt_fi(-6) == "-0'-6\""
    assert fmt_fi(143.999) == "12'-0\""


def test_rectangle_solves_and_closes():
    m = rect(136, 88)
    assert m.lengths['E'] == pytest.approx(88)
    assert m.lengths['S'] == pytest.approx(136)
    assert m.closure_error() < 1e-9


def test_modular_rectangle_has_no_cuts_and_bond_alternates():
    m = rect(136, 88)
    for c in (1, 2):
        for lid in 'WNES':
            _, cuts, cip = m.run_stats(lid, c)
            assert cuts == [] and cip == 0
    # the run ENDING at a corner is through in course 1
    n1 = m.layout[1]['N'][0]
    n2 = m.layout[2]['N'][0]
    assert n1.s1 == pytest.approx(136)          # N through at its end (c2 corner)
    assert n1.s0 == pytest.approx(8)            # N butts at its start (c1 corner)
    assert n2.s0 == pytest.approx(0) and n2.s1 == pytest.approx(128)


def test_off_module_corner_run_gets_a_cut():
    m = rect(132, 88)
    _, cuts, _ = m.run_stats('N', 1)
    assert cuts == [pytest.approx(12)]      # 124" = 7 full + a 12" cut


def test_opening_splits_run_and_jamb_anchors():
    m = rect(136, 88, [Opening('w', 'W', 'start', 40, 32)])
    pcs = m.layout[2]['W']
    assert [(p.s0, p.s1) for p in pcs] == [(0, 40), (72, 80)]   # W butts at its end in c2
    assert all(u.kind != 'cut' for p in pcs for u in p.units)


def test_cip_fill_amount():
    # stadium: straights between CIP half-circles; remainder goes to the pour
    d = mk([Line('W', 51.33), Arc('a', 24, 180, 'R'), Line('E', 51.33),
            Arc('b', 24, 180, 'R')])
    m = Model(d)
    for c in (1, 2):
        _, cuts, cip = m.run_stats('W', c)
        assert cuts == [] and cip == pytest.approx(3.33)


def test_outline_area_rectangle_offsets():
    m = rect(136, 88)
    assert m.outline_area(0) == pytest.approx(136 * 88)
    assert m.outline_area(8) == pytest.approx(120 * 72)
    assert m.outline_area(-2) == pytest.approx(140 * 92)


def test_outline_area_arcs():
    import math
    # stadium: rectangle 51.33 x 48 + full circle r=24; offset grows the radius
    m = Model(mk([Line('W', 51.33), Arc('a', 24, 180, 'R'), Line('E', 51.33),
                  Arc('b', 24, 180, 'R')]))
    assert m.outline_area(0) == pytest.approx(51.33 * 48 + math.pi * 24 ** 2)
    assert m.outline_area(-2) == pytest.approx(51.33 * 52 + math.pi * 26 ** 2)


def test_design_block_face_area_near_pdf():
    """PDF linework = 892.5 SF; change notes / follow-ups add ~6.5 SF."""
    a = Model(design).outline_area(0) / 144
    assert 880 < a < 920


def test_bad_turn_total_rejected():
    with pytest.raises(ValueError):
        Model(mk([Line('W', 10), Corner('c', 'R'), Line('N', 10)]))


# ---------------------------------------------------------------- design
def test_design_closes():
    assert Model(design).closure_error() < 1e-9


def test_asdrawn_chain_matches_pdf_linework():
    """The as-drawn transcription (pdf_asdrawn.py) vs. the A100 vector
    linework (SW-corner origin): solved walls and the SE corner."""
    import pdf_asdrawn
    m = Model(pdf_asdrawn)
    assert m.lengths['E'] == pytest.approx(330.57, abs=0.1)
    assert m.lengths['S2'] == pytest.approx(196.04, abs=0.1)
    se = m.geo['C_SE']['p']
    assert se[0] == pytest.approx(38.5567 * 12, abs=0.1)
    assert se[1] == pytest.approx(5.98 * 12, abs=0.1)


def test_design_change_note_openings_on_module():
    """Change notes put these jambs on 8" intervals from the block corner."""
    m = Model(design)
    for oid in ('W3-OW', 'W3-K', 'D2-OE', 'W2-BR', 'W2-LV'):
        o = next(o for o in m.openings if o.id == oid)
        assert o.offset % 8 == 0 and o.width % 8 == 0, oid


def test_corner_stakes_are_true_wall_intersections():
    m = Model(design)
    st = {sid: m.wall_intersection(a, b) for sid, _, a, b in design.CORNER_STAKES}
    # real corners coincide with the chain corners
    for sid, cid in (('ST3', 'C_SE'), ('ST6', 'C_N1'), ('ST7', 'C_N2'),
                     ('ST8', 'C_OSE'), ('ST9', 'C_SW')):
        assert math.dist(st[sid], m.geo[cid]['p']) < 1e-9
    # ST1: the WH alcove's NW corner, where the old curve's virtual corner was
    assert st['ST1'] == pytest.approx((0, 368), abs=1e-9)
    # virtual corners lie on both extended lines (distance to each line ~ 0)
    for sid, _, a, b in design.CORNER_STAKES:
        for ref in (a, b):
            p, u = m.face_line(ref)
            d = (st[sid][0] - p[0]) * u[1] - (st[sid][1] - p[1]) * u[0]
            assert abs(d) < 1e-9, (sid, ref)


def test_stake_offset_face_is_parallel_offset():
    m = Model(design)
    # SE convex 90-degree corner: EIFS-face corner is 2*sqrt(2)" out the bisector
    a, b = m.wall_intersection('E', 'S2', 0), m.wall_intersection('E', 'S2', -2)
    assert math.dist(a, b) == pytest.approx(2 * math.sqrt(2))




def test_tape_distance_pdf(tmp_path):
    fitz = pytest.importorskip('fitz')
    import gen_stakes
    m = Model(design)
    out = tmp_path / 't.pdf'
    gen_stakes.write_tape_pdf(m, str(out))
    with fitz.open(str(out)) as d:
        assert len(d) == 1
        assert (d[0].rect.width, d[0].rect.height) == (792, 612)   # 11 x 8.5 landscape
        txt = d[0].get_text()
    st = {sid: m.wall_intersection(a, b, -2.0) for sid, _, a, b in design.CORNER_STAKES}
    assert fmt_fi(math.dist(st['ST1'], st['ST9'])) in txt


def test_precast_lintels():
    m = Model(design)
    over = {oid: li for li in m.lintels for oid in li['over']}
    # every block-wall window / door has one, except where the tie beam is
    # the lintel (TIE_LINTEL, high windows); round window, ducts do not
    for o in m.openings:
        assert (o.id in over) == (o.kind in ('window', 'door')
                                  and m.by_id[o.run].mat == 'CMU'
                                  and not o.high
                                  and o.id not in design.TIE_LINTEL), o.id
    # W1 moved 8" W: 16" pier, so W1 and D1 each get their own 8" bearings
    assert over['W1'] is not over['D1']
    assert over['W1']['bearing'] == over['D1']['bearing'] == (8, 8)
    li = over['W3-OW']
    assert li['length'] == 32 + 2 * design.LINTEL_BEARING
    # windows: flush lintel, RO tops out at 80"
    for o in m.openings:
        if o.kind == 'window' and o.id in over:
            assert m.frame_head(o) == 80, o.id
    # door notch lifts the frame head: 30" prehung door fits (82-1/2" RO)
    d2 = next(o for o in m.openings if o.id == 'D2-OE')
    assert m.frame_head(d2) == d2.head + design.LINTEL_NOTCH >= 82.5


def test_bath_wall_rework():
    """B 7'-4" CMU, BD 8'-0" (8" block, window, 56" block) and NE 4'-0" of
    whole blocks between sharp CIP corners, no cut block; E and S2 close the
    outline, E exactly on module."""
    m = Model(design)
    assert m.by_id['B'].mat == 'CMU' and m.lengths['B'] == 88
    j0, j1 = m.op_s['RW1']                      # round window: jambs on the 8" module,
    mid = (m.lengths['B'] + m.lengths['BC']) / 2  # no module position nearer the middle
    assert j0 % 8 == 0 and j1 - j0 == 24 and abs((j0 + j1) / 2 - mid) < 4
    assert m.pt('B', (j0 + j1) / 2) == pytest.approx((244, 368))
    assert m.lengths['E'] == pytest.approx(336, abs=1e-9)
    assert m.lengths['S2'] == pytest.approx(192 + design.A6_BLOCK, abs=1e-9)   # +8" into the sharp corner
    assert m.lengths['N'] == 144 and m.lengths['WN'] == 56 and m.lengths['WR'] == 40
    L = m.lengths['BD']
    assert m.op_s['W3-MB'] == pytest.approx((8, 40))
    assert m.geo['C_N1']['p'] == pytest.approx((200, 88), abs=1e-9)
    assert m.geo['NE']['p0'] == pytest.approx((200, 40), abs=1e-9)
    for c in (1, 2):
        st, cuts, fill = m.run_stats('BD', c)
        assert cuts == [] and 16 * st['full'] + 8 * st['half'] == 64
        assert fill == 0 and L == 96                         # +8" into each sharp corner
        assert m.run_stats('NE', c)[1:] == ([], 0) and m.lengths['NE'] == 48
        assert m.run_stats('E', c)[2] == pytest.approx(0, abs=1e-9)
    for lid in ('E', 'S2'):
        assert all(m.run_stats(lid, c)[1] == [] for c in (1, 2)), lid
    assert m.run_stats('B', 1)[2] == 0          # round window does not split B
    # partitions that meet S2 stay on its interior face
    g = m.geo['S2']
    n_in = lambda p: ((p[0] - g['p0'][0]) * g['n'][0]
                      + (p[1] - g['p0'][1]) * g['n'][1])
    mbn = next(p for p in design.PARTITIONS if p.id == 'P-MB-N')
    assert n_in(mbn.pts[-1]) == pytest.approx(design.WALL_T, abs=0.1)
    # bath/bedroom wall moved 1.5" into the bath: closet front (face to face
    # with that wall and E) is 1.5" longer and its doors centered
    clo = next(p for p in design.PARTITIONS if p.id == 'P-CLO')
    Lc = math.dist(*clo.pts)
    assert Lc == pytest.approx(154.49 + 1.5 - 2 * math.cos(math.radians(30))
                               + 1.5446 - 0.5 + design.DT + design.BR_W_SHIFT,
                               abs=0.02)   # N 12'-8"; bedroom; + the leg's 3/8" (Dec 20 (2))
    # 13'-0" stud to block; -1/2": its W end on the bath wall's plywood face
    assert clo.doors[0][0] == pytest.approx(Lc - clo.doors[-1][1], abs=0.02)
    # master bath window: the tie beam drops to its head (no precast)
    assert not any('W3-MB' in l['over'] for l in m.lintels)
    assert any('W3-MB' in b['over'] for b in m.beam_lintels)


def test_d1_cast_jambs():
    """D1: 4'-0" (3 x 16") masonry opening, jamb pours 2" each side
    -> 44" RO for a 42" door, hinged at the east pour's face;
    N stays cut-free."""
    m = Model(design)
    d1 = next(o for o in m.openings if o.id == 'D1')
    j0, j1 = m.op_s['D1']
    r0, r1 = m.ro_s['D1']
    assert (j1 - j0, r1 - r0) == (48, 44) and d1.ro == 44
    assert (r0 - j0, j1 - r1) == (2, 2)
    assert d1.hinge_end() == 'end'              # hinges on the E pour
    import gen_cmu2
    hinge, _ = gen_cmu2.door_swing(m, d1, 0, 90)
    assert hinge == pytest.approx(m.pt('N', r1, m.t))   # at the pour's face
    for c in (1, 2):
        assert m.run_stats('N', c)[1] == []
    li = next(l for l in m.lintels if 'D1' in l['over'])
    # notch = full 48" block opening between equal 8" bearings, not the RO;
    # the jamb pours run up into the notch to the frame head
    assert li['bearing'] == (8, 8) and li['notches'] == [(j0, j1)]
    assert (li['s0'], li['s1']) == (j0 - 8, j1 + 8)
    assert m.frame_head(d1) == 82.5
    d2 = next(l for l in m.lintels if 'D2-OE' in l['over'])
    assert d2['notches'] == [m.op_s['D2-OE']] and d2['bearing'] == (8, 8)


def test_roof_plane_and_high_windows():
    """Tie-beam top = 6'-8" block + 15.8375" S-wall beam at the S wall's
    exterior block face, rising 2:12 to plan north; block stops a whole
    course under it with >= 12" of beam; high windows sit with their head at
    the block top."""
    m = Model(design)
    assert design.S_WALL_TIE == pytest.approx(14 + 11 / 16 + 0.15 + 1.0)   # +1" Dec 19
    assert m.tie_top(m.geo['S']['p0']) == pytest.approx(95.8375)
    assert m.tie_top((0, 120)) == pytest.approx(115.8375)
    for ln in m.lines:
        if ln.mat != 'CMU':
            continue
        L = m.lengths[ln.id]
        for s in [x * 0.5 for x in range(int(L * 2) + 1)]:
            z = m.cmu_top(ln.id, s)
            assert z % 8 == 0
            assert m.tie_top(m.pt(ln.id, s)) - z >= design.TIE_MIN - 1e-9
    hw = {o.id: o for o in m.openings if o.high}
    assert set(hw) == {'HW1', 'HW2', 'HW3', 'RW1'}
    for o in hw.values():
        j0, j1 = m.op_s[o.id]
        assert o.head == min(m.cmu_top(o.run, s) for s in (j0 + 0.01, j1 - 0.01))
        assert o.head - o.sill == o.high
        assert not m.has_lintel(o)
    assert [hw[k].head for k in ('HW1', 'HW2', 'HW3')] == [136, 136, 136]
    for o in hw.values():          # high windows don't split the plan courses
        for c in (1, 2):
            assert m.run_stats(o.run, c)[1] == []


def test_l8_tie_beam_clearance():
    """D2's precast lintel L8 (top 88"), 32" north of the S face: under a
    12" min. beam its bottom may be 80 + 15.8375 - 12 + 32/6 = 89.17" ->
    clears by 1.17" (as does L1), with the tie beam raised 1"."""
    m = Model(design)
    lt = {li['id']: li for li in m.lintels}
    l8 = next(li for li in m.lintels if 'D2-OE' in li['over'])
    assert l8['tie_clear'] == pytest.approx(80 + design.S_WALL_TIE - 12 + 32 / 6 - 88)
    assert l8['tie_clear'] == pytest.approx(1.171, abs=0.001)
    assert lt['L1']['tie_clear'] == pytest.approx(1.171, abs=0.001)
    assert [k for k, li in lt.items() if li['tie_clear'] < 0] == []


def test_l7_tie_beam_lintel():
    """W3-MB: the tie beam drops to the 80" head and is the lintel; L7
    keeps its number (D2's stays L8).  With BD at 8'-0" (Dec 24) the beam
    over the head is 12.00" at the S jamb (just the 12" minimum, accepted by
    the owner) to 15.33" at the N."""
    m = Model(design)
    assert sorted(l['id'] for l in m.lintels) == ['L1', 'L2', 'L3', 'L4', 'L5',
                                                    'L6', 'L8']
    (bl,) = m.beam_lintels
    assert bl['id'] == 'L7' and bl['over'] == ['W3-MB'] and bl['bottom'] == 80
    j0, j1 = m.op_s['W3-MB']
    assert (bl['s0'], bl['s1']) == (j0, j1)
    assert bl['depth'][0] == pytest.approx(m.tie_top(m.pt('BD', j0)) - 80)
    assert bl['depth'] == (pytest.approx(12.002, abs=0.001),
                           pytest.approx(15.330, abs=0.001))
    assert bl['depth'][0] >= design.TIE_MIN and bl['short'] <= 0
    assert not m.warnings
    w = next(o for o in m.openings if o.id == 'W3-MB')
    assert not m.has_lintel(w) and m.frame_head(w) == 80


def test_roof_heights_and_plan(tmp_path):
    """Highest roof = top of the standing seam at the N edge; lowest
    underside at the A6 eave; roof plan sheet renders with its corners."""
    import fitz
    import gen_elev
    import gen_roof
    from gen_cmu2 import roof_outline
    m = Model(design)
    (ph, zh, _), (pl, zl, _) = gen_elev.roof_extremes(m)
    off = design.INSUL_T + design.EIFS_T + design.ROOF_OVERHANG
    assert ph[1] == pytest.approx(m.geo['B']['p0'][1] + off)
    assert zh == pytest.approx(m.tie_top(ph) + design.ROOF_T + design.ROOF_SEAM)
    assert design.ROOF_T == pytest.approx(0.625 + 9.25 + 19 / 32)     # CMU2-7
    assert zl == pytest.approx(min(m.tie_top(p) for p in roof_outline(m)))
    cs = gen_roof.corners(m)
    # sharp eave corners (ROOF_SHARP): six corners, no arcs; the low point is
    # the S2 / BD corner over A6
    from gen_cmu2 import roof_segments
    assert design.ROOF_SHARP
    assert all(sg['kind'] == 'line' for sg in roof_segments(m))
    assert [c[0] for c in cs] == [f'R{i}' for i in range(1, 7)]
    assert [c[2] for c in cs] == ['S / W', 'W / B', 'B / E', 'E / S2',
                                  'S2 / BD', 'BD / S']
    assert pl == pytest.approx(cs[4][1])
    assert cs[2][1][1] == pytest.approx(ph[1])     # N edge runs on to E
    assert cs[0][1] == (pytest.approx(-off), pytest.approx(-off))
    # seams stay inside the roof
    ring = roof_outline(m)
    for x, y0, y1 in gen_roof.seam_lines(ring):
        assert min(p[0] for p in ring) < x < max(p[0] for p in ring)
        assert y1 > y0
    svg = gen_roof.draw(m)
    assert 'ROOF PLAN' in svg and 'R6' in svg and 'R7' not in svg and 'T.O. roof' in svg
    doc = fitz.open('svg', svg.encode('utf-8'))
    assert len(doc) == 1
    assert 'T.O. roof' in gen_elev.draw(m) and 'U/S roof' in gen_elev.draw(m)


def test_high_windows_on_block_module():
    """Square high windows: jambs on the 8" module, so the upper courses
    break at them with whole / half blocks only, in both bonds; moving one
    4" off the module is flagged."""
    import dataclasses
    m = Model(design)
    assert not any('module' in w for w in m.warnings)
    for o in m.openings:
        if not (o.high and o.kind == 'window'):
            continue
        j0, j1 = m.op_s[o.id]
        assert j0 % 8 == 0 and j1 % 8 == 0
        for z in range(int(o.sill), int(o.head), 8):
            pcs = m.course_pieces(o.run, z)
            assert all(u.kind != 'cut' for pc in pcs for u in pc.units)
            assert any(abs(pc.s1 - j0) < 1e-6 for pc in pcs)
            assert any(abs(pc.s0 - j1) < 1e-6 for pc in pcs)

    class D:
        pass
    d2 = D()
    d2.__dict__.update({k: getattr(design, k) for k in dir(design)
                        if not k.startswith('__')})
    d2.OPENINGS = [dataclasses.replace(o, offset=o.offset + 4) if o.id == 'HW2'
                   else o for o in design.OPENINGS]
    assert any(w.startswith('HW2: jamb off') for w in Model(d2).warnings)


def test_roof_outline():
    """Roof edge: 12" past the EIFS face (14" off the block face), except
    a straight N edge 12" beyond B from the W rake to a sharp corner with
    the E eave, and a straight S
    edge from the W rake over to the BD line (roofing the notch)."""
    from gen_cmu2 import roof_outline
    m = Model(design)
    r = roof_outline(m)
    off = design.INSUL_T + design.EIFS_T + design.ROOF_OVERHANG
    yB = m.geo['B']['p0'][1]
    assert (-off, yB + off) in [(pytest.approx(x), pytest.approx(y)) for x, y in r]
    xs_n = [x for x, y in r if abs(y - (yB + off)) < 1e-6]
    assert min(xs_n) == pytest.approx(-off)
    # runs past B to the sharp corner with the E eave line (ROOF_SHARP)
    assert max(xs_n) > m.pt('B', m.geo['B']['L'])[0]
    gE = m.geo['E']
    xn = (max(xs_n), yB + off)
    rel = (xn[0] - gE['p0'][0], xn[1] - gE['p0'][1])
    assert rel[0] * gE['n'][0] + rel[1] * gE['n'][1] == pytest.approx(-off)
    xs_s = [x for x, y in r if abs(y + off) < 1e-6]
    assert min(xs_s) == pytest.approx(-off)
    # the S edge ends on the BD offset line
    g = m.geo['BD']
    xe = (max(xs_s), -off)
    rel = (xe[0] - g['p0'][0], xe[1] - g['p0'][1])
    assert rel[0] * g['n'][0] + rel[1] * g['n'][1] == pytest.approx(-off)
    # the notch walls (NE / NT / OE) are not part of the roof edge
    assert not any(abs(y - (-off)) > 1e-6 and 200 < x < max(xs_s) - 1e-6
                   and y < 100 and y > -off for x, y in r)


def test_elevation_sheet(tmp_path):
    import fitz
    import gen_elev
    m = Model(design)
    svg = gen_elev.draw(m)
    doc = fitz.open('svg', svg.encode('utf-8'))
    assert len(doc) == 1 and doc[0].rect.width == 1224
    assert 'NORTH ELEVATION' in svg and 'HW3' in svg and 'HW4' not in svg and 'L8' in svg


def test_plan_letter_sheets():
    """Letter landscape c1 / c2 sheets: the plan (cropped to its content,
    uniform 1:1 scale) fills the height or width inside 1/2" margins; title
    and legend sit in the column left on the right."""
    import re
    import fitz
    import gen_cmu2
    m = Model(design)
    for c in (1, 2):
        svg = gen_cmu2.draw_plan_letter(m, c)
        doc = fitz.open('svg', svg.encode('utf-8'))
        r = doc[0].rect
        assert (r.width, r.height) == (792, 612)
        g = re.search(r'translate\(([\d.]+),([\d.]+)\) scale\(([\d.]+)\) '
                      r'translate\((-?[\d.]+),(-?[\d.]+)\)', svg)
        ox, oy, k = (float(g.group(i)) for i in (1, 2, 3))
        v = gen_cmu2.Svg(m)
        gen_cmu2.draw_plan_body(v, m, c)
        x0, y0, x1, y1 = gen_cmu2.svg_bbox(v.out[:v.deco_from])
        w, h = (x1 - x0 + 8) * k, (y1 - y0 + 8) * k
        assert ox == pytest.approx(36)
        assert max(w / 720, h / 540) == pytest.approx(1, abs=1e-4)
        assert oy >= 36 - 1e-6 and oy + h <= 576 + 1e-3 and ox + w < 756 - 60
        assert f'course {c}' in svg and 'LEGEND' in svg and 'PLAN N' in svg


def test_room_dimension_sheet():
    """Clean letter view (course 1): no module rulers, footing, stake points,
    window labels or removed-wall markup; clear room dimensions face to face
    (Room.axis / Room.dims)."""
    import math
    import gen_cmu2
    m = Model(design)
    dims = {(n, round(ax) % 180): math.dist(a, b)
            for n, ax, a, b in gen_cmu2.room_dims(m)}
    t, t6, sk = m.t, design.T6, design.INT_SKIM
    # office: W / OE interior skim faces (7.875 .. 127.75); S face to P-OFF-N
    # plywood face
    assert dims[('OFFICE', 0)] == pytest.approx(design.OE_X - 2 * t - 2 * sk)   # 7-5/8" block
    off_n = next(p for p in design.PARTITIONS if p.id == 'P-OFF-N')
    assert dims[('OFFICE', 90)] == pytest.approx(off_n.pts[0][1] - t6 / 2 - t - sk,
                                                 abs=0.01)
    assert ('KITCHEN', 0) not in dims and ('KITCHEN', 90) in dims   # open plan
    assert ('(ext. notch)', 0) not in dims
    # closet depth: P-CLO face to the S2 interior face, square to the closet
    assert dims[('CLOSET', 120)] == pytest.approx(28.25, abs=0.01)   # 2'-4" deep (Dec 20 (2)) + 1/4" (CMU2-12)
    svg = gen_cmu2.draw_plan_letter(m, 1, clean=True)
    full = gen_cmu2.draw_plan_letter(m, 1)
    from html import escape
    assert 'dimensions</text>' in svg and escape(fmt_fi(dims[('OFFICE', 0)])) in svg
    for gone in ('REMOVED:', '>K1<', 'W3 office', 'stroke-dasharray="8 5"',
                 'stroke="#2b6cb0"'):
        assert gone in full and gone not in svg, gone
    assert 'D1 entry' in svg                       # door labels stay
    # changes shown normally: no magenta, no delta marks; big room text
    assert '#c2189b' in full and 'Δ' in full
    assert '#c2189b' not in svg and 'Δ' not in svg
    assert 'font-size="22"' in svg and 'font-size="18"' in svg


def test_mb_turning_circle(monkeypatch):
    """5'-0" turning circle in the master bath (temporarily off the rooms
    view, on X-4): tangent to the inside face of the W block wall (NE) and
    the bath face of P-MB-N's diagonal (east) leg, clear of every wall."""
    import gen_cmu2
    m = Model(design)
    assert design.TEMP_CIRCLES == []
    assert 'turning circle' not in gen_cmu2.draw_plan_letter(m, 1, clean=True)
    monkeypatch.setattr(design, 'TEMP_CIRCLES', design.MB_TURNING_CIRCLE)
    (label, c, r), = gen_cmu2.temp_circles(m)
    assert r == 30 and 'turning circle' in label
    p = next(p for p in design.PARTITIONS if p.id == 'P-MB-N')
    assert gen_cmu2.seg_dist(c, p.pts[2], p.pts[3]) == pytest.approx(r + p.t / 2)
    assert c[0] - m.pt('NE', 0, m.t_in)[0] == pytest.approx(r)
    assert gen_cmu2.circle_overlap(m, c, r) == 0
    assert c[1] < p.pts[1][1]                     # south of the N wall: in the bath
    assert 'turning circle' in gen_cmu2.draw_plan_letter(m, 1, clean=True)


def test_partition_moves_dec17():
    """WH / kitchen, laundry / office, laundry + half bath / kitchen + living
    walls 1/2" south; master bath north wall 4" south.  Walls butting them
    follow; the diagonal walls stay on their lines; doors stay put."""
    import math
    P = {p.id: p for p in design.PARTITIONS}
    # WH wall later 2x6 (dec18), kitchen face held on the N wall inside face
    # studs inset (dec19): kitchen plywood face flush with the N wall skim face
    assert P['P-WH'].pts[0][1] == P['P-WH'].pts[1][1] == 323.25 + design.DT
    assert P['P-WH'].t == design.T6 == 6.5
    assert P['P-WH'].pts[0][1] - P['P-WH'].t / 2 == design.N_IN - design.INT_SKIM
    assert P['P-OFF-N'].pts[0][1] == 106.75
    assert P['P-KIT-S'].pts[0][1] == 149.25
    face_kit = 149.25 - P['P-KIT-S'].t / 2
    assert P['P-HALL-E'].pts[-1][1] == P['P-HB-E'].pts[-1][1] == face_kit
    mb = P['P-MB-N']
    # master bath north wall later set by the 3'-0" half bath passage
    # (test_room_targets_dec17b)
    assert mb.pts[1][1] == mb.pts[2][1]
    assert P['P-HB-E'].pts[0][1] == mb.pts[1][1] + mb.t / 2
    # master bath diagonal leg: parallel to before (moved later for the
    # 13'-0" bedroom, see test_bedroom_13ft)
    a, b = mb.pts[2], mb.pts[3]
    old = ((253.63, 107.25), (317.70, -3.68))
    h_new = math.atan2(b[1] - a[1], b[0] - a[0])
    h_old = math.atan2(old[1][1] - old[0][1], old[1][0] - old[0][0])
    assert h_new == pytest.approx(h_old, abs=1e-3)
    # living / bedroom wall still at 30 deg, its door in the same place
    # along the wall (the wall later shifted 0.1175" toward the living room
    # for the 11'-9" bedroom)
    lv = P['P-LV-BR']
    u = (math.cos(math.radians(30)), math.sin(math.radians(30)))
    n = (-u[1], u[0])
    d0 = (lv.pts[0][0] + u[0] * lv.doors[0][0], lv.pts[0][1] + u[1] * lv.doors[0][0])
    # (Dec 20 (2): + CLO_SHIFT toward the living, its start slid back along
    # the wall to the same y, the door keeping its distance from the start)
    k = -n[1] * design.CLO_SHIFT / u[1]
    assert d0 == (pytest.approx(231.5 + u[0] * (5.9 + k) + n[0] * (0.1175 + design.CLO_SHIFT), abs=0.02),
                  pytest.approx(148.72 + u[1] * (5.9 + k) + n[1] * (0.1175 + design.CLO_SHIFT), abs=0.02))


def test_extra_dim_mb_window_to_closet_wall():
    """W3-MB RO SE corner (interior block face) parallel to S2 to the bath
    side of the bath / closet wall (P-MB-N diagonal leg): 3'-0"."""
    import math
    import gen_cmu2
    m = Model(design)
    a, b, h = gen_cmu2.extra_dims(m)[0]
    r0, _ = m.ro_s['W3-MB']
    assert a == pytest.approx(m.pt('BD', r0, m.t_in))
    u = m.geo['S2']['u']
    d = ((b[0] - a[0]) / math.dist(a, b), (b[1] - a[1]) / math.dist(a, b))
    assert abs(d[0] * u[1] - d[1] * u[0]) < 1e-9          # parallel to S2
    mb = next(p for p in design.PARTITIONS if p.id == 'P-MB-N')
    assert gen_cmu2.seg_dist(b, mb.pts[2], mb.pts[3]) == pytest.approx(mb.t / 2)
    assert mb.pts[3][1] < b[1] < 23.9                     # the closet stretch
    assert fmt_fi(math.dist(a, b)) == '3\'-0 1/4"'


def test_bedroom_13ft():
    """Master bath / bedroom + closet wall moved toward the bath so the
    bedroom and closet are 13'-0" wide (along their 30 deg axis, wall face to
    the E interior face); closet front follows, its doors centered."""
    import math
    import gen_cmu2
    m = Model(design)
    dims = {(n, round(ax) % 180): math.dist(a, b)
            for n, ax, a, b in gen_cmu2.room_dims(m)}
    assert dims[('BEDROOM', 30)] == pytest.approx(156.25, abs=0.02)   # 13'-0" + the skim coat's 1/4" (CMU2-12)
    # closet width (no longer dimensioned on the sheet): along 30 deg
    # through the closet label
    segs = gen_cmu2.room_obstacles(m)
    u = (math.cos(math.radians(30)), math.sin(math.radians(30)))
    rc = next(r for r in design.ROOMS if r.name == 'CLOSET')
    w = (gen_cmu2.ray_hit((rc.x, rc.y), u, segs)
         + gen_cmu2.ray_hit((rc.x, rc.y), (-u[0], -u[1]), segs))
    assert w == pytest.approx(156.236, abs=0.02)
    clo = next(p for p in design.PARTITIONS if p.id == 'P-CLO')
    Lc = math.dist(*clo.pts)
    assert clo.doors[0][0] == pytest.approx(Lc - clo.doors[-1][1], abs=0.02)
    mb = next(p for p in design.PARTITIONS if p.id == 'P-MB-N')
    # closet front ends on the bath wall's bedroom face
    assert gen_cmu2.seg_dist(clo.pts[1], mb.pts[2], mb.pts[3]) == \
        pytest.approx(mb.t / 2, abs=0.05)


def test_room_targets_dec17b():
    """Bedroom 11'-9" deep, laundry 10'-0" wide, half bath 7'-6" wide, and
    3'-0" from the half bath / living wall to the half bath / master bath
    wall.  Abutting walls follow; doors stay put."""
    import math
    import gen_cmu2
    m = Model(design)
    dims = {(n, round(ax) % 180): math.dist(a, b)
            for n, ax, a, b in gen_cmu2.room_dims(m)}
    # stud / block targets, less the finishes (1/2" plywood, 1/4" skim)
    assert dims[('BEDROOM', 120)] == pytest.approx(141 - 1.0, abs=0.01)   # partition to partition
    # Dec 20: laundry W skim face to P-HALL-E, flush with the office E finish;
    # half bath 7'-6" finish to finish
    assert dims[('LAUNDRY', 0)] == pytest.approx(
        (design.OE_X - design.WALL_T - design.INT_SKIM) - (design.W_IN + design.INT_SKIM), abs=0.01)
    assert dims[('HALF BATH', 0)] == pytest.approx(90.0, abs=0.01)
    assert dims[('BEDROOM', 30)] == pytest.approx(156.25, abs=0.02)
    assert dims[('CLOSET', 120)] == pytest.approx(28.25, abs=0.01)
    P = {p.id: p for p in design.PARTITIONS}
    kit, mb = P['P-KIT-S'], P['P-MB-N']
    face_kit = kit.pts[0][1] - kit.t / 2
    face_mb = mb.pts[1][1] + mb.t / 2
    assert face_kit - face_mb == pytest.approx(35 - 1.0)     # MB N wall 1" N (Dec 19)
    assert P['P-OFF-N'].pts[-1][0] == P['P-HALL-E'].pts[0][0] - P['P-HALL-E'].t / 2
    # master bath door on the diagonal leg did not move
    a, b = mb.pts[2], mb.pts[3]
    L = math.dist(a, b)
    pre = sum(math.dist(mb.pts[i], mb.pts[i + 1]) for i in range(2))
    s = mb.doors[0][0] - pre
    p = (a[0] + (b[0] - a[0]) * s / L, a[1] + (b[1] - a[1]) * s / L)
    old_a, old_pre = (254.156, 103.25), 7.25 + 41.406
    s0 = 91.23 - old_pre
    p0 = (old_a[0] + (b[0] - a[0]) * s0 / L + design._TO_BATH[0] * design.BR_W_SHIFT,
          old_a[1] + (b[1] - a[1]) * s0 / L + design._TO_BATH[1] * design.BR_W_SHIFT)
    # (Dec 20 (2): it moves with the leg, square to it, toward the bath)
    assert p == (pytest.approx(p0[0], abs=0.02), pytest.approx(p0[1], abs=0.02))


def test_living_ns_dim_b_to_half_bath_wall():
    """Living N-S dimension runs from the interior face of B down to the
    living side of the half bath wall (P-KIT-S north face): 17'-4"."""
    import math
    import gen_cmu2
    m = Model(design)
    (a, b), = [(a, b) for n, ax, a, b in gen_cmu2.room_dims(m)
               if n == 'LIVING' and round(ax) == 90]
    kit = next(p for p in design.PARTITIONS if p.id == 'P-KIT-S')
    assert a[1] == pytest.approx(kit.pts[0][1] + kit.t / 2)
    assert kit.pts[0][0] <= a[0] <= kit.pts[1][0]
    g = m.geo['B']
    assert b[1] == pytest.approx(g['p0'][1] - m.t_in)
    assert g['p0'][0] <= b[0] <= g['p1'][0]
    assert math.dist(a, b) == pytest.approx(208 - 0.5 + design.DT)


def test_mb_width_from_n_corner_parallel_s2():
    """Closet 13'-0" width and the plan-east master bath width are gone;
    the master bath width runs parallel to S2 from the inside BD / NE
    corner to the bath side of the bath / closet wall."""
    import math
    import gen_cmu2
    m = Model(design)
    keys = {(n, round(ax) % 180) for n, ax, a, b in gen_cmu2.room_dims(m)}
    assert ('CLOSET', 30) not in keys and ('CLOSET', 120) in keys
    assert not any(k[0] == 'MASTER BATH' for k in keys)   # extra dims now
    a, b, h = gen_cmu2.extra_dims(m)[1]
    for lid in ('BD', 'NE'):                    # on both finish faces
        g = m.geo[lid]
        assert sum((a[i] - g['p0'][i]) * g['n'][i] for i in (0, 1)) == pytest.approx(m.t_in)
    k = -math.sin(math.radians(30)), math.cos(math.radians(30))
    assert a[0] * k[0] + a[1] * k[1] == pytest.approx(design.DIM_30_N, abs=1e-3)
    u = m.geo['S2']['u']
    d = ((b[0] - a[0]) / math.dist(a, b), (b[1] - a[1]) / math.dist(a, b))
    assert abs(d[0] * u[1] - d[1] * u[0]) < 1e-9          # parallel to S2
    mb = next(p for p in design.PARTITIONS if p.id == 'P-MB-N')
    assert gen_cmu2.seg_dist(b, mb.pts[2], mb.pts[3]) == pytest.approx(mb.t / 2)
    assert math.dist(a, b) == pytest.approx(68.914, abs=1 / 32)    # 5'-8 15/16"


def test_mb_stub_flush_and_depth_parallel_e():
    """Master bath / half bath N-S stub: bath face flush with the NE
    interior face.  Master bath depth runs parallel to E from the middle of
    the bath face of the N wall to the S2 interior face (11'-4 1/2")."""
    import math
    import gen_cmu2
    m = Model(design)
    mb = next(p for p in design.PARTITIONS if p.id == 'P-MB-N')
    assert mb.pts[0][0] == mb.pts[1][0]
    assert mb.pts[0][0] + mb.t / 2 == pytest.approx(m.geo['NE']['p0'][0] + m.t_in)
    a, b, h = gen_cmu2.extra_dims(m)[2]
    f0, f1 = gen_cmu2.leg_face(mb, 1, 1)              # bath side of the N wall
    yb = design.MB_Y - mb.t / 2                      # 105.5 (104.5 before Dec 19)
    assert f0 == pytest.approx((design.NE_IN + design.INT_SKIM, yb))
    assert a == pytest.approx(((f0[0] + f1[0]) / 2, yb))
    u = m.geo['E']['u']
    d = ((b[0] - a[0]) / math.dist(a, b), (b[1] - a[1]) / math.dist(a, b))
    assert abs(d[0] * u[1] - d[1] * u[0]) < 1e-9          # parallel to E
    g = m.geo['S2']
    n_in = ((b[0] - g['p0'][0]) * g['n'][0] + (b[1] - g['p0'][1]) * g['n'][1])
    assert n_in == pytest.approx(m.t_in)                   # on S2 skim face
    assert gen_cmu2.ray_hit(a, d, gen_cmu2.room_obstacles(m)) == \
        pytest.approx(math.dist(a, b))                    # nothing in between
    assert math.dist(a, b) == pytest.approx(139.754, abs=1 / 32)  # 11'-7 3/4" (no skim, CMU2-12)


def test_living_wall_junction_and_dims_dec17c():
    """Half bath / living wall runs east until its living face meets the
    living / bedroom wall's living face; that wall starts at the same point
    (its door unmoved).  B-middle and half bath spans; office, laundry and
    kitchen N-S dims on one line; half bath N-S dim on its laundry side."""
    import math
    import gen_cmu2
    m = Model(design)
    P = {p.id: p for p in design.PARTITIONS}
    kit, lv = P['P-KIT-S'], P['P-LV-BR']
    X = (kit.pts[1][0], kit.pts[1][1] + kit.t / 2)      # NE corner, living face
    f0, f1 = gen_cmu2.leg_face(lv, 0, -1)                 # living (left) face
    # X on that face line (thicker finished walls: 0.135" along from its start)
    Lf = math.dist(f0, f1)
    wf = ((f1[0] - f0[0]) / Lf, (f1[1] - f0[1]) / Lf)
    assert (X[0] - f0[0]) * wf[1] - (X[1] - f0[1]) * wf[0] == pytest.approx(0, abs=1e-4)
    assert 0 <= (X[0] - f0[0]) * wf[0] + (X[1] - f0[1]) * wf[1] < 0.2
    u = (math.cos(math.radians(30)), math.sin(math.radians(30)))
    n = (-u[1], u[0])
    d0 = (lv.pts[0][0] + u[0] * lv.doors[0][0], lv.pts[0][1] + u[1] * lv.doors[0][0])
    # (Dec 20 (2): + CLO_SHIFT toward the living, its start slid back along
    # the wall to the same y, the door keeping its distance from the start)
    k = -n[1] * design.CLO_SHIFT / u[1]
    assert d0 == (pytest.approx(231.5 + u[0] * (5.9 + k) + n[0] * (0.1175 + design.CLO_SHIFT), abs=0.02),
                  pytest.approx(148.72 + u[1] * (5.9 + k) + n[1] * (0.1175 + design.CLO_SHIFT), abs=0.02))
    ex = gen_cmu2.extra_dims(m)
    (a, b, h), (c, e, h2) = ex[3], ex[4]
    g = m.geo['B']
    assert a == pytest.approx((252, g['p0'][1] - m.t_in))       # the dimension's place on B
    assert gen_cmu2.seg_dist(b, *lv.pts) == pytest.approx(lv.t / 2)
    uE = m.geo['E']['u']                                # parallel to E
    dd = ((b[0] - a[0]) / math.dist(a, b), (b[1] - a[1]) / math.dist(a, b))
    assert abs(dd[0] * uE[1] - dd[1] * uE[0]) < 1e-9
    assert gen_cmu2.ray_hit(a, dd, gen_cmu2.room_obstacles(m)) == \
        pytest.approx(math.dist(a, b))                  # nothing in between
    mb = P['P-MB-N']
    assert c[1] == pytest.approx(mb.pts[1][1] + mb.t / 2)
    assert e[1] == pytest.approx(kit.pts[0][1] - kit.t / 2)
    assert mb.pts[1][0] - mb.t / 2 < c[0] < P['P-HB-E'].pts[0][0] - P['P-HB-E'].t / 2
    assert math.dist(c, e) == pytest.approx(35 - 1.0)       # MB N wall 1" N (Dec 19)
    dims = {(r, round(ax) % 180): (a, b) for r, ax, a, b in gen_cmu2.room_dims(m)}
    xs = {dims[(r, 90)][0][0] for r in ('OFFICE', 'LAUNDRY', 'KITCHEN')}
    assert len(xs) == 1
    hb = dims[('HALF BATH', 90)][0][0]
    assert hb < 178 and hb - (P['P-HALL-E'].pts[0][0] + P['P-HALL-E'].t / 2) < 5


def test_e_parallel_dims_aligned_and_labels_clear():
    """Bedroom 11'-9" and closet 2'-4" dims on the line of the living
    14'-1 7/8" dim (middle of B, parallel to E).  LIVING, BEDROOM and CLOSET
    labels clear of every dimension line, walls, and the ERV items."""
    import math
    import gen_cmu2
    m = Model(design)
    a, b, h = gen_cmu2.extra_dims(m)[3]
    uE = ((b[0] - a[0]) / math.dist(a, b), (b[1] - a[1]) / math.dist(a, b))
    off = lambda p: (p[0] - a[0]) * uE[1] - (p[1] - a[1]) * uE[0]
    dims = {(n, round(ax) % 180): (p, q) for n, ax, p, q in gen_cmu2.room_dims(m)}
    for key in (('BEDROOM', 120), ('CLOSET', 120)):
        for p in dims[key]:
            assert off(p) == pytest.approx(0, abs=1e-6), key
    assert dims[('LIVING', 0)][0][1] == pytest.approx(250.42)   # w line kept
    lines = [pq for pq in dims.values()] + [(p, q) for p, q, _ in gen_cmu2.extra_dims(m)]
    walls = gen_cmu2.room_obstacles(m)
    ring = gen_cmu2.offset_outline(m, m.t)

    def cross(a, b, c, d):
        o = lambda p, q, r: (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        return o(a, b, c) * o(a, b, d) < 0 and o(c, d, a) * o(c, d, b) < 0

    lsize = gen_cmu2.ROOM_LABEL_CLEAN
    for r in design.ROOMS:
        if r.name not in ('LIVING', 'BEDROOM', 'CLOSET'):
            continue
        half = len(r.name) * 0.62 * lsize / gen_cmu2.S / 2 + 1
        hh = 0.72 * lsize / gen_cmu2.S + 1
        ang = math.radians(r.axis if r.rot else 0)
        u1, u2 = (math.cos(ang), math.sin(ang)), (-math.sin(ang), math.cos(ang))
        c = [(r.x + u1[0] * s + u2[0] * t, r.y + u1[1] * s + u2[1] * t)
             for s, t in ((-half, -1), (half, -1), (half, hh), (-half, hh))]
        edges = list(zip(c, c[1:] + c[:1]))
        assert all(gen_cmu2.inside_ring(p, ring) for p in c), r.name
        for p, q in lines + walls:
            assert not any(cross(p, q, e0, e1) for e0, e1 in edges), r.name
        # ERV items sit on E and S2: keep the label off their ends of the room
        for o in m.openings:
            if o.id.startswith('ERV'):
                j0, j1 = m.op_s[o.id]
                pe = m.pt(o.run, (j0 + j1) / 2, m.t)
                assert min(math.dist(pe, p) for p in c) > 12, (r.name, o.id)


def test_plan_roof_edge_closed_and_labels_clear():
    """Plan roof edge is a closed dash-dot polyline (PyMuPDF drops a
    polygon's closing side, which was the S edge); S and BD run labels sit
    outside the roof edge."""
    import re
    import gen_cmu2
    m = Model(design)
    svg = gen_cmu2.draw_plan_letter(m, 1, clean=True)
    pl = re.findall(r'<polyline points="([^"]+)"[^>]*14 4 2 4', svg)
    assert len(pl) == 1
    pts = pl[0].split()
    assert pts[0] == pts[-1] and len(pts) == len(gen_cmu2.roof_outline(m)) + 1
    assert '14 4 2 4' not in ''.join(re.findall(r'<polygon[^>]*>', svg))
    segs = [ab for s in gen_cmu2.roof_segments(m) for ab in zip(s['pts'], s['pts'][1:])]
    for lid, off in (('S', 20 + design.RUN_LABEL_SHIFT['S']),
                     ('BD', 13 + design.RUN_LABEL_SHIFT.get('BD', 0))):
        g = m.geo[lid]
        p = m.pt(lid, g['L'] / 2, 0)
        edge = gen_cmu2.ray_hit(p, (-g['n'][0], -g['n'][1]), segs)
        assert off - edge >= 5, lid            # label clear of the edge


def test_elevation_letter_sheets():
    """One letter-landscape PDF per projected view: the elevation fills the
    drawing area (right of the info column) inside 1/2" margins, no title
    on the drawing, the info column fits, and the files are written."""
    import os
    import fitz
    import gen_elev
    m = Model(design)
    gen_elev.write_letters(m)
    for name in gen_elev.VIEWS:
        info = {}
        svg = gen_elev.draw_elev_letter(m, name, info)
        x0, y0, x1, y1 = info['draw']
        a0, b0, a1, b1 = info['area']
        assert a0 - 1e-6 <= x0 and x1 <= a1 + 1e-6 and b0 - 1e-6 <= y0 and y1 <= b1 + 1e-6
        assert (abs((x1 - x0) - (a1 - a0)) < 1e-6 or abs((y1 - y0) - (b1 - b0)) < 1e-6)
        assert a0 >= 36 and a1 <= 792 - 36 + 1e-6 and b1 <= 612 - 36 + 1e-6
        assert info['col_bottom'] < 612 - 36 - 12
        assert f'{name} ELEVATION' in svg and svg.count('ELEVATION') == 1
        assert 'T.O. roof' in svg or 'U/S roof' in svg
        assert 'EIFS face to face' in svg and 'eave to eave' in svg
        p = os.path.join(gen_elev.OUT, f'cmu2_elev_{name.lower()}_letter.pdf')
        pg = fitz.open(p)[0]
        assert (pg.rect.width, pg.rect.height) == (792, 612)
        txt = pg.get_text()
        assert f'{name} ELEVATION' in txt
    i = {}
    gen_elev.draw_elev_letter(m, 'SOUTH', i)
    assert 'W3-MB' in i['openings'] and 'S' in i['runs']


def test_furnished_letter_sheet():
    """Furnished plan: the fixtures inside the building, a door swing for
    every interior door, no room dimensions, written to a letter PDF."""
    import fitz
    import gen_furnish as gf
    from gen_cmu2 import offset_outline, inside_ring
    m = Model(design)
    ring = offset_outline(m, m.t)                 # interior block face
    for fx in design.FIXTURES:
        if fx['kind'] == 'shower':        # its edge ends sit on wall faces
            x0, y0, x1, y1 = gf.trench_box(fx['trench'])
            pts = [((x0 + x1) / 2, (y0 + y1) / 2)]
        else:
            o, f = gf.frame(m, fx)
            L = gf.Local(o, f)
            hw, d = fx['w'] / 2, fx['d']
            pts = L.pts([(-hw + .5, .5), (hw - .5, .5), (hw - .5, d - .5),
                         (-hw + .5, d - .5)])
        for p in pts:
            assert inside_ring(p, ring), (fx['kind'], p)
    kinds = {fx['kind'] for fx in design.FIXTURES}
    for k in ('ref', 'dw', 'sink1', 'range', 'washer', 'dryer', 'lav', 'toilet',
              'shower', 'bed', 'wh', 'ms'):
        assert k in kinds
    # each partition door appears once in DOOR_SWINGS
    seen = {(d['part'], d['door']) for d in design.DOOR_SWINGS}
    want = {(p.id, i) for p in design.PARTITIONS if p.status != 'removed'
            for i in range(len(p.doors))}
    assert seen == want
    # MB toilet centre >= 15" from the bath / bedroom wall face
    p = gf.part_by_id('P-MB-N')
    tl = next(fx for fx in design.FIXTURES if fx['kind'] == 'toilet'
              and fx['at'][1] == 'S2')
    o, _ = gf.frame(m, tl)
    a, b = p.pts[2], p.pts[3]
    u = ((b[0] - a[0]) / math.dist(a, b), (b[1] - a[1]) / math.dist(a, b))
    dist = abs((o[0] - a[0]) * u[1] - (o[1] - a[1]) * u[0]) - p.t / 2
    assert dist >= 15 - 1e-6
    svg = gf.draw_furnished_letter(m)
    assert "14'-1 7/8" not in svg and "13'-0\"" not in svg   # no room dims
    path = gf.write(m)
    pg = fitz.open(path)[0]
    assert (pg.rect.width, pg.rect.height) == (792, 612)
    txt = pg.get_text()
    assert 'furnished' in txt and 'BEDROOM' in txt and 'SHOWER' in txt


def test_minisplits_over_bedroom_door():
    """Bedroom and living mini-split heads back to back on P-LV-BR,
    centred on the bedroom door; three heads in all."""
    ms = [fx for fx in design.FIXTURES if fx['kind'] == 'ms']
    assert len(ms) == 3
    p = next(q for q in design.PARTITIONS if q.id == 'P-LV-BR')
    centre = sum(p.doors[0]) / 2
    lv = [fx for fx in ms if fx['at'][1] == 'P-LV-BR']
    assert sorted(fx['at'][3] for fx in lv) == ['L', 'R']
    for fx in lv:
        assert fx['at'][2] == pytest.approx(centre)


def test_bedroom_king_sleigh_no_fan_no_nightstands():
    """King sleigh bed at its frame overall size, 2" east of the bedroom
    door's east jamb, inside the E wall face; no fan, no nightstands."""
    fx = design.FIXTURES
    assert not any(f['kind'] == 'fan' for f in fx)
    assert not any(f['kind'] == 'cab' and f['at'][1] == 'P-LV-BR' for f in fx)
    bed = [f for f in fx if f['kind'] == 'bed']
    assert len(bed) == 1
    b = bed[0]
    assert (b['w'], b['d']) == (design.KING_BED_W, design.KING_BED_L)
    assert b['mattress'] == (76, 80) and b['sleigh']
    s = b['at'][2]
    p = next(q for q in design.PARTITIONS if q.id == 'P-LV-BR')
    assert s - b['w'] / 2 == pytest.approx(max(p.doors[0]) + 2)   # 2" from the door
    assert s + b['w'] / 2 <= 153.8 + 1e-6         # E wall face
    import gen_furnish as gf
    svg = gf.draw_furnished_letter(Model(design))
    assert f'KING {design.KING_BED_W:g} x {design.KING_BED_L:g}' in svg


def test_mb_shower_trench_drain():
    """Master bath shower drain: a 3" wide trench, 3" south of the N wall
    face, wall face to wall face across the shower."""
    import gen_furnish as gf
    sh = next(f for f in design.FIXTURES if f['kind'] == 'shower')
    x0, y0, x1, y1 = gf.trench_box(sh['trench'])
    p = next(q for q in design.PARTITIONS if q.id == 'P-MB-N')
    north_face = p.pts[1][1] - p.t / 2           # leg 1 bath face
    assert north_face - y1 == pytest.approx(3.0)
    assert y1 - y0 == pytest.approx(3.0)
    assert x0 == pytest.approx(design.NE_IN + design.INT_SKIM)   # NE skim face
    # east end on the bath face of the diagonal leg at the north edge
    a, b = p.pts[2], p.pts[3]
    L = math.dist(a, b)
    u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
    d = (x1 - a[0]) * u[1] - (y1 - a[1]) * u[0]   # signed distance, right side +
    assert d == pytest.approx(p.t / 2)


def test_living_twin_xl_daybed():
    """Living daybed: Twin XL (38 x 80 mattress) in its frame, back on the
    living face of the living / bedroom wall, east end at the E wall."""
    db = [f for f in design.FIXTURES if f['kind'] == 'daybed']
    assert len(db) == 1
    b = db[0]
    assert b['mattress'] == (38, 80)
    assert b['w'] >= 80 and b['d'] >= 38 + b['back'] + b['front']
    assert b['at'][1] == 'P-LV-BR' and b['at'][3] == 'L'
    assert b['at'][2] + b['w'] / 2 == pytest.approx(153.3)
    import gen_furnish as gf
    assert 'TWIN XL DAYBED' in gf.draw_furnished_letter(Model(design))


def test_living_sofa_stockholm_square_to_e():
    """Living sofa: IKEA Stockholm (83 1/8 x 34 5/8, seat 62 1/4 x 23 1/4),
    front square to the E wall, back midway between the open D1 and half
    bath leaves, clear of the ottoman, daybed and panel clearance."""
    import gen_furnish as gf
    m = Model(design)
    sofa = [f for f in design.FIXTURES if f['kind'] == 'sofa']
    assert len(sofa) == 1
    f = sofa[0]
    assert (f['w'], f['d']) == (83.125, 34.625)
    assert f['seat'] == (62.25, 23.25)
    o, fv = gf.frame(m, f)
    n = m.geo['E']['n']                       # inward normal of E
    assert fv[0] == pytest.approx(-n[0]) and fv[1] == pytest.approx(-n[1])
    L = gf.Local(o, fv)
    hw, d = f['w'] / 2, f['d']
    pts = L.pts([(-hw, 0), (hw, 0), (hw, d), (-hw, d)])
    # back midpoint: middle of the line between the free edges of the D1
    # and half bath leaves, each open 90 deg, slid 5.5" SE along its length
    # and 6" back from the E wall
    mid = ((192 + 200) / 2, (278 + 188) / 2)
    u = (-fv[1], fv[0])                       # along the sofa, toward NW
    assert o[0] - mid[0] == pytest.approx(-5.5 * u[0] - 6 * fv[0])
    assert o[1] - mid[1] == pytest.approx(-5.5 * u[1] - 6 * fv[1])
    # the open D1 leaf (x = 192, y 278 - 320) clears the sofa
    hw_, d_ = f['w'] / 2, f['d']
    for i in range(43):
        q = (192, 278 + i)
        a_ = (q[0] - o[0]) * u[0] + (q[1] - o[1]) * u[1]
        b_ = (q[0] - o[0]) * fv[0] + (q[1] - o[1]) * fv[1]
        assert abs(a_) > hw_ or b_ < 0 or b_ > d_
    # ottoman: sofa front edge >= 12" from its nearest corner
    ot = next(x for x in design.FIXTURES if x['kind'] == 'ottoman')
    cx, cy = ot['at'][1], ot['at'][2]
    h = ot['w'] / 2
    for q in ((cx - h, cy - h), (cx - h, cy + h), (cx + h, cy - h), (cx + h, cy + h)):
        assert (q[0] - o[0]) * fv[0] + (q[1] - o[1]) * fv[1] - d >= 12
    # clear of the daybed and the electrical panel working clearance
    # (separating axis: some edge of one rectangle has the other wholly
    # outside it)
    def rect(fx):
        o_, f_ = gf.frame(m, fx)
        u_ = (-f_[1], f_[0])
        h_, d__ = fx['w'] / 2, fx['d']
        return [(o_[0] + u_[0] * s * h_ + f_[0] * t, o_[1] + u_[1] * s * h_ + f_[1] * t)
                for s, t in ((-1, 0), (1, 0), (1, d__), (-1, d__))]

    def apart(P, Q):
        for A, B in ((P, Q), (Q, P)):
            for i in range(4):
                a_, b_ = A[i], A[(i + 1) % 4]
                nx, ny = b_[1] - a_[1], a_[0] - b_[0]
                sa = [(q[0] - a_[0]) * nx + (q[1] - a_[1]) * ny for q in A]
                sb = [(q[0] - a_[0]) * nx + (q[1] - a_[1]) * ny for q in B]
                if max(sa) <= 1e-9 < min(sb) or min(sa) >= -1e-9 > max(sb):
                    return True
        return False
    for kind in ('daybed', 'clearance'):
        other = next(x for x in design.FIXTURES if x['kind'] == kind)
        assert apart(pts, rect(other)), kind


def test_havberg_laundry_swap_office_door():
    """HAVBERG chair (26 x 39) and footstool (25 1/4 sq), footstool >= 12"
    from the sofa front; dryer on the W wall, washer on the half bath wall;
    office door hinged on its east jamb, swinging into the laundry."""
    import gen_furnish as gf
    fx = design.FIXTURES
    ch = next(f for f in fx if f['kind'] == 'armchair')
    ot = next(f for f in fx if f['kind'] == 'ottoman')
    assert (ch['w'], ch['d']) == (26.0, 39.0) and ch['seat'] == (25.25, 21.25)
    assert (ot['w'], ot['d']) == (25.25, 25.25)
    assert ch['at'][2] + ch['d'] / 2 == pytest.approx(353.5)      # back in the bump
    assert ch['at'][2] - ch['d'] / 2 - (ot['at'][2] + ot['d'] / 2) == pytest.approx(3)
    m = Model(design)
    s = next(f for f in fx if f['kind'] == 'sofa')
    o, fv = gf.frame(m, s)
    cx, cy, h = ot['at'][1], ot['at'][2], ot['w'] / 2
    gap = min((q[0] - o[0]) * fv[0] + (q[1] - o[1]) * fv[1] - s['d']
              for q in ((cx - h, cy - h), (cx - h, cy + h), (cx + h, cy - h), (cx + h, cy + h)))
    assert gap >= 12
    dr = next(f for f in fx if f['kind'] == 'dryer')
    wa = next(f for f in fx if f['kind'] == 'washer')
    assert dr['at'][:2] == ('run', 'W') and wa['at'][:2] == ('part', 'P-HALL-E')
    od = next(d for d in design.DOOR_SWINGS if d['part'] == 'P-OFF-N')
    assert od['hinge'] == 1 and od['side'] == 'L'     # east jamb, north = laundry
    p = gf.part_by_id('P-OFF-N')
    hinge, u = gf.part_at(p, max(p.doors[0]))
    assert u == pytest.approx((1.0, 0.0)) and gf.side_normal(u, 'L') == pytest.approx((0.0, 1.0))
    # open leaf (x = hinge) clear of the washer front
    o2, f2 = gf.frame(m, wa)
    assert o2[0] + f2[0] * wa['d'] > hinge[0] + 1


def test_laundry_dryer_duct():
    """Dec 25 (owner): LG washer and dryer on pedestals, keeping LG's clearances; the dryer as
    near the kitchen wall as it may, its port nearest an open cell; the core inside that cell, so no
    web or block end is cut, and at least 1/4" below the port."""
    import gen_furnish as gf
    import gen_struct as gst
    m = Model(design)
    fx = {f['kind']: f for f in design.FIXTURES if f['kind'] in ('washer', 'dryer')}
    off_n, kit_s = gf.part_by_id('P-OFF-N'), gf.part_by_id('P-KIT-S')
    south, north = off_n.pts[0][1] + off_n.t / 2, kit_s.pts[0][1] - kit_s.t / 2
    for k, spec in (('washer', design.WASHER), ('dryer', design.DRYER)):
        o, _f = gf.frame(m, fx[k])
        assert (fx[k]['w'], fx[k]['d']) == (spec['w'], spec['d'])
        assert fx[k]['h'] == design.PEDESTAL['h'] + spec['h']
        assert o[1] - spec['w'] / 2 - south >= design.APPL_SIDE - 1e-9
        assert north - (o[1] + spec['w'] / 2) >= design.APPL_SIDE - 1e-9
    assert fx['dryer']['at'][3] >= 5.0 and fx['washer']['at'][4] >= 4.0             # behind them
    assert design.DRYER_S + design.DRYER['w'] / 2 == pytest.approx(north - design.APPL_SIDE)

    v = design.DRYER_VENT
    port_s = design.DRYER_S + design.DRYER_PORT['north']
    port_z = design.PEDESTAL['h'] + design.DRYER_PORT['up']
    assert sum(m.op_s['DRYER-VENT']) / 2 == pytest.approx(v['s'])
    assert port_z - v['z'] >= 0.25                              # falls outward
    cell, off = gst.cell_at(v['s'])
    assert cell == 132 and abs(off) + v['d'] / 2 <= gst.CELL_HALF + 0.05             # one cell
    assert abs(v['s'] - port_s) <= 0.5                          # the duct runs straight
    assert not any(abs(b['s'] - cell) < 8 and b['z0'] < v['z'] < b['z1'] for b in gst.wall_bars(m, 'W'))
    h = next(h for h in gst.wall_holes(m) if h['what'] == 'dryer vent')
    assert not h['beam'] and gst.hole_status(m, h)[1] == 'inside one cell'
    # >= 3'-0" from the nearest opening (FBC-R M1502.3): W3-OW
    assert m.op_s['DRYER-VENT'][0] - m.op_s['W3-OW'][1] >= 36
    # the washer box clears LG's lowest drain height, 24" over the washer's feet, and hides behind it
    import gen_sheets as gs
    assert design.PEDESTAL['h'] + 24 <= gs.PHE_BOX[2] and gs.PHE_BOX[3] < fx['washer']['h']


def test_laundry_sheet_a402():
    """Dec 25 (owner): the laundry drawn to build from, every one of LG's clearances met; the
    transfer duct over the dryer clear of LG's 18", and its grille under the office smoke alarm."""
    import gen_laundry as gl
    import gen_sheets as gs
    m = Model(design)
    f = gl.facts(m)
    rows, nums = gl.clearance_rows(f)
    assert all(got >= least - 1e-6 for _, least, got in nums), nums
    assert len({r[0] for r in rows}) == len(rows)
    assert f['washer']['x0'] - f['dryer']['x1'] >= 48                    # the aisle between them
    assert f['dryer']['x1'] < f['swing'][0][0] - 36 - 3                  # D3's leaf clears the dryer
    # the alarm at its lowest (top 12" under the ceiling) over a 10" grille on the same face
    alarm_low = m.tie_top((f['xfer_x'], f['y0'] - f['off'].t)) - 12.0 - gs.ALARM_DIA
    assert design.XFER['z'] + 5.0 <= alarm_low
    assert [no for no, _ in gs.SHEETS].index('A-402') == [no for no, _ in gs.SHEETS].index('A-401') + 1


def test_laundry_makeup_air_and_machine_links():
    """Dec 25 (owner): the dryer's makeup air drawn (grille T-3 over D4, a 3/4" gap under it,
    FBC-R 9th Ed. M1502.6.1) in place of leaving a door open; washer and dryer link to their
    product pages on every sheet that draws them."""
    import fitz
    import gen_sheets as gs
    assert gs.D4_GAP == 0.75
    low = design.LAUNDRY_VENT_MIN
    assert design.T3['w'] * design.T3['h'] >= low['high']
    assert design.T3['z'] - design.T3['h'] / 2 >= low['high_z']
    a402, m101, a104 = (_set_text(no) for no in ('A-402', 'M-101', 'A-104'))
    assert 'MAKEUP AIR' in a402 and 'T-3' in a402 and 'leave a door open' not in a402.lower()
    assert 'T-3 20" x 6"' in m101
    assert 'D4: 3/4"' in a104
    doc = _built()
    ids = [no for no, _ in gs.SHEETS] + [no for no, _ in gs.SUPPLEMENTS]
    for no in ('A-402', 'P-101', 'P-102', 'M-101', 'M-102', 'E-101', 'E-102', 'E-103',
               'X-1', 'X-4'):
        uris = {ln.get('uri') for ln in doc[ids.index(no)].get_links()}
        assert {design.WASHER['url'], design.DRYER['url']} <= uris, no


def test_no_island_pendants():
    """The kitchen island pendant lights are removed."""
    assert not any(f['kind'] == 'pendant' for f in design.FIXTURES)


def test_panel_clearance_west_of_daybed():
    """Electrical panel working clearance (grey hatch): 30" wide x 36"
    deep on the living face of the bedroom wall, against the daybed's west
    end, clear of the sofa."""
    import gen_furnish as gf
    fx = design.FIXTURES
    c = next(f for f in fx if f['kind'] == 'clearance')
    db = next(f for f in fx if f['kind'] == 'daybed')
    assert (c['w'], c['d']) == (30, 36)
    assert c['at'][1] == 'P-LV-BR' and c['at'][3] == 'L'
    assert c['at'][2] + c['w'] / 2 == pytest.approx(db['at'][2] - db['w'] / 2)
    m = Model(design)
    o, f = gf.frame(m, c)
    L = gf.Local(o, f)
    rc = L.pts([(-15, 0), (15, 0), (15, 36), (-15, 36)])
    s = next(x for x in fx if x['kind'] == 'sofa')
    so, sf = gf.frame(m, s)
    SL = gf.Local(so, sf)
    sp = SL.pts([(-s['w'] / 2, 0), (s['w'] / 2, 0), (s['w'] / 2, s['d']), (-s['w'] / 2, s['d'])])
    # separating axis: the clearance's depth axis (f) separates them
    assert min((p[0] - o[0]) * f[0] + (p[1] - o[1]) * f[1] for p in sp) > 36


def test_w1_5ft4_wall_added_west():
    """W1 (N wall low window) 5'-4" wide: 8" more wall on its west side,
    east jamb unchanged (16" pier to D1); counter follows; lintel L3."""
    m = Model(design)
    j0, j1 = m.op_s['W1']
    assert (j0, j1) == (8.0, 72.0) and m.pt('N', j0)[0] == pytest.approx(64)
    assert m.op_s['D1'][0] - j1 == 16.0
    it = next(i for i in m.items if i.id == 'CTR')
    assert m.item_span(it) == (8.0, 72.0)
    l3 = next(li for li in m.lintels if li['run'] == 'N' and li['s0'] < j1 < li['s1'])
    assert (l3['s0'], l3['s1']) == (0.0, 80.0)


def test_overlay_a200_registration():
    """A200 overlay: the W and S exterior block faces of A200 land on this
    design's (unchanged) W and S faces; the letter PDF is written."""
    import gen_overlay as go
    if not os.path.exists(go.SRC):
        pytest.skip('IFP source PDF not present')
    import fitz
    m = Model(design)
    region = (-1, -1, 400, 400)
    paths = go.a200_paths(region)
    def has_seg(a, b, tol=0.1):
        return any(len(pts) == 2 and (
            (math.dist(pts[0], a) < tol and math.dist(pts[1], b) < tol) or
            (math.dist(pts[0], b) < tol and math.dist(pts[1], a) < tol))
            for pts, _ in paths)
    assert has_seg((0, 0), (0, 344))          # W exterior face, 28'-8"
    assert has_seg((136.04, 0), (0, 0), tol=0.1)   # S exterior face, 11'-4"
    assert m.geo['W']['L'] == 368 and m.geo['S']['L'] == design.OE_X == 135.625
    info = {}
    go.draw_overlay_letter(m, info)
    assert info['paths'] > 1000 and info['texts'] > 50
    p = go.write(m)
    pg = fitz.open(p)[0]
    assert (pg.rect.width, pg.rect.height) == (792, 612)
    assert 'overlay on' in pg.get_text()


def test_mb_sharp_corners_bd_ne_lines_kept():
    """Both master bath corners are sharp CIP; every wall line stays where the
    R24 curves had it; half bath 7'-6" E-W."""
    from gen_cmu2 import stake_points
    m = Model(design)
    kp = {f'K{i + 1}': p for i, (_, _, p, _, _) in enumerate(stake_points(m))}
    # square alcove K1-K4; square NE bump corner K5; sharp CIP corner K7
    fixed = {'K1': (0, 368), 'K2': (56, 368), 'K3': (56, 328), 'K4': (200, 328),
             'K5': (200, 368), 'K6': (288, 368),
             'K7': (280 + 24 * math.tan(math.radians(30)), 368),
             'K9': (464.785, 71.944),
             # K10: S2's block end, 8" past the old A6 tangent (298.508, -24.056)
             'K10': (298.508 - 8 * math.cos(math.radians(30)), -24.056 - 8 * 0.5),
             'K17': (design.OE_X, 88), 'K18': (design.OE_X, 0), 'K19': (0, 0)}
    for k, p in fixed.items():
        assert kp[k] == pytest.approx(p, abs=1e-3), k
    assert kp['K16'] == pytest.approx((200, 88), abs=1e-9)
    assert kp['K15'] == pytest.approx((200, 40), abs=1e-9)           # NE block end
    # BD still runs from K11 through the old A7 tangent point (209.022, 27.904)
    assert kp['K11'] == pytest.approx((284.325, -32.245), abs=1e-3)
    g = m.geo['BD']
    assert (209.0217 - g['p0'][0]) * g['n'][0] + (27.9035 - g['p0'][1]) * g['n'][1] == \
        pytest.approx(0, abs=2e-3)
    assert not {'A6', 'A7'} & set(m.by_id)
    assert all(m.by_id[k].mat == 'CIP' for k in ('S2C', 'BDC', 'BDN', 'NEC'))
    assert m.lengths['BD'] == 96 and m.lengths['NE'] == 48
    # BD_SHIFT is half of the inside face poured on BD's side of the S corner
    # with BD centred there
    t6 = math.tan(math.radians(design.A6_SWEEP / 2))
    assert m.lengths['BDC'] - m.t * t6 == pytest.approx(design.BD_SHIFT)
    # the block ends stay apart at the inside of the BD / NE corner
    assert math.dist(m.pt('BD', 96, m.t), m.pt('NE', 0, m.t)) > 2.25
    assert m.lengths['NT'] == 64 + 0.375                            # OE 3/8" W (Dec 20)
    assert m.closure_error() < 1e-9
    assert m.lengths['E'] == pytest.approx(336) and m.lengths['S2'] == pytest.approx(200)
    p = {q.id: q for q in design.PARTITIONS}
    assert p['P-MB-N'].pts[0][0] + p['P-MB-N'].t / 2 == pytest.approx(design.NE_IN + design.INT_SKIM)
    he, hb = p['P-HALL-E'], p['P-HB-E']
    assert (hb.pts[0][0] - hb.t / 2) - (he.pts[0][0] + he.t / 2) == pytest.approx(90)


def test_ne_bump_square_and_sharp_corners():
    """No arcs left: NB / B is a square block corner, B / E a sharp CIP corner
    (120 deg inside) on the unmoved wall lines; whole and half blocks only, no
    stacked joint; what hangs on B and E keeps its plan position."""
    import gen_cmu2
    import gen_sheets as gs
    from cmu2_model import Arc
    m = Model(design)
    assert not any(isinstance(e, Arc) for e in m.chain) and gen_cmu2.angle_dims(m) == []
    assert m.geo['C_A4']['p'] == pytest.approx((200, 368), abs=1e-9)
    g = m.geo['E']                       # E's line: through the old A5 tangent
    assert (300.7846 - g['p0'][0]) * g['n'][0] + (356 - g['p0'][1]) * g['n'][1] == \
        pytest.approx(0, abs=1e-3)
    assert m.pt('E', design.E_S0) == pytest.approx((300.7846, 356), abs=1e-3)
    assert m.by_id['C_A5'].angle == 60 and m.lengths['BC'] == m.lengths['EC'] == \
        pytest.approx(24 * math.tan(math.radians(30)) - 8)
    assert m.lengths['NB'] == 40 and m.lengths['B'] == 88
    for lid in ('N', 'NB', 'B', 'E'):
        last = set()
        for z in range(0, 144, 8):
            ps = m.course_pieces(lid, z)
            assert not any(u.kind == 'cut' for p in ps for u in p.units), (lid, z)
            js = {round(u.s1, 2) for p in ps for u in p.units if u.s1 < p.s1 - 0.1}
            assert not js & last, (lid, z)
            last = js
    # the block ends stay apart at the inside of the pour, as at BD / NE
    assert math.dist(m.pt('B', 88, m.t), m.pt('E', 0, m.t)) > 2.25
    x = {w: m.pt('B', w[2])[0] for w, *_ in gs.MEP_RECEPT if w[:2] == ('run', 'B')}
    assert list(x.values()) == [pytest.approx(268)]
    old = lambda s: (300.7846 + g['u'][0] * s, 356 + g['u'][1] * s)
    for s, was in ((gs.LS_RISER_S, 133.5),):
        assert m.pt('E', s) == pytest.approx(old(was), abs=1e-3)
    assert m.outline_area(-(design.INSUL_T + design.EIFS_T)) / 144 < 950      # RA-26-01


def test_kitchen_round_table_four_chairs():
    """The owner's 32" round table and 4 captain's chairs, placed as photographed; drawn on the furnished sheet.
    E-W the table is midway between the DW counter's E edge and the middle of the sofa's back.  The chairs clear each
    other, the post, the kitchen's pieces and the 3'-0" circles of X-4, and their arms go under the top."""
    import blend_finish as bf
    import gen_cmu2
    import gen_furnish as gf
    fx = design.FIXTURES
    assert not any(f['kind'] in ('island', 'stool') for f in fx)
    t, = [f for f in fx if f['kind'] == 'table']
    m = Model(design)
    ctr, sofa = (next(f for f in fx if f['kind'] == k) for k in ('counter', 'sofa'))
    east = max(gf.Local(*gf.frame(m, ctr))(x, ctr['d'])[0] for x in (-ctr['w'] / 2, ctr['w'] / 2))
    back = sofa['at'][1] - math.cos(math.radians(sofa['face'])) * sofa['d'] / 2
    tx = t['at'][1]
    assert t['w'] == t['d'] == 32 and t['at'][2] == pytest.approx(233.4375)
    assert tx - east == pytest.approx(back - tx) and tx == pytest.approx(114.589, abs=0.001)
    ch = [f for f in fx if f['kind'] == 'chair']
    assert len(ch) == 4
    ty, q = t['at'][2], design.KIT_CHAIR
    away = []
    for c in ch:                                               # the cushion's middle from the table's, whatever the group's turn
        a = math.radians(c['face'])
        k = q['mid'] - c['d'] / 2
        dx, dy = c['at'][1] + k * math.cos(a) - tx, c['at'][2] + k * math.sin(a) - ty
        away.append(math.hypot(dx, dy))
        assert math.cos(a) * dx + math.sin(a) * dy < -0.7 * away[-1]                   # turned to the table, more or less
    assert away == pytest.approx([22.9, 13.85, 22.25, 17.9], abs=0.1)
    put = lambda f, seq: gf.Local(*gf.frame(m, f)).pts(seq)
    gap = lambda P, Q: min(math.dist(p, r) for p in P for r in Q)
    rings = [[p for o in gf.chair_plan() for p in put(c, o)] for c in ch]
    low, high = ([[p for o in gf.chair_plan()[k] for p in put(c, o)] for c in ch] for k in (slice(1), slice(1, None)))
    for level in (low, high):                                  # cushions; arms and rails, which may pass over a cushion
        assert min(gap(a, b) for i, a in enumerate(level) for b in level[i + 1:]) > 0.3
    assert min(math.dist(p, (tx, ty)) for r in rings for p in r) > 4
    assert q['arm_z'][1] < design.KIT_TABLE_H - design.KIT_TABLE_T - 1.6
    solid = [f for f in fx if f['kind'] in ('counter', 'sink1', 'worktable', 'shelving', 'sofa', 'range')]
    for f in solid:
        box = put(f, [(x * f['w'] / 20, y * f['d'] / 4) for x in range(-10, 11) for y in range(5)])
        assert min(gap(r, box) for r in rings) > 24, f['kind']
    for _l, o, r in gen_cmu2.temp_circles(m, design.DOOR_CIRCLES + design.KIT_CIRCLES):
        assert min(math.dist(p, o) for ring in rings for p in ring) > r + 2
    top = max(v[2] for _mat, me in bf.furniture(t) for v in me.verts)
    assert top == design.KIT_TABLE_H == 30 and q['seat_z'] == 19                            # taped, as the width
    assert all(me.volume() > 0 for f in (t, ch[0]) for _mat, me in bf.furniture(f))
    assert '<circle' in gf.draw_furnished_letter(m)


def test_titleblock_ansi_c(tmp_path):
    """Standard ANSI C (22 x 17) landscape sheet: page size, 16.000" x 16.000"
    drawing area, bold border only (no zone labels), MangoCats wordmark in the
    strip, all text >= 8 pt as printed on 11x17 (template and a placed
    drawing), strip text black except the outlined wordmark letters, no
    large filled backgrounds outside the drawing."""
    import fitz
    import titleblock as tb
    m = Model(design)
    assert tb.DRAW.width == 16 * 72 and tb.DRAW.height == 16 * 72 and tb.STRIP_W == 4.5 * 72
    rooms = fitz.open()
    tb.write_rooms_sheet(m, rooms)
    for p in (tb.write_template(str(tmp_path / 't.pdf')),
              tb.save(rooms, str(tmp_path / 'r.pdf'))):
        doc = fitz.open(p)
        pg = doc[0]
        assert (pg.rect.width, pg.rect.height) == (22 * 72, 17 * 72)
        assert tb.min_font_pt(doc) >= 8 - 1e-3          # (float rounding)
        spans = [s for b in pg.get_text('dict')['blocks'] for ln in b.get('lines', ())
                 for s in ln['spans'] if s['text'].strip()]
        strip = [s for s in spans if tb.STRIP.contains(fitz.Point(s['origin']))]
        assert ''.join(s['text'] for s in strip).count('MangoCats') or \
            ''.join(s['text'] for s in strip if len(s['text']) == 1).startswith('MangoCats')
        for s in strip:
            if s['text'] not in 'MangoCats':
                assert s['color'] == 0, s['text']
        assert not any(not tb.STRIP.contains(fitz.Point(s['origin']))
                       and not tb.DRAW.contains(fitz.Point(s['origin'])) for s in spans)
        big = [d for d in pg.get_drawings() if d.get('fill') and d['fill'] != (1, 1, 1)
               and not tb.DRAW.contains(d['rect'])
               and d['rect'].width * d['rect'].height > 0.01 * pg.rect.width * pg.rect.height]
        assert not big


def test_ansi_c_set(tmp_path):
    """The ANSI C drawing sheets are pages of one PDF, in sheet order
    (gen_sheets.SHEETS: G-001 cover, A-101 rooms plan, A-102 course 2 +
    footing, A-103 roof plan, A-201 elevations N and S, A-202 E, W and at the
    notch (1/4"), A-302 exterior details, A-501, A-401, A-402, A-601, M-101, M-102, E-101), then
    the reference sheets X-1 and X-2 (a PDF of their own); every page 22 x 17, text >= 8 pt printed on
    11x17, text inside the drawing area or the title strip, sheet n OF N.
    A-202 carries the east elevation cut at mid NT (OE, south to the roof edge)
    and the southwest elevation square to BD, cut at the NE / NT corner.  Each view
    is drawn once; legend and heights on A-201, opening sizes on A-601 only."""
    import fitz
    import gen_elev
    import gen_sheets as gs
    import titleblock as tb
    m = Model(design)
    doc = _drawn(str(tmp_path))
    norm = lambda s: s.replace('\xa0', ' ').replace('\xad', '-')
    nos = tuple(no for no, _ in gs.SHEETS)
    N = len(nos)
    assert nos[:14] == ('G-001', 'G-002', 'G-003', 'G-004', 'C-101', 'C-102', 'S-001', 'S-101', 'S-102', 'S-201', 'S-301', 'S-302',
                        'S-501', 'S-502')
    assert nos[14:30] == ('A-101', 'A-102', 'A-103', 'A-104', 'A-105', 'A-106', 'A-201', 'A-202', 'A-301', 'A-302',
                          'A-303', 'A-401', 'A-402', 'A-403', 'A-404', 'A-501')
    assert len(doc) == N + len(gs.SUPPLEMENTS)       # + the reference sheets
    assert tb.min_font_pt(doc) >= 8 - 1e-3
    P = {}
    for i, (pg, no) in enumerate(zip(doc, nos + ('X-1', 'X-2'))):
        P[no] = pg
        assert (pg.rect.width, pg.rect.height) == (22 * 72, 17 * 72)
        txt = norm(pg.get_text())
        of = 'Reference' if no in ('X-1', 'X-2') else f'{i + 1} OF {N}'
        assert no in txt and of in txt, no
        for b in pg.get_text('dict')['blocks']:
            for ln in b.get('lines', ()):
                for s in ln['spans']:
                    if s['text'].strip():
                        o = fitz.Point(s['origin'])
                        assert tb.DRAW.contains(o) or tb.STRIP.contains(o), (no, s['text'])
    T = lambda no: norm(P[no].get_text())
    quarter = '1/4" = 1\'-0"'
    a201, a202 = T('A-201'), T('A-202')
    for no in nos:                       # opening sizes: A-601 only
        assert 'OPENINGS SEEN' not in T(no), no
    for name, here, other in (('NORTH', a201, a202), ('SOUTH', a201, a202), ('EAST', a202, a201), ('WEST', a202, a201)):
        assert f'{name} ELEVATION' in here and f'{name} ELEVATION' not in other, name
    assert 'EAST ELEVATION AT NOTCH' in a202 and 'CUT' in a202 and 'D2-OE' in a202
    assert 'LEGEND' in a201 and 'dashed blue: precast lintel' in a201 and 'dashed blue: precast lintel' not in a202
    assert 'Top of roof (seam)' in a201 and 'Top of roof (seam)' not in a202
    ff = gen_elev.A200_FF                # the notch views' FF level with each other
    assert set(ff) == {'NORTH', 'SOUTH', 'EAST', 'WEST', 'SW NOTCH', 'E NOTCH'}
    assert abs(ff['SW NOTCH'] - ff['E NOTCH']) < 0.01
    sup = T('X-1')                     # furnished plan, outside the numbering
    assert 'FURNISHED' in sup and f'OF {N}' not in sup and 'KING' in sup and 'DOORS' in sup
    for gone in ('R24', 'c1:', 'D1 entry 3', 'L4', 'L7 beam', 'W 28', 'S2 16'):
        assert gone not in sup, gone             # X-1: plain walls, no wall text
    tape = T('X-2')                    # supplement 2: tape distances + outline
    assert 'TAPE' in tape and 'DISTANCES' in tape and f'OF {N}' not in tape
    assert '3/16" = 1\'-0"' in tape
    import gen_stakes
    stc = gen_stakes.stakes(m, -(design.INSUL_T + design.EIFS_T))
    assert fmt_fi(math.dist(stc['ST1'], stc['ST2'])) in tape
    assert all(s[0] in tape for s in design.CORNER_STAKES)
    assert 'SOUTHWEST ELEVATION AT NOTCH' in ' '.join(a202.split()) and 'BD eave' in a202 and 'S2 16' in a202
    assert 'W3-MB' in a202 and 'W2-BR' in a202
    plans = ('S-101', 'S-102', 'S-201', 'A-101', 'A-103', 'M-101', 'M-102', 'E-101', 'E-102')
    for no in plans + ('A-201', 'A-202'):     # standard scales
        assert quarter in T(no), no
    for no in plans + ('A-201', 'A-202', 'X-1', 'X-2'):
        ws = [norm(w[4]) for w in P[no].get_text('words')]    # 10' scale bar
        assert "10'" in ws and "5'" not in ws, no
    roof = T('A-103')
    assert 'ROOF PLAN' in roof and 'CORNERS' in roof and 'PLAN N' in roof
    assert all(f'R{i}' in roof for i in range(1, 7)) and quarter in roof
    assert 'ROOM' in T('A-101') and 'PLAN N' in T('A-101')
    cover = T('G-001')
    assert 'FBC' in cover and '9th' in cover.replace('9TH', '9th') and 'VOLUNTARY' in cover.upper()
    assert all(no in cover for no in nos)             # sheet index
    assert 'PRIVATE SINGLE-FAMILY ADU' in cover and 'do not apply' in cover
    sched = T('A-601')
    assert all(o in sched for o in ('W3-OW', 'W2-BR', 'HW3', 'RW1', 'D1', 'D2-OE'))
    assert 'BEARING' in T('S-101') and '2x10 rafters' in T('S-201') and 'S-201' in T('A-103')
    site = T('C-101')                    # site plan on the survey
    assert "11.5'" in site and "25.5'" in site and 'RA-26-01' in site
    # Dec 19 (2): window types, polished shower, three ODUs, kitchen circuits,
    # lighting, cover key plan at a true scale with a 10' bar
    assert 'Double slider' in sched and 'OXXO' not in sched and sched.count('Awning, hand crank') == 3
    assert 'Fixed, single lite' in sched
    assert 'polished' in T('A-501').lower() and 'primer' in T('A-501')
    assert all(f'ODU-{i}' in T('M-102') for i in (1, 2, 3))
    assert all(k in T('E-101') for k in ('K-A', 'K-B', 'K-C'))
    assert 'S/CO' in T('E-103') and 'S/CO' not in T('E-101')
    assert 'C3: cove, line sets' in T('E-102') and 'LATER, up-light' not in T('E-102')
    assert '1/8" = 1\'-0"' in cover
    assert "10'" in [norm(w[4]) for w in P['G-001'].get_text('words')]
    assert 'CHECK' not in ''.join(gen_elev.notes(m))      # L7 within 1/64"


def test_elev_jamb_joints_drawn():
    """Elevations: the lintel bearing is a joint hole only in the lintel
    course, so the half-block joint 8" past a jamb is drawn below it (no
    24" block beside W1, D1, D2-OE, W2-*, W3-*)."""
    import gen_elev as ge
    m = Model(design)
    def hidden(lid, s, z):
        return any(a - 1e-6 <= s <= b + 1e-6 and z0 - 1e-6 <= z < z1 - 1e-6
                   for a, b, z0, z1 in ge.joint_holes(m, lid))
    for lid, s, z in (('N', 144, 8), ('OE', 8, 24),
                      ('E', 176, 32), ('W', 32, 24), ('W', 272, 56)):
        assert not hidden(lid, s, z)
    assert hidden('N', 72, 80) and hidden('N', 40, 40)   # lintel course / opening
    assert hidden('N', 80, 8)                         # W1 / D1 poured pier
    assert not any(h for h in ge.joint_holes(m, 'B'))   # RW1: ellipse covers


def test_elev_corner_joints_drawn():
    """Elevations: at a corner the course that starts 8" in (past the
    perpendicular wall's block end) has that joint drawn, so the corner shows
    an 8" block end, not a 24" block."""
    import gen_elev as ge
    m = Model(design)
    for lid in ('S', 'S2', 'W', 'E'):
        L = m.lengths[lid]
        k0, k1 = (e[0] == 'corner' for e in m.ends[lid])       # the run's block corners
        for end, at in ((k0, 8), (k1, L - 8)):
            assert not end or any(abs(j - at) < 1e-6 for z in (0, 8)
                                  for j in ge.course_joints(m, lid, z)), (lid, at)
        for z in (0, 8):
            assert all(1e-6 < j < L - 1e-6 for j in ge.course_joints(m, lid, z))
    assert 8 in ge.course_joints(m, 'S', 0) and \
        round(m.lengths['S'] - 8, 4) in ge.course_joints(m, 'S', 8)


def test_running_bond_through_opening_bands():
    """Pieces cut off by an opening carry the wall's running bond: no head
    joint lines up with the one in the course below, apart from jambs, CIP
    fill edges.  (OE's stacked joint 8" from its N corner went with the
    C_N2 corner flip: OE now lays 6 / 5 whole blocks.)"""
    m = Model(design)
    assert m.warnings == []
    def joints(lid, z):
        L = m.lengths[lid]
        return {round(e, 3) for pc in m.course_pieces(lid, z) for u in pc.units
                for e in (u.s0, u.s1) if 1e-6 < e < L - 1e-6}
    stacked = set()
    for lid in m.lengths:
        if lid not in m.by_id or not m.course_pieces(lid, 0):
            continue
        edges = {round(x, 3) for o in m.openings if o.run == lid
                 for x in m.op_s[o.id]}
        edges |= {round(x, 3) for pc in m.course_pieces(lid, 0)
                  for c in pc.cip for x in c}
        for z in range(8, 200, 8):
            for j in joints(lid, z - 8) & joints(lid, z):
                if j not in edges:
                    stacked.add((lid, j))
    assert stacked == set()
    # W3-MB on BD: sill and head courses no longer repeat
    assert not ({64.0, 80.0} & joints('BD', 40))     # BD +8" at each end
    assert not ({64.0, 80.0} & joints('BD', 72))


def test_c_n2_flip_and_office_door_window_halves():
    """C_N2 reversed: NT and OE lay whole blocks corner to corner (full
    corner units).  From the office door (D2-OE) to the office window
    (W3-OW) the one half block per course sits at the door in C1 and at the
    window in C2."""
    m = Model(design)
    assert m.end_flip['NT'] == (False, True) and m.end_flip['OE'] == (True, False)
    for c in (1, 2):
        assert m.run_stats('NT', c)[0] == {'full': 4 + (c == 2), 'half': 0, 'cut': 0}
        assert all(u.kind == 'full' for u in m._layout_run(m.by_id['OE'], c,
                                                           lambda o: False)[0].units)
    def halves(c):
        out = []
        for lid, lo, hi in (('OE', 48, 999), ('S', -99, 999), ('W', -99, 40)):
            out += [(lid, u.s0, u.s1) for pc in m.layout[c][lid] for u in pc.units
                    if u.kind == 'half' and u.s0 >= lo - 1e-6 and u.s1 <= hi + 1e-6]
        return out
    assert halves(1) == [('OE', 48.0, 56.0)]        # next to the door
    assert halves(2) == [('W', 32.0, 40.0)]         # next to the window


def test_a102_course2_footing():
    """A-102: course 2 block layout; no room labels or dimensions, no ERV or
    its penetrations, no door / window text, no roof edge; the footing
    outline (24" centred: 8" past each block face) and its dimensions."""
    import fitz
    import gen_cmu2
    import titleblock as tb
    m = Model(design)
    v = gen_cmu2.Svg(m)
    gen_cmu2.draw_plan_body(v, m, 2, clean=True, rooms=False, roof=False,
                           footing=True, erv=False, op_labels=False,
                           footing_dims=True, lintel_tags=False, item_text=False,
                           partition_opacity=0.25,
                           drop_items=('W1 counter',))
    import html
    svg = html.unescape(''.join(v.out[:v.deco_from]))
    assert '14 4 2 4' not in svg                    # roof edge dash-dot
    assert svg.count('stroke-dasharray="8 5"') == 3  # slab edge + bearing footing
    assert 'BEARING FOOTING: 16" wide, 12" below the slab' in svg
    for gone in ('KITCHEN', 'BEDROOM', 'ERV', 'D1 entry', 'AFF', "14'-0",
                 '>L1<', '>L4<', 'L7 beam', 'W1 counter', 'hose bibb'):
        assert gone not in svg, gone
    # partitions: one translucent path, drawn after (over) the footing outline
    assert svg.count('opacity="0.25"/>') >= 1 and '#f4f4f4' not in svg
    assert svg.index('stroke-dasharray="8 5"') < svg.index('fill="#757575"')
    it = next(i for i in m.items if i.label.startswith('W1 counter'))
    s0, s1 = m.item_span(it)
    ctr = gen_cmu2.Svg(m).P(gen_cmu2.band(m, it.run, s0, s1, it.n0, it.n1)[0])
    assert ctr not in svg                          # W1 counter outline gone
    assert '16" edge' in svg and 'outside to outside' in svg
    assert '>7 5/8" + 8 3/8"<' in svg              # flush with the block outside
    x0, y0, x1, y1 = gen_cmu2.footing_extents(m)
    assert x0 == pytest.approx(0.0, abs=1e-9)      # the exterior block face
    doc = fitz.open()
    tb.write_course2_sheet(m, doc, '2 OF 7')
    tb.write_foundation_sheet(m, doc, '3 OF 7')
    txt = doc[0].get_text().replace('\xa0', ' ').replace('\xad', '-')
    assert 'A-102' in txt and 'FOOTING' not in txt and all(w in txt for w in ('COURSE 1', 'COURSE 2', 'CRS 2 HALF', 'L4', 'L7 beam'))
    for c in (1, 2):                                # the table is the drawn courses, counted
        full = sum(m.run_stats(ln.id, c)[0]['full'] for ln in m.lines if ln.mat != 'CIP')
        assert txt.split('\nALL\n')[1].split()[2 * (c - 1)] == str(full)
    txt = doc[1].get_text().replace('\xa0', ' ').replace('\xad', '-')
    assert 'S-101' in txt and '16" wide x 22" deep' in txt and 'BEARING' in txt
    assert 'c2:' not in txt and 'x 8")' not in txt               # no block counts on the foundation plan


def test_partition_wedge_filled():
    """Partitions meeting end to end at an angle (P-KIT-S east end, P-LV-BR
    start): the wedge outside the bend is filled, its faces extended to where
    they intersect."""
    import gen_cmu2
    (poly, faces), = gen_cmu2.partition_joins()
    (a, x, b), = faces
    assert a == pytest.approx((design.KIT_E, 146.0), abs=0.01)   # KIT-S S face end
    assert x[1] == pytest.approx(146.0, abs=1e-6)             # on KIT-S S face line
    lv = next(p for p in design.PARTITIONS if p.id == 'P-LV-BR')
    (p0, p1) = lv.pts
    u = ((p1[0] - p0[0]) / math.dist(p0, p1), (p1[1] - p0[1]) / math.dist(p0, p1))
    for q in (x, b):                                          # on LV-BR S face line
        assert ((q[0] - p0[0]) * -u[1] + (q[1] - p0[1]) * u[0]) == pytest.approx(-lv.t / 2)


def test_sw_notch_view_clipped():
    """Southwest elevation at the notch: viewer square to BD (outward
    normal), drawing clipped at the NE / NT EIFS corner and running on
    past S2 to the end of its gutter, at the roof's E / S2 eave corner; clip_x keeps nothing outside
    its band."""
    import re
    import gen_elev as ge
    m = Model(design)
    v, body = ge.sw_notch_body(m, label=False)
    n = m.geo['BD']['n']
    assert v.d == (-n[0], -n[1])
    assert abs(v.h(m.pt('NT', 2.0, -ge.ENV)) - v.x0) < 1e-9
    from gen_cmu2 import gutter, roof_outline
    assert abs(v.x0 + v.width - max(v.h(p) for p in roof_outline(m) + gutter(m)['outer'])) < 1e-9
    assert any('S2 16' in e for e in body.el)
    clipped = ge.clip_x(['<polygon points="-5,0 5,0 5,5 -5,5" fill="#f00"/>',
                         '<polyline points="-5,1 15,1" stroke="#000"/>',
                         '<text x="20" y="0">X</text>'], 0, 10)
    xs = [float(x) for el in clipped
          for x in re.findall(r'(-?[\d.]+),', el)]
    assert len(clipped) == 2 and min(xs) >= 0 and max(xs) <= 10


def test_furnished_plain_walls():
    """X-1's plan (plain): every block / CIP piece in the full-block colour,
    no wall names, arc labels, lintel tags or door text; the letter sheet
    keeps its labels."""
    import gen_cmu2
    import gen_furnish
    m = Model(design)
    v = gen_cmu2.Svg(m)
    gen_furnish.draw_furnished_body(v, m, plain=True)
    svg = ''.join(v.out[:v.deco_from])
    assert gen_cmu2.C_HALF not in svg and gen_cmu2.C_CIP not in svg
    import html
    import re
    texts = ' | '.join(html.unescape(x) for x in re.findall(r'>([^<>]+)</text>', svg))
    for gone in ('CIP ', 'L4', 'D1 entry 3', '(19.00 x 8")'):
        assert gone not in texts, gone
    v2 = gen_cmu2.Svg(m)
    gen_furnish.draw_furnished_body(v2, m)
    assert '>CIP ' in ''.join(v2.out)


def test_plan_poly_outline_closed():
    """Plan outlines are closed polylines (a stroked <polygon> loses its
    closing side in the PDF): e.g. the W1 counter's west edge."""
    import re
    import gen_cmu2
    m = Model(design)
    v = gen_cmu2.Svg(m)
    v.poly([(0, 0), (10, 0), (10, 5), (0, 5)], fill='#fff', stroke='#000')
    fill, line = v.out[-2:]
    assert 'stroke="none"' in fill and line.startswith('<polyline')
    pts = re.search(r'points="([^"]*)"', line).group(1).split()
    assert len(pts) == 5 and pts[0] == pts[-1]


def test_bedroom_width_in_line_with_master_bath_width():
    import gen_cmu2
    """BEDROOM 13'-0" and the MASTER BATH width dimension share one line."""
    m = Model(design)
    u2 = (-math.sin(math.radians(30)), math.cos(math.radians(30)))
    mb = [(a, b) for a, b, h in gen_cmu2.extra_dims(m)
          if abs(h - 30) < 1e-6 and 5 * 12 < math.dist(a, b) < 6 * 12]
    assert len(mb) == 1
    off = mb[0][0][0] * u2[0] + mb[0][0][1] * u2[1]
    br = [r for r in gen_cmu2.room_dims(m) if r[0] == 'BEDROOM' and r[1] == 30][0]
    assert abs(br[2][0] * u2[0] + br[2][1] * u2[1] - off) < 0.01
    assert gen_cmu2.fmt_fi(math.dist(br[2], br[3])) == "13'-0 1/4\""


def test_wall_penetrations_on_elevations():
    """ERV exhaust in the top course under the tie beam, the inlet in course 11, level with
    the hung unit's ports (Dec 25), each centred on a block cell; dryer vent
    in course 2 centred on the dryer; range vent 3'-0" clear of the operable
    W3-K, on a cell in block (course 12), right under the level cove (CMU2-36);
    each drawn as a circle labelled with its id on the elevations (Dec 20 review)."""
    import gen_elev as ge
    m = Model(design)
    ops = {o.id: o for o in m.openings if o.kind == 'penetration'}
    assert set(ops) == {'ERV-IN', 'ERV-OUT', 'DRYER-VENT', 'RANGE-VENT', 'PLBG-VENT'}
    for k in ('ERV-IN', 'ERV-OUT'):
        s0, s1 = m.op_s[k]
        assert ((s0 + s1) / 2) % 8 == pytest.approx(4)
    assert m.pen_z(ops['ERV-OUT']) == m.cmu_top('S2', sum(m.op_s['ERV-OUT']) / 2) - 4 == 76
    assert m.pen_z(ops['ERV-IN']) == 84 < m.cmu_top('E', sum(m.op_s['ERV-IN']) / 2)
    assert m.pen_z(ops['DRYER-VENT']) == design.DRYER_VENT['z'] == 17    # test_laundry_dryer_duct
    fx = {f['kind']: f for f in design.FIXTURES if f['kind'] in ('dryer', 'range')}
    # range vent (Dec 19): >= 3'-0" (FBC-R M1506) from the operable W3-K
    # (awning), measured RO edge to vent edge
    rv = ops['RANGE-VENT']
    r0, r1 = m.op_s['RANGE-VENT']
    z0, z1 = m.pen_z(rv) - 3, m.pen_z(rv) + 3
    for k in ('W3-K',):
        o = next(x for x in m.openings if x.id == k)
        j0, j1 = m.op_s[k]
        dx = max(j0 - r1, r0 - j1, 0.0)
        dz = max((o.sill or 0) - z1, z0 - m.frame_head(o), 0.0)
        assert math.hypot(dx, dz) >= 36, (k, dx, dz)
    assert design.HOOD_DUCT['s'] == pytest.approx(fx['range']['at'][2] + 1) and (r0 + r1) / 2 % 8 == 4
    assert m.cmu_top('W', r0) >= m.pen_z(rv) + 4 and m.cmu_top('W', r1) >= m.pen_z(rv) + 4
    import gen_sheets as gs
    a, b, zs = next(r[2:] for r in gs.strip_runs(m) if r[0] == 'KITCHEN W')
    assert a < r0 and zs(r0) - z1 == 13                               # 1" under the cove
    sh = ge.Sheet()
    ge.draw_view(sh, ge.View(m, 'WEST', ge.VIEWS['WEST'], 0, 0, 1))
    svg = ''.join(sh.el)
    assert svg.count('<ellipse') >= 2          # dryer + range vents on W
    assert 'dryer vent' in svg and 'range hood vent' in svg


def test_a104_wide_d1_swing():
    """X-1 continues the D1 and half bath swing arcs a further 45 deg
    (finer dashes);
    the letter furnished sheet and the other plans do not."""
    import gen_cmu2
    import gen_furnish as gf
    m = Model(design)
    assert design.WIDE_SWINGS == {'D1': 45}       # half bath hinged W: stops at 90 deg
    ds = next(x for x in design.DOOR_SWINGS if (x['part'], x['door']) == ('P-KIT-S', 1))
    (h, tip, arc), = gf.part_door_swing(ds, 90, 135, 7)
    assert arc[0] == pytest.approx(tip)
    assert all(math.dist(h, q) == pytest.approx(math.dist(h, tip)) for q in arc)
    o = next(x for x in m.openings if x.id == 'D1')
    hinge, pts = gen_cmu2.door_swing(m, o, 90, 135, 7)
    w = o.leaf or (m.op_s['D1'][1] - m.op_s['D1'][0])
    assert all(math.dist(hinge, p) == pytest.approx(w) for p in pts)
    assert pts[0] == pytest.approx(gen_cmu2.door_swing(m, o, 0, 90)[1][-1])
    cnt = {}
    for plain in (True, False):
        v = gen_cmu2.Svg(m)
        gf.draw_furnished_body(v, m, plain=plain)
        cnt[plain] = sum('stroke-dasharray="1.5 2"' in e for e in v.out)
    assert cnt[True] - cnt[False] == 1


def test_undash_expands_dashes():
    """MuPDF's SVG reader ignores stroke-dasharray: svgdash.undash turns a
    dashed stroke into explicit dash pieces (fill kept separately)."""
    from svgdash import undash
    s = undash('<polyline points="0,0 10,0 10,10" fill="none" stroke="#000" '
               'stroke-width="1" stroke-dasharray="3 2"/>')
    assert 'dasharray' not in s
    assert s.count('M') == 4 and 'M10,0 L10,3' in s
    s = undash('<polygon points="0,0 9,0 9,9" fill="#fff" stroke="#000" '
               'stroke-dasharray="4 3"/>')
    assert s.startswith('<polygon') and 'stroke="none"' in s and '<path' in s
    plain = '<line x1="0" y1="0" x2="5" y2="0" stroke="#000"/>'
    assert undash(plain) == plain
    import fitz
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" width="100" height="20">'
           '<polyline points="0,10 100,10" fill="none" stroke="#000" '
           'stroke-width="2" stroke-dasharray="6 4"/></svg>')
    pdf = fitz.open('pdf', fitz.open('svg', undash(svg).encode()).convert_to_pdf())
    n = sum(1 for dr in pdf[0].get_drawings() for it in dr['items'] if it[0] == 'l')
    assert n == 10


def test_a103_corners_table(tmp_path):
    """A-103 CORNERS: a ruled table (corner, E and N from K19 as on S-101, top of roof), no
    underside-of-roof column."""
    import fitz
    import titleblock as tb
    doc = fitz.open()
    tb.write_roof_sheet(Model(design), doc, '3 OF 8')
    words = [w[4] for w in doc[0].get_text('words')]
    txt = doc[0].get_text().replace('\xa0', ' ')
    assert 'U/S roof / T.O. roof' not in txt
    i = words.index('CORNERS')
    j = words.index('E', i)
    assert words[j:j + 3] == ['E', 'N', 'ROOF']          # table header row
    for r in ('R1', 'R6'):
        assert r in words[i:]


def test_ansi_c_no_scale_ratio_in_drawing_area(tmp_path):
    """ANSI C set: plan and elevation scale bars carry no ratio label in the
    drawing area (the title strip's SCALE block gives it; detail sheets
    S-101 / A-104 / A-301 / A-302 / A-501 / A-401 / A-402 / A-601 / P-102 ... E-103 / X-3 / X-5 ... X-10, with several scales, caption
    each);
    A-103 marks K19, the corner table's origin."""
    import re
    import fitz
    import gen_sheets as gs
    import titleblock as tb
    doc = _drawn(str(tmp_path))
    nos = [no for no, _ in gs.SHEETS] + [no for no, _ in gs.SUPPLEMENTS]
    for i, pg in enumerate(doc):
        if nos[i] in ('S-101', 'A-104', 'A-105', 'A-602', 'A-303', 'A-403', 'A-404', 'A-301', 'A-302', 'A-501', 'A-401', 'A-402', 'A-601', 'P-102', 'P-103', 'M-101', 'M-102',
                      'M-103', 'E-102', 'E-103', 'X-3', 'X-5', 'X-6', 'X-7', 'X-8', 'X-9', 'X-10'):
            continue
        for b in pg.get_text('blocks'):
            if b[2] <= tb.DRAW.x1 + 1:
                assert not re.search(r'(1:\d+|\d") on ANSI', b[4].replace('\xa0', ' ')), (i, b[4])
    words = [w for w in doc[nos.index('A-103')].get_text('words') if w[2] <= tb.DRAW.x1]
    assert any(w[4] == 'K19' for w in words) and not any(w[4] == design.STAKE_REF for w in words)


def test_ansi_c_scales_on_a_triangular_scale(tmp_path):
    """Owner, 2026-12-26: every scale printed in the ANSI C set is an edge of
    an architect's triangular scale, or of an engineer's (site: 1" = 10' to
    60', and 1" = 5' read on the 50; small pipe parts: 1:2 to 1:6)."""
    import re
    import fitz
    import titleblock as tb
    arch = {'3': 4, '1-1/2': 8, '1': 12, '3/4': 16, '1/2': 24, '3/8': 32, '1/4': 48, '3/16': 64, '1/8': 96, '3/32': 128}
    assert tb.ARCH_SCALES == {1: 'FULL SIZE', **{r: f'{s}" = 1\'-0"' for s, r in arch.items()}}
    seen = set()
    for pg in _drawn(str(tmp_path)):
        txt = ' '.join(pg.get_text().replace('\xa0', ' ').replace('\xad', '-').split())
        strip = re.search(r'SCALE \(22 X 17\) (.*?) VERSION', txt)[1]
        found = re.findall(r'[\d/-]+" ?= ?\d+\'(?:-0")?(?= VERSION| on ANSI C|,|\.|;| |$)', txt) + \
            re.findall(r'(\S+) on ANSI C', txt)
        for s in found:
            a = re.fullmatch(r'([\d/-]+)" ?= ?1\'-0"', s)
            e = re.fullmatch(r'1" ?= ?(\d+)\'', s)
            if re.match(r"[\d/-]+[\"']", s) and '=' not in s:
                continue                                  # the end of one counted above
            assert (a and a[1] in arch) or (e and int(e[1]) in (5, 10, 20, 30, 40, 50, 60)) or \
                re.fullmatch(r'1:[2-6]', s), (pg.number + 1, s)
            seen.add(s)
        assert strip.upper() in ('AS NOTED', 'NONE') or any(s in strip for s in found), (pg.number + 1, strip)
    assert {'1/4" = 1\'-0"', '3/16" = 1\'-0"', '1/8" = 1\'-0"', '3" = 1\'-0"', '1" = 5\''} <= seen


def test_dec19_mep_and_shower_geometry():
    """Shower edge meets the bath / bedroom wall at the barn door's N jamb;
    ODU-1 sits 6" from W2-BR's NW jamb with the others NW along E, 12" apart;
    six kitchen counter receptacles on three circuits, two each, neighbours
    different; every smoke alarm wall-mounted >= 36" from a mini-split head;
    the half bath toilet keeps 17" to each side wall."""
    import gen_sheets as gs
    import gen_furnish as gf
    m = Model(design)
    f = gs.shower_facts(m)
    assert abs(f['gap']) < 1e-6
    od = gs.odus(m)
    assert m.op_s['W2-BR'][0] - od[0][3] == pytest.approx(gs.ODU_FROM_WINDOW)
    for a, b in zip(od, od[1:]):
        assert a[2] - b[3] == pytest.approx(gs.ODU_GAP)
    cs = [c for _w, c in gs.KITCHEN_COUNTER]
    assert len(cs) == 6 and all(cs.count(c) == 2 for c in set(cs)) and len(set(cs)) == 3
    assert all(a != b for a, b in zip(cs, cs[1:]))
    heads = [p for p, _n in gs.ms_heads().values()]
    for spec, _t in gs.MEP_ALARMS:
        p, _n = gs.where(m, spec)
        assert min(math.dist(p, h) for h in heads) >= 36
    hb, wc = gf.part_by_id('P-HB-E'), next(fx for fx in design.FIXTURES if fx['kind'] == 'toilet')
    assert wc['at'][:3] == ('part', 'P-HB-E', design.HB_TOILET_S)
    assert design.HB_TOILET_S == math.dist(*hb.pts) - design.HB_TOILET_S == 17         # centred (owner)
    assert max(gs.ls_lengths(m).values()) < 65


def test_dec19b_doors_alarms_lights_plumbing(tmp_path):
    """Half bath door RO east end on the toilet front; smoke alarms >= 36"
    from each head's EDGE and clear of receptacles; office / bedroom on two
    circuits each, one of each on the shared wall; strips 1'-0" below the
    ceiling; fixtures only on frame walls; P-101 in the set after A-601."""
    import gen_sheets as gs
    import gen_furnish as gf
    m = Model(design)
    d0, d1 = sorted(gf.part_by_id('P-KIT-S').doors)[1]
    ro_e = design.W_IN + d1 + design.DOOR_RO_EXTRA / 2
    assert ro_e == pytest.approx(design.HB_E_X - design.T6 / 2 - design.TOILET_GAP - design.TOILET['d'])
    # alarm-to-head clearance, edge to edge along the same wall
    # office: head over the office / laundry door (Dec 20 (2)); alarm
    # high on the W wall, >= 36" from the head's W edge, within 36" of the
    # high side (P-OFF-N)
    assert abs(design.OFFICE_HEAD_S - sum(design.OFFICE_DOOR) / 2) < 5      # over D3; E of its centre for the alarm
    hp, hn = gs.at_part('P-OFF-N', design.OFFICE_HEAD_S - design.OFFICE_HEAD_W / 2, 'R')
    ap, _an = gs.where(m, ('part', 'P-OFF-N', gs.OFFICE_ALARM_S, 'R'))
    assert design.OFFICE_HEAD_W == design.MINISPLIT['head'][0] == 39.28
    assert math.dist(hp, ap) - gs.ALARM_DIA / 2 == pytest.approx(36)
    assert gs.OFFICE_ALARM_S - gs.ALARM_DIA / 2 >= design.INT_SKIM   # clear of the W wall finish
    br = next(sp[2] for sp, _t in gs.MEP_ALARMS if sp[0] == 'part' and sp[1] == 'P-LV-BR')
    assert br - 2.5 - (22.8 + 23) >= 36
    # (alarms are on E-103, receptacles on E-101: no longer checked for overlap)
    for rec, walls in ((gs.OFFICE_RECEPT, ('P-OFF-N', 'S')),
                       (gs.BEDROOM_RECEPT, ('P-LV-BR',))):
        cs = [c for _w, c in rec]
        assert len(set(cs)) == 2 and all(cs.count(c) == 2 for c in set(cs))
        for wl in walls:
            on = {c for w, c in rec if w[1] == wl}
            assert len(on) == 2, (wl, on)
    assert all(w[0] == 'part' for w, _c in gs.BEDROOM_RECEPT)
    for name, wall, s0, s1, zf in gs.strip_runs(m):
        for s in (s0, s1):
            if name in ('KITCHEN W', 'LIVING E'):                # level (CMU2-36)
                assert zf(s) == design.LEVEL_COVE[1]
                continue
            c = (m.tie_top(m.pt(wall, s, m.t_in)) if wall in m.geo else
                 m.tie_top(gf.part_at(gf.part_by_id(wall), s)[0]))
            assert c - zf(s) == pytest.approx(gs.STRIP_BELOW.get(name, gs.STRIP_DROP))
    assert {t for spec, t in gs.WALL_LIGHTS if spec[0] != 'part'} == {'La', 'Lj'}      # over the sinks (CMU2-15, CMU2-28)
    nos = [n for n, _t in gs.SHEETS]
    assert nos.index('P-101') == nos.index('A-603') + 1
    L = gs.plumb_lines(m)
    assert L['H'][-1] == L['pts']['lav_mb']             # the loop ends at the MB lav


def test_dec19c_services_switch():
    """Water service rises in the closet / bath wall at S2; electric service
    enters at the P-LV-BR / E junction and runs under the slab to the panel;
    $j $k on the S side of the barn door."""
    import gen_sheets as gs
    import gen_furnish as gf
    m = Model(design)
    L = gs.plumb_lines(m)
    sh = L['pts']['shutoff']
    assert math.dist(sh, gf.part_by_id('P-MB-N').pts[-1]) == pytest.approx(4.0)
    assert L['C'][-1] == sh and L['C'][0] == L['pts']['wh_in']
    es = gs.elec_service(m)
    lv = gf.part_by_id('P-LV-BR')
    assert es['pts'][-1] == gf.part_at(lv, gs.PANEL_S)[0]
    assert math.dist(m.pt('E', es['s_j'], m.t_in), lv.pts[1]) < 0.1
    src = open(os.path.join(os.path.dirname(__file__), 'gen_sheets.py'), encoding='utf-8').read()
    assert "_mb_leg2_s(d.MB_DOOR[1] + 6), 'R'), '$j $k'" in src


def test_real_cmu_7_5_8():
    """Actual 7-5/8" block on the 8" module: walls 7-5/8" thick from the held
    exterior face; bodies 15-5/8" / 7-5/8"; block-jambed openings nominal +
    3/8" (or +3/16" where a jamb block sits right at a corner); corner-to-
    corner runs S (convex-convex) and NT (concave-concave) set 3/8" off the
    module (OE 3/8" W, Dec 20) so every head joint in them is exactly 3/8";
    partitions follow the real inside faces."""
    m = Model(design)
    assert m.t == design.WALL_T == pytest.approx(7.625)
    for c in (1, 2):
        for lid, pcs in m.layout[c].items():
            for pc in pcs:
                us = sorted(pc.units, key=lambda u: u.s0)
                for u in us:
                    b0, b1 = u.body
                    want = {'full': 15.625, 'half': 7.625}.get(u.kind, u.length - 0.375)
                    assert b1 - b0 == pytest.approx(want, abs=1e-9), (lid, u)
                for a, b in zip(us, us[1:]):
                    j = b.body[0] - a.body[1]
                    assert 0.125 <= j <= 0.75, (lid, c, j)       # TMS 602
    for o in m.openings:
        if o.kind in ('penetration', 'round') or any(o.cast) or any(o.pier):
            continue
        extra = (m.mo_s[o.id][1] - m.mo_s[o.id][0]) - o.width
        assert extra in (pytest.approx(0.0), pytest.approx(0.1875),
                         pytest.approx(0.375)), (o.id, extra)
    sp = {(lid, c): pc.spread for c in (1, 2) for lid, pcs in m.layout[c].items()
          for pc in pcs if abs(pc.spread) > 1e-9}
    # HPWH option 1: WN, 4'-8" between two outside corners, takes up 3/8" in its
    # three head joints (1/2" each)
    assert sp == {('WN', 1): pytest.approx(0.375), ('WN', 2): pytest.approx(0.375)}, sp
    for c in (1, 2):
        for lid in ('S', 'NT'):
            for pc in m.layout[c][lid]:
                us = sorted(pc.units, key=lambda u: u.s0)
                for a, b in zip(us, us[1:]):
                    assert b.body[0] - a.body[1] == pytest.approx(0.375, abs=1e-9)
    P = {p.id: p for p in design.PARTITIONS}
    assert P['P-OFF-N'].pts[0][0] == P['P-KIT-S'].pts[0][0] == design.WALL_T
    assert P['P-MB-N'].pts[0][1] == 88 + design.WALL_T
    assert m.outline_area(m.t) / 144 == pytest.approx(816.3, abs=0.05)   # square alcove, NE bump corners


def test_dec20_site_routing_strips():
    """C-101: the building stands where the owner's tapes from its corner stakes put it (2026-12-28).  Line sets ride the living cove (P-LV-BR living
    face), LS-3 the kitchen cove then P-HALL-E.  Hot trunk in the frame walls
    until the MB lav leg.  No Lc; sheets renumbered."""
    import gen_furnish as gf
    import gen_site
    import gen_sheets as gs
    m = Model(design)
    fx = gen_site.placement_facts(m)
    assert all(v == pytest.approx(design.SITE_S_FT) for v in fx['s2_to_south'])      # parallel: ST3 and ST4 tape the same
    assert fx['to_west'] == pytest.approx(design.SITE_W_FT) and design.SITE_S_FT == pytest.approx(12 + 10 / 12)
    import gen_stakes
    st, sept = gen_stakes.stakes(m, -(design.INSUL_T + design.EIFS_T)), gen_site.septic_stakes(fx['P'])
    assert len(gen_site.CORNER_TAPES) == 5
    for (a, b), t in gen_site.CORNER_TAPES.items():
        assert math.dist([c / 12 for c in st[a]], sept[b]) == pytest.approx(t, abs=2 / 12), (a, b)
    # Dec 31: corner stake 2 to the house's corner, against the survey's printed distances; the corner stakes to the
    # fences, all within 9" of the plan (they stand turned a little: notes/site-septic.md)
    assert fx['to_residence'] == pytest.approx(gen_site.RESIDENCE_TAPE, abs=0.5) and gen_site.RESIDENCE_TAPE == 21
    for tapes, line in ((gen_site.S_FENCE_TAPES, (gen_site.LINE_TOP, gen_site.LINE_BOT)), (gen_site.W_FENCE_TAPES, (gen_site.BOT_LEFT, gen_site.LINE_BOT))):
        for sid, t in tapes.items():
            assert abs(gen_site._dist_line(fx['P'](st[sid]), *line)) / gen_site.SURVEY_PT_FT == pytest.approx(t, abs=0.75), sid
    c101 = _set_text('C-101')
    assert all(x in c101 for x in ("21'-0\"", "33'-7\"", "23'-8 3/4\"", "13'-0 1/2\"", "13'-2\""))
    r = gs.ls_routes(m)
    lv = gf.part_by_id('P-LV-BR')
    hall = gf.part_by_id('P-HALL-E')
    A, B = lv.pts
    side = lambda p: (B[0] - A[0]) * (p[1] - A[1]) - (B[1] - A[1]) * (p[0] - A[0])
    for key in ('br', 'lv', 'of'):
        assert side(r[key][1]) > 0                       # living (L) side cove
    assert any(abs(p[0] - hall.pts[0][0]) < 1e-6 for p in r['of'])
    L = gs.plumb_lines(m)
    kit = gf.part_by_id('P-KIT-S')
    assert any(abs(p[1] - kit.pts[0][1]) < 1e-6 for p in L['H'][:L['n_wall']])
    assert L['H'][-1] == L['pts']['lav_mb']
    names = {n for n, *_ in gs.strip_runs(m)}
    assert not {'KITCHEN S', 'LIVING LV'} & names                     # C2, C3 go up to the ceiling: no strip on them (CMU2-38)
    assert gs.STRIP_SWITCH['KITCHEN W'] == 'a' and gs.STRIP_SWITCH['LIVING E'] == 'b'
    assert all(t != 'Lc' for _s, t in gs.WALL_LIGHTS)
    nos = [n for n, _ in gs.SHEETS]
    assert 'A-200' not in nos and 'A-502' not in nos and nos[4] == 'C-101'
    assert [n for n, _ in gs.SUPPLEMENTS] == [f'X-{i}' for i in range(1, 11)]


def test_dec20b_cove_piping_erv_walls():
    """P-101 hot trunk runs in the kitchen W and P-KIT-S cove boxes; M-101
    second supply branch up the bedroom E wall to S-2 (bedroom N end) and
    S-3 (living), a damper for each register and grille, no closet-wall register; P-HALL-E's
    laundry / office face flush with the office E finish; half bath 7'-6"."""
    import gen_furnish as gf
    import gen_sheets as gs
    m = Model(design)
    L = gs.plumb_lines(m)
    c0, c1 = L['cove']
    kit = gf.part_by_id('P-KIT-S')
    assert L['H'][c1][1] == pytest.approx(kit.pts[0][1] + kit.t / 2 + gs.PIPE_COVE)
    assert L['H'][c0][1] > m.op_s['RANGE-VENT'][1] and m.pen_z(next(o for o in m.openings if o.id == 'RANGE-VENT')) + 3 <= design.LEVEL_COVE[0]
    r = gs.erv_routes(m)
    assert 'br' not in r and set(r['dampers']) == {'D1', 'D4', 'D5'}       # VD-2, VD-3: in their registers
    lv = gf.part_by_id('P-LV-BR')
    A, B = lv.pts
    side = lambda p: (B[0] - A[0]) * (p[1] - A[1]) - (B[1] - A[1]) * (p[0] - A[0])
    assert side(r['s2']) < 0 < side(r['s3'])                 # bedroom / living sides
    hall, hbe = gf.part_by_id('P-HALL-E'), gf.part_by_id('P-HB-E')
    assert hall.pts[0][0] - hall.t / 2 == pytest.approx(design.OE_X - design.WALL_T - design.INT_SKIM)
    assert (hbe.pts[0][0] - hbe.t / 2) - (hall.pts[0][0] + hall.t / 2) == pytest.approx(90)


def test_dec20c_shower_plane_square_edge():
    """Shower edge runs square to P-MB-N leg 2 from the barn door's N jamb to
    the block finish face; the floor is one plane falling along leg 2, so the
    grate is lower at the W end (longer run) than at the E end."""
    import gen_furnish as gf
    import gen_sheets as gs
    from cmu2_model import add
    from gen_cmu2 import inside_ring, offset_outline
    m = Model(design)
    f = gs.shower_facts(m)
    w, e = f['pts']
    A, B, u = f['leg2']
    # Dec 20 (2): turned clockwise half way from square-to-leg-2 (210 deg)
    # to plan E-W (180 deg): 195 deg; the fall is square to the edge
    h = math.degrees(math.atan2(w[1] - e[1], w[0] - e[0])) % 360
    assert h == pytest.approx(195.0, abs=0.01)
    dn_ = f['down']
    assert abs(dn_[0] * (w[0] - e[0]) + dn_[1] * (w[1] - e[1])) < 1e-6 and dn_[1] > 0
    assert abs(f['gap']) < 1e-6                                     # at the N jamb
    # wall end on the block finish face (the flat NE wall, above the BD corner)
    g = m.geo['NE']
    dn = (w[0] - g['p0'][0]) * g['n'][0] + (w[1] - g['p0'][1]) * g['n'][1]
    assert dn == pytest.approx(m.t_in, abs=1e-6)
    assert inside_ring(add(w, (e[0] - w[0], e[1] - w[1]), 0.01), offset_outline(m, m.t))
    gw, ge = f['grate']
    assert gw > ge > 0 and 0.25 < gs.SHOWER_PITCH <= 0.5
    assert f['run'](e) == pytest.approx(0.0) and f['drop'](w) == pytest.approx(0.0)


def test_dec20_6_data_line():
    """Data conduit (Dec 20 (6) owner): enters 12" E of the water riser, runs
    under the slab square to S2 (beside the bath / bedroom wall), stubs up in
    P-HB-E; J3 on the office face of P-OFF-N, 1'-0" from the W wall (Dec 20 (32))."""
    import gen_furnish as gf
    import gen_sheets as gs
    m = Model(design)
    ds = gs.data_service(m)
    assert ds['s_d'] == pytest.approx(ds['s_w'] - gs.DATA_EAST)
    assert gs.DATA_EAST == 12.0
    a, b, top, stub = ds['pts']
    u2 = m.geo['S2']['u']
    v = (b[0] - a[0], b[1] - a[1])                   # under the footing: square to S2
    assert abs(v[0] * u2[0] + v[1] * u2[1]) < 1e-6
    v = (top[0] - b[0], top[1] - b[1])               # under the slab: beside the leg
    L = math.hypot(*v)
    assert abs(v[0] * design._L2U[1] - v[1] * design._L2U[0]) / L < 1e-3
    assert abs(v[0] * u2[0] + v[1] * u2[1]) / L < 1e-3   # leg is square to S2 (0.01 deg)
    hbe = gf.part_by_id('P-HB-E')
    assert stub[0] == pytest.approx(hbe.pts[0][0])  # in P-HB-E's stud bay
    assert hbe.pts[0][1] < stub[1] < hbe.pts[1][1]
    j3, n3 = ds['j3']
    hall = gf.part_by_id('P-HALL-E')
    off_n = gf.part_by_id('P-OFF-N')
    assert n3 == pytest.approx((0.0, -1.0))          # office (S) face of P-OFF-N
    assert j3[1] == pytest.approx(off_n.pts[0][1] - off_n.t / 2)
    assert j3[0] - (design.W_IN + design.INT_SKIM) == pytest.approx(12.0)
    assert gs.DATA_J3_Z == 16.0
    off = ds['office']
    assert off[-1] == j3 and off[-2][1] == pytest.approx(off_n.pts[0][1])   # in the wall
    d0, d1 = off_n.doors[0]
    assert off_n.pts[0][0] + d0 > j3[0]              # W of the office door: over its header
    # receptacle 28 (2-gang, 4") clear of J3's 1-gang box (2")
    s28 = next(w[2] for w, c in gs.OFFICE_RECEPT if w[1] == 'P-OFF-N' and c == '28')
    assert abs(gs.DATA_J3_S - s28) - (1.0 + 2.0) >= 1.0
    assert stub[1] > design.MB_Y                     # in the notch, N of the bath


def test_dec20_6_notch_screen():
    """X-3: the 36" screen door under the concrete beam, 2'-0" W fixed screen
    panel (owner), the E panel the rest; beam top on the roof bearing plane."""
    import gen_notch as gn
    import gen_sheets as gs
    import titleblock as tb
    m = Model(design)
    fx = gn.screen_facts(m)
    assert fx['side'][0] == pytest.approx(24.0) == pytest.approx(gn.SCREEN_W_SIDE)
    assert fx['side'][1] > fx['side'][0]
    assert (gn.ELEV_RATIO, gn.KEY_RATIO) == (16, 32)
    assert fx['side'][0] + fx['side'][1] + gn.SCREEN_DOOR_W == pytest.approx(fx['clear'])
    assert fx['top'] == pytest.approx(m.tie_top((fx['xc'], 0.0)))
    assert fx['us'] == pytest.approx(fx['soffit'] - design.EIFS_T)
    assert fx['transom'] > 0                          # the door fits under the beam
    assert fx['sw'] > tb.notch_beam(m)[0][0] and fx['se'] < tb.notch_beam(m)[1][0]
    assert ('X-3' in [no for no, _ in gs.SUPPLEMENTS])


def test_dec20_6_plumbing_kitchen_doors_cove():
    import gen_furnish as gf
    import gen_sheets as gs
    m = Model(design)
    # HB-1: mid of the first full module N of the WH room's wall face
    wh = gf.part_by_id('P-WH')
    s = gs.hb1_s()
    assert s % 8 == pytest.approx(4.0) and s - 4 >= wh.pts[0][1] + wh.t / 2
    assert s - 12 < wh.pts[0][1] + wh.t / 2
    # one kitchen drop, in the chase just N of the refrigerator, straight down off the wall lines
    pts = gs.plumb_points(m)[0]
    assert pts['kdrop'][1] == pytest.approx(design.KIT_REF_S + 16.5 + 3.5)
    assert design.WATER_CHASE_S >= design.KIT_REF_S + design.FRIDGE['w'] / 2
    r_face = design.W_IN + design.INT_SKIM
    assert r_face < pts['xc'] - gs.PIPE_OFF and pts['xc'] < r_face + design.WATER_CHASE[1]
    # single-bowl right-drainboard sink, under W3-K
    sink = next(f for f in design.FIXTURES if f['kind'] == 'sink1')
    assert (sink['w'], sink['d'], sink['bowl']) == (45, 24, 18.0)
    a, b = design.KIT_SINK_S - 22.5, design.KIT_SINK_S + 22.5
    assert m.op_s['W3-K'][0] <= a + 2.5 and a + 19.5 < m.op_s['W3-K'][1] < b      # the bowl under it
    # the sink is centred on W3-K to the nearest 8" block step
    assert abs(design.KIT_SINK_S - sum(m.op_s['W3-K']) / 2) <= 4
    # half bath door: hinged W, into the kitchen
    hb = next(s_ for s_ in design.DOOR_SWINGS if s_['part'] == 'P-KIT-S' and s_['door'] == 1)
    assert hb['hinge'] == 0 and hb['side'] == 'L'
    # office head centred over the office door
    assert abs(design.OFFICE_HEAD_S - sum(design.OFFICE_DOOR) / 2) < 5      # over D3; E of its centre for the alarm
    # bedroom E wall: strip e, on a ledge to come (CMU2-34; it was on the ERV's cove)
    assert gs.STRIP_SWITCH['BEDROOM E'] == 'e' and gs.COVE_FRONT['BEDROOM E'] == 0
    b0, b1 = gs.bedroom_e_span(m)
    assert b1 - b0 > 100


def test_dec20_8_s101_layout_table():
    """S-101 carries the building layout (block face, from K19); no permit
    sheet points at an X- reference sheet."""
    import re
    import fitz
    import gen_sheets as gs
    import titleblock as tb
    m = Model(design)
    rows = tb.layout_points(m)
    ks = [r[0] for r in rows]
    assert ks[-1] == 'K19' and rows[-1][2] == pytest.approx((0.0, 0.0))
    assert not any(r[1].startswith('J:') for r in rows)
    corners = {r[1]: r[3] for r in rows if r[1].startswith('C_')}
    assert corners['C_SW'] == '90.00\u00b0' and corners['C_NW'] == '270.00\u00b0'
    assert corners['C_WHW'] == corners['C_WHE'] == '90.00\u00b0'
    assert corners['C_A4'] == '90.00\u00b0' and corners['C_A5'] == '120.00\u00b0'
    assert not any(r[1].startswith(('C:', 'T:')) for r in rows)       # no curves
    doc = _built()
    n = len(gs.SHEETS)
    for pg in list(doc)[:n]:                         # the cover's index too: the X sheets are another PDF
        t = pg.get_text().replace('\xad', '-')
        assert not re.search(r'\bX-[0-9]', t), pg.number
    s101 = [no for no, _ in gs.SHEETS].index('S-101')
    assert 'BUILDING LAYOUT' in doc[s101].get_text().replace('\xa0', ' ')


def test_dec20_8_electrical_round():
    """G-001 index lists only numbered sheets; E-103 alarms + data; split
    receptacles; rec 27 on P-HB-E; strip m in the half bath; laundry lights
    over both doors; no office fixture; J2-J3 through the half bath cove."""
    import gen_sheets as gs
    m = Model(design)
    assert [n for n, _ in gs.SHEETS][-3:] == ['E-101', 'E-102', 'E-103']
    assert ('P-HB-E', gs.HB_REC_S, 'R') == tuple(
        w[1:] for w, c in gs.BEDROOM_RECEPT if c == '27' and w[1] != 'P-LV-BR')[0]
    assert set(gs.SWITCHED_RECEPT.values()) == {'f', 'n', 'p', 'q'}
    rec = {(w[1], w[2]): c for w, c, _k in gs.MEP_RECEPT}
    assert rec[('P-OFF-N', gs.OFF_REC30_S)] == '30' and rec[('S', 106)] == '28'
    assert rec[('P-CLO', 5)] == '18' and rec[('P-LV-BR', 134)] == '27'
    tags = [t for _w, t in gs.WALL_LIGHTS]
    assert 'Lf' not in tags and tags.count('Lh') == 2
    lh = [w for w, t in gs.WALL_LIGHTS if t == 'Lh']
    c = {'P-KIT-S': sum(design.LAUNDRY_DOOR) / 2, 'P-OFF-N': sum(design.OFFICE_DOOR) / 2}
    assert {(w[1], w[3]) for w in lh} == {('P-KIT-S', 'R'), ('P-OFF-N', 'L')}
    assert all(w[2] == pytest.approx(c[w[1]]) for w in lh)
    runs = {r[0]: r for r in gs.strip_runs(m)}
    hb = runs['HALF BATH']
    assert hb[1] == 'P-KIT-S' and gs.STRIP_SWITCH['HALF BATH'] == 'm'
    x0 = design.PARTITIONS[2].pts[0][0]
    assert hb[2] + x0 > design.HALL_X and hb[3] + x0 < design.HB_E_X
    ds = gs.data_service(m)
    yc = design.KIT_Y - design.T6 / 2 - gs.HB_COVE_OFF
    assert any(abs(p[1] - yc) < 1e-6 for p in ds['office'])


def test_dec20_11_outlets_closet_strip_s3():
    """Rec 27 6" N of P-HB-E's S end; 30 on P-OFF-N at the same offset from
    the office E wall finish as 30 on S; $g in the office gang; closet strip l
    (down, ledge) replaces Ll.  (S-3 left the living NE corner: CMU2-34.)"""
    import gen_sheets as gs
    m = Model(design)
    assert gs.HB_REC_S == pytest.approx(1.5 + gs.HB_REC_W / 2)   # N side of the S stud
    e_face = design.OE_X - design.WALL_T - design.INT_SKIM
    x_s = gs.where(m, ('run', 'S', 30))[0][0]
    x_n = gs.where(m, ('part', 'P-OFF-N', gs.OFF_REC30_S, 'R'))[0][0]
    assert e_face - x_n == pytest.approx(e_face - x_s)
    assert 'Ll' not in [t for _w, t in gs.WALL_LIGHTS]
    runs = {r[0]: r for r in gs.strip_runs(m)}
    cl = runs['CLOSET']
    assert cl[1] == 'P-CLO' and gs.STRIP_SWITCH['CLOSET'] == 'l'
    import gen_furnish as gf
    p_ = gf.part_at(gf.part_by_id('P-CLO'), 50)[0]
    assert cl[4](50) == pytest.approx(m.tie_top(p_) - design.WALL_GAP - 0.75)
    assert gs.STRIP_OFF['CLOSET'] == 4.0 and gs.CLO_LEDGE_W == 6.0


def test_dec20_12_hbe_stud_bays_fit():
    """Review item 11: everything in P-HB-E fits its stud bays."""
    import gen_sheets as gs
    m = Model(design)
    it = gs.hbe_items(m)
    D = gs.HBE_STUD_D
    studs = gs.HBE_STUDS
    bays = [(a[1], b[0]) for a, b in zip(studs, studs[1:])]
    boxes = it['boxes']
    for name, face, s0, s1, z0, z1, dep in boxes:
        assert any(b0 <= s0 and s1 <= b1 for b0, b1 in bays), name   # inside a bay
        assert dep <= D, name
    # no two boxes collide: same face overlapping, or opposite faces too deep
    for i, a in enumerate(boxes):
        for b in boxes[i + 1:]:
            ov = a[2] < b[3] and b[2] < a[3] and a[4] < b[5] and b[4] < a[5]
            if ov:
                assert a[1] != b[1] and a[6] + b[6] <= D, (a[0], b[0])
    # vertical runs: clear of studs; where they pass a box, box + pipe fit the depth
    for name, kind, pts, od in it['runs']:
        for p, q in zip(pts, pts[1:]):
            if abs(p[0] - q[0]) > 1e-6:
                assert od <= gs.HBE_BORE_MAX - 0.125, name             # bored, 60% rule
                continue
            s = p[0]
            assert not any(a - od / 2 < s < b + od / 2 for a, b in studs), name
            z0, z1 = sorted((p[1], q[1]))
            for bn, face, s0, s1, bz0, bz1, dep in boxes:
                if s0 - od / 2 < s < s1 + od / 2 and z0 < bz1 and bz0 < z1:
                    end = (bn.startswith('PB') and name == 'data conduit') or \
                          (bn.startswith('J1') and name == 'J2-J3 cable') or \
                          (bn.startswith('J1') and name == 'J1 cable') or \
                          (bn.startswith('cond') and name == 'condensate')
                    assert end or dep + od <= D, (name, bn)
    # the pull box sits in a bay and the conduit enters its bottom
    de = boxes[0]
    assert de[3] - de[2] <= bays[0][1] - bays[0][0]
    assert de[2] < gs.DATA_ENC_S < de[3]


def test_dec20_13_barn_door_step():
    """Owner: the master bath step at the barn door is 3/8", beveled 1:2,
    shown on A-501 (detail 4, plan 1)."""
    import re
    import fitz
    import gen_sheets as gs
    assert gs.MB_STEP == pytest.approx(0.375)
    assert gs.MB_BEVEL == pytest.approx(0.75)
    doc = fitz.open()
    gs.write_shower(Model(design), doc, '14 OF 21')
    t = re.sub(r'\s+', ' ', doc[0].get_text().replace('\xad', '-').replace('\xa0', ' '))
    assert '4 BARN DOOR STEP' in t
    assert '3/8" step, 1:2 bevel (ADA 303.3)' in t
    assert '1/2" recommended' not in t


def test_dec20_15_data_option1():
    """Owner option 1: router outside on a shelf; J1 J2 on the S side of the
    middle stud, receptacle 27 on the N side of the S stud (both 5'-0" AFF);
    a 12" pull box at 16" AFF; shelf half way between the plate bottoms and
    the 4-gang plate top."""
    import gen_sheets as gs
    m = Model(design)
    it = gs.hbe_items(m)
    bx = {b[0]: b for b in it['boxes']}
    studs = gs.HBE_STUDS
    assert bx['J plate, 8 jacks'][3] == pytest.approx(studs[1][0])      # S face, middle stud
    assert bx['receptacle 27'][2] == pytest.approx(studs[0][1])    # N face, S stud
    pb = bx['PB data pull box']
    assert (pb[4] + pb[5]) / 2 == pytest.approx(16.0)
    assert pb[3] - pb[2] >= 8 * 1.5 and pb[5] - pb[4] >= 8 * 1.5
    assert pb[2] < gs.DATA_STUB_S - 0.95 and gs.DATA_STUB_S + 0.95 < pb[3]
    assert gs.HBE_SHELF_Z == pytest.approx(54.0)


def test_dec25_three_way_switches():
    """No switch on the kitchen face by D4 (shelving there): $3a on the laundry
    face with $h, $3b in the bedroom's 4-gang with $e $p $q, inside its stud bay;
    each 3-way switch is in two places."""
    import inspect
    import re
    import gen_sheets as gs
    src = inspect.getsource(gs.write_lighting)
    sw = src[src.index('    sw = ['):src.index('for spec, lab in sw')]
    assert "SW_D4_S, 'L')" not in sw and "SW_D4_S, 'R'), '$h\\n$3a')" in sw
    assert "'P-HB-E', HBE_SW_S, 'R'), '$e $p $q\\n$3b')" in sw
    assert len(re.findall(r'\$3a', sw)) == len(re.findall(r'\$3b', sw)) == 2
    b = {x[0]: x for x in gs.hbe_items(Model(design))['boxes']}['$e $p $q $3b 4-gang']
    assert gs.HBE_STUDS[1][1] < b[2] and b[3] < gs.HBE_STUDS[2][0] and b[2] == pytest.approx(23.125)


def test_dec20_16_rec27_two_gang():
    """Receptacle 27 is a 2-gang (two duplexes, Dec 20 (30)) on the N side of
    the S stud; the condensate drop still fits behind it."""
    import gen_sheets as gs
    m = Model(design)
    bx = {b[0]: b for b in gs.hbe_items(m)['boxes']}
    r = bx['receptacle 27']
    assert r[3] - r[2] == pytest.approx(4.0) and r[2] == pytest.approx(1.5)
    assert r[3] < bx['J plate, 8 jacks'][2]
    assert ('P-HB-E', gs.HB_REC_S) in gs.RECEPT_KIND
    assert any(k == '2g' for _w, _c, k in gs.MEP_RECEPT)
    assert not any(k == '4g' for _w, _c, k in gs.MEP_RECEPT)


def test_dec20_17_office_two_gang():
    """Every office receptacle is a 2-gang (two duplexes)."""
    import gen_sheets as gs
    kinds = {(w[1], w[2]): k for w, _c, k in gs.MEP_RECEPT}
    assert all(kinds[(w[1], w[2])] == '2g' for w, _c in gs.OFFICE_RECEPT)


def test_dec20_18_septic_sw_corner():
    """C-101 shows an OSTDS zone (design by others) in the SW corner, by the owner's six
    stakes (Dec 27, 28): every tape kept within 1/2"; the install zone past D4-D5 to 5' from the
    building but not past D3-D5, nor inside the quarter circle D5-D6 round the palm; the expansion
    area E of that edge, with the ground at the palm; the two apart, with no gap, and big
    enough for the sand drainfield plus its 1.5x open ground and a tank; no tank or trenches drawn."""
    import math
    import gen_cmu2
    import gen_site as gs_
    from cmu2_model import Model
    m = Model(design)
    P = gs_.Placement(m)
    f = gs_.zone_facts(m, P)
    D = f['stakes']
    assert len(gs_.SEPTIC_TAPES) == 13
    for (a, b), t in gs_.SEPTIC_TAPES.items():
        assert math.dist(D[a], D[b]) == pytest.approx(t, abs=0.5 / 12), (a, b)
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    off = lambda k, a, b: abs(gs_._dist_line(pg(D[k]), a, b)) / gs_.SURVEY_PT_FT
    S, W = (gs_.LINE_TOP, gs_.LINE_BOT), (gs_.BOT_LEFT, gs_.LINE_BOT)
    for k, ln in (('D1', S), ('D3', S), ('D2', W)):
        assert off(k, *ln) == pytest.approx(gs_.SEPTIC_FENCE, abs=0.5 / 12), k
    for k in ('to_south', 'to_west', 'to_building'):
        assert f[k] >= gs_.SEPTIC_SETBACK - 1e-6, (k, f[k])
    assert f['to_building'] == pytest.approx(gs_.SEPTIC_SETBACK, abs=0.05)
    # the palm: 90 degrees from D5 to D6, S of them; the line D3-D5 runs on into the arc
    c, r, arc = gs_.palm_arc(D)
    v5, v6 = ([D[k][i] - c[i] for i in (0, 1)] for k in ('D5', 'D6'))
    assert math.hypot(*v5) == pytest.approx(math.hypot(*v6)) == pytest.approx(r) and abs(v5[0] * v6[0] + v5[1] * v6[1]) < 1e-6
    assert all(math.dist(c, q) == pytest.approx(r) for q in arc) and r == pytest.approx((4 + 5.5 / 12) / 2 ** 0.5, abs=0.01)
    assert abs(gs_._side(D['D3'], D['D5'])(c)) / 7.75 == pytest.approx(r, abs=0.02)
    # that edge parts the two: E of D3-D5 the install zone has only the ground N of the arc, W of the palm-D6 line
    side, end = gs_._side(D['D3'], D['D5']), gs_._side(c, D['D6'])
    assert max(map(side, f['exp'])) / 7.75 < 0.01 and min(map(end, f['zone'])) > -1e-6
    assert min(gs_._seg_dist(c, a, b) for a, b in zip(f['zone'], f['zone'][1:] + f['zone'][:1])) == pytest.approx(r, abs=0.005)
    assert 410 < f['area'] < 418 and 196 < f['exp_area'] < 205        # the building as taped on 2026-12-28
    assert all(q in f['zone'] and q in f['exp'] for q in arc)                          # no gap between the two
    assert f['area'] > gs_._poly_area([D[k] for k in ('D1', 'D2', 'D4', 'D5', 'D3')]) > 350
    # the expansion area ends where it is 3' wide, clear of the notch slab and 5' or more off the downspout
    fr = gs_.septic_frame(P)
    along = lambda q: sum((q[i] - fr['o'][i]) * fr['uS'][i] for i in (0, 1))
    e = sorted(f['exp'], key=along)[-2:]
    assert math.dist(*e) == pytest.approx(gs_.EXPANSION_MIN_W, abs=0.02) and along(e[0]) == pytest.approx(along(e[1]))
    slab = next(q for q in gen_cmu2.door_slabs(m) if q['name'] == 'NOTCH')
    assert max(q[1] for q in f['exp']) < min(y for _x, y in slab['pts']) / 12
    rw = [c / 12 for c in gen_cmu2.gutter(m)['pipe'][0]]
    assert min(math.dist(rw, q) for q in f['exp']) >= 5
    need, tank = gs_.septic_required(0.80, 0.0), 32
    assert f['area'] >= need + tank and f['area'] + f['exp_area'] >= gs_.UNOBSTRUCTED * need + tank
    assert not hasattr(gs_, 'SEPTIC_LS') and not hasattr(gs_, 'SEPTIC_TANK')
    c101 = _set_text('C-101')
    for t in ('OSTDS INSTALL ZONE', 'EXPANSION', 'ST1', 'ST2', 'ST3', 'ST4', 'ST5', 'ST6', 'PALM', 'latest survey', "as far E as it is 3' wide", 'but not ST3-ST5 or the arc ST5-ST6'):
        assert t in c101, t


def test_dec20_19_dwv_plan():
    """P-102: one 3" building drain from the master bath toilet out at the C-101 cleanout; V1
    stands on the shower's drain, one wet-vented toilet upstream; every branch on its own wye;
    trap arms and cleanout spacing within FBC-P limits."""
    import math
    import gen_furnish as gf
    import gen_sheets as gs
    import gen_site
    nos = [n for n, _ in gs.SHEETS]
    assert nos.index('P-102') == nos.index('P-101') + 1
    m = Model(design)
    f = gs.dwv_facts(m)
    r = f['routes']
    assert f['dfu'] == 14 and f['dfu'] <= 42
    # exits under the S wall where C-101's building sewer starts (2.0 ft E, CO 2.5 ft out)
    assert r['main'][-2][0] == r['main'][-1][0] == 24.0 and r['main'][-1][1] == -30.0
    assert r['co']['CO-1'] == (24.0, -30.0)
    def seg_d(p, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy)))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)
    for vid, pid in (('V1', 'P-MB-N'), ('V3', 'P-HALL-E')):
        part = gf.part_by_id(pid)
        dmin = min(seg_d(r['vents'][vid], a, b) for a, b in zip(part.pts, part.pts[1:]))
        assert dmin <= part.t / 2 - 1.19, (vid, dmin)           # 2-3/8" OD inside the wall
    assert set(r['vents']) == {'V1', 'V3'} and 'aav' not in r
    # V1 rises straight off the shower's drain: no flat dry vent below the floor (FBC-P 905.4)
    sh = r['br']['shower']
    assert r['vents']['V1'] in sh[1:-1] and sh[0] == r['trap']
    assert r['main'][0] == r['wc_mb'] and 'wc_mb' not in r['br']
    head = lambda p, q: math.degrees(math.atan2(q[1] - p[1], q[0] - p[0]))
    turn = lambda p, q, s: abs((head(q, s) - head(p, q) + 180) % 360 - 180)
    assert turn(*r['main'][:3]) == pytest.approx(22.5, abs=0.1)             # a 1/16 bend
    assert turn(*r['main'][1:4]) == pytest.approx(45, abs=0.1)              # a 1/8 bend
    for k in ('lav_mb', 'shower', 'wc_hb'):                                 # no bend over 1/8 in the branches
        p = r['br'][k]
        assert all(turn(*p[i:i + 3]) <= 45.1 for i in range(len(p) - 2)), k
    # each branch meets the main by itself, a fitting's length from the next one
    main = r['main']
    ends = [r['br'][k][-1] for k in ('lav_mb', 'shower', 'wc_hb', 'v3', 'kitchen')]
    assert all(min(seg_d(p, a, b) for a, b in zip(main, main[1:])) < 1e-6 for p in ends)
    assert min(math.dist(p, q) for i, p in enumerate(ends) for q in ends[:i]) >= 12
    # trap arm: shower 2" to V1, its vent, <= 8' (909.1), its fall under the pipe's size (909.2)
    arm = gs.pline_len(sh[:sh.index(r['vents']['V1']) + 1])
    assert arm <= 96 and arm / 12 * gs.DWV_SLOPE <= 2
    # the one dry vent of the wet vent: on a bath fixture, one wet-vented fixture upstream (912.2.1);
    # the washer and the kitchen sink join downstream of both baths
    # cleanouts <= 40 ft apart along the drain (FBC-P 708)
    def along(p):
        s = 0.0
        for a, b in zip(main, main[1:]):
            if seg_d(p, a, b) < 0.5:
                return s + math.dist(a, p)
            s += math.dist(a, b)
        raise AssertionError(p)
    at_ = [along(p) for p in ends]
    assert at_ == sorted(at_)
    cs = sorted(along(r['co'][k]) for k in r['co'])
    assert all(b - a <= 480 for a, b in zip(cs, cs[1:]))
    assert gs.pline_len(main) - cs[-1] <= 480
    # no cleanout in the shower's sloped floor
    assert r['co']['CO-3'][1] < 47.0


def test_dec25_one_vent_outlet_past_the_roofs_w_edge():
    """P-102 (owner, Dec 25): V1 leaves through wall W, runs under the overhang and turns up
    past the roof's edge; V3 joins it inside; no hole in the roof, no air admittance valves.
    The open end meets the rules for a roof (FBC-P 903.1.1) and for a side wall (903.1.4) both,
    and 903.5; the vents drain back; the sleeve lies between the tie beam's bars."""
    import gen_cmu2
    import gen_sheets as gs
    import gen_struct as st
    m = Model(design)
    f = gs.vent_facts(m)
    v1, v3 = f['routes']['V1'], f['routes']['V3']
    # the open end: 6" over the seams, 10 ft over grade, 10 ft off the lot lines, 3 ft over what
    # opens within 10 ft; straight up, outside the roof's edge, clear of its metal trim
    assert f['over'] >= 6 and f['grade'] >= 120 and gs.vent_lot(m, f['p']) >= 120
    for k, dist, up in f['near']:
        assert dist > 120 or up >= 36, (k, dist, up)
    assert {'W3-OW', 'W3-K', 'HW1', 'HW2', 'HW3', 'D1', 'ERV-IN'} <= {q[0] for q in f['near']}
    ex = -(design.INSUL_T + design.EIFS_T + design.ROOF_OVERHANG)
    assert v1[-1][:2] == v1[-2][:2] and 1.0 <= ex - (v1[-1][0] + 2.375 / 2) <= 3.0
    # the sleeve: 1-1/2" of concrete to the beam's bars, top and bottom, and none in the block
    o = next(q for q in m.openings if q.id == 'PLBG-VENT')
    s = sum(m.op_s[o.id]) / 2
    assert o.run == 'W' and m.pen_z(o) == o.z
    zs = []
    for _name, ((s0, z0), (s1, z1)) in st.tie_bars(m, 'W'):
        zs.append(z0 + (z1 - z0) * (s - s0) / (s1 - s0))
    assert min(zs) + 5 / 16 + 1.25 <= o.z - o.width / 2 and o.z + o.width / 2 <= max(zs) - 5 / 16 - 1.25
    assert m.cmu_top('W', s) + 3 <= o.z - o.width / 2
    # it runs along the laundry face of P-KIT-S, on the half bath's ledge, off the face
    face = design.KIT_Y - design.T6 / 2
    assert 0.25 <= face - (v1[-1][1] + 2.375 / 2) <= 1.5
    # every length rises from the foot to the open end, 1/8"/ft where it is level (905.2)
    for v in (v1, v3):
        for a, b in zip(v, v[1:]):
            assert b[2] >= a[2] + math.dist(a[:2], b[:2]) / 12 * 0.125 - 1e-6 or \
                math.dist(a[:2], b[:2]) < 5, (a, b)                       # the short offset in the wall top
    j = v3[-1]                                                    # up into V1, on V1's line
    assert any(gen_cmu2.seg_dist(j[:2], a[:2], b[:2]) < 0.01 and a[2] - 0.01 <= j[2] <= b[2] + 0.01
               for a, b in zip(v1[3:], v1[4:-1]))
    # 906.2: 40 ft at half the drain's size
    assert f['len']['V1'] <= 480 and f['len']['V3'] <= 480 and gs.VENT_OD == {'V1': 2.375, 'V3': 1.9}
    # flat only 6" over the flood rims and more (905.4)
    assert v1[1][2] >= 42 and v3[1][2] >= 42
    # no more than 4 ft between supports outdoors (308.5): the sleeve, the clamp on the roof's edge
    assert abs(v1[-2][0]) + v1[-1][2] - v1[-2][2] <= 48
    p102 = _set_text('P-102')
    assert 'AAV' not in p102 and 'VTR' not in p102 and 'air admittance valves' in p102
    assert 'VENT AT ROOF EDGE' in p102 and 'VENT OUTLET' in p102
    assert 'No roof vents' in _set_text('S-201') and 'plumbing vent' in _set_text('A-202')
    assert 'plumbing vent' in _set_text('S-301')


def test_dec20_27_under_slab_clear_of_footing():
    """P-101 / P-102 / A-501: the MB lav supply leg (H, R, C) and the shower
    trap and arm stay FTG_CLEAR off the slab edge's inside face; the
    supply leg stays off CO-3 and the trap; at the MB sink only the last leg,
    square to BD, comes nearer (EOR); A-501's
    outlet is P-102's trap."""
    import gen_sheets as gs
    m = Model(design)
    ring = gs.ftg_inner(m)

    def samples(pl, n=40):
        for a, b in zip(pl, pl[1:]):
            for i in range(n + 1):
                yield (a[0] + (b[0] - a[0]) * i / n, a[1] + (b[1] - a[1]) * i / n)

    def seg_d(p, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy)))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)

    L = gs.plumb_lines(m)
    for pl in L['slab']:                                 # 1/2" PEX: OD ~5/8"
        assert min(gs.ftg_clear(ring, p, 0.31) for p in samples(pl[:-1])) >= gs.FTG_CLEAR
        assert gs.ftg_clear(ring, pl[-1], 0.31) > 0                # the risers clear its edge
    r = gs.dwv_routes(m)
    assert r['trap'] == gs.shower_outlet()
    assert gs.ftg_clear(ring, r['trap'], gs.TRAP_R) >= gs.FTG_CLEAR
    assert min(gs.ftg_clear(ring, p, 1.19) for p in samples(r['br']['shower'])) >= gs.FTG_CLEAR
    # fixture drain drops: MB lav and kitchen sink 2" (OD 2-3/8")
    # (the MB one is over the slab edge, inside the pedestal: EOR to approve)
    assert gs.ftg_clear(ring, r['br']['lav_mb'][0], 1.19) < 0
    assert gs.ftg_clear(ring, r['br']['kitchen'][0], 1.19) >= gs.FTG_CLEAR
    assert r['br']['kitchen'][0] == r['sink'] and r['br']['lav_mb'][0] == r['lav_mb']
    for k in ('lav_mb', 'kitchen'):
        pl = r['br'][k][1:] if k == 'lav_mb' else r['br'][k]
        assert min(gs.ftg_clear(ring, p, 1.19) for p in samples(pl)) >= gs.FTG_CLEAR
    for pl in L['slab']:
        assert min(seg_d(r['co']['CO-3'], a, b) for a, b in zip(pl, pl[1:])) > 6.0
        assert min(seg_d(r['trap'], a, b) for a, b in zip(pl, pl[1:])) > gs.TRAP_R + 0.31 + 2.0


def test_dec20_29_strip_corners_meet():
    """X-7: strip e meets at its square corner on the
    centrelines; neither runs past the other."""
    import gen_sheets as gs
    m = Model(design)
    runs = gs.strip_runs(m)
    assert len(gs.STRIP_JOINS) == 1          # the bedroom's: none on C2 and C3 (CMU2-38)
    for (na, ea), (nb, eb) in gs.STRIP_JOINS:
        ra = next(r for r in runs if r[0] == na)
        rb = next(r for r in runs if r[0] == nb)
        assert gs.STRIP_SWITCH[na] == gs.STRIP_SWITCH[nb]
        pa = gs.strip_pts(m, ra[1], ra[2 + ea], gs.STRIP_OFF.get(na, 4.0), gs.STRIP_SIDE.get(na, 'R'))
        pb = gs.strip_pts(m, rb[1], rb[2 + eb], gs.STRIP_OFF.get(nb, 4.0), gs.STRIP_SIDE.get(nb, 'R'))
        assert math.dist(pa, pb) < 1e-6, (na, nb)
        (_a0, da), (_b0, db) = gs.strip_line(m, na, ra[1]), gs.strip_line(m, nb, rb[1])
        assert abs(da[0] * db[0] + da[1] * db[1]) < 1e-3              # square (to 0.06 deg)
        assert ra[3] > ra[2] and rb[3] > rb[2]


def test_dec20_31_triangular_shelf_j4_j5():
    """Router shelf triangular, front edge on the bed / bath wall's bedroom
    face line (parallel to E); J4 on the J box to J5 on P-KIT-S's living face
    between the half bath and bedroom doors, since Dec 25 in the cove's hidden
    space, with receptacle 27."""
    import gen_furnish as gf
    import gen_sheets as gs
    m = Model(design)
    rs = gs.router_shelf(m)
    p0, p1, p2, p3 = rs['pts']
    e = m.geo['E']['u']
    fx, fy = p2[0] - p1[0], p2[1] - p1[1]
    assert abs(fx * e[1] - fy * e[0]) < 1e-3 * math.hypot(fx, fy)   # front edge // E
    mb = gf.part_by_id('P-MB-N')
    a, b = mb.pts[2], mb.pts[3]
    L = math.dist(a, b)
    u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
    d_ = (p1[0] - a[0]) * -u[1] + (p1[1] - a[1]) * u[0]           # p1 on leg 2's face line
    assert abs(abs(d_) - mb.t / 2) < 1e-6
    assert rs['s'][0] == pytest.approx(0.0) and 30 < rs['s'][1] <= 34.0
    ds = gs.data_service(m)
    kit = gf.part_by_id('P-KIT-S')
    x0 = kit.pts[0][0]
    assert design.HB_DOOR[1] < gs.COVE_REC_S < gs.DATA_J5_S < math.dist(*kit.pts)
    assert ds['j5'][0][1] > kit.pts[0][1]                          # living (N) face
    assert gs.DATA_J5_Z == gs.RECEPT_Z[('P-KIT-S', gs.COVE_REC_S)] == 35.0
    rec = {(w[1], w[2]): c for w, c, _k in gs.MEP_RECEPT}
    assert rec[('P-KIT-S', gs.COVE_REC_S)] == rec[('P-KIT-S', gs.COVE_LOW_S)] == '27'
    it = gs.hbe_items(m)
    assert 'J plate, 8 jacks' in {b[0] for b in it['boxes']}
    assert any(r[0] == 'J4-J5 cable' for r in it['runs'])
    assert ds['tv'][0] == ds['j12'][0] and ds['tv'][-1] == ds['j5'][0]


def test_dec20_33_valve_dryer_rec28():
    """P-101 shower valve on the N wall, over the trench (CMU2-35); dryer receptacle on the
    laundry face of P-OFF-N; office 28 on P-OFF-N as far off the W wall as 28
    on the S wall."""
    import gen_sheets as gs
    m = Model(design)
    q = gs.plumb_points(m)[0]['shower']
    a, b = gs.gen_cmu2.leg_face(gs.gf.part_by_id('P-MB-N'), 1, 1)       # N wall face, bath side
    x0, _y0, x1, _y1 = gs.gf.trench_box(next(f for f in design.FIXTURES if f['kind'] == 'shower')['trench'])
    assert q[1] - a[1] == pytest.approx(0.5) and max(a[0], x0) < q[0] < min(b[0], x1)          # 1/2" in the wall
    br = [pl for k, pl in gs.plumb_lines(m)['br'] if math.dist(pl[-1], q) < 5.0]
    assert len(br) == 2                                                # H and C stubs
    dr = [w for w, c, k in gs.MEP_RECEPT if c == '9-11']
    assert dr == [('part', 'P-OFF-N', gs.DRYER_REC_S, 'L')]
    p, n = gs.where(m, dr[0])
    assert n == pytest.approx((0.0, 1.0))                              # laundry (N) face
    s_wall = next(w for w, c in gs.OFFICE_RECEPT if w[1] == 'S' and c == '28')
    p28, _ = gs.where(m, s_wall)
    o28, _ = gs.where(m, ('part', 'P-OFF-N', gs.OFF_REC28_S, 'R'))
    assert o28[0] == pytest.approx(p28[0])


def test_dec20_a601_hinge_side_matches_plan():
    """A-601 unit elevations (seen from outside) put each door's hinge on the
    side the plan hinges it: D1 on the E pour = the viewer's left."""
    import gen_cmu2
    import gen_sheets as gs
    m = Model(design)
    doors = [o for o in m.openings if o.kind == 'door']
    assert doors
    for o in doors:
        hinge, _ = gen_cmu2.door_swing(m, o, 0, 90)
        j0, j1 = m.op_s[o.id]
        c = m.pt(o.run, (j0 + j1) / 2, m.t)
        n = m.geo[o.run]['n']                      # inward: the outside view
        right = (n[1], -n[0])
        on_right = (hinge[0] - c[0]) * right[0] + (hinge[1] - c[1]) * right[1] > 0
        assert gs.elev_hinge_right(o) == on_right, o.id
    assert not gs.elev_hinge_right(next(o for o in doors if o.id == 'D1'))


def test_dec20_39_panel_legs_balanced():
    """Bedroom B is circuit 27 (was 25): the 120 V circuits split evenly
    between the bus legs (rows alternate legs, two spaces a row)."""
    import gen_sheets as gs
    leg = lambda n: 'A' if ((n + 1) // 2) % 2 == 1 else 'B'
    singles = [int(c) for row in gs.CIRCUITS if '-' not in row[0] and row[3] != 'later'       # 34: no breaker yet
               for c in row[0].split(',')]
    assert 27 in singles and {25, 32} <= set(singles)            # the hood and the hot water pump
    a = sum(leg(n) == 'A' for n in singles)
    assert a == len(singles) - a, singles
    used = [int(c) for row in gs.CIRCUITS for c in row[0].replace('-', ',').split(',')]
    assert max(used) < 40                                         # a 40-space panel


def test_dec20_39_phall_e_stud_bays():
    """P-HALL-E (A-403): boxes clear of the studs, V3 beside the washer box,
    the 5" SA inside bay 1, receptacle 12 off the P-OFF-N junction, bores
    within 60% of the 2x6, washer trap / standpipe within FBC-P 802.4.3."""
    import gen_sheets as gs
    m = Model(design)
    it = gs.phe_items(m)
    studs = gs.PHE_STUDS
    hits = lambda a, b: any(a < s1 and b > s0 for s0, s1 in studs)
    for name, face, s0, s1, z0, z1, dep in it['boxes']:
        assert not hits(s0, s1), name
        assert dep <= gs.PHE_STUD_D, name
    b0, b1, bz0, bz1, bd = gs.PHE_BOX
    v0, v1 = gs.PHE_V3_S - gs.PHE_V3_OD / 2, gs.PHE_V3_S + gs.PHE_V3_OD / 2
    assert v0 > b1 and not hits(v0, v1)                      # beside the box, in the bay
    sa = it['sa']
    assert studs[0][1] < sa - 2.5 and sa + 2.5 < studs[1][0]  # 5" duct in bay 1
    r12 = (gs.PHE_REC12_S - 1.0, gs.PHE_REC12_S + 1.0)
    assert r12[0] > gs.PHE_OFF1                               # laundry face, past P-OFF-N
    for name, kind, pts, od in it['runs']:
        if kind in 'KkdHC' and len({p[1] for p in pts}) == 1:  # horizontal: bored
            assert od <= gs.PHE_BORE_MAX, name
    assert 6.0 <= gs.PHE_TRAP_Z <= 18.0
    assert 18.0 <= bz0 - gs.PHE_TRAP_Z <= 42.0
    assert gs.PHE_L == pytest.approx(design.KIT_Y - design.T6 / 2 - design.NT_IN)
    rec = {w[1:3]: c for w, c, _k in gs.MEP_RECEPT}
    assert rec[('P-HALL-E', gs.PHE_REC12_S)] == '12'


def test_x4_shower_clearance_sheet():
    """X-4: A-101 with the room dimensions in one 25% group and the 5'-0"
    circle at full strength; A-101 itself has neither."""
    import fitz
    import gen_cmu2
    import titleblock as tb
    m = Model(design)
    v = gen_cmu2.Svg(m)
    gen_cmu2.draw_plan_body(v, m, 1, clean=True, dim_opacity=0.25,
                           circles=design.MB_TURNING_CIRCLE)
    a, b = v.out.index('<g opacity="0.25">'), v.out.index('</g>')
    grp, rest = ''.join(v.out[a:b]), ''.join(v.out[:a] + v.out[b + 1:])
    assert gen_cmu2.C_ROOMDIM in grp and gen_cmu2.C_ROOMDIM not in rest
    assert 'turning circle' in rest and 'turning circle' not in grp
    doc = fitz.open()
    tb.write_rooms_sheet(m, doc)
    tb.write_clearance_sheet(m, doc)
    a101, x4 = (p.get_text().replace('\xa0', ' ').replace('\xad', '-') for p in doc)
    assert 'A-101' in a101 and 'turning circle' not in a101
    assert 'X-4' in x4 and 'turning circle' in x4 and "28'-9 5/16" in x4
    assert 'clear of all walls' in x4
    word = lambda s, t: re.search(rf'\b{s}\b', t)              # ICE is not OFFICE
    for s in ('TBL', 'REF', 'ICE', 'SOFA', 'TWIN XL DAYBED', 'KING'):
        assert word(s, x4) and not word(s, a101), s
    assert 'SHOWER' in x4.split('\n') and 'SHOWER' not in a101.split('\n')        # the drawn label; A-101's notes say it too


def test_x4_has_all_the_furniture_of_x1(monkeypatch):
    """X-4 draws every one of design.FIXTURES, as X-1 does, with the room
    names and the door text clear of the furniture."""
    import fitz
    import gen_cmu2
    import gen_furnish as gf
    import titleblock as tb
    m = Model(design)
    real, drawn = gf.draw_fixture, []
    monkeypatch.setattr(gf, 'draw_fixture', lambda v, m_, fx: (drawn.append(fx), real(v, m_, fx)))
    tb.write_clearance_sheet(m, fitz.open())
    x4, drawn[:] = list(drawn), []
    gf.draw_furnished_body(gen_cmu2.Svg(m), m, plain=True)
    assert x4 == drawn and len(x4) == len(design.FIXTURES)
    feet = gf.footprints(m)
    spots = [(n, *p[:3], p[3]) for n, p in tb.X4_LABEL_AT.items()]
    spots += [('D1 entry 4\'-0" (18" poured pier W)', *p, 0.0, 9) for p in tb.X4_DOOR_TEXT_AT.values()]
    for name, x, y, h, px in spots:
        half, a = len(name) * 0.5 * px / gen_cmu2.S / 2, math.radians(h)
        for i in range(21):
            s = half * (i / 10 - 1)
            for n in (0.0, 0.7 * px / gen_cmu2.S):
                q = (x + s * math.cos(a) - n * math.sin(a), y + s * math.sin(a) + n * math.cos(a))
                assert not any(gen_cmu2.inside_ring(q, r) for r in feet), (name, q)


def test_x4_half_bath_circle():
    """X-4: a 3'-0" circle midway between the half bath toilet's front lip and
    the sink's bowl, clear of both; it crosses the kitchen wall's face only
    inside the D5 opening and touches no other wall."""
    import fitz
    import gen_cmu2
    import gen_sheets as gs
    m = Model(design)
    (_l, c, r), = gen_cmu2.temp_circles(m, design.HB_CLEAR_CIRCLE)
    x0 = design.HALL_X + design.T6 / 2 + design.HB_SINK['d']
    x1 = design.HB_E_X - design.T6 / 2 - design.TOILET_GAP - design.TOILET['d']
    assert r == 18 and c[0] == pytest.approx((x0 + x1) / 2)
    assert c[0] - r - x0 == pytest.approx(x1 - c[0] - r) == pytest.approx(2.875)
    yn = design.KIT_Y - design.T6 / 2
    d5 = next(o for o in gs.door_openings(m) if o['mark'] == 'D5')
    for s in d5['s']:                                # the opening's corners, both outside it
        assert math.dist(c, (design.W_IN + s, yn)) > r
    assert math.dist(c, (design.MB_X - design.T6 / 2, design.MB_Y + design.T6 / 2)) > r
    assert c[1] - r > design.NT_IN + design.INT_SKIM
    pg = _built()[len(gs.SHEETS) + 3]
    txt = ' '.join(pg.get_text().replace('\xa0', ' ').replace('\xad', '-').split())
    assert '3\'-0" circle' in txt and '5\'-0" turning circle' in txt
    assert '2-7/8" clear of each' in txt and '1-3/8" inside the D5 doorway' in txt


def test_x4_door_and_kitchen_circles():
    """X-4: 3'-0" circles on the living / kitchen side of the bedroom, half
    bath and laundry doors, centred on each and touching its line; one at the
    middle of the W1 table's S edge; one touching the front of the dishwasher
    counter, opposite the sink drain."""
    import gen_cmu2
    m = Model(design)
    P = {p.id: p for p in design.PARTITIONS}
    got = gen_cmu2.temp_circles(m, design.DOOR_CIRCLES)
    assert len(got) == 3 and all(r == 18 for *_x, r in got)
    for (_l, c, r), (pid, k) in zip(got, (('P-LV-BR', 0), ('P-KIT-S', 1), ('P-KIT-S', 0))):
        (ax, ay), (bx, by) = P[pid].pts
        L, d = math.dist((ax, ay), (bx, by)), sorted(P[pid].doors)[k]
        u = ((bx - ax) / L, (by - ay) / L)
        along = (c[0] - ax) * u[0] + (c[1] - ay) * u[1]
        off = (c[1] - ay) * u[0] - (c[0] - ax) * u[1]    # + = N, the living / kitchen side
        assert along == pytest.approx(sum(d) / 2) and off == pytest.approx(r)
    (_l, a, ra), (_l, b, rb) = gen_cmu2.temp_circles(m, design.KIT_CIRCLES)
    assert ra == rb == 18
    w1 = m.op_s['W1']
    assert a[0] == pytest.approx(m.pt('N', sum(w1) / 2, 0)[0], abs=0.01)
    assert a[1] + ra == pytest.approx(m.pt('N', 0, m.t_in)[1] - design.SST60['d'])
    assert b[0] - rb == pytest.approx(design.W_IN + design.INT_SKIM + design.KIT_CTR_D)
    # drain: 1-1/2" rim + half the 18" bowl from the sink's S end
    assert b[1] == pytest.approx(design.KIT_SINK_S - design.KSINK['w'] / 2 + 1.5 + 9)


def test_x1_bath_window_sightlines():
    """X-1: views from 1" inside each rough-opening edge of the master bath
    window (blue S, red N, 25%), at the glass; each wedge's sides graze the
    bath door opening's jambs, or the window opening's own where that cuts
    first (red, N side); its far end is on the bedroom's walls."""
    import gen_cmu2
    import gen_furnish as gf
    m = Model(design)
    j0, j1 = m.ro_s['W3-MB']
    p = gf.part_by_id('P-MB-N')
    (d0, d1), = p.doors
    jambs = []
    for s in (d0, d1):
        c, u = gf.part_at(p, s)
        jambs.append([gf.add(c, gf.side_normal(u, k), p.t / 2) for k in 'LR'])
    walls = gen_cmu2.room_obstacles(m)
    for (edge, inset, _col), s in zip(gf.SIGHTLINES, (j0 + 1, j1 - 1)):
        assert inset == 1
        w = gf.sight_wedge(m, edge, inset)
        o = m.pt('BD', s, m.t / 2)                 # at the glass
        assert math.dist(w[0], o) < 1e-9
        # last point = N side (jamb d0), first = S side (jamb d1)
        window = [m.pt('BD', j, m.t_in) for j in (j0, j1)]
        cut = []
        for far, corners in ((w[-1], jambs[0]), (w[1], jambs[1])):
            by = [min(gen_cmu2.seg_dist(c, o, far) for c in cs) < 0.01
                  for cs in (corners, window)]
            assert any(by)
            cut.append('door' if by[0] else 'window')
        assert cut == (['window', 'door'] if edge == 'N' else ['door', 'door'])
        for q in w[1:]:
            assert min(gen_cmu2.seg_dist(q, a, b) for a, b in walls) < 1e-6
    v = gen_cmu2.Svg(m)
    gf.draw_sightlines(v, m)
    assert len(v.out) == 2 and all('opacity="0.25"' in x for x in v.out)
    assert '#1f5fd0' in v.out[0] and '#d02020' in v.out[1]


def test_mb_lav_clears_turning_circle():
    """The master bath pedestal sink (22 x 15) clears the 5'-0" circle on
    X-4 and stays off the window's rough opening; its pipes rise inside the
    pedestal."""
    import gen_cmu2
    import gen_furnish as gf
    m = Model(design)
    (_label, c, r), = gen_cmu2.temp_circles(m, design.MB_TURNING_CIRCLE)
    fx = next(f for f in design.FIXTURES if f['kind'] == 'lav' and f['at'][1] == 'BD')
    o, n = gf.frame(m, fx)
    w = fx['w'] / 2
    assert (fx['w'], fx['d'], fx['style']) == (22, 15, 'pedestal')
    q = gf.Local(o, n).pts(gf.pedestal_rim(fx))
    xs, ys = zip(*gf.pedestal_rim(fx))
    assert (min(xs), max(xs), min(ys)) == (-11, 11, 0)
    assert max(ys) == pytest.approx(15, abs=0.05)
    import gen_sheets as gs                       # pipes: under the bowl, off the pedestal
    px, pw, _p0, p1 = fx['ped']
    L = gs.plumb_lines(m)
    bd = m.geo['BD']
    at = lambda p: (sum((p[i] - bd['p0'][i]) * bd['u'][i] for i in (0, 1)) - design.MB_PED_S,
                    sum((p[i] - bd['p0'][i]) * bd['n'][i] for i in (0, 1)) - m.t_in)
    for pl in L['slab']:                          # in the 4-1/2" channel, inside the front
        s_, y_ = at(pl[-1])
        assert abs(s_) + 0.31 < 2.25 and _p0 < y_ < p1 - 0.31 - 0.5
        assert at(pl[-2])[0] == pytest.approx(s_)                       # square to BD
    s_, y_ = at(gs.dwv_routes(m)['lav_mb'])
    assert abs(s_) < 1e-6 and 1.19 + 0.5 < y_ < _p0
    gap = min(gen_cmu2.seg_dist(c, a, b) for a, b in zip(q, q[1:] + q[:1])) - r
    assert gap > 0.375
    # the pedestal, not the sink overall, is centred 24" N of the window RO (Dec 28)
    assert design.MB_PED_S == pytest.approx(m.ro_s['W3-MB'][1] + 24)
    assert gs.mb_sink_s(fx['ped'][0]) == pytest.approx(design.MB_PED_S)
    assert design.MB_LAV_S - w > m.ro_s['W3-MB'][1] + 4


def test_mb_sink_links_in_set():
    """Every set plan that draws the fixtures carries a PDF link over the
    master bath sink (22 x 15 at the sheet's scale, turned with BD); X-1's
    fixture note links too; no A700 text is left in the set."""
    import fitz
    import gen_furnish as gf
    import gen_sheets as gs
    doc = _built()
    url = design.MB_SINK['url']
    x1 = len(gs.SHEETS)                                   # X-1 follows the numbered set
    got = {}
    for i, pg in enumerate(doc):
        assert 'A700' not in pg.get_text()
        for ln in pg.get_links() if i != [k for k, _ in gs.SHEETS].index('A-603') else ():     # there: over its name
            if ln.get('uri') == url:
                got.setdefault(i, []).append(ln['from'])
    assert len(got) >= 9                                  # P, M, E plans, A-501, X-1, X-4
    q = gf.Local(*gf.frame(Model(design), next(f for f in design.FIXTURES if f.get('url') == url))
                 ).pts([(-11, 0), (11, 0), (11, 15), (-11, 15)])
    w = max(p[0] for p in q) - min(p[0] for p in q)
    big = [max(rs, key=lambda r: r.height) for rs in got.values()]
    assert all(any(b.width == pytest.approx(w * 72 / k, abs=0.3) for k in (24, 48)) for b in big)
    assert max(len(rs) for rs in got.values()) >= 2       # X-1: the sink and the note


def test_hb_sink_model_and_links():
    """Half bath sink: SM-WS325 from its spec sheet, bowl N of centre with the
    drain in the plumbing bay; its N end 4" off the kitchen wall; inside the wall, clear of the door
    opening and >= 21" from the toilet; bolts on blocking or a stud, the
    blocking out of the plumbing bay; PDF links wherever the toilets are drawn
    in plan, on A-403's stud bays and in X-1's note."""
    import fitz
    import gen_furnish as gf
    import gen_sheets as gs
    m, K = Model(design), design.HB_SINK
    assert (K['w'], K['d'], K['h']) == (29.9375, 17.75, 5.125)
    x, y, dia = K['bowl']
    assert (x - dia / 2, y - dia / 2) == pytest.approx((9.8125, 1.75))
    fx = next(f for f in design.FIXTURES if f.get('url') == K['url'])
    o, n = gf.frame(m, fx)
    p = gf.Local(o, n).pts([(K['drain'][0] - K['w'] / 2, K['drain'][1])])[0]
    assert p[1] == pytest.approx(design.NT_IN + 34.125) and n[0] == pytest.approx(1)
    rim = gf.Local(o, n).pts(gf.offset_rim(fx))
    assert max(q[0] for q in rim) - o[0] == pytest.approx(17.75)
    assert min(q[1] for q in rim) > design.NT_IN + design.INT_SKIM
    assert design.KIT_Y - design.T6 / 2 - max(q[1] for q in rim) == pytest.approx(4)   # owner
    d5 = next(q for q in gs.door_openings(m) if q['mark'] == 'D5')
    assert max(q[0] for q in rim) < design.W_IN + d5['s'][0] - 2
    wc = next(f for f in design.FIXTURES if f['kind'] == 'toilet')
    wo, wn = gf.frame(m, wc)
    assert wo[0] + wn[0] * wc['d'] - max(q[0] for q in rim) >= 21
    ok = [*gs.PHE_SINK_BLK, *gs.PHE_STUDS]
    for bx, bz in K['bolts']:
        s = gs.PHE_SINK_S + bx
        assert any(a <= s <= b for a, b in ok)
        assert gs.PHE_SINK_BLK_Z[0] + 1.5 < bz < gs.PHE_SINK_BLK_Z[1] - 1.5
    bay = gs.PHE_STUDS[3][1], gs.PHE_STUDS[4][0]
    assert all(b <= bay[0] or a >= bay[1] for a, b in gs.PHE_SINK_BLK)
    doc = _built()
    nos = [no for no, _ in gs.SHEETS]
    cnt = {i: sum(q.get('uri') == K['url'] for q in pg.get_links()) for i, pg in enumerate(doc)}
    for no in ('P-101', 'P-102', 'M-101', 'E-101', 'E-102', 'E-103'):
        assert cnt[nos.index(no)] == 1, no
    assert cnt[nos.index('M-102')] == 1 and cnt[nos.index('A-403')] == 1 and cnt[len(nos)] in (2, 3) and cnt[len(nos) + 3] == 1


def test_toilets_model_and_links():
    """Both toilets are the N2428E-17 (18 x 29.5 x 32.8, rim 17 + 1/2 seat),
    1" off the wall with the drain 12" from the finish face; a PDF link over
    each on every sheet that draws them, A-401's three elevations and X-1's
    note included, none overlapping the sink's."""
    import fitz
    import gen_furnish as gf
    import gen_sheets as gs
    m, T = Model(design), design.TOILET
    assert [T[k] for k in ('w', 'd', 'h', 'rim_z', 'seat', 'rough_in')] == [18, 29.5, 32.8, 17, 0.5, 12]
    wcs = [f for f in design.FIXTURES if f['kind'] == 'toilet']
    assert len(wcs) == 2 and all(f['url'] == T['url'] for f in wcs)
    r = gs.dwv_routes(m)
    for f, k in zip(wcs, ('wc_hb', 'wc_mb')):
        o, n = gf.frame(m, f)
        q = r[k]
        assert (q[0] - o[0]) * n[0] + (q[1] - o[1]) * n[1] + design.TOILET_GAP == pytest.approx(12)
    for view, wide in (('front', 18), ('side', None)):
        p = [q for pl in gf.toilet_profile(T, view)[:4] for q in pl]
        assert max(z for _x, z in p) == T['h'] and min(z for _x, z in p) == 0
        assert max(x for x, _z in p) - min(x for x, _z in p) == pytest.approx(wide or 29.5)
    assert gs.REAR_BAR_Z - 0.75 - T['h'] >= 1.5 and gs.REAR_BAR_Z + 0.75 <= 36
    doc = _built()
    n_wc, n_sink = {}, {}
    for i, pg in enumerate(doc):
        ln = pg.get_links()
        a = [q['from'] for q in ln if q.get('uri') == T['url']]
        b = [q['from'] for q in ln if q.get('uri') == design.MB_SINK['url']]
        assert not any(x.intersects(y) for x in a for y in b), i
        if a:
            n_wc[i] = a
        if b:
            n_sink[i] = b
    a401, = set(n_wc) - set(n_sink)                       # elevations: no sink on it
    assert '401' in doc[a401].get_text()
    assert len(n_wc[a401]) == 3
    assert sorted(round(x.height, 1) for x in n_wc[a401]) == [pytest.approx(32.8 * 3, abs=0.2)] * 3
    assert set(n_sink) <= set(n_wc)
    assert len(n_wc[len(gs.SHEETS)]) >= 3                 # X-1: both and the note


def test_door_plan():
    """A-104 dimensions every door: exterior and partition openings all listed
    once; each chain that runs wall to wall adds up to the room; the half bath
    RO ends at the toilet front; every figure is on the sheet."""
    import fitz
    import gen_sheets as gs
    m = Model(design)
    ops = {o['mark']: o for o in gs.door_openings(m)}
    ext = [o.id for o in m.openings if o.kind == 'door']
    assert set(ext) <= set(ops) and len(ops) == len(ext) + len(design.DOOR_SWINGS)
    w = lambda k: ops[k]['s'][1] - ops[k]['s'][0]
    assert w('D5') == pytest.approx(38.5) and w('D9') == pytest.approx(37)
    assert w('D7') == pytest.approx(62.5) == w('D8') and w('D1') == pytest.approx(48)
    span = lambda k: ops[k]['refs'][1] - ops[k]['refs'][0]
    assert span('D5') == pytest.approx(design.HB_W)
    assert [span('D3'), span('D4')] == pytest.approx([120.375] * 2)              # office, laundry
    ctr = lambda k: (sum(ops[k]['s']) - sum(ops[k]['refs'])) / 2
    assert (ctr('D4'), ctr('D3')) == (pytest.approx(2), pytest.approx(-2))  # owner, Dec 24
    assert ops['D8']['s'][1] < ops['D7']['s'][0]                           # E pair first
    assert ops['D7']['refs'][1] - ops['D8']['refs'][0] == pytest.approx(156.24, abs=0.05)
    assert ops['D5']['refs'][1] - ops['D5']['s'][1] == pytest.approx(
        design.TOILET_GAP + design.TOILET['d'])
    assert ops['D9']['refs'][1] - ops['D9']['s'][1] == pytest.approx(45.225, abs=0.01)
    doc = _built()
    nos = [no for no, _ in gs.SHEETS]
    pg, a401 = doc[nos.index('A-104')], doc[nos.index('A-401')]
    assert 'ends 3\'-9 1/4" from S2' in ' '.join(a401.get_text().replace('\xa0', ' ')
                                               .replace('\xad', '-').split())
    txt = ' '.join(pg.get_text().replace('\xa0', ' ').replace('\xad', '-').split())
    pier = ops['D7']['s'][0] - ops['D8']['s'][1]                # closet wall between the pairs
    corner = design.KIT_E - design.W_IN - ops['D5']['s'][1]     # half bath RO to the 150 deg corner
    assert pier == pytest.approx(9.5) and corner == pytest.approx(36.558, abs=0.01)
    assert txt.count(gs.fin(pier)) >= 3 and gs.fin(corner) in txt
    for o in ops.values():
        assert txt.count(gs.fin(o['s'][1] - o['s'][0])) >= 2               # plan and table
        for s, q in zip(o['s'], o['refs']):
            if q is not None:
                assert txt.count(gs.fin(abs(s - q))) >= 2, (o['mark'], s, q)


def test_supply_turns_down_n_of_barn_door():
    """P-101: H, R and C run in P-MB-N leg 2 to the stud bay N of the barn
    door and turn down there, under the slab to the MB sink only."""
    import gen_sheets as gs
    m = Model(design)
    L = gs.plumb_lines(m)
    c, u = design.MB_CORNER, design._L2U
    for pl in L['slab']:
        p = pl[0]
        assert abs((p[0] - c[0]) * u[1] - (p[1] - c[1]) * u[0]) + 0.31 < 2.75      # in the 2x6
        t = (p[0] - c[0]) * u[0] + (p[1] - c[1]) * u[1]
        assert 3.0 + 1.0 < design.MB_DOOR[0] - t < 3.0 + 14.5        # one bay past king + jack


def test_kitchen_w_wall():
    """LG LRDCS2603S: the maker's sizes, 2" behind, 6-1/2" to the kitchen S wall
    (door open 94 deg with LG's 1/2" at the handle), 1" to the counter, hinged on the left (S);
    DW under a 30 x 28 counter, sink, range, 1" between; the 24 x 24 work
    table centred between the range and the WH wall; a link to each on every sheet that draws them."""
    import fitz
    import gen_furnish as gf
    m, F = Model(design), design.FRIDGE
    assert (F['w'], F['gap'], F['case_d'], F['d'], F['handle'], F['h']) == (32.75, 2, 29, 35, 1.875, 69.875)
    fx = {f['kind']: f for f in design.FIXTURES if f['kind'] in ('ref', 'dw', 'counter', 'range', 'worktable', 'sink1')
          and f.get('name') != design.SST60['name']}
    L = gf.Local(*gf.frame(m, fx['ref']))
    (xs, ys), (_xn, yn) = L(-F['w'] / 2, 0), L(F['w'] / 2, 0)
    assert xs == pytest.approx(design.W_IN + design.INT_SKIM) and F['hinge'] == 'left' and ys < yn
    assert ys - (design.KIT_Y + design.T6 / 2) == pytest.approx(6.5)
    # LG at 90 deg: 4-1/4" clear with the handle, 1/2" of it spare; the handle is at most
    # the door's length (62-3/4" open less the case front) from the hinge
    a, r = math.radians(F['swing'] - 90), F['gap'] + F['case_d']
    assert F['swing'] >= 91 and 3.75 * math.cos(a) + (F['open_d'] - r) * math.sin(a) <= F['hinge_gap'] - 0.5
    c, t = fx['counter'], fx['worktable']
    span = lambda f: (f['at'][2] - f['w'] / 2, f['at'][2] + f['w'] / 2)
    assert (c['w'], c['d']) == (30, 28) and span(c)[0] - yn == pytest.approx(1)
    assert span(c)[0] <= span(fx['dw'])[0] and span(fx['dw'])[1] <= span(c)[1]
    assert span(fx['sink1'])[0] - span(c)[1] == pytest.approx(1)
    assert span(fx['range'])[0] - span(fx['sink1'])[1] == pytest.approx(1)
    wh = gf.part_by_id('P-WH')
    gap = span(t)[0] - span(fx['range'])[1]
    assert (t['w'], t['d']) == (24, 24) and gap == pytest.approx(1.5)
    assert wh.pts[0][1] - wh.t / 2 - span(t)[1] == pytest.approx(gap)
    # the 60 x 24 table: back on N's finish face centred under W1
    t2 = next(f for f in design.FIXTURES if f.get('name') == design.SST60['name'])
    A, B = gf.Local(*gf.frame(m, t2)), gf.Local(*gf.frame(m, t))
    xs2 = sorted(A(x, 0)[0] for x in (-t2['w'] / 2, t2['w'] / 2))
    assert (t2['w'], t2['d']) == (60, 24) and xs2[0] - B(0, t['d'])[0] == pytest.approx(34.375)
    assert A(0, 0)[1] == pytest.approx(design.N_IN - design.INT_SKIM)
    w1 = sorted(m.pt('N', s)[0] for s in m.op_s['W1'])
    assert sum(xs2) == pytest.approx(sum(w1)) and w1[0] <= xs2[0] and xs2[1] <= w1[1]
    # the wire shelving: back on the kitchen's S wall, centred between D4's and D5's rough
    # openings, its top under cove C2's bottom
    t3 = next(f for f in design.FIXTURES if f['kind'] == 'shelving')
    import gen_sheets as gs
    ro = {o['mark']: o['s'] for o in gs.door_openings(m) if o['mark'] in ('D4', 'D5')}
    gaps = t3['at'][2] - t3['w'] / 2 - ro['D4'][1], ro['D5'][0] - t3['at'][2] - t3['w'] / 2
    assert (t3['w'], t3['d'], t3['h'], t3['n']) == (60, 18, 96, 5) and gaps == pytest.approx((3.21875, 3.21875))
    assert gf.frame(m, t3)[0][1] == pytest.approx(design.KIT_Y + design.T6 / 2)
    assert design.LEVEL_COVE[1] - t3['h'] > 4
    # the round table: N-S midway between the W1 table's S face and the shelving's N face
    yn = gf.Local(*gf.frame(m, t2))(0, t2['d'])[1]
    ys = gf.Local(*gf.frame(m, t3))(0, t3['d'])[1]
    rt = next(f for f in design.FIXTURES if f['kind'] == 'table')['at']
    assert yn - rt[2] == pytest.approx(rt[2] - ys) and rt[1] == pytest.approx(114.589, abs=0.001)
    assert not [f for f in design.FIXTURES if f['kind'] == 'cab']          # it replaced the cabinet
    doc = _built()
    n = {}
    for pg in doc:
        for q in pg.get_links():
            n.setdefault(q.get('uri'), set()).add(pg.number)
    # wherever the dishwasher's neighbour is drawn, the half bath sink is too
    # (the plan of M-103 and X-6 is cropped N of the half bath)
    m103 = {*map([k for k, _ in gs.SHEETS].index, ('M-103', 'A-404')), len(gs.SHEETS) + 5}
    a403 = {[k for k, _ in gs.SHEETS].index('A-403')}                       # the stud bays: the sink alone
    for K in (F, design.RANGE, design.KSINK, design.SST, design.SST60, design.SHELF):
        assert len(n[K['url']]) >= 5 and n[K['url']] - m103 == n[design.HB_SINK['url']] - a403


def test_hpwh_option_1_alcove():
    """Square block alcove, 8" wider to the E; everything else on N, W and B
    keeps its plan position; no cut block or stacked joint in its walls."""
    m = Model(design)
    assert [m.geo[k]['p0'] for k in ('WN', 'WR', 'N')] == [
        pytest.approx(p, abs=1e-9) for p in ((0, 368), (56, 368), (56, 328))]
    x = {o.id: m.pt(o.run, m.op_s[o.id][0])[0] for o in m.openings if o.run == 'N'}
    assert x == pytest.approx({'W1': 64, 'D1': 144, 'HW1': 64, 'HW2': 112, 'HW3': 160})
    assert m.geo['B']['p0'] == pytest.approx((200, 368)) and m.closure_error() < 1e-9
    for lid in ('W', 'WN', 'WR', 'N'):
        last = set()
        for z in range(0, 144, 8):
            ps = m.course_pieces(lid, z)
            assert not any(u.kind == 'cut' for p in ps for u in p.units), (lid, z)
            js = {round(a.s1, 2) for p in ps for a in p.units[:-1]}
            assert not js & last, (lid, z)
            last = js
    assert m.outline_area(-(design.INSUL_T + design.EIFS_T)) / 144 < 950      # RA-26-01


def test_wh_access_panel():
    """P-WH's removable panel opens >= 30" clear to the floor; the 30" x 30"
    space from the heater's front fits through it, clear of the range; the
    heater's disconnect is on the block, not on the panel; the plan skips the
    studs there."""
    import math
    import gen_cmu2
    import gen_sheets as gs
    m = Model(design)
    f = gs.wh_panel_facts()
    p = next(q for q in design.PARTITIONS if q.id == 'P-WH')
    a, b = f['open']
    assert b - a == pytest.approx(37.75) and p.panel_h == 84
    assert p.pts[0][0] == design.W_IN and p.pts[-1][0] == pytest.approx(
        m.geo['WR']['p0'][0] - design.WALL_T)
    x0, y0, x1, y1 = f['space']
    assert (x1 - x0, y1 - y0) == (30, 30)
    assert a <= x0 and x1 <= b and f['range_n'] < y0 and y1 == f['front'] > f['y'][1]
    assert f['heater']['w'] < b - a > design.WH_LATER['w'] and f['later'] - 30 > f['range_n']
    subs = gen_cmu2.partition_subs(p)
    assert len(subs) == 2 and all(math.dist(*q) == pytest.approx(design.WH_JAMB) for q in subs)
    # 2x6 furring flat on the bare block, the panel's face flush with the N wall's finish
    ys = sorted({round(q[1], 6) for s_ in subs for q in gen_cmu2.band_poly(s_, p.t / 2 - design.PLY_T)})
    assert ys[1] - ys[0] == 5.5 and ys[0] - design.PLY_T == design.N_IN - design.INT_SKIM
    assert min(q[1] for q in gen_cmu2.panel_poly(p)) == pytest.approx(design.N_IN - design.INT_SKIM)
    ring = gen_cmu2.finish_outline(m)                       # the bare block, there as elsewhere
    for q in ((design.W_IN, 360.375), (design.WH_E_IN, 360.375)):
        assert min(math.dist(q, r) for r in ring) < 1e-6, q
    import blend_model as bm
    sc = bm.build()
    assert not sc.named('P-WH plywood L') and not sc.named('Interior limewash WN') and not sc.named('Interior limewash WR')
    assert max(v[1] for v in sc.named('Interior limewash W')[0]['verts']) == pytest.approx(f['y'][0])
    assert [w for w, c, _k in gs.MEP_RECEPT if c == '5-7'] == [('run', 'WR', design.WH_N - 332)]


def test_hpwh_ducts():
    """LATER, not installed now (CMU2-4): GE GeoSpring 50 in the alcove with GE's 7" at the sides and behind; the
    intake just over the high windows as far as NB, the exhaust level in the W
    wall cove, in front of the water lines, to a grille in the
    cove's front; both within GE's duct limit; heater and kit linked in the set; the
    Blender model draws the same ducts."""
    import fitz
    import blend_model as bm
    import gen_hpwh as gh
    import gen_sheets as gs
    m = Model(design)
    wh = design.WH_LATER
    assert (wh['w'], wh['h']) == (24, 68.25) and 'PH50S10BPY' in wh['name']
    f = gs.wh_panel_facts()
    assert f['later'] - f['range_n'] == pytest.approx(35.125) and gh.checks(m)['rear'] == pytest.approx(0.875)
    c = gh.checks(m)
    r_face = design.W_IN + design.INT_SKIM
    assert all(v >= 0 for v in c.values()), c
    # P-HB-E: 1" or more of stud between the 3", 2-3/4" and 1" holes
    zh, zr, zc = gs.HBE_PIPE_Z
    assert zh - zr - 2.875 >= 1 and zr - zc - 1.875 >= 1 and zc - 0.5 > gs.HBE_COND_Z + 0.6
    # the water lines are inside the cove, on the wall behind the duct; hot and recirc R-6
    # (k 0.27, outer surface)
    r = gh.routes(m)
    for k, (x, z, q) in gh.water(m).items():
        assert x - q >= r_face and x + q <= r['xw'] - r['ins']
        assert gh.routes(m)['cove_bot'](200) + 0.5 < z(200) - q
        od, t_ = design.WATER[k]
        assert k == 'C' or q * math.log(q / (od / 2)) / 0.27 >= 6
    assert max(design.WATER_OD.values()) + 0.125 <= 0.6 * 5.5            # bored studs, R602.6
    rows, tot = gh.budget(m)
    assert tot == pytest.approx(sum(v for _, v in rows)) and tot <= 0.8 * design.WH_DUCT['max_ft']
    assert r['intake'][-1][0] == pytest.approx(m.geo['NB']['p0'][0]) == 200
    head = max(o.head for o in m.openings if o.run == 'N' and o.high)
    assert r['zi'] - r['ri'] >= head + 1 - 1e-9
    g0, g1 = r['out_y']
    assert r['zx'](r['yr']) == r['zx'](g0) == design.LEVEL_COVE[1] - 5.5             # level, as the cove (CMU2-36)
    # each part of the exhaust has at least the area of 10" round; 1/2" or more to the intake riser
    a10 = math.pi * 25
    assert min(r['w'] * r['h'], r['wa'] * r['ha'], r['rw'] * r['rd']) >= a10 and c['intake_exhaust'] >= 0
    # the air passes N of the living room head and S of the intake (11 deg spread each side),
    # and no alarm is within 36" of the grille (E-103)
    y, aim = (g0 + g1) / 2, design.WH_DUCT['aim'][0]
    at = lambda x, a, y_: y_ + (x - r['front']) * math.tan(math.radians(a))
    ms = next(f['at'] for f in design.FIXTURES if f['kind'] == 'ms' and f['at'][3] == 'L')
    for ds in (-23, 23):
        q = gs.at_part('P-LV-BR', ms[2] + ds, 'L', 9.0)[0]
        assert at(q[0], aim - 11, g0) > q[1] + 6, ds
    assert at(200, aim + 11, g1) < r['yi'] - r['ri'] - 12
    for spec, _t in gs.MEP_ALARMS:
        assert math.dist(gs.where(m, spec)[0], (r['front'], y)) > 36 + 15 + gs.ALARM_DIA / 2
    # strip a on the cove's front edge, short of the intake
    a, b = next(q[2:4] for q in gs.strip_runs(m) if q[0] == 'KITCHEN W')
    assert gs.STRIP_OFF['KITCHEN W'] == design.WH_COVE_W - 1.5 and b < r['yi'] - r['ri']
    doc = _built()
    nos = [n for n, _ in gs.SHEETS]
    uris = lambda i: [q.get('uri') for q in doc[i].get_links()]
    p = nos.index('M-103')
    for u in (wh['url'], design.WH_DUCT['url']):
        assert u in uris(len(nos) + 5) and u not in uris(p)                  # X-6 only
    sc = bm.build()
    span = lambda n, i: (min(v[i] for v in sc.named(n)[0]['verts']), max(v[i] for v in sc.named(n)[0]['verts']))
    assert span('WH exhaust grille', 1) == pytest.approx((g0 - 1, g1 + 1)) and not sc.named('WH exhaust drop')
    assert max(span(f'Water {k} in the cove', 0)[1] for k in 'HRC') <= span('WH exhaust duct', 0)[0]
    assert span('WH exhaust duct', 0)[1] <= r['front'] - 0.5 and span('WH exhaust grille', 0)[1] == pytest.approx(r['front'] + 0.5)
    assert max(v[0] for v in sc.named('WH intake duct 3')[0]['verts']) == pytest.approx(200)


def test_shower_on_the_north_wall():
    """CMU2-35 (owner, 2026-12-29), P-103: the head on an arm from the ceiling between rafters 14 and 15, valve and hand shower
    on the N wall, the hose bibb fed over the notch's E wall, its shutoff behind a panel in the half bath's S wall, 12" or more
    over the later grab bar.  Every clearance of the crowded N wall and of both rafter bays is over 1/4"; the tube, its sleeve
    and the step in the tie beam are gone."""
    import gen_sheets as gs
    import gen_shower as g
    import gen_struct as st
    d, m = design, Model(design)
    c, f = g.check(m), g.layout(m)
    assert min(c.values()) > 0.25, {k: round(v, 2) for k, v in c.items() if v <= 0.25}
    assert f['head'] == (234.7, 83.25) and f['raf'][14][1] < f['head'][0] < f['raf'][15][0] and 88 < f['under'] < 92
    # the bibb: straight down to where it was; one high point, so that the line drains both ways; under 1 cup
    x, y, z = f['B'][-1]
    assert (y, z) == pytest.approx((gs.plumb_points(m)[0]['xshower'][1], gs.rinse_z(m))) and f['B'][-2][:2] == (x, y)
    ups = [p[2] for p in f['B'][5:]]
    assert ups[1] == max(ups) and ups[1:] == sorted(ups[1:], reverse=True) and f['cups'] < 1
    # the panel: 8 x 8, in the half bath face, W of the toilet's tank, over the bar; the valve is in its middle
    x0, x1, z0, z1 = d.BIBB_LINE['panel']
    assert (x1 - x0, z1 - z0) == (8, 8) and z0 - 35.25 >= 12 and (z0 + z1) / 2 == d.BIBB_LINE['z']
    assert (x0 + x1) / 2 == pytest.approx((d.BIBB_LINE['up'] + d.BIBB_LINE['down']) / 2)
    assert x1 < d.HB_E_X - d.T6 / 2 - d.TOILET_GAP - d.TOILET['tank_d']
    # gone: the sleeve and the beam's step
    assert not any(o.id == 'SHWR-PIPE' for o in d.OPENINGS) and not hasattr(d, 'BEAM_DROPS') and not hasattr(d, 'SHOWER_PIPE')
    assert m.cmu_top('NE', m.geo['NE']['L'] - 1) == 96 and not any(h['what'] == 'shower pipe' for h in st.wall_holes(m))
    L = gs.plumb_lines(m)
    ext = [k for k, pl in L['br'] if pl[-1] == L['pts']['xshower']]
    assert ext == ['C']                                                  # cold only
    assert len(L['mix']) == 2 and L['mix'][0][-1] == f['head']
    p103, a401, s001, a104 = (_set_text(n) for n in ('P-103', 'A-401', 'S-001', 'A-104'))
    for w in ('8 x 8 PANEL', "middle 4'-4\" AFF", 'rafter bay 12-13', 'rafter bay 14-15', '1-5/16" lane', 'It carries the head, not a person',
              'HALF BATH S WALL', 'under 1 cup'):
        assert w in p103, w
    assert not any(w in p103 for w in ('tube', 'catch box', 'PROPOSED')) and 'Shower valve on the N wall' in a401
    assert '15. A 3" sleeve, KO11' in s001 and 'The closure over wall NE gets a 1-1/2" hole (P-103)' in s001
    assert 'overhead pipe' not in a401 and 'shutoff' not in a104
    assert 'Half bath, S wall beside the toilet' in _set_text('G-002')


def test_shower_light_is_wk_only():
    """CMU2-14 (owner, Dec 26): no LED strip in the shower; the sealed, wet-listed wall light Wk is its only light."""
    import gen_sheets as gs
    m = Model(design)
    assert not hasattr(design, 'SHOWER_LED') and not hasattr(gs, 'shower_strip')
    (wall, part, s, side), = [w for w, t in gs.WALL_LIGHTS if t == 'Wk']
    x, y = gs.where(m, (wall, part, s, side), 1)[0]
    x0, y0, x1, y1 = gs.gf.trench_box(next(f for f in design.FIXTURES if f['kind'] == 'shower')['trench'])
    assert part == 'P-MB-N' and x0 < x < x1                    # over the trench, on the shower's N wall
    e102, p103 = _set_text('E-102'), _set_text('P-103')
    assert "Wk, high on the shower's N wall, is the shower's only light ($k)" in e102 and 'listed for WET locations' in e102
    assert not any(s in e102 for s in ('k: ', 'SHOWER STRIP', 'shower pipe'))
    assert 'LED' not in p103
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-14 '))
    assert '| Left out |' in row and 'E-102' in row and 'P-103' in row and ', CMU2-14)' in log


def test_cmu2_15_strips_by_the_owner_later():
    """CMU2-15 (owner, Dec 26): the LED strips, channels, power supplies and controllers are the owner's, after
    the certificate of occupancy.  Built now: every strip switch and one switched outlet each, over the cove or
    ledge its strip will sit on; and a light over the kitchen sink, where the NEC takes no outlet for one, on $a,
    with its own switch, on the block between the window and the cove."""
    import gen_sheets as gs
    gf, m = gs.gf, Model(design)
    assert sorted(k for _s, k in gs.STRIP_OUTLETS) == sorted(set(gs.STRIP_SWITCH.values())) == list('abelm')
    runs = {r[0]: r for r in gs.strip_runs(m)}
    for (kind, wall, s, side), k in gs.STRIP_OUTLETS:
        if k in 'ab':                              # in the front board of C2, C3, right over C1, C4 (CMU2-38)
            import gen_coves as gc
            z, (p, _n) = gs.strip_outlet_z(m, (kind, wall, s, side)), gs.where(m, (kind, wall, s, side), gs.STRIP_OUT_OFF[k])
            under, over = gc.shapes(m)[{'a': 'C1', 'b': 'C4'}[k]], gc.shapes(m)[{'a': 'C2', 'b': 'C3'}[k]]
            cr = [(under[i][0] - p[0]) * (under[i - 3][1] - p[1]) - (under[i - 3][0] - p[0]) * (under[i][1] - p[1]) for i in range(4)]
            assert all(c > 0 for c in cr) or all(c < 0 for c in cr), k                       # over it in plan
            assert design.LEVEL_COVE[1] + 1 < z - 2.25 and z + 2.25 < m.tie_top(p) - 2
            assert min(math.dist(p, q) for q in over) > 2 and gs.STRIP_OUT_OFF[k] == design.KIT_COVE_D
            continue
        # on a frame wall, on the face and within the length of one of its own strips
        _n, _w, s0, s1, zf = next(r for n, r in runs.items() if r[1] == wall and gs.STRIP_SWITCH[n] == k
                                  and gs.STRIP_SIDE.get(n, 'R') == side)
        assert kind == 'part' and s0 < s < s1, k
        z, ceil = gs.strip_outlet_z(m, (kind, wall, s, side)), m.tie_top(gf.part_at(gf.part_by_id(wall), s)[0])
        if k == 'l':
            assert z + 2.25 < zf(s) and z - 2.25 > design.ERV_HANG['rail'][1]     # under the later ledge, over the ERV's
        else:
            assert z - 2.25 > zf(s) + 2 + gs.VENT_OD['V1'] / 2 and z + 2.25 < ceil - 3        # over V1, under the plates
        p = gf.part_by_id(wall)
        assert all(s + 2 < a - 1.5 or s - 2 > b + 1.5 for a, b in p.doors), k
    (la, _t), = [w for w in gs.WALL_LIGHTS if w[1] == 'La']
    w3, sink = m.op_s['W3-K'], next(f for f in design.FIXTURES if f['kind'] == 'sink1')
    assert la[:2] == ('run', 'W') and la[2] == pytest.approx(sum(w3) / 2) and abs(la[2] - sink['at'][2]) < sink['w'] / 2
    r, head = gs.SINK_LIGHT_BOX[1] / 2, next(o.head for o in m.openings if o.id == 'W3-K')
    cove = design.LEVEL_COVE[0]
    assert head + 3 < gs.SINK_LIGHT_Z - r and gs.SINK_LIGHT_Z + r < cove - 5 and 48 < gs.SINK_LIGHT_CORD_Z < 72
    assert next(r for r in gs.CIRCUITS if r[0] == '22')[4] == 'DF GFCI/AFCI'       # kitchen and half bath outlets
    e102 = _set_text('E-102')
    for s in ('by the owner after the certificate of occupancy: strips NOT IN CONTRACT', 'NO dimmers',
              'SWITCHED OUTLETS OVER THE COVES',
              'La: kitchen sink light, LED, hardwired, on $a, with its OWN on / off switch', 'Wiremold 5738WH box'):
        assert s in e102, s
    x7 = _set_text('X-7')
    for s in ('not in the contract or the permit set', 'Class 2 24 V supplies', 'ITS OUTLET, BUILT NOW', 'CLOSET LEDGE',
              'Dim on the 24 V side', '410.16(C)(2)'):
        assert s in x7, s
    assert all('LED strip' not in _set_text(k) for k in ('A-101', 'M-103', 'P-101'))
    # the coves' front edges: square corners where they meet, nothing where a ledge is still to come
    cove = {q[0]: q for q in gs.strip_runs(m, gs.COVE_FRONT, gs.COVE_JOINS)}
    for (a, i), (b, j) in gs.COVE_JOINS:
        pa, pb = (gs.strip_pts(m, cove[k][1], cove[k][2 + e], gs.COVE_FRONT[k], gs.STRIP_SIDE.get(k, 'R'))
                  for k, e in ((a, i), (b, j)))
        assert pa == pytest.approx(pb), (a, b)
    assert gs.COVE_FRONT['BEDROOM'] == gs.COVE_FRONT['CLOSET'] == 0
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-15 '))
    assert '| Owner builds |' in row and 'E-102' in row and ', CMU2-15)' in log and 'lampholder' not in e102 + row


def test_cmu2_16_bare_galvalume_roof():
    """CMU2-16 (owner, Dec 26): the standing seam roof is bare Galvalume, no paint.  A-103 says what it is and what
    must stay off it; no sheet calls it painted; the energy note no longer counts on a light color."""
    q = design.ROOF_METAL
    assert q['name'] == 'bare Galvalume' and 'A792' in q['spec'] and 'AZ55' in q['spec'] and 'no paint' in q['finish']
    a103 = _set_text('A-103')
    for s in ('ROOF METAL', 'BARE GALVALUME steel (ASTM A792, AZ55), clear acrylic coat, no paint', 'drip edge, fascia and trim alike',
              'No copper or lead on it', 'treated wood', 'EIFS base coat off', "maker's warranty in writing",
              'Nearest brackish water: Julington Creek, 1.4 miles S', 'SOLAR PANELS LATER',
              'Clamps on the seams only, no holes in the roof', "its maker's OK in writing", 'No bare copper wire on or over the metal', 'S-001 question 16'):
        assert s in a103, s
    assert '16. Solar panels may be clamped to the roof seams later' in _set_text('S-001')
    assert 'bare Galvalume' in _set_text('A-301') and 'standing-seam metal (A-103)' in _set_text('S-201')
    led, log, env, code = (open(os.path.join(HERE, *f.split('/')), encoding='utf-8').read() for f in (
        'COST-DOWN.md', 'CHANGELOG.md', 'notes/envelope.md', 'notes/code-permit.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-16 '))
    assert '| Swap |' in row and 'A-103' in row and ', CMU2-16)' in log and '(CMU2-16)' in env and '(CMU2-16)' in code
    assert sum(design.ENERGY['credits'].values()) >= design.ENERGY['need']       # without the reflective roof's credits


def test_eaves_finished_and_weather_protected():
    """Owner, Dec 26: the eaves are specified finished: metal fascia over the 2x10, painted fiber cement soffit, all by the
    contractor (A-103).  S-201, A-301, S-502 and A-101 point there; the owner's wood finish is indoors only."""
    a103, g002, s201, a301, s502, a602 = (_set_text(k) for k in ('A-103', 'G-002', 'S-201', 'A-301', 'S-502', 'A-602'))
    for s in ('EAVES', 'Edge and soffits: all by the contractor, finished before the final inspection', 'No bare wood left in view',
              "fascia of the roof's metal over the whole face of the 2x10", 'lapped under the drip edge', 'bottom turned under',
              'SOFFITS', 'Overhangs, entry and notch: 5/16" fiber cement, factory primed', 'Florida approved', 'PAINT: to match the EIFS, A-602'):
        assert s in a103, s
    for s in ('prime cut edges', 'the line at the EIFS', '2 coats of exterior acrylic, to match the EIFS color, "Marinia" (A-301)'):
        assert s in a602, s
    assert 'OR NO PAINT' not in a103                       # owner, Dec 26: painted, no other choice
    assert 'all other paint, inside and out (A-602)' in g002 and 'finish on all inside wood' in g002
    assert 'Soffits: closed, painted (A-103)' in s201 and 'metal fascia over it (A-103)' in s201
    assert '13: Eave: metal fascia over the 2x10, painted soffit: A-103' in a301 and 'METAL FASCIA' in a301
    assert 'metal fascia (A-103)' in s502 and 'painted' in s502
    assert design.SOFFIT_T < design.RAFTER_SEAT            # the fascia's turned-under edge hangs below the soffit


def test_cmu2_17_closet_openings_without_doors():
    """CMU2-17 (owner, Dec 26): the bedroom closet's two openings are framed for standard prehung pairs, with no doors
    or jambs now.  Their sizes are on A-104; no plan draws a leaf in them; X-8 shows where the later ones swing."""
    import gen_sheets as gs
    gf, m = gs.gf, Model(design)
    later = [ds for ds in design.DOOR_SWINGS if ds.get('later')]
    assert [(ds['part'], ds['door']) for ds in later] == [('P-CLO', 0), ('P-CLO', 1)]
    ops = {o['mark']: o for o in gs.door_openings(m)}
    for k in ('D7', 'D8'):
        assert ops[k]['leaf'] == 'none' and ops[k]['op'] == 'no door: open'
        assert ops[k]['s'][1] - ops[k]['s'][0] == pytest.approx(60 + 2.5)
    assert design.CLOSET_RO_H == 80 + 2.5
    for ds in later:
        v = gs.gen_cmu2.Svg(m)
        n = len(v.out)
        gf.draw_door(v, ds)
        assert len(v.out) == n                                   # not on the plans
        assert len(list(gf.part_door_swing(ds, 0, 90))) == 2     # both leaves, X-8
    assert 'closet: two framed openings, no doors now' in gf.doors_list(m)
    a104 = _set_text('A-104')
    for s in ('CLOSET, D7 AND D8', 'Open: no doors or jambs', '62-1/2" x 82-1/2" high', "owner's plywood strips (G-002)",
              'D3-D6: RO 82.5" high'):
        assert s in a104, s
    assert 'take off the casings and the strips, set a prehung' in _set_text('X-8')
    assert 'raw edges of the two closet openings' in _set_text('G-002') and 'screwed, not glued' in _set_text('G-002') and 'reached through opening D8' in _set_text('M-101')
    led, log, inn = (open(os.path.join(HERE, *f.split('/')), encoding='utf-8').read() for f in (
        'COST-DOWN.md', 'CHANGELOG.md', 'notes/interiors.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-17 '))
    assert '| Put off |' in row and 'A-104' in row and ', CMU2-17)' in log and '(CMU2-17)' in inn


def test_living_kitchen_daylight():
    """The kitchen and living room are one room (no wall between them).  Its glass alone, with frames and sashes
    taken off generously, is over 8% of the floor: daylight without counting any lamp."""
    import gen_sheets as gs
    gf, m, t = gs.gf, Model(design), Model(design).t_in
    kit, lv = gf.part_by_id('P-KIT-S'), gf.part_by_id('P-LV-BR')
    n = gf.side_normal(gf.part_at(lv, 50)[1], 'L')
    yk = kit.pts[0][1] + kit.t / 2
    def cross(p, q):
        (x1, y1), (x2, y2), (x3, y3), (x4, y4) = *p, *q
        D, a, b = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4), x1 * y2 - y1 * x2, x3 * y4 - y3 * x4
        return (a * (x3 - x4) - (x1 - x2) * b) / D, (a * (y3 - y4) - (y1 - y2) * b) / D
    f = lambda r: (m.pt(r, 0, t), m.pt(r, 10, t))
    edges = [f('W'), ((0, yk), (10, yk)), tuple((p[0] + n[0] * lv.t / 2, p[1] + n[1] * lv.t / 2) for p in lv.pts),
             f('E'), f('B'), f('NB'), f('N')]
    pts = [cross(a, b) for a, b in zip(edges, edges[1:] + edges[:1])]
    floor = abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(pts, pts[1:] + pts[:1]))) / 288
    o = {q.id: q for q in m.openings}
    size = lambda k: (o[k].width, o[k].head - o[k].sill)
    glass = lambda k, fw, fh: (size(k)[0] - fw) * (size(k)[1] - fh) / 144
    assert size('W2-LV') == (72, 56)                                               # 6'-0" x 4'-8", not 6 x 6
    g = (glass('W2-LV', 5, 5) + glass('W3-K', 8, 8) + glass('W1', 11, 10.25) + 3 * glass('HW1', 8, 8)
         + math.pi * 9.5 ** 2 / 144)
    assert floor == pytest.approx(389.8, abs=0.5) and g > 45 > 1.4 * 0.08 * floor


def test_barn_door_track():
    """Owner, Dec 25: a stock slab on a drawn track; open, it clears the whole finished opening
    (36" x 80"); 1/2" to 1" over the floor.  Every lag of the stock track is in a stud or the
    header, over the hot's bored hole: none in a stud bay, where the water lines run.  The track stops short of the closet front."""
    import gen_sheets as gs
    gf, b = gs.gf, design.BARN
    f = gf.barn_door()
    r0, r1 = design.MB_DOOR
    assert b['slab'] == (38, 84, 1.375) and b['opening'] == (36, 80) and 0.5 <= b['gap'] <= 1.0
    assert f['fin'][1] - f['fin'][0] == pytest.approx(36) and r0 < f['fin'][0] and f['fin'][1] < r1
    assert f['open'][1] <= r0 + 1e-9          # open: all clear
    assert f['closed'][0] == pytest.approx(f['fin'][0] - 1) and f['closed'][1] == pytest.approx(f['fin'][1] + 1)
    assert f['z_slab'][0] == b['gap'] and f['z_slab'][1] > b['opening'][1] + 2
    # the track spans the slab in both places; its lags, 16" apart
    assert f['track'][0] < f['open'][0] and f['closed'][1] < f['track'][1]
    assert f['track'][1] - f['track'][0] == 79 and len(f['lags']) == 5
    assert all(q - p == pytest.approx(16) for p, q in zip(f['lags'], f['lags'][1:]))
    z, header = f['z_track'], (47.64, r1 + 1.5)
    assert z == pytest.approx(86.125) and b['ro_h'] + 1.5 < z < b['ro_h'] + b['header'] - 1.5
    for t in f['lags']:
        assert header[0] + 0.5 < t < header[1] - 0.5 or any(p + 0.5 < t < q - 0.5 for p, q in gs.MB2_STUDS), t
    # depths: the slab clears the board and the 3/4" casing; the lag's bite
    assert f['n_slab'][0] - b['board'][0] >= 0.5 and b['board'][1] < z - 1.75 and z + 1.75 < b['board'][2]
    # the floor guide holds the slab in both places and is not in the finished opening
    g = f['guide']
    assert g[1] <= f['fin'][0] and min(g[1], f['open'][1]) - g[0] >= 0.9 and g[1] - f['closed'][0] >= 0.9
    clo = gf.part_by_id('P-CLO')
    v = (clo.pts[0][0] - design.MB_CORNER[0], clo.pts[0][1] - design.MB_CORNER[1])
    assert f['track'][1] + 6 < v[0] * design._L2U[0] + v[1] * design._L2U[1] - clo.t / 2
    a104, a501 = _set_text('A-104'), _set_text('A-501')
    assert all(s in a104 for s in ('38" slab', "track 6'-7\"", '38" x 84"', '16" on centre', "7'-2 1/8\"",
                                   '3/4" gap', 'D9, HEAD AND FOOT'))
    assert 'Barn door, 3/4" over bedroom FF' in a501


def test_cmu2_22_hose_bibb_rinse_station():
    """CMU2-22 (owner, Dec 27): the outdoor shower became a cold rinse station, then a standard hose bibb with a
    vacuum breaker 4'-0" above the notch slab: one cold line, one shutoff.  P-103 (its line since
    CMU2-35: test_shower_on_the_north_wall): the bibb is the lowest point, where it empties."""
    import blend_model as bm
    import gen_cmu2
    import gen_sheets as gs
    m = Model(design)
    s, z = gs.XSHOWER_S, gs.rinse_z(m)
    slab = gen_cmu2.door_slabs(m)[1]['z'](m.pt('NE', m.geo['NE']['L'] - s, 0)[1])
    assert z - slab == 48 and -6 < slab < -5 and s == 28                # not moved
    # cold only on every sheet; FBC-P Table E103.3(2): a hose bibb 2.5, each more 1.0
    row = next(r for r in gs.PLUMB_FIXTURES if 'rinse' in r[0])
    assert row[1:3] == ('', 'yes') and row[4] == 1.0 and sum(r[4] for r in gs.PLUMB_FIXTURES) == pytest.approx(15.9)
    p101, p103 = _set_text('P-101'), _set_text('P-103')
    assert 'HOSE BIBB/RINSE STATION' in p101 and 'HOSE BIBB/RINSE STATION' in p103 and 'COLD ONLY' in p103
    assert 'vacuum breaker (ASSE 1011)' in p103 and "4'-0\" above the slab" in p103 and 'vacuum breakers (ASSE 1011)' in p101
    # HB-1 and HB-2: 4'-0" above grade, their sleeves clear of the joint 40" AFF, whose ladder wire they would cut
    import gen_struct as st
    assert gs.HB_Z + design.FF_GRADE == 48 and abs(gs.HB_Z - 40) > 0.75
    for h in (q for q in st.wall_holes(m) if q['what'].startswith('hose bibb')):
        assert h['z'] == gs.HB_Z and st.hole_status(m, h)[1] == 'inside one cell', h
    # HB-2's pipe never leaves the bath / closet wall: its 1" hole keeps 5/8" of wood each side (R602.6)
    assert 5.5 / 2 - gs.HB2_OFF - 0.5 >= 0.625
    sc = bm.build(m)
    assert len(sc.named('Hose bibb')) == 3 and not sc.named('Cold rinse station')
    everything = ' '.join(pg.get_text().replace('\xad', '-') for pg in _built())
    for t in ('ext. shower', 'xterior shower', 'utdoor shower', 'HOT shutoff', 'shutoffs H, C', 'old rinse station', 'OLD RINSE STATION', 'rinse head'):
        assert t not in everything, t
    led, log = (open(os.path.join(HERE, f_), encoding='utf-8').read() for f_ in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-22 |' in led and ', CMU2-22)' in log
    assert [n for n, _ in gs.SHEETS].index('P-103') == [n for n, _ in gs.SHEETS].index('P-102') + 1


def test_cmu2_24_open_space_and_laundry_models():
    """CMU2-24 (owner, Dec 27): no dishwasher under the 30" counter; since Dec 28 the owner's 24" ice maker, with a
    cold stop and circuit 10's outlet; the washer and dryer are the owner's and their models may vary."""
    import blend_model as bm
    import gen_sheets as gs
    m = Model(design)
    fx = next(f for f in design.FIXTURES if f['kind'] == 'dw')
    assert fx['label'] == 'ICE' and fx['w'] == 24
    L = gs.plumb_lines(m)
    ends = [k for k, pl in L['flex'] if pl[-1][0] == L['pts']['dw'][0] and abs(pl[-1][1] - L['pts']['dw'][1]) < 3]
    assert ends == ['C']                                     # cold only there
    row = next(r for r in gs.PLUMB_FIXTURES if r[0].startswith('Ice maker'))
    assert row[1:3] == ('', 'yes') and row[4] == 1.4          # room kept for a dishwasher later
    assert ('10', 'Ice maker, under counter', '120 V', '20 A', 'DF GFCI/AFCI') in gs.CIRCUITS
    for no in ('P-101', 'P-102', 'E-101', 'X-1'):
        assert not re.search(r'\bDW\b', _set_text(no)) and re.search(r'\bICE\b', _set_text(no)), no
    a402 = _set_text('A-402')
    assert 'MACHINES (BY THE OWNER)' in a402 and 'Models may vary' in a402
    assert len(bm.fixture_solids(fx)) == 2                    # the ice maker and its grille
    led, log = (open(os.path.join(HERE, f_), encoding='utf-8').read() for f_ in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-24 |' in led and ', CMU2-24)' in log


def test_dec28_ice_maker_minisplits():
    """Owner, Dec 28: 6k office, 6k bedroom, 12k kitchen / living; a 24" ice maker under the counter."""
    d, m = design, Model(design)
    q = d.ICE
    # ice maker: under the counter without its legs, plug behind it, its pump to an air gap at the kitchen sink
    assert q['w'] <= 24 and q['h'] < 34.5 < q['h'] + q['legs'] and q['d'] + 4 <= d.KIT_CTR_D
    p101, p102 = _set_text('P-101'), _set_text('P-102')
    assert 'ICE MAKER, 24"' in p101 and 'BY THE OWNER' in p101 and q['name'] in p101
    assert 'air gap at the kitchen sink' in p102 and 'by its drain pump' in p102
    # mini-splits: sizes, examples, tops under the W2-LV sill; the circuits say the same
    ms = d.MINISPLIT
    assert ms['size'] == {'BEDROOM': 6, 'LIVING': 12, 'OFFICE': 6}
    m102, e101 = _set_text('M-102'), _set_text('E-101')
    for s in ('6k bedroom, 12k kitchen', '24,000 BTU/h', 'MSZ-FX06NL', 'MUZ-FX12NLHZ', 'BEFORE ORDERING', 'LOADS FOR MANUAL J', '2,500'):
        assert s in m102, s
    assert '9k' not in m102 and '9k' not in e101
    for s in ('ODU-1 (bedroom, 6k)', 'ODU-2 (living, 12k)', 'ODU-3 (office, 6k)'):
        assert s in e101, s
    for f in d.FIXTURES:
        if f['kind'] == 'ms':
            assert (f['w'], f['d']) == ms['head'][:2]
    sill = next(o for o in m.openings if o.id == 'W2-LV').sill
    assert ms['pad'] + ms['odu'][2] < sill + 8                # grade is 8" under the floor at least


def test_later_bath_fan_duct_over_the_tie_beam():
    """CMU2-26 (owner, 2026-12-28): no fan now; a capped duct over wall BD's tie beam in one rafter bay instead of a sleeve
    through the block, falling out with the roof to a soffit outlet 3 ft and more from the bath window; the fan's blank box
    is in the ceiling; one roof block is cut (engineer), and the City confirms the soffit outlet."""
    import gen_sheets as gs
    import gen_struct as st
    d, m = design, Model(design)
    f, q = gs.fan_facts(m), d.LATER_FAN
    b0, b1 = f['bay']
    # everything between the same two rafters: duct, fan housing, outlet body
    assert b1 - b0 == pytest.approx(16 - 1.5)
    for x, w in ((q['x'], q['duct'][0]), (q['at'][0], q['housing']), (q['x'], q['body'][0])):
        assert b0 < x - w / 2 and x + w / 2 < b1, (x, w)
    # under the foam: 2x10 less 5-1/2"
    assert q['duct'][1] < 9.25 - 5.5 and q['depth'] < 9.25 - 5.5 and q['body'][2] < 9.25
    assert q['cut'][1] >= q['duct'][1] and q['cut'][0] >= q['duct'][0]
    assert f['cut'][0] < f['block_l'] / 2 and f['cut'][1] < 9.25 / 2             # what question 18 asks about
    assert f['win'] >= 36 and min(f['gaps']) > 0                                   # M1506.3; the grille between wall and beam
    assert f['out'][1] < f['wall'][0] < f['wall'][2] < f['end']                    # from the notch, over the wall, into the room
    # no hole in the block any more
    assert not any(o.id == 'BATH-FAN' for o in m.openings) and len(st.wall_holes(m)) == 13
    m101 = _set_text('M-101')
    for s in ('LATER BATH FAN: DUCT ONLY', 'NOT IN CONTRACT', 'LATER BATH FAN: DUCT OVER BD', 'Cap it inside', 'rafters 13 and 14',
              'CITY TO CONFIRM: a ducted outlet in a closed soffit (FBC-R M1501.1)', q['name'], q['outlet']):
        assert s in m101, s
    assert f['no'] == (13, 14)
    s001, s201 = _set_text('S-001'), _set_text('S-201')
    assert '18. Two roof blocks are cut for ducts' in s001 and 'over BD 8-1/4" of 1\'-6 1/2"' in s001 and 'KO22' in s001 and 'KO23' not in s001
    assert 'BLOCK CUT FOR A DUCT' in s201 and 'question 18' in s201
    assert 'One capped outlet, notch: M-101' in _set_text('A-103') and 'a duct over wall BD' in _set_text('G-002')
    assert 'bath fan' not in _set_text('S-302')
    led, log = (open(os.path.join(HERE, f_), encoding='utf-8').read() for f_ in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-26 |' in led and ', CMU2-26)' in log


def test_dec28_bath_outlet_sink_and_fan_wiring():
    """Owner, Dec 28: the master bath outlet on the window side of the sink, 3 ft and more from the
    shower (NEC 406.9(C)); the sink 8" toward the shower; circuit 34's cable and two blank boxes for a later fan."""
    import gen_cmu2
    import gen_furnish as gf
    import gen_sheets as gs
    import gen_struct as st
    d, m = design, Model(design)
    edge = gf.shower_edge(m, next(f for f in d.FIXTURES if f['kind'] == 'shower'))[0]
    far = lambda s: gen_cmu2.seg_dist(gs.where(m, ('run', 'BD', s))[0], *edge)
    assert (('run', 'BD', d.MB_REC_S), '14', '') in gs.MEP_RECEPT and d.MB_REC_S == 49
    assert far(d.MB_REC_S + 1.5) > 36
    assert m.op_s['W3-MB'][1] < d.MB_REC_S - 1.5 and d.MB_REC_S + 1.5 < d.MB_LAV_S - d.MB_SINK['w'] / 2       # beside the sink
    assert not any(q['run'] == 'BD' for q in st.boxes(m))                     # on its face, nothing in it (CMU2-29)
    # the fan's box: in the ceiling, inside the later fan's hole; its timer's box under $j $k, over the blocking
    assert not any(q['tag'] == '34' for q in st.boxes(m))
    assert gs.FAN_SW_Z - 1.875 >= 40 and gs.FAN_SW_Z + 2.25 <= 48 - 2.25
    assert max(int(c) for r in gs.CIRCUITS for c in r[0].replace('-', ',').split(',')) == 34
    e101, e102 = _set_text('E-101'), _set_text('E-102')
    assert 'Later bath fan: cable only' in e101
    for s in ('BATH FAN: LATER, NOT IN CONTRACT', 'panel space 34', 'airtight box in the ceiling', 'drill no rafter', 'no breaker', 'BOOST timer; under it FAN'):
        assert s in e102, s
    assert 'set it before that grout' not in _set_text('S-302')


# ---------------------------------------------------------------- 3D model
def test_blend_solids_closed_and_wall_volume_balances():
    """Every solid is closed and faces outward, and block + mortar + pours +
    lintels fill the wall (its own outline x height, less the openings)."""
    import blend_model as bm
    sc = bm.build(recess=0.0)
    m = sc.m
    for o in sc.objects:
        if 'mesh' in o:
            assert o['mesh'].open_edges() == 0 and o['mesh'].volume() > 0, o['name']
    wall = sum(bm.arc_solid(m, e.id, 0, m.t, 0, bm.TOP).volume() if isinstance(e, Arc) else
               bm.extrude(e.band, 0, m.t, lambda s: [(0, bm.TOP)], holes=e.ops,
                          plane=m.tie_top).volume() for e in bm.spans(m))
    parts = sum(sc.volume(k) for k in ('CMU', 'Mortar', 'CIP', 'Tie beam', 'Lintel', 'Poured'))
    assert parts == pytest.approx(wall, rel=0.002)


def test_no_entry_beam():
    """CMU2-33: no beam over the entry recess.  Rafters 4 to 12 bear on wall N and run 4'-6" on to the roof edge, on less than a
    third of their span behind it; no beam on any sheet or in the model; the engineer is asked (S-001, question 6)."""
    import blend_model as bm
    import gen_cmu2
    import gen_sheets as gs
    import gen_struct as st
    m = Model(design)
    assert not hasattr(design, 'ENTRY_BEAM') and not hasattr(gen_cmu2, 'entry_beam')
    q = st.entry_tails(m)
    assert q == {'no': (4, 12), 'tail': pytest.approx(54.0)}
    y = m.geo['N']['p0'][1]
    for r in st.rafters(m)[q['no'][0] - 1:q['no'][1]]:                # one piece from the bearing wall to the edge board
        assert r['n'][1] == pytest.approx(y + 54.0 - design.RAFTER_W) and y - m.t - r['n'][0] > 3 * 54.0
    names = [o['name'] for o in bm.build().objects]
    assert 'Notch beam' in names and not [n for n in names if 'ntry beam' in n]
    doc = _built()
    nos = [no for no, _ in gs.SHEETS]
    txt = lambda no: ' '.join(doc[nos.index(no)].get_text().replace('\xa0', ' ').replace('\xad', '-').split())
    assert not [no for no in nos if 'entry beam' in txt(no).lower()]
    assert 'NO BEAM: RAFTERS 4 TO 12 RUN PAST WALL N' in txt('S-201') and 'No beam over the entry' in txt('S-201')
    assert '4 to 12 run 4\'-6" past wall N, no beam: enough?' in txt('S-001')


def test_notch_beam():
    """CIP beam over the notch (replaces the aluminum beam): 8" nominal wide, flush
    with the office S block face, 12" deep at its S face; on S-201 and the model."""
    import fitz
    import blend_model as bm
    import gen_cmu2
    m = Model(design)
    q = gen_cmu2.notch_beam(m)
    assert (q['y0'], q['y1']) == (0.0, m.t)
    assert q['depth'][1] == pytest.approx(12.0) and q['depth'][0] > 12.0
    assert q['z'] == pytest.approx(m.tie_top((q['x0'], 0.0)) - 12.0)
    assert q['pts'][1][0] > q['x1'] > q['pts'][2][0]        # skewed BD end
    (o,) = bm.build().named('Notch beam')
    assert min(p[2] for p in o['verts']) == pytest.approx(q['z'])
    doc = _built()
    txt = ''.join(p.get_text() for p in doc)
    assert 'ALUMINUM BEAM' not in txt.upper() and 'NOTCH BEAM' in txt


def test_blend_heights_match_the_elevations():
    import blend_model as bm
    import gen_cmu2
    import gen_elev
    sc = bm.build()
    (_, zh, _), (_, zl, _) = gen_elev.roof_extremes(sc.m)
    seams = max(v[2] for v in sc.named('Standing seams')[0]['verts'])
    assert zh - 0.05 < seams <= zh + 1e-6
    p = sc.named('Roof gypsum ceiling')[0]['plate']
    ring = gen_cmu2.roof_outline(sc.m)                       # the ceiling's plane, run on to the eaves
    assert min(p['lo'][0] + p['lo'][2] * y for _, y in ring) == pytest.approx(zl)
    assert {o['props']['over'] for o in sc.named('Lintel')} == {
        ', '.join(li['over']) for li in sc.m.lintels}


def test_blend_follows_a_design_edit(monkeypatch):
    """Move a window one module in design.OPENINGS: its frame moves with it."""
    from dataclasses import replace
    import blend_model as bm
    y = lambda sc: min(v[1] for v in sc.named('Window W3-OW frame')[0]['verts'])
    y0 = y(bm.build())
    monkeypatch.setattr(design, 'OPENINGS', [
        replace(o, offset=o.offset + 8) if o.id == 'W3-OW' else o for o in design.OPENINGS])
    assert y(bm.build()) == pytest.approx(y0 + 8)


def test_blend_file_builds(tmp_path):
    """Headless Blender: solids stay closed after the round cuts (generate
    exits on any problem)."""
    import gen_blend
    if not gen_blend.find_blender():
        pytest.skip('Blender not installed')
    f = tmp_path / 'adu.blend'
    out = gen_blend.generate(path=str(f))
    assert f.stat().st_size > 100_000 and out['problems'] == [] and out['cut'] > 0


def test_3d_model_and_drawings_share_one_source(monkeypatch):
    """Owner, 2026-12-28: a size typed once, in design.py, reaches the PDFs and the 3D model."""
    import blend_model as bm
    import gen_elev
    import gen_flash
    import gen_laundry
    import gen_sheets as gs
    d = design
    assert set(bm.ASSUMED) == {'window_frame_w', 'seam_w', 'edge_metal'}           # only what no sheet states
    z = lambda sc, name: [f(p[2] for o in sc.named(name) for p in o['mesh'].verts) for f in (min, max)]
    sc = bm.build(Model(d))
    assert z(sc, 'Emergency disconnect') == pytest.approx(gen_elev.DISC_Z) and gen_elev.DISC_Z == tuple(q - d.FF_GRADE for q in d.EMERG_Z)
    assert z(sc, 'ms 1') == pytest.approx([d.MINISPLIT['head_z'], d.MINISPLIT['head_z'] + d.MINISPLIT['head'][2]])
    assert gen_flash.FRAME_D == d.W1_WIN['frame_d'] == d.WIN_FRAME_D
    assert gen_laundry.DOOR_RO_H == d.CLOSET_RO_H == d.INT_DOOR['ro_h'] == d.INT_DOOR['h'] + 2.5
    low = z(sc, 'ODU-1')
    # change the design: the model follows
    monkeypatch.setattr(d, 'FF_GRADE', d.FF_GRADE + 3)
    monkeypatch.setitem(d.MINISPLIT, 'head_z', 90.0)
    sc = bm.build(Model(d))
    assert z(sc, 'ODU-1') == pytest.approx([q - 3 for q in low]) and z(sc, 'ms 1')[0] == pytest.approx(90)
    assert z(sc, 'Emergency disconnect') == pytest.approx([q - d.FF_GRADE for q in d.EMERG_Z])


def test_dec24_monolithic_slab_only():
    """The monolithic slab is the only foundation in the set: its edge is at
    least 12" into the ground, S-101 details it, no sheet shows a strip
    footing, a stem or an alternate, and FF is the same everywhere."""
    import re
    import fitz
    assert design.EDGE_D - design.FF_GRADE >= 12
    assert design.FF_GRADE == 9                             # owner, 2026-12-28
    assert not hasattr(design, 'FOOTING_W')
    import titleblock as tb
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        doc = _drawn(td)
        pages = [' '.join(pg.get_text().replace('\xa0', ' ').replace('\xad', '-').split())
                 for pg in doc]
        doc.close()
    import gen_sheets as gs
    s101 = pages[[no for no, _ in gs.SHEETS].index('S-101')]
    assert 'MONOLITHIC SLAB' in s101 and 'SITE PREPARATION' in s101
    assert 'may propose another foundation' in s101
    for t in pages:
        assert not re.search(r'strip footing|perimeter footing|\bstem\b|24" footing', t, re.I), t[:80]
        assert 'ALTERNATE FOR EOR' not in t and 'ALTERNATE: ' not in t
        assert not re.search(r'6" min\S* above', t), t[:80]
    assert '9" above' in pages[0] and '9" above' in pages[4]


def test_dec24_a301_wall_section():
    """A-301: heights, slab edge and overhangs in the wall section are the
    model's, cut through solid wall."""
    import fitz
    import gen_section
    m = Model(design)
    f = gen_section.section_facts(m)
    env = design.INSUL_T + design.EIFS_T
    for run, s in gen_section.CUTS:
        q = f[run]
        assert q['beam'] == pytest.approx(m.tie_top(m.pt(run, s, 0.0)))
        assert q['beam'] - q['cmu'] >= design.TIE_MIN - 1e-9
        assert abs(q['eave'] - q['y']) - env == pytest.approx(design.ROOF_OVERHANG)
        for o in design.OPENINGS:
            if o.run == run:
                a, b = m._opening_span(o)
                assert not a <= s <= b, o.id
    assert f['B']['beam'] > f['S']['beam']
    doc = fitz.open()
    gen_section.write_wall_section(m, doc, '14 OF 26')
    txt = ' '.join(doc[0].get_text().replace('\xa0', ' ').replace('\xad', '-').split())
    for z in (f['B']['beam'], f['S']['beam']):
        assert f'ROOF BEARING {fmt_fi(z)}' in txt
    assert 'Thickened edge 16" x 22"' in txt and 'Starter track with weeps' in txt


def test_cmu2_19_door_slabs():
    """CMU2-19 (owner, Dec 26): poured 4" slabs in the entry alcove and the notch, 5" below FF at the back wall, falling
    1/4" per ft (the 2% minimum of FBC-R R401.3, 2023) to plan N / plan S, out to 1' past the roof edge, above grade all the way; the open outer
    edges thickened to 12", 12" wide, and 12" on past the wall corners."""
    import blend_model
    import gen_cmu2
    m = Model(design)
    ring = gen_cmu2.roof_outline(m)
    alc, notch = gen_cmu2.door_slabs(m)
    assert alc['y1'] == pytest.approx(max(p[1] for p in ring) + 12) and alc['y1'] > alc['y0']        # falls N
    assert notch['y1'] == pytest.approx(-14 - 12) and notch['y1'] < notch['y0']                     # S, past the straight eave
    assert alc['y0'] == pytest.approx(m.pt('N', 0, 0)[1])
    assert notch['y0'] == pytest.approx(m.pt('NT', 0, 0)[1])
    assert design.DOOR_SLAB_T == 4 and design.DOOR_SLAB_EDGE[1] == 12
    for q in (alc, notch):
        assert q['z'](q['y0']) == pytest.approx(-5.0)
        run = abs(q['y1'] - q['y0'])
        assert q['z'](q['y1']) == pytest.approx(-5.0 - run * 0.25 / 12)
        assert 0.02 <= abs(q['plane'][2]) <= 0.25 / 12 + 1e-9                    # R401.3's least, R311.3's most
        assert q['z'](q['y1']) > -design.FF_GRADE + 0.5
        assert q['z'](q['y1']) - design.DOOR_SLAB_EDGE[1] > -design.EDGE_D         # no digging below the house's edge
        assert 50 < q['sf'] < 80
    w = design.DOOR_SLAB_EDGE[0]
    assert w == 12
    wn, s = m.pt('B', 0, 0)[1], m.pt('S', 0, 0)[1]                   # the wall corners the open edges end at
    assert {round(p[1] - wn, 6) for p in alc['edge_in']} == {-w, round(alc['y1'] - w - wn, 6)}
    assert notch['edge_in'][0][1] == pytest.approx(s + w) and min(p[1] for p in alc['edge']) > alc['y0'] + 24
    assert alc['edge_len'] == pytest.approx(2 * (alc['y1'] - wn + w - w / 2) + 144 - w)
    assert 13 < notch['edge_len'] / 12 < 13.6
    sc = blend_model.build(m)
    names = [o['name'] for o in sc.objects]
    for n in ('Door slab entry alcove', 'Door slab notch', 'Door slab edge entry alcove', 'Door slab edge notch'):
        assert n in names, n
    a101, a301, c101, s101, g001 = (_set_text(k) for k in ('A-101', 'A-301', 'C-101', 'S-101', 'G-001'))
    for x in ('ENTRY AND NOTCH SLABS', '1/4" per ft (2% minimum, FBC-R R401.3)', 'open outer edges thickened to 12"', '12" on past the wall corners', '(2) #5 bars', 'not tied to the house slab', 'SLAB 5" TO 7 3/8" BELOW FF'):
        assert x in s101, x
    assert 'SLAB AT THE NOTCH' in s101 and 'SLAB AT THE NOTCH' not in a301 and 'treat the soil under them' in s101
    for x in (a101, a301, c101, g001):                  # the slope and its code section: once, S-101
        assert '2% minimum' not in x
    assert '3/16" per f' not in s101 + c101
    for x in (a101, a301, c101, s101, g001, _set_text('X-3')):
        assert 'paver' not in x.lower()
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-19 ' in led and ', CMU2-19)' in log


# ------------------------------------------- 25 Dec 2026: structural sheets, plan review fixes
def _set_text(no):
    """One sheet of the built set (out/): its text on one line, plain spaces and hyphens."""
    import fitz
    import gen_sheets as gs
    doc = _built()
    nos = [n for n, _ in gs.SHEETS] + [q[0] for q in gs.SUPPLEMENTS]
    txt = doc[nos.index(no)].get_text()
    doc.close()
    return ' '.join(txt.replace('\xa0', ' ').replace('\xad', '-').replace('\u037e', ';').split())


def test_struct_wall_bars():
    """First-pass wall steel: a bar at every corner, wall end and jamb, then 48" apart
    at most except across an opening; none in a cell that a hole passes; a dowel for
    every full-height bar."""
    import gen_struct as st
    m = Model(design)
    assert list(st.RUNS) == [e.id for e in m.chain if getattr(e, 'mat', '') == 'CMU']
    full_bars = 0
    for run in st.RUNS:
        bars = st.wall_bars(m, run)
        full = sorted({q['s'] for q in bars if not st._covered(m, run, q['s'])})
        assert (full[0], full[-1]) == st._end_cells(m, run), run
        ops = [o for o in m.openings if o.run == run and o.kind != 'penetration']
        for a, b in zip(full, full[1:]):
            across = [o for o in ops if not o.high and a < sum(m.op_s[o.id]) / 2 < b]
            assert b - a <= st.BAR_OC + 0.5 or across, (run, a, b)
        for o in ops:
            z = (o.sill + o.head) / 2
            for s in (m.op_s[o.id][0] - 4, m.op_s[o.id][1] + 4):
                assert any(abs(q['s'] - s) < 0.1 and q['z0'] < z < q['z1'] for q in bars), (o.id, s)
        for q in bars:
            assert q['z1'] < m.tie_top(m.pt(run, min(max(q['s'], 0), m.geo[run]['L']), 0))
            for h in st.wall_holes(m):
                if h['run'] == run and q['z0'] < h['z'] < q['z1']:
                    assert abs(h['s'] - q['s']) > h['dia'] / 2 + st.CELL_HALF, (h['what'], q)
        full_bars += sum(q['n'] for q in bars if q['z0'] < -10)
    # one dowel each; a shared corner cell counts once, the three poured corners add one
    square = [e for e in m.chain if isinstance(e, Corner) and e.angle == 90]
    assert len(square) == 10 and len(st.dowels(m)) == full_bars - len(square) + 3 == 51


def test_struct_foundation():
    """S-102: the slab edge's bars run parallel to the outside face all round; every
    keep-out is numbered once, foundation first; anchors and tie-downs stay 8" off
    them; no box or hole overlaps another, or an opening."""
    import gen_roof
    import gen_struct as st
    m = Model(design)
    for n in st.EDGE_BARS_N:
        assert abs(gen_roof.poly_area(st.edge_ring(m, n))) == pytest.approx(m.outline_area(n))
    kos, holes = st.foundation_kos(m), st.wall_holes(m)
    k1, k2 = st.ko_numbers(m)
    assert k1 + k2 == [f'KO{i + 1}' for i in range(len(kos) + len(holes))]
    s102, walls = _set_text('S-102'), _set_text('S-301') + _set_text('S-302')
    assert all(f'{k} {q["what"]}' in s102 for k, q in zip(k1, kos))
    assert all(f'{k} {q["what"]}' in walls for k, q in zip(k2, holes))
    anchors = st.sill_anchors(m)
    for p, _u, _kind, _pid, _s in anchors:
        assert min(math.dist(p, q['at']) for q in kos) >= st.ANCHOR_CLEAR - 1e-6
    bx = st.boxes(m)
    for i, a in enumerate(bx):
        hit = lambda s0, s1, z0, z1: (s0 < a['s'] + a['w'] / 2 and s1 > a['s'] - a['w'] / 2
                                      and z0 < a['z'] + a['h'] / 2 and z1 > a['z'] - a['h'] / 2)
        for b in bx[i + 1:]:
            if (a['run'], a['side']) == (b['run'], b['side']):
                assert not hit(b['s'] - b['w'] / 2, b['s'] + b['w'] / 2,
                               b['z'] - b['h'] / 2, b['z'] + b['h'] / 2), (a['tag'], b['tag'])
        for o in m.openings:
            if o.run == a['run'] and o.kind != 'penetration':
                assert not hit(*m.op_s[o.id], o.sill, o.head), (a['tag'], o.id)
        for h in holes:
            if h['run'] == a['run']:
                r = h['dia'] / 2
                assert not hit(h['s'] - r, h['s'] + r, h['z'] - r, h['z'] + r), (a['tag'], h['what'])


def test_struct_rafters():
    """S-201 (CMU2-7): 2x10 rafters 16" apart from the E corner; both pieces of each lap over the whole
    bearing wall and reach the 2x10 at the roof edge; spans inside the table; no board over 20'; a
    tie-down under every third; lookouts where no rafter goes; no plumbing vent through the roof."""
    import gen_cmu2
    import gen_sheets as gs
    import gen_struct as st
    import titleblock as tb
    m = Model(design)
    ring = gen_cmu2.roof_outline(m)
    x0, x1 = min(p[0] for p in ring), max(p[0] for p in ring)
    q, xs = st.rafters(m), st.rafter_lines(m)
    assert [r['x'] for r in q] == xs and [b - a for a, b in zip(xs, xs[1:])] == pytest.approx([16.0] * (len(xs) - 1))
    assert x1 - xs[-1] == pytest.approx(32) and 32 <= xs[0] - x0 < 48
    wall = gen_cmu2.offset_outline(m, 0.0)
    assert xs[0] > min(p[0] for p in wall) + design.WALL_T and xs[-1] < max(p[0] for p in wall)
    _line, nf, sf = tb.bearing_faces(m)

    def at(face, x):
        return next(a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]) for a, b in zip(face, face[1:])
                    if a[0] - 1 <= x <= b[0] + 1)
    lap = [r for r in q if r['n']]
    for r in q:
        lo, hi = st.roof_edge_y(m, r['x'])
        assert 0 < (hi - (r['n'] or r['s'])[1]) < 4 and 0 < r['s'][0] - st.roof_edge_y(m, r['xs'])[0] < 4
        assert max(r['n_len'] or 0, r['s_len']) + 1 <= st.LUMBER_MAX
    for r in lap:
        if nf[0][0] < r['xs'] and r['x'] < min(nf[-1][0], sf[-1][0]):
            assert r['n'][0] <= at(sf, r['x']) + 0.05 and r['s'][1] >= at(nf, r['xs']) - 0.05     # full lap
            assert r['x'] - r['xs'] == design.RAFTER_W
    assert max(s[4] for s in tb.roof_spans(m)) < 18 * 12 + 9                # Southern Pine No. 2, 16" apart
    t = st.tie_rafters(m)
    assert set(t) < set(xs) and t[0] == xs[0] and {round(b - a) for a, b in zip(t[1:], t[2:])} == {48}
    for a, b in st.lookouts(m):
        assert b[0] in (xs[0], xs[-1]) and abs(a[0] - b[0]) > 8
    ex = x0
    for v, pl in gs.vent_facts(m)['routes'].items():                 # the vents stay under the ceiling
        assert all(z + 1.2 < m.tie_top(p) for *p, z in pl if p[0] >= ex), v
    assert all(p[0] < ex - 1.2 for p in gs.vent_routes(m)['V1'][-2:])       # but past the roof's edge
    s201, s502, s001 = _set_text('S-201'), _set_text('S-502'), _set_text('S-001')
    e0 = m.geo['E']['p0'][0]
    on_e = [r['no'] for r in q if r['x'] > e0]
    assert f'E: rafters {on_e[0]} to {on_e[-1]}' in s201 and 'RAFTER BOARDS, 2x10' in s201
    assert 'RAFTERS LAP ON THE BEARING WALL' in s502 and 'both ends of every rafter' in s001


def test_r20_roof_and_its_energy_route():
    """CMU2-7: the R-20 rafter roof, its ceiling on the old ceiling plane; G-003 says how it meets the
    energy code (R402.1 Exception 3, all four conditions, the credits) and gives the R-39 roof if that
    fails; the sheets that must deliver a condition say so; the old panels are gone from the set."""
    import fitz
    import gen_sheets as gs
    import gen_struct as st
    d, e, f = design, design.ENERGY, design.ROOF_R39
    assert [n for n, _ in d.ROOF_LAYERS] == ['gypsum ceiling', '2x10 rafters', 'plywood deck']
    assert d.RAFTER_SEAT == d.ROOF_LAYERS[0][1] >= 0.5 and st.PLATE_T > d.RAFTER_SEAT       # a 15-minute barrier
    assert 3.6 * d.ROOF_FOAM >= d.ROOF_R - 0.3 and d.ROOF_FOAM < d.ROOF_LAYERS[1][1]
    assert sum(e['credits'].values()) == 13 >= e['need'] == 10
    assert f['batt'] + f['base_r'] >= 38 and f['base_r'] >= 5                # FBC-R Table R806.5, zone 2A
    # under the R-20, from inside: 5-1/2" at R-3.7 and closed-cell at R-6.5, and it fits
    assert 3.7 * d.ROOF_FOAM + 6.5 * f['inside'] >= 38 and d.ROOF_FOAM + f['inside'] <= d.ROOF_LAYERS[1][1]
    t = _set_text('G-003')
    for w in ('THE ROUTE: PRESCRIPTIVE, WITH THE R-20 ROOF', 'R-5.7: 1-1/2" EPS', 'R402.1, Exception 3', '553.9065', 'ALL FOUR',
              '1. Blower door BELOW 3 ACH50', '2. Balanced ventilation: the ERV', '3. Gypsum ceiling under every rafter',
              'all ducts indoors', 'CREDITS (R407) 10 are needed', '16.5 SEER2 and 8.2 HSPF2', 'before the gypsum',
              'BEFORE THE PERMIT The energy rater confirms', 'price it as an alternate', 'IF THAT FAILS: THE R-39 ROOF', 'R-30 batts',
              'DECIDE BEFORE THE METAL ROOF GOES ON', '3-3/4" of closed-cell foam'):
        assert w in t, w
    s201 = _set_text('S-201')                       # the structural set carries only the roof's layers and a pointer
    assert 'ACH50' not in s201 and 'credits' not in s201 and 'G-003. DECIDE BEFORE THE METAL GOES ON' in s201
    for no in ('G-001', 'A-103', 'A-301', 'A-601', 'M-101', 'M-102', 'S-001', 'S-502'):
        assert 'G-003' in _set_text(no), no
    assert 'at least 16.5 SEER2 and 8.2 HSPF2' in _set_text('M-102') and 'BALANCED' in _set_text('M-101')
    assert 'U-0.65, average SHGC 0.25' in _set_text('A-601') and 'OPTION: R-39' in _set_text('S-502')
    assert '5-1/2" foam under it (R-20)' in _set_text('A-301')
    # every heating, cooling and ventilation unit and duct that must be indoors is
    m = Model(d)
    for q in gs.erv_ducts(m):
        assert all(p[2] < m.tie_top(p[:2]) for p in q['pts']), q['id']
    doc = _built()
    txt = ' '.join(p.get_text().replace('\xad', '-') for p in doc)
    for w in ('Innova', 'MgO', ' SIP', 'roof panel', 'LVL'):
        assert w not in txt, w
    led = open(os.path.join(HERE, 'COST-DOWN.md'), encoding='utf-8').read()
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-7 '))
    assert 'R-20' in row and 'R-39' in led and '3 ACH50' in led


def test_cmu2_8_owner_plywood():
    """CMU2-8: the inside plywood and the finish on wood are the owner's work.  G-002 says what, when
    and what stays the contractor's; the ledger, the change log and the cover point to it."""
    g002 = _set_text('G-002')
    for s in ('WORK BY THE OWNER', 'THE OWNER BUYS', 'Water heater', 'ERV (fresh air unit)', 'PUT OFF: NOT IN THE CONTRACT', '1/2" plywood on the inside stud walls', 'inspections pass',
              'still does the shower walls', 'before the final inspection'):
        assert ' '.join(s.split()) in g002, s
    assert 'BY THE OWNER' in _set_text('G-001') and 'by the owner, G-002' in _set_text('A-401')
    assert 'by the owner (G-002)' in _set_text('A-104') and 'WORK BY THE OWNER' not in _set_text('X-4')
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-8 '))
    assert '| Owner builds |' in row and 'G-002' in row and ', CMU2-8)' in log


def test_cmu2_9_surface_boxes():
    """CMU2-9: surface boxes on the block (fewer since CMU2-25), tagged on E-101 and left out of the wall steel; the
    refrigerator's outlet on the frame wall beside its case; the range's just N of the range, behind
    the table and between its top and shelf; the dishwasher's behind it, in the 4" under the counter."""
    import gen_sheets as gs
    import gen_struct as st
    d, m = design, Model(design)
    sm = st.surface_boxes(m)
    assert [(q['tag'], q['run']) for q in sm] == [('10', 'W'), ('1-3', 'W'), ('25', 'W'), ('28', 'S'), ('30', 'S'), ('32', 'WR'), ('14', 'BD')]
    assert not {(q['run'], q['s']) for q in st.boxes(m)} & set(gs.SURFACE_RECEPT)
    fx = {f['kind']: f for f in d.FIXTURES if f['kind'] in ('dw', 'range') or f.get('label') == 'TBL'
          and f['at'][1] == 'W'}
    span = lambda f: (f['at'][2] - f['w'] / 2, f['at'][2] + f['w'] / 2)
    q = {b['tag']: b for b in sm}
    edge = lambda b: (b['s'] - b['w'] / 2, b['s'] + b['w'] / 2)
    # range: N of it, inside the table's width, over its shelf and under its top
    r, t = q['1-3'], fx['worktable']
    assert span(fx['range'])[1] < span(t)[0] < edge(r)[0] and edge(r)[1] < span(t)[1]
    assert t['shelf'] < r['z'] - r['h'] / 2 and r['z'] + r['h'] / 2 < t['h']
    assert span(t)[0] - span(fx['range'])[1] > 0.922 + 0.25                    # 3/4" EMT in the gap
    # dishwasher: behind it, 4" of room; its conduit's gap at the sink takes 1/2" EMT, clear of W3-K
    w = q['10']
    assert span(fx['dw'])[0] < edge(w)[0] and edge(w)[1] < span(fx['dw'])[1] and fx['dw']['gap'] == 4
    assert fx['dw']['d'] == d.KIT_CTR_D == 28 and d.KIT_GAP > 0.706
    assert d.KIT_CTR_S + d.KIT_CTR_W + 0.706 < m.op_s['W3-K'][0]
    # refrigerator: kitchen face of the frame wall, beside the case (not behind it), W of the D4 opening
    at, = [w_ for w_, c, _k in gs.MEP_RECEPT if c == '8']
    assert at == ('part', 'P-KIT-S', gs.REC_REF_S, 'L') and d.FRIDGE['hinge_gap'] > 6
    assert d.FRIDGE['gap'] < at[2] < min(d.FRIDGE['gap'] + d.FRIDGE['case_d'], d.LAUNDRY_DOOR[0] - 3)
    # surface boxes clear of each other, the flush boxes, the openings and the sleeves
    rect = lambda b: (b['s'] - b['w'] / 2, b['s'] + b['w'] / 2, b['z'] - b['h'] / 2, b['z'] + b['h'] / 2)
    other = [(b['run'], rect(b)) for b in st.boxes(m) if b['side'] == 'in'] + \
        [(o.run, (*m.op_s[o.id], o.sill, o.head)) for o in m.openings if o.kind != 'penetration'] + \
        [(h['run'], (h['s'] - h['dia'] / 2, h['s'] + h['dia'] / 2, h['z'] - h['dia'] / 2, h['z'] + h['dia'] / 2))
         for h in st.wall_holes(m)]
    for i, b in enumerate(sm):
        for run, a in other + [(c['run'], rect(c)) for c in sm[i + 1:]]:
            e = rect(b)
            assert run != b['run'] or a[0] >= e[1] or a[1] <= e[0] or a[2] >= e[3] or a[3] <= e[2], (b['tag'], a)
    e101, s301 = _set_text('E-101'), _set_text('S-301')
    for s in ('1-3 SM', '10 SM', '28/n 2G SM', '30 2G SM', 'raceway into the SIDE of the box, not its top',
              '(surface mounted)'):
        assert s in e101, s
    assert 'masonry boxes' not in e101 and 'E-101, SM' in s301
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-9 |' in led and ', CMU2-9)' in log


def test_cmu2_10_hand_cranked_high_windows():
    """CMU2-10: the three high windows are cranked by hand; E-102 keeps a box by the entry, a box under
    each sill and the cable for later motors, and says motors are wanted but not in the contract."""
    import gen_sheets as gs
    a601, e102, e101 = _set_text('A-601'), _set_text('E-102'), _set_text('E-101')
    assert 'Awning, motorized' not in a601 and 'pole eye' in a601 and 'no motors in the contract' in a601
    for s in ('MOTORS LATER, NOT IN CONTRACT', 'WANTED IN FUTURE', 'Do NOT install motors', 'box HW, 1-gang',
              'a box under each sill', '18/4 cable', 'later 24 V supply', 'future window motors', 'no power'):
        assert s in e102, s
    x8 = _set_text('X-8')
    assert '24 V chain motor' in x8 and 'power that is always on' in x8
    assert 'keypad for the' not in e102 and 'window operators' not in e101
    hw = [o for o in Model(design).openings if o.high and o.id != 'RW1']
    assert len(hw) == 3 and all(0 < o.head - o.high - gs.HW_LV_Z < 4 for o in hw)          # just under the sills
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-10 '))
    assert '| Put off |' in row and 'E-102' in row and ', CMU2-10)' in log


def test_cmu2_11_wiremold():
    """CMU2-11: Wiremold 700 raceway and boxes for every surface box but the range's, whose wire is too
    big for it; the raceways fit their gaps and the wires fit them."""
    import gen_sheets as gs
    d = design
    ckt = {w[1:3]: t for w, t, _k in gs.MEP_RECEPT}
    box = {ckt[q]: b for q, (_z, b, _how) in gs.SURFACE_RECEPT.items()}
    assert box == {'10': '5748WH', '28': '5748-2WH', '30': '5748-2WH', '1-3': 'steel', '25': '5748WH', '32': '5748WH', '14': 'cast'}
    # 2-gang boxes exactly where E-101 shows 2-gang receptacles
    for q, (_z, b, _how) in gs.SURFACE_RECEPT.items():
        assert (gs.RECEPT_KIND.get(q) == '2g') == ('-2' in b), q
    # dishwasher: raceway in the 1" gap at the sink; 2" left for the plug behind the machine
    dw, = [f for f in d.FIXTURES if f['kind'] == 'dw']
    assert gs.SM_RACEWAY[0] < d.KIT_GAP and dw['gap'] - gs.SM_BOX['5748WH'][2] > 2
    # to box 28: two hots, 28's switched hot, two neutrals, ground
    n = 2 + (('S', 106) in gs.SWITCHED_RECEPT) + (('S', 30) in gs.SWITCHED_RECEPT) + 2 + 1
    assert n == 6 <= gs.SM_FILL_12
    # window cables: four in one raceway, no more than seven #12 (0.130") take up; boxes under the sills
    assert 4 * gs.HW_LV_OD ** 2 < gs.SM_FILL_12 * 0.130 ** 2 < 4 * 0.18 ** 2
    hw = [o for o in Model(d).openings if o.high and o.id != 'RW1']
    assert all(gs.HW_LV_Z + gs.SM_BOX['5748WH'][1] / 2 < o.head - o.high for o in hw)
    e102 = _set_text('E-102')
    for s in ('0.17" thick at most', 'Wiremold 700, 5748WH boxes', 'no power'):
        assert s in e102, s
    e101 = _set_text('E-101')
    for s in ('Wiremold 700', '700WH', '5748WH', '5748-2WH', 'NOT Wiremold', 'painted to match',
              'Exposed work only', '7 wires at most'):
        assert s in e101, s
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-11 '))
    assert '| Upgrade |' in row and 'E-101' in row and ', CMU2-11)' in log


def test_cmu2_12_limewash_on_bare_block():
    """CMU2-12: limewash on the bare block, no skim coat: the finish face is the block, the bearing wall
    runs up to it, the color and the rules are on A-602, and the EIFS barrier outside is the air seal."""
    import blend_model as bm
    import gen_cmu2
    d, m = design, Model(design)
    assert d.INT_SKIM == 0 and m.t_in == m.t
    ring = gen_cmu2.offset_outline(m, m.t)
    for pid in ('P-LV-BR', 'P-MB-N', 'P-OFF-N', 'P-KIT-S', 'P-WH'):       # ends on the block, not past it
        p = next(q for q in d.PARTITIONS if q.id == pid)
        gap = min(min(gen_cmu2.seg_dist(q, a, b) for a, b in zip(ring, ring[1:] + ring[:1]) if math.dist(a, b) > 1e-6)
                  for q in (p.pts[0], p.pts[-1]))
        assert gap < 0.06, (pid, gap)
    sc = bm.build()
    assert sc.named('Interior limewash B') and not [o for o in sc.objects if 'skim' in o['name'].lower()]
    a602, a301 = _set_text('A-602'), _set_text('A-301')
    for w in ('James Alexander Limewash Paint', 'MONTAGNA ROSSA (LWG031)', 'NO skim coat, filler, primer or sealer',
              'but not in the master bath', 'densifier in the last', 'not splashproof',
              'PAINT SAMPLES', "Owner's OK on each", 'a few loose blocks, before the walls go up',
              '3 x 4 ft high in the water heater alcove, before the heater is set'):
        assert w in a602, w
    for w in ('no skim coat (A-602)', 'liquid AIR and water barrier', 'ONLY air seal'):
        assert w in a301, w
    import fitz
    doc = _built()
    txt = ' '.join(' '.join(p.get_text() for p in doc).split())
    assert not re.search(r'skim coat on|skim on concrete|interior skim', txt)
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    row = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-12 '))
    assert '| Swap |' in row and 'A-602' in row and 'Montagna Rossa' in row and ', CMU2-12)' in log


def test_cmu2_13_w1_double_slider_on_granite():
    """CMU2-13: W1 is an impact double slider centred in the finished wall, standing on a granite counter
    that lies on flat stainless bars; no insect screen, and a removable one if the inspector asks."""
    import blend_model as bm
    import gen_sheets as gs
    d, m = design, Model(design)
    c, w = d.W1_CTR, d.W1_WIN
    env = d.INSUL_T + d.EIFS_T
    assert w['n'] + env == pytest.approx(d.WALL_T - w['n'] - w['frame_d']) == pytest.approx(3.1875)
    assert c['top'] == 41.75 and w['h'] == pytest.approx(37.75)
    o = next(q for q in d.OPENINGS if q.id == 'W1')
    assert o.sill == c['sill'] and o.width <= w['max'][0] and w['h'] <= w['max'][1]
    # 12" of counter past the EIFS on 10" of bar; one bar carries 250 lb on the edge; bolts in the block
    assert -env - c['n'][0] == 12 and -env - c['bar_n'][0] == 10 and c['n'][1] == d.WALL_T + 2
    assert 250 * (0.0 - c['n'][0]) <= 0.9 * 30000 * c['bar_w'] * c['bar_t'] ** 2 / 6
    assert all(1.25 < n < d.WALL_T - 1.25 for n in c['bolts_n']) and c['bar_n'][1] < d.WALL_T
    assert [s - r for r, s in zip((0, *c['bar_s']), (*c['bar_s'], o.width))] == [8, 24, 24, 8]
    # the table under it, its feet turned in, still fits
    assert d.SST60['h'] + d.SST60['splash'][0] + 1.3125 < c['top'] - c['stone']
    row = next(r for r in gs.schedule_rows(m) if r[0] == 'W1')
    assert row[5] == '5\'-3 1/2" x 3\'-1 3/4"'
    sc = bm.build()
    assert sc.named('W1 counter bars') and sc.named('W1 counter slab')
    a302, a601 = _set_text('A-302'), _set_text('A-601')
    for t in ('Wincore 8800 Double Slider (XX)', 'INSECT SCREEN: NONE', 'lifts out by hand, without tools', 'dark granite',
              '1/2" x 4" x 19"', 'frame CENTERED, 3 3/16" each side', 'BARS UNDER THE COUNTER', 'must not bear on it'):
        assert t in a302, t
    for t in ('NO INSECT SCREEN', 'CENTERED in the wall', 'W1: mid-wall', 'No wood bucks'):
        assert t in a601, t
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    line = next(ln for ln in led.splitlines() if ln.startswith('| CMU2-13 '))
    assert '| Swap |' in line and 'A-302' in line and 'granite' in line and ', CMU2-13)' in log


def test_struct_fixes_dec25():
    """Top bars and wall bars end under the 1-1/2" plate; the feeder trench stays outside a 45
    deg line from the bearing footing; the shower trap's pit is clear of the slab edge; the ERV hangs from S2 and P-CLO, under the ceiling."""
    import gen_sheets as gs
    import gen_struct as st
    m = Model(design)
    for run in ('E', 'S', 'N', 'S2'):
        (_t, top), (_b, bot) = st.tie_bars(m, run)
        for (s, z), (_s, z0) in zip(top, bot):
            assert m.tie_top(m.pt(run, s)) - z >= st.PLATE_T + 1.5 + 0.375 + 0.3 and z - z0 > 5
        for q in st.wall_bars(m, run):
            assert q['z1'] <= m.tie_top(m.pt(run, min(max(q['s'], 0), m.geo[run]['L']))) - st.TIE_TOP
    half = design.BEARING_FTG_W / 2
    assert gs.SVC_OFF - half >= 25 + 2 - (gs.SLAB_T + design.BEARING_FTG_D)
    x, y = gs.shower_outlet()
    g = m.geo['NE']                                                # past the NE edge, NT's edge has ended
    assert (x - g['p0'][0]) * g['n'][0] + (y - g['p0'][1]) * g['n'][1] - 6.0 > design.EDGE_W
    f, h = gs.erv_hang_facts(m), design.ERV_HANG
    assert all(f['ceil'](f['face'], s) - h['rail'][1] > 1.5 + 0.5 for s in f['ledger'])       # below the plate
    assert h['rail'][0] > m.cmu_top('S2', f['ledger'][0]) + 2 and h['rail'][0] > m.cmu_top('S2', f['ledger'][1]) + 2
    # 6'-9 1/2" under it, its door in reach through D8; the doubled-back ducts lie on the rails.  The rails
    # are just past the unit's ends (at), so they may come down beside it, over the ports' ducts
    assert h['unit'][0] >= 81 and h['unit'][1] < gs.ERV_UP_Z - 4.0 - 1.0
    assert h['at'][0] + h['t'] / 2 < 0 and h['at'][1] - h['t'] / 2 > 28.625
    s502, m101 = _set_text('S-502'), _set_text('M-101')
    assert 'NON-BEARING WALL HEAD' in s502 and 'WALLS THAT DO NOT CARRY THE ROOF' in s502
    assert 'HANGING THE ERV' in m101 and 'nothing is fastened to the rafters' in m101
    s001 = _set_text('S-001')
    assert '14. Notch beam on wall BD' in s001 and '15. A 3" sleeve, KO11, in the tie beam' in s001
    assert 'KO11 plumbing vent' in _set_text('S-301') and 'KO23' not in _set_text('S-302')     # as S-001 calls them


def _seg3(p1, q1, p2, q2):
    """Shortest distance between two 3-D segments."""
    sub = lambda a, b: [x - y for x, y in zip(a, b)]
    dot = lambda a, b: sum(x * y for x, y in zip(a, b))
    cl = lambda x: max(0.0, min(1.0, x))
    d1, d2, r = sub(q1, p1), sub(q2, p2), sub(p1, p2)
    a, e, f = dot(d1, d1), dot(d2, d2), dot(d2, r)
    if a < 1e-9 and e < 1e-9:
        return math.dist(p1, p2)
    if a < 1e-9:
        s, t = 0.0, cl(f / e)
    else:
        c = dot(d1, r)
        if e < 1e-9:
            s, t = cl(-c / a), 0.0
        else:
            b = dot(d1, d2)
            den = a * e - b * b
            s = cl((b * f - c * e) / den) if den > 1e-9 else 0.0
            t = (b * s + f) / e
            if t < 0:
                s, t = cl(-c / a), 0.0
            elif t > 1:
                s, t = cl((b - c) / a), 1.0
    return math.dist([x + s * y for x, y in zip(p1, d1)], [x + t * y for x, y in zip(p2, d2)])


def _gap3(a, ra, b, rb):
    """Clear distance between two round runs (3-D polylines, radii)."""
    return min(_seg3(p, q, u, v) for p, q in zip(a, a[1:]) for u, v in zip(b, b[1:])) - ra - rb


def test_dec25_erv_doubled_back():
    """M-101 (owner, Dec 25): both hoods stay; the maker's 2'-0" or more of straight duct at every
    port, so the exhaust doubles back over the unit; supply 20 / 10 / 10; a 4" branch and a damper
    for each bath.  Every duct clear of the others, the unit, its rails and chains, the pipes, the
    vents, the walls' top plates and the ceiling."""
    import itertools
    import gen_sheets as gs
    m = Model(design)
    D = {q['id']: q for q in gs.erv_ducts(m)}
    h = design.ERV_HANG
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    # the unit: 28-5/8 x 20-1/2 x 10, ports 12-7/8 apart; L plates at its bottom corners, 31 x
    # 23-3/4 to 25-5/8 (manual, ceiling mount); the chains lean in evenly to clear the S2 ledger
    assert (s1 - s0, it.n1 - it.n0, h['unit'][1] - h['unit'][0]) == (28.625, 20.5, 10.0)
    assert h['port'][1] - h['port'][0] == 12.875 and sum(h['port']) == pytest.approx(it.n0 + it.n1)
    f = gs.erv_hang_facts(m)
    assert h['at'][1] - h['at'][0] == 31 and 23.75 <= h['hang'][1] - h['hang'][0] <= 25.625
    assert sum(h['hang']) == pytest.approx(sum(h['eye'])) == pytest.approx(it.n0 + it.n1)
    assert h['hang'][0] > f['face'] + 0.5 and h['eye'][0] > f['face'] + h['t'] and h['eye'][1] < f['clo'][0] - h['t']
    # straight at each port, to the first elbow
    ell = gs.ERV_ELL
    assert math.dist(*D['EA']['pts'][:2]) - ell >= 24
    assert math.dist(*D['OA']['pts'][-2:]) >= 24 and math.dist(*D['RA']['pts'][:2]) >= 24
    assert math.dist(*D['SA']['pts']) - gs.ERV_TEE >= 24
    # hoods 10'-0" apart (M1506); no flap on the intake
    assert gs.erv_hoods(m)[2] >= 120
    # airflow: in = out, continuous and boost; the baths' minimums (M1507.4)
    for i, tot in ((0, 40), (1, 100)):
        S = [gs.ERV_CFM[k][i] for k in ('SR-1', 'SR-2', 'SR-3')]
        E = [gs.ERV_CFM[k][i] for k in ('EG-1', 'EG-2')]
        assert sum(S) == sum(E) == tot and min(E) >= (20, 50)[i]
    assert [gs.ERV_CFM[k][0] for k in ('SR-2', 'SR-1', 'SR-3')] == [20, 10, 10]
    assert D['EG-1']['dia'] == D['EG-2']['dia'] == 4 and D['EG-1']['pts'][0] == D['EG-2']['pts'][0] == D['RA']['pts'][-1]
    # clear of one another (those that join apart)
    joined = [{'SA', 'SA5'}, {'SA', 'SA4'}, {'SA5', 'SA4'}, {'RA', 'EG-1'}, {'RA', 'EG-2'}, {'EG-1', 'EG-2'}]
    G = lambda a, b, r=0.0: _gap3(a['pts'], a['od'] / 2, b, r)
    for a, b in itertools.combinations(D, 2):
        if {a, b} not in joined:
            assert G(D[a], D[b]['pts'], D[b]['od'] / 2) >= 0.1, (a, b)
    # the unit, rails and chains
    P = lambda s, n, z: (*m.pt('S2', s, n), z)
    chains = [[P(s0 + a, h['hang'][i], h['unit'][0] + h['plate']), P(s0 + a, h['eye'][i], h['rail'][1])]
              for a in h['at'] for i in (0, 1)]
    for k in ('EA',):
        assert gs.ERV_UP_Z - D[k]['od'] / 2 >= max(h['unit'][1] + 0.5, h['rail'][1] + 0.25), k
    for q in D.values():                                         # beside the port ducts
        for c in chains:
            assert G(q, c, 0.25) >= 0.2, q['id']
        for a in h['at']:                                        # the port ducts under the rails
            low = [p[2] + q['od'] / 2 for p in q['pts'] if p[2] < h['rail'][0]]
            if q['id'] in ('OA', 'SA', 'RA'):
                assert max(low) <= h['rail'][0] - 0.25 or q['id'] == 'RA'
    # both outdoor ducts fall toward their hoods
    assert D['OA']['pts'][-1][2] - D['OA']['pts'][0][2] >= 2 and D['EA']['pts'][3][2] > D['EA']['pts'][4][2] + 3
    # water pipes in the bath and P-HB-E walls, the vents
    L, zt = gs.plumb_lines(m), dict(zip('HRC', gs.HBE_PIPE_Z))
    vents = gs.vent_routes(m)
    for q in D.values():
        for k in 'HRC':
            seg = [(*p, zt[k]) for p in (L[k][5:] if k == 'C' else L[k][4:L['n_wall']])]
            assert G(q, seg, design.WATER_OD[k] / 2) >= 0.5, (q['id'], k)
        for k in ('V1', 'V3'):
            assert G(q, vents[k], gs.VENT_OD[k] / 2) >= 0.3, (q['id'], k)
        for a, b in zip(q['pts'], q['pts'][1:]):               # under the ceiling
            for i in range(21):
                p = [x + (y - x) * i / 20 for x, y in zip(a, b)]
                r = q['od'] / 2                                # the ceiling falls 1/7 across the duct's top
                assert m.tie_top(p[:2]) - p[2] - r * math.hypot(1.0, design.ROOF_SLOPE) > 0.45, (q['id'], p)
    # under the top plates of the walls they pass; no stud, header or king stud cut
    g = m.geo['S2']
    sn = lambda p: tuple(sum((p[k] - g['p0'][k]) * g[a][k] for k in (0, 1)) for a in 'un')
    plates = design.HEAD_PLATE + design.WALL_GAP + 3.0
    clo = gs.gf.part_by_id('P-CLO')
    sc = sn(clo.pts[0])[0]
    d7 = [sc + x for x in clo.doors[1]]
    for q, i in ((D['RA'], 3), (D['SA4'], 3)):
        s, n = sn(q['pts'][i])
        s_, n_ = sn(q['pts'][i + 1])
        assert s == pytest.approx(s_) and n < sn(clo.pts[0])[1] - clo.t / 2 and n_ > sn(clo.pts[0])[1] + clo.t / 2
        z = q['pts'][i][2]
        assert z + q['dia'] / 2 <= m.tie_top(m.pt('S2', s, sn(clo.pts[0])[1] - clo.t / 2 + design.PLY_T)) - plates - 0.25
        r = q['dia'] / 2
        assert d7[1] + 3.0 <= s - r if q is D['RA'] else (d7[0] < s - r and s + r <= d7[1])
        assert z - r > 84
    for y, z in ((D['EG-1']['pts'][0][1], gs.ERV_BATH_Z), (D['SA4']['pts'][7][1], gs.ERV_BATH_Z)):
        assert z + 2 <= m.tie_top((design.HB_E_X, y)) - plates - 0.5
        s = y - gs.gf.part_by_id('P-HB-E').pts[0][1]
        assert gs.HBE_STUDS[0][1] <= s - 2 and s + 2 <= gs.HBE_STUDS[1][0]
    assert gs.PHE_SA_Z + 2 <= m.tie_top((design.HALL_X, 99.75)) - plates - 0.5
    t = _set_text('M-101')
    for w in ('SR-1 office 10, SR-2 bedroom 20, SR-3 living 10', 'bird screen, no flap', 'LOWER CLOSET DUCTS', 'UPPER CLOSET DUCTS',
              '28-5/8" x 20-1/2" x 10"', 'VD-4 half bath, VD-5 master bath', 'it goes in before the rails'):
        assert w in t, w


def test_supply_over_the_ceiling():
    """CMU2-34: the bedroom and living room supply runs in one rafter bay, under the foam, not in coves on the E wall.  It clears
    both rafters' pieces and the foam; the registers are in their rooms, clear of the bed and of cove C3; only a block is cut."""
    import gen_furnish as gf
    import gen_sheets as gs
    import gen_struct as st
    d, m = design, Model(design)
    f, q = gs.bay_facts(m), d.ERV_BAY
    a, b = (next(r for r in st.rafters(m) if r['no'] == n) for n in q['no'])
    assert q['no'][1] == q['no'][0] + 1
    for x, w in ((a['x'], 1), (a['xs'], 1), (b['x'], -1), (b['xs'], -1)):
        assert w * (f['x'] - x) - d.RAFTER_W / 2 - q['duct'][0] / 2 >= 1.25
    assert f['up'] == pytest.approx(0.5) and q['small'][1] <= q['cut'][1] <= d.ROOF_LAYERS[1][1] - d.ROOF_FOAM
    assert f['block_l'] - f['cut'][0] > f['block_l'] / 2                           # more than half the block's length stays whole
    # it comes up inside the closet, between S2 and P-CLO, over the end of the round duct
    g, clo = m.geo['S2'], gf.part_by_id('P-CLO')
    n = lambda p: sum((p[k] - g['p0'][k]) * g['n'][k] for k in (0, 1))
    assert n(f['boot']) - 5 > m.t_in and n(f['boot']) + 7 < n(clo.pts[0]) - clo.t / 2
    sa = next(k for k in gs.erv_ducts(m) if k['id'] == 'SA5')['pts']
    assert sa[-1][:2] == pytest.approx(f['boot']) and m.tie_top(f['boot']) - sa[-1][2] - 2.5 > 0.45
    # registers: SR-2 past the foot of the bed, SR-3 between C3 and wall E
    lv = gf.part_by_id('P-LV-BR')
    off = lambda y: abs(y - f['wall']) / math.hypot(1, f['skew'])
    assert f['sr2'][1] < f['wall'] < f['sr3'][1] and off(f['sr2'][1]) - lv.t / 2 > d.KING_BED_L + 2
    assert off(f['sr3'][1]) - lv.t / 2 > d.KIT_COVE_D + 12
    e = m.geo['E']
    assert sum((p - o) * k for p, o, k in zip((f['x'], f['end']), e['p0'], e['n'])) > m.t_in + 12
    t = _set_text('M-101')
    for w in ('SA over the ceiling, between rafters 20 and 21', 'SUPPLY OVER THE CEILING', 'IN BEFORE FOAM AND GYPSUM', '10" x 3-1/4"'):
        assert w in t, w
    assert 'coves' not in t and 'framed opening in the bearing wall' not in t
    s201 = _built()[[no for no, _ in gs.SHEETS].index('S-201')]
    assert len({(round(r.x0), round(r.y0)) for r in s201.search_for('BLOCK CUT FOR A DUCT')}) == 2
    assert 'over P-LV-BR 7-1/4" of 1\'-3"' in _set_text('S-001') and 'Two roof blocks are cut for ducts' in _set_text('S-001')
    # C4 on the living room's E wall; nothing on the bedroom's
    c4 = {k[0]: k for k in gs.cove_runs(m)}['LIVING E']
    assert c4[2] < 0 and c4[3] == gs.living_e_face_s(m)                       # wall to wall since CMU2-36
    assert 'C5' not in _set_text('A-105') and 'ERV COVE' not in _set_text('X-7')


def test_dec25_half_bath_gap_and_boost_timers():
    """Owner, Dec 25: the half bath's air comes in under its door, a 1" gap (no louver); an ERV boost
    timer at each bath's light switch, in its own box, clear of the studs, the plates and blocking."""
    import gen_sheets as gs
    m = Model(design)
    assert gs.D5_GAP == 1.0
    m101, a104, e102 = _set_text('M-101'), _set_text('A-104'), _set_text('E-102')
    assert 'a 1" gap under its leaf, 36 sq in' in m101 and 'louver' not in m101
    assert 'D5: hang the leaf 1" above the finished floor' in a104
    assert e102.count('BOOST') >= 3 and 'FV-SWLV1060' in e102 and 'BOOST, E-102' in m101
    # half bath: no room beside $i $m between the king stud and the cove's stud, so under it
    f, (bw, bh) = gs.cove_facts(), gs.BOOST_BOX
    a, b = f['ro'] + 4.5, design.COVE['bay'][0] - 1.5
    assert b - a < 3.8 + bw and a < design.HB_SWITCH_S - bw / 2 and design.HB_SWITCH_S + bw / 2 < b
    assert 48 - 2.25 - (gs.BOOST_HB_Z + 2.25) >= 0.5 and gs.BOOST_HB_Z - bh / 2 >= 40     # plates 4-1/2"; blocking
    assert gs.BOOST_HB_Z <= 48
    # master bath: beside $j $k, short of the closet front's studs
    t = design.MB_DOOR[1] + 6
    assert gs.BOOST_MB_T - bw / 2 >= t + 1.9 + 0.5 and gs.BOOST_MB_Z == 48
    g = m.geo['S2']
    n = lambda p: sum((p[k] - g['p0'][k]) * g['n'][k] for k in (0, 1))
    mb, clo = gs.gf.part_by_id('P-MB-N'), gs.gf.part_by_id('P-CLO')
    assert n(gs.gf.part_at(mb, gs._mb_leg2_s(gs.BOOST_MB_T))[0]) - bw / 2 > n(clo.pts[-1]) + clo.t / 2 + 1


def test_struct_sheets_say_first_pass():
    """S-001 says that no engineer has designed it and lists what is open; the other S sheets say so
    in the footer and point there; S-101 shows the shower recess and the termite treatment; C-101 leaves the
    drainfield to a certified evaluation; no footer names the architect's set or
    another working paper."""
    import gen_sheets as gs
    for no in ('S-102', 'S-301', 'S-302', 'S-501', 'S-502'):
        t = _set_text(no)
        assert 'First pass for the EOR: S-001.' in t and 'FIRST PASS' not in t, no
    s001 = _set_text('S-001')
    assert 'NOT ENGINEERED YET' in s001 and 'S-001, S-101, S-102, S-201, S-301' in s001
    assert 'nothing here is signed or sealed' in _set_text('G-001')
    s101 = _set_text('S-101')
    assert 'SHOWER RECESS (A-501)' in s101 and 'BATH FLOOR: 3/8" below FF' in s101
    assert 'TERMITE TREATMENT (FBC-R R318)' in s101 and 'before the vapor retarder' in s101
    assert 'NOT SETTLED until an independent certified evaluation' in _set_text('C-101')
    for no in [n for n, _ in gs.SHEETS]:
        t = _set_text(no)
        assert 'changeNotes' not in t and 'cmu2_report' not in t and 'Source: IFP' not in t, no
        assert re_revision(t), no


def re_revision(txt):
    """The revision table has its first row."""
    import re
    return re.search(r'REV DATE DESCRIPTION A \d{4}-\d\d-\d\d \S', txt)


def test_wh_panel_sound_seal():
    """LATER (CMU2-5): P-WH's panel (X-8): two layers with a sound barrier between, gaskets all round,
    in two pieces; GE's 7" of air still in front of the heater; X-6 says why."""
    import gen_sheets as gs
    f = gs.wh_panel_facts()
    assert f['later'] - f['back'] >= design.WH_FRONT_MIN == 7.0
    assert f['outer'][0] < f['open'][0] and f['outer'][1] > f['open'][1]        # laps the jambs
    p = next(q for q in design.PARTITIONS if q.id == 'P-WH')
    assert 30 < design.WH_PANEL_SPLIT < p.panel_h - 30
    x6, x8 = _set_text('X-6'), _set_text('X-8')
    assert 'SOUND SEAL' in x8 and 'gasket' in x8 and 'SOUND SEAL' not in _set_text('A-601')
    assert 'keep the fan noise in the alcove' in x6 and 'X-8' in x6


def test_put_off_projects_on_x_sheets():
    """Owner, 2026-12-26: work put off until after occupancy is on the X sheets.  The permit sheets show what is
    built now or kept ready; only the cover's index names the X sheets."""
    import re
    import gen_sheets as gs
    for no, _t in gs.SHEETS:
        assert no == 'G-001' or not re.search(r'\bX-[1-9]\b', _set_text(no)), no
    for no in ('X-5', 'X-6', 'X-7', 'X-8'):
        t = _set_text(no)
        assert 'not in the contract or the permit set' in t or no == 'X-5', no
        assert 'Reference' in t and 'LATER' in t, no
    assert not [w for w in ('DUCT, EQUIVALENT', 'GE Profile', 'LATER') if w in _set_text('M-103')]


def test_plain_water_heater_now_heat_pump_later():
    """CMU2-2 to CMU2-5: the owner's plain electric heater now; no ducts, no sound seal; the cove,
    the framed openings and the capped line stay ready.  Each change has its own row in both lists."""
    import re
    import blend_model as bm
    import gen_blend as gb
    import gen_hpwh as gh
    import gen_sheets as gs
    m = Model(design)
    wh, = (f for f in design.FIXTURES if f['kind'] == 'wh')
    assert 'owner-supplied' in wh['name'] and 'url' not in wh and wh['at'][1:] == design.WH_AT
    assert wh['w'] <= design.WH_LATER['w'] and wh['h'] <= design.WH_LATER['h']        # the space is kept
    t = {k: _set_text(k) for k in ('M-103', 'A-601', 'P-101', 'P-102', 'E-101', 'X-1')}
    assert 'SUPPLIED BY THE OWNER' in t['M-103'] and 'KEEP CLEAR' in t['M-103']
    assert 'NOT INSTALLED FOR FIRST OCCUPANCY' in _set_text('X-6')
    assert 'OWNER-SUPPLIED' in t['M-103'] and 'ACCESS PANEL' in t['M-103'] and 'ACCESS PANEL' not in t['A-601'] and 'capped' in t['P-102']
    assert 'GeoSpring' not in t['X-1'] + t['A-601'] and '30 A 2P' in t['E-101']
    # the framed openings take the wrapped ducts
    r, (iw, ih), (ew, eh) = gh.routes(m), design.WH_OPEN['intake'], design.WH_OPEN['exhaust']
    assert min(iw, ih) >= design.WH_DUCT['dia'] + 1
    assert ew >= max(r['w'], r['wa']) + 2 * r['ins'] and eh >= max(r['h'], r['ha']) + 2 * r['ins']
    # 3D: the ducts are in a collection no view layer shows; the cove's front is closed
    sc = bm.build()
    later = [o['name'] for o in sc.objects if o['coll'] == bm.LATER]
    assert len(later) == 9 and all(n.startswith(('WH intake', 'WH exhaust')) for n in later), later
    assert all(int(bm.LATER[:2]) in off for off in gb.LAYERS.values())
    log, cd = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('CHANGELOG.md', 'COST-DOWN.md'))
    rows = re.findall(r'^\| (CMU2-\d+) \|', cd, re.M)
    assert rows[:4] == ['CMU2-2', 'CMU2-3', 'CMU2-4', 'CMU2-5'] and all(f', {k})' in log for k in rows)


def test_living_alarm_on_nb():
    """The living room's smoke alarm is on NB (Dec 25): high side of the ceiling; 36" from any mini-split head and ERV
    supply, clear of the open end of the water heater's intake duct.  Its wire comes over the ceiling in one rafter bay to a
    surface box, nothing in the slab, the block or the tie beam (CMU2-32)."""
    import gen_furnish as gf
    import gen_under as gu
    import gen_sheets as gs
    import gen_struct as st
    m = Model(design)
    spec = next(sp for sp, tag in gs.MEP_ALARMS if tag == 'S/CO')
    assert spec == ('run', 'NB', gs.LIVING_ALARM_S)
    (x, y), _n = gs.where(m, spec)
    r = gs.ALARM_DIA / 2
    assert m.geo['B']['p0'][1] - y + r <= 36                                    # the ceiling's high side
    assert gs.living_alarm_to_intake(m) >= 30
    assert not any(b['tag'] == 'alarm' for b in st.boxes(m) + gu.conduits(m))
    q = gs.alarm_drop(m)
    assert q['bay'] == (12, 13) and q['clear'] > 2 and 4 <= q['show'] <= 12           # NFPA 72: top 4" to 12" under the ceiling
    assert gs.SINK_LIGHT_BOX[1] < gs.ALARM_DIA                                        # its base covers the box
    kit = gf.part_by_id('P-KIT-S')
    assert all(not a - 3 < q['riser_s'] < b + 3 for a, b in kit.doors)                 # up a stud bay, not over a door
    ties = [t for *_x, kind, pid, t in st.sill_anchors(m) if kind == 'tie' and pid == 'P-KIT-S']
    assert min(abs(q['riser_s'] - t) for t in ties) > 3
    e103, s001 = _set_text('E-103'), _set_text('S-001')
    assert 'N between rafters 12 and 13 (S-201)' in e103 and 'tie beam: set it before' not in e103
    assert 'seven small conduits' in s001 and 'alarm cable' in s001 and 'smoke alarm box' not in s001


def test_set_labels_do_not_overlap():
    """No two different words print over each other on any page of the built set (ink
    boxes: baseline up 0.70 of the size).  Labels on a slant are not checked."""
    import fitz
    doc = _built()
    bad = []
    for i, page in enumerate(doc):
        words = set()
        for b in page.get_text('rawdict')['blocks']:
            for ln in b.get('lines', ()):
                dx, dy = ln['dir']
                if min(abs(dx), abs(dy)) > 0.02:
                    continue
                for sp in ln['spans']:
                    h, cur = 0.70 * sp['size'], None
                    for ch in sp['chars'] + [None]:
                        if ch is None or ch['c'].isspace():
                            if cur:
                                words.add((cur[0],) + tuple(round(q, 1) for q in cur[1]))
                            cur = None
                            continue
                        (ox, oy), bb = ch['origin'], ch['bbox']
                        r = ((bb[0], oy - h, bb[2], oy) if abs(dx) > 0.5 else
                             (ox - h, bb[1], ox, bb[3]) if dy < 0 else (ox, bb[1], ox + h, bb[3]))
                        cur = [ch['c'], r] if cur is None else [
                            cur[0] + ch['c'], tuple(map(min, cur[1][:2], r[:2])) +
                            tuple(map(max, cur[1][2:], r[2:]))]
        words = sorted(words, key=lambda w: w[1])
        for a, (ta, x0, y0, x1, y1) in enumerate(words):
            for tb_, u0, v0, u1, v1 in words[a + 1:]:
                if u0 >= x1:
                    break
                if v0 >= y1 or v1 <= y0 or (ta == tb_ and abs(x0 - u0) < 3 and abs(y0 - v0) < 3):
                    continue                             # apart, or a label's own halo
                ink = (min(x1, u1) - u0) * (min(y1, v1) - max(y0, v0))
                if ink > 0.08 * min((x1 - x0) * (y1 - y0), (u1 - u0) * (v1 - v0)):
                    bad.append((i + 1, ta, tb_, round(u0), round(v0)))
    doc.close()
    assert not bad, sorted(set(bad))[:20]


def test_living_cove():
    """The cove in the half bath wall: one full stud bay centred between the door's RO and the
    150 deg corner, clear of the door and corner framing; a 10" panel, a 2-gang 27 and J5 in
    their own boxes behind it, an ordinary 27 at 16" under it; the $i $m box clears the studs;
    the tie-down stands at the door's studs, clear of the bay and its cables."""
    import fitz
    import gen_sheets as gs
    import gen_struct as st
    m, c, f = Model(design), design.COVE, gs.cove_facts()
    a, b = c['bay']
    assert b - a == pytest.approx(14.5) and f['rel']((a + b) / 2) == pytest.approx((f['corner'] - f['ro']) / 2)
    assert f['rel'](a) - 1.5 > 4.5 + 3.9                          # jack + 2 kings, then a 2-gang box
    e0 = design.HB_E_X - design.T6 / 2 + design.PLY_T - design.W_IN
    assert b + 1.5 < e0 and a + 7.25 - (f['ro'] - 3.75) <= 24     # bays 16" o.c. or less
    assert f['z_hid'] == (30, 40) and f['z_cove'] == (40.75, 64) and f['depth'] == 6
    sw = f['rel'](design.HB_SWITCH_S)
    assert 4.5 <= sw - 1.95 and sw + 1.95 <= f['rel'](a) - 1.5
    rec = {w[2]: (t, k) for w, t, k in gs.MEP_RECEPT if w[1] == c['part'] and t == '27'}
    assert rec == {gs.COVE_LOW_S: ('27', ''), gs.COVE_REC_S: ('27', '2g')}
    assert f['s'][0] <= gs.COVE_REC_S - gs.COVE_REC_W / 2 and gs.DATA_J5_S + gs.COVE_BOX[0] / 2 <= f['s'][1]
    assert gs.DATA_J5_S - gs.COVE_REC_S > 6
    tie = [s for *_x, k, pid, s in st.sill_anchors(m) if k == 'tie' and pid == c['part'] and f['ro'] < s < b + 2]
    assert len(tie) == 1 and tie[0] + 1.0 < a - 1.5
    doc = _built()
    nos = [no for no, _ in gs.SHEETS]
    txt = {n: ' '.join(doc[nos.index(n)].get_text().replace('\xa0', ' ').replace('\xad', '-').split())
           for n in ('A-403', 'A-104', 'E-101', 'E-103')}
    assert 'WALL NICHE IN THE HALF BATH WALL' in txt['A-403'] and 'removable panel, 10" high' in txt['A-403']
    assert 'A-403' in txt['A-104'] and '27 +16", +35" 2G' in txt['E-101'] and 'J5, J7: wall niche' in txt['E-103']


def test_half_bath_grab_bars():
    """A-401: 28" clear between the side bars; the N one's flanges clear D5's casing and the
    boxes in the living cove, with the cove's 2x10 or the door's studs behind them."""
    import fitz
    import gen_sheets as gs
    c, (bk, z0, z1) = design.COVE, design.COVE['back']
    e = lambda s: (design.HB_E_X - design.T6 / 2) - (design.W_IN + s)      # from the E wall's finish
    n0, n1 = design.HB_BAR_N
    assert 2 * design.HB_TOILET_S - 6 == 28 and n1 - n0 == 18
    assert n1 + 1.5 <= design.HB_DOOR_OFF - 2 and design.HB_BAR_S == (3, 21)
    # the S wall ends beside the notch: the bar's flanges are on it, clear of the rear bar's end and of the corner
    import gen_cmu2
    end = design.HB_E_X - design.T6 / 2 - gen_cmu2.leg_face(gs.gf.part_by_id('P-MB-N'), 1, -1)[0][0]
    assert end == pytest.approx(23.375) and design.HB_BAR_S[1] + 1.5 < end - 0.5 and design.HB_BAR_S[0] - 1.5 >= 1.5
    j5 = e(gs.DATA_J5_S)                                    # a surface box on the 2x10
    rec = e(gs.COVE_REC_S)                                  # in a cutout of it
    assert e(c['bay'][1]) < n0 - 1.5 and n0 + 1.5 < rec - gs.COVE_REC_W / 2 and j5 < n0
    assert z1 - z0 == 9.25 and z0 >= c['z'][0] and z1 <= c['z'][0] + c['panel']
    assert z0 < 34.5 - 1.5 and 34.5 + 1.5 < z1 and gs.cove_facts()['depth_hid'] - bk == 4
    doc = _built()
    pg = doc[[no for no, _ in gs.SHEETS].index('A-401')]
    txt = ' '.join(pg.get_text().replace('\xa0', ' ').replace('\xad', '-').split())
    assert '6 HB: N WALL' in txt and 'N wall alike' not in txt and '18" side bar' in txt
    assert '1\'-5" to each side wall' in txt and '2\'-4" clear between' in txt


def test_dimension_marks_turn_with_the_line():
    """End marks of the room dimensions: 45 deg counterclockwise from their own line."""
    import gen_cmu2
    m = Model(design)
    v = gen_cmu2.Svg(m)
    gen_cmu2.draw_room_dims(v, m)
    marks = {tuple(map(float, q)) for q in re.findall(
        r'<line x1="([-\d.]+)" y1="([-\d.]+)" x2="([-\d.]+)" y2="([-\d.]+)" stroke="'
        + re.escape(gen_cmu2.C_ROOMDIM), '\n'.join(v.out))}
    dims = [(a, b) for _n, _x, a, b in gen_cmu2.room_dims(m)] + [(a, b) for a, b, _h in gen_cmu2.extra_dims(m)]
    skew = 0
    for a, b in dims:
        h = math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))
        skew += min(h % 90, 90 - h % 90) > 5
        for q in (a, b):
            assert any(math.hypot((x0 + x1) / 2 - v.X(q[0]), (y0 + y1) / 2 - v.Y(q[1])) < 0.05
                       and abs((math.degrees(math.atan2(y0 - y1, x1 - x0)) - h - 45 + 90) % 180 - 90) < 0.5
                       for x0, y0, x1, y1 in marks), (a, b)
    assert skew >= 3


def test_floor_area_wording():
    """No sheet says "footprint"; "floor area" is the figure to the outside of the walls."""
    import fitz
    import gen_sheets as gs
    a = f"{Model(design).outline_area(-(design.INSUL_T + design.EIFS_T)) / 144:.1f} SF"
    doc = _built()
    txt = [' '.join(p.get_text().replace('\xa0', ' ').replace('\xad', '-').split()).lower() for p in doc]
    assert not [i + 1 for i, t in enumerate(txt) if 'footprint' in t]
    nos = [no for no, _ in gs.SHEETS]
    for no in ('G-001', 'C-101', 'A-101'):
        t = txt[nos.index(no)]
        assert re.search(r'floor area:? ' + re.escape(a.lower()) + ', to the outside of the walls', t), no


def test_cmu2_6_eifs():
    """CMU2-6: EIFS on 1-1/2" standard EPS, ultra-high-impact mesh to 6' above grade, in
    place of cement stucco on lath.  The skin stays 2" thick, so nothing else moves."""
    import fitz
    import gen_elev
    import gen_section
    import gen_sheets
    assert design.INSUL_T == 1.5 and design.INSUL_T * 3.8 >= 4.0        # R-4 outside a block wall
    assert design.INSUL_T + design.EIFS_T == 2.0 and design.EIFS_HI == 72.0
    m = Model(design)
    flat = lambda doc: ' '.join(' '.join(p.get_text() for p in doc).replace('\xa0', ' ').replace('\xad', '-').split())
    a301 = fitz.open()
    gen_section.write_wall_section(m, a301, '14 OF 26')
    t = flat(a301)
    for s in ('ULTRA-HIGH IMPACT', '6\'-0" above grade', 'HEAVY MESH', 'liquid AIR and water barrier',
              'Finish color to match James Alexander Limewash "Marinia" (LWG028)', 'Owner OKs a 2 x 2 ft sample'):
        assert s in t, s
    import gen_blend
    srgb = [round(255 * (1.055 * c ** (1 / 2.4) - 0.055)) for c in gen_blend.MATERIALS['eifs'][0]]
    assert srgb == [0xC1, 0xC8, 0xC0]                                    # Marinia, in the Blender model too
    a601 = fitz.open()
    gen_sheets.write_schedule(m, a601, '1 OF 1')
    assert 'casing bead' not in flat(a601) and 'bonded to the base coat' in flat(a601)
    for name in ('NORTH', 'SOUTH', 'EAST', 'WEST'):                      # the mesh line on every view
        v, body = gen_elev.view_body(m, name)
        y = v.oy - (design.EIFS_HI - design.FF_GRADE) * v.k
        got = [e for e in body.el if gen_elev.C_MESH in e]
        assert got and all(f'{y:.2f}'.rstrip('0').rstrip('.') in e for e in got), name


def test_cmu2_6_no_cement_stucco_left():
    """No drawing code still calls the outside finish stucco (other than "synthetic stucco")."""
    import glob
    import re
    here = os.path.dirname(os.path.abspath(__file__))
    for fn in glob.glob(os.path.join(here, '*.py')):
        if os.path.basename(fn).startswith('test_'):
            continue
        with open(fn, encoding='utf-8') as fh:
            for i, line in enumerate(fh, 1):
                if re.search('stucco', re.sub(r'synthetic stucco|in place of 1/2" cement|^# stucco on lath', '', line, flags=re.I), re.I):
                    raise AssertionError((os.path.basename(fn), i, line.strip()))


def test_cmu2_18_gutter():
    """CMU2-18 (owner, Dec 26): a gutter on the S, BD and S2 roof edges, all falling to the BD / S2 corner; it stays on the
    fascia; one outlet there, its downspout: test_cmu2_21_downspout_run. CMU2-20: for now its foot turns E onto a splash block; the pipe to
    the bamboo grove, 20' from the S line and away from the drainfield, is put off (X-5)."""
    import blend_model
    import gen_cmu2
    import gen_roof
    import gen_site
    m = Model(design)
    g, q = gen_cmu2.gutter(m), design.GUTTER
    corner = {r: p for r, p, _d in gen_roof.corners(m)}
    assert [math.dist(p, corner[k]) < 1e-6 for p, k in zip(g['pts'], ('R4', 'R5', 'R6', 'R1'))] == [True] * 4
    assert g['lip'][1] == min(g['lip']) and m.tie_top(g['pts'][1]) == min(m.tie_top(p) for p in corner.values())
    s2, bd, s = g['legs']
    assert (s2['id'], bd['id'], s['id']) == ('S2', 'BD', 'S')
    assert s['fall'] == pytest.approx(1 / 8) and s['zb'] > s['za'] and s2['fall'] > 1 and bd['fall'] > 1
    for p, z in zip(g['pts'], g['lip']):                       # on the fascia: under the deck, over the fascia's bottom
        assert m.tie_top(p) + 2 < z - q['h'] and z < m.tie_top(p) + design.ROOF_T
    # 3/8" per ft, asked about, would hang below the fascia
    assert g['lip'][3] - s['L'] / 12 * 3 / 8 - q['h'] < m.tie_top(g['pts'][2])
    (o, z0), *_mid, (w, zg) = g['ds']['path']                 # w: at the S2 / E corner since CMU2-21
    assert z0 > g['lip'][1] - q['h']
    # the foot: water lands 1' or more from the wall (R318.5), going E and out, on a block that stays 5' or more off the S line
    u, out, grade = g['ds']['u'], g['ds']['n'], -design.FF_GRADE
    (tip, zt), dot = g['ds']['foot'], lambda a, b: a[0] * b[0] + a[1] * b[1]
    off = lambda p: dot((p[0] - w[0], p[1] - w[1]), out) + q['gap'] + q['od'] / 2
    assert off(tip) >= 12 and dot((tip[0] - w[0], tip[1] - w[1]), u) < 0 and zg > zt
    assert zt - q['od'] / 2 >= grade + q['foot']['block'][2]
    assert min(map(off, g['ds']['block'])) >= 12 and design.SITE_S_FT * 12 - max(map(off, g['ds']['block'])) > 60
    assert zg + q['od'] / 2 < grade + q['foot']['joint'][0]           # the coupling clears the elbow
    # LATER, the outlet: 20' inside the S line, farther from the drainfield zone than the downspout is
    fx = gen_site.placement_facts(m)
    P, pt = fx['P'], gen_site.SURVEY_PT_FT
    zf = gen_site.zone_facts(m, P)
    zone = [P((c[0] * 12, c[1] * 12)) for c in zf['zone'] + zf['exp']]
    far = [min(math.dist(P(e), c) for c in zone) / pt for e in (g['pipe'][0], g['pipe'][-1])]
    assert far[1] > far[0] >= 15                # storm pipe: 10' if possible; a swale: 15' (62-6.005(1))
    to_s = [abs(gen_site._dist_line(P(e), gen_site.LINE_TOP, gen_site.LINE_BOT)) / pt for e in g['pipe']]
    assert len(to_s) == 3 and to_s[2] == pytest.approx(20, abs=0.05)
    assert math.dist(*g['pipe'][1:]) == pytest.approx(25 * 12) and g['pipe_len'] / 12 < 27
    # 4" round PVC, the buried pipe's size; it starts under the fascia, and the outlet's tail reaches into it
    assert q['ds'] == q['pipe'] == 4 and q['od'] == 4.5 and q['od'] > q['outlet'][0]
    n = g['ds']['n']
    fascia = m.tie_top((o[0] - n[0] * q['out'], o[1] - n[1] * q['out']))        # its bottom, behind the outlet
    assert _mid[0][1] < g['ds']['zp'] < fascia and g['ds']['zp'] + 2 < z0
    a302, a103, a301, c101 = (_set_text(k) for k in ('A-302', 'A-103', 'A-301', 'C-101'))
    for t in ('GUTTER AT THE S EDGE', 'THE DROP, E CORNER', 'AT THE ERV HOOD', 'GUTTER HEIGHTS', '1/8" per ft', 'No copper', 'Splash guards',
              'GUTTER TO DOWNSPOUT', '4" round PVC', 'NDS 9P09', 'no glue'):
        assert t in a302, t
    assert 'GUTTER, falls 1/8" per ft' in a103 and '14: Gutter on the S, BD and S2 edges, A-302' in a301
    for t in ('ROOF WATER', 'Nothing drains toward the drainfield', 'splash block', 'KEEP CLEAR', '18" deep or more'):
        assert t in c101, t
    assert 'pop-up' not in c101 and 'bamboo' not in c101 and 'X-5' not in c101 + a302
    x5 = _set_text('X-5')
    for t in ('Reference only', 'Put off', 'BUILT NOW, READY FOR IT', 'in the bamboo grove', "20'", "25'", 'cleanout'):
        assert t in x5, t
    assert 'rubber coupling' in a302 and 'splash block' in a302
    sc = blend_model.build(m)
    for n in ('Gutter', 'Gutter outlet', 'Downspout', 'Splash block'):
        assert sc.named(n), n
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| Added |' in next(ln for ln in led.splitlines() if ln.startswith('| CMU2-18 ')) and ', CMU2-18)' in log
    assert '| Put off |' in next(ln for ln in led.splitlines() if ln.startswith('| CMU2-20 ')) and ', CMU2-20)' in log


def test_cmu2_21_downspout_run():
    """CMU2-21 (owner, Dec 27): from the outlet at R5 the pipe runs E along S2 under the eave and comes down at the
    S2 / E corner.  It falls all the way, stays under the roof, and passes in front of the ERV exhaust hood with
    1" of air for any hood no bigger than ERV_HOOD (A-302 detail 6)."""
    import blend_model
    import gen_cmu2
    import gen_struct as st
    m, q, h = Model(design), design.GUTTER, design.ERV_HOOD
    ds, run, g2 = gen_cmu2.gutter(m)['ds'], q['run'], m.geo['S2']
    path, env, r = ds['path'], design.INSUL_T + design.EIFS_T, q['od'] / 2
    sn = lambda p: [sum((p[i] - g2['p0'][i]) * g2[k][i] for i in (0, 1)) for k in ('u', 'n')]
    # along: always E, always down, 1/8" per ft or more; two 45 deg jogs; plumb at the corner cell
    pts = [(*sn(p), z) for p, z in path]
    assert len(pts) == 6 and pts[0][:2] == pts[1][:2] and pts[4][:2] == pts[5][:2]
    for a, b in zip(pts[1:4], pts[2:5]):
        L = math.dist(a[:2], b[:2])
        assert b[0] < a[0] and (a[2] - b[2]) / L * 12 == pytest.approx(run['fall']) and run['fall'] >= 1 / 8
    for a, b in ((pts[1], pts[2]), (pts[3], pts[4])):
        assert abs(b[0] - a[0]) == pytest.approx(abs(b[1] - a[1]))
    assert -pts[2][1] - env == pytest.approx(run['off']) == pytest.approx(-pts[3][1] - env)
    assert pts[4][0] == pytest.approx(run['s']) and -pts[4][1] - env - r == pytest.approx(q['gap'])
    # under the eave: within a gutter's lip of the roof edge, and below its underside
    assert run['off'] + r <= design.ROOF_OVERHANG and all(z + r < m.tie_top(p) for p, z in path[1:5])
    # past the hood: 1" behind the pipe; over it there is no room, which is why it stands off the wall
    o = next(o for o in m.openings if o.id == 'ERV-OUT')
    zp = gen_cmu2.downspout_z(m, sum(m.op_s['ERV-OUT']) / 2)
    assert run['off'] - r - h['d'] >= 1.0 and h['w'] >= o.width + 1.5
    assert zp - r < m.pen_z(o) + h['h'] / 2 < zp + r and zp - r > m.pen_z(o) + o.width / 2 - 0.2
    # arms: 48" apart at most, off the hood, each on a grouted cell or in the tie beam
    s = [pts[3][0], *run['brackets'], pts[2][0]]
    assert max(b - a for a, b in zip(s, s[1:])) <= 48 and run['arm'] >= run['off'] + r
    bars = {b['s'] for b in st.wall_bars(m, 'S2')}
    for x in run['brackets']:
        z = gen_cmu2.downspout_z(m, x) - r
        assert x in bars or m.cmu_top('S2', x) <= z - 5, x
        assert abs(x - sum(m.op_s['ERV-OUT']) / 2) > h['w'] / 2 + 2
    assert run['s'] in bars                                    # the drop's straps: the grouted corner cell
    a302, a103, c101 = (_set_text(k) for k in ('A-302', 'A-103', 'C-101'))
    for t in ('GUTTER TO DOWNSPOUT', 'in front of the ERV exhaust hood', '8-3/4"', '1" air', '8 x 8 x 5-1/2"', 'stainless arm'):
        assert t in a302, t
    assert 'dashed: downspout, circle: its drop' in a103 and 'under the S2 eave' in c101
    assert blend_model.build(m).named('Downspout arms')
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-21 |' in led and ', CMU2-21)' in log


def test_cmu2_23_shower_tile_and_high_walls():
    """CMU2-23 (owner, Dec 27): 12 x 24 tile in whole courses to the last one under the head, backer board on
    the frame only; bath paint, not limewash, in the master bath: Ghiaccio over the tile and on the ceiling, Montagna
    Rossa on the block; the barn door wall is plywood; limewash: Ghiaccio on the ceiling and on the block above the coves, plywood matte clear; the names link to the maker."""
    import blend_model as bm
    import fitz
    import gen_sheets as gs
    d, m = design, Model(design)
    t = gs.shower_tile(m)
    import gen_shower
    under = gen_shower.layout(m)['under']
    assert t['courses'] == 7 and 72 < t['top'][0] < t['top'][1] < under
    assert under - t['top'][1] < d.SHOWER_TILE['h'][1]                     # one more course would pass the head
    a602, a401, a501 = (_set_text(n) for n in ('A-602', 'A-401', 'A-501'))
    for w in ('GHIACCIO (Light & Airy whites)', 'BLOCK ABOVE THE COVES', 'PLYWOOD: clear, but P-WH over C1 and T is this white', 'MASTER BATH: NO LIMEWASH', 'Aura Bath & Spa (532)',
              'MONTAGNA ROSSA on the bare block', 'GHIACCIO on the ceiling (mold-resistant gypsum) and in the shower above the tile',
              'NO block filler', 'over the barn door and beside the toilet: plywood', 'both colors on primed block'):
        assert w in a602, w
    assert 'All plywood gets the same matte clear finish' in _set_text('G-002')
    assert 'round the bath sink' not in a602 and 'limewash' not in a401.lower()
    for w in ('12 x 24 rectified', 'stacked', '7 courses', '6\'-10" to 6\'-11" AFF', 'HardieBacker 500', 'BLOCK: no board',
              'SOFT JOINT', 'studs about 3/16" behind the block', 'SHOWER W WALL',
              'bath paint, color GHIACCIO (A-602)', 'plywood to the ceiling'):
        assert w in a401, w
    assert d.LIMEWASH_HIGH['url'] in {q.get('uri') for q in _built()[[n for n, _ in gs.SHEETS].index('A-401')].get_links()}
    assert 'up to the top of the tile' in a501 and 'membrane to 72"' not in a501
    doc, nos = _built(), [n for n, _ in gs.SHEETS]
    uris = lambda n: {q.get('uri') for q in doc[nos.index(n)].get_links()}
    assert {d.LIMEWASH['collection'], d.LIMEWASH['url'], d.LIMEWASH_HIGH['url']} <= uris('A-602')
    assert {d.LIMEWASH['collection'], d.EIFS_COLOR['url']} <= uris('A-301') and d.EIFS_COLOR['url'] in uris('A-602')
    assert 'variant=49860557668628' in d.LIMEWASH_HIGH['url']
    for q in doc[nos.index('A-602')].get_links():                          # each link lies on its own words
        for u, w in ((d.LIMEWASH['url'], 'MONTAGNA|ROSSA'), (d.LIMEWASH_HIGH['url'], 'GHIACCIO')):
            if q.get('uri') == u:
                assert re.search(w, doc[nos.index('A-602')].get_text('text', clip=fitz.Rect(q['from'])))
    sc = bm.build(m)
    high = sc.named('High wall limewash')
    assert {o['name'][19:].split(' joint')[0].split(' pad')[0] for o in high} == {'KITCHEN W', 'LIVING E', 'BEDROOM E', 'N', 'NB', 'B', 'P-WH'}
    assert all(o['mat'] == 'limewash_high' for o in high + sc.named('Roof gypsum ceiling'))
    assert len(sc.named('Shower tile')) == len(sc.named('Shower paint')) == 3
    assert all(o['mat'] == 'limewash_high' for o in sc.named('Shower paint'))
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-23 |' in led and ', CMU2-23)' in log


def test_cover_code_summary():
    """G-001 carries what the City's checklist for new houses (April 21, 2026) wants on the first page."""
    import gen_cmu2
    import gen_sheets as gs
    m = Model(design)
    q = dict(gs.code_summary(m))
    inside = m.outline_area(m.t) / 144
    assert q['Occupant load'].startswith(f'{inside:.0f} SF / 200 = {math.ceil(inside / 200)} people')
    # the volume, checked by adding up 2" squares under the sloped ceiling
    ring = gen_cmu2.offset_outline(m, m.t)
    xs, ys = zip(*ring)

    def hit(x, y):
        n = False
        for (x0, y0), (x1, y1) in zip(ring, ring[1:] + ring[:1]):
            if (y0 > y) != (y1 > y) and x < x0 + (y - y0) * (x1 - x0) / (y1 - y0):
                n = not n
        return n
    vol = sum(m.tie_top((x, y)) * 4 / 1728 for x in range(int(min(xs)) - 1, int(max(xs)) + 2, 2)
              for y in range(int(min(ys)) - 1, int(max(ys)) + 2, 2) if hit(x, y))
    said = float(q['Conditioned space'].split(';')[1].split('cu')[0].replace(',', ''))
    assert abs(said / vol - 1) < 0.01, (said, vol)
    enclosed, open_ = (float(q[k].split()[0]) for k in ('Enclosed area', 'Unenclosed area'))
    assert abs(enclosed + open_ - 1143.6) < 0.2                          # the roof's area on A-103
    g = _set_text('G-001').replace('\u037e', ';')          # how the font's semicolon reads back
    for k, v in q.items():
        assert k in g and v in g, (k, v)


def test_set_cut_into_the_citys_pdfs():
    """The architectural, structural and site PDFs hold every numbered sheet once, as in the set; the X
    sheets are in the reference PDF and nowhere else (owner, 2026-12-26)."""
    import fitz
    import gen_sheets as gs
    import titleblock as tb
    out = os.path.join(HERE, 'out')
    whole = fitz.open(os.path.join(out, tb.SET_NAME))
    assert len(whole) == len(gs.SHEETS)
    ref = fitz.open(os.path.join(out, 'cmu2_reference_ansic.pdf'))
    assert len(ref) == len(gs.SUPPLEMENTS) == 10
    for pg, (no, _t) in zip(ref, gs.SUPPLEMENTS):
        assert no in pg.get_text().replace('\xad', '-') and 'Reference' in pg.get_text(), no
    pages = {no: whole[i].get_text() for i, (no, _t) in enumerate(gs.SHEETS)}
    seen = []
    for name, letters in gs.PARTS:
        doc = fitz.open(os.path.join(out, tb.PART_NAME.format(name)))
        nos = [no for no in pages if no[0] in letters]
        assert [pg.get_text() for pg in doc] == [pages[no] for no in nos], name
        seen += nos
    assert sorted(seen) == sorted(pages)
    first = lambda name: fitz.open(os.path.join(out, tb.PART_NAME.format(name)))[0].get_text().replace('\xad', '-').replace('\xa0', ' ')
    assert 'COVER SHEET' in first('architectural')
    s = first('structural')                       # its own index and code analysis
    assert 'STRUCTURAL SHEETS' in s and 'BUILDING CODE ANALYSIS' in s and 'C&C pressures, roof' in s
    assert all(no in s for no in pages if no[0] == 'S')


def test_sheet_review_section_5():
    """The small errors of the sheet review (owner, 2026-12-27): names that appear on no sheet, pointers to
    the old set, and wording nobody can price are gone; what was missing is placed."""
    import re
    import gen_sheets as gs
    import gen_struct as st
    m = Model(design)
    t = {no: _set_text(no) for no, _ in gs.SHEETS}
    for no, s in t.items():
        for w in ('C_SE', 'C_WHW', 'C_NB', '(strip a', '(strip b', 'strip e;', 'nstrip b;', 'TBD.', 'size TBD', 'click a', 'if glazed',
                  'no sheet shows', 'if it can', 'Still to place', 'on a web', 'red = cuts', '(clears)', 'A300', 'IFP S',
                  'from the units chosen', '11x17 sheet', 'from A-102'):
            assert w not in s, (no, w)
        assert no == 'G-001' or 'IFP' not in s, no
        assert 'First issue' in s and not re.search(r'(?<![A-Z-])[SED]-[1-5](?![0-9])', s), no
    # one name for each thing: inside walls on the door plan, all that the sheets name
    named = set(re.findall(r'P-[A-Z]{2,4}(?:-[A-Z]{1,2})?(?![A-Z0-9-])', ' '.join(t.values())))
    assert {n for n, _s in gs.WALL_NAMES} >= {n for n in named if n in {p.id for p in design.PARTITIONS}} - {'P-KIT-W'}
    assert all(n in t['A-104'] for n, _s in gs.WALL_NAMES) and 'A-104' in t['G-001']
    assert 'K1, K2, K4, K17' in t['A-102'] and 'From K19' in t['A-103']
    # hood, pump, emergency disconnect, surge protector
    ckt = {r[0]: r[1] for r in gs.CIRCUITS}
    assert 'hood' in ckt['25'] and 'pump' in ckt['32'] and 'Surge' in ckt['29-31']
    assert 'EMERGENCY DISCONNECT' in t['E-101'] and '40 spaces' in t['E-101']
    a = design.HOOD_DUCT['s']
    assert gs.REC_HOOD_S + gs.SM_BOX['5748WH'][0] / 2 < a - 3.4 and a - gs.REC_HOOD_S < 5.5      # beside the 6" duct
    # its 30" of working space: clear of the outdoor units; the box itself clear of the window
    assert gs.EMERG_S + 15 < min(q[2] for q in gs.odus(m)) - 12
    assert gs.EMERG_S + gs.EMERG_W / 2 < m.op_s['W2-LV'][0]
    # the feeder outdoors runs past the units' pads
    assert gs.EMERG_OFF > gs.ODU_STANDOFF + gs.ODU_D + 2
    # every hole in the walls stands in a cell or in the tie beam, and every box has a wire path
    assert all('web' not in st.hole_status(m, h)[1] for h in st.wall_holes(m))
    assert all(st.wire_from(q) in ('slab', 'cove', 'soffit', 'P-WH', 'switches') for q in st.boxes(m))
    assert 'WIRE' in t['S-301'] and 'WIRE' in t['S-302'] and 'DP' in t['A-601']
    assert 'on pads' in t['C-101'] and 'on a pad' in t['M-102']


def test_entry_door_approval_and_door_paint():
    """D1's rough opening takes the widest frame of FL15209.3 with its shims and no more; both outside doors get the
    Blu Notte color in a washable enamel, not limewash (owner, 2026-12-27)."""
    m = Model(design)
    e, p = design.ENTRY_DOOR, design.DOOR_PAINT
    r0, r1 = m.ro_s['D1']
    assert r1 - r0 == pytest.approx(e['frame'] + 2 * e['shim'])
    t = _set_text('A-601')
    for w in (e['approval'], '+60 / -65 psf', 'Paint of D1 and D2-OE: A-602'):
        assert w in t, w
    t = _set_text('A-602')
    for w in ('NOT LIMEWASH', 'BLU NOTTE', 'Emerald Urethane', 'washable', p['primer']):
        assert w in t, w


def test_office_door_three_quarter_lite():
    """D2-OE: fixed 3/4 lite glass (owner, 2026-12-27) on the schedule, the elevations and the model; D1 stays solid."""
    import blend_model
    import gen_sheets as gs
    m = Model(design)
    ops = {o.id: o for o in m.openings}
    assert set(design.DOOR_LITE) == {'D2-OE'} and gs.door_lite(ops['D1'], *m.ro_s['D1']) is None
    o, (r0, r1) = ops['D2-OE'], m.ro_s['D2-OE']
    a, b, z0, z1 = gs.door_lite(o, r0, r1)
    assert (a + b) / 2 == pytest.approx((r0 + r1) / 2) and (o.leaf - (b - a)) / 2 >= 5.5       # room for the lock
    assert z0 >= 18 and 80 - z1 >= 5.5 and 0.5 < (z1 - z0) / 80 < 0.8
    t = _set_text('A-601')
    assert '3/4 LITE' in t and 'R308.4.1' in t and t.count('solid slab, no glass') == 1
    obs = {q['name']: q for q in blend_model.build(m).objects}
    g, w = obs['Door D2-OE glass'], obs['Door D2-OE']
    assert g['origin'] == w['origin'] and g['rot'] == w['rot'] and 'Door D1 glass' not in obs
    for i in range(3):                                      # the glass lies inside the leaf
        lo, hi = (f(v[i] for v in w['verts']) for f in (min, max))
        assert all(lo - 1e-6 <= v[i] <= hi + 1e-6 for v in g['verts'])


def test_a105_coves_ledges_soffits():
    """A-105: every cove, ledge and soffit once, with its size; each holds what the pipe, line set and duct sheets
    put in it; the other sheets point there and give no sizes of their own."""
    import gen_coves as gc
    import gen_sheets as gs
    m = Model(design)
    assert min(gc.checks(m).values()) >= 0, gc.checks(m)
    rows = gc.rows(m)
    assert [r[0] for r in rows] == ['C1', 'C2', 'C3', 'C4', 'T', 'LG1', 'LG2', 'F1', 'F2', 'F3']
    assert [r[0] for r in rows if r[0] != 'T'] == [k.replace('L', 'LG') for k in gc.shapes(m)]      # the trim is no box
    size = {r[0]: r[3] for r in rows}
    assert size['C1'] == '18" x 12"' and size['C2'] == '12" x 1\'-1"' and size['C3'] == '12" x 1\'-1" to 2\'-2"' and size['C4'] == '12" x 12"'
    # in plan, each duct and vent runs inside its box
    import gen_cmu2
    inside = lambda tag, p: gen_cmu2.inside_ring(p, gc.shapes(m)[tag])
    q = {k['id']: k['pts'] for k in gs.erv_ducts(m)}
    v1 = gs.vent_routes(m)['V1']
    assert inside('F2', q['EG-1'][-1][:2]) and inside('F3', q['EG-2'][1][:2])
    sa = q['SA4']
    assert inside('F1', sa[-5][:2]) and all(inside('F2', p[:2]) for p in sa[-3:-1])
    assert inside('L2', ((v1[3][0] + v1[4][0]) / 2, 132.0)) and inside('L1', (170.0, v1[4][1]))
    t = _set_text('A-105')
    for w in ('C1 KITCHEN, W WALL', 'F2 HALF BATH SOFFIT', 'WALLS ONLY', 'Bottom and front SCREWED ON', 'KEEP CLEAR', 'G-002'):
        assert w in t, w
    assert all(r[3] in t for r in rows)
    for no in ('P-101', 'M-101', 'M-102', 'M-103', 'E-102'):
        assert 'A-105' in _set_text(no), no
    assert '7 1/2"' not in _set_text('P-101') and '7-1/2"' not in _set_text('P-101') and 'COVE DETAILS' not in _set_text('E-102')


def test_a403_stud_bays():
    """A-403: both stud walls that carry every trade and the living room cove, and no other sheet draws them."""
    import gen_sheets as gs
    t = _set_text('A-403')
    for w in ('P-HALL-E STUD BAYS', 'P-HB-E STUD BAYS', 'WALL NICHE IN THE HALF BATH WALL', 'BLOCKING IN THESE WALLS'):
        assert w in t, w
        assert not [no for no, _ in gs.SHEETS if no not in ('A-403', 'G-001') and w in _set_text(no)], w
    for no in ('A-104', 'A-401', 'E-101', 'E-103', 'M-101', 'M-102', 'P-102'):
        assert 'A-403' in _set_text(no), no


def test_no_torn_notes():
    """No note that starts in the title strip goes on elsewhere on these sheets (the sheet review)."""
    for no in ('M-101', 'M-102', 'A-401', 'E-103', 'E-102'):
        assert '(cont.)' not in _set_text(no), no


def test_building_drain_over_the_bottom_bars():
    """R10 of the sheet review: the 3" main falls 1/8" per ft, the least 704.1 allows, and leaves through the slab
    edge between its top and bottom bars; no deeper edge; the kitchen drain passes over the footing's bottom bars."""
    import gen_sheets as gs
    import gen_struct as st
    m = Model(design)
    assert gs.DWV_MAIN_SLOPE == 0.125 and gs.DWV_SLOPE == 0.25
    ko = {h['what']: h for h in st.foundation_kos(m)}
    k = ko['3" building drain']
    assert k['z'] - k['dia'] / 2 - st.EDGE_BAR_Z >= 1.5 and st.EDGE_TOP_Z - (k['z'] + k['dia'] / 2) >= 1.5
    q = ko['kitchen drain, 2"']
    low = gs.SLAB_T + design.BEARING_FTG_D + st.KO6_DEEP
    assert q['z'] - 1.75 - (-low + 3.3) >= 1.5
    p102, s501, s001 = _set_text('P-102'), _set_text('S-501'), _set_text('S-001')
    assert '41 ft at 1/8"/ft' in p102 and '3" carries 36 at 1/8"/ft' in p102 and '~15" at the S wall' in p102
    assert 'DRAIN DEPTH' not in s501 and 'deeper part' not in s001 and 'or outside the slab' not in s001


def test_true_north_is_the_surveys():
    """The north arrow on C-101 is the survey's own; G-001 gives the angle to plan north, once."""
    import fitz
    import gen_sheets as gs
    import gen_site
    import numpy as np
    pg, z = fitz.open(gen_site.SURVEY)[0], 4
    clip = fitz.Rect(175, 595, 345, 695)
    px = pg.get_pixmap(clip=clip, matrix=fitz.Matrix(z, z), colorspace=fitz.csGRAY)
    a = np.frombuffer(px.samples, dtype=np.uint8).reshape(px.h, px.stride)[:, :px.w]
    ys, xs = np.where(a < 128)
    for (x, y), i in zip(gen_site.SURVEY_NORTH, (xs.argmax(), xs.argmin())):
        assert math.dist((x, y), (clip.x0 + xs[i] / z, clip.y0 + ys[i] / z)) < 1.0
    t = gen_site.true_north(Model(design))
    assert 11 < t < 12
    assert f'about {round(t)} degrees clockwise' in _set_text('G-001') and '64.7%' in _set_text('G-001')
    for no, _t in gs.SHEETS[1:]:
        assert '64.7%' not in _set_text(no) and 'true north' not in _set_text(no).lower(), no


def test_every_trade_has_the_hole_rules():
    """R11 to R15 of the sheet review: the rules that cost most when missed are on each trade's own sheet; the shower
    sheet gives one answer, C-101 no drainfield sizes, and only S-001 the wind and the soil."""
    for no in ('P-101', 'P-102', 'M-101', 'M-102', 'E-101'):
        t = _set_text(no)
        assert 'Never drill the tie beam, a lintel or a grouted cell' in t and 'to the air barrier (G-003)' in t, no
    for no in ('M-102', 'E-101'):
        assert 'fasten to the block, never to the EIFS' in _set_text(no), no
    for no in ('P-101', 'E-101', 'E-102'):
        assert 'plywood goes on after the rough inspections (G-002)' in _set_text(no), no
    assert 'A-501' in _set_text('P-102') and 'P-103' in _set_text('P-102')
    a501, c101 = _set_text('A-501'), _set_text('C-101')
    assert 'No glass panel' in a501 and 'Options' not in a501 and 'HOW FAR' not in a501 and '(cont.)' not in a501
    assert 'DRAINFIELD SF' not in c101 and 'ATU' not in c101
    for no in ('G-001', 'C-101'):
        assert 'Vult' not in _set_text(no) and '1,500 psf' not in _set_text(no), no
    assert '1,500 psf' in _set_text('S-001')


def test_placement_by_the_stakes_and_not_final():
    """Owner, 2026-12-28: placed by the tapes from the corner stakes (13'-0" the day before); no protected tree removed; the drains may change until the
    drainfield's base level is set (C-101, P-102, P-104); every appliance and fixture is an example."""
    c101 = _set_text('C-101')
    assert "12.8' / 12.8'" in c101 and "23.8'" in c101 and 'from the corner stakes to the S fence, ST1, ST2, ST4 and ST5' in c101 and 'No protected tree is removed' in c101
    assert 'until the drainfield\'s base level is set' in c101 and 'until the drainfield\'s base level is set' in _set_text('P-102')
    g001, g002 = _set_text('G-001'), _set_text('G-002')
    assert 'examples of choices that work' in g001 and "NEEDS THE OWNER'S APPROVAL" in g001 and 'Equivalents are welcome' in g002


def test_c102_trees_by_the_owners_tapes():
    """C-102 (owner, 2026-12-28): each tree meets its tapes, measured to the outside of the trunk; the big cedar also the
    older tape to the W line; the small cedar is E of the E wall."""
    import gen_site
    import gen_stakes
    import gen_trees as gt
    m = Model(design)
    f, st = gt.tree_facts(m), gen_stakes.stakes(m, -(design.INSUL_T + design.EIFS_T))
    assert list(f) == ['T1', 'T2', 'T3', 'T6']             # T1 to T3 first: gen_options and gen_septic count on it
    for k, t in f.items():
        assert len(t['tapes']) == 2
        for sid, L in t['tapes'].items():
            assert math.dist([c / 12 for c in st[sid]], t['q']) - t['r'] == pytest.approx(L, abs=0.02), (k, sid)
    assert f['T1']['to_w'] == pytest.approx(6.5, abs=0.15)
    # T6 stays: no digging, with 2' of working room, where its roots hold it up; 6 trunk diameters or more from its middle
    t6 = f['T6']
    assert set(gt.HOLD) == {'T6'} and t6['hold'] + t6['r'] >= 6 * t6['dbh'] / 12 and t6['to_dig'] - 2 > t6['hold'] + 3
    e = m.geo['E']
    out = lambda q: -((q[0] * 12 - e['p0'][0]) * e['n'][0] + (q[1] * 12 - e['p0'][1]) * e['n'][1])
    assert out(f['T3']['q']) > 0
    # no trunk in the septic areas or on the strip kept for the later pipe
    import gen_cmu2
    pipe = [[c / 12 for c in p] for p in gen_cmu2.gutter(m)['pipe']]
    for k, t in f.items():
        assert t['to_septic'] > 10, k
        assert min(gen_site._seg_dist(t['q'], a, b) for a, b in zip(pipe, pipe[1:])) - t['r'] > design.GUTTER['keep'] / 24, k
    c102 = _set_text('C-102')
    for t in ('TREE PLAN', 'T3 AND THE LATER DRAIN PIPE', "29'-1\"", "20'-1\"", "12'-3 1/2\"", "30'-2 1/2\"", "14'-8\"", "25'-2\"", "16'-7\"", "21'-8\"", "17'-8\"", 'Red maple', 'Chinese tallow', 'T1 and T6 stay', 'T6: NO DIGGING IN THE RED CIRCLE', 'rule of thumb'):
        assert t in c102, t
    assert 'C-102' in _set_text('C-101')


def test_x9_septic_layout_meets_the_rules():
    """X-9 (owner, 2026-12-28): 200 gpd by gravity, a concrete tank, chambers credited with more than their trench floor,
    trenches of equal length, away from the big cedar.  The least distances are 62-6.005, .008 and .014 F.A.C."""
    import gen_cmu2
    import gen_septic as s
    import gen_site
    m = Model(design)
    f = s.layout(m)
    q, e = f['dist'], 0.01
    assert gen_site.SEPTIC_FLOW_GPD == 200 and f['need'] == pytest.approx(250)
    assert f['sf'] >= f['need'] and f['sf'] > f['floor_sf'] and f['open'] >= f['open_need'] == pytest.approx(375)
    assert len({round(math.dist(R[0], R[1]), 6) for R in f['tr'].values()}) == 1 and len(f['tr']) == s.TRENCHES
    assert s.TW <= 3.0 and f['L'] <= 100
    assert min(q[k] for k in ('s', 'w', 'bldg', 'tank_bldg', 'tank_s')) >= 5.0 - e
    assert q['trench'] >= 2.0 - e and q['tank_trench'] >= 1.5 - e and q['palm'] >= 0 and q['palm_pipe'] >= 0
    assert q['cedar'] > 25.146 and q['cedar_tank'] > q['cedar'] and q['oak'] > 0
    share = s._zone_share(f)
    assert all(f['roots'][c] < 100 * z for c, z in zip(s.CIRCLES, share)) and max(f['roots'].values()) < 6
    # no trench under the notch slab
    from matplotlib.path import Path
    fr = f['fr']
    slab = next(Path([(a / 12, b / 12) for a, b in z['pts']]) for z in gen_cmu2.door_slabs(m) if z['name'] == 'NOTCH')
    plan = lambda p: tuple(fr['o'][i] + p[0] * fr['uS'][i] + p[1] * fr['nS'][i] for i in (0, 1))
    assert not any(slab.contains_point(plan(p)) for R in [*f['tr'].values(), f['tank']] for p in s._edge(R))
    # by gravity: always down, 6" of soil over the chambers, the floor 30" down at most, the water 24" under it
    v = f['lv']
    assert v['co'] < v['tank_in'] < v['tank_out'] < v['header'] < v['floor'] <= 30
    assert v['floor'] - s.CH['h'] >= 6 - e and v['water'] == pytest.approx(v['floor'] + 24)
    assert v['water'] > s.SEEN[0]                           # so the sheet has to say it is not settled
    x9 = _set_text('X-9')
    for t in ('NOT SETTLED', 'THE OWNER DECIDES', 'Not in the permit set', '3\'-5 1/2"', '274 SF', '143%', '900 GAL TANK', '6-1/2" too high'):
        assert t in x9, t



def test_x10_tank_at_the_office_wall():
    """X-10 (owner, 2026-12-28): the tank along the office's S wall with the house 2'-0" E and 6" N, low chambers under a small
    mound.  Same least distances as X-9; the design's own placement does not move."""
    import gen_cmu2
    import gen_septic as s
    import gen_site
    m = Model(design)
    f, b = s.layout(m, alt=True), s.layout(m)
    q, v, e, F = f['dist'], f['lv'], 0.01, gen_site.SURVEY_PT_FT
    assert f['sf'] >= f['need'] == pytest.approx(250) and f['open'] >= f['open_need']
    assert min(q[k] for k in ('s', 'w', 'bldg', 'tank_bldg', 'tank_s')) >= 5.0 - e
    assert q['trench'] >= 2.0 - e and q['tank_trench'] >= 1.5 - e and q['palm'] >= 0 and q['palm_pipe'] >= 0 and q['tank_palm'] > 0.5
    assert q['cedar'] > 25.146 and q['cedar_tank'] > 25.146 and q['pit_cedar'] > 0 and q['oak'] > 0
    # the tank stands square to the office wall
    t = f['tank']
    assert math.dist(t[0], t[1]) == pytest.approx(8) and math.dist(t[1], t[2]) == pytest.approx(5.5)
    # the house moved, not turned; the other sheets' did not
    P0, P1 = gen_site.Placement(m), f['P']
    d_ = [(P1(p)[0] - P0(p)[0], P1(p)[1] - P0(p)[1]) for p in P0.ring()]
    assert all(math.dist(a, d_[0]) < 1e-6 for a in d_) and math.hypot(*d_[0]) / F == pytest.approx(math.hypot(2, 0.5))
    assert b['bldg'] == s.layout(m)['bldg']
    to_s = min(abs(gen_site._dist_line(P1(p), gen_site.LINE_TOP, gen_site.LINE_BOT)) for p in P1.ring()) / F
    assert to_s == pytest.approx(design.SITE_S_FT + 0.5)
    # no tank or trench under the notch slab
    from matplotlib.path import Path
    fr = f['fr']
    slab = next(Path([(x / 12, y / 12) for x, y in z['pts']]) for z in gen_cmu2.door_slabs(m) if z['name'] == 'NOTCH')
    plan = lambda p: tuple(fr['o'][i] + p[0] * fr['uS'][i] + p[1] * fr['nS'][i] for i in (0, 1))
    assert not any(slab.contains_point(plan(p)) for R in [*f['tr'].values(), f['tank']] for p in s._edge(R))
    # always down; 6" over the chambers with the mound, which is small; their tops below the ground
    assert v['co'] < v['tank_in'] < v['tank_out'] < v['header'] < v['floor']
    assert v['floor'] + v['mound'] - s.LP['h'] == pytest.approx(6) and 0 < v['mound'] < 3 and v['floor'] > s.LP['h']
    assert v['water'] == pytest.approx(v['floor'] + 24) and v['header'] < b['lv']['header'] - 1
    assert v['water'] > s.SEEN[0]                           # so the sheet has to say it is still short
    x = _set_text('X-10')
    for t in ('NOT DECIDED', 'Not in the permit set', '265 SF', '249.6 SF', '900 GAL TANK', '2" mound', '1" too high', '4" inlet, 2" up'):
        assert t in x, t


def test_p104_under_the_slab():
    """P-104: every under-slab riser with its place and level.  The risers stand inside their walls, the drain falls all
    the way, the levels agree with S-102's, and the water lines' crossing is stated."""
    import gen_furnish as gf
    import gen_sheets as gs
    import gen_struct as st
    import gen_under as un
    m = Model(design)
    dr, ot = un.drain_points(m), un.other_points(m)
    p = {q[0]: q[3] for q in dr} | {q[0]: q[2] for q in ot}
    z = {q[0]: q[4] for q in dr}
    for no, wall in (('9', 'P-MB-N'), ('WP3', 'P-MB-N'), ('WP2', 'P-MB-N'), ('14', 'P-HALL-E'), ('DP3', 'P-HB-E'), ('FP3', 'P-LV-BR')):
        w = gf.part_by_id(wall)
        assert min(gen_cmu2_seg(p[no], a, b) for a, b in zip(w.pts, w.pts[1:])) < 2.75 - 0.4, (no, wall)
    main = [z[k] for k in ('1', '2', '5', '6', '7', '13', '15', '17', '18', '19')]
    assert main == sorted(main) and main[0] == gs.DWV_INV0
    for a, b in (('3', '4'), ('8', '9'), ('9', '10'), ('11', '12'), ('12', '13'), ('16', '17')):
        assert z[a] < z[b], (a, b)
    f = gs.dwv_facts(m)
    assert z['18'] == pytest.approx(f['inv_out'], abs=0.05)
    ko = {h['what']: h for h in st.foundation_kos(m)}
    assert ko['3" building drain']['z'] == pytest.approx(-(z['18'] - un.R3), abs=0.1)
    assert 3 <= un.crossing(m) < 4
    t = _set_text('P-104').replace('\u037e', ';')             # the font's semicolon reads back as its Greek twin
    assert 'NOT FINAL' in t and 'LAY NO DRAIN AND POUR NO SLAB BEFORE THE OWNER CONFIRMS' in t and "over it there are only 3\" below the slab" in t
    assert all(q[1] in t for q in dr) and all(q[1] in t for q in ot)


def gen_cmu2_seg(p, a, b):
    import gen_cmu2
    return gen_cmu2.seg_dist(p, a, b)


def test_blend_inside_finishes_follow_the_design():
    """The paint is on every block as laid, with its joints set back; white from the coves' tops up; the coves stand
    where A-105 has them; every part has a material."""
    import blend_finish as bf
    import blend_model as bm
    import gen_blend
    import gen_coves
    import gen_cmu2
    import gen_sheets as gs
    sc = bm.build()
    m = sc.m
    assert {o['mat'] for o in sc.objects} <= set(gen_blend.MATERIALS)
    e = next(q for q in bm.spans(m) if getattr(q, 'name', '') == 'E')
    got, top, _hard = bf.patches(sc, e)
    area = lambda k: sum(bm.poly_area(p) for p in got[k])
    whole = bm.extrude(e.band, m.t, m.t + 1.0, lambda s: [(0.0, bm.TOP)], holes=e.ops, plane=m.tie_top).volume()
    assert sum(map(area, got)) == pytest.approx(whole, rel=0.01)         # no gaps, nothing twice
    assert 0.03 < area('joint') / area('pad') < 0.09                     # 3/8" joints round 8 x 16 blocks
    # the bath is painted, not limewashed (CMU2-23)
    names = [o['name'] for o in sc.objects]
    assert not [n for n in names if n.startswith(('Interior limewash BD', 'Interior limewash NE'))]
    assert {'Interior bath paint BD', 'Interior bath paint NE', 'Interior bath paint S2', 'Interior limewash S2'} <= set(names)
    lo, hi = design.LEVEL_COVE
    for room in ('LIVING E', 'KITCHEN W'):                                # white down to the level coves' tops (CMU2-36)
        assert min(v[2] for v in sc.named(f'High wall limewash {room}')[0]['verts']) == pytest.approx(hi, abs=0.2), room
    for v in sc.named('High wall limewash BEDROOM E')[0]['verts']:
        assert v[2] >= m.tie_top(v[:2]) - gs.STRIP_DROP - 0.2
    ring = gen_coves.shapes(m)
    for tag in ('C2', 'C3', 'C4'):
        vs = sc.named(f'Cove {tag}')[0]['verts']
        for p in ring[tag]:
            z = sorted(v[2] for v in vs if math.dist(v[:2], p) < 1e-3)
            assert z == pytest.approx([lo, hi] if tag == 'C4' else [hi, m.tie_top(p)]), tag
    zs = [v[2] for v in sc.named('WH duct cove')[0]['verts']]
    assert (min(zs), max(zs)) == pytest.approx((lo, hi))


def test_cmu2_36_level_coves():
    """CMU2-36 (owner, 2026-12-31): the coves on the kitchen's W and the living room's E block wall are level, 8'-0" to 9'-0"
    AFF, wall to wall; the hood's duct passes under C1, clear of the space for the later heater's duct; the line sets come
    into C4's S end and rise in it to C3; the walls are white from the coves' tops up."""
    import gen_coves as gc
    import gen_hpwh as gh
    import gen_sheets as gs
    d, m = design, Model(design)
    lo, hi = d.LEVEL_COVE
    assert (lo, hi) == (96, 108) and d.WH_COVE_H == gs.C4_COVE['h'] == 12
    cv = {q[0]: q for q in gs.cove_runs(m)}
    assert all(cv[k][4](s) == hi for k in ('KITCHEN W', 'LIVING E') for s in cv[k][2:4])
    # C4 from wall B to P-LV-BR, over W2-LV's lintel; C3 stands on its S end, where the sleeve is
    q = gc.shapes(m)['C4']
    assert q[0][1] == pytest.approx(q[3][1]) == pytest.approx(m.pt('B', 0, m.t_in)[1])
    assert math.dist(q[1], q[2]) == pytest.approx(gs.C4_COVE['d'])
    assert all(li['bottom'] + 8 <= lo for li in m.lintels if li['run'] == 'E')
    s1 = gs.living_e_face_s(m)
    assert s1 - d.KIT_COVE_D < gs.LS_RISER_S - 3 and gs.LS_RISER_S + 3 < s1 and lo + 0.5 <= gs.LS_SLEEVE_Z - 3 and gs.LS_SLEEVE_Z + 3 < hi
    # the ceiling is over both coves everywhere
    assert min(m.tie_top(p) for t in ('C1', 'C4') for p in gc.shapes(m)[t]) > hi + 12
    # the hood's duct: up S of its sleeve, under the cove; K-B's cell is beside it
    rv = next(o for o in m.openings if o.id == 'RANGE-VENT')
    assert m.pen_z(rv) + 3 <= lo and d.HOOD_DUCT['cover'][0] < d.WH_COVE_W and gh.checks(m)['cove_vent'] >= 0
    t = {n: _set_text(n) for n in ('A-105', 'A-602', 'M-101', 'M-102', 'M-103')}
    for n, w in (('A-105', "C1, C4 and trim T end there (8'-0\" to 9'-0\")"), ('A-602', "down to the tops of C1, C4 and trim T, 9'-0\" AFF"),
                 ('M-101', 'N under cove C1'), ('M-102', 'S end of cove C4'), ('M-103', "level, top 9'-0\" AFF")):
        assert w in t[n], (n, w)
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-36 |' in led and 'CMU2-36)' in log and os.path.exists(os.path.join(HERE, 'notes', 'coves.md'))


def test_cmu2_37_trim_and_hood():
    """CMU2-37 (owner, 2026-12-31): trim T on the N block walls, in line with C1 and C4, white above it; the hood's bottom
    between 5'-4" and 5'-6" AFF."""
    import blend_finish as bf
    import gen_build as gb
    import gen_coves as gc
    import gen_sheets as gs
    d, m = design, Model(design)
    assert 64 <= d.HOOD_Z == gb.HOOD_Z == bf.HOOD['z'] <= 66 and d.HOOD_Z - d.RANGE['h'] >= 24
    q, (lo, hi) = gc.trim(m), d.LEVEL_COVE
    assert [w for w, _r in q] == ['P-WH', 'N', 'N', 'NB', 'B'] and d.TRIM_T['joint'] == gs.PIER_SWITCH_X
    # end to end: from C1's front (CMU2-38) to C4's, open only where the raceway passes
    assert q[0][1][0][0] == pytest.approx(gc.shapes(m)['C1'][2][0]) and q[4][1][1][0] == pytest.approx(gc.shapes(m)['C4'][3][0])
    assert q[0][1][1][0] == q[1][1][0][0] == d.WH_E_IN and gs.SM_RACEWAY[0] < q[2][1][0][0] - q[1][1][1][0] < 1.0
    assert all(max(math.dist(r[0], r[1]), math.dist(r[1], r[2])) <= 96 for _w, r in q)
    # over the lintels and door heads, under the high windows' sills; the boxes between them on their sides
    n = [o for o in m.openings if o.run in d.TRIM_T['walls'] and o.kind != 'penetration']
    assert all(o.head + 8 <= lo or (o.sill if o.sill is not None else 0) >= hi for o in n)
    bw = gs.SM_BOX['5748WH'][0] / 2
    assert gs.HW_LV_Z - bw >= hi and gs.HW_LV_Z + bw <= min(o.sill for o in n if o.high)
    assert set(d.TRIM_T['walls']) <= set(bf.HIGH_WALLS)
    t = {n_: _set_text(n_) for n_ in ('A-105', 'A-404', 'A-602')}
    assert 'trim: a flat band on the wall' in t['A-105'] and 'trim T, white above it' in t['A-404'] and "Bottom 5'-5\"" in t['A-404']
    assert 'trim T' in t['A-602']
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-37 |' in led and 'CMU2-37)' in log


def test_cmu2_38_coves_up_to_the_ceiling():
    """CMU2-38 (owner, 2026-12-31): C2 and C3 on the bearing wall go from 9'-0" AFF, level, up to the ceiling, 12" deep, standing on
    C1 and C4; the trim runs on to C1; C1 stays 18" deep.  The wall heads get their air; nothing the owner uses is shut in."""
    import gen_coves as gc
    import gen_sheets as gs
    import gen_furnish as gf
    d, m = design, Model(design)
    sh, (lo, hi) = gc.shapes(m), d.LEVEL_COVE
    assert d.KIT_COVE_D == gs.C4_COVE['d'] == 12 and d.WH_COVE_W == 18 and gc.checks(m)['c23'] >= 0
    # wall to wall, one on the other: C2's W end on C1's S end, C3's E end on C4's S end; C2 and C3 share their mitre
    x1, y0 = sh['C1'][2][0], sh['C1'][0][1]
    assert sh['C2'][0] == pytest.approx(sh['C1'][0]) and sh['C1'][3] == pytest.approx((x1, y0)) and sh['C2'][3][1] == pytest.approx(y0 + 12)
    assert sh['C3'][1] == pytest.approx(sh['C4'][1], abs=0.1) and sh['C2'][2] == pytest.approx(sh['C3'][3])
    # the wall heads: Mitsubishi's 3-11/16" over the mounting plate; over the doors, the shelving, the transfer grille
    ms = d.MINISPLIT
    assert hi - (ms['head_z'] + ms['head'][2]) >= 3.6875 and ms['head'][1] < d.KIT_COVE_D
    assert d.T3['z'] + d.T3['h'] / 2 + 1 < hi
    # wool behind them, up to the plates; the line sets and pipes fit side by side
    assert sum(d.WATER_OD.values()) + 2.5 < d.KIT_COVE_D and 3 * 2.8 < d.KIT_COVE_D - 1
    t = _set_text('A-105')
    for w in ("ONE LEVEL LINE round the room, 9'-0\" AFF", "C2 stands on C1's S end, C3 on C4's", "gypsum first, taped, over them to the wall", "9'-0\" to the ceiling"):
        assert w in t, w
    assert 'boxes cut into the front boards of C2 and C3' in _set_text('E-102') and 'None on C2 and C3' in _set_text('X-7')
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-38 |' in led and 'CMU2-38)' in log


def test_cmu2_39_white_plywood_over_the_trim():
    """CMU2-39 (owner, 2026-12-31): P-WH's plywood over C1 and trim T is white like the ceiling, on the kitchen face only; the
    hood's duct stays inside, under C1."""
    import blend_model as bm
    d, m = design, Model(design)
    wh = next(p for p in d.PARTITIONS if p.id == d.LIMEWASH_HIGH['wood'])
    o, = bm.build(m).named('High wall limewash P-WH')
    xs, ys, zs = zip(*o['verts'])
    face = wh.pts[0][1] - wh.t / 2
    assert o['mat'] == 'limewash_high' and min(zs) == pytest.approx(d.LEVEL_COVE[1]) and max(zs) > 140
    assert (min(xs), max(xs)) == pytest.approx((d.W_IN, d.WH_E_IN), abs=0.1) and face - 0.1 < min(ys) < max(ys) <= face + 0.01
    a602, g002 = _set_text('A-602'), _set_text('G-002')
    for w in ('P-WH over C1 and T is this white', 'Under paint on P-WH and chase (M-103): stain-blocking primer, Lime-Prep', 'Plywood, clear; P-WH high: Ghiaccio'):
        assert w in a602, w
    assert 'but P-WH over C1 and trim T: white (A-602)' in g002 and 'white above it' in _set_text('A-404')
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-39 |' in led and 'CMU2-39)' in log


def test_cmu2_40_water_chase_painted_as_the_wall():
    """CMU2-40 (owner, 2026-12-31): the kitchen's water chase, from C1 down to the ice maker's counter, is painted like the block below the coves."""
    import blend_model as bm
    o, = bm.build(Model(design)).named('Kitchen water chase')
    assert o['mat'] == 'limewash' and max(v[2] for v in o['verts']) <= design.LEVEL_COVE[0] + 0.1
    assert 'C1 to the counter, painted like the wall: Montagna Rossa' in _set_text('M-103') and "water chase: as the wall (M-103)" in _set_text('G-002')
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-40 |' in led and 'CMU2-40)' in log


def test_no_mortar_joint_inside_the_tie_beam():
    """Where the stepped tie beam cuts a course short, the last block has no joint past it: the paint would leave a slit there."""
    import blend_model as bm
    m = Model(design)
    for kind, lid, s0, s1, z0, z1 in bm.build(m).laid:
        if kind == 'mortar' and z1 - z0 > 1.0 and 0.0 < s0 and s1 < m.geo[lid]['L']:
            assert z1 <= m.cmu_top(lid, (s0 + s1) / 2) + 1e-6, (lid, s0, z0)


def test_walkthrough_goes_through_the_doors():
    """The walkthrough film's camera (blend_tour_full.py; owner, 2026-12-31) crosses a wall only in a door opening, 8" or more from its
    jambs, round the open leaves; D1 stands open while the camera is in its swing; no leap from one frame to the next."""
    import blend_tour_full as t
    import gen_furnish as gf
    d, m = design, Model(design)
    walls = []                                             # (name, a, b, [door from a, door to a])
    for p in d.PARTITIONS:
        s = 0.0
        for a, b in zip(p.pts, p.pts[1:]):
            n = math.dist(a, b)
            walls.append((p.id, a, b, [(q0 - s, q1 - s) for q0, q1 in p.doors if q0 < s + n and q1 > s]))
            s += n
    for name, g in m.geo.items():                          # the block walls' middle lines
        if 'p0' not in g:                                  # a rounded corner
            continue
        p0, p1 = g['p0'], tuple(v + u * g['L'] for v, u in zip(g['p0'], g['u']))
        walls.append((name, *(tuple(v + n * m.t / 2 for v, n in zip(q, g['n'])) for q in (p0, p1)),
                      [m.ro_s[o.id] for o in m.openings if o.run == name and o.kind == 'door']))
    leaves = [(h, tip) for ds in d.DOOR_SWINGS if ds['part'] != 'P-MB-N' and ds['part'] != 'P-CLO' for h, tip, _ in gf.part_door_swing(ds, 0, 90)]
    d1 = next(o for o in m.openings if o.id == 'D1')
    hinge, w = m.pt('N', m.ro_s['D1'][1] - (m.ro_s['D1'][1] - m.ro_s['D1'][0] - d1.leaf) / 2, m.t), d1.leaf
    poses = [p for k, p, _ in t.build_timeline() if k == 'render']
    through = []
    for q0, q1 in zip(poses, poses[1:]):
        a, b = q0[0][:2], q1[0][:2]
        assert math.dist(a, b) < 14.0 and abs(q0[6] - q1[6]) < 0.35, (a, b)
        for name, c, e, doors in walls:
            hit = _crossing(a, b, c, e)
            if hit is not None:
                assert any(s0 + 8 <= hit <= s1 - 8 for s0, s1 in doors), (name, hit, a, b)
                through.append(name)
        ang = math.radians(180 + t.D1_OPEN * q1[6])
        near = [(hinge, (hinge[0] + w * math.cos(ang), hinge[1] + w * math.sin(ang)))]
        for h, tip in leaves + near:
            assert _to_segment(b, h, tip) > 4.5, (b, h, tip)
        if 0.0 < q1[6] < 1.0:
            assert math.dist(b, hinge) > w + 1.0, b          # out of its swing while it moves
    assert through == ['N', 'P-LV-BR', 'P-MB-N', 'P-MB-N', 'P-LV-BR', 'P-KIT-S', 'P-OFF-N'], through


def _crossing(a, b, c, e):
    """How far along c-e the step a-b crosses it, or None."""
    r, s = (b[0] - a[0], b[1] - a[1]), (e[0] - c[0], e[1] - c[1])
    k = r[0] * s[1] - r[1] * s[0]
    if abs(k) < 1e-9:
        return None
    u = ((c[0] - a[0]) * s[1] - (c[1] - a[1]) * s[0]) / k
    v = ((c[0] - a[0]) * r[1] - (c[1] - a[1]) * r[0]) / k
    return v * math.hypot(*s) if 0 <= u < 1 and 0 <= v <= 1 else None


def _to_segment(p, a, b):
    k = ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / math.dist(a, b) ** 2
    k = min(1.0, max(0.0, k))
    return math.dist(p, (a[0] + (b[0] - a[0]) * k, a[1] + (b[1] - a[1]) * k))


def test_blend_photo_views():
    """The rooms' cameras stand inside the finished walls and out of the furniture; the others outside the EIFS; the
    furniture keeps design.FIXTURES' overall sizes."""
    import blend_finish as bf
    import blend_look as look
    import blend_model as bm
    import gen_cmu2
    sc = bm.build()
    m = sc.m

    def within(p, ring):
        hit = False
        for a, b in zip(ring, ring[1:] + ring[:1]):
            if (a[1] > p[1]) != (b[1] > p[1]) and p[0] < a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]):
                hit = not hit
        return hit
    room, outside = gen_cmu2.offset_outline(m, m.t), gen_cmu2.offset_outline(m, -bm.ENV)
    things = [(o['name'], [(min(v[i] for v in o['verts']), max(v[i] for v in o['verts'])) for i in range(3)])
              for o in sc.objects if o['coll'] == bm.X and not o['name'].startswith('arclamp')]
    for name, (eye, *_q) in look.VIEWS.items():
        if name in ('Entry', 'Notch', 'East side'):
            assert not within(eye, outside), name
            continue
        assert within(eye, room), name
        assert not [n for n, b in things if all(b[i][0] - 2 < eye[i] < b[i][1] + 2 for i in range(3))], name
    for fx in design.FIXTURES:
        parts = 'w' in fx and bf.furniture(fx)
        if parts:
            xs, ys = zip(*(v[:2] for _mat, me in parts for v in me.verts))
            assert max(xs) - min(xs) <= fx['w'] + 2.5 and max(ys) - min(ys) <= fx['d'] + 2.5, fx['kind']
            assert max(xs) - min(xs) >= fx['w'] - 2.5, fx['kind']
    f = look.facts(sc)
    assert len(f['lights']) == sum(o.kind in ('window', 'round') for o in m.openings) + len(design.DOOR_LITE)


def test_cmu2_25_boxes_fed_from_the_coves():
    """CMU2-25: K-A, K-B, the living room's 16 and the outside 26 are set in the block and fed from the coves: each cell
    is open from the hole down to the box, the hole hides behind the cove and under the tie beam, and 26 is over
    ODU-2, clear of its disconnect and of the line sets."""
    import gen_hpwh as gh
    import gen_sheets as gs
    import gen_struct as st
    d, m = design, Model(design)
    dr = {(q['tag'], q['run']): (q, z, z0, z1) for q, z, z0, z1 in st.cove_drops(m)}
    assert set(dr) == {('K-A', 'W'), ('K-B', 'W'), ('16', 'E'), ('26', 'E')}
    for q, z, z0, z1 in dr.values():
        run, c = q['run'], st.cell_at(q['s'])[0]
        lo, hi, a, b = q['z'] - q['h'] / 2, z + 0.6, c - st.CELL_HALF, c + st.CELL_HALF
        assert st.box_status(m, q) == 'open cell', q
        assert z0 < z - 0.56 and z + 0.56 < z1 and z1 == m.cmu_top(run, q['s']) and 1 < z % 8 < 7      # not on a bed joint
        for w in st.wall_bars(m, run):
            assert abs(w['s'] - c) > 4 or w['z1'] < lo or w['z0'] > hi, (q['tag'], w)
        for h in st.wall_holes(m):
            r = h['dia'] / 2
            assert h['run'] != run or h['s'] + r < a or h['s'] - r > b or h['z'] + r < lo or h['z'] - r > hi, (q['tag'], h)
        for o in m.openings:
            if o.run == run and o.kind != 'penetration':
                s0, s1 = m.op_s[o.id]
                assert s1 < a or s0 > b or (o.sill or 0) > hi or o.head < lo, (q['tag'], o.id)
                if o.sill and not o.high:                      # the grouted sill course, 16" past the jambs
                    assert s1 + 16 < a or s0 - 16 > b or o.sill <= lo or o.sill - 8 > hi, (q['tag'], o.id)
        for li in m.lintels:
            assert li['run'] != run or li['s1'] < a or li['s0'] > b, (q['tag'], li['id'])
    # counter: 24" at most to either end, 20" at most over the 36" top (210.52(C))
    ka, kb = dr['K-A', 'W'][0], dr['K-B', 'W'][0]
    assert max(ka['s'] - d.KIT_CTR_S, d.KIT_CTR_S + d.KIT_CTR_W - ka['s']) <= 24 and ka['z'] + ka['h'] / 2 <= 56
    assert kb['z'] - kb['h'] / 2 > d.SST['h'] + d.SST['splash'][0]
    # 26: over ODU-2, beside its disconnect; clear of the line sets' riser
    q = dr['26', 'E'][0]
    _o, _r, s0, s1 = gs.odus(m)[1]
    assert s0 < q['s'] < s1 and q['z'] - q['h'] / 2 > gs.ODU_TOP - d.FF_GRADE + 6 and q['z'] + d.FF_GRADE < 78
    assert abs(q['s'] - (s0 + s1) / 2) > 6 and gs.LS_RISER_S - q['s'] > 12
    # the cable at K-A and K-B: 3/4" behind the cold line, which still leaves the duct's space free
    r = gh.routes(m)
    assert 0.75 + d.WATER_OD['C'] < r['xc'] - r['w'] / 2 - r['ins'] - r['w_face']
    e101, s301, s302, a105 = (_set_text(n) for n in ('E-101', 'S-301', 'S-302', 'A-105'))
    for s in ('K-A +52"', 'K-B +44"', '16 +28"', '26 +36", outside', '(flush, fed from the cove)'):
        assert s in e101, s
    assert 'K-A SM' not in e101 and 'K-B SM' not in e101 and '16 SM' not in e101
    assert s301.count('cove 8\'-2"') >= 2 and '(ENT)' in s301 and 'No grout in that cell' in s301
    assert s302.count('cove 8\'-2"') >= 2 and 'cold line 3/4" off the block' in a105
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-25 |' in led and ', CMU2-25)' in log


def test_under_slab_conduits_reach_their_boxes():
    """Sheet review 2, F17, F18 (2026-12-28): each box in a block wall that is wired from the slab has one conduit on P-104,
    rising in its own cell, clear of the edge's bars; the water lines pass under the toilet drain."""
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    import gen_struct as st
    import gen_under as gu
    m = Model(d)
    small = gu.conduits(m)
    want = [q for q in st.boxes(m) if st.wire_from(q) == 'slab']
    assert len(small) == len(want) == 7
    ring = gen_cmu2.offset_outline(m, 0.0)
    for q in small:
        run = q['run']
        g = m.geo[run]
        r = (q['end'][0] - g['p0'][0], q['end'][1] - g['p0'][1])
        s, n = (r[0] * g[k][0] + r[1] * g[k][1] for k in ('u', 'n'))
        assert n == pytest.approx(gu.RISE_N) and gen_cmu2.inside_ring(q['end'], ring), q
        assert min(abs(s - b['s']) for b in want if b['run'] == run) <= 4.0, q
    assert gu.sleeve_z(m) == 14.0
    text = _set_text('P-104')
    for s in ('SMALL POWER CONDUITS', 'STARTS IN', 'RISES AT E', 'pass UNDER the toilet', 'WP3', 'CD1'):
        assert s in text, s
    assert 'P-104' in _set_text('S-001') and 'small conduits' in _set_text('S-001')


def test_later_grab_bars_have_grouted_cells():
    """D10 (owner, 2026-12-28): grouted cells now, behind the bar ends on block; no bar and no hole in those cells."""
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    import gen_struct as st
    m = Model(d)
    cells = st.grab_cells(m)
    assert {r for r, _s, _z in cells} == {'S2', 'NE'} and all(z == 40 for *_q, z in cells)
    for run, s, z in cells:
        assert all(abs(b['s'] - s) > 4 for b in st.wall_bars(m, run))
        for h in st.wall_holes(m):
            assert h['run'] != run or abs(h['s'] - s) >= 4 + h['dia'] / 2 or h['z'] - h['dia'] / 2 >= z, (run, s, h)
    ends = (d.MB_TOILET_S - 12, d.MB_TOILET_S + 12)
    assert any(abs(s - ends[0]) <= 4.4 for r, s, _z in cells if r == 'S2')
    assert 'GB' in _set_text('S-302') and 'adhesive anchors' not in _set_text('A-401') and 'GB on S-302' in _set_text('A-401')


def test_outside_boxes_clear_of_bars():
    """D11 (owner, 2026-12-28): 26 and Xg are in open cells; Xd is in the poured pier, wired from the switches behind it."""
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    import gen_struct as st
    m = Model(d)
    q = {(b['tag'], b['run']): b for b in st.boxes(m)}
    for k in (('26', 'NB'), ('26', 'OE'), ('Xg', 'OE')):
        assert all(abs(b['s'] - q[k]['s']) > 4 for b in st.wall_bars(m, k[1])), k
    assert st.wire_from(q[('Xd', 'N')]) == 'switches'
    assert 'bar in this cell' not in _set_text('S-301') + _set_text('S-302')


def test_pump_buttons_and_controllers():
    """D12, F23 (owner, 2026-12-28): two push buttons start the hot water pump, their wires drawn; three controllers."""
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    m = Model(d)
    w = gs.pump_wires(m)
    for k in ('BT1', 'BT2'):
        p, _n, route = w[k]
        assert route[0] == w['pump'] and route[-1] == p and gs.pline_len(route) < 80 * 12
    t = _set_text('E-103')
    for s in ('BT1', 'BT2', 'Low-voltage cable', 'off switch', 'stops by itself'):
        assert s in t, s
    assert 'BT1, BT2' in _set_text('P-101')
    t = _set_text('M-102')
    assert all(s in t for s in ('T1 living', 'T2 bedroom', 'T3', 'programmable controller', "4'-0\" AFF"))
    assert len(gs.TSTATS) == 3


def test_cables_in_the_coves():
    """F21 (2026-12-28): A-105 says where the cables lie; they fit over the hot line in C1, outside the clear space."""
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    import gen_coves as gc
    m = Model(d)
    assert gc.checks(m)['c1_cable'] >= 0
    r = __import__('gen_hpwh').routes(m)
    assert 0.1 + gc.CABLES['C1'] * (gc.CABLE[0] + 0.08) <= r['xc'] - r['w'] / 2 - r['ins'] - r['w_face'] + 0.2
    t = _set_text('A-105')
    assert 'CABLES IN C1 TO C4' in t and t.count('cables') >= 6
    assert 'outside this space (A-105)' in _set_text('M-103')


def test_bath_elevations_show_the_sinks():
    """D13 (owner, 2026-12-28): A-401 is the bath elevations, with both sink walls; bars that come later are dashed."""
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    assert dict(gs.SHEETS)['A-401'].startswith('Bath elevations')
    t = _set_text('A-401')
    for s in ('BATH ELEVATIONS', 'HB: SINK WALL', 'MB: SINK WALL', 'W3-MB', 'later fan', 'DASHED BARS: LATER', 'SM-WS325', 'Miuara'):
        assert s in t, s


def test_owner_sheet_agrees_with_the_trades():
    """F24: G-002 names the ice maker, puts off the bath fan, and leaves the ledges and the air gap to the contractor."""
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    t = _set_text('G-002')
    assert 'Ice maker, 24"' in t and 'Fan in the master bath' in t and 'air gap for its drain ready' in t
    assert 'strips and ledges' not in t and 'Machine under' not in t


def test_one_name_for_one_thing():
    """Second sheet review, Dec 28 (F25-F38): marks that a plan shows, one name each, the 9th Edition only."""
    t = {no: _set_text(no) for no in ('G-001', 'S-001', 'S-101', 'S-102', 'S-501', 'A-101', 'A-103', 'A-201', 'A-202', 'A-403',
                                      'A-601', 'C-101', 'M-101', 'M-102', 'P-101', 'P-103', 'E-103')}
    assert 'Poured corners K7, K11, K14' in t['S-001'] and 'K7 (K11, K14 alike)' in t['S-501']
    assert all(w in t['S-102'] for w in ('P-KIT-S', 'P-LV-BR', 'P-HB-E', 'P-OFF-N'))
    for no in ('A-201', 'A-202'):
        assert 'BDN' not in t[no] and 'S2C' not in t[no] and 'L7 beam' not in t[no], no
    assert all(w in t['A-101'] for w in ('D3', 'D4', 'D5', 'D6', 'D7', 'D8', 'D9', 'ERV fresh air', 'ERV exhaust'))
    assert 'ERV FRESH AIR hood' in t['M-101'] and 'ERV EXHAUST hood' in t['M-101'] and 'office door' not in t['M-102']
    assert 'BIB-1' in t['P-101'] and 'HB-1' not in t['P-101'] and 'DS: downspout' in t['C-101']
    assert 'from K19' in t['G-001'] and '8th Edition' not in t['G-001'] and '2023 text' not in t['P-103'] and ', 2023)' not in t['S-101']
    assert 'OFFICE DOOR D2-OE' in t['A-601'] and 'FL15210.4' in t['A-601'] and t['A-601'].count('insect screen') == 1
    for no in t:
        assert 'Generated from' not in t[no] and '.py' not in t[no] and t[no].count('Claude Opus') == 1, no


def test_fixture_numbers_one_list():
    """Sheet review 2, D14: one numbering on A-101, A-404 and A-603; who buys what agrees with G-002."""
    import gen_build as gb
    import gen_general as gg
    import gen_sheets as gs
    m = Model(design)
    rows = gb.fixture_rows(m)
    assert [r['no'] for r in rows] == list(range(1, len(rows) + 1))
    assert {no for no, _p, _q in gb.fixture_marks(m)} | {24} == {r['no'] for r in rows}
    a101, a603, a404 = _set_text('A-101'), _set_text('A-603'), _set_text('A-404')
    for r in rows:
        assert r['item'] in a101 and r['item'] in a603, r['item']
    assert {r['by'] for r in rows} == {'Owner', 'Contractor'}
    owner = ' '.join(q[0] for q in gg.OWNER_SUPPLIES).lower()
    for r in rows:
        key = {'Counter': 'counter, 30', 'Work table, 24"': 'work tables', 'Work table, 60"': 'work tables', 'Dryer, pedestal': 'dryer',
               'Washer, pedestal': 'washer', 'ERV (fresh air unit)': 'erv'}.get(r['item'], r['item'].split(',')[0].lower())
        assert (key in owner) == (r['by'] == 'Owner'), r['item']
    nos = [n for n, _t in gs.SHEETS]
    for r in rows:
        for q in r['sheets'].split(', '):
            assert q in nos, (r['item'], q)
    assert 'EGRESS' in a101 and a101.count('SG') >= 4 and "3'-0\" CLEAR" in a101
    for w in ('W WALL', 'N WALL', 'S WALL (P-KIT-S)', 'BT1', "light La 7'-4\"", "K-A 4'-4\"", "25 7'-0\""):
        assert w in a404, w


def test_kitchen_w_wall_fits():
    """A-404's table: each piece starts where the one before ends, or after it, and all of it fits the wall."""
    import gen_build as gb
    w = lambda s: float(s.split('-')[0].strip('"')) + (eval(s.split('-')[1].strip('"')) if '-' in s else 0)
    q = [(w(r[2]), w(r[3])) for r in gb.w_wall_rows()]
    assert all(1.0 <= b[0] - a[1] <= 2.0 for a, b in zip(q, q[1:])), q
    assert q[-1][1] < design.N_IN - design.INT_SKIM - design.KIT_Y - design.T6 / 2
    assert gb.HOOD_Z - design.RANGE['h'] >= 24 and gb.CTR_TOP - 1.5 - design.ICE['h'] >= 1.0


def test_elevations_ground_and_equipment():
    """Sheet review 2, D14: the views show the ground, what stands at the walls, and heights from the ground."""
    import gen_elev as ge
    import gen_sheets as gs
    m = Model(design)
    rows = {r[0]: r for r in ge.equipment_rows(m)}
    assert set(rows) == {'20', '21', '23', 'A', 'B', 'C', 'D', 'E'}
    assert rows['23'][2] == "top 2'-7\"" and rows['A'][2] == "handle 5'-0\"" and rows['C'][2] == "6'-9\""
    g = design.FF_GRADE
    for q in ge.equipment(m):
        a, b = q['s'] - q['w'] / 2, q['s'] + q['w'] / 2
        assert 0 <= a and b <= m.geo[q['run']]['L'], q
        assert q['z'] - q['h'] / 2 > -g, q                         # nothing under the ground
        if q['key'] in ('A', 'B', 'D', 21):                       # clear of the windows and doors
            for o in m.run_ops(q['run']) if hasattr(m, 'run_ops') else [o for o in m.d.OPENINGS if o.run == q['run']]:
                s0, s1 = m.op_s[o.id]
                assert b <= s0 or a >= s1 or q['z'] - q['h'] / 2 > design.LINTEL_AFF, (q, o.id)
    a201, a202 = _set_text('A-201'), _set_text('A-202')
    for w in ("15'-0 1/2\" from the ground", 'ON THE OUTSIDE WALLS', 'OUTSIDE FINISHES', 'termite inspection'):
        assert w in a201, w
    for r in rows.values():
        assert r[1] in a201 and r[3] in [n for n, _t in gs.SHEETS], r
    assert a201.count('above the ground') >= 3 and a202.count('above the ground') >= 2


def test_framing_plan():
    """Sheet review 2, D14 (G22, G25): A-106 has every stud wall once; its dimensions lie between bare block and studs
    and fit A-104's; flat headers and studs stay inside what the sheet says of the code's limits."""
    import math
    import gen_build as gb
    import gen_struct as st
    m = Model(design)
    stand = {p.id: p for p in design.PARTITIONS if p.status != 'removed'}
    assert set(gb.WALL_KIND) == set(gb.NAME_AT) == set(stand)
    assert {p for p, t in gb.WALL_KIND.items() if t == 'FR1'} == set(design.BEARING_WALLS)
    assert all((stand[p].t == design.T4) == (t == 'FR3') for p, t in gb.WALL_KIND.items())
    # wool for sound at the office and the laundry / kitchen only (owner, CMU2-30); strips wherever else a box meets stud bays
    wool, fire = gb.sound_wool(), gb.fire_wool()
    assert set(wool) == {'P-OFF-N', 'P-HALL-E', 'P-KIT-S'} and wool['P-HALL-E'][1] < 12
    assert all(2 * gb.stud_half(stand[p]) == 5.5 for p in (*wool, *(q[0] for q in fire)))
    assert {b for q in fire for b in q[3].split(', ')} == {'C2', 'C3', 'F1', 'F2', 'F3'}
    for p, a, b, _box in fire:
        assert 0 <= a < b <= gb.gs.pline_len(stand[p].pts) and (p not in wool or a >= wool[p][1]), p
    import gen_coves as gc
    for tag in ('F1', 'F2', 'F3'):                             # no stud wall beside a soffit without wool
        for i, c in enumerate(gc.shapes(m)[tag]):
            for pid in ('P-HB-E', 'P-MB-N', 'P-HALL-E'):
                L = gb.gs.pline_len(stand[pid].pts)
                s = min((L * k / 400 for k in range(401)), key=lambda t: math.dist(gb.gf.part_at(stand[pid], t)[0], c))
                if math.dist(gb.gf.part_at(stand[pid], s)[0], c) < 3.6:
                    spans = [(a, b) for p, a, b, _x in fire if p == pid] + [wool[q] for q in wool if q == pid]
                    assert any(a - 3.3 <= s <= b + 3.3 for a, b in spans), (tag, i, pid, s)
    q = [math.dist(a, b) for a, b in gb.framing_dims(m)]
    ply = design.PLY_T
    # laundry width, half bath width, office depth: the finished rooms plus the plywood
    assert abs(q[0] - (design.HALL_X - design.T6 / 2 + ply - design.W_IN)) < 1e-6
    assert abs(q[1] - (design.HB_E_X - design.HALL_X - design.T6 + 2 * ply)) < 1e-6
    assert abs(q[4] + 2 * 5.5 + q[3] + q[5] - (design.N_IN - m.pt('S', 0, m.t)[1])) < 1e-6      # S to N adds up
    assert max(gb.cripple_h(m, k) for k in ('D7', 'D8')) <= gb.FLAT_MAX
    lo, hi = gb.ceilings(m, stand['P-LV-BR'])
    assert 120 < lo < hi <= 144
    t, s1 = _set_text('A-106'), _set_text('S-001')
    for w in (*stand, 'FR1', 'FR4', 'FIREBLOCKING (R302.11)', 'Mineral wool, unfaced, 5-1/2"', 'question 17', '(2) 2x10', 'in three places only', '16" high or more', 'grille T-3 stays open'):
        assert w in t, w
    led, log = (open(os.path.join(HERE, f), encoding='utf-8').read() for f in ('COST-DOWN.md', 'CHANGELOG.md'))
    assert '| CMU2-30 |' in led and 'CMU2-30)' in log
    assert "17. Bearing wall studs up to 11'-2\"" in s1 and "11'-2\"" in t


def test_floor_joints():
    """Sheet review 2, D14 (G24): the slab's joints start at its inside corners, lie on the floor, and cut it into
    panels no longer than the engineer is asked about (S-001, 11)."""
    import math
    import gen_build as gb
    m = Model(design)
    js = gb.floor_joints(m)
    assert [t for t, _p, _h in js] == ['SJ1'] * 2 + ['SJ2'] * 3 + ['SJ3', 'SJ4', 'SJ5', 'SJ6']
    ends = [q for _t, p, _h in js for q in p]
    inner = lambda r, at: m.pt(r, m.geo[r]['L'] if at else 0.0, m.t)
    for x, y in ((m.pt('OE', 0, m.t)[0], m.pt('NT', 0, m.t)[1]), (m.pt('NE', 0, m.t)[0], m.pt('NT', 0, m.t)[1]),
                 (m.pt('NB', 0, m.t)[0], design.N_IN), (m.pt('WR', 0, m.t)[0], design.N_IN)):
        assert min(math.dist((x, y), q) for q in ends) < 5.0, (x, y)
    x1, x2, y3 = js[0][1][0][0], js[2][1][0][0], js[5][1][0][1]
    w = [x1 - design.W_IN, x2 - x1, js[5][1][1][0] - x2]
    h = [design.N_IN - y3, y3 - gb.gf.part_by_id('P-KIT-S').pts[0][1]]
    assert max(w) <= 13.2 * 12 and max(h) <= 12 * 12
    t = _set_text('A-602')
    for q in ('SJ1', 'SJ6', 'POUR AND CURE', 'Wet cure 7 days', '3/16" under a 10 ft straightedge', 'semi-rigid polyurea'):
        assert q in t, q
    assert 'slab A-602, panels up to 12 x 13 ft' in _set_text('S-001') and 'polish: A-602' in _set_text('S-101')


def test_a602_ceiling_floor_baseboard():
    """Owner, 2026-12-28 (sheet review 2, G17): level 4 and a side light check where coves light the ceiling, white primers, salt and pepper, no baseboard."""
    import gen_general as gg
    t = _set_text('A-602')
    for w in ('CEILING: GYPSUM, LEVEL 4', 'SIDE LIGHT CHECK in the kitchen, living room, bedroom and half bath', 'work light at cove height', 'both WHITE',
              'SALT AND PEPPER', 'SATIN, about 400 grit', 'Warm Oatmeal / Driftwood Taupe', 'SureCrete Eco-Stain Safari Tan',
              'Direct Colors ColorWave Almond', '3 x 3 ft sample in the closet', 'BASEBOARD NONE, in any room'):
        assert w in t, w
    assert t.index('White sealing primer on') < t.index('Hold a bright work light') < t.index('Only then the white Lime-Prep')
    assert [r[0] for r in gg.finish_rows() if r[4] != '-'] == ['Kitchen', 'Living', 'Bedroom']      # the rooms with coves


def test_flashing_sheet():
    """Sheet review 2, D14 (G5): A-303 has the seven details; the step at the doors and the roof metal fit the other sheets."""
    import gen_flash as gf_
    m = Model(design)
    t, a601, a103 = _set_text('A-303'), _set_text('A-601'), _set_text('A-103')
    for w in ('WINDOW HEAD', 'WINDOW JAMB, PLAN', 'WINDOW SILL', 'SILL OF DOOR D1', 'PIPE THROUGH THE WALL', 'LOW ROOF EDGE', 'HIGH ROOF EDGE',
              'back dam', '6-1/4"', 'ASTM D1970', 'AAMA 501.2', 'lapped ON the', "down OVER"):
        assert w in t, w
    assert 'A-303' in a601 and 'A-303' in a103
    assert (gf_.FO, gf_.EI, gf_.T) == (design.INSUL_T, design.EIFS_T, design.WALL_T) and gf_.SHIM == 0.25
    assert gf_.det_threshold(m).out and 1.15 - design.DOOR_SLAB_TOP <= 7.75 - 0.5


def test_heights_and_plywood_openings():
    """Sheet review 2, D14 (G34, G35): E-102's heights are those the other sheets draw; every outlet that is not at the
    standard height is in the table; G-002 lists the holes the owner's plywood needs."""
    import re
    import gen_build as gb
    import gen_general as gg
    import gen_sheets as gs
    import gen_struct as st
    lights, outlets = gs.electrical_heights()
    assert set(gs.LIGHT_Z) == {t for _w, t in gs.WALL_LIGHTS} | {t for _r, _s, t in gs.DOOR_LIGHTS}
    assert gb.KIT_WALL_Z == gs.KIT_REC_Z and gb.REF_Z == gs.REF_REC_Z and gs.DRYER_REC_Z == gs.PHE_REC12_Z
    said = {z for _n, zs in outlets for z in zs.split('; ')}
    m = Model(design)
    for b in st.boxes(m):
        if re.fullmatch(r'K-.|\d[\d-]*', b['tag']):
            assert gs.fmt_fi(b['z']) in said, b
    for z in [*gs.RECEPT_Z.values(), *(v[0] for v in gs.SURFACE_RECEPT.values())]:
        assert gs.fmt_fi(z) in said, z
    t = _set_text('E-102')
    for n, z in lights + outlets:
        assert n in t and z in t, (n, z)
    # Wk beside EG-2 on the shower's N wall: 4" and more of wall between them, and under the water pipes
    wk = next(w for w, t_ in gs.WALL_LIGHTS if t_ == 'Wk')
    assert abs(gs.ERV_E2[0] - 222.0) - 4.0 - design.LIGHT_ROUND['w'] / 2 >= 4.0 and gs.LIGHT_Z['Wk'] + 5 < min(gs.HBE_PIPE_Z) + 2, wk
    g2 = _set_text('G-002')
    rows = gg.plywood_openings()
    for r in rows:
        assert r[0] in g2 and r[4] in {n for n, _t in gs.SHEETS}, r
    assert {'P-101', 'P-103', 'E-103', 'M-101', 'M-102', 'E-101', 'A-403'} <= {r[4] for r in rows}


def test_checks_and_abbreviations():
    """Sheet review 2, D14 (G30, G33): G-004.  Every sheet it names exists; every short form it explains is used on
    another sheet; no air test on the plastic drains."""
    import re
    import gen_general as gg
    import gen_sheets as gs
    nos = [n for n, _t in gs.SHEETS]
    t = _set_text('G-004')
    for r in (*gg.CHECKS, *gg.SAMPLES, *gg.PAPERS):
        assert r[-1] == '-' or all(q in nos for q in r[-1].split(', ')), r
    others = {n: _set_text(n) for n in nos if n not in ('G-004', 'G-001')}
    for k, means in gg.ABBREV.items():
        assert means in t, k
        for q in k.split(', '):
            assert any(re.search(r'(?<![A-Za-z])' + re.escape(q) + r'(?![A-Za-z])', o) for o in others.values()), q
    assert 'STOP AND CHECK on S-001' in t and 'STOP AND CHECK' in others['S-001']
    assert 'Second air test' in t and '24 hours' in t and '5 psi' not in others['P-102']


def test_owner_choices_with_links():
    """CMU2-27 (owner, 2026-12-28): faucets, shower head, washer box, painted solid-core inside doors, no mirrors, the
    house number's signs, one alternate: on the sheets, and each named product opens the owner's page."""
    import blend_model as bm
    import fitz
    import gen_build as gb
    import gen_sheets as gs
    d, m, doc, nos = design, Model(design), _built(), [n for n, _ in gs.SHEETS]
    page = lambda n: doc[nos.index(n)]
    for k, sheets in (('KIT_FAUCET', 'A-603'), ('BATH_FAUCET', 'A-603 A-401'), ('SHOWER_HEAD', 'A-603 P-103'), ('WASHER_BOX', 'A-603 P-101')):
        q = getattr(d, k)
        for n in sheets.split():
            hits = [r for r in page(n).get_links() if r.get('uri') == q['url']]
            assert hits and q['name'] in _set_text(n), (k, n)
            first = q['name'].split()[0]                                   # the link lies on the name's own words
            assert any(first in page(n).get_text('text', clip=fitz.Rect(r['from'])).replace('\xad', '-') for r in hits), (k, n)
    rows = {r['item']: r for r in gb.fixture_rows(m)}
    assert not any('faucet open' in r['model'] or 'head open' in r['model'] for r in rows.values())
    # one hole for one-hole faucets, 8" centers for the kitchen's; the head clears the slanted wall and the block
    assert d.HB_SINK['faucet'][2] == d.MB_SINK['faucet'][2] == 1.375 and '8" centers' in d.KIT_FAUCET['about']
    (x, y), a = d.SHOWER_DROP['at'], d.SHOWER_DROP['side']
    assert a == 16 and '16" square' in d.SHOWER_HEAD['name']
    import gen_cmu2
    p, _q = gen_cmu2.leg_face(gs.gf.part_by_id('P-MB-N'), 2, 1)
    wall = p[0] + (y + a / 2 - p[1]) * d._L2U[0] / d._L2U[1]               # the slanted wall at its N edge, where it is nearer
    assert wall - (x + a / 2) > 6 and x - a / 2 - d.NE_IN > 6
    assert d.SHOWER_HEAD['gpm'] <= 2.5
    t = _set_text('P-103')
    assert 'Elbow with ears, screwed up into the 2x6' in t and '2.5 gpm at most' in t
    t = _set_text('P-101')
    for w in ('hammer arrestors', 'office condensate', '10" wide, 9" high, 3-5/8" deep'):
        assert w in t, w
    # the doors: weights at 48 lb per cubic foot, one paint, the hardware for them
    q = d.INT_DOOR
    w, h, thick = d.BARN['slab']
    assert q['t'] == thick and 36 * 80 * thick / 1728 * 48 <= q['lb'] + 0.5 and w * h * thick / 1728 * 48 <= q['barn_lb'] < q['track_lb']
    assert 'SOLID CORE' in _set_text('A-104') and 'three hinges' in _set_text('A-104')
    t = _set_text('A-602')
    assert 'D1 to D6 with frames, slab of D9' in t and 'Raw MDF edges' in t
    assert 'not the doors' in _set_text('G-002')
    sc = bm.build(m)
    leaves = [o for o in sc.objects if o['name'].startswith('Door P-') and 'handles' not in o['name']]
    assert len(leaves) == 5 and {o['mat'] for o in leaves} == {'door_paint'}
    # no mirrors, one alternate, the signs
    assert 'No mirrors' in _set_text('A-401') and 'After move-in' in _set_text('G-002')
    assert 'the only alternate asked for' in _set_text('G-003')
    t = _set_text('C-101')
    assert 'HOUSE NUMBER' in t and 'City to confirm' in t
    assert 'HB-1' not in _set_text('G-004')


def test_light_fixtures():
    """The owner's lights (2026-12-28): one bar in both baths and the laundry, one round wet-listed light in the shower and at
    both outside doors, linked on E-102; La open.  Each has room where it hangs."""
    import gen_general as gg
    import gen_sheets as gs
    d, m = design, Model(design)
    b, o = d.LIGHT_BAR, d.LIGHT_ROUND
    assert b['lm'] / b['watts'] >= 45 and o['lm'] / o['watts'] >= 45                    # FBC-EC R404.1
    pg, t = _built()[[n for n, _ in gs.SHEETS].index('E-102')], _set_text('E-102')
    uris = {q.get('uri') for q in pg.get_links()}
    assert {b['url'], o['url']} <= uris
    for w in (b['name'], o['name'], 'wet-listed', 'set to 3000 K', 'Open: the owner picks it later', 'Vi over the sink ($i)', '$m, the half bath ledge LG1: by the owner'):
        assert w in t, w
    # the entry light in the middle of its pier, clear of window and door, its box between the bars; Xg clear of D2-OE
    (r1, xd, _a), (r2, xg, _b) = gs.DOOR_LIGHTS
    assert xd == (m.mo_s['W1'][1] + m.mo_s['D1'][0]) / 2 and xd - o['w'] / 2 - m.mo_s['W1'][1] >= 2
    assert xg - o['w'] / 2 - m.mo_s['D2-OE'][1] >= 4
    # the laundry bars over the doors' casings, under grille T-3; Vi clear of the kitchen wall
    z0, z1 = (d.LH_D4_Z + e * b['h'] / 2 for e in (-1, 1))
    assert z0 > d.CLOSET_RO_H + 1 and z1 < d.T3['z'] - d.T3['h'] / 2 and b['w'] < 36
    vi = next(w[2] for w, k in gs.WALL_LIGHTS if k == 'Vi')
    assert vi + b['w'] / 2 + 3 < gs.PHE_L and vi - b['w'] / 2 > 0
    # the half bath gets a strip, so its ceiling gets the side light check; its outlet is on $m, built now
    assert 'bedroom and half bath' in _set_text('A-602') and 'Side light check' in _set_text('G-004')
    assert [k for _w, k in gs.STRIP_OUTLETS].count('m') == 1 and any('half bath' in ln for ln in gg.CEILING_SPEC)


def test_master_bath_sink_wall_wires():
    """Owner, 2026-12-28 (CMU2-28, CMU2-29): the master bath light over its sink, none beside the toilet; its wire and the outlet's
    down the face of block wall BD in painted EMT from a rafter bay each, nothing in the slab or the block."""
    import gen_sheets as gs
    import gen_struct as st
    import gen_under as gu
    d, m = design, Model(design)
    L, w = d.MB_LIGHT, d.LIGHT_BAR['w']
    assert [spec for spec, t in gs.WALL_LIGHTS if t == 'Lj'] == [('run', 'BD', L['s'])]
    assert [t for spec, t in gs.WALL_LIGHTS if spec[1] == 'P-MB-N'] == ['Wk']              # only the shower's; none by the toilet
    assert L['s'] == d.MB_LAV_S and L['s'] - w / 2 > m.mo_s['W3-MB'][1] + 2                # centred on the sink, off the window
    assert L['z'] == gs.LIGHT_Z['Vi'] == gs.LIGHT_Z['Lj'] == 80 and L['box'][0] < d.LIGHT_BAR['h']      # its base covers the box
    assert not any(q['run'] == 'BD' for q in gu.conduits(m)) and not any(q['tag'] == 'Lj' for q in st.boxes(m))
    q = gs.bd_drops(m)
    assert (q['Lj']['bay'], q['14']['bay']) == ((14, 15), (15, 16)) and all(e['clear'] > 2 for e in q.values())
    x0, x1 = (f(p[0] for p in gs.gf.part_by_id('P-MB-N').pts) for f in (min, max))
    for e in q.values():                       # the frame wall crosses both bays, plan N of the block
        assert x0 < e['at'][0] < x1 and e['z'] < e['top'] < 100
    assert q['14']['s'] + 1.4 < d.MB_LAV_S - d.MB_SINK['w'] / 2 and q['14']['s'] - 1.4 > m.mo_s['W3-MB'][1] + 2
    e101, e102, a401 = (_set_text(n) for n in ('E-101', 'E-102', 'A-401'))
    for s in ("the light's between rafters 14 and 15, the outlet's between 15 and 16", 'Drill no rafter', '1/2" EMT, painted as the wall', '14 SM',
              'before the ceiling closes'):
        assert s in e101, s
    assert 'Lj over the sink ($j), on a round surface box' in e102 and 'Vi, Lj, over the bath sinks' in e102
    assert "light Lj, 6'-8\"" in a401 and 'EMT,' in a401
    for n in ('P-104', 'S-302'):
        assert not re.search(r'\bLj\b', _set_text(n)), n
    assert 'seven small conduits' in _set_text('S-001') and 'bare block, concrete, conduits' in _set_text('A-602')


def test_insect_screens_on_every_opening_window_but_w1():
    """Owner, 2026-12-28: one rule on A-601, true for the windows drawn."""
    t = _set_text('A-601')
    assert ('INSECT SCREENS, inside, in the contract: on every window that opens (W3-OW, W3-K, W2-BR, W3-MB, HW1 to HW3), '
            'except W1') in t


def test_data_cables_to_the_eaves():
    """CMU2-31: J6-J7 to the niche; J8-J9 over W1 in bay 3-4, J10 to J15 at the NW, NE and SW corners.  Each stays in one rafter
    bay from a bearing wall to its block; the soffit boxes clear rafters, lookouts, edge boards and walls."""
    import gen_cmu2
    import gen_data as gd
    import gen_furnish as gf
    import gen_sheets as gs
    import gen_struct as st
    m = Model(design)
    runs = {r['b']: r for r in gd.eave_runs(m)}
    assert {k: r['bay'] for k, r in runs.items()} == {'J9': (3, 4), 'J11': (1, 2), 'J13': (18, 19), 'J15': (1, 2)}
    assert {k: r['drilled'] for k, r in runs.items()} == {'J9': [], 'J11': [1], 'J13': [], 'J15': [1]}
    for k, r in runs.items():
        assert not r['lookouts'] and r['gap'] >= 1.0, (k, r['gap'])
        half = gd.CONDUIT_OD / 2
        assert r['room'][0] + half < r['x'] < r['room'][1] - half and r['ft'] < 100, k
        p = gf.part_by_id(r['part'])
        assert p.id in design.BEARING_WALLS
        ties = [s for *_x, kind, pid, s in st.sill_anchors(m) if kind == 'tie' and pid == p.id]
        assert min(abs(r['s'] - t) for t in ties) > 3.0, k                    # clear of the tie-downs' straps
    lv = runs['J13']
    assert abs(lv['s'] - gs.PANEL_S) > 7.25 + 1.5                             # not in the panel's stud bay
    # J9: under the overhang over the entry, past wall N, over the W end of W1
    x, y = runs['J9']['box']
    assert m.pt('N', 0)[1] < y < m.geo['B']['p0'][1] and m.geo['WR']['p0'][0] < x < m.pt('N', m.op_s['W1'][0])[0] + 1
    # the hole: 2" of wood under it, the foam over it, a third of the depth at most
    h = design.ROOF_LAYERS[1][1]
    assert gd.HOLE_UP - gd.HOLE / 2 >= 2.0 and gd.HOLE_UP + gd.HOLE / 2 <= h - design.ROOF_FOAM and gd.HOLE <= h / 3
    assert sorted(gs.DATA_PLATE, key=lambda j: int(j[1:])) == ['J1', 'J2'] + [f'J{n}' for n in range(4, 15, 2)]
    bx = {b[0]: b for b in gs.hbe_items(m)['boxes']}
    assert bx['J plate, 8 jacks'][3] - bx['J plate, 8 jacks'][2] == 4.0 and bx['J plate, 8 jacks'][2] - bx['receptacle 27'][3] > 4
    doc = _built()
    nos = [no for no, _ in gs.SHEETS]
    txt = {n: ' '.join(doc[nos.index(n)].get_text().replace('\xa0', ' ').replace('\xad', '-').split())
           for n in ('E-103', 'S-001', 'G-003', 'S-201', 'A-105')}
    for r in runs.values():
        assert f'{r["a"]}-{r["b"]}' in txt['E-103'] and f'{r["b"]}: ' in txt['E-103']
    assert 'J4-J5, J6-J7' in txt['E-103'] and 'question 19' in txt['E-103'] and 'G-003' in txt['E-103']
    assert '19. Data conduits to the eaves (E-103), 1-1/8" holes: four roof blocks' in txt['S-001']
    assert 'DATA CONDUITS TO THE EAVES (E-103)' in txt['G-003'] and 'rafter 1: E-103' in txt['S-201']
    assert 'In C2 and C3, high, against the wall' in txt['A-105'] and 'in C2, C3, then bay' in txt['E-103']
