"""X-9: a proposed gravity septic system for the septic designer and DOH-Duval (owner's request, 2026-12-28):
200 gpd, a concrete tank, chambers credited with more area than they cover, trenches of equal length, as far
from the big cedar as the ground allows.  Reference only: nobody has evaluated the soil or the water yet.

Everything stands in the parcel's own frame, ft: a along the S line from the parcel's SW corner, n inside it.
X-10 (owner, 2026-12-28): the same trenches with the tank along the office's S wall (ALT), which needs the house moved.
Rules: 62-6 F.A.C.; chamber ratings: Infiltrator's Florida manual stamped 2026-09-28 (notes/site-septic.md).
"""
import math

import fitz

import design as d
import gen_cmu2
import gen_sheets as gs
import gen_site as si
import gen_trees as gt
import titleblock as tb
from titleblock import BLACK, U

LOADING = 0.80                  # gpd per SF, trench in sand or fine sand (62-6.008 Table III)
CH = dict(name='Quick4 Equalizer 24 HD', l=4.0, w=16.0, h=11.0, inv=6.0, sf=8.57, cap=1.1)     # sf: two rows in a 36" trench;
#                                 cap: length of one end cap, ft, scaled from the manual's drawing
LP = dict(CH, name='Quick4 Equalizer 24 LP', h=8.0, inv=2.0, sf=7.80)
TRENCHES, PAIRS = 4, 4          # trenches; pairs of chambers in each
TW, GAP = 3.0, 2.0              # trench width and least clear ground between trenches, ft (62-6.014(5)(a))
TANK = dict(l=8.0, w=5.5, gal=900, drop=2.0, off=1.5, a=35.45)      # drop: inlet to outlet, in.; off: to a trench (62-6.014(5)(j))
# X-10: the house moved, ft E along the S line and N, not turned; the tank's near corner `along` the office's S wall from its SW
# corner and `off` it.  A study: the design's own place is SITE_S_FT, SITE_W_FT
# X-10 has the low chambers under a small mound, which the owner takes as acceptable (2026-12-28); one more pair in L4 makes up the area
ALT = dict(e=2.0, n=0.5, along=3.0, off=5.0, side=7.0, more=1)    # side: the inlet in the tank's N side, ft from its W end; more: pairs added to L4
ROOF_WATER = 15.0               # ft from the roof water's swale (62-6.005(1)(f))
PIT = 1.0                       # digging room round the tank, ft
FALL = 0.125                    # in. per ft, 4" pipe
COVER, WATER = 6.0, 24.0        # in.: soil over the chambers; trench floor to the wet-season water (62-6.014(5)(f), 62-6.006(2))
EST = (33.0, 26, 38)            # best estimate of the wet-season high and its range, in. below the ground (groundwater/facts.py)
SEEN = (35.0, '12-28')          # the highest bore hole reading so far, in. below the ground
CIRCLES = (1.0, 1.25, 1.5)      # ft of radius per inch of trunk (notes/trees.md)
PIPE, CHAMBER, TRENCH_C = (0.45, 0.2, 0.55), (0.80, 0.87, 0.97), (0.93, 0.90, 0.80)


def _rect(a, n, l, w):
    return [(a, n), (a + l, n), (a + l, n + w), (a, n + w)]


def _edge(ps, k=24):
    return [(p[0] + (q[0] - p[0]) * i / k, p[1] + (q[1] - p[1]) * i / k) for p, q in zip(ps, ps[1:] + ps[:1]) for i in range(k)]


def moved(m, e, n):
    """The placement with the house moved e ft E along the S line and n ft N of it, not turned."""
    P = si.Placement(m)
    ux, uy = si._unit(si.LINE_BOT, si.LINE_TOP)
    P.T = (P.T[0] + si.SURVEY_PT_FT * (e * ux + n * uy), P.T[1] + si.SURVEY_PT_FT * (e * uy - n * ux))
    return P


def _grow(ring, r):
    """A rectangle (its corners in order) with r more on every side."""
    u, v = si._unit(ring[0], ring[1]), si._unit(ring[1], ring[2])
    return [(q[0] + r * (a * u[0] + b * v[0]), q[1] + r * (a * u[1] + b * v[1])) for q, (a, b) in zip(ring, ((-1, -1), (1, -1), (1, 1), (-1, 1)))]


def layout(m, P=None, alt=False):
    """The system in the parcel's frame, with its levels, distances and areas.  alt: X-10, the trenches of X-9."""
    import gen_under
    base = layout(m) if alt else None
    P = moved(m, ALT['e'], ALT['n']) if alt else P
    P = P or si.Placement(m)
    fr = si.septic_frame(P)
    o, u, n_ = fr['o'], fr['uS'], fr['nS']
    loc = lambda q: ((q[0] - o[0]) * u[0] + (q[1] - o[1]) * u[1], (q[0] - o[0]) * n_[0] + (q[1] - o[1]) * n_[1])
    ft = lambda ps: [loc((x / 12, y / 12)) for x, y in ps]
    bldg, S = ft(P.ring()), si.SEPTIC_STAKES
    zf = si.zone_facts(m, P, max(q[0] for q in bldg) - ROOF_WATER if alt else None)     # X-10: the downspout lands at the S2 / E corner
    pc, pr = (lambda c, r, _arc: (loc(c), r))(*si.palm_arc(zf['stakes']))
    low = min(q[1] for q in bldg)
    corner = min(q for q in bldg if q[1] < low + 0.01)      # BD / S2, the corner nearest the field
    n0, L = S['D1'][1], PAIRS * CH['l'] + 2 * CH['cap']
    # L4 runs E along the S line until its corner is 5' from the building; the header stands W of it, L1 to L3 W of that
    e = corner[0] - math.sqrt(max(0.0, si.SEPTIC_SETBACK ** 2 - (corner[1] - n0 - TW) ** 2))
    hx = e - L - 0.95
    tr = {f'L{i + 1}': _rect(hx - 0.65 - L, n0 + i * (TW + GAP), L, TW) for i in range(TRENCHES - 1)}
    tr['L1'] = _rect(e - 2 * L - GAP, n0, L, TW)              # end to end with L4: as far apart as side by side
    tr[f'L{TRENCHES}'] = _rect(e - L, n0, L, TW)
    tank = _rect(TANK['a'], n0 + TW + TANK['off'], TANK['l'], TANK['w'])
    top = tank[2][1]
    co = ft([gs.dwv_routes(m)['co']['CO-1']])[0]
    y3 = n0 + (TRENCHES - 2) * (TW + GAP) + TW / 2
    sewer = [co, (tank[1][0] - 1.0, top + 1.6), (tank[1][0] - 1.0, top)]
    out = [(tank[0][0] + 0.95, top), (tank[0][0] + 0.95, y3), (hx, y3)]
    header = [(hx, y3 + CH['w'] / 24 + 0.2), (hx, n0 + TW / 2 - CH['w'] / 24 - 0.2)]
    if alt:
        hx, tr, header, y3 = base['hx'], dict(base['tr']), base['header'], base['out'][-1][1]
        q = tr[f'L{TRENCHES}'][0]
        tr[f'L{TRENCHES}'] = _rect(q[0], q[1], L + ALT['more'] * CH['l'], TW)
        import gen_stakes
        st = gen_stakes.stakes(m, -P.env)
        w0, w1 = ft([st['ST9'], st['ST8']])                      # the office's S wall, EIFS
        a_ = si._unit(w0, w1)
        at = lambda x, y: (w0[0] + x * a_[0] + y * a_[1], w0[1] + x * a_[1] - y * a_[0])      # along the wall, out from it
        x0, y0 = ALT['along'], ALT['off']
        tank = [at(x0, y0 + TANK['w']), at(x0 + TANK['l'], y0 + TANK['w']), at(x0 + TANK['l'], y0), at(x0, y0)]
        sewer = [co, at(x0 + ALT['side'], y0 - 1), at(x0 + ALT['side'], y0)]
        out = [at(x0, y0 + TANK['w'] / 2), (hx, y3)]
    ln = lambda p: sum(math.dist(a, b) for a, b in zip(p, p[1:]))
    # levels, in. below the finished grade at the house
    lv = dict(co=gen_under.drain_points(m)[-1][-1] - d.FF_GRADE)
    lv['tank_in'] = lv['co'] + ln(sewer) * FALL
    lv['tank_out'] = lv['tank_in'] + TANK['drop']
    lv['header'] = lv['tank_out'] + ln(out) * FALL
    floor = lambda c: max(lv['header'] + c['inv'], c['h'] + COVER)
    lv['floor'], lv['floor_lp'] = floor(CH), floor(LP)
    lv['mound'] = 0.0
    if alt:                                                      # the soil over the low chambers may stand above the ground
        lv['floor'] = lv['header'] + LP['inv']
        lv['mound'] = max(0.0, LP['h'] + COVER - lv['floor'])
    lv['water'], lv['water_lp'] = lv['floor'] + WATER, lv['floor_lp'] + WATER
    # distances, ft
    uW = (fr['uW'][0] * u[0] + fr['uW'][1] * u[1], fr['uW'][0] * n_[0] + fr['uW'][1] * n_[1])
    toW = lambda q: q[0] * uW[1] - q[1] * uW[0]
    seg = lambda q, ring: min(si._seg_dist(q, a, b) for a, b in zip(ring, ring[1:] + ring[:1]))
    near = lambda R, f: min(f(q) for q in _edge(R))
    ced = gt.TREES[0]
    allt = list(tr.values())
    water = ft([m.pt('S2', (d._L2B[0] - m.geo['S2']['p0'][0]) * m.geo['S2']['u'][0] + (d._L2B[1] - m.geo['S2']['p0'][1]) * m.geo['S2']['u'][1], -P.env)])[0]
    dist = dict(
        s=min(q[1] for R in allt for q in R), w=min(near(R, toW) for R in allt), bldg=min(near(R, lambda q: seg(q, bldg)) for R in allt),
        tank_bldg=near(tank, lambda q: seg(q, bldg)), tank_s=min(q[1] for q in tank),
        trench=min(near(p, lambda q: seg(q, r)) for i, p in enumerate(allt) for r in allt[:i]),
        tank_trench=min(near(tank, lambda q: seg(q, r)) for r in allt),
        palm=min(near(R, lambda q: math.dist(q, pc)) for R in allt + [tank]) - pr,
        palm_pipe=min(math.dist(q, pc) for p in (out, header) for a, b in zip(p, p[1:]) for q in _edge([a, b])) - pr,
        cedar=min(near(R, lambda q: math.dist(q, ced['at'])) for R in allt), cedar_tank=near(tank, lambda q: math.dist(q, ced['at'])),
        cedar_edge=near(tank, lambda q: math.dist(q, ced['at'])) - ced['dbh'], tank_palm=near(tank, lambda q: math.dist(q, pc)) - pr,
        pit_palm=near(_grow(tank, PIT), lambda q: math.dist(q, pc)) - pr, pit_cedar=near(_grow(tank, PIT), lambda q: math.dist(q, ced['at'])) - ced['dbh'],
        water=min(near(R, lambda q: math.dist(q, water)) for R in allt), oak=min(near(R, lambda q: math.dist(q, gt.OAK['at'])) for R in allt) - gt.OAK['dbh'] / 24)
    # the cedar's root circles: share of the area dug (trenches, tank with 1' round it, pipes 1' wide)
    pit = _grow(tank, PIT)
    strip = lambda a, b: gen_cmu2.offset_pline([a, b], 0.5) + gen_cmu2.offset_pline([a, b], -0.5)[::-1]
    dug = allt + [pit] + [strip(a, b) for p in (sewer, out, header) for a, b in zip(p, p[1:])]

    def inside(R, r):
        """Area of the convex ring R inside the cedar's circle of radius r."""
        c = [(ced['at'][0] + r * math.cos(math.radians(t)), ced['at'][1] + r * math.sin(math.radians(t))) for t in range(360)]
        s = sum(p[0] * q[1] - q[0] * p[1] for p, q in zip(R, R[1:] + R[:1]))
        for p, q in zip(R, R[1:] + R[:1]) if s > 0 else zip(R[::-1], R[::-1][1:] + R[::-1][:1]):
            c = si._clip_half(c, si._side(p, q)) if c else c
        return si._poly_area(c) if len(c) > 2 else 0.0
    roots = {k: 100 * sum(inside(R, k * ced['dbh']) for R in dug) / (math.pi * (k * ced['dbh']) ** 2) for k in CIRCLES}
    need = si.septic_required(LOADING, 0.0)
    pairs = TRENCHES * PAIRS + (ALT['more'] if alt else 0)
    ch, n_ch = LP if alt else CH, 2 * pairs
    return dict(P=P, fr=fr, zf=zf, tr=tr, tank=tank, sewer=sewer, out=out, header=header, co=co, lv=lv, dist=dist, roots=roots, palm=(pc, pr),
                bldg=bldg, L=L, hx=hx, need=need, n_ch=n_ch, ch=ch, sf=n_ch * ch['sf'], sf_lp=n_ch * LP['sf'], floor_sf=pairs * CH['l'] * TW,
                open_need=si.UNOBSTRUCTED * need, open=zf['area'] + zf['exp_area'] - TANK['l'] * TANK['w'], water_at=water, toW=toW,
                pipe=ln(sewer) + ln(out), base=base)


def _plan_pt(f, q):
    fr = f['fr']
    return f['P'](tuple(12 * (fr['o'][i] + q[0] * fr['uS'][i] + q[1] * fr['nS'][i]) for i in (0, 1)))


def _section_det(f):
    """1: across two trenches; z = 0: finished grade, in."""
    ch, mo = f['ch'], f['lv']['mound']
    det, w, g, z = gs.Det(24), TW * 12, GAP * 12, -f['lv']['floor']
    x1 = 2 * w + g
    det.rect(-8, z - 9, x1 + 8, 0, fill='#efe6d2', stroke='none')
    for x in (0, w + g):
        det.rect(x, z, x + w, 0, fill='#f8f3e6', stroke='#7a6a45', sw=0.8, extra='stroke-dasharray="5 3"')
        for c in (x + ch['w'] / 2, x + w - ch['w'] / 2):
            h, r = ch['h'], ch['w'] / 2
            pts = [(c - r, z), (c - r + 1.2, z + h * 0.55), (c - r + 3.2, z + h * 0.9), (c - 2.5, z + h), (c + 2.5, z + h), (c + r - 3.2, z + h * 0.9),
                   (c + r - 1.2, z + h * 0.55), (c + r, z)]
            det.poly(pts, fill='#ccdef7', stroke='#1f3f8f', sw=1.4)
            det.out.append(f'<circle cx="{c * det.Q:.1f}" cy="{-(z + ch["inv"] + 2) * det.Q:.1f}" r="{2 * det.Q:.1f}" fill="#fff" stroke="#6b2f86" stroke-width="1.1"/>')
    if mo:
        det.poly([(-8, 0), (0, mo), (x1, mo), (x1 + 8, 0)], fill='#dcc9a0', stroke='#7a6a45', sw=1.0)
    det.line([(-8, 0), (x1 + 8, 0)], sw=1.8)
    if mo:
        det.leader((w + g / 2, mo / 2), (w + g / 2 - 5, 4), f'{gs.fin(round(mo * 2) / 2)} mound', col='#7a5a10')
    det.dim((0, z), (w, z), (0, -5), "3'-0\"")
    det.dim((w, z), (w + g, z), (0, -5), "2'-0\"")
    det.dim((w + g, z), (x1, z), (0, -5), "3'-0\"")
    det.dim((w + 3.5, z), (w + 3.5, 0), (0.01, 0), '')
    det.text((w + 5.2, z / 2 - 1), gs.fin(round(-z * 2) / 2), 8, weight='bold', fill='#0b5d3b')
    det.leader((ch['w'] / 2, z + ch['inv'] + 2), (6, 8), f'4" inlet, {ch["inv"]:g}" up', col='#6b2f86')
    det.leader((w + g + w - ch['w'] / 2, z + ch['h'] - 1), (w + g + 6, 8), '2 rows a trench', col='#1f3f8f')
    return det


def _levels_det(f):
    """2: heights true, lengths shortened; x: in., z = 0: finished grade at the house."""
    lv, det, pv, k = f['lv'], gs.Det(24), '#6b2f86', lambda v: gs.fin(round(v * 2) / 2)
    X1, low = 232, -lv['water'] - 8
    det.rect(0, low, X1, 0, fill='#efe6d2', stroke='none')
    det.rect(0, low, X1, -lv['water'], fill='#cfe3f5', stroke='none')
    det.rect(0, -d.EDGE_D + d.FF_GRADE, 14, d.FF_GRADE, fill='#d6d6d6', sw=0.8)
    det.text((1.5, 1.5), 'ADU', 8, weight='bold')
    det.line([(14, 0), (X1, 0)], sw=1.8)
    t = 4.0
    pipe = lambda x0, z0, x1, z1: det.poly([(x0, -z0), (x1, -z1), (x1, -z1 + t), (x0, -z0 + t)], fill='#eadcf2', stroke=pv, sw=0.9)
    pipe(14, lv['co'] - 0.1, 62, lv['tank_in'])
    det.rect(62, -46, 112, -2, fill='#e2e2e2', sw=1.4)
    det.rect(65, -43, 109, -5, fill='#fff', sw=0.8)
    det.rect(65, -43, 109, -lv['tank_out'], fill='#dfeaf0', stroke='none')
    det.rect(91, -43, 93, -8, fill='#e2e2e2', sw=0.7)
    det.text((78, -30), 'TANK', 8, anchor='middle', weight='bold')
    pipe(112, lv['tank_out'], 146, lv['header'])
    pipe(146, lv['header'], 160, lv['header'])
    z = -lv['floor']
    if lv['mound']:
        det.poly([(150, 0), (160, lv['mound']), (226, lv['mound']), (X1, 0)], fill='#dcc9a0', stroke='#7a6a45', sw=1.0)
    det.rect(160, z, 226, z + f['ch']['h'], fill='#ccdef7', stroke='#1f3f8f', sw=1.4)
    det.text((193, z + 4), 'CHAMBERS', 8, anchor='middle', weight='bold', fill='#1f3f8f')
    det.line([(0, -lv['water']), (X1, -lv['water'])], stroke='#1f5f8f', sw=1.4, extra='stroke-dasharray="7 3"')
    det.line([(112, -SEEN[0]), (X1, -SEEN[0])], stroke='#c00000', sw=1.4, extra='stroke-dasharray="2 2"')
    det.dim((168, -lv['water']), (168, z), (0.01, 0), '')
    det.text((165.5, -27.5), '24" least', 8, weight='bold', fill='#0b5d3b', anchor='end')
    det.text((X1 - 1, -SEEN[0] + 1.2), f'water seen {SEEN[1]}: {SEEN[0]:g}"', 8, anchor='end', fill='#c00000', weight='bold')
    det.text((116, -lv['water'] - 5.8), f'WET-SEASON WATER: {k(lv["water"])} OR DEEPER', 8, fill='#1f5f8f', weight='bold')
    for x, v, lab in ((26, lv['co'], 'CO-1'), (62, lv['tank_in'], 'in'), (112, lv['tank_out'], 'out'), (152, lv['header'], 'header'), (226, lv['floor'], 'floor')):
        det.leader((x, -v), (x - 2, 5), f'{lab} {k(v)}', anchor='start' if x < 200 else 'end', col='#333')
    return det


def _inch(v):
    """A length under a foot in whole inches, others as _fi."""
    return si._fi(v) if v >= 1 else gs.fin(round(12 * v))


def _alt_notes(f):
    """X-10's notes."""
    fi, ds, b, k = si._fi, f['dist'], f['base'], lambda v: gs.fin(round(v * 2) / 2)
    return [
        ('STATUS', ['A study beside X-9. Not in the permit set. NOT DECIDED: the house would have to move; every other sheet shows it as staked. '
                    'Nobody has evaluated the soil or the wet-season water yet.']),
        ('THE HOUSE MOVES', [
            f'{fi(ALT["e"])} E along the S line and {_inch(ALT["n"])} N, not turned (dotted: as staked). As staked the tank would stand about 10" inside the palm\'s circle.',
            'Good for the big cedar, bad for the red maple: the house and its digging then take about 10% of the maple\'s 15\' circle, not 5%. Arborist first.']),
        ('TANK', [
            f'{TANK["gal"]} gal, {fi(TANK["l"])} x {fi(TANK["w"])} at most, its long side along the office\'s S wall: near corner {fi(ALT["along"])} E of the office\'s SW corner, {fi(ALT["off"])} out.',
            'Inlet in its N side, at the E end; outlet at the W end. An end inlet: about 5\' more pipe, trenches 1/2" lower.',
            f'The hole, {fi(PIT)} larger all round, cuts {_inch(-ds["pit_palm"])} into the palm\'s circle. It is deeper than the slab edge and in ground water: '
            'shore it; the EOR checks it first. Fill the tank at once and hold it down.']),
        ('CHAMBERS AND MOUND', [
            f'Infiltrator {LP["name"]}, {LP["h"]:g}" high. Four equal trenches give {TRENCHES * PAIRS * 2 * LP["sf"]:.1f} SF of {f["need"]:.0f}, so L4 has one pair more.',
            f'{k(f["lv"]["mound"])} of soil on top makes the {COVER:g}" of cover (owner: a small mound is acceptable). None N of L3, toward the cedar. '
            'Designer: do a mound\'s shoulders and slopes apply?']),
        ('WHAT IT GAINS', [
            f'{b["pipe"] - f["pipe"]:.0f}\' less pipe: header and trench floor {k(b["lv"]["header"] - f["lv"]["header"])} higher than on X-9 with the same chambers and mound. '
            f'It is still {k(f["lv"]["water"] - SEEN[0])} short of the water seen on {SEEN[1]}, in the dry season.']),
        ('FIRST', ['Tape the bush to be kept: the tank covers stake ST6 of C-101, and L4 stands E of the stakes. Tape the office wall to the palm.'])]


def write_wall_tank(m, doc, sheet_of='Reference'):
    """X-10."""
    return write_septic(m, doc, sheet_of, alt=True)


def write_septic(m, doc, sheet_of='Reference', alt=False):
    """X-9; alt: X-10."""
    f = layout(m, alt=alt)
    P, lv, ds, k = f['P'], f['lv'], f['dist'], lambda v: gs.fin(round(v * 2) / 2)
    fi = si._fi
    name = ('X-10', sheet_of, 'SEPTIC: TANK AT THE OFFICE WALL', 'Alternate to X-9; the house moved') if alt else (
        'X-9', sheet_of, 'SEPTIC: PROPOSED LAYOUT', 'By gravity, away from the big cedar')
    sh = tb.new_sheet(doc, gs.fields(*name, scale='As noted', file='cmu2/gen_septic.py'), notes=_alt_notes(f) if alt else [
        ('STATUS', ['A proposal for the septic designer and DOH-Duval. Not in the permit set. '
                    'Nobody has evaluated the soil or the wet-season water yet.']),
        ('GRAVITY: NOT SETTLED', [
            f'It works only if the evaluator puts the wet-season water {k(lv["water"])} or more below the finished grade. The bore hole showed {SEEN[0]:g}" on {SEEN[1]}, '
            f'in the dry season; the best estimate for the wet one is {EST[0]:g}", {EST[1]}" to {EST[2]}". If it is higher: a higher floor and yard, or a pump.']),
        ('THE OWNER DECIDES', [
            'L4 and the tank stand E of the install zone of C-101, in ground kept for the expansion only. That is what keeps the digging away from the cedar. '
            'Nothing stands inside the palm\'s circle.']),
        ('CEDAR', [
            f'No trench or tank within 25\' of the middle of its trunk; the nearest is L3, {fi(ds["cedar"])}.',
            'Dig L3 from its S side: no machine, spoil or fill N of it.']),
        ('TANK', [
            f'{TANK["gal"]} gal, precast concrete, two compartments, DEP approved, {fi(TANK["l"])} x {fi(TANK["w"])} at most, outlet filter, lids within 8" of the grade.',
            'It stands in ground water: fill it at once and hold it down. Shore the hole; the EOR checks it against the footing.']),
        ('TRENCHES', [
            f'Infiltrator {CH["name"]}, two rows in each 36" trench, {PAIRS} chambers a row. Floor and 4" header level.',
            'Soil cover 6" least. No driving or parking on them.']),
        ('FIRST', ['Take down the dead oak and take its roots out of L1. Ask both neighbors about wells: none may be within 75\' of a trench or the tank.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g, fs = 8 * U, 6.0                                          # 1" = 30' -> 5'
    pg = lambda q: _plan_pt(f, q)
    clip = fitz.Rect(700, 436, 826, 560) if alt else fitz.Rect(700, 440, 826, 564)
    src = fitz.open(si.SURVEY)
    v = si.View(page, clip, fs, (dr.x0 + g, dr.y0 + g + 16 * U))
    v.base(src, fade=0.75)
    pen.text((v.rect.x0, v.rect.y0 - 5 * U), 'LAYOUT', 11, 'tbb')
    pen.text((v.rect.x0 + pen.width('LAYOUT', 'tbb', 11 * U) + 8 * U, v.rect.y0 - 5 * U), '1" = 5\' on ANSI C', 9)
    ced, kf = gt.TREES[0], si.SURVEY_PT_FT
    cx, cy = pg(ced['at'])
    for i, c in enumerate(CIRCLES):
        r = c * ced['dbh'] * kf
        ring = [(cx + r * math.sin(math.pi * j / 180), cy - r * math.cos(math.pi * j / 180)) for j in range(361)]
        if not i:
            v.poly(si._clip_poly(ring[:-1], clip), color=None, fill=(0.9, 0.96, 0.88), w=0)
        run = []
        for q in ring + [None]:
            if q and clip.contains(fitz.Point(q)):
                run.append(q)
            elif len(run) > 1:
                page.draw_polyline([v(q_) for q_ in run], color=gt.LEAF, width=0.9 if not i else 0.6, dashes='[4 3] 0' if not i else '[2 4] 0')
                run = []
            else:
                run = []
    for a_, b_ in ((si.LINE_TOP, si.LINE_BOT), (si.BOT_LEFT, si.LINE_BOT)):
        s = si._clip_seg(a_, b_, clip)
        page.draw_line(v(s[0]), v(s[1]), color=BLACK, width=1.6)
    cut = lambda pts: si._clip_poly([P(p) for p in pts], clip)
    if alt:
        P0 = f['base']['P']
        v.poly(si._clip_poly([P0(p) for p in P0.ring()], clip), color=(0.45, 0.45, 0.45), w=0.8, dashes='[1 3] 0')
    v.poly(cut(P.ring()), color=si.BLUE, w=1.4, fill=(0.93, 0.93, 0.93), fill_opacity=0.6)
    for s in gen_cmu2.door_slabs(m):
        c = cut(s['pts'])
        if len(c) > 2:
            v.poly(c, color=si.SLAB_C, w=0.7, fill=si.SLAB_FILL)
    zf = f['zf'] if not alt else dict(f['zf'], exp=si._clip_half(f['zf']['exp'], lambda q: P((12 * q[0], 12 * q[1]))[1] - clip.y0))   # it runs out of the view
    si._zone_draw(pen, v, P, zf, label=False)
    pc, pr = f['palm']
    o = v(pg(pc))
    page.draw_circle(o, pr * kf * fs, color=gt.LEAF, width=0.8, dashes='[3 2] 0')
    for i in range(8):
        a = math.radians(45 * i + 10)
        page.draw_line(o, (o[0] + 6 * U * math.cos(a), o[1] + 6 * U * math.sin(a)), color=gt.LEAF, width=1.0)
    pen.text((o[0], o[1] + 17 * U), 'palm', 8, color=gt.LEAF, align='center')
    for c in CIRCLES:                                            # their radii, near the W line
        r, t = c * ced['dbh'] * kf, math.radians(100)
        q = v((cx + r * math.sin(t), cy - r * math.cos(t)))
        s = f"{c * ced['dbh']:.0f}'"
        w = pen.width(s, 'tbb', 8 * U)
        page.draw_rect(fitz.Rect(q[0] - w / 2 - 2 * U, q[1] - 7.5 * U, q[0] + w / 2 + 2 * U, q[1] + 2 * U), color=None, fill=(1, 1, 1))
        pen.text(q, s, 8, 'tbb', color=gt.LEAF, align='center')
    # the system
    V = lambda q: v(pg(q))
    page.draw_polyline([V(q) for q in f['tank']], color=BLACK, fill=(0.86, 0.86, 0.86), width=1.4, closePath=True)
    for n_, R in f['tr'].items():
        page.draw_polyline([V(q) for q in R], color=(0.48, 0.42, 0.27), fill=TRENCH_C, width=0.8, dashes='[4 2] 0', closePath=True)
        for j in range(2):
            y0 = R[0][1] + j * (TW - CH['w'] / 12)
            for i in range(round((R[1][0] - R[0][0] - 2 * CH['cap']) / CH['l'])):
                c = _rect(R[0][0] + CH['cap'] + i * CH['l'], y0, CH['l'], CH['w'] / 12)
                page.draw_polyline([V(q) for q in c], color=si.BLUE, fill=CHAMBER, width=0.7, closePath=True)
        a, b = V(si._mid(R[0], R[3])), V(si._mid(R[1], R[2]))
        si._text_along(pen, si._mid(a, b), a, b, n_, 11, si.BLUE, 'tbb', off=-4.0, bg=True)
        # its two inlets
        w_end = n_ == f'L{TRENCHES}'
        for j in range(2):
            y = R[0][1] + CH['w'] / 24 + j * (TW - CH['w'] / 12)
            page.draw_line(V((f['hx'], y)), V((R[0][0] + 0.3 if w_end else R[1][0] - 0.3, y)), color=PIPE, width=2.4)
    for p in (f['sewer'], f['out'], f['header']):
        s = [V(q) for q in p]
        if p is f['sewer']:                                      # CO-1 may lie above the view
            s = [v(q) for q in (si._clip_seg(pg(p[0]), pg(p[1]), clip) or (pg(p[0]), pg(p[1])))] + s[2:]
        page.draw_polyline(s, color=PIPE, width=2.8)
    a, b = V(si._mid(f['tank'][0], f['tank'][3])), V(si._mid(f['tank'][1], f['tank'][2]))
    for i, s in enumerate((f'{TANK["gal"]} GAL TANK', 'concrete')):
        si._text_along(pen, si._mid(a, b), a, b, s, 8, BLACK, 'tb' if i else 'tbb', off=2.0 - 10.0 * i)
    co = V(f['co'])
    page.draw_circle(co, 3.5 * U, color=PIPE, fill=(1, 1, 1), width=1.2)
    pen.text((co[0] - 7 * U, co[1] + 3 * U), 'CO-1', 8, 'tbb', color=PIPE, align='right')
    r = ced['dbh'] / 24 * kf * fs
    q = v((cx, cy))
    page.draw_circle(q, r, color=gt.BROWN, fill=(0.72, 0.55, 0.35), width=1.2)
    pen.text((v.rect.x0 + 5 * U, q[1] - r - 14 * U), 'BIG CEDAR', 9, 'tbb', color=gt.LEAF)
    pen.text((v.rect.x0 + 5 * U, q[1] - r - 4 * U), f'{ced["dbh"]:.0f}" trunk', 8, color=gt.LEAF)
    q, r = V(gt.OAK['at']), gt.OAK['dbh'] / 24 * kf * fs
    page.draw_circle(q, r, color=gt.BROWN, fill=(1, 1, 1), width=1.0, dashes='[2 2] 0')
    pen.text((q[0], q[1] + 3 * U), 'oak', 8, color=gt.BROWN, align='center')
    # distances
    T1, T3, T4, tk = f['tr']['L1'], f['tr']['L3'], f['tr'][f'L{TRENCHES}'], f['tank']
    x = T1[0][0] + 1.6
    si._dim(pen, V((x, 0)), V((x, T1[0][1])), fi(ds['s']), color=si.RED, bg=True)
    x = T4[1][0] - 2.0
    si._dim(pen, V((x, 0)), V((x, T4[0][1])), fi(ds['s']), color=si.RED, bg=True)
    near = min(_edge(T3), key=lambda q_: math.dist(q_, ced['at']))
    si._dim(pen, V(ced['at']), V(near), fi(ds['cedar']), color=gt.LEAF, bg=True, at=0.45)
    a, b = V((T4[0][0], T4[0][1] - 1.1)), V((T4[1][0], T4[1][1] - 1.1))
    si._dim(pen, a, b, fi(T4[1][0] - T4[0][0]), color=si.RED, bg=True, size=8, off=-3.5, at=0.42)
    if alt:
        t, mid = f['tank'], si._mid
        n_ = si._unit(t[1], t[2])
        foot = lambda q: V((q[0] + n_[0] * ds['tank_bldg'], q[1] + n_[1] * ds['tank_bldg']))
        q = mid(t[3], t[2], 0.3)
        si._dim(pen, V(q), foot(q), fi(ds['tank_bldg']), color=si.RED, bg=True, size=8, at=0.72)
        c, pr_ = f['palm'][0], f['palm'][1]
        a, b = (c[0] + n_[0] * pr_, c[1] + n_[1] * pr_), (c[0] + n_[0] * (pr_ + ds['tank_palm']), c[1] + n_[1] * (pr_ + ds['tank_palm']))
        page.draw_line(V(a), V(b), color=si.RED, width=1.6)
        q = (V(c)[0] - 43 * U, V(c)[1] - 66 * U)
        page.draw_line(V(mid(a, b)), (q[0] + 30 * U, q[1] + 12 * U), color=si.RED, width=0.6)
        for i, t_ in enumerate((f'{_inch(ds["tank_palm"])} to the', 'palm\'s circle')):
            pen.text((q[0], q[1] + i * 9 * U), t_, 8, 'tbb', color=si.RED)
    page.draw_rect(v.rect, color=BLACK, width=0.5)
    si._survey_north(page, pen, (v.rect.x0 + 40 * U, v.rect.y0 + 90 * U))
    tb.scale_bar(pen, v.rect.x0, v.rect.y1 + 16 * U, kf * fs / 12, 10)
    # beside it: the section and the tables
    x, w = v.rect.x1 + 14 * U, dr.x1 - g - v.rect.x1 - 14 * U
    y = v.rect.y0
    tab = lambda head, cols, rows: tb.table_block(pen, x, y, head, cols, rows, width=w)[1] + 18 * U
    y += tab('SIZE', ['ITEM', 'VALUE'], [
        ('Flow, 2 bedrooms', f'{si.SEPTIC_FLOW_GPD} gpd'), ('Fine sand, trench', f'{LOADING:.2f} gpd per SF'), ('Needed', f'{f["need"]:.0f} SF'),
        *([('Trenches', f'3 of {fi(f["L"])}, L4 {fi(T4[1][0] - T4[0][0])}')] if alt else []),
        ('One chamber, two rows', f'{f["ch"]["sf"]:.2f} SF'), (f'{f["n_ch"]} chambers', f'{f["sf"]:.0f} SF'),
        ('Trench floor they cover', f'{f["floor_sf"]:.0f} SF'), ('Credit', f'{100 * f["sf"] / f["floor_sf"]:.0f}%'),
        ('Open ground, 1.5 x needed', f'{f["open_need"]:.0f} SF'), ('Open ground here', f'{f["open"]:.0f} SF')])
    y += tab('DISTANCES', ['', 'LEAST', 'HERE'], [
        ('Trench to S line', "5'-0\"", fi(ds['s'])), ('Trench to W line', "5'-0\"", fi(ds['w'])), ('Trench to building', "5'-0\"", fi(ds['bldg'])),
        ('Tank to building', "5'-0\"", fi(ds['tank_bldg'])), ('Tank to trench', "1'-6\"", fi(ds['tank_trench'])), ('Trench to trench', "2'-0\"", fi(ds['trench'])),
        *([('Tank to palm\'s circle', '-', _inch(ds['tank_palm'])), ('Tank to cedar\'s 25\' circle', '-', fi(ds['cedar_edge']))] if alt else []),
        ('Trench to water line', "10'-0\" *", fi(ds['water']))])
    pen.text((x, y - 8 * U), '* less if the line is Schedule 40 or sleeved: it is to be', 8)
    y += 10 * U
    if alt:
        b_ = f['base']
        y += tab('AGAINST X-9', ['BELOW THE GRADE', 'X-9', 'THIS'], [
            ('Pipe, house to header', f'{b_["pipe"]:.0f}\'', f'{f["pipe"]:.0f}\''),
            *((t, k(b_['lv'][q]) if b_['lv'][q] else 'none', k(lv[q])) for t, q in (('Into the tank', 'tank_in'), ('Header', 'header'), ('Trench floor', 'floor'), ('Mound over the trenches', 'mound'), ('Water, at least', 'water')))])
    else:
        y += tab('BIG CEDAR: ROOT CIRCLE DUG UP', ['CIRCLE', 'THIS', 'WHOLE ZONE'],
                 [(f"{c * ced['dbh']:.0f}'", f'{f["roots"][c]:.0f}%', f'{100 * z:.0f}%') for c, z in zip(CIRCLES, _zone_share(f))])
    y += tab('WATER: DOES GRAVITY WORK?', ['WET-SEASON DEPTH', 'GRAVITY'], [
        (f'{k(lv["water"])} or more', 'as drawn'), *([] if alt else [(f'{k(lv["water_lp"])} or more', '8" high chambers *')]),
        *((f'{a:g}" {t}', f'{k(lv["water"] - a)} too high') for a, t in ((SEEN[0], f'seen {SEEN[1]}'), (EST[0], 'best estimate'), (21.0, 'Albany soil'), (12.0, 'Sapelo soil')))])
    if not alt:
        pen.text((x, y - 8 * U), f'* {LP["name"]}: {f["sf_lp"]:.1f} SF, a hair under {f["need"]:.0f}', 8)
    y += 8 * U
    assert y < dr.y1 - 150 * U, (y, dr)
    pr = gs.place_det(sh, _section_det(f), fitz.Rect(x, y, dr.x1 - g, dr.y1 - 2 * U), '1  ACROSS TWO TRENCHES', '', align='top', halign='left')
    lo = gs.place_det(sh, _levels_det(f), fitz.Rect(v.rect.x0, v.rect.y1 + 34 * U, v.rect.x1, dr.y1 - 2 * U), '2  LEVELS',
                 '. Heights only, below the finished grade at the house; lengths shortened', align='top', halign='left')
    if sh['overflow']:                                          # the notes that did not fit the strip, under the section
        sh['overflow'] = tb.notes_block(pen, fitz.Rect(x, pr.y1 + 46 * U, dr.x1 - g, dr.y1 - 4 * U), sh['overflow'])
    if sh['overflow']:                                          # and then under the levels
        sh['overflow'] = tb.notes_block(pen, fitz.Rect(v.rect.x0, lo.y1 + 46 * U, v.rect.x1, dr.y1 - 4 * U), sh['overflow'])
    src.close()
    return sh


def _zone_share(f):
    """Share of each root circle if the whole install zone of C-101 were dug."""
    o, u, n = f['fr']['o'], f['fr']['uS'], f['fr']['nS']
    Z, at, out = f['zf']['zone'], gt.TREES[0]['at'], []
    c0 = tuple(o[i] + at[0] * u[i] + at[1] * n[i] for i in (0, 1))
    for c in CIRCLES:
        r = c * gt.TREES[0]['dbh']
        ring = [(c0[0] + r * math.cos(math.radians(t)), c0[1] + r * math.sin(math.radians(t))) for t in range(360)]
        part = Z
        for a, b in zip(ring, ring[1:] + ring[:1]):
            part = si._clip_half(part, si._side(a, b)) if part else part
        out.append(si._poly_area(part) / (math.pi * r * r) if len(part) > 2 else 0.0)
    return out
