"""Structural steel, first pass: S-001 notes + bar schedule, S-102 slab and
foundation steel, S-301 / S-302 wall steel, S-501 / S-502 details.

Every bar, lap, spacing and anchor here is a STARTING GUESS for the engineer of
record (EOR) to confirm, change or replace: nothing in this file is designed.
What the file does work out from the model is where the steel must NOT be: each
pipe, duct, conduit, box and opening gets a keep-out zone (KO), wall bars only
stand in block cells no hole needs, and what cannot be settled that way is
listed on the sheets.

Wall positions: s = inches along the exterior block face from the run's start
corner (clockwise walk, cmu2_model); n = inches in from that face; z AFF."""
import math

import fitz

import design as d
import gen_cmu2
import gen_sheets as gs
import titleblock as tb
from cmu2_model import MOD, Model, add, fmt_fi, fmt_in
from titleblock import PLAN_K, PLAN_RATIO, PLAN_SCALE, U, new_sheet, notes_block, table_block

FILE = 'cmu2/gen_struct.py'
CREDIT = tb.DRAWN_BY
C_BAR, C_KO, C_BOX = '#c0392b', gs.C_EOR, gs.C_EL
C_CONC, C_BLOCK, C_GROUT, C_SOIL = '#e8cf8f', '#f3f3f3', '#cfcfcf', '#efe6d2'
C_WOOD, C_FOAM = '#f3e3c3', '#fdf3c8'

# ---- starting values (EOR to confirm) ------------------------------------
BAR_OC = 48.0                 # wall bars: grouted cells at most this far apart
CELL_HALF = 2.6               # half the clear width of a cell in 8" block
COVER_EDGE = 3.0              # concrete cast against soil
EDGE_BARS_N = (3.4, 12.6)     # slab edge, bottom bars: in from the outside face
EDGE_BAR_Z = -d.EDGE_D + COVER_EDGE + 0.3
EDGE_TOP_Z = -2.3
TIE_IN = 2.5                  # tie beam bars: centre up from its bottom
PLATE_T = 1.5                 # treated plate in the top of every beam, d.RAFTER_SEAT proud of it (S-502)
TIE_TOP = PLATE_T + 2.4       # top bars: centre below the ceiling plane (plate, cover, tie)
HOOK_TOP = TIE_TOP + 0.4      # wall bars end, hooked, just under them
TIE_CORE = 12.0               # where the block steps, all four bars run with the slope
                              # inside this depth under the roof plane
LAP_MAS = {4: 24, 5: 30}      # masonry, 48 bar diameters
LAP_CONC = {4: 29, 5: 36}     # concrete, ACI 318 class B, f'c 3,000, bottom bars
SLAB_L_OC, SLAB_L_IN = 24.0, 36.0     # #4 slab-to-edge bars: spacing, reach into the slab
HOLDDOWN_OC = 48.0            # bearing wall: a tie-down at every third rafter
KO6_DEEP = 4.0                        # bearing footing deepened under the kitchen drain
JOG_N = 8.5                   # the inside edge bars where a pipe rises in the edge
BOLT_OC, BOLT_END = 32.0, 6.0         # 5/8" sill anchors, bearing wall
ANCHOR_CLEAR = 8.0            # sill anchors and tie-downs to the centre of any keep-out
LUMBER_MAX = 240.0            # longest rafter most yards stock


# ==========================================================================
# what needs a hole or a pocket (positions from the model and the MEP sheets)
# ==========================================================================
def surface_boxes(m: Model):
    """The boxes on the face of the block (gs.SURFACE_RECEPT, CMU2-9), as boxes(): they need no cell
    and no hole, so no bar has to miss them and the wall sheets do not show them."""
    tag = {spec[1:3]: t for spec, t, _k in gs.MEP_RECEPT}
    return [dict(run=q[0], s=float(q[1]), z=z, w=gs.SM_BOX[box][0], h=gs.SM_BOX[box][1], side='in', tag=tag[q])
            for q, (z, box, _how) in gs.SURFACE_RECEPT.items()]


def boxes(m: Model):
    """Electrical boxes set in the block and poured walls: dicts with run, s, z, w,
    h, side 'in' | 'out', tag.  Heights are typical ones where E-101 / E-102
    give none.  Not the surface ones."""
    zs = {'K-A': 48, 'K-C': 48, '16': 18, '26': 18, '5-7': 48}      # K-A: over the W1 counter
    out = []
    for spec, tag, kind in gs.MEP_RECEPT:
        if spec[0] not in ('run', 'ext') or spec[1:3] in gs.SURFACE_RECEPT:
            continue
        z = gs.RECEPT_Z.get(spec[1:3]) or zs[tag]
        out.append(dict(run=spec[1], s=float(spec[2]), z=z, w=4.0 if kind == '2g' else 3.0,
                        h=4.0, side='out' if spec[0] == 'ext' else 'in', tag=tag))
    out.append(dict(run='N', s=gs.PIER_SWITCH_X - d.N_X0, z=48, w=6.5, h=4.0, side='in', tag='switches'))
    out.append(dict(run='E', s=gs.REC_SVC_S, z=gs.REC_SVC_Z, w=3.0, h=4.0, side='out', tag='26'))
    for run, s_, tag in gs.DOOR_LIGHTS:
        out.append(dict(run=run, s=s_, z=gs.DOOR_LIGHT_Z, w=4.0, h=4.0, side='out', tag=tag))
    return out


def cove_drops(m: Model):
    """Boxes in block fed from a cove (CMU2-25): [(box, z, z0, z1)].  A conduit runs in the box's own cell
    from the box up to a hole in the inside face of the top course, centre z: under the tie beam (z1) and
    over the cove's bottom board (z0), so the cove hides it, and not on a bed joint."""
    fr = {r[0]: r for r in gs.cove_runs(m)}
    out = []
    for q in boxes(m):
        if wire_from(q) != 'cove':
            continue
        name, h = {'W': ('KITCHEN W', d.WH_COVE_H), 'E': ('LIVING E', gs.C4_COVE['h'])}[q['run']]
        _n, _r, s0, s1, top = fr[name][:5]
        assert s0 < q['s'] < s1, ('no cove over the box', q)
        z0, z1 = top(q['s']) - h + gs.COVE_PLY, m.cmu_top(q['run'], q['s'])
        z = float(math.ceil(z0 + 0.5625))                # the lowest whole inch for a 1-1/8" hole
        z = max(z, MOD * (z // MOD) + 2.0)
        assert z + 1.0 <= z1, ('no hollow block behind the cove', q, z, z1)
        out.append((q, z, z0, z1))
    return out


def wall_holes(m: Model):
    """Everything that passes through a block or poured wall: dicts with run, s,
    z, dia (the sleeve), what, ref (sheet)."""
    out = []
    names = {'ERV-IN': ('ERV fresh air', 'M-101'), 'ERV-OUT': ('ERV exhaust', 'M-101'),
             'DRYER-VENT': ('dryer vent', 'A-402'), 'RANGE-VENT': ('range hood vent', 'M-101'),
             'SHWR-PIPE': ('shower pipe', 'P-103'), 'PLBG-VENT': ('plumbing vent', 'P-102')}
    for o in m.openings:
        if o.kind == 'penetration':
            a, b = m.op_s[o.id]
            what, ref = names[o.id]
            out.append(dict(run=o.run, s=(a + b) / 2, z=m.pen_z(o), dia=b - a, what=what, ref=ref,
                            beam=m.pen_z(o) > m.cmu_top(o.run, (a + b) / 2)))
    out.append(dict(run='E', s=gs.LS_RISER_S, z=gs.LS_SLEEVE_Z, dia=6.0,
                    what='three line sets', ref='M-102'))
    out.append(dict(run='W', s=gs.hb1_s(), z=gs.HB_Z, dia=1.5, what='hose bibb BIB-1', ref='P-101'))
    out.append(dict(run='S2', s=gs.hb2_s(m), z=gs.HB_Z, dia=1.5, what='hose bibb BIB-2', ref='P-101'))
    for s, w in ((gs.WH_PAN_S, 'heater pan drain'), (gs.WH_COND_S, 'heater condensate')):
        out.append(dict(run='W', s=s, z=2.5, dia=1.5, what=w, ref='P-102'))
    for (p, _n, tag) in gs.odu_disc(m):
        g = m.geo['E']
        s = (p[0] - g['p0'][0]) * g['u'][0] + (p[1] - g['p0'][1]) * g['u'][1]
        z = 16.0 if any(o.run == 'E' and m.op_s[o.id][0] < s < m.op_s[o.id][1] and o.kind == 'window'
                        for o in m.openings) else 44.0
        out.append(dict(run='E', s=s, z=z, dia=1.25, what=f'ODU power, {tag}', ref='E-101'))
    return sorted(out, key=lambda h: (RUNS.index(h['run']), h['s']))


RUNS = ('W', 'WN', 'WR', 'N', 'NB', 'B', 'E', 'S2', 'BD', 'NE', 'NT', 'OE', 'S')


# ==========================================================================
# wall bars
# ==========================================================================
def _end_cells(m: Model, run):
    """Cell centres at the run's two ends: the shared corner cell (outside the
    run's own length at an inside corner), or the last whole cell beside a pour."""
    L = m.geo[run]['L']
    (k0, t0, _a), (k1, t1, _b) = m.ends[run]
    return (-4.0 if k0 == 'corner' and t0 == 'L' else 4.0,
            L + 4.0 if k1 == 'corner' and t1 == 'L' else L - 4.0)


def _covered(m: Model, run, s):
    """Openings (not penetrations) whose width takes in s."""
    return [o for o in m.openings if o.run == run and o.kind != 'penetration'
            and m.op_s[o.id][0] < s < m.op_s[o.id][1]]


def _clear(m: Model, run, s, with_boxes=True):
    """No hole (nor box) needs the cell centred at s."""
    a, b = s - CELL_HALF, s + CELL_HALF
    for h in wall_holes(m):
        if h['run'] == run and h['s'] - h['dia'] / 2 < b and h['s'] + h['dia'] / 2 > a:
            return False
    if with_boxes:
        for q in boxes(m):
            if q['run'] == run and q['s'] - q['w'] / 2 < b and q['s'] + q['w'] / 2 > a:
                return False
    return True


def _solid(m: Model, run, s):
    """Solid heights [(z0, z1)] of the wall at s, from the footing bars to the
    top of the tie beam; a precast lintel counts as solid (its open ends pass
    the jamb bar)."""
    top = m.tie_top(m.pt(run, min(max(s, 0.0), m.geo[run]['L'])))
    out, z = [], EDGE_BAR_Z
    for o in sorted(_covered(m, run, s), key=lambda o: o.sill if o.sill is not None else 0.0):
        if o.kind == 'door':
            z = o.head
            continue
        out.append((z, o.sill))
        z = o.head
    out.append((z, top - HOOK_TOP))
    return [(a, b) for a, b in out if b - a > 6.0]


def wall_bars(m: Model, run):
    """First-pass vertical bars of one run, by s: dicts with s, z0, z1, n (bars in
    the cell), why.  Rule: a bar at every corner, wall end and jamb, then as many
    more as keep full-height bars BAR_OC apart or closer, in cells that no hole or
    box needs; short bars under wide sills and over lintels."""
    e0, e1 = _end_cells(m, run)
    must = {e0: 'corner', e1: 'corner'}
    (k0, _t, _a), (k1, _u, _b) = m.ends[run]
    if k0 != 'corner':
        must[e0] = 'wall end'
    if k1 != 'corner':
        must[e1] = 'wall end'
    ops = [o for o in m.openings if o.run == run and o.kind != 'penetration']
    for o in ops:
        a, b = m.op_s[o.id]
        for s in (a - 4.0, b + 4.0):
            must.setdefault(s, f'{o.id} jamb')
    out = []

    def put(s, why, n=1, keep=lambda z0, z1: True):
        for z0, z1 in _solid(m, run, s):
            if keep(z0, z1):
                out.append(dict(s=s, z0=z0, z1=z1, n=n, why=why))
    pier = next((o for o in ops if o.pier[0] > 0), None)
    for s, why in must.items():
        n = 2 if pier is not None and abs(s - (m.op_s[pier.id][0] - 4.0)) < 0.1 else 1
        zones = [o for o in ops if abs(m.op_s[o.id][0] - 4.0 - s) < 0.1 or abs(m.op_s[o.id][1] + 4.0 - s) < 0.1]
        if not _covered(m, run, s) or why in ('corner', 'wall end'):
            put(s, why, n)
        else:                                 # a jamb inside another opening's width: that jamb's part only
            zm = [(o.sill + o.head) / 2 for o in zones]
            put(s, why, n, lambda z0, z1: any(z0 < z < z1 for z in zm))
    # fill the full-height gaps
    full = sorted(b['s'] for b in out if not _covered(m, run, b['s']))
    for a, b in zip(full[:-1], full[1:]):
        if b - a <= BAR_OC + 0.5 or any(a < (m.op_s[o.id][0] + m.op_s[o.id][1]) / 2 < b
                                        and not o.high for o in ops):
            continue
        cells = [4.0 + MOD * i for i in range(int(a // MOD), int(b // MOD) + 2)
                 if a + 1 < 4.0 + MOD * i < b - 1 and not _covered(m, run, 4.0 + MOD * i)]
        free = [c for c in cells if _clear(m, run, c)] or [c for c in cells if _clear(m, run, c, False)]
        for k in range(int(math.ceil((b - a - 0.5) / BAR_OC)) - 1, len(free) + 1):
            best = _spread(a, b, free, k)
            if best:
                out += [dict(s=c, z0=z0, z1=z1, n=1, why='spacing') for c in best
                        for z0, z1 in _solid(m, run, c)]
                break
    # short bars under wide sills and over lintels
    for o in ops:
        a, b = m.op_s[o.id]
        if o.high or b - a <= BAR_OC or o.kind == 'round':
            continue
        mid = min((4.0 + MOD * i for i in range(int(a // MOD), int(b // MOD) + 1)
                   if a < 4.0 + MOD * i < b), key=lambda c: abs(c - (a + b) / 2 + 0.1))
        for z0, z1 in _solid(m, run, mid):
            near = [q for q in out if q['z0'] < (z0 + z1) / 2 < q['z1'] and abs(q['s'] - mid) < 25]
            if not near and _clear(m, run, mid):
                out.append(dict(s=mid, z0=z0, z1=z1, n=1, why=f'{o.id} below / over'))
    return sorted(out, key=lambda q: (q['s'], q['z0']))


def grab_cells(m: Model):
    """[(run, s, z)]: open cells filled with grout from the slab up to z, no bar, behind the ends of the later grab
    bars on block (A-401; owner, 2026-12-28): S2 behind the toilet, whose W end is solid anyway; NE, the
    shower's W wall."""
    return [('S2', 172.0, GRAB_Z), ('S2', 180.0, GRAB_Z), ('NE', 12.0, GRAB_Z), ('NE', 36.0, GRAB_Z)]


GRAB_Z = 5 * MOD                                      # five courses: the bars' screws are 33" to 36" up


def _spread(a, b, free, k):
    """k cells from free that keep every gap in a..b at BAR_OC or less, as even as
    they come; None if there is none."""
    if k == 0:
        return [] if b - a <= BAR_OC + 0.5 else None
    best = None

    def walk(prev, left, acc):
        nonlocal best
        if left == 0:
            if b - prev <= BAR_OC + 0.5:
                gaps = [q - p for p, q in zip([a] + acc, acc + [b])]
                score = max(gaps) - min(gaps)
                if best is None or score < best[0] - 1e-6:
                    best = (score, list(acc))
            return
        for c in free:
            if prev < c <= prev + BAR_OC + 0.5:
                walk(c, left - 1, acc + [c])
    walk(a, k, [])
    return best and best[1]


# ==========================================================================
# tie beam bars, spans of the unrolled walls
# ==========================================================================
def elev_span(m: Model, run):
    """(a, b): the s range drawn for a run: its block, any poured corner leg, and
    at an inside corner the shared corner block."""
    i = next(k for k, e in enumerate(m.chain) if e.id == run)
    prev, nxt = m.chain[i - 1], m.chain[(i + 1) % len(m.chain)]
    L = m.geo[run]['L']
    (k0, t0, _a), (k1, t1, _b) = m.ends[run]
    a = -m.geo[prev.id]['L'] if k0 == 'cip' else (-m.t if t0 == 'L' else 0.0)
    b = L + m.geo[nxt.id]['L'] if k1 == 'cip' else (L + m.t if t1 == 'L' else L)
    return a, b


def beam_core(m: Model, run):
    """Least depth of the run's tie beam over its block: the bottom bars keep this
    depth all along, so the stepped wedge under them needs no bent bars (nor does a
    design.BEAM_DROPS step)."""
    L = m.geo[run]['L']
    n = int(math.ceil(L / MOD - 1e-6))
    top = lambda s: m.tie_top(m.pt(run, s))
    return min(min(top(i * MOD), top(min((i + 1) * MOD, L))) - m.cmu_top(run, i * MOD + 0.01, drops=False)
               for i in range(n))


def tie_bars(m: Model, run):
    """[(name, [(s, z), (s, z)])]: the two top and two bottom bars of the tie beam
    (each line is a pair, one near each face)."""
    a, b = elev_span(m, run)
    core = beam_core(m, run)
    top = lambda s: m.tie_top(m.pt(run, s))
    return [('top', [(s, top(s) - TIE_TOP) for s in (a + 2.0, b - 2.0)]),
            ('bottom', [(s, top(s) - core + TIE_IN) for s in (a + 2.0, b - 2.0)])]


def cell_at(s):
    """(centre of the cell nearest s, s's offset from it)."""
    c = 4.0 + MOD * math.floor(s / MOD + 1e-9)
    return c, s - c


def hole_status(m: Model, h):
    """What the steel does at a hole: (nearest bar's clearance to the sleeve, text)."""
    bars = [q for q in wall_bars(m, h['run']) if q['z0'] < h['z'] < q['z1']]
    near = min(bars, key=lambda q: abs(q['s'] - h['s']))
    clr = abs(near['s'] - h['s']) - h['dia'] / 2 - 0.31
    _c, off = cell_at(h['s'])
    if h.get('beam'):
        t = 'in the tie beam'
    elif h['dia'] < 5.0 and abs(off) + h['dia'] / 2 <= CELL_HALF + 0.05:
        t = 'inside one cell'
    elif h['dia'] >= 5.0 and abs(off) <= 1.5:
        t = 'centered on a cell'
    else:
        t = f'on a web: move {gs.fin(abs(off))} if it can'
    return clr, t


def box_status(m: Model, q):
    """Where a box lands: an open cell, a web line, or in front of a bar."""
    hit = [b for b in wall_bars(m, q['run']) if b['z0'] < q['z'] < b['z1']
           and abs(b['s'] - q['s']) < q['w'] / 2 + CELL_HALF]
    if hit:
        return 'bar behind' if q['side'] == 'in' or q['tag'] == 'Xd' else 'bar in this cell'      # Xd: in the poured pier
    _c, off = cell_at(q['s'])
    lim = CELL_HALF + 0.6 - q['w'] / 2                  # face shell and mortar can be trimmed this much
    return 'open cell' if abs(off) <= max(lim, 1.3) else 'on a web'


# ==========================================================================
# unrolled wall elevations (S-301, S-302), seen from inside: s runs to the right
# ==========================================================================
EQ = 3.0                                              # px per inch


def _hatch(det, x0, z0, x1, z1, step=3.0, col=C_KO, sw=0.8):
    """45 degree hatch of a rectangle."""
    c = x0 - (z1 - z0)
    while c < x1:
        p = (max(c, x0), z0 + max(0.0, x0 - c))
        q = (min(c + (z1 - z0), x1), z0 + min(z1 - z0, x1 - c))
        if q[0] - p[0] > 0.05:
            det.line([p, q], stroke=col, sw=sw)
        c += step


def _circle(det, c, r, n=28, **kw):
    det.poly([(c[0] + r * math.cos(2 * math.pi * i / n), c[1] + r * math.sin(2 * math.pi * i / n))
              for i in range(n)], **kw)


def ko_numbers(m: Model):
    """KO numbers over the whole S set: foundation first (S-102), then the walls."""
    f = foundation_kos(m)
    return ([f'KO{i + 1}' for i in range(len(f))],
            [f'KO{len(f) + i + 1}' for i in range(len(wall_holes(m)))])


def wall_elev(det, m: Model, run, x0):
    """Draw one run into det with elev_span's start at x0.  Returns its width."""
    a, b = elev_span(m, run)
    X = lambda s: x0 + s - a
    L = m.geo[run]['L']
    top = lambda s: m.tie_top(m.pt(run, s))
    g = -d.FF_GRADE
    # ground and slab edge
    det.rect(X(a) - 6, -d.EDGE_D - 4, X(b) + 6, g, fill=C_SOIL, stroke='none')
    det.poly([(X(a), 0), (X(b), 0), (X(b), -d.EDGE_D), (X(a), -d.EDGE_D)], fill='#e3e3e3', sw=1.0)
    det.line([(X(a) - 6, g), (X(b) + 6, g)], sw=1.2)
    # block: outline, bed joints
    n = int(math.ceil(L / MOD - 1e-6))
    steps = [(max(i * MOD, 0.0), min((i + 1) * MOD, L), m.cmu_top(run, i * MOD + 0.01)) for i in range(n)]
    if a < 0 and m.ends[run][0][0] == 'corner':
        steps[0] = (a, steps[0][1], steps[0][2])
    if b > L and m.ends[run][1][0] == 'corner':
        zc = m.cmu_top(run, L - 0.01, drops=False)            # the corner block keeps its course
        if zc > steps[-1][2]:
            steps.append((L, b, zc))
        else:
            steps[-1] = (steps[-1][0], b, steps[-1][2])
    bl = [(X(steps[0][0]), 0)]
    for s0, s1, z in steps:
        bl += [(X(s0), z), (X(s1), z)]
    bl.append((X(steps[-1][1]), 0))
    det.poly(bl, fill=C_BLOCK, stroke='none')
    for k in range(1, int(max(z for *_s, z in steps) / MOD)):
        xs = [(s0, s1) for s0, s1, z in steps if z > k * MOD + 0.1]
        if xs:
            det.line([(X(xs[0][0]), k * MOD), (X(xs[-1][1]), k * MOD)], stroke='#d2d2d2', sw=0.5)
    # poured legs, tie beam
    for s0, s1 in ((a, 0.0), (L, b)):
        if s1 - s0 > 0.1 and m.ends[run][0 if s0 == a else 1][0] == 'cip':
            det.poly([(X(s0), 0), (X(s1), 0), (X(s1), top(s1)), (X(s0), top(s0))], fill=C_CONC, sw=0.7)
    det.poly(bl[1:-1] + [(X(b if b <= L or m.ends[run][1][0] == 'corner' else L), top(min(b, steps[-1][1]))),
                         (X(steps[0][0]), top(steps[0][0]))], fill=C_CONC, sw=0.9)
    # grouted cells, then openings over them
    bars = wall_bars(m, run)
    for q in bars:
        z1 = min(q['z1'], m.cmu_top(run, min(max(q['s'], 0.01), L - 0.01), drops=q['s'] < L))
        det.rect(X(q['s']) - CELL_HALF, max(q['z0'], 0), X(q['s']) + CELL_HALF, z1, fill=C_GROUT,
                 stroke='none')
    marks = []
    for r_, s, z in grab_cells(m):
        if r_ == run:
            det.rect(X(s) - CELL_HALF, 0, X(s) + CELL_HALF, z, fill=C_GROUT, stroke='#777', sw=0.6)
            det.rect(X(s) - 5.5, 14.0, X(s) + 5.5, 23.0, fill='#fff', stroke='none')
            marks.append((X(s) + (4.0 if s == 172.0 else -4.0 if s == 180.0 else 0.0), 15.5, 'GB' if s != 180.0 else '', '#555'))
    for o in m.openings:
        if o.run != run or o.kind == 'penetration':
            continue
        s0, s1 = m.op_s[o.id]
        h0 = 0.0 if o.sill is None else o.sill
        marks.append((X((s0 + s1) / 2 + (6 if o.pier[0] else 0)), (h0 + o.head) / 2 - 2.2, o.id, '#777'))
        for c0, c1 in m.cip_s[o.id]:                          # poured piers and jambs
            det.rect(X(c0), 0, X(c1), o.head, fill=C_CONC, sw=0.7)
        if o.kind == 'round':
            det.rect(X(s0 - 8), o.sill, X(s1 + 8), o.head, fill=C_CONC, sw=0.7)
            _circle(det, (X((s0 + s1) / 2), (o.sill + o.head) / 2), 12.0, fill='#fff', sw=1.0)
        else:
            r0, r1 = m.ro_s[o.id]
            det.rect(X(r0), o.sill, X(r1), m.frame_head(o) if not o.high else o.head, fill='#fff', sw=1.0)
            if o.sill and not o.high:                         # grouted sill course
                det.rect(X(s0) - 16 if s0 >= 16 else X(max(a, s0 - 8)), o.sill - MOD, X(s1) + 16, o.sill,
                         fill=C_GROUT, stroke='none')
    for li in m.lintels:
        if li['run'] == run:
            z = li['bottom']
            det.rect(X(li['s0']), z, X(li['s1']), z + d.LINTEL_H, fill='#dbe7f3', stroke='#1f5fa8', sw=0.9)
            free = next(s for s in (li['s0'] + 9, li['s0'] + 24, (li['s0'] + li['s1']) / 2)
                        if all(abs(q['s'] - s) > 7 for q in bars if q['z0'] < z + 4 < q['z1']))
            marks.append((X(free), z + 1.7, li['id'], '#1f5fa8'))
    for li in m.beam_lintels:                                 # a head formed by the tie beam
        if li['run'] == run:
            sm = (li['s0'] + li['s1']) / 2
            marks.append((X(sm), top(sm) + 3.5, f"{li['id']} (tie beam)", '#1f5fa8'))
    det.poly(bl, stroke='#777', sw=0.7)
    # bars
    for q in bars:
        off = (-1.8, 1.8) if q['n'] == 2 else (0.0,)
        for o_ in off:
            x = X(q['s']) + o_
            foot = q['z0'] < -10
            pts = [(x, q['z1']), (x, q['z0'])]
            if foot:
                pts.append((x + (3.5 if x + 5 < X(b) else -3.5), q['z0']))
            det.line(pts, stroke=C_BAR, sw=2.0)
    for i, s in ((0, a + 2.0), (1, b - 2.0)):                 # the poured corner's bar
        if m.ends[run][i][0] == 'cip':
            det.line([(X(s), top(min(max(s, 0), L)) - HOOK_TOP), (X(s), EDGE_BAR_Z)], stroke=C_BAR, sw=2.0)
    for o in m.openings:                                      # sill bars
        if o.run == run and o.sill and not o.high and o.kind == 'window':
            s0, s1 = m.op_s[o.id]
            z = o.sill - 4
            det.line([(X(max(a + 1.5, s0 - 16)), z), (X(min(b - 1.5, s1 + 16)), z)], stroke=C_BAR, sw=1.8)
    for _n, p in tie_bars(m, run):
        det.line([(X(s), z) for s, z in p], stroke=C_BAR, sw=2.0)
    for z in (EDGE_BAR_Z, EDGE_TOP_Z):                        # slab edge bars
        det.line([(X(a) + 2, z), (X(b) - 2, z)], stroke=C_BAR, sw=1.6)
    # keep-outs, numbered; boxes
    f_no, w_no = ko_numbers(m)
    for h, no in list(zip(wall_holes(m), w_no)):
        if h['run'] != run:
            continue
        r = h['dia'] / 2 + 2.0
        _hatch(det, X(h['s']) - r, h['z'] - r, X(h['s']) + r, h['z'] + r)
        det.rect(X(h['s']) - r, h['z'] - r, X(h['s']) + r, h['z'] + r, stroke=C_KO, sw=1.2)
        _circle(det, (X(h['s']), h['z']), max(h['dia'] / 2, 0.8), fill='#fff', stroke=C_KO, sw=1.0)
    for h, no in zip(foundation_kos(m), f_no):
        if h.get('edge') != run:
            continue
        r = h['dia'] / 2 + 1.5
        _hatch(det, X(h['s']) - r, h['z'] - r, X(h['s']) + r, h['z'] + r)
        _circle(det, (X(h['s']), h['z']), h['dia'] / 2, fill='#fff', stroke=C_KO, sw=1.0)
    for q in boxes(m):
        if q['run'] == run:
            x, z = X(q['s']), q['z']
            det.rect(x - q['w'] / 2, z - q['h'] / 2, x + q['w'] / 2, z + q['h'] / 2, fill='#fff',
                     stroke=C_BOX, sw=1.4 if q['side'] == 'in' else 1.0,
                     extra='' if q['side'] == 'in' else 'stroke-dasharray="4 3"')
    for q, z, _z0, _z1 in cove_drops(m):                      # conduit from the hole behind a cove
        if q['run'] == run:
            x = X(q['s'])
            det.line([(x, q['z'] + q['h'] / 2), (x, z)], stroke=C_BOX, sw=1.2, extra='stroke-dasharray="5 3"')
            _circle(det, (x, z), 1.0, fill='#fff', stroke=C_BOX, sw=1.2)
    for x, z, t, col in marks:
        det.text((x, z), t, 8, anchor='middle', fill=col, weight='bold')
    # KO tags, after everything that could cover them
    H = det.fs(8) / det.Q
    placed = []
    for h, no in [(h, no) for h, no in zip(wall_holes(m), w_no) if h['run'] == run] + \
                 [(h, no) for h, no in zip(foundation_kos(m), f_no) if h.get('edge') == run]:
        r = h['dia'] / 2 + 2.0
        w = 0.62 * H * len(no)
        if h['z'] < 0:
            tx, tz = X(h['s']) + r + 1.0, h['z'] - H * 0.35
            others = [X(f['s']) for f in foundation_kos(m) if f.get('edge') == run and f is not h]
            if any(0 < x - X(h['s']) < r + w + 4 for x in others):
                tx = X(h['s']) - r - 1.0 - w
        else:
            tx, tz = X(h['s']) - w / 2, h['z'] + r + 1.2
            while any(abs(tx - px) < w and abs(tz - pz) < H for px, pz in placed):
                tz += H
        placed.append((tx, tz))
        det.rect(tx - 0.6, tz - 0.8, tx + w + 0.6, tz + H * 0.86, fill='#fff', stroke='none')
        det.text((tx, tz), no, 8, fill=C_KO, weight='bold')
    # distances from the run's start to each bar, read up the page under the wall
    zl = -d.EDGE_D - 6.0
    last, low = None, 0
    for s in sorted({q['s'] for q in bars}):
        x = X(s)
        if last is not None and x - last < H * 0.98:
            x = last + H * 0.98
        last = x
        txt = fmt_fi(s) if s >= 0 else '-' + fmt_fi(-s)
        det.line([(X(s), -d.EDGE_D - 0.6), (X(s), zl + 1.6), (x, zl + 0.4)],
                 stroke='#999', sw=0.6)
        det.text((x + H * 0.36, zl), txt, 8, anchor='end', rot=90)
        low = max(low, len(txt))
    # name and length
    det.text(((X(a) + X(b)) / 2, zl - low * H * 0.47 - H * 1.15), f'WALL {run}  {fmt_fi(L)}', 9,
             anchor='middle', weight='bold')
    return b - a


def place_ink(sh, det, x, y):
    """The detail with the top left of its ink at (x, y): the placed rectangle."""
    src = gs._src_page(det.svg(), det.k)
    ink = gs.ink_box(src[0])
    r = fitz.Rect(x, y, x + ink.width * det.k, y + ink.height * det.k)
    dr = sh['draw']
    assert r.x1 <= dr.x1 and r.y1 <= dr.y1, ('drawing runs off the sheet', sh['page'].number, r, dr)
    return gs.place_ink(sh['page'], src, ink, det.k, r, halign='left', valign='top')


def foundation_kos(m: Model):
    """Pipes and conduits at the thickened slab edge and the bearing-wall footing:
    dicts with at (plan point), z (centre), dia (sleeve), what, rule, ref; edge /
    s where one shows on a wall elevation; drop: the edge goes deeper there."""
    f = gs.dwv_facts(m)
    r = f['routes']
    inv = f['inv_out']                                     # 3" pipe, inside bottom at the S face
    pts = gs.plumb_points(m)[0]
    ds, es = gs.data_service(m), gs.elec_service(m)
    sn = lambda run, p: tuple(
        (p[0] - m.geo[run]['p0'][0]) * w[0] + (p[1] - m.geo[run]['p0'][1]) * w[1]
        for w in (m.geo[run]['u'], m.geo[run]['n']))
    yk = gs.gf.part_by_id('P-KIT-S').pts[0][1]
    k_run = (r['br']['kitchen'][-1][1] - yk) / 12 * -gs.DWV_SLOPE       # kitchen joint to the wall
    main_at = lambda p: gs.DWV_INV0 + gs.pline_len(r['main'][:4] + [(gs.DWV_MAIN_X, gs.DWV_MAIN_Y)]) / 12 * gs.DWV_MAIN_SLOPE
    zk = -(main_at(None) - abs(k_run) - 1.0)
    return [
        dict(at=(gs.DWV_MAIN_X, d.EDGE_W / 2), edge='S', s=sn('S', (gs.DWV_MAIN_X, 0))[0], z=-(inv - 1.55),
             dia=5.6, what='3" building drain', ref='P-102',
             rule='square through the edge, between its top and bottom bars (S-501)'),
        dict(at=m.pt('BD', *sn('BD', r['lav_mb'])), edge='BD', s=d.MB_PED_S, z=-12.0, dia=3.4,
             what='master bath sink: drain, water', ref='P-102',
             rule=f'rises in the edge: the inside bars move out to {gs.fin(JOG_N)}', jog=True),
        dict(at=pts['shutoff'], edge='S2', s=sn('S2', pts['shutoff'])[0], z=-24.0, dia=2.4,
             what='1" water service', ref='P-101',
             rule=f'under the edge, then up in it: the inside bars move out to {gs.fin(JOG_N)}', jog=True),
        dict(at=m.pt('S2', ds['s_d'], d.EDGE_W / 2), edge='S2', s=ds['s_d'], z=-24.5, dia=2.4,
             what='data conduit, 1-1/2"', ref='E-103', rule='under the edge; clear of the bars'),
        dict(at=es['pts'][1], edge='E', s=sn('E', es['pts'][1])[0],
             z=-25.0, dia=3.0, what='electric feeder', ref='E-101',
             rule=f'under the edge; then {gs.fin(gs.SVC_OFF - d.BEARING_FTG_W / 2)} off the bearing footing'),
        dict(at=(gs.DWV_MAIN_X, yk), z=zk, dia=3.5, what='kitchen drain, 2"', ref='P-102',
             rule=f'through the bearing footing: footing {KO6_DEEP:g}" deeper there, its bars under the pipe (S-501)'),
        dict(at=es['pts'][-1], z=-8.0, dia=3.0, what='feeder, up into the panel', ref='E-101',
             rule='square under the footing, up between its two bars; no anchor bolt in this bay'),
        dict(at=ds['stub'], z=-8.0, dia=2.4, what='data conduit, up into P-HB-E', ref='E-103',
             rule='at the footing\'s S face: its S bar 1" clear'),
        dict(at=r['trap'], z=-14.0, dia=12.0, what='shower trap pit', ref='A-501',
             rule='boxed out of the pour; closed after the test and new soil treatment'),
    ]


# ==========================================================================
# rafters, sill anchors
# ==========================================================================
def rafter_lines(m: Model):
    """Plan x of the rafters, W to E (they run plan N-S): d.RAFTER_OC apart from the E roof
    corner.  The first and last are two spacings or more in from the W edge and the E corner:
    lookouts carry the roof past them."""
    xs = [p[0] for p in gen_cmu2.roof_outline(m)]
    x0, x1, oc = min(xs), max(xs), d.RAFTER_OC
    n = int((x1 - 2 * oc - x0 - 2 * oc) // oc)
    return [x1 - 2 * oc - oc * i for i in range(n, -1, -1)]


def tie_rafters(m: Model):
    """Plan x of the rafters over the bearing walls' tie-downs: every third one, and the first."""
    xs = rafter_lines(m)
    k = int(round(HOLDDOWN_OC / d.RAFTER_OC))
    top = max(p[0] for p in gen_cmu2.roof_outline(m))
    return [x for i, x in enumerate(xs) if i == 0 or round((top - x) / d.RAFTER_OC) % k == 0]


def roof_edge_y(m: Model, x):
    """(S, N) plan y of the roof edge at x."""
    ring = gen_cmu2.roof_outline(m)
    ys = [y0 + (y1 - y0) * (x - x0) / (x1 - x0) for (x0, y0), (x1, y1) in zip(ring, ring[1:] + ring[:1])
          if abs(x1 - x0) > 1e-6 and min(x0, x1) - 1e-6 <= x <= max(x0, x1) + 1e-6]
    return min(ys), max(ys)


def lap_line(m: Model):
    """The line the rafters lap on, W roof edge to E roof edge: the middle of the
    bearing walls, run on straight over the block walls to the roof edge at both ends."""
    line = tb.bearing_faces(m)[0]
    ring = gen_cmu2.roof_outline(m)
    (ax, ay), (bx, by) = line[-2], line[-1]
    for (x0, y0), (x1, y1) in zip(ring, ring[1:] + ring[:1]):
        den = (bx - ax) * (y1 - y0) - (by - ay) * (x1 - x0)
        if abs(den) < 1e-9:
            continue
        t = ((x0 - ax) * (y1 - y0) - (y0 - ay) * (x1 - x0)) / den
        u = ((x0 - ax) * (by - ay) - (y0 - ay) * (bx - ax)) / den
        if t > 1.0 and 0 <= u <= 1:
            e = (ax + (bx - ax) * t, ay + (by - ay) * t)
    return [(min(p[0] for p in ring), line[0][1])] + line[1:-1] + [e]


def rafters(m: Model):
    """The rafters, W to E: dicts with no, x (the N piece's middle), xs (the S piece's: beside
    it where they lap), n / s = (y0, y1) of each piece or None, and n_len / s_len, its length
    along the slope with the skewed ends.  Pieces lap over the whole bearing wall and stop
    at the 2x10 along the roof edge."""
    lap, k, w = lap_line(m), math.sqrt(1 + d.ROOF_SLOPE ** 2), d.RAFTER_W
    half = 5.5 / 2                                          # the studs, plywood out

    def on(x):                                              # (y, half the wall across the rafter, its fall)
        for (x0, y0), (x1, y1) in zip(lap[:-1], lap[1:]):
            if x0 - 1e-6 <= x <= x1 + 1e-6:
                f = (y1 - y0) / (x1 - x0)
                return y0 + f * (x - x0), half * math.hypot(1, f), abs(f)
        return None

    def edge(x, i):                                         # roof edge less the edge 2x10, and its skew
        a, b = roof_edge_y(m, x - 0.5)[i], roof_edge_y(m, x + 0.5)[i]
        f = abs(b - a)
        return roof_edge_y(m, x)[i] + (1, -1)[i] * w * math.hypot(1, f), f
    out = []
    for i, x in enumerate(rafter_lines(m)):
        q, xs = on(x), x
        (lo, fl), (hi, fh) = edge(x, 0), edge(x, 1)
        r = dict(no=i + 1, x=x, n=None, n_len=None)
        if q:
            xs = x - w
            q2 = on(xs) or q
            (lo, fl) = edge(xs, 0)
            r.update(n=(q[0] - q[1], hi), n_len=(hi - q[0] + q[1] + w * max(fh, q[2])) * k)
            s, f2 = (lo, q2[0] + q2[1]), q2[2]
        else:
            s, f2 = (lo, hi), fh
        r.update(xs=xs, s=s, s_len=(s[1] - s[0] + w * max(fl, f2)) * k)
        out.append(r)
    return out


def lookouts(m: Model):
    """[(p, q)] of the 2x10 lookouts, 24" apart: at the W edge, from the first rafter over wall W
    to the edge; at the E corner, from the last rafter to the edge, square to it."""
    ring, xs, w, oc = gen_cmu2.roof_outline(m), rafter_lines(m), d.RAFTER_W, 24.0
    x0, x1 = min(p[0] for p in ring), max(p[0] for p in ring)
    lo, hi = roof_edge_y(m, x0 + 0.01)
    n = int((hi - lo - 2 * w) // oc)
    ys = [(lo + hi) / 2 + (i - n / 2) * oc for i in range(n + 1)]
    out = [((x0 + w, y), (xs[0], y)) for y in ys]
    lo, hi = roof_edge_y(m, xs[-1])
    for f in (0.25, 0.5, 0.75):
        y = lo + (hi - lo) * f
        x = next(x for x in (x1 - 0.25 * i for i in range(400))
                 if roof_edge_y(m, x)[0] + 2 < y < roof_edge_y(m, x)[1] - 2)
        out.append(((x, y), (xs[-1], y)))
    return out


def sill_anchors(m: Model):
    """[(point, unit along the wall, 'bolt' | 'tie', partition id, s)] for the
    bearing walls: 5/8" bolts BOLT_OC apart and BOLT_END from every end and door;
    a tie-down under every third rafter (tie_rafters), at both jambs where
    that rafter is over a door."""
    out = []
    kos = [h['at'] for h in foundation_kos(m)]

    def clear(p, s, a, b, ties=()):    # the nearest s in a..b, ANCHOR_CLEAR off every KO, 5" off a tie-down
        for i in range(0, 60):
            for t in (s + i * 0.5, s - i * 0.5):
                if (a <= t <= b and all(math.dist(gs.gf.part_at(p, t)[0], k) >= ANCHOR_CLEAR for k in kos)
                        and all(abs(t - q) >= 5.0 for q in ties)):
                    return t
        return s
    for pid in d.BEARING_WALLS:
        p = gs.gf.part_by_id(pid)
        L = gs.pline_len(p.pts)
        ro = [(a - d.DOOR_RO_EXTRA / 2, b + d.DOOR_RO_EXTRA / 2) for a, b in p.doors]
        segs, s = [], 0.0
        for a, b in sorted(ro) + [(L, L)]:
            if a - s > 8.0:
                segs.append((s, a))
            s = b
        ties = set()
        for x in tie_rafters(m):
            for i, (a, b) in enumerate(zip(p.pts[:-1], p.pts[1:])):
                lo, hi = sorted((a[0], b[0]))
                if not lo < x < hi:
                    continue
                s = gs.pline_len(p.pts[:i + 1]) + (x - a[0]) / (b[0] - a[0]) * math.dist(a, b)
                over = [r for r in ro if r[0] < s < r[1]]
                ties.update([over[0][0] - 3.0, over[0][1] + 3.0] if over else [s])
        done = []
        for s in sorted(ties):
            hit = [(a, b) for a, b in segs if a <= s <= b]
            s = clear(p, s, *hit[0]) if hit else (max(min(s, L - 2.0), 2.0))   # else a corner post
            done.append(s)
            out.append((*gs.gf.part_at(p, s), 'tie', pid, s))
        for a, b in segs:
            n = max(1, int(math.ceil((b - a - 2 * BOLT_END) / BOLT_OC - 1e-6)))
            for i in range(n + 1):
                s = clear(p, a + BOLT_END + (b - a - 2 * BOLT_END) * i / n, a + 4.0, b - 4.0, done)
                out.append((*gs.gf.part_at(p, s), 'bolt', pid, s))
    return out


# ==========================================================================
# S-102 slab and foundation steel
# ==========================================================================
def edge_ring(m: Model, n, jogs=()):
    """The slab edge's bar line n in from its outside face, closed; jogs: (run, s)
    where it moves out to JOG_N for 10" each side of a rising pipe."""
    pts = []
    for e in m.chain:
        if hasattr(e, 'turn'):
            continue
        s0, s1 = m.face_s(e.id, n)
        straight = [k in ('cip', 'join') for k, *_ in m.ends[e.id]]
        if not straight[0]:
            pts.append(m.pt(e.id, s0, n))
        for run, s in sorted(jogs, key=lambda j: j[1]):
            if run == e.id:
                pts += [m.pt(run, s - 16, n), m.pt(run, s - 10, JOG_N), m.pt(run, s + 10, JOG_N),
                        m.pt(run, s + 16, n)]
        if not straight[1]:
            pts.append(m.pt(e.id, s1, n))
    return pts


def dowels(m: Model):
    """Plan points of the full-height wall bars (shared corner cells once) and of
    the bar in each poured corner."""
    out = []
    for run in RUNS:
        for q in wall_bars(m, run):
            if q['z0'] > -10:
                continue
            for o in (-1.8, 1.8) if q['n'] == 2 else (0.0,):
                p = m.pt(run, q['s'] + o, d.WALL_T / 2)
                if all(math.dist(p, r) > 3.0 for r in out):
                    out.append(p)
    return out + [m.wall_intersection(a, b, d.WALL_T / 2) for a, b in (('B', 'E'), ('S2', 'BD'), ('BD', 'NE'))]


def inside_corners(m: Model):
    """[(id, point, unit into the slab)] of the outline's inside corners."""
    out = []
    for i, e in enumerate(m.chain):
        if hasattr(e, 'turn') and e.turn == 'L' and not hasattr(e, 'r'):
            a, b = m.chain[i - 1], m.chain[(i + 1) % len(m.chain)]
            v = add(m.geo[a.id]['n'], m.geo[b.id]['n'])
            L = math.hypot(*v)
            out.append((e.id, m.geo[e.id]['p'], (v[0] / L, v[1] / L)))
    return out


def _dot(v, p, r, fill, stroke='none', sw=0.8):
    v.add(f'<circle cx="{v.X(p[0]):.2f}" cy="{v.Y(p[1]):.2f}" r="{r * gs.S:.2f}" fill="{fill}" '
          f'stroke="{stroke}" stroke-width="{sw}"/>')


def ko_mark(v, h, no, tag):
    """A keep-out circle on a plan (1-1/2" clear all round the sleeve) and its number
    at tag."""
    r = max(h['dia'] / 2 + 1.5, 3.0)
    c = h['at']
    pts = [(c[0] + r * math.cos(math.pi * i / 10), c[1] + r * math.sin(math.pi * i / 10)) for i in range(20)]
    v.poly(pts, fill='#fff', stroke=C_KO, sw=1.6)
    for k in (-0.6, 0.0, 0.6):                                # 45 degree hatch
        w = math.sqrt(1 - k * k) * r * 0.98
        o = (-k * r / math.sqrt(2), k * r / math.sqrt(2))
        v.pline([(c[0] + o[0] - w / math.sqrt(2), c[1] + o[1] - w / math.sqrt(2)),
                 (c[0] + o[0] + w / math.sqrt(2), c[1] + o[1] + w / math.sqrt(2))], stroke=C_KO, sw=0.9)
    q = (c[0] + tag[0], c[1] + tag[1])
    v.pline([c, q], stroke=C_KO, sw=0.8)
    v.text((q[0] + (1.0 if tag[0] >= 0 else -1.0), q[1]), no, size=gs.PX8 + 1, fill=C_KO, weight='bold',
           anchor='start' if tag[0] >= 0 else 'end', dy=gs.PX8 * 0.35, halo=True)


KO_TAG = [(16, 14), (15, -12), (-14, -19), (14, -17), (17, 14), (-15, 11), (-12, 13), (14, 9), (-13, 9)]


def write_slab_steel(m: Model, doc, sheet_of):
    """S-102: slab, slab edge and bearing footing steel, wall dowels, sill anchors
    and the keep-outs in the foundation, over a quiet plan."""
    v = gen_cmu2.Svg(m, min_px=tb.plan_px())
    gen_cmu2.draw_plan_body(v, m, 1, clean=True, rooms=False, roof=False, footing=False, op_labels=False,
                           lintel_tags=False, run_labels=False, arc_labels=False, one_fill='#ededed',
                           erv=False, item_text=False, partition_opacity=0.18,
                           drop_items=('W1 counter', 'hose bibb'))
    v.out = v.out[:v.deco_from]
    v.poly(edge_ring(m, d.EDGE_W), stroke='#555', sw=1.1, extra='stroke-dasharray="8 5"')
    gen_cmu2.draw_bearing_footing(v, m, label=False)
    ring = gs.shower_facts(m)['ring']
    v.poly(ring, stroke='#1f6fd1', sw=1.4, extra='stroke-dasharray="5 3"')
    r = gs.dwv_routes(m)
    thin = 'stroke-opacity="0.55" stroke-linejoin="round"'
    for pl in (r['main'][:-1], r['br']['kitchen'], r['br']['lav_mb'], r['br']['shower'],
               r['br']['wc_hb']):
        v.pline(pl, stroke=gs.C_DWV, sw=1.3, extra=thin)
    ds, es = gs.data_service(m), gs.elec_service(m)
    pts = gs.plumb_points(m)[0]
    v.pline(ds['pts'][1:], stroke=gs.C_DATA, sw=1.1, extra=thin)
    v.pline(es['pts'], stroke=gs.C_EL, sw=1.1, extra=thin)
    v.pline([pts['svc_j'], pts['shutoff']], stroke=gs.C_CW, sw=1.3, extra=thin)
    import gen_under
    for q in gen_under.conduits(m):
        v.pline(q['pts'], stroke=gs.C_EL, sw=0.8, extra=thin)
    # ---- steel
    kos = foundation_kos(m)
    jogs = [(h['edge'], h['s']) for h in kos if h.get('jog')]
    for i, n in enumerate(EDGE_BARS_N):
        v.poly(edge_ring(m, n, jogs if i else ()), stroke=C_BAR, sw=1.7)
    for e in m.chain:                                       # #4 slab-to-edge bars
        if hasattr(e, 'turn') or m.geo[e.id]['L'] < 30:
            continue
        L = m.geo[e.id]['L']
        k = int((L - 12) // SLAB_L_OC)
        s0 = (L - k * SLAB_L_OC) / 2
        for i in range(k + 1):
            a, b = (m.pt(e.id, s0 + i * SLAB_L_OC, n) for n in (2.5, d.EDGE_W + SLAB_L_IN))
            v.pline([a, b], stroke=C_BAR, sw=0.6, extra='stroke-opacity="0.6"')
    cl = gen_cmu2.bearing_line(m)
    ends = [gen_cmu2.offset_pline(cl, n) for n in (5.0, -5.0)]
    for pl in ends:
        v.pline(pl, stroke=C_BAR, sw=1.7)
    for (a, b), sg in zip([(pl[0], pl[1]) for pl in ends] + [(pl[-1], pl[-2]) for pl in ends], (1, -1, -1, 1)):
        L = math.dist(a, b)                                  # L-bars into the edge
        u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
        c = add(a, u, -(d.EDGE_W - EDGE_BARS_N[0]))
        w = (-u[1] * sg, u[0] * sg)
        v.pline([add(a, u, 30), c, add(c, w, 24)], stroke=C_BAR, sw=1.1)
    for _id, p, u in inside_corners(m):
        t = (-u[1], u[0])
        for off in (5.0, 11.0):
            c = add(p, u, off)
            v.pline([add(c, t, -24), add(c, t, 24)], stroke=C_BAR, sw=1.3)
    for p in dowels(m):
        _dot(v, p, 1.7, C_BAR)
    for p, u, kind, _pid, _s in sill_anchors(m):
        if kind == 'bolt':
            _dot(v, p, 1.5, '#fff', '#000', 1.0)
        else:
            w = (-u[1], u[0])
            v.poly([add(add(p, u, -2.6), w, -2.6), add(add(p, u, 2.6), w, -2.6), add(p, w, 3.2)],
                   fill='#000', stroke='none')
    gap = lambda pid: sum(sorted(gs.gf.part_by_id(pid).doors)[0]) / 2          # in a door opening: clear of the bolts
    gs.wall_names(v, {'P-KIT-S': gap('P-KIT-S'), 'P-LV-BR': gap('P-LV-BR'), 'P-HB-E': 12}, halo=True)
    nos = ko_numbers(m)[0]
    for h, no, tag in zip(kos, nos, KO_TAG):
        ko_mark(v, h, no, tag)
    # ---- callouts
    co = lambda p, q, t, anchor='start', col=C_BAR: gs.callout(v, p, q, t, col, anchor)
    co(m.pt('W', 268, EDGE_BARS_N[1]), (62, 262), 'SLAB EDGE, all round:\n(2) #5 bottom, (2) #5 top')
    co(m.pt('W', 304, 40), (62, 300), f'#4 L-bars @ {SLAB_L_OC:g}", {fmt_fi(SLAB_L_IN)} into the\nslab, in its upper half')
    co(add(cl[0], (cl[1][0] - cl[0][0], 0), 0.62), (150, 196),
       'BEARING FOOTING: (2) #5 bottom,\n#5 L-bars into the edge')
    lv = [a for a in sill_anchors(m) if a[3] == 'P-LV-BR']
    co(next(a[0] for a in lv if a[2] == 'tie' and a[4] > 60), (296, 272),
       'TIE-DOWN at every third\nrafter + door jamb', 'end', '#000')
    co(next(a[0] for a in lv if a[2] == 'bolt' and a[4] > 68), (280, 246),
       f'5/8" ANCHOR BOLTS\n{BOLT_OC:g}" apart at most', 'end', '#000')
    c17 = inside_corners(m)
    k4 = min(c17, key=lambda c: math.dist(c[1], (200, 328)))
    co(add(add(k4[1], k4[2], 11), (-k4[2][1], k4[2][0]), 14), (238, 300),
       'INSIDE CORNERS (4):\n(2) #4 x 4\'-0" across each')
    co(m.pt('E', 180, d.WALL_T / 2), (424, 262), 'DOWEL at each wall\nbar (S-301, S-302)')
    co(ring[-1] if ring[-1] != ring[0] else ring[-2], (300, 90), 'SHOWER RECESS (S-101):\nthe top steel goes down\nwith the slab',
       col='#1f6fd1')
    for y_, t_ in ((222, 'SLAB: 4", with 6x6-W2.9xW2.9'), (214, 'WELDED WIRE, flat sheets on chairs')):
        v.text((62, y_), t_, size=gs.PX8, fill=C_BAR, weight='bold', halo=True, anchor='start')
    v.deco_from = len(v.out)
    sh = new_sheet(doc, sheet_fields('S-102', sheet_of, 'FOUNDATION STEEL', 'Slab, edge, footing, keep-out zones'),
                   notes=[
        ('LEGEND', ['Red lines: bars. Red dots: dowels, one for each full-height wall bar. Circles: anchor '
                    'bolts. Black triangles: tie-downs. Orange hatch: keep-out, no steel. Thin colored '
                    'lines: pipes and conduits. Blue dashes: shower recess.']),
        ('STARTING VALUES', [
            f'Edge bars {gs.fin(COVER_EDGE)} clear of the soil, 2" clear at the top. Laps in concrete: #4 '
            f'{LAP_CONC[4]}", #5 {LAP_CONC[5]}" (top bars 47"). Corner bars 36" x 36" at every corner.',
            f'The #4 L-bars go in the UPPER half of the slab: the wall stands on the outer '
            f'{fmt_in(d.WALL_T)} of the edge, so the edge wants to roll outward and pulls on the top of the slab.',
            'Dowels: #5, hooked in the edge, 30" up into the grouted cell. Set them from S-301 and S-302, '
            'not by eye: a dowel in the wrong cell misses its bar.',
            f'Tie-downs: {round(UPLIFT_BW[0] * 4, -1):,} to {round(UPLIFT_BW[1] * 4, -1):,} lb each in the '
            'first-pass wind estimates.']),
        ('KEEP-OUT ZONES', [
            'Bars keep 1-1/2" clear of every sleeve. Sleeves are two pipe sizes up, tied before the pour. '
            'Nothing else crosses the edge or the footing without the EOR, except the small conduits of P-104: thin purple lines, '
            '3/4" and one 1", between the bars.',
            'Feeder: backfill its trench in 8" lifts, compacted, before the bearing footing is dug.'])])
    assert not sh['overflow'], sh['overflow']
    pen, dr = sh['pen'], sh['draw']
    g = 6 * U
    rows = [(no, h['what'], fmt_fi(h['at'][0]), fmt_fi(h['at'][1]), gs.fin(round(-h['z'] * 2) / 2), h['rule'], h['ref'])
            for no, h in zip(nos, kos)]
    w, ht = table_block(pen, dr.x0 + g, dr.y0 + g, 'KEEP-OUTS IN THE FOUNDATION (E and N from K19, S-101)',
                        ('KO', 'WHAT', 'E', 'N', 'BELOW FF', 'WHAT THE STEEL DOES', 'SEE'), rows)
    assert w <= dr.width - 2 * g, ('keep-out table too wide', w, dr.width)
    tb._place_plan_centred(sh, v, PLAN_K / gs.S, rect=fitz.Rect(dr.x0 + g, dr.y0 + g + ht + 4 * U, dr.x1 - g,
                                                                dr.y1 - g))
    return sh


# ==========================================================================
# S-501 / S-502 details
# ==========================================================================
def _det_cells(dr, rows, pad=6 * U):
    """Page rectangles of the details, row by row; rows: [(height, [widths])], relative."""
    tot, y, out = sum(h for h, _w in rows), dr.y0, []
    for h, ws in rows:
        hh, x = dr.height * h / tot, dr.x0
        for w in ws:
            ww = dr.width * w / sum(ws)
            out.append(fitz.Rect(x + pad, y + pad, x + ww - pad, y + hh - pad))
            x += ww
        y += hh
    return out


def _detail(sh, det, cell, no, title, notes=''):
    """Detail `no` in its cell: number, title and scale at the foot, a short note under
    them, the drawing's ink centred in the space above."""
    page, pen = sh['page'], sh['pen']
    lines, line = [], ''
    for w in notes.split():
        t = (line + ' ' + w).strip()
        if pen.width(t, 'tb', 8 * U) > cell.width and line:
            lines.append(line)
            line = w
        else:
            line = t
    lines += [line] if line else []
    y = cell.y1 - 9.8 * U * len(lines) - 14 * U
    pen.page.draw_circle((cell.x0 + 9 * U, y - 3 * U), 8 * U, color=(0, 0, 0), width=1.0 * U)
    pen.text((cell.x0 + 9 * U, y + 0.6 * U), str(no), 10, 'tbb', align='center')
    assert pen.width(title, 'tbb', 9 * U) <= cell.width - 22 * U, ('detail title too wide', title)
    pen.text((cell.x0 + 21 * U, y - 3 * U), title, 9, 'tbb')
    pen.text((cell.x0 + 21 * U, y + 7 * U), tb.scale_name(det.ratio), 8)
    for i, ln in enumerate(lines):
        pen.text((cell.x0, y + 18 * U + 9.8 * U * i), ln, 8)
    src = gs._src_page(det.svg(), det.k)
    ink = gs.ink_box(src[0])
    room = fitz.Rect(cell.x0, cell.y0, cell.x1, y - 14 * U)
    w, h = ink.width * det.k, ink.height * det.k
    assert w <= room.width + 1 and h <= room.height + 1, ('detail does not fit', no, title, (w, h),
                                                          (room.width, room.height))
    return gs.place_ink(page, src, ink, det.k, room)


def _dotb(det, x, z, r=0.42):
    _circle(det, (x, z), r, 12, fill=C_BAR, stroke=C_BAR, sw=0.5)


def _bar(det, pts, sw=2.2, extra=''):
    det.line(pts, stroke=C_BAR, sw=sw, extra=extra or 'stroke-linejoin="round"')


def _courses(det, x0, x1, z0, n, grout=()):
    """n courses of block in elevation from z0; grout: cell centres filled."""
    det.rect(x0, z0, x1, z0 + n * MOD, fill=C_BLOCK, stroke='none')
    for g in grout:
        det.rect(g - CELL_HALF, z0, g + CELL_HALF, z0 + n * MOD, fill=C_GROUT, stroke='none')
    for k in range(n + 1):
        det.line([(x0, z0 + k * MOD), (x1, z0 + k * MOD)], stroke='#999', sw=0.5)


def _wall_cut(det, z0, n, x0=0.0):
    """n courses of 8" block in section, their cell grouted."""
    for k in range(n):
        det.rect(x0, z0 + k * MOD, x0 + d.WALL_T, z0 + (k + 1) * MOD, fill='#ececec', sw=0.7)
        det.rect(x0 + 1.25, z0 + k * MOD, x0 + d.WALL_T - 1.25, z0 + (k + 1) * MOD, fill=C_GROUT, stroke='none')


C_SLAB = '#e0e0e0'


def det_slab_edge(m):
    """1: the slab edge with every first-pass bar."""
    det = gs.Det(12)
    w, dp, st, g = d.EDGE_W, d.EDGE_D, gs.SLAB_T, -d.FF_GRADE
    xe = w + SLAB_L_IN + 5
    det.rect(-7, -dp - 3, xe, g, fill=C_SOIL, stroke='none')
    det.rect(0, g, xe, -st, fill=C_SOIL, stroke='none')
    det.poly([(0, 0), (xe, 0), (xe, -st), (w, -st), (w, -dp), (0, -dp)], fill=C_SLAB, sw=1.2)
    det.line([(xe, -st - 0.4), (w + 0.3, -st - 0.4), (w + 0.3, -dp - 0.4), (0, -dp - 0.4)], stroke='#3a6',
             sw=1.1, extra='stroke-dasharray="4 3"')
    det.line([(-7, g), (0, g)], sw=1.6)
    _wall_cut(det, 0, 4)
    det.rect(-d.INSUL_T, g + 6, 0, 32, fill='#f6cdd6', sw=0.5)
    det.rect(-d.INSUL_T - d.EIFS_T, g + 6, -d.INSUL_T, 32, fill='#777', sw=0.5)
    c = d.WALL_T / 2
    _bar(det, [(c + 0.3, LAP_MAS[5]), (c + 0.3, EDGE_BAR_Z + 1), (c + 8.3, EDGE_BAR_Z + 1)])
    _bar(det, [(c - 0.7, 32.0), (c - 0.7, 1.0)])
    for x in EDGE_BARS_N:
        _dotb(det, x, EDGE_BAR_Z)
        _dotb(det, x, EDGE_TOP_Z - 0.3)
    _bar(det, [(2.2, -13.5), (2.2, -1.6), (w + SLAB_L_IN, -1.6)], sw=1.6)
    det.line([(w + 1, -2.6), (xe, -2.6)], stroke='#7a1f1f', sw=0.9, extra='stroke-dasharray="2 2"')
    det.dim((0, -dp), (w, -dp), (0, -3.6), fmt_in(w))
    det.dim((xe - 2, -dp), (xe - 2, 0), (0.01, 0), fmt_in(dp))
    det.dim((w, 0), (w + SLAB_L_IN, 0), (0, 4.0), fmt_fi(SLAB_L_IN))
    det.dim((d.WALL_T, 0), (d.WALL_T, LAP_MAS[5]), (3.2, 0), f'{LAP_MAS[5]}" lap')
    det.leader((c - 0.7, 29), (16, 29), '#5 wall bar')
    det.leader((c + 0.3, 21), (16, 21), '#5 dowel, hooked')
    det.leader((47, -1.6), (45, 11), f'#4 L @ {SLAB_L_OC:g}", upper half of slab', anchor='end')
    det.leader((27, -2.6), (29, -8), '6x6-W2.9 welded wire')
    det.leader((EDGE_BARS_N[1], EDGE_TOP_Z - 0.3), (22, -12.0), '(2) #5 top')
    det.leader((EDGE_BARS_N[1], EDGE_BAR_Z), (22, -16.5), '(2) #5 bottom, 3" cover')
    return det


def det_drain(m):
    """2: the 3" building drain through the slab edge at the S wall (KO1)."""
    f = gs.dwv_facts(m)
    x0, dp = gs.DWV_MAIN_X, d.EDGE_D
    zc = -(f['inv_out'] - 1.55)
    det = gs.Det(16)
    xe = 58.0
    det.rect(-7, -dp - 4, xe, -d.FF_GRADE, fill=C_SOIL, stroke='none')
    _courses(det, 0, xe, 0, 2, grout=(4.0, 51.6))
    det.rect(0, -dp, xe, 0, fill=C_SLAB, sw=1.2)
    det.line([(-7, -d.FF_GRADE), (0, -d.FF_GRADE)], sw=1.6)
    for z in (EDGE_TOP_Z, EDGE_BAR_Z):
        _bar(det, [(2, z), (xe, z)])
    for s in (4.0, 51.6):
        _bar(det, [(s, 16), (s, EDGE_BAR_Z + 1)])
    _circle(det, (x0, zc), 2.8, fill='#fff', stroke=C_KO, sw=1.4)
    _circle(det, (x0, zc), 1.75, fill='#e8dcd6', stroke=gs.C_DWV, sw=1.2)
    gap = zc - 2.8 - EDGE_BAR_Z
    assert gap >= 1.5, ('the building drain is too close to the bottom bars', gap)
    det.dim((0, 16), (x0, 16), (0, 3.5), fmt_fi(x0))
    det.line([(x0, 16), (x0, zc + 2.8)], stroke='#0b5d3b', sw=0.5, extra='stroke-dasharray="7 3 1 3"')
    det.dim((x0 + 6, zc), (x0 + 6, 0), (6, 0), fmt_in(round(-zc * 2) / 2))
    det.leader((x0 - 2.6, zc + 1.2), (x0 - 7, -9), 'KO1: 5" sleeve', anchor='end', col=C_KO)
    det.leader((x0 + 6, EDGE_BAR_Z), (x0 + 9, -dp - 2.6), f'bars straight, {gs.fin(math.floor(gap * 4) / 4)} under it')
    det.text((0, -dp - 3.2), 'K19', 8, weight='bold', fill='#c00')
    return det


def det_riser(m):
    """3: a pipe that rises inside the slab edge (KO2, KO3), in plan."""
    det = gs.Det(12)
    w = d.EDGE_W
    L = 50.0
    det.rect(0, 0, L, w, fill=C_SLAB, sw=1.2)
    det.line([(0, d.WALL_T), (L, d.WALL_T)], stroke='#777', sw=0.8, extra='stroke-dasharray="6 4"')
    a, b = EDGE_BARS_N
    _bar(det, [(0, a), (L, a)])
    x = 25.0
    _bar(det, [(0, b), (x - 16, b), (x - 10, JOG_N), (x + 10, JOG_N), (x + 16, b), (L, b)])
    _hatch(det, x - 3.2, 11.5 - 1.45, x + 3.2, w, step=1.6)
    _circle(det, (x, 11.5), 1.3, fill='#fff', stroke=C_KO, sw=1.4)
    det.dim((x + 10, 0), (x + 10, JOG_N), (11.5, 0), fmt_in(JOG_N))
    det.dim((x - 10, JOG_N), (x + 10, JOG_N), (0, -11.8), '1\'-8"')
    det.dim((6, 0), (6, b), (0.01, 0), fmt_in(b, 8))
    det.leader((x + 1.0, 12.4), (x + 4, w + 2.0), 'KO2, KO3: sleeve', col=C_KO)
    det.text((0, -2.6), 'outside face', 8)
    det.text((0, w + 0.9), 'inside face', 8)
    return det


def det_corners(m):
    """4: corner bars at a square corner and at a poured corner, in plan."""
    det = gs.Det(16)
    w, (a, b), leg = d.EDGE_W, EDGE_BARS_N, 36.0
    R = 44.0
    det.poly([(0, 0), (0, R), (w, R), (w, w), (R, w), (R, 0)], fill=C_SLAB, sw=1.1)
    for n in (a, b):
        _bar(det, [(n, R), (n, n), (R, n)], sw=1.4, extra='stroke-dasharray="7 4"')
        e = min(n + 1.1 + leg, R - 0.6)
        _bar(det, [(n + 1.1, e), (n + 1.1, n + 1.1), (e, n + 1.1)], sw=2.4)
    det.dim((a + 1.1, 0), (a + 1.1 + leg, 0), (0, -5.0), f'{fmt_fi(leg)} legs')
    # the 120 degree corner A5: walls B (W) and E (30 degrees off plan N)
    ox, oy = 55.0, 34.0
    c30, s30 = math.cos(math.radians(60)), math.sin(math.radians(60))
    u = (c30, -s30)                                          # down the E wall
    n_ = (-s30, -c30)                                        # into the building
    P = lambda s, n: (ox + 14 + u[0] * s + n_[0] * n, oy + u[1] * s + n_[1] * n)
    q = lambda n: (ox + 14 - n * math.tan(math.radians(30)), oy - n)
    det.poly([(ox - 22, oy), q(0), P(38, 0), P(38, w), q(w), (ox - 22, oy - w)], fill=C_SLAB, sw=1.1)
    for n in (a, b):
        _bar(det, [(ox - 22, oy - n), q(n), P(38, n)], sw=1.4, extra='stroke-dasharray="7 4"')
        _bar(det, [(q(n + 1.1)[0] - 28, oy - n - 1.1), q(n + 1.1), P(28 + (n + 1.1) * 0.577, n + 1.1)], sw=2.4)
    det.text((ox - 2, oy + 2.5), 'K7 (K11, K14 alike)', 8, anchor='middle', weight='bold')
    det.text((w + 1.5, 40), 'square corner', 8, anchor='start', weight='bold')
    return det


def det_pier(m):
    """5: the poured pier between W1 and D1, in plan at counter height."""
    det = gs.Det(8)
    det.tick = 0.5
    t, env = d.WALL_T, d.INSUL_T + d.EIFS_T
    X = lambda x: x - 128.0                                  # plan x; outside face up the page
    det.rect(X(128), 0, X(146), t, fill=C_CONC, sw=1.2)
    det.rect(X(128), t, X(146), t + d.INSUL_T, fill='#f6cdd6', sw=0.5)
    det.rect(X(128), t + d.INSUL_T, X(146), t + env, fill='#777', sw=0.5)
    w0, w1 = (t - d.W1_WIN['n'] - q for q in (d.W1_WIN['frame_d'], 0.0))     # W1 centred in the wall
    det.rect(X(128) - 1.6, w0, X(128) - 0.1, w1, fill='#fff', sw=0.8)        # frames of W1 and D1
    det.rect(X(146) + 0.1, 1.6, X(146) + 1.6, 6.2, fill='#fff', sw=0.8)
    det.text((X(128) - 2.2, 3.7), 'W1', 8, anchor='end', weight='bold')
    det.text((X(146) + 2.2, 3.7), 'D1', 8, weight='bold')
    c = t / 2
    det.poly([(1.6, 1.5), (16.4, 1.5), (16.4, t - 1.5), (1.6, t - 1.5)], stroke=C_BAR, sw=1.3,
             extra='stroke-dasharray="6 3"')
    for x in PIER_BARS:
        _dotb(det, X(x), c, 0.31)
    for x, w in ((gs.PIER_RECEPT_X, 3.0), (gs.PIER_SWITCH_X, 6.5)):
        det.rect(X(x) - w / 2, 0, X(x) + w / 2, 2.5, fill='#fff', stroke=C_BOX, sw=1.4)
    det.rect(X(132), t + env - 2.5, X(136), t + env, fill='#fff', stroke=C_BOX, sw=1.1,
             extra='stroke-dasharray="4 3"')
    det.dim((0, 0), (18, 0), (0, -4.6), '1\'-6" poured')
    last = 0.0
    for x in PIER_BARS:
        det.dim((last, t + env), (X(x), t + env), (0, 1.8), fmt_in(X(x) - last))
        last = X(x)
    det.leader((X(gs.PIER_RECEPT_X), 0.6), (X(gs.PIER_RECEPT_X) + 0.6, -1.9), 'K-A', anchor='start', col=C_BOX)
    det.leader((X(gs.PIER_SWITCH_X), 0.6), (X(gs.PIER_SWITCH_X) + 0.6, -1.9), 'switches', anchor='start', col=C_BOX)
    return det


PIER_BARS = (132.0, 138.2, 141.8)            # plan x; the first stops at the sill of HW2


def det_lintel(m):
    """6: a precast lintel at a jamb, elevation."""
    det = gs.Det(12)
    z0, h = 56.0, 80.0
    j = 24.0                                                 # the jamb
    _courses(det, 0, j, z0, 3, grout=(4.0, 20.0))
    det.rect(j, z0, 46, h, fill='#fff', stroke='none')
    det.line([(j, z0), (j, h)], sw=1.0)
    _courses(det, 0, 16, h, 1, grout=(4.0,))
    det.rect(16, h, 46, h + 8, fill='#dbe7f3', stroke='#1f5fa8', sw=1.2)
    det.rect(16.6, h + 1.6, 46, h + 7.4, fill=C_GROUT, stroke='none')
    _courses(det, 0, 46, h + 8, 1, grout=(4.0, 20.0))
    det.rect(0, h + 16, 46, h + 28, fill=C_CONC, sw=1.0)
    det.rect(0, h + 28 - PLATE_T, 46, h + 28, fill=C_PT, sw=0.8)
    for z in (h + 16 + TIE_IN, h + 28 - TIE_TOP):
        _bar(det, [(0, z), (46, z)])
    for x in (4.0, 20.0):
        _bar(det, [(x, z0), (x, h + 28 - HOOK_TOP)])
    _bar(det, [(17.4, h + 2.6), (46, h + 2.6)])
    det.dim((16, h), (j, h), (0, -4.0), '8"')
    det.leader((20, 66), (27, 66), 'jamb bar, (1) #5')
    det.leader((33, h + 2.6), (30, 73.5), '(1) #5, grouted')
    det.leader((44, h + 22), (47, h + 22), 'tie beam')
    det.leader((44, h + 6), (47, h + 6), 'lintel')
    return det


def det_round(m):
    """7: the poured panel round RW1 in wall B, elevation from inside."""
    det = gs.Det(16)
    o = next(o for o in m.openings if o.id == 'RW1')
    s0, s1 = m.op_s['RW1']
    zt = m.tie_top(m.pt('B', 0))
    a, b = 8.0, 80.0
    _courses(det, a, b, 96, 6, grout=(28.0, 60.0))
    det.rect(a, 144, b, zt, fill=C_CONC, sw=1.0)
    det.rect(a, zt - PLATE_T, b, zt, fill=C_PT, sw=0.8)
    det.rect(s0 - 8, o.sill, s1 + 8, 144, fill=C_CONC, sw=1.0)
    c = (s0 + s1) / 2
    _circle(det, (c, (o.sill + 144) / 2), 12.0, 40, fill='#fff', sw=1.2)
    for s in (28.0, 60.0):
        _bar(det, [(s, 96), (s, zt - HOOK_TOP)])
    for z in (144 + TIE_IN, zt - TIE_TOP):
        _bar(det, [(a, z), (b, z)])
    det.dim((s0 - 8, o.sill), (s1 + 8, o.sill), (0, -5), fmt_fi(s1 - s0 + 16))
    det.dim((s1 + 8, o.sill), (s1 + 8, 144), (6.5, 0), '2\'-0"')
    det.text((c, 131), '24" round', 8, anchor='middle')
    det.leader((60, 108), (64, 102), '#5, both sides')
    return det


def det_footing(m):
    """8: the bearing wall on its footing, cut at the kitchen drain (KO6)."""
    det = gs.Det(12)
    ko = next(h for h in foundation_kos(m) if 'kitchen' in h['what'])
    st, w, dp = gs.SLAB_T, d.BEARING_FTG_W / 2, gs.SLAB_T + d.BEARING_FTG_D
    low = dp + KO6_DEEP
    det.rect(-24, -low - 3, 24, 0, fill=C_SOIL, stroke='none')
    det.poly([(-24, 0), (24, 0), (24, -st), (w, -st), (w, -low), (-w, -low), (-w, -st), (-24, -st)],
             fill=C_SLAB, sw=1.2)
    det.line([(-w, -dp), (w, -dp)], sw=0.8, extra='stroke-dasharray="6 4"')
    z = ko['z']
    det.rect(-w - 2.5, z - 1.75, w + 2.5, z + 1.75, fill='#fff', stroke=C_KO, sw=1.2)
    det.rect(-24, z - 1.19, 24, z + 1.19, fill='#e8dcd6', stroke=gs.C_DWV, sw=0.9)
    for x in (-5.0, 5.0):
        _dotb(det, x, z + 1.75 + 1.8)
        _dotb(det, x, -low + 3.3)
    det.rect(-2.75, 0, 2.75, 1.5, fill='#b9d3a2', sw=0.9)
    det.rect(-2.75, 1.5, 2.75, 17, fill=C_WOOD, sw=0.9)
    _bar(det, [(0, 3.4), (0, -7.5), (2.2, -7.5)], sw=2.0, extra='stroke="#333"')
    det.line([(0, 3.4), (0, -7.5), (2.2, -7.5)], stroke='#333', sw=2.2)
    det.rect(-1.5, 1.5, 1.5, 1.9, fill='#333')
    det.dim((-w, -low), (w, -low), (0, -3.4), fmt_in(2 * w))
    det.dim((-24, -dp), (-24, 0), (-1.5, 0), fmt_in(dp))
    det.leader((2.0, 0.8), (7, 5.5), 'PT 2x6 sill on sealer')
    det.leader((0.4, 2.8), (7, 9.5), '5/8" bolt, 7" in')
    det.leader((2.0, 14), (7, 13.5), '2x6 studs @ 16"')
    det.leader((5.0, z + 3.55), (12, -7.6), '(2) #5 pass over it')
    det.leader((5.0, -low + 3.3), (12, -21.5), '(2) #5 x 4\'-0" under it')
    det.leader((-w - 1.5, z + 1.2), (-23, -7.6), 'KO6', col=C_KO)
    return det


def det_block(m):
    """9: sleeves, boxes, wires and bars in one course of block, in plan."""
    det = gs.Det(8)
    t = d.WALL_T
    n = 5
    det.rect(0, 0, n * MOD, t, fill='#ececec', sw=1.1)
    for k in range(n):
        c = 4 + k * MOD
        det.rect(c - 3.1, 1.25, c + 3.1, t - 1.25, fill=C_GROUT if k in (0, 4) else '#fff', sw=0.7)
    for k in (0, 4):
        _dotb(det, 4 + k * MOD, t / 2, 0.31)
    det.rect(2.5, 0, 5.5, 2.5, fill='#fff', stroke=C_BOX, sw=1.4)
    det.rect(17, -1.2, 23, t + 1.2, fill='#fff', stroke=C_KO, sw=1.4)
    _hatch(det, 17, -1.2, 23, t + 1.2, step=1.6)
    _circle(det, (12, t / 2), 0.45, 12, fill=C_BOX, stroke=C_BOX)
    det.dim((20, t), (36, t), (0, 3.0), '1\'-4"')
    det.dim((12, 0), (20, 0), (0, -3.4), '8"')
    det.leader((4, 0.8), (4.6, -3.6), 'box', col=C_BOX)
    det.leader((20, 0), (24, -3.6), '6" sleeve', col=C_KO)
    det.leader((12, t / 2 + 0.3), (10.4, t + 3.0), 'wire cell: open', anchor='end', col=C_BOX)
    det.leader((36, t / 2), (34, -3.6), 'grout + bar', anchor='start')
    return det


C_EPS, C_BOARD, C_METAL, C_PT = '#fdf3c8', '#b98f5a', '#5b7083', '#b9d3a2'


def _roof(det, x0, x1, z, gyp=(None, None), foam=None, deck=True):
    """A length of roof cut between two rafters: z(x) the ceiling plane.  The foam is cut, the
    rafter is seen past it; gyp, foam: (from, to) of the ceiling and the foam, None = not here."""
    g, (h, t) = d.RAFTER_SEAT, (q for _n, q in d.ROOF_LAYERS[1:])
    band = lambda a, b, lo, hi, **k: det.poly([(a, z(a) + lo), (b, z(b) + lo), (b, z(b) + hi), (a, z(a) + hi)], **k)
    band(x0, x1, g, g + h, fill=C_WOOD, sw=0.8)
    if foam:
        band(*foam, g + h - d.ROOF_FOAM, g + h, fill=C_EPS, sw=0.6)
    if gyp[0] is not None:
        band(*gyp, 0, g, fill='#e3e3e3', sw=0.6)
    if deck:
        band(x0, x1, g + h, g + h + t, fill=C_BOARD, sw=0.7)
    return g + h + t


def det_rafter_wall(m):
    """1: rafter on the tie beam, high wall, outside at the left."""
    det = gs.Det(12)
    t, s, g = d.WALL_T, d.ROOF_SLOPE, d.RAFTER_SEAT
    z = lambda x: -s * x                                     # ceiling plane: 0 at the outside face
    dep = d.TIE_MIN + s * t
    _wall_cut(det, -dep - 16, 2)
    p0, p1 = g - PLATE_T, g                                  # the plate, proud of the plane
    det.poly([(0, -dep), (t, -dep), (t, z(t) + p0), (0, z(0) + p0)], fill=C_CONC, sw=1.1)
    det.poly([(0.2, z(0.2) + p0), (t - 0.2, z(t) + p0), (t - 0.2, z(t) + p1), (0.2, z(0.2) + p1)], fill=C_PT, sw=1.0)
    a = d.INSUL_T
    det.poly([(-a, -dep - 16), (0, -dep - 16), (0, z(0)), (-a, z(-a))], fill='#f6cdd6', sw=0.5)
    b = a + d.EIFS_T
    det.poly([(-b, -dep - 16), (-a, -dep - 16), (-a, z(-a)), (-b, z(-b))], fill='#777', sw=0.5)
    eave = -(b + d.ROOF_OVERHANG)
    T = _roof(det, eave, 24, z, gyp=(t, 24), foam=(1.5, 24))
    det.poly([(0, z(0) + g), (1.5, z(1.5) + g), (1.5, z(1.5) + T - 0.6), (0, z(0) + T - 0.6)], fill='#d9b779', sw=0.9)
    det.poly([(eave, z(eave) + g), (eave + 1.5, z(eave + 1.5) + g), (eave + 1.5, z(eave + 1.5) + T - 0.6),
              (eave, z(eave) + T - 0.6)], fill='#d9b779', sw=0.9)
    det.line([(eave, z(eave) + g - 0.2), (-b, z(-b) + g - 0.2)], stroke='#444', sw=2.0)
    det.poly([(eave, z(eave) + T), (24, z(24) + T), (24, z(24) + T + 1.5), (eave, z(eave) + T + 1.5)],
             fill=C_METAL, sw=0.6)
    ze, f = z(eave), 0.35                                    # metal fascia, drawn thick, turned under the 2x10
    det.poly([(eave - f, ze - 0.15), (eave + 1.0, ze - 0.15), (eave + 1.0, ze + 0.1), (eave, ze + 0.1),
              (eave, ze + T + 1.5), (eave - f, ze + T + 1.5)], fill=C_METAL, sw=0.6)
    det.leader((eave - f / 2, ze + 7.5), (-11.5, ze + T + 5.0), 'metal fascia (A-103)')
    det.leader((-8.0, z(-8.0) + g - 0.2), (-12.5, -5.5), 'painted')
    for k, w_ in enumerate(('soffit', '(A-103)')):
        det.text((-12.3, -8.8 - 2.7 * k), w_, 8, fill='#333')
    c = t / 2
    det.poly([(1.6, -dep + 1.6), (t - 1.6, -dep + 1.6), (t - 1.6, z(t) - 3.1), (1.6, z(1.6) - 3.1)], stroke=C_BAR, sw=1.2)
    for x in (2.3, t - 2.3):
        _dotb(det, x, -dep + 2.4)
        _dotb(det, x, z(x) - 3.9)
    _bar(det, [(c - 0.8, -dep - 16), (c - 0.8, -4.9), (c + 1.7, -4.9)])
    det.line([(c + 0.5, z(c) + g + 0.2), (c + 0.5, -9.4), (c + 2.2, -9.4)], stroke='#333', sw=2.0)
    det.rect(c - 0.5, z(c) + g, c + 1.5, z(c) + g + 0.4, fill='#333')
    x = t - 1.2                                              # the tie, plate to rafter
    det.rect(x - 0.6, z(x) - 0.8, x + 0.6, z(x) + g + 5.0, fill='#7d3cb5', stroke='none')
    x = 13.0
    det.leader((t - 1.2, z(t) + 4.6), (x, T + 5.5), 'steel tie, every rafter')
    det.leader((0.8, 7.0), (x, T + 9.0), '2x10 block over the wall, sealed')
    det.leader((t - 0.8, z(t) - 0.2), (x, -6.2), 'PT 2x8 plate, cut to the slope')
    det.leader((c + 0.5, -7.2), (x, -9.6), '5/8" bolts @ 24", 7" in')
    det.leader((t - 2.3, -dep + 2.4), (x, -13.0), '(4) #5, #3 ties @ 24"')
    det.leader((c - 0.8, -18), (x, -18), 'wall bar hooked into the beam')
    return det


def det_lap(m):
    """2: the rafters lap on the bearing wall."""
    det = gs.Det(8)
    det.tick = 0.6
    s, g = d.ROOF_SLOPE, d.RAFTER_SEAT
    z = lambda x: s * x                                      # falls plan S (left)
    w, h = 2.75, d.ROOF_LAYERS[1][1]
    det.rect(-w, -15, w, -4.0, fill=C_WOOD, sw=0.9)
    det.rect(-w, -4.0, w, -2.5, fill=C_WOOD, sw=0.9)
    det.poly([(-w, -2.5), (w, -2.5), (w, z(w) + g), (-w, z(-w) + g)], fill=C_WOOD, sw=1.0)
    T = _roof(det, -11, 11, z, foam=(-11, 11))
    for a, b in ((-11, -w), (w, 11)):
        det.poly([(a, z(a)), (b, z(b)), (b, z(b) + g), (a, z(a) + g)], fill='#e3e3e3', sw=0.6)
    for x, dash in ((w, ''), (-w, 'stroke-dasharray="4 3"')):             # the two rafters' ends
        det.line([(x, z(x) + g), (x, z(x) + g + h)], stroke='#8e5a2b', sw=1.8, extra=dash)
    for x in (-1.4, 0, 1.4):
        for q in (2.0, 6.5):
            det.poly([(x + 0.18 * math.cos(math.pi * i / 6), z(x) + g + q + 0.18 * math.sin(math.pi * i / 6))
                      for i in range(12)], fill='#7d3cb5', stroke='none')
    det.rect(1.0, z(1.6) - 1.9, 2.2, z(1.6) + g + 4.0, fill='#7d3cb5', stroke='none')
    det.tick = 0.25
    det.dim((-w, -5), (w, -5), (0, -1), fmt_in(2 * w))
    x = 12.2
    det.leader((8, z(8) + T - 0.3), (x, T + 5.2), 'plywood runs through')
    det.leader((7, z(7) + 6.5), (x, T - 0.2), f'{gs.fin(d.ROOF_FOAM)} foam on the plywood')
    det.leader((w, z(w) + g + 2.0), (x, 4.4), 'S rafter ends here')
    det.leader((1.4, z(1.4) + g + 2.0), (x, 1.6), 'nails through the lap')
    det.leader((1.6, z(1.6) - 1.4), (x, -1.4), 'steel tie, each rafter')
    det.leader((2.4, -3.2), (x, -4.2), 'plates, top one sloped')
    det.leader((2.2, -12), (x, -12), '2x6 studs 16" apart')
    return det


def det_layers(m):
    """3: the roof cut across the rafters: R-20 as drawn, and the R-39 option."""
    det = gs.Det(12)
    g, (h, t) = d.RAFTER_SEAT, (q for _n, q in d.ROOF_LAYERS[1:])
    f, L = d.ROOF_R39, 19.0
    for x0, alt in ((0.0, False), (L + 5.0, True)):
        det.rect(x0, 0, x0 + L, g, fill='#e3e3e3', sw=0.7)
        lo = g if alt else g + h - d.ROOF_FOAM
        det.rect(x0, lo, x0 + L, g + h, fill='#f3c6d3' if alt else C_EPS, stroke='none')
        for x in (x0 + 0.75, x0 + 0.75 + d.RAFTER_OC):
            det.rect(x, g, x + d.RAFTER_W, g + h, fill=C_WOOD, sw=0.9)
        det.rect(x0, g + h, x0 + L, g + h + t, fill=C_BOARD, sw=0.7)
        q = g + h + t
        if alt:
            det.rect(x0, q, x0 + L, q + f['base'] - 0.44, fill=C_EPS, sw=0.6)
            det.rect(x0, q + f['base'] - 0.44, x0 + L, q + f['base'], fill=C_BOARD, sw=0.6)
            q += f['base']
        det.rect(x0, q, x0 + L, q + 0.5, fill=C_METAL, sw=0.6)
        for x in (x0 + 1.5, x0 + 1.5 + 16):
            det.rect(x - 0.2, q + 0.5, x + 0.2, q + 1.5, fill=C_METAL, sw=0.5)
    b, top = L + 5.0, g + h + t
    det.text((L / 2, 18.6), f'AS DRAWN: R-{d.ROOF_R}', 9, anchor='middle', weight='bold')
    det.text((b + L / 2, 18.6), 'OPTION: R-39', 9, anchor='middle', weight='bold')
    for p, y, a in (
            ((3.4, top + 0.25), 4, 'metal roof, underlayment'),
            ((5.0, top - 0.3), 3, '19/32" plywood'),
            ((6.6, top - 2.5), 2, f'{gs.fin(d.ROOF_FOAM)} open-cell foam'),
            ((8.2, 2.4), 1, 'air space'),
            ((9.8, 0.3), 0, '5/8" gypsum'),
            ((b + 3.4, top + f['base'] - 0.9), 2, f'nail base, {f["base"]:g}", R-{f["base_r"]:.0f}'),
            ((b + 6.6, 5.0), 0, 'R-30 batts, tight to'), (None, 1, 'the plywood')):
        yy = -3.6 - 2.7 * y
        if p:
            det.line([p, (p[0], yy + 1.6)], stroke='#777', sw=0.6)
            det.poly([(p[0] + 0.25 * math.cos(math.pi * i / 6), p[1] + 0.25 * math.sin(math.pi * i / 6))
                      for i in range(12)], fill='#333', stroke='none')
        det.text(((p[0] if p else b + 6.6) + 0.4, yy), a, 8, fill='#333')
    return det


def det_door(m):
    """4: the bearing wall at the half bath door, elevation from the half bath."""
    det = gs.Det(24)
    p = gs.gf.part_by_id('P-KIT-S')
    a, b = [(q - d.DOOR_RO_EXTRA / 2, r + d.DOOR_RO_EXTRA / 2) for q, r in p.doors][-1]
    x0, x1 = a - 20, b + 20
    X = lambda s: s - x0
    H = m.tie_top((100.0, p.pts[0][1])) + d.RAFTER_SEAT
    head = d.INT_DOOR['ro_h']
    det.rect(X(x0) - 3, -16, X(x1) + 3, -4, fill=C_SLAB, sw=0.9)
    det.rect(X(x0) - 3, -4, X(x1) + 3, 0, fill=C_SLAB, sw=0.9)
    for q in (-12.7,):
        _bar(det, [(X(x0) - 3, q), (X(x1) + 3, q)], sw=1.8)
    st = lambda s, z0, z1: det.rect(X(s) - 0.75, z0, X(s) + 0.75, z1, fill=C_WOOD, sw=0.7)
    for s0, s1 in ((x0, a), (b, x1)):
        det.rect(X(s0), 0, X(s1), 1.5, fill=C_PT, sw=0.8)
    for s in (x0 + 0.75, x1 - 0.75):
        st(s, 1.5, H - 3)
    for s, sg in ((a, -1), (b, 1)):
        st(s + sg * 0.75, 1.5, head)                          # jack, kings
        st(s + sg * 2.25, 1.5, H - 3)
        st(s + sg * 3.75, 1.5, H - 3)
    det.rect(X(a - 1.5), head, X(b + 1.5), head + 9.25, fill='#e6cf9f', sw=1.0)
    for s in (a + 8, (a + b) / 2, b - 8):
        st(s, head + 9.25, H - 3)
    det.rect(X(x0), H - 3, X(x1), H - 1.5, fill=C_WOOD, sw=0.8)
    det.rect(X(x0), H - 1.5, X(x1), H, fill=C_WOOD, sw=0.8)
    h, t = (q for _n, q in d.ROOF_LAYERS[1:])
    det.rect(X(x0) - 3, H + h - d.ROOF_FOAM, X(x1) + 3, H + h, fill=C_EPS, stroke='none')
    det.rect(X(x0) - 3, H + h, X(x1) + 3, H + h + t, fill=C_BOARD, sw=0.7)
    for x in rafter_lines(m):                                 # both rafters of each lap, cut
        for e in (0.0, -d.RAFTER_W):
            if x0 - 2 < x + e - p.pts[0][0] < x1 + 2:
                det.rect(X(x + e - p.pts[0][0]) - 0.75, H, X(x + e - p.pts[0][0]) + 0.75, H + h, fill=C_WOOD, sw=0.7)
    js = [x - p.pts[0][0] for x in tie_rafters(m) if x0 < x - p.pts[0][0] < x1]
    ties = [s for *_q, k, pid, s in sill_anchors(m) if k == 'tie' and pid == p.id and x0 < s < x1]
    for jx in js:
        if not a - 5.5 < jx < b + 5.5:                        # its own stud
            st(jx, 1.5, H - 3)
    for s in ties:                                            # strap over the plates, tie-down
        det.rect(X(s) - 0.6, H - 30, X(s) + 0.6, H + 0.4, fill='#555', stroke='none')
        det.rect(X(s) - 0.9, 1.5, X(s) + 0.9, 18, fill='#555', stroke='none')
        det.line([(X(s), 1.5), (X(s), -8), (X(s) + 2, -8)], stroke='#333', sw=2.4)
        for z0, z1 in ((60, 72), (30, 42)):
            det.line([(X(s) - 7, z0), (X(s) - 7, z1)], stroke='#7d3cb5', sw=1.6)
            det.poly([(X(s) - 7, z1 + 5), (X(s) - 9, z1), (X(s) - 5, z1)], fill='#7d3cb5', stroke='none')
    det.dim((X(a), 0), (X(b), 0), (0, 9), f'{fmt_fi(b - a)} opening')
    e = X(x1) + 5
    det.leader((X(js[-1]), H + 5), (e, H + 8), 'rafters, lapped')
    det.leader((X(ties[-1]), H - 18), (e, H - 14), 'strap over the plates')
    det.leader((X(b - 6), head + 5), (e, head + 5), '(2) 2x10 header')
    det.leader((X(b + 3.75), 50), (e, 50), '(1) jack, (2) kings')
    det.leader((X(ties[-1]), 12), (e, 18), 'tie-down + bolt')
    det.text((X(a) + 3, 46), 'uplift path', 8, fill='#7d3cb5')
    return det


def det_beam(m):
    """5: the notch beam, elevation from the S."""
    det = gs.Det(24)
    q = gen_cmu2.notch_beam(m)
    x0, x1, z, zt = q['x0'], q['x1'], q['z'], m.tie_top((0, 0))
    a, b = x0 - 38, x1 + 38
    X = lambda x: x - a
    for u, v_ in ((a, x0), (x1, b)):
        det.rect(X(u), 40, X(v_), 80, fill=C_BLOCK, stroke='none')
        for k in range(5, 11):
            det.line([(X(u), k * 8), (X(v_), k * 8)], stroke='#999', sw=0.5)
        det.line([(X(x0 if v_ == x0 else x1), 40), (X(x0 if v_ == x0 else x1), 80)], sw=0.9)
    det.poly([(X(a), 80), (X(x0), 80), (X(x0), z), (X(x1), z), (X(x1), 80), (X(b), 80), (X(b), zt), (X(a), zt)],
             fill=C_CONC, sw=1.1)
    det.rect(X(a), zt + d.RAFTER_SEAT - PLATE_T, X(b), zt + d.RAFTER_SEAT, fill=C_PT, sw=0.8)
    for u, v_ in ((a, x0), (x1, b)):                          # tie beam bars
        for zz in (80 + TIE_IN, zt - TIE_TOP):
            _bar(det, [(X(u), zz), (X(v_), zz)], sw=1.4)
    for zz in (z + TIE_IN, zt - TIE_TOP - 1.0):               # beam bars, 36" into each tie beam
        _bar(det, [(X(x0 - 36), zz), (X(x1 + 36), zz)], sw=2.6)
    n = int((x1 - x0 - 4) // 5)
    for i in range(n + 1):
        x = x0 + 2 + (x1 - x0 - 4) * i / n
        det.line([(X(x), z + 1.5), (X(x), zt - PLATE_T - 1.5)], stroke=C_BAR, sw=0.9)
    for x in (x0 - 4.0, x1 + 4.0):
        det.rect(X(x) - CELL_HALF, 40, X(x) + CELL_HALF, 80, fill=C_GROUT, stroke='none')
        _bar(det, [(X(x), 40), (X(x), zt - HOOK_TOP)])
    det.dim((X(x0), z), (X(x1), z), (0, -7), f'{fmt_fi(q["clear"])} clear')
    det.dim((X(x0 - 36), zt), (X(x0), zt), (0, 4.5), '3\'-0"')
    det.dim((X(x1), zt), (X(x1 + 36), zt), (0, 4.5), '3\'-0"')
    det.text((X(a) + 1, 43), 'WALL S / OE', 8, weight='bold')
    det.text((X(b) - 1, 43), 'WALL BD', 8, weight='bold', anchor='end')
    det.leader((X(x0) + 30, zt - TIE_TOP - 1.0), (X(x0) + 36, zt + 8), '(2) #5 top')
    det.leader((X(x0) + 40, z + TIE_IN), (X(x0) + 30, z - 16), '(2) #5 bottom, #3 ties @ 5"')
    det.leader((X(x1 + 30), z + TIE_IN), (X(x1) - 6, 60), 'bent to the angle of BD', anchor='end')
    return det


def det_beam_cut(m):
    """6: the notch beam in section, inside at the right."""
    det = gs.Det(8)
    det.tick = 0.7
    t, s = d.WALL_T, d.ROOF_SLOPE
    dep = d.NOTCH_BEAM['depth']
    z = lambda x: dep + s * x                                # soffit at 0; S face at x 0
    p1 = d.RAFTER_SEAT
    p0 = p1 - PLATE_T
    det.poly([(0, 0), (t, 0), (t, z(t) + p0), (0, z(0) + p0)], fill=C_CONC, sw=1.2)
    det.poly([(0.2, z(0.2) + p0), (t - 0.2, z(t) + p0), (t - 0.2, z(t) + p1), (0.2, z(0.2) + p1)], fill=C_PT, sw=1.0)
    det.poly([(1.6, 1.6), (t - 1.6, 1.6), (t - 1.6, z(t) - 3.1), (1.6, z(1.6) - 3.1)], stroke=C_BAR, sw=1.6)
    for x in (2.35, t - 2.35):
        _dotb(det, x, 2.35, 0.31)
        _dotb(det, x, z(x) - 3.9, 0.31)
    det.dim((0, 0), (t, 0), (0, -2.0), fmt_in(t))
    det.dim((0, 0), (0, z(0)), (-1.6, 0), fmt_in(dep))
    det.leader((t - 0.8, z(t) - 0.1), (t + 2, z(t) + 1.0), 'PT plate')
    det.leader((t - 2.35, z(t) - 3.9), (t + 2, z(t) - 4.4), '(2) #5')
    det.leader((t - 1.6, 5.5), (t + 2, 5.5), '#3 ties')
    det.leader((t - 2.35, 2.35), (t + 2, 2.35), '(2) #5')
    return det


def det_wall_gap(m):
    """7: the head of an inside wall that does not carry the roof: slip gap, sealed for sound."""
    det = gs.Det(8)
    det.tick = 0.5
    g, hp, w, p = d.WALL_GAP, d.HEAD_PLATE, d.T6 / 2 - d.PLY_T, d.PLY_T
    T = _roof(det, -7.5, 6.5, lambda x: 0.0, gyp=(-7.5, 6.5), foam=(-7.5, 6.5))
    top = -hp - g                                             # the wall's own top plates
    det.rect(-w, top - 6.0, w, top - 3.0, fill=C_WOOD, sw=0.8)
    for z in (top - 3.0, top - 1.5):
        det.rect(-w, z, w, z + 1.5, fill=C_WOOD, sw=0.8)
    det.rect(-w, top, w, -hp, fill='#f3c6d3', stroke='none')  # mineral wool
    det.rect(-w, -hp, w, 0, fill='#d9b779', sw=1.0)
    for sg in (-1, 1):
        det.rect(sg * w, top - 6.0, sg * (w + p), -g, fill=C_BOARD, sw=0.7)
        det.rect(sg * w, -g, sg * (w + p), 0, fill='#1f6fd1', stroke='#1f6fd1', sw=0.6)
        det.line([(sg * 1.3, 3.0), (sg * 1.3, -hp)], stroke='#7d3cb5', sw=1.6)
        det.line([(sg * (w + p + 0.2), top - 0.8), (sg * (w - 1.0), top - 0.8)], stroke='#7d3cb5', sw=1.4)
    x = 8.0
    det.leader((5.0, 2.5), (x, 8.0), 'rafter or 2x10 block')
    det.leader((5.5, 0.3), (x, 4.2), 'gypsum runs through;')
    det.text((x + 0.4, 2.5), 'nothing else touches it', 8, fill='#333')
    det.leader((w + p, -g / 2), (x, 0.0), 'sealant on backer rod')
    det.leader((2.0, -hp / 2), (x, -2.4), 'head plate, screwed up')
    det.leader((1.6, -hp - g / 2), (x, -4.6), f'{fmt_in(g)} gap, mineral wool')
    det.leader((w + p / 2, top - 4.0), (x, -6.8), 'plywood, on the wall only')
    return det


def write_details(m: Model, doc, sheet_of, part=1):
    """S-501 (part 1: foundation and masonry) and S-502 (part 2: roof, beams, bearing wall)."""
    if part == 1:
        sh = new_sheet(doc, sheet_fields('S-501', sheet_of, 'STEEL DETAILS 1', 'Foundation and masonry',
                                         scale='AS NOTED'), notes=[
            ('WHERE THEY APPLY', [
                '1: all round. 2: L1 to L6 and L8. 3: wall B. 4: S wall. 5: P-KIT-S. 6: wall N. 7: slab edge and '
                'tie beam alike. 8: walls BD (sink) and S2 (water). 9: every block wall.']),
            ('SEE', ['Plan S-102. Walls S-301, S-302. Roof and beams S-502.'])])
        cells = _det_cells(sh['draw'], [(452, [416, 368, 368]), (354, [440, 372, 340]), (346, [424, 344, 384])])
        jobs = [
            (det_slab_edge(m), 'SLAB EDGE', 'The wall stands on the outside half of the edge, so the edge tries '
             'to roll outward: the #4 bars hold it at the TOP of the slab.'),
            (det_lintel(m), 'LINTEL AT A JAMB', 'Order lintels with open or notched ends: the jamb bar stands '
             'in the end 8".'),
            (det_round(m), 'ROUND WINDOW RW1', 'Panel poured with the tie beam, which carries it.'),
            (det_drain(m), '3" DRAIN THROUGH THE EDGE', 'From outside, S wall. Sleeve tied in place, gap '
             'sealed at both ends.'),
            (det_footing(m), 'BEARING WALL AT THE DRAIN', f'Footing {KO6_DEEP:g}" deeper for 2\'-0" here; dashed: its normal '
             'bottom.'),
            (det_pier(m), 'PIER W1 / D1, PLAN', '(3) #5. #3 ties @ 8", none from 45" to 51" up, where the '
             'boxes are (2-1/2" deep).'),
            (det_corners(m), 'CORNER BARS, PLAN', '(4) #5 L-bars at each corner, one per bar; at the poured '
             'corners bent to the angle.'),
            (det_riser(m), 'PIPE RISING IN THE EDGE, PLAN', 'Top and bottom inside bars both move.'),
            (det_block(m), 'SLEEVES, BOXES IN BLOCK, PLAN', 'A sleeve opens its own cell; the next bar stands '
             'in the second cell or farther. A box over a bar is 2-1/2" deep at most.')]
    else:
        nb = gen_cmu2.notch_beam(m)
        sh = new_sheet(doc, sheet_fields('S-502', sheet_of, 'STEEL DETAILS 2', 'Roof, beams, bearing wall',
                                         scale='AS NOTED'), notes=[
            ('RAFTERS ON CONCRETE', [
                'A 1-1/2" treated plate, let into the top of the beam, stands 5/8" above it: the thickness of the '
                'gypsum, so the ceiling is level with the top of the beam all round. The beam is then 11-1/8" deep '
                'at its shallowest, under the plate.',
                'Every rafter is tied down at both ends. The EOR sizes the ties.']),
            ('RAFTERS LAP ON THE BEARING WALL', [
                'Each rafter spans once, wall to wall. They lap side by side over the whole of P-KIT-S / P-LV-BR.',
                'The plywood runs over the lap and is the roof diaphragm: its nailing, and the blocks between '
                'the rafters over every wall, by the EOR.']),
            ('WALLS THAT DO NOT CARRY THE ROOF', [
                'Every inside wall but P-KIT-S and P-LV-BR: detail 7. The rafters may sag about 1/2" at mid-span. '
                f'With no gap they would come down on these walls. Size of the gap ({fmt_in(d.WALL_GAP)} drawn): '
                'EOR.',
                'The plywood laps the head plate and holds the wall upright, but is not fastened to it. Coves, '
                'soffits and ledges: fasten them to walls only, sealed at the ceiling the same way.']),
            ('SEE', ['Rafters S-201. Sill anchors and tie-downs S-102. Walls S-301, S-302.'])])
        cells = _det_cells(sh['draw'], [(470, [350, 444, 358]), (530, [396, 566, 190])])
        rows = [(name, fmt_fi(q['clear']), fmt_fi(q['z']), gs.fin(q['depth'][1]), gs.fin(q['depth'][0]))
                for name, q in (('Notch', nb),)]
        c = cells[4]
        _w, h = table_block(sh['pen'], c.x0, c.y0, 'THE NOTCH BEAM (depths with the plate)',
                            ('BEAM', 'CLEAR SPAN', 'UNDERSIDE', 'DEPTH S', 'DEPTH N'), rows)
        assert _w <= c.width, ('beam table too wide', _w, c.width)
        cells[4] = fitz.Rect(c.x0, c.y0 + h + 84 * U, c.x1, c.y1)
        gap_ = fitz.Rect(c.x0 + _w + 14 * U, c.y0, cells[5].x1, c.y0 + c.height * 0.44)
        cells[5] = fitz.Rect(cells[5].x0, gap_.y1, cells[5].x1, cells[5].y1)
        cells.append(gap_)
        jobs = [
            (det_rafter_wall(m), 'RAFTER ON THE TIE BEAM', 'High wall shown; the others alike, the '
             'plate always in the slope of the roof. The foam stops at the block over the wall.'),
            (det_lap(m), 'RAFTERS LAP ON THE BEARING WALL', 'Looking plan W. Ceiling: 5/8" gypsum, both sides.'),
            (det_layers(m), 'THE ROOF, LAYER BY LAYER', 'Which one, and why: G-003. No pipe, duct or vent goes '
             'through the roof (P-102, M-101).'),
            (det_door(m), 'BEARING WALL AT A DOOR', 'Half bath door, a tie-down beside each jamb. At the '
             'other two doors one falls over the opening: tie-downs at both jambs.'),
            (det_beam(m), 'NOTCH BEAM', 'From the S. Its bars carry on into the tie beams at '
             'both ends. Seat on wall BD: question 14 on S-001.'),
            (det_beam_cut(m), 'BEAM SECTION', ''),
            (det_wall_gap(m), 'NON-BEARING WALL HEAD', 'Inside walls. The roof can move; sound stays out.')]
    sh['details'] = [_detail(sh, det, c, i + 1, t, n) for i, (c, (det, t, n)) in enumerate(zip(cells, jobs))]
    assert not sh['overflow'], sh['overflow']
    return sh


def _bar_table(m, runs):
    rows = []
    for run in runs:
        b = wall_bars(m, run)
        full = [q for q in b if q['z0'] < -10]
        rows.append((run, fmt_fi(m.geo[run]['L']), str(sum(q['n'] for q in full)),
                     str(sum(q['n'] for q in b) - sum(q['n'] for q in full))))
    return rows


# ==========================================================================
# S-001 structural notes: assumptions, schedule, hold points, open questions
# ==========================================================================
UPLIFT_BW = (203, 409)        # net uplift at the bearing wall, lb per ft: 130 mph B, 140 mph C


def data_holes_question(m: Model):
    """S-001, question 19: every hole the four data conduits to the eaves need (gen_data, CMU2-31)."""
    import gen_data as gd
    runs = gd.eave_runs(m)
    tails = [r for r in runs if r['drilled']]
    assert all(r['drilled'] == [1] for r in tails)
    assert (len(runs), len(tails)) == (4, 2)
    return (f'19. Data conduits to the eaves (E-103), {gs.fin(gd.HOLE)} holes: four roof blocks over the outside walls; four in the bearing walls\' '
            'top plates, and one 5/8" (alarm cable); two in the tails of rafter 1. Agreed?')


def entry_tails(m: Model):
    """The rafters that run on over the entry recess with no beam under them (CMU2-33): numbers (first, last), and the tail from
    the outside face of wall N's block to the roof edge, level."""
    y = m.geo['N']['p0'][1]
    x0, x1 = (m.geo[k]['p0'][0] for k in ('WR', 'NB'))
    q = [r for r in rafters(m) if x0 < r['x'] < x1]
    return dict(no=(q[0]['no'], q[-1]['no']), tail=max(roof_edge_y(m, r['x'])[1] for r in q) - y)


def write_struct_notes(m: Model, doc, sheet_of):
    """S-001: what the S sheets assume, every bar and anchor in one table, the points
    where work has to stop for a check, and the questions only the EOR can answer."""
    f_no, w_no = ko_numbers(m)
    sh = new_sheet(doc, sheet_fields('S-001', sheet_of, 'STRUCTURAL NOTES',
                                     'Assumptions, bar schedule, open questions', scale='NONE'), notes=[
        ('NOT ENGINEERED YET', [
            'No engineer has designed this structure. S-001, S-101, S-102, S-201, S-301, S-302, S-501 and S-502 are '
            'starting guesses, drawn so that the engineer of record (EOR) and the trades can see what has '
            'to fit where. The EOR confirms, changes or replaces everything on them.']),
        ('HOW THE BARS WERE PLACED', [
            f'A bar at every corner, wall end and jamb, then at most {BAR_OC:g}" apart, never in a cell that a '
            'hole needs. Sizes are ordinary ones for one-story block. Only a few were checked, roughly.']),
        ('KEEP-OUT ZONES (KO)', [
            f'{f_no[0]} to {f_no[-1]} are in the foundation (S-102), {w_no[0]} to {w_no[-1]} in the walls '
            '(S-301, S-302). The numbers run through the whole S set.']),
        ('HOLES ADDED LATER', [
            'Free to drill: an open cell (white on S-301 and S-302), up to 3" across.',
            'Never: tie beam, notch beam, lintels, sill courses, grouted cells, poured pier and corners, '
            'slab edge, bearing footing, rafters.',
            'Anything else: ask the EOR first.']),
        ('STARTING VALUES FROM', [
            'FBC-R R606; CMHA TEK 05-11, 12-04D (block); ACI 318 (laps, cover); Southern Pine Council span tables (rafters).'])])
    pen, dr = sh['pen'], sh['draw']
    g, gap = 6 * U, 10 * U
    x0, W, y = dr.x0 + g, dr.width - 2 * g, dr.y0 + g
    half = (W - gap) / 2
    blank, SP = ' ' * 24, 1.13                       # table rows, tight
    loads = [('Code', 'FBC-Residential 9th Ed. (2026), ASCE 7-22'), ('Risk category', 'II'),
             ('Wind speed, Vult', 'open; 130 to 140 mph looked at'), ('Exposure', 'open; B and C looked at'),
             ('Enclosure', 'enclosed, impact-rated openings'), ('Roof live load', '20 psf'),
             ('Roof weight', '10 psf, with the ceiling'), ('Block wall', '57 psf'),
             ('Soil bearing', '1,500 psf, presumptive, no test yet'), ('Flood zone, BFE', 'not looked up yet'),
             ('Uplift, bearing wall', f'{UPLIFT_BW[0]} to {UPLIFT_BW[1]} lb per ft'),
             ('C&C pressures, roof', 'open; psf by zone and area'), ('C&C pressures, walls', 'open; psf by opening: DP column, A-601')]
    mats = [('Concrete', "f'c 3,000 psi; 3/8\" stone in piers and beams"), ('Block', "ASTM C90, 8x8x16, f'm 2,000 psi"),
            ('Mortar', 'ASTM C270, Type S'), ('Grout', 'ASTM C476, coarse, 8" to 11" slump'),
            ('Bars', 'ASTM A615, Grade 60'), ('Ladder wire', '9 gauge, galvanized, ASTM A951'),
            ('Welded wire', '6x6-W2.9xW2.9, flat sheets, ASTM A1064'),
            ('Anchor bolts', '5/8", ASTM F1554 Gr. 36, galvanized'), ('Lintels', 'precast U, open or notched ends'),
            ('Treated wood', 'for contact with concrete'), ('Straps, tie-downs', 'galvanized or stainless')]
    hs = []
    for x, head, cols, rows in ((x0, 'BUILDING CODE ANALYSIS: DESIGN VALUES', ('ITEM', 'USED HERE', 'SET BY THE EOR'), loads),
                                (x0 + half + gap, 'MATERIALS', ('ITEM', 'STARTING GUESS', 'EOR'), mats)):
        w, h = table_block(pen, x, y, head, cols, [(*r, blank) for r in rows], width=half, spacing=SP)
        assert w <= half + 0.5, ('S-001 table too wide', head, w, half)
        hs.append(h)
    y += max(hs) + 8 * U
    bars = [
        ('Slab, 4"', '6x6-W2.9xW2.9 welded wire on chairs, upper half of the slab', 'S-102'),
        ('Slab edge, all round', '(2) #5 bottom, (2) #5 top; 36" x 36" corner bars', 'S-102, S-501/1, 7'),
        ('Slab to edge', f'#4 L-bars @ {SLAB_L_OC:g}", {fmt_fi(SLAB_L_IN)} into the slab, upper half', 'S-501/1'),
        ('Slab, inside corners', '(2) #4 x 4\'-0" across each', 'S-102'),
        ('Bearing footing', '(2) #5 bottom, #5 L-bars into the slab edge', 'S-102, S-501/5'),
        ('Walls', f'(1) #5 per grouted cell: corners, ends, jambs, then {BAR_OC:g}" apart at most', 'S-301, S-302'),
        ('Dowels', f'#5, hooked in the slab edge, {LAP_MAS[5]}" up into the cell', 'S-102, S-501/1'),
        ('Pier W1 / D1', '(3) #5, #3 ties @ 8"', 'S-501/6'),
        ('Poured corners K7, K11, K14', '(1) #5 each', 'S-301, S-302'),
        ('Window sills', '(1) #5 in the grouted course, 16" past the jambs', 'S-301, S-302'),
        ('Lintels', '(1) #5 grouted in, 8" bearing each end', 'S-501/2'),
        ('Tie beam', '(4) #5, #3 ties @ 24"; corner bars as the slab edge', 'S-501/7, S-502/1'),
        ('Notch beam', '(2) #5 top, (2) #5 bottom, 3\'-0" into the walls; #3 ties @ 5"', 'S-502/5, 6'),
        ('Plate on the tie beam', '5/8" bolts @ 24", 7" in', 'S-502/1'),
        ('Bearing wall sill', f'5/8" bolts @ {BOLT_OC:g}" at most, 7" in', 'S-102, S-501/5'),
        ('Bearing wall tie-downs', 'one at every third rafter, both jambs where that is over a door; '
         f'{round(UPLIFT_BW[0] * 4, -1):,} to {round(UPLIFT_BW[1] * 4, -1):,} lb', 'S-102, S-502/4'),
        ('Rafter ties', 'one steel tie at both ends of every rafter; nails through the laps', 'S-502/1, 2')]
    w, h = table_block(pen, x0, y, 'BARS AND ANCHORS', ('WHERE', 'STARTING GUESS', 'DRAWN ON', 'SET BY THE EOR'),
                       [(*r, blank) for r in bars], width=W, spacing=SP)
    assert w <= W + 0.5, ('S-001 bar table too wide', w, W)
    y += h + 8 * U
    # below: a narrow column (index of the S sheets, stops) and a wide one (counts, laps, questions)
    third = (W - 2 * 12 * U) / 3
    xr = x0 + third + 12 * U
    nos = [i for i, (no, _t) in enumerate(gs.SHEETS, 1) if no[0] == 'S']
    w, hi = table_block(pen, x0, y, f'STRUCTURAL SHEETS: {nos[0]} TO {nos[-1]} OF {len(gs.SHEETS)}', ('SHEET', 'TITLE'),
                        [(no, t if len(t) < 50 else t.split(':')[0]) for no, t in gs.SHEETS if no[0] == 'S'], spacing=SP)
    assert w <= third + 6 * U, ('S-001 index too wide', w, third)
    # wall bars in two halves, how they count beside them, laps and cover under them
    rows = _bar_table(m, RUNS)
    k = (len(rows) + 1) // 2
    cols = ('WALL', 'LENGTH', 'FULL HEIGHT', 'SHORT')
    w, h2 = table_block(pen, xr, y, 'WALL BARS, COUNT', cols, rows[:k], spacing=SP)
    x = xr + w + 4 * U
    w, _h = table_block(pen, x, y, ' ', cols, rows[k:], spacing=SP)
    x += w + gap
    rest = notes_block(pen, fitz.Rect(x, y, x0 + W, y + h2 + 6 * U), [
        ('COUNTING', [f'{len(dowels(m))} dowels in all. A corner bar counts for both walls; '
                      'the three poured corners add one each.',
                      'Short: under a wide sill or over a lintel.'])])
    assert not rest, rest
    yr = y + h2 + 7 * U
    w, h1 = table_block(pen, xr, yr, 'LAPS AND COVER', ('', '#4 LAP', '#5 LAP', 'TO SOIL', 'TO WEATHER', 'GROUT ROUND A BAR'), [
        ('in block', f'{LAP_MAS[4]}"', f'{LAP_MAS[5]}"', '2"', '2"', '1/2"'),
        ('in concrete', f'{LAP_CONC[4]}"', f'{LAP_CONC[5]}", top bars 47"', '3"', '1-1/2"', '')], spacing=SP)
    assert xr + w <= x0 + W + 0.5, ('S-001 lap table too wide', w)
    r = fitz.Rect(x0, y + hi + 8 * U, x0 + third, dr.y1 - g)
    r2 = fitz.Rect(xr, yr + h1 + 7 * U, x0 + W, dr.y1 - 3 * U)
    rest = notes_block(pen, r, [
        ('STOP AND CHECK', [
            f'1. Before the slab pour: bars on chairs; every dowel against S-301 and S-302; sleeves {f_no[0]} to '
            f'{f_no[-1]}; bolts and tie-downs of the bearing wall; wire conduits (P-104); shower recess; soil treatment '
            'and its certificate; vapor retarder whole.',
            '2. At each course of block: sleeves, boxes, open wire cells, ladder wire.',
            '3. Before the grout: cells clean, bars lapped and held, cleanouts where a pour is over 5\'-4" high.',
            '4. Before the tie beam pour: corner bars, beam bars, RW1 form, plate '
            'bolts, sleeves KO11 and KO23.',
            '5. Before the rafters: plates in one plane. Before the metal roof: ties, blocks, plywood nailing; and '
            'R-20 or R-39 decided (G-003).',
            '6. Before the gypsum: foam on all of the plywood, 5-1/2" deep; air leak test (G-003).',
            'The building department\'s inspections come on top.'])])
    assert not rest, rest
    ff, tl, bf = gs.fan_facts(m), entry_tails(m), gs.bay_facts(m)
    rest = notes_block(pen, r2, [
        ('QUESTIONS FOR THE EOR', [
            '1. Wind speed (Vult, FBC Fig. R301.2.1) and exposure? From 130 mph, B to 140 mph, C '
            'every wind load grows by about 70%.',
            f'2. The block stands on the outer half of the slab edge. Is {d.EDGE_W:g}" with the #4 L-bars enough, or '
            '24"?',
            '3. KO1: the 3" drain crosses the slab edge between its bars (S-501 detail 4); seven small conduits '
            'rise in it, three from under the footing (P-104). Enough concrete?',
            '4. KO6: the kitchen drain goes through the bearing footing, deeper there (S-501 detail 5). Agreed?',
            f'5. Uplift at the bearing wall is {UPLIFT_BW[0]} to {UPLIFT_BW[1]} lb per ft; the wall and its footing '
            'hold down about 217. Deeper footing, or count on the slab too?',
            '6. Rafters, 2x10 at 16" on a treated plate: right for uplift? Which tie at each end? '
            f'Lookouts (S-201)? {tl["no"][0]} to {tl["no"][1]} run {fmt_fi(tl["tail"])} past wall N, no beam: enough?',
            '7. Roof diaphragm: which plywood nailing, and which blocks over the walls?',
            '8. Wall N is nearly all window and door. Do WN and B carry the wind along that side?',
            '9. Pier W1 / D1: 18" of wall takes the wind on 6 ft of it. Are (3) #5 enough?',
            f'10. Bars {BAR_OC:g}" apart in walls up to 13\'-1": enough for wind?',
            '11. Control joints: walls none (W is 30\'-8", E 28\'-0"); slab A-602, panels up to 12 x 13 ft. Agreed?',
            '12. The block sits level with the floor: a flat way in for rain. Drop its seat 3/4" to 1-1/2"?',
            '13. The vapor retarder under the slab edge keeps its steel off the earth: no electrical ground. '
            'Stop it at the inside face, or ground rods?',
            '14. Notch beam on wall BD (S-502/5): a tenth of its seat, at the inside '
            'face, is over the master bath window, on 10-1/2" of concrete. Enough?',
            '15. Two sleeves in the tie beam: KO11, 3", in wall W (S-301); KO23, 4", in an '
            '8" step under the bars in wall NE (S-302), for a pipe that may carry 300 lb. More bars or ties?',
            '16. Solar panels may be clamped to the roof seams later. Allow for their weight and uplift now? For what load?',
            '17. Bearing wall studs up to 11\'-2"; Table R602.3(5) ends at 10\'-0". 2x6 at 16" right?',
            f'18. Two roof blocks are cut for ducts, {gs.fin(ff["cut"][1])} of their {gs.fin(d.ROOF_LAYERS[1][1])} height: over BD {gs.fin(math.ceil(ff["cut"][0] * 4) / 4)} of '
            f'{gs.fin(round(ff["block_l"] * 2) / 2)}, over P-LV-BR {gs.fin(math.ceil(bf["cut"][0] * 4) / 4)} of {gs.fin(round(bf["block_l"] * 2) / 2)} '
            '(M-101, S-201). Enough left?',
            data_holes_question(m)])], cols=2)
    assert not rest, rest
    assert not sh['overflow'], sh['overflow']
    return sh


def sheet_fields(no, of, title, sub, scale=PLAN_SCALE):
    return dict(gs.fields(no, of, title, sub, scale=scale, file=FILE), drawn=CREDIT,
                source=tb.source('First pass for the EOR: S-001.'))


def _legend(m):
    return ('LEGEND', [
        'Seen from INSIDE the building, unrolled; distances run left to right from the '
        'start corner of each wall (clockwise in plan), along the outside block face.',
        'Red: bars. Grey: grouted cell or course. Tan: poured concrete. Blue: precast '
        'lintel. Orange hatch: keep-out, no steel. Purple: electrical box (dashed: outside); dashed line: its conduit from a cove.',
        'Numbers under a wall: start corner to the center of each bar\'s cell.'])


def write_wall_steel(m: Model, doc, sheet_of, part=1):
    """S-301 (part 1: W, WN, WR, N, NB, B) and S-302 (part 2: E, BD, NE, S2, NT, OE, S)."""
    rows_ = ((('W', 'WN', 'WR'), ('N', 'NB', 'B')), (('E', 'BD', 'NE'), ('S2', 'NT', 'OE', 'S')))[part - 1]
    no = f'S-30{part}'
    runs = [r for rr in rows_ for r in rr]
    guess = [
        f'(1) #5 in each grouted cell shown, slab edge to tie beam: corners, wall ends, '
        f'every jamb, then {BAR_OC:g}" apart at most. Hook the bottom, lap {LAP_MAS[5]}".',
        'Tie beam: (4) #5, two near each face, #3 ties at 24". They follow the slope, the top '
        'ones under the 1-1/2" treated plate (S-502); the steps in the block are only filled.',
        '(1) #5 in the grouted course under each window sill, 16" past the jambs. 9 gauge '
        'ladder wire in every second bed joint, at 8", 24", 40" ... AFF: the dryer vent core crosses '
        'the joint at 16".']
    sh = new_sheet(doc, sheet_fields(no, sheet_of, 'WALL STEEL ' + ('W, N' if part == 1 else 'E, S'),
                                  'Bars and keep-out zones, from inside'), notes=[
        _legend(m),
        ('STARTING VALUES', guess),
        ('KEEP-OUT ZONES', [
            'Set every sleeve and box as the block is laid. The cell a sleeve passes stays '
            'open: no bar, no grout. Never drill a grouted cell, a lintel or the tie beam.',
            'A box in front of a bar is 2-1/2" deep at most and set before the grout.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 6 * U
    y, rects = dr.y0 + g, []
    for rr in rows_:
        det = gs.Det(PLAN_RATIO, Q=EQ)
        x = 0.0
        tot = sum(b - a for a, b in (elev_span(m, r) for r in rr))
        gap = min(36.0, ((dr.width - 2 * g) / PLAN_K - tot - 13) / (len(rr) - 1))
        if part == 1 and rects:                    # room for the box table beside the row
            gap = 16.0
        for r in rr:
            x += wall_elev(det, m, r, x) + gap
        rects.append(place_ink(sh, det, dr.x0 + g, y))
        y = rects[-1].y1 + 6 * U
    _wall_tables(sh, m, runs, y, rects)
    assert not sh['overflow'], sh['overflow']
    return sh


# where the wire to each box in block comes from (S-301, S-302, WIRE): anything not named here comes
# up from the slab
WIRE_FROM = {('Xd', 'N'): 'switches', ('5-7', 'WR'): 'P-WH', ('K-C', 'N'): 'P-WH', ('24', 'S2'): 'soffit',
             **{q: 'cove' for q in (('K-A', 'W'), ('K-B', 'W'), ('16', 'E'), ('26', 'E'))}}


def wire_from(q):
    return WIRE_FROM.get((q['tag'], q['run']), 'slab')


def _wall_tables(sh, m, runs, y, rects):
    """Keep-outs and boxes in the sheet's walls: under the walls, the box table
    beside the second row where that is short enough."""
    pen, dr = sh['pen'], sh['draw']
    g = 6 * U
    _f, w_no = ko_numbers(m)
    at = lambda s: fmt_fi(s) if s >= 0 else '-' + fmt_fi(-s)
    ko, nos = [], {}
    for h, no in zip(wall_holes(m), w_no):
        nos.setdefault(h['what'].split(',')[0], []).append(no)
        if h['run'] in runs:
            clr, t = hole_status(m, h)
            ko.append((no, h['what'], h['run'], at(h['s']), fmt_fi(h['z']), gs.fin(h['dia']),
                       gs.fin(math.floor(clr * 4) / 4), t, h['ref']))
    w, h1 = table_block(pen, dr.x0 + g, y, 'KEEP-OUTS: HOLES THROUGH THESE WALLS',
                        ('KO', 'WHAT', 'WALL', 'AT', 'HEIGHT', 'HOLE', 'TO A BAR', 'PLACE', 'SEE'), ko)
    assert y + h1 <= dr.y1 - 2 * U, ('keep-out table runs off the sheet', y + h1, dr.y1)
    bx = sorted((q for q in boxes(m) if q['run'] in runs), key=lambda q: (runs.index(q['run']), q['s']))
    hole = {(q['run'], q['s']): f' {fmt_fi(z)}' for q, z, _z0, _z1 in cove_drops(m)}
    bx = [(q['tag'], q['run'], at(q['s']), gs.fin(q['z']), box_status(m, q),
           wire_from(q) + hole.get((q['run'], q['s']), '')) for q in bx]
    head, cols = 'BOXES IN THESE WALLS (E-101 to E-103)', ('CIRCUIT', 'WALL', 'AT', 'HEIGHT', 'LANDS', 'WIRE')
    bw = max(sum(max(pen.width(str(r[i]), 'tbb' if r is cols else 'tb', 8 * U) for r in [cols] + bx) + 8 * U
                 for i in range(len(cols))), pen.width(head, 'tbb', 9 * U))
    bh = gs.table_h(len(bx))
    x, yb = dr.x1 - g - bw, (dr.y1 if rects[-1].x1 > dr.x1 - bw else rects[-1].y1) - g - bh
    assert x > dr.x0 + g + w + 6 * U or yb + bh < y, ('box table over the keep-outs', x, dr.x0 + g + w)
    assert all(x > r.x1 + 4 * U or yb > r.y1 for r in rects), ('box table over a wall', x, yb, rects)
    table_block(pen, x, yb, head, cols, bx)
    sh['ko'], sh['bx'] = ko, bx
    beside = yb + bh > y + h1                       # the box table stands beside the notes
    r = fitz.Rect(dr.x0 + g, y + h1 + 8 * U, (x if beside else dr.x1) - g - 4 * U, dr.y1 - g)
    settle = [t.format(**{k.replace(' ', '_'): ', '.join(v) for k, v in nos.items()}) for t in TO_SETTLE[runs[0]]]
    rest = notes_block(pen, r, [('TO SETTLE BEFORE THE BLOCK GOES UP', settle)],
                       cols=2 if beside else 3)
    assert not rest, rest


# open points printed on S-301 (first wall W) and S-302 (first wall E)
TO_SETTLE = {
    'W': [
        'Wires to the boxes: the WIRE column. "slab": PVC conduit from a frame wall, under the slab, up the box\'s own cell, set '
        'before the pour: routes and sizes on P-104. "soffit", "P-WH": cable or conduit '
        'down from there. The cell stays open. The surface boxes (E-101, SM) need none.',
        '"cove" (dashed line): one piece of 3/4" flexible plastic conduit (ENT) down the box\'s cell, from a 1-1/8" hole '
        'at the height in the table, in the inside face of the top course: below the grout stop of the tie beam, hidden by the '
        'cove. Set conduit and box as the block is laid. No grout in that cell.',
        'RW1: 24" round form in a poured panel 3\'-4" x 2\'-0", cast with the tie beam that carries it '
        '(S-501). The bars at 2\'-4" and 5\'-0" run through it.',
        'Xd, the light outside: a box 2-1/2" deep in the pier\'s form, between two ties, with a short conduit in the pour '
        'to the switch box behind it.',
        'Plumbing vent ({plumbing_vent}): a 3" sleeve cast in the tie beam, midway between its top and '
        'bottom bars, no stirrup or anchor in it (P-102).'],
    'E': [
        'Wires to the boxes: the WIRE column, as explained on S-301; "slab" conduits: P-104. The two on OE share one cell.',
        'Cells marked GB: filled with grout from the slab to 3\'-4", no bar, for later grab bars (A-401).',
        'Line sets ({three_line_sets}): one 6" sleeve for all three and their cables.',
        'ODU power ({ODU_power}): if the disconnects move into the gaps between units, '
        'these holes move too.',
        'ERV exhaust ({ERV_exhaust}): its sleeve ends 1" under the tie beam; not one course higher.',
        'Shower pipe ({shower_pipe}): leave out the half block at the notch corner; the tie beam steps '
        'down to 7\'-4" there and the 4" sleeve is cast in it, under the bottom bars (P-103).',
        'KO1 to KO5 are in or under the slab edge: S-102.'],
}
