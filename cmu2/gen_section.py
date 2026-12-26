"""A-301: wall section.  The slab, block wall, tie beam and rafter roof in one
cut looking east, at the high N wall (run B) and the low S wall (run S), beside
a peeled-back exterior elevation of the B wall at the same levels.  Heights,
layers and overhangs come from the model; bars, anchors and other connections
are for the EOR.  titleblock.write_set puts it in the ANSI C set."""
import math

import fitz

import design as d
import gen_cmu2
import gen_sheets as gs
from cmu2_model import MOD, Model, fmt_fi, fmt_in
from titleblock import U, new_sheet, notes_block

RATIO = 16                      # 3/4" = 1'-0"
DROP = 48                       # page points: the drawing starts this far under the key's top
CUTS = (('B', 12.0), ('S', 70.0))   # run, s of each cut: solid wall
ROOM = 44.0                     # how much slab and roof shows inside each wall
FOAM_STOP = 6.0                 # foam and EIFS stop this far above grade
C = dict(gyp='#e3e3e3', wood='#f3e3c3', conc='#d8d8d8', cmu='#ececec', grout='#c4c4c4', foam='#f6cdd6', eifs='#777777',
         soil='#efe6d2', eps='#fdf3c8', board='#b98f5a', metal='#5b7083', bar='#c0392b')


def section_facts(m: Model):
    """Per cut: plan point, sign (interior direction in y), block and beam
    tops, the eave's y.  All heights AFF, at the exterior block face."""
    out = {}
    ring = gen_cmu2.roof_outline(m)
    for run, s in CUTS:
        x, y = m.pt(run, s, 0.0)
        inward = m.pt(run, s, 1.0)[1] - y                  # -1 at B, +1 at S
        ys = [a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0])
              for a, b in zip(ring, ring[1:] + ring[:1])
              if min(a[0], b[0]) <= x <= max(a[0], b[0]) and abs(a[0] - b[0]) > 1e-9]
        eave = min(ys) if inward > 0 else max(ys)
        out[run] = dict(x=x, y=y, inward=inward, cmu=m.cmu_top(run, s),
                        beam=m.tie_top((x, y)), eave=eave)
    return out


def _bar(det, x, z, r=0.5):
    det.poly([(x + r * math.cos(math.pi * i / 6), z + r * math.sin(math.pi * i / 6))
              for i in range(12)], fill=C['bar'], stroke=C['bar'])


def _cut(det, m, f, X, room_x):
    """One wall in section.  X: plan y -> drawing x; room_x: where the slab and
    roof are broken off, inside the wall."""
    zt = lambda y: m.tie_top((f['x'], y))
    y0, q = f['y'], f['inward']
    P = lambda n, z: (X(y0 + q * n), z)                    # n: in from the block face
    box = lambda n0, z0, n1, z1, **kw: det.poly([P(n0, z0), P(n1, z0), P(n1, z1), P(n0, z1)], **kw)
    n_room = (room_x - y0) * q
    g, stop, st = -d.FF_GRADE, FOAM_STOP - d.FF_GRADE, gs.SLAB_T
    env = d.INSUL_T + d.EIFS_T
    out = -20.0                                            # soil shown this far out
    # ground, vapor retarder, slab + thickened edge (one pour)
    box(out, -d.EDGE_D - 5, n_room, g, fill=C['soil'], stroke='none')
    box(0, g, n_room, -st, fill=C['soil'], stroke='none')
    det.line([P(out, g), P(0, g)], sw=1.8)
    det.poly([P(0, 0), P(n_room, 0), P(n_room, -st), P(d.EDGE_W, -st), P(d.EDGE_W, -d.EDGE_D),
              P(0, -d.EDGE_D)], fill=C['conc'], sw=1.2)
    det.line([P(n_room, -st - 0.4), P(d.EDGE_W + 0.3, -st - 0.4),
              P(d.EDGE_W + 0.3, -d.EDGE_D - 0.4), P(0, -d.EDGE_D - 0.4)],
             stroke='#3a6', sw=1.1, extra='stroke-dasharray="4 3"')
    # block: every course, the reinforced cell grouted; the tie beam on it
    for k in range(int(round(f['cmu'] / MOD))):
        box(0, k * MOD, m.t, (k + 1) * MOD, fill=C['cmu'], sw=0.7)
        box(1.25, k * MOD, m.t - 1.25, (k + 1) * MOD, fill=C['grout'], stroke='none')
    det.poly([P(0, f['cmu']), P(m.t, f['cmu']), P(m.t, zt(y0 + q * m.t)), P(0, zt(y0))],
             fill=C['conc'], sw=1.2)
    c = m.t / 2
    det.line([P(c, f['cmu'] + 9), P(c, -d.EDGE_D + 4), P(c + 6, -d.EDGE_D + 4)],
             stroke=C['bar'], sw=1.8)
    for n in (3.2, d.EDGE_W - 3.2):
        _bar(det, *P(n, -d.EDGE_D + 3.4))
    for n in (2.0, m.t - 2.0):
        for z in (f['cmu'] + 2.2, zt(y0 + q * n) - 2.2):
            _bar(det, *P(n, z))
    # foam, EIFS (and the parge on the exposed slab edge), limewash inside
    for n0, n1, col in ((-d.INSUL_T, 0, 'foam'), (-env, -d.INSUL_T, 'eifs')):
        det.poly([P(n0, stop), P(n1, stop), P(n1, zt(y0 + q * n1)), P(n0, zt(y0 + q * n0))],
                 fill=C[col], sw=0.5)
    det.line([P(-env - 0.5, stop), P(0, stop)], sw=1.8)     # weep screed
    box(-0.4, g, 0, stop, fill='#9a9a9a', stroke='none')
    det.line([P(m.t, 0), P(m.t, zt(y0 + q * m.t))], stroke='#7c5857', sw=1.6)       # limewash
    # roof layers (cut between two rafters) and the standing seam, eave to break
    n_eave = (f['eave'] - y0) * q
    z = 0.0
    yb = y0 + q * n_room
    for (_n, t), col, n0 in zip(d.ROOF_LAYERS, ('gyp', 'wood', 'board'), (m.t_in, n_eave, n_eave)):
        ya = y0 + q * n0                       # gypsum: indoors only
        det.poly([(X(ya), zt(ya) + z), (X(yb), zt(yb) + z), (X(yb), zt(yb) + z + t),
                  (X(ya), zt(ya) + z + t)], fill=C[col], sw=0.6)
        if col == 'wood':                      # foam between them, indoors; the block over the wall; the edge 2x10
            h = z + t
            for n0, n1, lo, c_ in ((1.5, n_room, h - d.ROOF_FOAM, 'eps'), (0, 1.5, z, 'board'),
                                   (n_eave, n_eave + 1.5, z, 'board')):
                a, b = y0 + q * n0, y0 + q * n1
                det.poly([(X(a), zt(a) + lo), (X(b), zt(b) + lo), (X(b), zt(b) + h), (X(a), zt(a) + h)],
                         fill=C[c_], sw=0.6)
        z += t
    # treated plate in the beam, proud by the gypsum's thickness
    lo, hi = d.RAFTER_SEAT - 1.5, d.RAFTER_SEAT
    a, b = y0, y0 + q * m.t
    det.poly([(X(a), zt(a) + lo), (X(b), zt(b) + lo), (X(b), zt(b) + hi), (X(a), zt(a) + hi)], fill='#b9d3a2', sw=0.7)
    ya = y0 + q * n_eave
    det.poly([(X(ya), zt(ya) + z), (X(yb), zt(yb) + z), (X(yb), zt(yb) + z + d.ROOF_SEAM),
              (X(ya), zt(ya) + z + d.ROOF_SEAM)], fill=C['metal'], sw=0.6)
    det.line([(X(ya), zt(ya)), (X(ya), zt(ya) + z + d.ROOF_SEAM)], sw=1.6)       # metal fascia
    a, b = ya + q, y0 - q * (d.INSUL_T + d.EIFS_T)             # soffit board, fascia to EIFS
    c_ = d.RAFTER_SEAT - d.SOFFIT_T / 2
    det.line([(X(a), zt(a) + c_), (X(b), zt(b) + c_)], stroke='#777', sw=1.2)
    # uplift anchor, shown as a line only
    yc = y0 + q * c
    det.line([(X(yc), zt(yc) + z), (X(yc), zt(yc) - 7)], stroke='#7d3cb5', sw=1.6,
             extra='stroke-dasharray="5 2"')
    # break lines
    for za, zb in ((-st - 3, 3), (zt(yb) - 3, zt(yb) + z + d.ROOF_SEAM + 3)):
        zm, w = (za + zb) / 2, 1.2
        xb = X(yb)
        det.line([(xb, za), (xb, zm - 1.5), (xb - w, zm - 0.5), (xb + w, zm + 0.5),
                  (xb, zm + 1.5), (xb, zb)], sw=0.8)
    return P, zt, z + d.ROOF_SEAM, X(y0 + q * n_eave)


def _strip(det, m, f, x0, w):
    """Exterior elevation of the wall, peeled back: EIFS, foam, block."""
    g, stop = -d.FF_GRADE, FOAM_STOP - d.FF_GRADE
    env = d.INSUL_T + d.EIFS_T
    soffit = m.tie_top((f['x'], f['y'] + env))             # wall meets the soffit
    eave = m.tie_top((f['x'], f['eave']))
    x1, xa, xb = x0 + w, x0 + w * 0.32, x0 + w * 0.56
    det.rect(x0 - 4, -d.EDGE_D - 5, x1 + 4, g, fill=C['soil'], stroke='none')
    det.line([(x0, g), (x0, -d.EDGE_D), (x1, -d.EDGE_D), (x1, g)], sw=0.9,     # below grade
             extra='stroke-dasharray="6 4"')
    det.rect(x0, g, x1, 0, fill=C['conc'], sw=0.8)
    det.rect(xb, 0, x1, f['cmu'], fill=C['cmu'], sw=0.8)
    for k in range(int(round(f['cmu'] / MOD))):            # running bond
        z = k * MOD
        det.line([(xb, z), (x1, z)], sw=0.5)
        x = x0 + (0 if k % 2 else MOD)
        while x < x1 - 0.1:
            if x > xb + 0.1:
                det.line([(x, z), (x, z + MOD)], sw=0.5)
            x += 2 * MOD
    det.rect(xb, f['cmu'], x1, soffit, fill=C['conc'], sw=0.8)
    det.rect(xa, stop, xb, soffit, fill=C['foam'], sw=0.8)
    det.rect(x0, stop, xa, soffit, fill='#c9c5bd', sw=0.8)
    det.line([(x0, stop), (xb, stop)], sw=1.8)
    zh = d.EIFS_HI - d.FF_GRADE                            # heavy mesh up to here
    det.rect(x0, stop, xa, zh, fill='#aea698', sw=0.8)
    det.text(((x0 + xa) / 2 + 1, 28), 'HEAVY MESH', 8, anchor='middle', weight='bold', rot=90)
    det.rect(x0 - 4, soffit, x1 + 4, eave, fill='#e2dccf', sw=0.6)       # soffit, seen from below
    det.rect(x0 - 4, eave, x1 + 4, eave + d.ROOF_T + d.ROOF_SEAM, fill=C['metal'], sw=1.0)
    det.line([(x0 - 7, g), (x1 + 7, g)], sw=2.0)
    for xm, z, s in (((x0 + xa) / 2, 86, 'EIFS'), ((xa + xb) / 2, 62, 'FOAM')):
        det.text((xm + 1, z), s, 8, anchor='middle', weight='bold', rot=90)
    det.rect((xb + x1) / 2 - 7, 65, (xb + x1) / 2 + 7, 71, fill='#fff', stroke='none')
    det.text(((xb + x1) / 2, 67), 'BLOCK', 8, anchor='middle', weight='bold')
    det.text(((xb + x1) / 2, (f['cmu'] + soffit) / 2 - 1), 'TIE BEAM', 8, anchor='middle',
             weight='bold')
    det.text(((x0 + x1) / 2, eave + 4.5), 'METAL FASCIA', 8, anchor='middle', weight='bold', fill='#fff')
    det.text(((x0 + x1) / 2, -4.9), 'SLAB EDGE', 8, anchor='middle', weight='bold')
    det.text(((x0 + x1) / 2, -16), 'below grade', 8, anchor='middle')


def _keys(m):
    return [
        f'Standing-seam roof, {d.ROOF_METAL["name"]}, {fmt_in(d.ROOF_SEAM)} seams: A-103',
        f'2x10 rafters, 19/32" plywood over, {gs.fin(d.ROOF_FOAM)} foam under it (R-{d.ROOF_R}), 5/8" gypsum '
        'ceiling (S-201)',
        'Rafter to tie beam: treated plate, steel ties, S-502 (EOR)',
        f'Cast-in-place tie beam, {fmt_in(d.TIE_MIN)} minimum; bars S-301, S-302 (EOR)',
        f'8" block ({fmt_in(m.t)} actual); grouted cells: S-301, S-302 (EOR)',
        f'EIFS: {fmt_in(d.INSUL_T)} EPS foam, {fmt_in(d.EIFS_T)} for glue and coats',
        'Limewash straight on the bare block, no skim coat (A-101)',
        f'Starter track with weeps; EIFS stops {FOAM_STOP:g}" above grade',
        'Cement finish on the bare slab edge: keep it visible for termite inspection',
        f'{gs.SLAB_T:g}" slab, polished, one pour with the edge',
        f'Thickened edge {d.EDGE_W:g}" x {d.EDGE_D:g}", dowels at the grouted cells; steel S-501 (EOR)',
        '10 mil vapor retarder on compacted clean sand',
        'Eave: metal fascia over the 2x10, painted soffit: A-103',
        'Gutter on the S, BD and S2 edges, A-203']


def _eifs_spec():
    """The exterior finish, CMU2-6."""
    return ('EIFS (KEY 6)', [
        'Synthetic stucco: one maker\'s complete system, Florida approved over concrete block at the design '
        'pressures: liquid AIR and water barrier on the block, '
        f'{fmt_in(d.INSUL_T)} EPS (1 lb/cu ft, R-5.7) glued on with drainage, base coat, mesh, acrylic finish.',
        f'Mesh: ULTRA-HIGH IMPACT (over 150 in-lb, ASTM E2486) under the standard mesh, all round, '
        f'from the bottom edge to {fmt_fi(d.EIFS_HI)} above grade; standard mesh above.',
        'Wrap every foam edge in base coat and mesh. Beam soffits and backs: base coat, mesh '
        'and finish straight on the concrete.',
        'The barrier is the wall\'s ONLY air seal: limewash stops no air. Run it '
        'unbroken over block and tie beam, onto every frame and sleeve.',
        'No paper, wood or paper-faced foam anywhere in it. Hang nothing from the finish: '
        'anchor into the block, sealed.'])


def write_wall_section(m: Model, doc, sheet_of):
    f = section_facts(m)
    b, s = f['B'], f['S']
    sh = new_sheet(doc, gs.fields(
        'A-301', sheet_of, 'WALL SECTION', 'Slab, wall and roof edge',
        scale=f'1:{RATIO} on ANSI C', file='cmu2/gen_section.py'), notes=[
        ('SECTION', [
            'Looking east. High wall: B, N side of the living room. Low wall: S side of '
            'the office. Both cut through solid wall; the room between is broken out.',
            'Heights are above finished floor (FF), at the exterior block face.']),
        ('ELEVATION', [
            'Outside of the B wall at the same levels, peeled back to show the '
            'layers: EIFS coats, foam, then block and tie beam.']),
        ('EIFS COLOR', [
            f'Finish color to match {d.EIFS_COLOR["name"]} "{d.EIFS_COLOR["color"]}" ({d.EIFS_COLOR["sku"]}), '
            'from its hand-painted card. One even color, mixed into the finish. '
            'Owner OKs a 2 x 2 ft sample first.']),
        ('GRADE', [
            f'FF {d.FF_GRADE:g}" above finished grade. Bottom of the slab edge '
            f'{d.EDGE_D - d.FF_GRADE:g}" below grade, on firm clean sand (S-101).']),
        ('FOR THE EOR', [
            'Bars, dowels, grout spacing, uplift anchors and laps are shown to place '
            'them, not to size them: S-001 to S-502. Wind and soil basis: G-001, S-001.']),
        ('SEE ALSO', ['Foundation S-101; rafters, energy code and bearing S-201; shower recess A-501; '
                      'openings and lintels A-601. Inside walls under the roof: S-502 detail 7.'])])
    assert not sh['overflow'], sh['overflow']
    det = gs.Det(RATIO)
    # drawing x: elevation strip, B wall (exterior on the left), S wall
    XB, gap = 92.0, 7.0
    Xb = lambda y: XB + (b['y'] - y)
    XS = XB + 2 * ROOM + gap
    Xs = lambda y: XS - (y - s['y'])
    Pb, zb, rt, xeb = _cut(det, m, b, Xb, b['y'] - ROOM)
    Ps, zs, _rt, xes = _cut(det, m, s, Xs, s['y'] + ROOM)
    _strip(det, m, b, 6.0, 48.0)
    q = gen_cmu2.gutter(m)['legs'][-1]                     # the S edge's gutter at this cut
    zg = q['za'] + (q['zb'] - q['za']) * (s['x'] - q['a'][0]) / (q['b'][0] - q['a'][0])
    det.line([(xes + a, zg + c) for a, c in gen_cmu2.gutter_profile()], sw=1.4)
    # keys: number bubbles, the list at the upper right
    k = [((Xb(b['y'] - 30), zb(b['y'] - 30) + rt - 0.7), (Xb(b['y'] - 30), zb(b['y'] - 30) + rt + 8)),
         ((Xb(b['y'] - 20), zb(b['y'] - 20) + 5), (Xb(b['y'] - 24), zb(b['y'] - 24) - 9)),
         (Pb(m.t / 2, b['beam'] - 6), Pb(-12, b['beam'] - 14)),
         (Pb(m.t - 1.5, b['cmu'] + 5), Pb(17, b['cmu'] - 5)),
         (Pb(m.t - 2.5, 108), Pb(17, 108)),
         (Pb(-1.2, 84), Pb(-10, 84)),
         (Pb(m.t + 0.12, 60), Pb(17, 60)),
         (Pb(-2.2, FOAM_STOP - d.FF_GRADE), Pb(-10, 8)),
         (Pb(-0.3, -5), Pb(-13, -3)),
         (Pb(30, -2), Pb(30, 8)),
         (Pb(12, -13), Pb(24, -13)),
         (Pb(36, -4.4), Pb(36, -13)),
         ((xeb, zb(b['eave']) + 5), (xeb - 8, zb(b['eave']) + 5))]
    # the low wall repeats the numbers that differ or help there
    ks = [(3, Ps(m.t - 1.5, s['cmu'] + 5), Ps(17, s['cmu'] - 5)), (4, Ps(m.t - 2.5, 52), Ps(17, 52)),
          (5, Ps(-1.2, 52), Ps(-10, 52)), (10, Ps(12, -13), Ps(24, -13)),
          (13, (xes + d.GUTTER['w'], zg - 0.6), (xes + 6, zs(s['eave']) + rt + 4.5))]
    for i, p, q in [(i, *pq) for i, pq in enumerate(k)] + ks:
        det.line([p, q], stroke='#333', sw=0.6)
        r = 2.0
        det.poly([(q[0] + r * math.cos(math.pi * j / 8), q[1] + r * math.sin(math.pi * j / 8))
                  for j in range(16)], fill='#fff', stroke='#333', sw=0.8)
        det.text((q[0], q[1] - 0.95), str(i + 1), 8, anchor='middle', weight='bold')
    # levels: B between the strip and its section, S at the right
    for P, fx, off in ((Pb, b, -1), (Ps, s, 1)):
        x = P(-24, 0)[0]
        for a, z, txt in ((0, fx['cmu'], fmt_fi(fx['cmu'])), (fx['cmu'], fx['beam'], fmt_in(fx['beam'] - fx['cmu'])),
                          (-d.FF_GRADE, 0, f'{d.FF_GRADE:g}"'),
                          (-d.EDGE_D, -d.FF_GRADE, f'{d.EDGE_D - d.FF_GRADE:g}"')):
            det.dim((x, a), (x, z), (-0.01, 0), txt)
        for z, lab in ((0, 'FF 0\'-0"'), (fx['cmu'], None), (fx['beam'], None)):
            det.line([(x - 1.5, z), P(-3, z)], stroke='#0b5d3b', sw=0.5,
                     extra='stroke-dasharray="7 3 1 3"')
    # bearing heights, written in the rooms
    det.text(Pb(12, b['beam'] - 30), f'ROOF BEARING {fmt_fi(b["beam"])}', 8, weight='bold', fill='#0b5d3b')
    q = Ps(12, s['beam'] - 32)
    det.text(q, f'ROOF BEARING {fmt_fi(s["beam"])}', 8, weight='bold', fill='#0b5d3b', anchor='end')
    det.dim((XB, -d.EDGE_D), (XB + d.EDGE_W, -d.EDGE_D), (0, -4), f'{d.EDGE_W:g}"')
    det.dim((XS - d.EDGE_W, -d.EDGE_D), (XS, -d.EDGE_D), (0, -4), f'{d.EDGE_W:g}"')
    # overhangs, from the EIFS face
    env = d.INSUL_T + d.EIFS_T
    for xe, P, fx, zf in ((xeb, Pb, b, zb), (xes, Ps, s, zs)):
        xw = P(-env, 0)[0]
        z = zf(fx['eave']) - 5
        det.dim((min(xe, xw), z), (max(xe, xw), z), (0, -0.01), fmt_in(abs(xe - xw)))
    det.text((XB + 27, 92), 'HIGH WALL (B)', 9, anchor='middle', weight='bold')
    det.text((XS - 26, 36), 'LOW WALL (S)', 9, anchor='middle', weight='bold')
    det.text((30, -34), 'ELEVATION OF THE HIGH WALL', 9, anchor='middle', weight='bold')
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 10 * U
    r = gs.place_det(sh, det, fitz.Rect(dr.x0 + g, dr.y0 + g + DROP, dr.x1 - g, dr.y1 - g),
                     'WALL SECTION, LOOKING EAST', f'1:{RATIO} on ANSI C (3/4" = 1\'-0")',
                     align='top', halign='left')
    kx = r.x0 + (XB + ROOM + gap + 12) * det.k * det.Q
    rest = notes_block(pen, fitz.Rect(kx, dr.y0 + g, dr.x1 - g, dr.y0 + 336),
                       [('KEY', [f'{i + 1}: {t}' for i, t in enumerate(_keys(m))])])
    assert not rest, rest
    rest = notes_block(pen, fitz.Rect(dr.x1 - g - 158, dr.y0 + 345, dr.x1 - g, dr.y1 - 190), [_eifs_spec()])
    assert not rest, rest
    _door_slab(sh, m, fitz.Rect(r.x0 + 84 * det.k * det.Q, dr.y1 - 173, dr.x1 - g, dr.y1 - 2 * U))
    return sh


def _door_slab(sh, m, rect):
    """Section along the fall of the notch's slab, back wall to outer edge
    (the entry alcove's is the same, shorter and falling N)."""
    alc, q = gen_cmu2.door_slabs(m)
    det = gs.Det(RATIO)
    env, g = d.INSUL_T + d.EIFS_T, -d.FF_GRADE
    L, j, t = abs(q['y1'] - q['y0']), d.DOOR_SLAB_JOINT, d.DOOR_SLAB_T
    w, dp = d.DOOR_SLAB_EDGE
    h = dp - t                                              # the thickening, its inside face at 45 degrees
    z = lambda x: d.DOOR_SLAB_TOP - d.DOOR_SLAB_SLOPE * x   # x from the house slab's edge
    lo, hi = -19.5, 5
    det.rect(-14, lo, L + 14, g, fill=C['soil'], stroke='none')
    det.poly([(j, z(j)), (L, z(L)), (L, z(L) - dp), (L - w, z(L - w) - dp), (L - w - h, z(L - w - h) - t),
              (j, z(j) - t)], fill=C['conc'], sw=1.0)
    det.rect(0, z(0) - t, j, z(0), fill='#222', stroke='none')          # rubber strip
    red = '#c0392b'
    det.line([(j + 2, z(j + 2) - 1.75), (L - 2, z(L - 2) - 1.75)], stroke=red, sw=0.9, extra='stroke-dasharray="6 2"')
    for x in (L - w + 3.0, L - 3.25):
        c = z(x) - dp + 3.25
        det.poly([(x + 0.45 * math.cos(a * math.pi / 4), c + 0.45 * math.sin(a * math.pi / 4)) for a in range(8)], fill=red, stroke='none')
    xb = L - w + 3.0
    det.leader((xb, z(xb) - dp + 3.25), (L - w - h - 3, -17.4), '(2) #5', anchor='end', col=red)
    xj = abs(q['joints'][0][0][1] - q['y0'])                # sawn joint
    det.line([(xj, z(xj)), (xj, z(xj) - 1)], stroke='#000', sw=1.6)
    det.line([(L, g), (L + 14, g)], sw=1.8)
    det.rect(-14, lo, 0, 0, fill=C['conc'], sw=1.0)         # the house slab's edge, its outside part
    det.rect(-d.WALL_T, 0, 0, hi, fill=C['cmu'], sw=0.8)
    stop = FOAM_STOP - d.FF_GRADE
    det.rect(0, stop, d.INSUL_T, hi, fill=C['foam'], sw=0.5)
    det.rect(d.INSUL_T, stop, env, hi, fill=C['eifs'], sw=0.5)
    grn = '#0b5d3b'
    det.line([(env + 1, 0), (L + 14, 0)], stroke=grn, sw=0.5, extra='stroke-dasharray="7 3 1 3"')
    det.text((L + 15, -0.9), 'FF', 8, weight='bold', fill=grn)
    det.dim((10, z(10)), (10, 0), (-0.01, 0), '', at='mid')
    det.text((12, -3), f'{-d.DOOR_SLAB_TOP:g}" at the wall', 8, weight='bold', fill=grn)
    det.dim((L - 6, z(L)), (L - 6, 0), (-0.01, 0), '', at='mid')
    det.text((L - 8, -4), f'{fmt_in(-z(L))} at the edge', 8, weight='bold', fill=grn, anchor='end')
    det.dim((L + 4, z(L) - dp), (L + 4, z(L)), (-0.01, 0), '', at='mid')
    det.text((L + 6, z(L) - dp / 2 - 1.5), f'{dp:g}"', 8, weight='bold', fill=grn)
    det.dim((L - w, z(L) - dp + 0.4), (L, z(L) - dp + 0.4), (0, -0.01), '', at='mid')
    det.text((L - w / 2, z(L) - dp + 5.4), f'{w:g}"', 8, weight='bold', fill=grn, anchor='middle')
    det.text((L / 2, z(L / 2) - t - 4), f'{t:g}" slab, compacted sand', 8, anchor='middle')
    det.leader((xj, z(xj) - 0.2), (xj + 4, -2.6), 'sawn joint', anchor='start')
    e = L - d.DOOR_SLAB_PAST                                # under the roof edge
    det.line([(e, hi), (e, z(e))], sw=0.6, extra='stroke-dasharray="4 3"')
    det.text((e - 1.5, 2), 'roof edge above', 8, anchor='end')
    det.dim((e, 0), (L, 0), (0, 3), fmt_fi(d.DOOR_SLAB_PAST))
    gs.place_det(sh, det, rect,
                 'SLAB AT THE NOTCH, LOOKING EAST (ENTRY ALCOVE SIMILAR, FALLS N)',
                 f'1:{RATIO} on ANSI C. Falls 1/4" per ft: 2% minimum, FBC-R R401.3 (2023). Alcove edge {fmt_in(-alc["z"](alc["y1"]))} below FF. Spec: A-101.',
                 align='top', halign='left')
