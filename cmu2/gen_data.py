"""Data cables to the eaves (owner, 2026-12-28, CMU2-31): J8-J9 over W1, J10-J11, J12-J13 and J14-J15 at the NW, NE and
SW roof corners.  Each goes from the plate on P-HB-E through coves C2 and C3, high, up inside a bearing wall, along one rafter
bay under the foam and through the 2x10 block over an outside wall to a box in the soffit.  Drawn on E-103."""
from __future__ import annotations

import math

import design as d
import gen_cmu2
import gen_furnish as gf
import gen_sheets as gs
from cmu2_model import Model, fmt_fi

CONDUIT, CONDUIT_OD, HOLE = '3/4"', 1.05, 1.125     # flexible plastic conduit (ENT); the hole for it
BOX = 4.0                                           # soffit box, round or square
HOLE_UP = 2.75                                      # hole's middle over the rafter's underside: 2" of wood under it, foam over it
SLACK = 36.0                                        # cable left over at the two ends together
COVE_OFF, COVE_STEP = 1.0, 1.4                      # cables in the cove: the first off the wall, then apart
# plate jack, far jack, place, bearing wall, plan x in the bay, outside wall crossed, soffit box (plan), which way
RUNS = (('J8', 'J9', 'Overhang, over W1 and D1', 'P-KIT-S', 62.4, 'N', (62.4, 348.0), 1),
        ('J10', 'J11', 'NW corner', 'P-KIT-S', 29.5, 'WN', (-7.1, 372.0), 1),
        ('J12', 'J13', 'NE corner', 'P-LV-BR', 299.5, 'E', (299.5, 373.5), 1),
        ('J14', 'J15', 'SW corner', 'P-KIT-S', 25.5, 'S', (-7.1, -4.0), -1))


def _cross(a, b, p, q):
    """Do the segments a-b and p-q cross?"""
    s = lambda u, v, w: (v[0] - u[0]) * (w[1] - u[1]) - (v[1] - u[1]) * (w[0] - u[0])
    return s(a, b, p) * s(a, b, q) < 0 and s(p, q, a) * s(p, q, b) < 0


def _seg_dist(c, a, b):
    L2 = (b[0] - a[0]) ** 2 + (b[1] - a[1]) ** 2
    t = max(0.0, min(1.0, ((c[0] - a[0]) * (b[0] - a[0]) + (c[1] - a[1]) * (b[1] - a[1])) / (L2 or 1.0)))
    return math.dist(c, (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))


def eave_runs(m: Model):
    """[dict] in the order of RUNS.  cable: plan points, plate to riser; conduit: riser to box; bay: the two rafters' numbers;
    room: clear width there, rafter to rafter, less the wall under it if that is narrower; drilled: rafters crossed;
    lookouts: lookouts crossed (none); gap: from the box to the nearest rafter, lookout, edge board or finished wall;
    grade: soffit over grade; ft: cable length, slack in it."""
    import gen_struct as st
    raf, looks = st.rafters(m), st.lookouts(m)
    plate = gs.at_part('P-HB-E', gs.DATA_JACK_S, 'R')[0]
    hb = gf.part_by_id('P-HB-E').pts[0][0]
    ring, face = gen_cmu2.roof_outline(m), gen_cmu2.offset_outline(m, -(d.INSUL_T + d.EIFS_T))
    out = []
    for i, (a, b, where, part, x, wall, box, sg) in enumerate(RUNS):
        off, p = COVE_OFF + COVE_STEP * i, gf.part_by_id(part)
        s = next(q / 10 for q in range(20000) if gf.part_at(p, q / 10)[0][0] >= x - 0.05)
        riser = gf.part_at(p, s)[0]
        cable = [plate, (hb, plate[1]), (hb, d.KIT_Y + d.T6 / 2 + off)]
        if part == 'P-LV-BR':
            cable.append(gs.at_part(part, 3.0, 'L', off)[0])
        cable += [gs.at_part(part, s, 'L', off)[0], riser]
        conduit = [riser, (x, box[1])] + ([box] if abs(box[0] - x) > 0.1 else [])
        pcs = [(q['no'], (q['x'], q['n']) if sg > 0 else (q['xs'], q['s'])) for q in raf]
        pcs = [(no, ((x_, y[0]), (x_, y[1]))) for no, (x_, y) in pcs if y]
        lo = max((q for q in pcs if q[1][0][0] < x), key=lambda q: q[1][0][0])
        hi = min((q for q in pcs if q[1][0][0] > x), key=lambda q: q[1][0][0])
        room = (lo[1][0][0] + d.RAFTER_W / 2, hi[1][0][0] - d.RAFTER_W / 2)
        legs = list(zip(conduit, conduit[1:]))
        drilled = [no for no, (u, v) in pcs if any(_cross(*g, u, v) for g in legs)]
        cut = [q for q in looks if any(_cross(*g, *q) for g in legs)]
        wood = [_seg_dist(box, *q) - d.RAFTER_W / 2 for q in [q for _n, q in pcs] + list(looks)]
        edge = min(_seg_dist(box, *q) for q in zip(ring, ring[1:] + ring[:1])) - d.RAFTER_W
        fin = min(_seg_dist(box, *q) for q in zip(face, face[1:] + face[:1]))
        zc = m.tie_top(riser) - gs.STRIP_DROP
        rise = zc - gs.HBE_DEV_Z + gs.STRIP_DROP
        run = sum(math.dist(u, v) for u, v in zip(cable, cable[1:])) + sum(math.dist(u, v) for u, v in legs) * math.hypot(1, d.ROOF_SLOPE)
        out.append(dict(a=a, b=b, where=where, part=part, s=s, x=x, wall=wall, box=box, cable=cable, conduit=conduit, bay=(lo[0], hi[0]),
                        room=room, drilled=drilled, lookouts=cut, gap=min(*wood, edge, fin) - BOX / 2,
                        grade=m.tie_top(box) - d.SOFFIT_T + d.FF_GRADE, ft=math.ceil((run + rise + SLACK) / 12)))
    return out


def table(m: Model):
    """E-103's table: (jacks, to, way, rafter drilled in its tail, soffit over grade, cable)."""
    cove = {'P-KIT-S': 'in C2', 'P-LV-BR': 'in C2, C3'}
    rows = [('J1', 'Residence', 'pull box PB, underground conduit', '-', '-', '-'),
            ('J2-J3', 'Office, 16" AFF', 'P-HB-E, ledge LG1, P-HALL-E, over the office door', '-', '-', '-'),
            ('J4-J5, J6-J7', 'Wall niche, 35" AFF', 'P-HB-E, P-KIT-S; one 2-port plate J5 J7', '-', '-', '-')]
    for r in eave_runs(m):
        rows.append((f'{r["a"]}-{r["b"]}', r['where'], f'{cove[r["part"]]}, then bay {r["bay"][0]}-{r["bay"][1]}',
                     f'rafter {r["drilled"][0]}' if r['drilled'] else 'none', fmt_fi(round(r['grade'])), f'{r["ft"]} ft'))
    return rows


def eave_det(m: Model):
    """Det 1:16: a conduit from the cove to the soffit box, along its rafter bay, the bay's length left out."""
    import gen_struct as st
    det = gs.Det(16)
    t, sl, g, h = d.WALL_T, d.ROOF_SLOPE, d.RAFTER_SEAT, d.ROOF_LAYERS[1][1]
    z = lambda x: -sl * x                                      # ceiling plane, 0 at the outside block face
    a, b = d.INSUL_T, d.INSUL_T + d.EIFS_T
    eave, w0, x1, low = -(b + d.ROOF_OVERHANG), 40.0, 53.0, -27.0
    w1 = w0 + d.T6
    band = lambda p, q, lo, hi, **k: det.poly([(p, z(p) + lo), (q, z(q) + lo), (q, z(q) + hi), (p, z(p) + hi)], **k)
    T = st._roof(det, eave, x1, z, foam=(1.5, x1))
    for p, q in ((t, w0), (w1, x1)):
        band(p, q, 0, g, fill='#e3e3e3', sw=0.6)
    band(eave, x1, T, T + 1.0, fill='#5b7083', sw=0.5)
    det.poly([(0, low + 6), (t, low + 6), (t, z(t) + g - 1.5), (0, g - 1.5)], fill=st.C_CONC, sw=1.0)
    band(0, t, g - 1.5, g, fill=st.C_PT, sw=0.8)
    det.poly([(-a, low + 6), (0, low + 6), (0, 0), (-a, z(-a))], fill='#f6cdd6', sw=0.5)
    det.poly([(-b, low + 6), (-a, low + 6), (-a, z(-a)), (-b, z(-b))], fill='#777', sw=0.4)
    band(eave, -b, g - d.SOFFIT_T, g, fill='#777', sw=0.4)
    band(0, 1.5, g, g + h, fill='#d9b779', sw=1.0)             # the block
    band(eave, eave + 1.5, g, g + h, fill='#d9b779', sw=0.9)
    # the bearing wall: plates, a stud past the cut, plywood; the cove on its living side
    f0, f1, zw = w0 + d.PLY_T, w1 - d.PLY_T, z((w0 + w1) / 2)
    det.rect(f0, low, f1, zw - 4.0, fill='#f8efdd', stroke='#8e5a2b', sw=0.6)
    det.rect(f0, zw - 4.0, f1, zw - 2.5, fill=st.C_WOOD, sw=0.9)
    det.poly([(f0, zw - 2.5), (f1, zw - 2.5), (f1, z(f1) + g), (f0, z(f0) + g)], fill=st.C_WOOD, sw=0.9)
    for p, q in ((w0, f0), (f1, w1)):
        det.poly([(p, low), (q, low), (q, z(q)), (p, z(p))], fill='#e3c48b', stroke='#8e5a2b', sw=0.6)
    zt, cd = z(w0) - 8.0, d.KIT_COVE_D                         # the cable: high in the cove, under the plates
    zb, c0 = z(w0) - (m.tie_top((60.0, d.KIT_Y + d.T6 / 2)) - d.LEVEL_COVE[1]), w0 - cd            # C2: its bottom; its front
    det.poly([(c0, zb), (w0, zb), (w0, z(w0)), (c0, z(c0))], fill='#fffdf6', stroke='none')
    det.rect(c0, zb, w0, zb + gs.COVE_PLY, fill='#e3c48b', stroke='#8e5a2b', sw=0.7)
    det.poly([(c0, zb), (c0 + gs.COVE_PLY, zb), (c0 + gs.COVE_PLY, z(c0) - d.WALL_GAP), (c0, z(c0) - d.WALL_GAP)], fill='#e3c48b', stroke='#8e5a2b', sw=0.7)
    # conduit, cable, box
    r, xr, xb = CONDUIT_OD / 2, (f0 + f1) / 2, (eave + 1.5 - b) / 2
    zu = lambda x: z(x) + g + HOLE_UP
    path = [(w0 - 0.4, zt + 1.6), (xr - 1.0, zt + 1.6), (xr, zt + 2.8), (xr, zu(xr) - 1.2), (xr - 1.2, zu(xr - 1.2)), (xb, zu(xb))]
    det.line(path, stroke=gs.C_DATA, sw=2 * r * det.Q)
    det.line(path, stroke='#dfe3f6', sw=2 * r * det.Q - 2.4)
    det.line([(w0 - cd * 0.0 - 2.2, zt + 0.3), (w0 - 1.2, zt + 1.4)] + path, stroke=gs.C_DATA, sw=1.0)
    band(xb - BOX / 2, xb + BOX / 2, g, g + HOLE_UP + 1.0, fill='#fff', stroke=gs.C_DATA, sw=1.4)
    band(xb - BOX / 2 - 0.4, xb + BOX / 2 + 0.4, g - d.SOFFIT_T - 0.6, g - d.SOFFIT_T, fill='#333', sw=0.4)
    for x_, q in ((-0.5, zu(-0.5)), (2.0, zu(2.0)), (w0 - 0.5, zt + 1.6)):                    # sealant
        det.rect(x_ - 0.45, q - 1.0, x_ + 0.45, q + 1.0, fill='#e07b00', stroke='none')
    xm = (t + w0 - cd) / 2 + 1.0                               # the length left out
    for q in (xm - 1.2, xm + 1.2):
        det.line([(q - 0.8, z(q) - 1.5), (q + 0.4, z(q) + 4.5), (q - 0.4, z(q) + 6.5), (q + 0.8, z(q) + T + 2.5)], stroke='#333', sw=0.9)
    xl = x1 + 3.0
    for p, zq, s in (((x1 - 3.0, z(x1 - 3.0) + g + h - 2.0), 6.6, 'foam, over the conduit'),
                     ((w0 - cd - 2.0, zu(w0 - cd - 2.0)), 2.8, f'{CONDUIT} flexible conduit: 1 cable + pull string'),
                     ((xr, zw - 2.0), -1.0, f'{gs.fin(HOLE)} hole, top plates of the bearing wall'),
                     ((2.0, zu(2.0) - 0.8), -4.8, f'{gs.fin(HOLE)} hole in the 2x10 block; orange: seal (G-003)'),
                     ((w0 - 1.7, zt + 0.8), -8.6, 'cable in the cove, high, against the wall')):
        det.leader(p, (xl, zq), s)
    det.line([(xb, z(xb) + g - 0.9), (xb, -5.2)], stroke='#333', sw=0.5)
    for i, s in enumerate(('soffit box,', 'blank cover', 'on a gasket')):
        det.text((-b - 1.0, -8.0 - 3.0 * i), s, 8, anchor='end', fill='#333')
    det.leader((t - 2.0, -11.0), (t + 2.5, -13.0), 'tie beam:')
    det.text((t + 3.0, -16.6), 'NEVER drilled', 8, fill='#333')
    det.text((-b - 1.0, low + 7.0), 'OUTSIDE', 8, anchor='end', weight='bold')
    det.text((w0 - cd / 2, zb + 1.8), 'C2, C3', 8, anchor='middle', fill='#5b3a00')
    return det


def draw_eave_runs(v, m: Model):
    """The four runs on a plan: roof edge, the rafters beside each, cable (dotted), conduit (solid), soffit boxes."""
    import gen_struct as st
    runs = eave_runs(m)
    ring = gen_cmu2.roof_outline(m)
    v.pline(ring + ring[:1], stroke='#999', sw=0.8, extra='stroke-dasharray="8 4"')
    raf = {q['no']: q for q in st.rafters(m)}
    C = '#b9a3d6'
    for no in sorted({n for r in runs for n in r['bay']}):
        q = raf[no]
        south = no in runs[3]['bay']
        for x, y in ((q['x'], q['n']),) + (((q['xs'], q['s']),) if south else ()):
            v.pline([(x, y[0]), (x, y[1])], stroke=C, sw=0.9)
        y = q['n'][1] + 8
        v.text((q['x'] + (5 if no == 19 else 0), y), str(no), size=gs.PX8, fill='#7a55ad', weight='bold', dy=4, halo=True)
    for r in runs:
        v.pline(r['cable'], stroke=gs.C_DATA, sw=1.0, extra='stroke-dasharray="2 2"')
        v.pline(r['conduit'], stroke=gs.C_DATA, sw=1.8)
        x, y = r['conduit'][0]
        v.add(f'<circle cx="{v.X(x):.2f}" cy="{v.Y(y):.2f}" r="{1.5 * gs.S:.2f}" fill="#fff" stroke="{gs.C_DATA}" stroke-width="1.2"/>')
        (x, y), k = r['box'], BOX / 2 + 0.6
        v.poly([(x - k, y - k), (x + k, y - k), (x + k, y + k), (x - k, y + k)], fill='#dfe3f6', stroke=gs.C_DATA, sw=1.4)
    return runs
