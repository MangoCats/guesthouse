"""X-8, LATER, reference only: three small projects for after move-in, not in the contract or the
permit set.  The sound seal of the water heater panel (it comes with the heat pump heater, X-6),
motors for the high windows (CMU2-10) and the closet's doors (CMU2-17).  What is built now, ready
for them, is on A-601, E-102 and A-104."""
import fitz

import design as d
import gen_furnish as gf
import gen_hpwh
import gen_sheets as gs
import titleblock as tb
from cmu2_model import Model, fmt_fi
from titleblock import U, new_sheet

C_NEW, C_NOW = '#c62828', '#3949ab'
MOTOR = (18.0, 2.0)                    # a chain motor on the sash's bottom rail, about


def window_det(m: Model):
    """Det, 1:24: the N wall from the kitchen, over 3'-0": built now (blue), to add (red)."""
    det, r = gs.Det(24), gen_hpwh.routes(m)
    top, z0 = r['ceil'](r['n_face']), 36.0
    x0, xe, zl = d.W_IN, 200.0 + d.WALL_T, gs.HW_LV_Z
    det.rect(x0 - 7.6, z0, x0, top, fill='#e4e4e4', stroke='#555', sw=0.6)
    det.rect(x0, z0, d.WH_E_IN, top, fill='#f9f2e2', stroke='#8e5a2b', sw=0.6)
    det.rect(x0, d.LEVEL_COVE[1], d.WH_E_IN, top, fill='#ffffff', stroke='#8e5a2b', sw=0.6)     # white over C1 and T (CMU2-39, A-602)
    det.line([(x0 - 7.6, top), (xe, top)], sw=1.4)
    det.line([(xe, z0), (xe, top)], sw=1.0)
    det.rect(x0 + d.WH_COVE_W, d.LEVEL_COVE[0], xe, d.LEVEL_COVE[1], fill='#fbf3e0', stroke='#7a5200', sw=0.6)     # trim T (A-105)
    hw = []
    for o in m.openings:
        if o.run != 'N' or o.kind == 'penetration':
            continue
        lo, hi = (m.pt('N', s)[0] for s in m.op_s[o.id])
        zb = o.head - 24 if o.high else max(o.sill or 0, z0)
        det.rect(lo, zb, hi, o.head, fill='#eaf3fd', stroke='#555', sw=0.7)
        det.text(((lo + hi) / 2, (zb + o.head) / 2 + (3 if o.high else -1)), o.id, 8, anchor='middle', fill='#555')
        if o.high:
            hw.append(((lo + hi) / 2, zb))
    hw.sort()
    # the W cove's end, its low voltage cable, the boxes
    c1 = r['cove_y'][1]
    zt = d.LEVEL_COVE[1]
    det.rect(x0, zt - d.WH_COVE_H, x0 + d.WH_COVE_W, zt, fill='#f6e7c8', stroke='#7a5200', sw=1.0)
    cx, px = x0 + d.WH_COVE_W + 1.0, gs.PIER_SWITCH_X            # past the cove's front, not in it
    dash = 'stroke-dasharray="7 2 1.5 2"'
    det.line([(cx, zt + 1), (cx, zl), (hw[-1][0], zl)], stroke=C_NOW, sw=1.6, extra=dash)
    det.line([(px, zl), (px, 57)], stroke=C_NOW, sw=1.6, extra=dash)
    det.rect(px - 3.2, 45.7, px + 3.2, 50.3, fill='#fff', stroke='#555', sw=0.8)
    det.rect(px - 1.4, 52.7, px + 1.4, 57.3, fill='#dfe3f6', stroke=C_NOW, sw=1.2)
    for x, zb in hw:
        bw, bh, _bd = gs.SM_BOX['5748WH']                    # on its side: over the trim, under the sill
        det.rect(x - bh / 2, zl - bw / 2, x + bh / 2, zl + bw / 2, fill='#dfe3f6', stroke=C_NOW, sw=1.0)
        det.rect(x - MOTOR[0] / 2, zb + 0.4, x + MOTOR[0] / 2, zb + 0.4 + MOTOR[1], fill='#f6d5d5', stroke=C_NEW, sw=1.1)
    det.rect(cx - 12, zt, cx - 2, zt + 2.5, fill='#f6d5d5', stroke=C_NEW, sw=1.1)
    for p, t, lines, col in (
            ((cx - 7, zt + 1.6), (cx - 13, zt + 17), ['24 V supply,', 'on top of', 'the W cove'], C_NEW),
            ((hw[1][0] + 7, hw[1][1] + 1.2), (hw[1][0] + 14, 129), ['chain', 'motor on', 'each sash'], C_NEW),
            ((hw[0][0] - 3, zl), (54, 97), [f'cable and box under each sill, {fmt_fi(zl)}', 'AFF: now, blank covers'], C_NOW),
            ((px - 1.4, 55), (px + 6, 95), ['box HW: now. Wall', 'control: later'], C_NOW)):
        det.leader(p, t, lines[0], col=col)
        for i, s in enumerate(lines[1:]):
            det.text((t[0] + 1.0, t[1] - 5.0 * (i + 1) - 1.0), s, 8, fill=col)
    return det


def closet_plan(m: Model):
    """The plan with the furniture and the closet pairs' swings."""
    v = gs.plan_base(m, kinds=(), label_at={'CLOSET': (410, 58, 30), 'BEDROOM': (352, 140, 30),
                                          'MASTER BATH': (212, 50)})
    for fx in sorted(d.FIXTURES, key=gf.fixture_order):
        if fx['kind'] != 'toilet':                         # the crop would cut through it
            gf.draw_fixture(v, m, fx)
    for ds in d.DOOR_SWINGS:
        if ds.get('later'):
            for h, tip, arc in gf.part_door_swing(ds, 0, 90):
                v.pline([h, tip], stroke=C_NEW, sw=2.0)
                v.pline(arc, stroke=C_NEW, sw=0.9, extra='stroke-dasharray="4 3"')
    for o in gs.door_openings(m):
        if o['mark'] in ('D7', 'D8'):
            v.text(o['at'](sum(o['s']) / 2, -8.0), o['mark'], size=gs.PX8 + 1, fill='#a01818', weight='bold', dy=4, halo=True)
    return v


def write_later_small(m: Model, doc, sheet_of):
    """X-8."""
    f = gs.wh_panel_facts()
    ro = next(o['s'] for o in gs.door_openings(m) if o['mark'] == 'D7')
    sh = new_sheet(doc, gs.fields('X-8', sheet_of, 'LATER: SMALL PROJECTS', 'Panel seal, window motors, closet doors',
                                  scale='As noted', file='cmu2/gen_later.py'), notes=[
        ('STATUS', ['Reference only. Put off: not in the contract or the permit set. Each can be done alone, any time after move-in.']),
        ('1  SOUND SEAL', [
            'Only with the heat pump heater (X-6): it has a fan and a compressor. The plain electric heater needs none.',
            'Built now: a one-sheet plywood panel on flat 2x6 furring (M-103), room behind it for the thicker one.',
            f'To add it: a new panel in two pieces, two layers of 1/2" plywood with vinyl between, about {10 * round(f["lb"] / 10):g} lb, '
            'gaskets on all four sides. Same furring and header.']),
        ('2  WINDOW MOTORS', [
            'Built now: HW1-HW3 with hand cranks on operators that can take a motor (A-601); box HW, a box under each sill, 18/4 cable '
            'between them and to the top of the W cove (E-102). No power on it.',
            'To add them: a 24 V chain motor for each window, from the window maker\'s list; a listed 24 V supply; a '
            'wall control at box HW; a rain sensor.',
            'The supply needs power that is always on. The outlet over the S end of C1 is switched ($a): an '
            'electrician adds one that is not.',
            'A wireless rain sensor needs no hole through the wall. Keep the cranks and the pole for a power cut.']),
        ('3  CLOSET DOORS', [
            f'Built now: two openings, framed {gs.fin(ro[1] - ro[0])} x {gs.fin(d.CLOSET_RO_H)} high, plywood strips on the raw edges, casings (A-104).',
            'To add them: take off the casings and the strips, set a prehung 5\'-0" x 6\'-8" pair (two 30" leaves, into the bedroom) in each, '
            'put the casings back.',
            'Red: the leaves open. Keep the floor under the swings clear.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 8 * U
    y1, y2 = dr.y0 + 4.5 * 72, dr.y0 + 10.0 * 72
    gs.place_det(sh, gs.wh_panel_seal_det(m), fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x1 - g, y1),
                 '1  P-WH PANEL: SOUND SEAL', '', align='top', halign='left')
    gs.place_det(sh, window_det(m), fitz.Rect(dr.x0 + g, y1 + g, dr.x1 - g, y2),
                 '2  HIGH WINDOWS: MOTORS', '. N wall from the kitchen, from 3\'-0" AFF up. Blue: built now. Red: to add.',
                 align='top', halign='left')
    v, out = closet_plan(m), {}
    gs.place_crop(page, gs.crop_svg(v.out, v, 262, 0, 485, 172), fitz.Rect(dr.x0 + g, y2 + g, dr.x0 + g + 223 / gen_hpwh.PART_RATIO * 72, dr.y1 - 34 * U),
                  72 / gen_hpwh.PART_RATIO / gs.S, out=out)
    pr = out['rect']
    pen.text((pr.x0, pr.y1 + 14 * U), '3  CLOSET DOORS, D7 AND D8', 10, 'tbb')
    pen.text((pr.x0, pr.y1 + 26 * U), tb.scale_label(gen_hpwh.PART_RATIO, '. Plan N is up. Furniture as on X-1.'), 8)
    gs.overflow_box(pen, sh, fitz.Rect(pr.x1 + 20 * U, y2 + 30 * U, pr.x1 + 300 * U, dr.y1 - g))
    return sh
