"""A-303, flashing: window head, sill and jamb, door sill, a pipe through the wall, the two roof edges
(second sheet review, 2026-12-28, D14)."""
import math

import fitz

import design as d
import gen_sheets as gs
from cmu2_model import Model
from gen_cmu2 import C_EIFS, C_INSUL
from titleblock import U, new_sheet, notes_block

FILE = 'cmu2/gen_flash.py'
RATIO = 4                                          # 3" = 1'-0"
CONC, GROUT, WHITE, METAL, WOOD, DECK = '#d6d6d6', '#c4c4c4', '#ffffff', '#5a7085', '#f3e2c0', '#d9b27a'
FLASH, SEAL, ROD, MEMB, DRIP = '#1f5fd0', '#d9660a', '#7a7a7a', '#111111', '#7d3cb5'
T, FO, EI = d.WALL_T, d.INSUL_T, d.EIFS_T
ENV = FO + EI
FRAME_D, SHIM, GAP = d.WIN_FRAME_D, 0.25, 0.5                # a window frame's depth (typical), shim space, the EIFS off the frame
LX = T + 1.4                                       # where the labels start


def _det():
    det = gs.Det(RATIO, Q=20)
    det.tick = 0.18
    return det


def _labels(det, rows, x=LX):
    """[(point, z of the text, text)]: leaders to one column at x; '|' breaks a line."""
    for p, z, s in rows:
        first, *more = s.split('|')
        det.leader(p, (x, z), first)
        for k, w in enumerate(more, 1):
            det.text((x + 0.25 * det.fs(8) / det.Q, z - 0.3 * det.fs(8) / det.Q - k * 1.12 * det.fs(8) / det.Q), w, 8, fill='#333')


def _dot(det, p, r, fill):
    det.poly([(p[0] + r * math.cos(math.pi * i / 10), p[1] + r * math.sin(math.pi * i / 10)) for i in range(20)], fill=fill, stroke='#333', sw=0.6)


def _profile(det, f, block_fill=CONC):
    """What head and jamb share: block, barrier, foam wrapped in its coats, frame, seals.  f maps (n = in from the
    block's face, h = into the wall from the opening's edge) to the detail."""
    P = lambda pts: [f(*p) for p in pts]
    H, e = 6.5, SHIM + GAP - 0.25                  # wall shown; the foam's edge, GAP off the frame
    det.poly(P([(0, 0), (T, 0), (T, H), (0, H)]), fill=block_fill, sw=1.1)
    det.poly(P([(-FO, e + 0.2), (0, e + 0.2), (0, H), (-FO, H)]), fill=C_INSUL, sw=0.5)
    det.poly(P([(-ENV, e), (0, e), (0, e + 0.2), (-FO, e + 0.2), (-FO, H), (-ENV, H)]), fill=C_EIFS, sw=0.5)
    det.line(P([(0, H), (0, 0), (T - 1.6, 0)]), stroke=FLASH, sw=3.4)
    # frame: two chambers, the glass
    b = -SHIM
    det.poly(P([(0, b), (FRAME_D, b), (FRAME_D, b - 2.2), (0, b - 2.2)]), fill=WHITE, sw=1.2)
    det.line(P([(FRAME_D * 0.55, b), (FRAME_D * 0.55, b - 2.2)]), sw=0.7)
    det.poly(P([(1.0, b - 1.7), (1.8, b - 1.7), (1.8, b - 3.6), (1.0, b - 3.6)]), fill='#dcebf9', stroke='#4a6f94', sw=0.8)
    # outside joint: rod in the corner, sealant from the coats to the frame's face
    det.poly(P([(-0.75, e), (0, e), (0, b - 0.45), (-0.22, b - 0.45)]), fill=SEAL, stroke='#333', sw=0.5)
    _dot(det, f(-0.2, e - 0.24), 0.18, ROD)
    # inside: rod and sealant between frame and wall
    det.poly(P([(FRAME_D - 0.35, 0), (FRAME_D, 0), (FRAME_D, b), (FRAME_D - 0.35, b)]), fill=SEAL, stroke='#333', sw=0.5)
    _dot(det, f(FRAME_D - 0.55, b / 2), 0.13, ROD)
    return e, b


def det_head(m):
    det = _det()
    e, b = _profile(det, lambda n, h: (n, h))
    det.text((-ENV, 6.8), 'OUTSIDE', 8, weight='bold')
    det.line([(-ENV - 0.02, e - 0.02), (-ENV + 0.15, e - 0.22), (-ENV + 0.3, e - 0.02)], stroke='#333', sw=1.4)
    _labels(det, [((5.0, 5.3), 5.6, 'lintel or tie beam'), ((0.04, 4.0), 4.6, 'liquid barrier on the block,|lapped 2" over the flashing'),
                  ((-0.9, 2.2), 2.8, 'foam, its edge wrapped in|base coat and mesh'), ((4.6, 0.02), 1.0, 'liquid flashing, block to frame'),
                  ((-ENV + 0.15, e - 0.12), 0.1, 'drip'), ((FRAME_D - 0.15, b / 2), -0.8, 'inside: rod + sealant all round,|the air seal'),
                  ((-0.35, e - 0.3), -2.6, 'outside: 1/2" joint, rod + sealant|bonded to base coat and frame')])
    return det


def det_jamb(m):
    """In plan, outside at the left, the opening below."""
    det = _det()
    e, b = _profile(det, lambda n, h: (n, h), GROUT)
    det.text((-ENV, 6.8), 'OUTSIDE', 8, weight='bold')
    x = 2.3
    det.line([(x, b - 0.6), (x, 3.0)], stroke='#111', sw=2.6)
    det.rect(x - 0.3, b - 0.75, x + 0.3, b - 0.6, fill='#111')
    det.rect(x - 0.45, b, x + 0.45, 0, fill='#b98f5a', sw=0.5)
    _labels(det, [((5.0, 5.3), 5.6, 'jamb cell, grouted; or the pour'), ((x, 2.4), 4.6, 'anchor through the frame, by|the product approval (A-601)'),
                  ((0.04, 3.2), 2.8, 'liquid flashing turned 4" onto|the face, then the barrier'),
                  ((x + 0.4, b / 2), 1.0, 'plastic shim at each anchor, 1/4"'), ((FRAME_D - 0.15, b / 2), 0.0, 'inside: rod + sealant'),
                  ((2.6, b - 1.6), -1.0, 'frame, flush with the block'), ((-0.35, e - 0.3), -2.0, 'outside: as detail 1')])
    return det


def det_sill(m):
    """The sill: pan with a back dam; the foam's top slopes out."""
    det = _det()
    H, b = 6.5, SHIM + 0.05
    det.rect(0, -H, T, 0, fill=GROUT, sw=1.1)
    _dot(det, (T / 2, -4.2), 0.31, '#c0392b')
    dam = FRAME_D + 0.25
    det.poly([(0, 0), (dam, 0), (dam, 0.25)], fill='#efe9d8', sw=0.5)                 # mortar wash, falls out
    det.poly([(dam, 0), (dam + 1.0, 0), (dam + 1.0, 0.12), (dam + 0.12, 0.12), (dam + 0.12, 1.0), (dam, 1.0)], fill='#9aa7b2', sw=0.8)
    det.line([(0, -4.0), (0, 0), (dam, 0.25), (dam, 1.05), (dam + 0.14, 1.05), (dam + 0.14, 0.14), (dam + 1.6, 0.04)], stroke=FLASH, sw=3.4)
    top = lambda x: -0.3 + 0.25 * x                                                   # the coats' slope, outward
    det.poly([(-FO, -H), (0, -H), (0, top(0) - 0.2), (-FO, top(-FO) - 0.2)], fill=C_INSUL, sw=0.5)
    det.poly([(-ENV, -H), (-FO, -H), (-FO, top(-FO) - 0.2), (0, top(0) - 0.2), (0, top(0)), (-ENV - 0.35, top(-ENV - 0.35)),
              (-ENV - 0.35, top(-ENV) - 0.45), (-ENV, top(-ENV) - 0.35)], fill=C_EIFS, sw=0.5)
    det.rect(0, b, FRAME_D, b + 2.2, fill=WHITE, sw=1.2)
    det.line([(FRAME_D * 0.55, b), (FRAME_D * 0.55, b + 2.2)], sw=0.7)
    det.rect(1.0, b + 1.7, 1.8, b + 3.6, fill='#dcebf9', stroke='#4a6f94', sw=0.8)
    det.rect(0.9, 0.08, 1.8, b, fill='#b98f5a', sw=0.5)                              # shim
    det.poly([(-0.6, top(-0.6)), (0, top(0)), (0, b + 0.4), (-0.18, b + 0.4)], fill=SEAL, stroke='#333', sw=0.5)
    _dot(det, (-0.16, 0.1), 0.17, ROD)
    det.poly([(FRAME_D, b + 0.1), (dam, b + 0.1), (dam, 0.95), (FRAME_D, 0.95)], fill=SEAL, stroke='#333', sw=0.5)
    det.text((-ENV - 0.35, 4.4), 'OUTSIDE', 8, weight='bold')
    _labels(det, [((dam + 0.06, 0.95), 3.4, 'back dam: 1 x 1 aluminum angle|in sealant, under the flashing'), ((dam - 0.12, 0.8), 1.6, 'inside: sealant to the dam'),
                  ((dam - 0.4, 0.1), 0.6, 'mortar wash, 1/4" fall outward'), ((0.03, -2.0), -0.4, 'liquid flashing over all of it, up|the jambs 6", 4" down the face'),
                  ((-0.3, -0.05), -2.2, 'outside: rod + sealant; leave two|1" weeps: water in the pan drains|behind the foam and out below'),
                  ((T / 2, -4.2), -5.0, 'sill course, grouted, (1) #5')])
    return det


def det_threshold(m):
    """D1 cut N-S: house slab at the right, the entry slab outside."""
    det = _det()
    zo, t2, j = d.DOOR_SLAB_TOP, d.DOOR_SLAB_T, d.DOOR_SLAB_JOINT
    X = -4.6
    zs = lambda x: zo + d.DOOR_SLAB_SLOPE * (x + j)
    det.rect(0, -9.6, T + 0.6, 0, fill=CONC, sw=1.1)
    det.poly([(X, zs(X) - t2), (-j, zo - t2), (-j, zo), (X, zs(X))], fill='#e2e2e2', sw=1.0)
    det.rect(-j, zo - t2, 0, zo - 0.4, fill='#333')
    det.rect(-j, zo - 0.4, 0, zo, fill=SEAL, stroke='#333', sw=0.5)
    det.line([(-0.06, zo), (-0.06, -0.9)], stroke='#8a8a8a', sw=3.0)
    D, dam = 4.6, 4.85                                                               # the unit's sill, the dam behind it
    det.poly([(dam, 0), (dam + 0.75, 0), (dam + 0.75, 0.1), (dam + 0.1, 0.1), (dam + 0.1, 0.75), (dam, 0.75)], fill='#9aa7b2', sw=0.8)
    det.line([(0, -1.5), (0, 0.03), (dam - 0.03, 0.06), (dam - 0.03, 0.8), (dam + 0.13, 0.8), (dam + 0.13, 0.13), (dam + 1.3, 0.03)], stroke=FLASH, sw=3.2)
    det.poly([(-0.6, 0.12), (D, 0.12), (D, 1.15), (2.2, 1.15), (-0.6, 0.35)], fill='#b9c4cd', sw=1.1)
    det.rect(2.35, 1.3, 4.1, 5.6, fill='#33507e', sw=1.1)                            # the leaf
    det.line([(2.5, 1.3), (2.5, 1.15)], sw=1.6)
    det.line([(3.9, 1.3), (3.9, 1.15)], sw=1.6)
    det.poly([(D, 0.2), (dam - 0.05, 0.2), (dam - 0.05, 0.75), (D, 0.75)], fill=SEAL, stroke='#333', sw=0.5)
    det.poly([(dam + 0.15, 0.05), (dam + 0.15, 0.85), (dam + 1.9, 0.05)], fill='#e6cf9f', sw=0.8)
    det.text((X, 4.4), 'OUTSIDE', 8, weight='bold')
    up = round((1.15 - zs(-1.6)) * 4) / 4
    assert up <= 7.75, up                                                            # FBC-R R311.3.1, .2
    det.dim((-1.6, zs(-1.6)), (-1.6, 1.15), (0, 0.001), '')
    det.text((-1.9, -2.2), gs.fin(up), 8, anchor='end', weight='bold', fill='#0b5d3b')
    x = T + 1.4
    _labels(det, [((3.2, 4.6), 4.6, 'D1, opens in; frame flush with|the outside of the block'), ((dam + 1.0, 0.4), 2.4, 'beveled wood or metal strip,|1:2 at most, over the dam'),
                  ((D + 0.1, 0.5), 0.5, 'sealant, frame to dam, full width'), ((dam - 0.03, 0.03), -0.9, 'pan: liquid flashing over a dam,|6" up the jambs, down the face'),
                  ((1.0, 0.7), -3.2, 'aluminum sill of the approved|unit, its lowest; bedded in sealant'),
                  ((-0.06, -3.2), -5.2, 'bare slab edge, cement finish'), ((-j / 2, zo - 0.2), -6.6, '1/2" rubber strip, sealed|on top (S-101)')], x)
    return det


def det_pipe(m):
    """Any sleeve, box or conduit through the outside wall."""
    det = _det()
    H = 5.0
    for sg in (-1, 1):
        det.rect(0, sg * 1.9, T, sg * H, fill=CONC, sw=1.1)
        det.rect(-FO, sg * 2.4, 0, sg * H, fill=C_INSUL, sw=0.5)
        det.poly([(-ENV, sg * H), (-ENV, sg * 2.2), (0, sg * 2.2), (0, sg * 2.4), (-FO, sg * 2.4), (-FO, sg * H)], fill=C_EIFS, sw=0.5)
        det.rect(-ENV + 0.05, sg * 1.7, T, sg * 1.52, fill='#fff', sw=0.9)              # sleeve wall
        det.rect(-ENV + 0.05, sg * 1.7, -1.35, sg * 2.2, fill=SEAL, stroke='#333', sw=0.5)
        _dot(det, (-1.13, sg * 1.95), 0.2, ROD)
        det.line([(0, sg * H), (0, sg * 1.74), (-1.0, sg * 1.74)], stroke=FLASH, sw=3.4)
        for a, b in ((-ENV + 0.05, -ENV + 0.55), (T - 0.5, T)):
            det.rect(a, sg * 1.52, b, sg * 0.84, fill=SEAL, stroke='#333', sw=0.5)
    det.rect(-ENV - 1.2, -0.84, T + 0.8, 0.84, fill='#eef3f7', sw=1.0)
    det.text((3.4, -0.25), 'pipe, conduit, line set', 8, anchor='middle', fill='#333')
    det.text((-ENV, H + 0.3), 'OUTSIDE', 8, weight='bold')
    _labels(det, [((5.0, 4.0), 4.3, 'block, grouted round the sleeve'), ((0.03, 2.6), 2.7, 'barrier turned 1" out along|the sleeve, on its whole edge'),
                  ((-1.6, 1.95), 0.4, 'EIFS 1/2" off it, rod + sealant'), ((T - 0.25, -1.2), -1.4, 'foam round the pipe, sealant at|both ends; sleeves fall 1/8" out'),
                  ((5.0, -1.6), -3.7, 'sleeve: S-301, S-302')], T + 1.6)
    return det


def _edge(det, z, L, top_only=False):
    """Deck, rafter, edge board, soffit and metal fascia at a roof edge, x from the edge in."""
    g, dk = d.RAFTER_SEAT, d.ROOF_LAYERS[2][1]
    band = lambda a, b, lo, hi, **k: det.poly([(a, z(a) + lo), (b, z(b) + lo), (b, z(b) + hi), (a, z(a) + hi)], **k)
    h = 5.4                                                                          # the 2x10 is cut short below
    band(1.5, L, -dk - h, -dk, fill=WOOD, sw=0.7)
    band(0, 1.5, -dk - h, -dk, fill='#c59a5f', sw=0.9)
    band(0, L, -dk, 0, fill=DECK, sw=0.8)
    det.line([(-0.14, z(0) - 0.4), (-0.14, z(0) - dk - h)], stroke=METAL, sw=3.0)
    for a, b in ((-0.6, L + 0.3),):
        y = -dk - h
        det.line([(a, z(a) + y), (2.6, z(2.6) + y), (2.9, z(2.9) + y + 0.35), (3.3, z(3.3) + y - 0.35), (3.6, z(3.6) + y), (b, z(b) + y)], stroke='#555', sw=0.8)
    return band


def det_low(m):
    """The S, BD and S2 edges, where the water leaves: the roof rises to the right."""
    det = _det()
    s = d.ROOF_SLOPE
    z = lambda x: s * x
    L = 8.4
    _edge(det, z, L)
    det.line([(3.6, z(3.6) + 0.06), (0.0, 0.06), (-0.75, -0.06), (-0.75, -1.4), (-1.1, -1.75)], stroke=DRIP, sw=2.6)
    det.line([(L, z(L) + 0.18), (0.25, z(0.25) + 0.18)], stroke=MEMB, sw=3.0)
    det.line([(L, z(L) + 0.36), (-1.0, z(-1.0) + 0.34), (-1.12, -0.12), (-0.86, -0.22)], stroke=METAL, sw=3.2)
    det.line([(L, z(L) + 1.86), (0.4, z(0.4) + 1.86), (0.15, z(0.15) + 0.4)], stroke=METAL, sw=1.2)
    for x in (0.9, 1.5):
        _dot(det, (x, z(x) + 0.12), 0.1, SEAL)
    det.line([(-0.95, -2.2), (-0.95, -4.2), (-4.4, -4.2), (-4.9, -2.8), (-5.4, -2.2), (-5.4, -1.8), (-5.0, -1.8)], stroke='#1f5f8f', sw=1.4,
             extra='stroke-dasharray="6 4"')
    det.text((-3.2, -5.2), 'gutter: A-302', 8, anchor='middle', fill='#1f5f8f')
    _labels(det, [((5.5, z(5.5) + 1.7), 4.6, 'panel seam, 1-1/2"'), ((7.4, z(7.4) + 0.36), 3.3, 'panel, hemmed 1" round the|drip edge, free to slide'),
                  ((7.9, z(7.9) + 0.18), 1.3, 'underlayment, lapped ON the|drip edge at this edge'), ((3.2, z(3.2) + 0.08), -0.7, 'drip edge: 3-1/2" on the deck,|nailed 4" apart; two beads of|sealant under the underlayment'),
                  ((-0.14, -3.8), -3.6, 'metal fascia, its top behind|the drip edge')], L + 1.0)
    return det


def det_high(m):
    """The N edge (the rakes W and E alike): the roof falls to the right."""
    det = _det()
    s = d.ROOF_SLOPE
    z = lambda x: -s * x
    L = 8.4
    _edge(det, z, L)
    det.line([(L, z(L) + 0.16), (0.0, 0.16), (-0.2, 0.0), (-0.2, -2.0)], stroke=MEMB, sw=3.0)
    det.line([(L, z(L) + 0.36), (0.6, z(0.6) + 0.36), (0.6, z(0.6) + 1.7)], stroke=METAL, sw=3.2)
    det.line([(L, z(L) + 1.86), (3.4, z(3.4) + 1.86)], stroke=METAL, sw=1.2)
    det.line([(4.4, z(4.4) + 0.42), (3.4, z(3.4) + 0.42), (3.4, z(3.4) + 1.9), (4.2, z(4.2) + 1.9)], stroke=DRIP, sw=2.4)
    det.line([(4.35, z(4.35) + 1.72), (4.55, z(4.55) + 2.02), (-0.55, z(-0.55) + 2.02), (-0.55, -2.8), (-0.9, -3.15)], stroke=METAL, sw=3.0)
    for x in (3.8, 4.2):
        _dot(det, (x, z(x) + 0.44), 0.12, SEAL)
    det.text((-0.6, 2.6), 'OUTSIDE', 8, weight='bold')
    _labels(det, [((1.4, z(1.4) + 2.02), 4.2, 'cap flashing, hooked on the closure,|cleat at its foot, 2" down the fascia'), ((3.4, z(3.4) + 1.2), 2.2, 'metal closure between the seams,|on two beads of butyl'),
                  ((0.6, z(0.6) + 1.2), 0.2, 'panel end turned up'), ((-0.2, -1.4), -1.2, 'underlayment turned 2" down OVER|the edge board, under the flashing'),
                  ((-0.14, -4.4), -3.4, 'metal fascia: A-103'), ((5.0, z(5.0) - 0.3), -4.8, 'deck: S-201')], L + 1.0)
    return det


def write_flashing(m: Model, doc, sheet_of):
    """A-303."""
    sh = new_sheet(doc, gs.fields('A-303', sheet_of, 'FLASHING', 'Windows, doors, pipes, roof edges', scale='As noted', file=FILE), notes=[
        ('COLORS', ['Blue: liquid flashing and the liquid barrier. Orange: sealant. Grey dots: backer rod. Heavy black: roof underlayment. '
                    'Purple: drip edge, closure. Pink: foam. Seals and coats are drawn thicker than they are.']),
        ('WHERE', [
            '1 to 3: every window but W1 (A-302). At HW1 to HW3 and RW1 the tie beam is the head; RW1: detail 1 all round.',
            '4: D1. D2-OE opens out: the same pan and dam, a sill made for outswing, no strip inside.',
            f'Head and jambs of both doors: 1 and 2. Step down at both: 7-3/4" at most (R311.3).',
            '5: every sleeve, hood, outside box and hose bibb. 6: S, BD, S2 edges. 7: N edge; W and E rakes alike, the panel\'s side turned up under the cap.']),
        ('THE IDEA', [
            'Water that gets past the outside joint runs down the frame into the pan and out behind the foam. The dam keeps it from the room. '
            'The inside seal stops the air.',
            'Never seal the pan\'s two weeps.'])])
    assert not sh['overflow'], sh['overflow']
    dr, pen, g = sh['draw'], sh['pen'], 8 * U
    cw, gap = 436, 38 * U
    cols = [[('1  WINDOW HEAD', det_head), ('3  WINDOW SILL', det_sill), ('5  PIPE THROUGH THE WALL', det_pipe), ('6  LOW ROOF EDGE', det_low)],
            [('2  WINDOW JAMB, PLAN', det_jamb), ('4  SILL OF DOOR D1', det_threshold), ('7  HIGH ROOF EDGE', det_high)]]
    y6 = 0.0
    for i, col in enumerate(cols):
        y, x = dr.y0 + g, dr.x0 + g + i * cw
        for title, fn in col:                              # the rects are wide: a label's box allows more than its text takes
            y = max(y, y6 if title[0] == '7' else 0.0)
            y6 = y if title[0] == '6' else y6
            r = gs.place_det(sh, fn(m), fitz.Rect(x, y, x + cw + 260, dr.y1 + 60), title, align='top', halign='left')
            y = r.y1 + gap
        assert y - 10 * U < dr.y1, (i, y, dr.y1)
    rest = notes_block(pen, fitz.Rect(dr.x0 + g + 2 * cw + 12 * U, dr.y0 + g, dr.x1 - g, dr.y1 - 3 * U), FLASH_SPEC, size=8.5)
    assert not rest, rest
    return sh


FLASH_SPEC = [
    ('ORDER AT AN OPENING', [
        '1. Block dry, joints struck flush in the opening, holes filled. 2. Wash and dam. 3. Liquid flashing: sill, jambs, head; 4" onto the face. '
        '4. Unit on shims, anchors. 5. Inside seal. 6. Water test. 7. Barrier on the wall, over the flashing. 8. EIFS, its edges wrapped. 9. Outside rod and sealant.']),
    ('TEST', [
        'The first window and D1, before the EIFS: 15 minutes of hose spray (AAMA 501.2), the owner present. No drop inside. Then the others are built the same way; '
        'photos of each pan.']),
    ('MATERIALS', [
        'Flashing, barrier, EIFS and sealant: one maker\'s system, or approved by that maker in writing (A-301). '
        'Sealant: silicone, ASTM C920, class 50 or better, never on the finish coat.',
        'Roof underlayment: one layer of self-adhering, high-temperature membrane (ASTM D1970) on the whole deck, Florida approved under metal. '
        'Drip edge, closures, cap: the roof\'s metal (A-103).']),
    ('EDGES', [
        'Panels are fixed at one end only and slide at the other: the roof maker says which. The EOR\'s pressures are highest at the edges: clips, cleats and nails by the '
        'panel\'s approval.'])]
