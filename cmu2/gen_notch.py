"""X-3 (reference): south elevation of the exterior notch with a potential
future screen wall and a 36" screen door under the cast-in-place notch beam
(gen_cmu2.notch_beam), plus a key plan.

The beam is flush with the office S block face and runs due plan east from the
office's SE block corner to the master bath block face (BD).  Its top is the
roof bearing plane (Model.tie_top), design.NOTCH_BEAM deep at its S face.  The
screen wall stands under its stuccoed soffit, between the two stucco faces; the door is set SCREEN_W_SIDE from the W stucco face (the W
fixed screen panel), the E panel takes the rest.  Heights from FF; the
notch's pavers fall S from its back wall (gen_cmu2.paver_areas).

Run from gen_cmu2.py via titleblock.write_set; plan inches, page points.
"""
import math

import fitz

import design as d
import gen_cmu2
import gen_sheets as gs
import gen_site
import titleblock as tb
from cmu2_model import fmt_fi, fmt_in
from titleblock import BLACK, U

SCREEN_DOOR_W = 36.0         # screen door leaf
SCREEN_DOOR_H = 80.0         # 6'-8" leaf, from the landing
SCREEN_POST = 2.0            # aluminum frame members (2x2 posts / rails, drawn)
KICK_H = 24.0                # kick rail top above the landing (side panels)
ELEV_SCALE, KEY_SCALE = 18, 36
SCREEN_W_SIDE = 24.0        # W fixed screen panel, stucco face to the door (owner)

C_STUC = (0.94, 0.91, 0.84)
C_BEYOND = (0.90, 0.90, 0.90)
C_BEAM = (0.86, 0.80, 0.66)
C_SCREEN = (0.88, 0.93, 0.97)
C_ROOFC = (0.55, 0.55, 0.58)
C_DIM = (0, 0, 0.6)
ENV = d.INSUL_T + d.STUCCO_T


def screen_facts(m):
    """Plan / height facts for the screen wall under the notch beam."""
    (bx0, by), (bx1, _) = tb.notch_beam(m)
    q = gen_cmu2.notch_beam(m)
    ring = gen_cmu2.offset_outline(m, -ENV)
    xs = sorted(x for x in gen_cmu2.cross_x(ring, by) if bx0 - 12 < x < bx1 + 12)
    sw, se = xs[0], xs[-1]                      # stucco faces at the beam line
    clear = se - sw
    xc = (sw + se) / 2
    door = (sw + SCREEN_W_SIDE, sw + SCREEN_W_SIDE + SCREEN_DOOR_W)
    top = m.tie_top((xc, q['y0']))              # roof bearing plane, beam's S face
    us = q['z'] - d.STUCCO_T                    # stuccoed soffit
    zl = gen_cmu2.paver_areas(m)[1]['z'](by)     # pavers under the beam's S face
    return dict(beam=((bx0, by), (bx1, by)), sw=sw, se=se, clear=clear, xc=xc,
                door=door, side=(door[0] - sw, se - door[1]), top=top, us=us,
                landing=zl, clear_h=us - zl,
                transom=us - (SCREEN_DOOR_H + zl),
                beam_len=bx1 - bx0, soffit=q['z'], depth=q['depth'],
                width=q['y1'] - q['y0'], pts=q['pts'])


def write_notch_screen(m, doc, sheet_of='Reference'):
    """Append X-3; returns the sheet dict."""
    fx = screen_facts(m)
    sw, se, (dx0, dx1) = fx['sw'], fx['se'], fx['door']
    top, us, zl = fx['top'], fx['us'], fx['landing']
    zh = zl + SCREEN_DOOR_H                       # door head
    eave_y = -ENV - d.ROOF_OVERHANG               # eave line, straight across the notch
    z_eave = m.tie_top((fx['xc'], eave_y))        # panel underside at the eave
    z_fas = z_eave + d.ROOF_PANEL
    sh = tb.new_sheet(doc, dict(
        gs.fields('X-3', sheet_of, 'NOTCH: FUTURE SCREEN WALL',
                  'S elevation under the concrete beam',
                  scale=f'1:{ELEV_SCALE}, 1:{KEY_SCALE} on ANSI C',
                  file='cmu2/gen_notch.py')), notes=[
        ('STATUS', ['Reference only: a POTENTIAL future screen wall closing the notch '
                    'under the concrete notch beam. Not in the permit scope; if '
                    'added, it is its own permit (FBC-B 2002.4 screen enclosure, wind '
                    'loads per ASCE 7 at the site Vult).']),
        ('BEAM', [f'Cast-in-place concrete, {fmt_in(fx["width"])} wide (8" nominal), '
                  f'{fmt_in(d.NOTCH_BEAM["depth"], 2)} deep at its S face, '
                  f'{fmt_in(fx["depth"][0], 2)} at its N face, level underside; flush '
                  'with the office S block face, from the office SE block corner to '
                  f'the BD block face, {fmt_fi(fx["beam_len"])}; shown on S-201. Poured '
                  'with the tie beams; bars and anchors: EOR.',
                  f'Underside: concrete {fmt_fi(fx["soffit"])} AFF, stucco '
                  f'{fmt_fi(us)} AFF, {fmt_fi(fx["clear_h"])} above the pavers there. No foam '
                  'on the soffit, so the screen frame anchors through stucco only.']),
        ('SCREEN WALL', [f'Aluminum frame ({SCREEN_POST:g}" members drawn): posts '
                         'against the stucco (sealed, scribed to the angled BD face), '
                         f'door jamb posts, a header at the {fmt_fi(SCREEN_DOOR_H)} door '
                         f'head, a kick rail {fmt_fi(KICK_H)} up with a solid kick panel '
                         'below, screen transom over the header. Fiberglass or '
                         'no-see-um mesh; removable spline panels ease storm prep.']),
        ('DOOR', [f'{SCREEN_DOOR_W:g}" x {fmt_fi(SCREEN_DOOR_H)} aluminum screen door, '
                  f'{fmt_fi(SCREEN_W_SIDE)} from the W stucco face (W fixed panel); swings out '
                  '(drawn hinged W), closer, latch; hand to suit.']),
        ('PAVERS', [f'Concrete pavers, {-d.PAVER_TOP:g}" below FF at the back wall and '
                    f'{fmt_in(-zl)} here, sloping 1/4" per foot S; the bottom rail '
                    'follows them.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 14 * U

    # ---- elevation, 1:12: plan x across, z up -------------------------------
    k = 72 / ELEV_SCALE
    xl, xr = sw - 24, se + 24                    # 2' of each wall beyond the notch
    z_top = z_fas + d.ROOF_SEAM
    ox = dr.x0 + g + 80 * U                      # room for the vertical dims
    oy = dr.y0 + g + 30 * U + (z_top + 4) * k    # page y of FF
    X = lambda x: ox + (x - xl) * k
    Z = lambda z: oy - z * k

    def rect(x0, z0, x1, z1, fill=None, col=BLACK, w=0.6, dash=None):
        page.draw_rect(fitz.Rect(X(x0), Z(z1), X(x1), Z(z0)), color=col, fill=fill,
                       width=w, dashes=dash)

    # beyond: the NT wall and the NE / BD faces, seen through the screen
    rect(sw, zl, se, us, fill=C_BEYOND, col=(0.6, 0.6, 0.6), w=0.4)
    page.draw_line((X(200 - ENV), Z(zl)), (X(200 - ENV), Z(us)), color=(0.55, 0.55, 0.55),
                   width=0.5)
    pen.text((X(sw + 6), Z(us - 14)), 'NT wall beyond', 8, color=(0.4, 0.4, 0.4))
    pen.text((X(200 - ENV + 4), Z(us - 14)), 'NE wall beyond', 8, color=(0.4, 0.4, 0.4))
    # walls either side (stucco faces), up to the panel underside
    for x0, x1, lbl in ((xl, sw, ('office', 'S wall', '(stucco)')),
                        (se, xr, ('master bath', 'BD wall', '(stucco)'))):
        rect(x0, zl - 8, x1, z_eave, fill=C_STUC, w=0.8)
        for i, t_ in enumerate(lbl):
            pen.text((X((x0 + x1) / 2), Z(44) + i * 10 * U), t_, 8, align='center')
    # pavers + FF
    rect(sw, zl - 8, se, zl, fill=(0.85, 0.85, 0.85), w=0.8)
    page.draw_line((X(xl - 6), Z(0)), (X(xr + 6), Z(0)), color=(0.3, 0.3, 0.3), width=0.6,
                   dashes='[6 3] 0')
    pen.text((X(xr + 8), Z(0) + 3 * U), 'FF 0\'-0"', 8)
    pen.text((X(xr + 8), Z(zl) + 9 * U), f'pavers -{fmt_in(-zl)}', 8)
    # beam: visible between the stucco faces, hidden ends (bearing) and top
    bx0, bx1 = fx['beam'][0][0], fx['beam'][1][0]
    rect(sw, us, se, min(top, z_eave), fill=C_BEAM, w=1.0)
    rect(bx0, fx['soffit'], bx1, top, col=BLACK, w=0.6, dash='[4 2] 0')
    pen.text((X(fx['xc']), Z(us + 2.5)), f'CONCRETE BEAM {d.NOTCH_BEAM["depth"]:g}" (EOR)', 8, 'tbb',
             align='center')
    # roof eave (fascia + seam), straight across the notch
    rect(xl - 12, z_eave, xr + 12, z_fas, fill=C_ROOFC, w=0.8)
    rect(xl - 12, z_fas, xr + 12, z_top, fill=(0.75, 0.75, 0.78), w=0.6)
    pen.text((X(xl - 10), Z(z_fas) - 3 * U), f'roof eave, {d.ROOF_OVERHANG:g}" past the '
             'stucco (straight across the notch)', 8)
    # screen frame
    p = SCREEN_POST
    for x0, x1 in ((sw, dx0), (dx1, se)):        # side panels
        rect(x0, zl, x1, KICK_H + zl, fill=(0.80, 0.80, 0.80), w=0.4)   # kick panel
        rect(x0, KICK_H + zl, x1, zh, fill=C_SCREEN, w=0.4)
    rect(sw, zh, se, us, fill=C_SCREEN, w=0.4)                         # transom
    for x0 in (sw, dx0 - p, dx1, se - p):                               # posts
        rect(x0, zl, x0 + p, us, fill=(0.6, 0.63, 0.68), w=0.6)
    for z0 in (zl, KICK_H + zl - p / 2, zh, us - p):                    # rails
        for x0, x1 in ((sw, dx0), (dx1, se)):
            rect(x0, z0, x1, z0 + p, fill=(0.6, 0.63, 0.68), w=0.5)
    rect(dx0, zh, dx1, zh + p, fill=(0.6, 0.63, 0.68), w=0.5)         # door header
    # door leaf: stiles, push bar, kick plate, latch; swing (apex = hinge, W)
    rect(dx0 + 0.25, zl + 0.5, dx1 - 0.25, zh - 0.25, fill=C_SCREEN, w=1.0)
    rect(dx0 + 0.25, zl + 0.5, dx1 - 0.25, zl + 10, fill=(0.80, 0.80, 0.80), w=0.5)
    rect(dx0 + 0.25, zl + 34, dx1 - 0.25, zl + 38, fill=(0.6, 0.63, 0.68), w=0.5)
    page.draw_circle((X(dx1 - 3), Z(zl + 38)), 1.6 * k / 2, color=BLACK, fill=BLACK)
    page.draw_polyline([(X(dx1 - 0.5), Z(zh - 1)), (X(dx0 + 0.5), Z((zl + zh) / 2)),
                        (X(dx1 - 0.5), Z(zl + 1))], color=(0.3, 0.3, 0.3), width=0.5,
                       dashes='[5 3] 0')
    pen.text((X((dx0 + dx1) / 2), Z(zh - 8)), f'{SCREEN_DOOR_W:g}" SCREEN DOOR', 8, 'tbb',
             align='center')

    # dimensions
    dim = lambda a, b, s, off=4.0: gen_site._dim(pen, a, b, s, color=C_DIM, size=9, off=off)
    yA, yB, yC = Z(zl - 8) + 18 * U, Z(zl - 8) + 40 * U, Z(zl - 8) + 62 * U
    for x in (sw, se):
        page.draw_line((X(x), Z(zl - 8) + 4 * U), (X(x), yC + 4 * U), color=C_DIM, width=0.4)
    for x in (dx0, dx1):
        page.draw_line((X(x), Z(zl)), (X(x), yA + 4 * U), color=C_DIM, width=0.4)
    dim((X(sw), yA), (X(dx0), yA), fmt_fi(fx['side'][0]))
    dim((X(dx0), yA), (X(dx1), yA), fmt_fi(SCREEN_DOOR_W))
    dim((X(dx1), yA), (X(se), yA), fmt_fi(fx['side'][1]))
    dim((X(sw), yB), (X(se), yB), f'{fmt_fi(fx["clear"])} clear, stucco face to stucco face '
        '(beam\'s open span)')
    for x in (bx0, bx1):
        page.draw_line((X(x), Z(us)), (X(x), yC + 4 * U), color=C_DIM, width=0.4,
                       dashes='[2 2] 0')
    dim((X(bx0), yC), (X(bx1), yC), f'{fmt_fi(fx["beam_len"])} beam, block face to block '
        'face (bearing ends in the walls)')
    xa, xb = X(xl) - 22 * U, X(xl) - 76 * U
    for z in (zl, zh, us, top):
        page.draw_line((xa - 4 * U, Z(z)), (X(xl), Z(z)), color=C_DIM, width=0.4)
    page.draw_line((xb - 4 * U, Z(zl)), (xa, Z(zl)), color=C_DIM, width=0.4)
    page.draw_line((xb - 4 * U, Z(us)), (xa, Z(us)), color=C_DIM, width=0.4)
    dim((xa, Z(zl)), (xa, Z(zh)), f'{fmt_fi(SCREEN_DOOR_H)} door')
    for z0, z1, lbl in ((zh, us, fmt_fi(fx['transom'])),          # short: text level
                        (us, top, f'{d.NOTCH_BEAM["depth"]:g}" beam')):
        dim((xa, Z(z0)), (xa, Z(z1)), '')
        pen.text((xa - 3 * U, (Z(z0) + Z(z1)) / 2 + 3 * U), lbl, 9, 'tbb', color=C_DIM,
                 align='right')
    dim((xb, Z(zl)), (xb, Z(us)), f'{fmt_fi(fx["clear_h"])} pavers to beam')
    for z, lbl in ((us, f'{fmt_fi(us)} AFF U/S beam'), (top, f'{fmt_fi(top)} AFF T.O. beam')):
        page.draw_line((X(se), Z(z)), (X(xr + 14), Z(z)), color=C_DIM, width=0.4,
                       dashes='[2 2] 0')
        pen.text((X(xr + 16), Z(z) + 3 * U), lbl, 8, color=C_DIM)   # past the eave
    ex0 = dr.x0 + g
    pen.text((ex0, yC + 34 * U), 'SOUTH ELEVATION AT THE NOTCH', 12, 'tbb')
    pen.text((ex0, yC + 48 * U), f'1:{ELEV_SCALE} on ANSI C; looking plan north; '
             'potential future screen wall', 9)
    tb.scale_bar(pen, ex0, yC + 72 * U, k, 10)
    y_tab = yC + 92 * U

    # ---- key plan, 1:36 ----------------------------------------------------
    k2 = 72 / KEY_SCALE
    win = fitz.Rect(sw - 30, -36, se + 40, 96)      # plan window (y up)
    kx0 = dr.x1 - g - win.width * k2
    ky0 = Z(zl - 8) + 30 * U
    assert kx0 > X(bx1) + 20 * U, 'key plan runs into the elevation dims'
    PX = lambda p: (kx0 + (p[0] - win.x0) * k2, ky0 + (win.y1 - p[1]) * k2)
    for off, col, w in ((-ENV, BLACK, 0.8), (0.0, (0.4, 0.4, 0.4), 0.5),
                        (m.t, BLACK, 0.8)):
        ring = gen_cmu2.offset_outline(m, off)
        for a, b in zip(ring, ring[1:] + ring[:1]):
            seg = gen_site._clip_seg(a, b, win)
            if seg:
                page.draw_line(PX(seg[0]), PX(seg[1]), color=col, width=w)
    (b0, b1) = fx['beam']
    q = [PX(p_) for p_ in fx['pts']]
    page.draw_polyline(q, color=BLACK, fill=C_BEAM, width=0.6, dashes='[3 2] 0',
                       closePath=True)
    by = b0[1]
    for x0, x1 in ((sw, dx0), (dx1, se)):
        page.draw_line(PX((x0, by)), PX((x1, by)), color=(0.1, 0.3, 0.6), width=1.6)
    hinge = PX((dx0, by))
    r = SCREEN_DOOR_W * k2
    page.draw_line(hinge, PX((dx0, by - SCREEN_DOOR_W)), color=BLACK, width=0.8)
    arc = [PX((dx0 + SCREEN_DOOR_W * math.sin(math.radians(a)),
               by - SCREEN_DOOR_W * math.cos(math.radians(a)))) for a in range(0, 91, 6)]
    page.draw_polyline(arc, color=BLACK, width=0.5, dashes='[3 2] 0')
    ey = eave_y
    page.draw_line(PX((win.x0, ey)), PX((win.x1, ey)), color=(0.4, 0.4, 0.4), width=0.6,
                   dashes='[6 3] 0')
    for p_, s_, al in (((sw - 15, 60), 'OFFICE', 'center'),
                       ((168, 50), 'NOTCH (exterior)', 'center'),
                       ((se + 22, 40), 'MASTER', 'center'),
                       ((se + 22, 30), 'BATH', 'center'),
                       ((win.x0 + 4, ey - 6), 'roof eave', 'left'),
                       ((fx['xc'], by + 6), 'beam + screen wall', 'center')):
        pen.text(PX(p_), s_, 8, 'tbb' if s_.isupper() else 'tb', align=al)
    # view arrow (looking north)
    ax, ay = PX((fx['xc'], win.y0 + 4))
    page.draw_line((ax, ay), (ax, ay - 16 * U), color=BLACK, width=1.0)
    page.draw_polyline([(ax - 4 * U, ay - 10 * U), (ax, ay - 16 * U), (ax + 4 * U, ay - 10 * U)],
                       color=BLACK, fill=BLACK, width=0.5, closePath=True)
    pen.text((ax + 6 * U, ay - 4 * U), 'elevation, looking N', 8)
    kb = PX((win.x0, win.y0))
    pen.text((kx0, kb[1] + 18 * U), 'KEY PLAN', 12, 'tbb')
    pen.text((kx0, kb[1] + 32 * U), f'1:{KEY_SCALE} on ANSI C; plan north up', 9)
    tb.scale_bar(pen, kx0, kb[1] + 56 * U, k2, 10)
    page.draw_rect(fitz.Rect(PX((win.x0, win.y1)), PX((win.x1, win.y0))), color=(0.6, 0.6, 0.6),
                   width=0.4)
    # summary table under the key plan
    rows = [('Clear width (stucco to stucco)', fmt_fi(fx['clear'])),
            ('Screen door', f'{SCREEN_DOOR_W:g}" x {fmt_fi(SCREEN_DOOR_H)}'),
            ('Door to W stucco / beam end', fmt_fi(fx['side'][0])),
            ('Door to E stucco / beam end', fmt_fi(fx['side'][1])),
            ('Pavers to beam underside', fmt_fi(fx['clear_h'])),
            ('Door head to beam underside', fmt_fi(fx['transom'])),
            ('Beam top / underside AFF', f'{fmt_fi(top)} / {fmt_fi(us)}'),
            ('Beam, block face to block face', fmt_fi(fx['beam_len']))]
    tw, th = tb.table_block(pen, ex0, y_tab, 'SCREEN WALL DATA', ['ITEM', 'VALUE'], rows)
    assert y_tab + th <= dr.y1 - g and ex0 + tw < kx0 - 10 * U, (y_tab + th, tw)
    gs.overflow_box(pen, sh, fitz.Rect(ex0 + tw + 20 * U, y_tab, kx0 - 20 * U, dr.y1 - g))
    return sh
