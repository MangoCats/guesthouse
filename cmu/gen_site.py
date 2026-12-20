"""C-101 site plan: the CMU ADU placed on the boundary survey
(site/site_survey.pdf, 1" = 30').

Placement (owner, Dec 20 2026), following the RA-26-01 site plan:
  * the S2 wall's stucco face runs parallel to the 216.73' (south) property
    line, SITE_S_FT from it;
  * the building is slid along that line until its nearest stucco point is
    SITE_W_FT from the 275.08' (west) property line.

Survey calibration (page points of the survey PDF, y down) is shared with
site/gen_site_plan.py.  On the survey, true north is toward the page left;
the 216.73' line is the SOUTH boundary and the 275.08' line the WEST.
"""
import math
import os

import fitz

import design as d
import gen_cmu
import gen_sheets as gs
import titleblock as tb
from titleblock import BLACK, U

HERE = os.path.dirname(os.path.abspath(__file__))
SURVEY = os.path.join(HERE, '..', 'site', 'site_survey.pdf')

# survey calibration (same constants as site/gen_site_plan.py)
LINE_TOP = (698.9, 55.2)        # 251.53' meets 216.73'
LINE_BOT = (817.9, 557.8)       # 216.73' meets 275.08'
BOT_LEFT = (160.0, 561.9)       # 275.08' meets 163.69'
TL_251 = (108.0, 174.5)         # 251.53' meets 163.69'
RESIDENCE_LR = (661.35, 380.80)  # existing residence, corner nearest the ADU
SURVEY_PT_FT = 2.4              # survey page points per foot (1" = 30')
K = SURVEY_PT_FT / 12           # survey points per plan inch

SITE_S_FT = 11.5                # S2 stucco face to the 216.73' line
SITE_W_FT = 25.5                # nearest stucco to the 275.08' line

BLUE = (0, 0, 0.6)              # proposed work
RED = (0.75, 0, 0)
GREEN = (0, 0.45, 0)
INDIGO = (0.25, 0.32, 0.71)      # data (E-103)


def _unit(a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = math.hypot(dx, dy)
    return dx / L, dy / L


def _dist_line(p, a, b):
    """Signed distance of p from line a->b (survey pt), + to the left of a->b
    as seen on the page (y down)."""
    ux, uy = _unit(a, b)
    return (p[0] - a[0]) * uy - (p[1] - a[1]) * ux


def _foot(p, a, b):
    ux, uy = _unit(a, b)
    t = (p[0] - a[0]) * ux + (p[1] - a[1]) * uy
    return a[0] + ux * t, a[1] + uy * t


class Placement:
    """Plan (inches, y north-up) -> survey page points."""

    def __init__(self, m):
        self.m = m
        self.env = d.INSUL_T + d.STUCCO_T
        g = m.geo['S2']
        u = g['u']                              # S2 direction (clockwise walk)
        n_in = (u[1], -u[0])                    # interior normal (y up)
        # page = T + K * R(th) * (x, -y); want n_in -> the parcel side of the
        # 216.73' line (page left of LINE_TOP -> LINE_BOT, which runs down)
        lx, ly = _unit(LINE_TOP, LINE_BOT)
        want = (ly, -lx)                        # page-left normal of the line
        want = (-want[0], -want[1]) if want[0] > 0 else want
        a_have = math.atan2(-n_in[1], n_in[0])  # after the y flip
        self.th = math.atan2(want[1], want[0]) - a_have
        self.c, self.s = math.cos(self.th), math.sin(self.th)
        self.T = (0.0, 0.0)
        self.T = self._solve(self.ring())

    def raw(self, p, T=None):
        T = T or self.T
        x, y = p[0], -p[1]
        return (T[0] + K * (self.c * x - self.s * y),
                T[1] + K * (self.s * x + self.c * y))

    def __call__(self, p):
        return self.raw(p)

    def inv(self, q):
        """Survey page point -> plan inches (inverse of raw)."""
        x_, y_ = (q[0] - self.T[0]) / K, (q[1] - self.T[1]) / K
        x = self.c * x_ + self.s * y_
        my = -self.s * x_ + self.c * y_
        return x, -my

    def ring(self, n=None):
        return gen_cmu.offset_outline(self.m, -self.env if n is None else n)

    def _solve(self, ring):
        """T so the S2 stucco line sits SITE_S_FT inside the 216.73' line and
        the nearest stucco point is SITE_W_FT inside the 275.08' line."""
        g = self.m.geo['S2']
        p_s2 = self.raw(self.m.pt('S2', g['L'] / 2, -self.env), (0, 0))
        pts = [self.raw(p, (0, 0)) for p in ring]

        def inside(p, a, b, ref):
            s = _dist_line(p, a, b)
            return s if _dist_line(ref, a, b) > 0 else -s
        ctr = ((TL_251[0] + LINE_BOT[0]) / 2, (TL_251[1] + LINE_BOT[1]) / 2)
        # unknown T = (tx, ty): inside distances are affine in T
        def f(T):
            q = (p_s2[0] + T[0], p_s2[1] + T[1])
            e1 = inside(q, LINE_TOP, LINE_BOT, ctr) - SITE_S_FT * SURVEY_PT_FT
            e2 = min(inside((p[0] + T[0], p[1] + T[1]), BOT_LEFT, LINE_BOT, ctr)
                     for p in pts) - SITE_W_FT * SURVEY_PT_FT
            return e1, e2
        T = [ctr[0] - p_s2[0], ctr[1] - p_s2[1]]
        for _ in range(30):                      # Newton, numeric Jacobian
            e = f(T)
            if abs(e[0]) + abs(e[1]) < 1e-9:
                break
            h = 1e-3
            j = [[(f((T[0] + h, T[1]))[i] - e[i]) / h,
                  (f((T[0], T[1] + h))[i] - e[i]) / h] for i in (0, 1)]
            det = j[0][0] * j[1][1] - j[0][1] * j[1][0]
            T[0] -= (e[0] * j[1][1] - e[1] * j[0][1]) / det
            T[1] -= (j[0][0] * e[1] - j[1][0] * e[0]) / det
        return tuple(T)


def placement_facts(m):
    """Dict of the placement distances (feet), for the sheet and tests."""
    P = Placement(m)
    ring = [P(p) for p in P.ring()]
    g = m.geo['S2']
    s2 = [P(m.pt('S2', s, -P.env)) for s in (0.0, g['L'])]
    near_w = min(ring, key=lambda p: abs(_dist_line(p, BOT_LEFT, LINE_BOT)))
    near_r = min(ring, key=lambda p: math.dist(p, RESIDENCE_LR))
    ft = lambda v: v / SURVEY_PT_FT
    return dict(
        s2_to_south=[ft(abs(_dist_line(p, LINE_TOP, LINE_BOT))) for p in s2],
        to_west=ft(abs(_dist_line(near_w, BOT_LEFT, LINE_BOT))),
        to_residence=ft(math.dist(near_r, RESIDENCE_LR)),
        near_w=near_w, near_r=near_r, P=P, ring=ring)


# ---------------------------------------------------------------- drawing
class View:
    """A survey window (clip, survey pt) shown at f x in rect on the sheet."""

    def __init__(self, page, clip, f, origin):
        self.page, self.clip, self.f, self.o = page, clip, f, origin
        self.rect = fitz.Rect(origin[0], origin[1], origin[0] + clip.width * f,
                              origin[1] + clip.height * f)

    def __call__(self, p):
        return (self.o[0] + (p[0] - self.clip.x0) * self.f,
                self.o[1] + (p[1] - self.clip.y0) * self.f)

    def base(self, src, fade=0.0, dpi=300):
        # as an image: the survey's own small lettering is not sheet text
        # (the set's 8 pt minimum applies to our text, not to the base)
        zoom = self.f * dpi / 72
        pix = src[0].get_pixmap(matrix=fitz.Matrix(zoom, zoom), clip=self.clip,
                                colorspace=fitz.csGRAY)
        self.page.insert_image(self.rect, pixmap=pix)
        if fade:
            self.page.draw_rect(self.rect, color=None, fill=(1, 1, 1),
                                fill_opacity=fade)

    def poly(self, pts, color=BLUE, w=1.2, close=True, dashes=None, fill=None,
             fill_opacity=1.0):
        self.page.draw_polyline([self(p) for p in pts], color=color, width=w,
                                closePath=close, dashes=dashes, fill=fill,
                                fill_opacity=fill_opacity)


def _text_along(pen, p, a, b, s, size, color, font='tb', off=4.0, bg=False):
    """s centred at page point p, rotated to read along a->b (page), offset
    `off` (11x17 pt) to the upper side."""
    ang = math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))
    if ang > 90:
        ang -= 180
    elif ang <= -90:
        ang += 180
    r = math.radians(ang)
    nx, ny = math.sin(r), -math.cos(r)           # page 'up' of the text
    w = pen.width(s, font, size * pen.u)
    q = (p[0] + nx * off * pen.u - math.cos(r) * w / 2,
         p[1] + ny * off * pen.u - math.sin(r) * w / 2)
    if bg:                                       # white box behind the text
        hgt, pad = size * pen.u, 1.5 * pen.u
        ex, ey = math.cos(r), math.sin(r)
        c0 = (q[0] - ex * pad - nx * pad, q[1] - ey * pad - ny * pad)
        box = [c0, (c0[0] + ex * (w + 2 * pad), c0[1] + ey * (w + 2 * pad))]
        box += [(box[1][0] + nx * (hgt + 2 * pad), box[1][1] + ny * (hgt + 2 * pad)),
                (c0[0] + nx * (hgt + 2 * pad), c0[1] + ny * (hgt + 2 * pad))]
        pen.page.draw_polyline(box, color=None, fill=(1, 1, 1), closePath=True)
    pen.page.insert_text(q, s, fontname=pen.f[font][0], fontsize=size * pen.u,
                         color=color, morph=(fitz.Point(q), fitz.Matrix(1, 0, 0, 1, 0, 0)
                                             .prerotate(-ang)))


def _dim(pen, a, b, s, color=BLUE, size=9, off=4.0, w=0.7, bg=False):
    """Dimension line a-b (page points) with arrowheads and its text."""
    page = pen.page
    page.draw_line(a, b, color=color, width=w)
    ux, uy = _unit(a, b)
    h = 5 * pen.u
    for p, sgn in ((a, 1), (b, -1)):
        tip = p
        l = (p[0] + sgn * (ux * h - uy * h * 0.35), p[1] + sgn * (uy * h + ux * h * 0.35))
        r = (p[0] + sgn * (ux * h + uy * h * 0.35), p[1] + sgn * (uy * h - ux * h * 0.35))
        page.draw_polyline([l, tip, r], color=color, fill=color, width=0.4,
                           closePath=True)
    mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
    _text_along(pen, mid, a, b, s, size, color, 'tbb', off, bg)


def _ft(v):
    return f"{v:.1f}'"


# ---------------------------------------------------------------- septic
# OSTDS in the SW corner of the parcel.  Plan feet: x east, y north, the
# office block SW corner at (0, 0).  Conventional 900 gal septic tank and
# three nested L-shaped trenches, each leg parallel to a property line: the
# S leg 5' + 5k off the 216.73' S line, the W leg 5' + 5k off the 275.08' W
# line (k = 0, 1, 2), 3'-0" wide, 2'-0" between them (62-6.014).  Leg ends
# are measured from the 5'/5' setback corner: along the S line (AS) and
# along the W line (AW).  The first S leg is 20'; the 2nd and 3rd stop 2'
# short of it (18') to keep clear of the roots of existing trees.  W legs
# stop at the building's SW corner line (y <= -2") or 1'-9" short of the
# tank.  5' or more from both property lines and the footing (62-6.005).
# See NOTES.md "Septic system (OSTDS)".
SEPTIC_FLOW_GPD = 200          # 62-6.008 Table I: 2 BR / 751-1,200 SF
SEPTIC_SETBACK = 5.0           # property lines, foundations (62-6.005)
# 900 gal, two compartments, 54" x 84" top exterior, 61.5" liquid (DEP HS20
# list 10/9/2026, tank 13-094-52D-C4), or equal
SEPTIC_TANK = dict(id='13-094-52D-C4', gal=900, w=54 / 12, L=84 / 12, liq=61.5)
SEPTIC_TANK_AW = (20.9, 20.9 + 84 / 12)    # along the W line
SEPTIC_TANK_B = (14.75, 14.75 + 54 / 12)   # off the W line
SEPTIC_DBOX_AW = (19.4, 20.65)
SEPTIC_DBOX_B = (16.4, 17.65)
TRENCH_W = 3.0
TRENCH_GAP = 2.0
SEPTIC_LS = (                  # (outer-edge offset, S-leg end AS, W-leg end AW)
    (5.0, 20.0, 31.25),
    (10.0, 18.0, 29.75),
    (15.0, 18.0, 19.0),
)
# drainfield loading (62-6.008 Table III, gpd/SF) and treatment reductions
SEPTIC_LOADING = (('slightly ltd (sand)', 0.80),
                  ('moderately ltd', 0.65))
SEPTIC_REDUCTIONS = (('conv.', 0.0), ('ATU 25%', 0.25),
                     ('PBTS 30%', 0.30), ('PBTS 40%', 0.40))


SEPTIC_NOTES = [
    ('SEPTIC (OSTDS) NOTES', [
        '1. Design flow 200 gpd (62-6.008 Table I). Precast tank, 900 gal, two '
        'compartments, 54" x 84" (DEP tank 13-094-52D-C4) or equal; 40" min '
        'liquid depth (62-6.013).',
        '2. Conventional system: three nested L trenches, AREA SF, meet the 250 SF '
        'for slightly limited (sand) soil. Moderately limited soil (308 SF) needs '
        'an ATU or PBTS instead. 2nd and 3rd S legs stop 2\' short for tree roots.',
        '3. 5\' min to property lines and footing (62-6.005, 2026); nothing built '
        'over it. Survey well about 187\' away; check neighbours\' wells (75\').',
        '4. Soil and seasonal high water evaluation first (trench bottom 24" above '
        'it). Confirm no JEA sewer. Design and permit by others (DOH-Duval).']),
]


def septic_frame(P):
    """Plan-feet frame of the two property lines at the parcel SW corner:
    unit vectors along (u) and into the parcel from (n) the 216.73' S line
    and the 275.08' W line, and o5, the point 5' inside both."""
    o = [c / 12 for c in P.inv(LINE_BOT)]
    def un(q):
        b = [c / 12 for c in P.inv(q)]
        L = math.hypot(b[0] - o[0], b[1] - o[1])
        return ((b[0] - o[0]) / L, (b[1] - o[1]) / L)
    uS, uW = un(LINE_TOP), un(BOT_LEFT)
    nS = (-uS[1], uS[0])
    nS = nS if nS[0] * uW[0] + nS[1] * uW[1] > 0 else (-nS[0], -nS[1])
    nW = (uW[1], -uW[0])
    nW = nW if nW[0] * uS[0] + nW[1] * uS[1] > 0 else (-nW[0], -nW[1])
    fr = dict(o=tuple(o), uS=uS, nS=nS, uW=uW, nW=nW)
    fr['o5'] = _off_pt(fr, 5.0, 5.0)
    return fr


def _off_pt(fr, a, b):
    """The point a ft inside the S line and b ft inside the W line."""
    (nsx, nsy), (nwx, nwy) = fr['nS'], fr['nW']
    det = nsx * nwy - nsy * nwx
    x = (a * nwy - nsy * b) / det
    y = (nsx * b - a * nwx) / det
    return (fr['o'][0] + x, fr['o'][1] + y)


def _qS(fr, AS, a):
    """AS along the S line from o5, a ft inside the S line."""
    o, u, n = fr['o5'], fr['uS'], fr['nS']
    return (o[0] + u[0] * AS + n[0] * (a - 5), o[1] + u[1] * AS + n[1] * (a - 5))


def _qW(fr, AW, b):
    """AW along the W line from o5, b ft inside the W line."""
    o, u, n = fr['o5'], fr['uW'], fr['nW']
    return (o[0] + u[0] * AW + n[0] * (b - 5), o[1] + u[1] * AW + n[1] * (b - 5))


def _l_poly(fr, lo, AS, AW):
    hi = lo + TRENCH_W
    return [_off_pt(fr, lo, lo), _qS(fr, AS, lo), _qS(fr, AS, hi), _off_pt(fr, hi, hi),
            _qW(fr, AW, hi), _qW(fr, AW, lo)]


def _wrect(fr, aw, b):
    return [_qW(fr, aw[0], b[0]), _qW(fr, aw[1], b[0]), _qW(fr, aw[1], b[1]),
            _qW(fr, aw[0], b[1])]


def _poly_area(pts):
    a = 0.0
    for i in range(len(pts)):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % len(pts)]
        a += x0 * y1 - x1 * y0
    return abs(a) / 2


def septic_parts(P):
    """Tank, D-box and L-trench outlines, plan feet."""
    fr = septic_frame(P)
    trs = [_l_poly(fr, lo, AS, AW) for lo, AS, AW in SEPTIC_LS]
    return dict(tank=_wrect(fr, SEPTIC_TANK_AW, SEPTIC_TANK_B),
                dbox=_wrect(fr, SEPTIC_DBOX_AW, SEPTIC_DBOX_B), trenches=trs, frame=fr)


def septic_required(loading, reduction):
    """Required absorption area (SF) for the design flow."""
    return SEPTIC_FLOW_GPD / loading * (1 - reduction)


def _seg_dist(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    if dx * dx + dy * dy < 1e-12:
        return math.hypot(p[0] - a[0], p[1] - a[1])
    t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy)))
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


def _poly_dist(pa, pb):
    """Least distance between two polygon outlines (vertices to edges both
    ways; exact for non-crossing polygons)."""
    out = float('inf')
    for A, B in ((pa, pb), (pb, pa)):
        for p in A:
            for i in range(len(B)):
                out = min(out, _seg_dist(p, B[i], B[(i + 1) % len(B)]))
    return out


def septic_facts(m, P=None):
    """Setback check (feet) for the septic parts."""
    P = P or Placement(m)
    parts = septic_parts(P)
    polys = [parts['tank'], parts['dbox']] + parts['trenches']
    pts = [q for poly in polys for q in poly]
    foot = [(x / 12, y / 12) for x, y in
            gen_cmu.offset_outline(m, -(d.FOOTING_W - m.t) / 2)]
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    to_line = lambda a, b: min(abs(_dist_line(pg(q), a, b)) for q in pts) / SURVEY_PT_FT
    return dict(
        to_south=to_line(LINE_TOP, LINE_BOT),
        to_west=to_line(BOT_LEFT, LINE_BOT),
        to_footing=min(_poly_dist(poly, foot) for poly in polys),
        tank_to_trench=min(_poly_dist(parts['tank'], t) for t in parts['trenches']),
        trench_gap=min(_poly_dist(parts['trenches'][i], parts['trenches'][j])
                       for i in range(len(parts['trenches']))
                       for j in range(i + 1, len(parts['trenches']))),
        max_x=max(q[0] for q in pts), max_y=max(q[1] for q in pts),
        area=sum(_poly_area(t) for t in parts['trenches']), parts=parts)


def _septic_draw(pen, v, P, fx, label=True):
    """Tank, D-box, trenches and building sewer in view v."""
    sp = fx['parts']
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    for t in sp['trenches']:
        v.poly([pg(q) for q in t], color=BLUE, w=0.8 if label else 0.5,
               fill=(0.85, 0.92, 1.0))
    v.poly([pg(q) for q in sp['tank']], color=BLUE, w=1.0 if label else 0.6,
           fill=(0.8, 0.8, 0.8))
    if not label:
        return
    v.poly([pg(q) for q in sp['dbox']], color=BLUE, w=0.8, fill=(1, 1, 1))
    fr = sp['frame']
    a0, a1 = SEPTIC_TANK_AW
    b0, b1 = SEPTIC_TANK_B
    bc = (b0 + b1) / 2
    # baffle: first compartment 2/3 (north, inlet end)
    ab = a1 - (a1 - a0) * 2 / 3
    pen.page.draw_line(v(pg(_qW(fr, ab, b0))), v(pg(_qW(fr, ab, b1))), color=BLUE, width=0.6)
    # building sewer: cleanout 2'-6" outside the S wall near the SW corner,
    # then to the inlet at the tank's north end; outlet (south end) to the D-box
    so = [(2.0, -0.167), (2.0, -2.5), _qW(fr, a1, bc)]
    pen.page.draw_polyline([v(pg(q)) for q in so], color=BLUE, width=1.0,
                           dashes='[6 2] 0')
    pen.page.draw_circle(v(pg(so[1])), 2.5 * U, color=BLUE, fill=(1, 1, 1), width=0.7)
    d0, d1 = SEPTIC_DBOX_AW
    e0, e1 = SEPTIC_DBOX_B
    pen.page.draw_line(v(pg(_qW(fr, a0, bc))), v(pg(_qW(fr, d1, (e0 + e1) / 2))),
                       color=BLUE, width=1.0)
    # label, west of the tank with a leader
    tip = v(pg(_qW(fr, a1, bc)))
    s_ = f'{SEPTIC_TANK["gal"]} GAL TANK'
    q = (tip[0] - 74 * U, tip[1] + 10 * U)
    pen.text(q, s_, 8, 'tbb', color=BLUE)
    pen.page.draw_line((q[0] + pen.width(s_, 'tbb', 8 * U) + 2 * U, q[1] - 3 * U), tip,
                       color=BLUE, width=0.5)


def write_site_plan(m, doc, sheet_of):
    """Append C-101 to doc; returns the sheet dict."""
    from cmu_model import fmt_fi
    fx = placement_facts(m)
    P = fx['P']
    areas = gen_cmu.areas(m)
    sh = tb.new_sheet(doc, gs.fields(
        'C-101', sheet_of, 'SITE PLAN',
        'Parcel, setbacks, building placement',
        scale='1"=40\', 1"=10\'', file='cmu/gen_site.py'), notes=[
        ('BASE', ['Boundary survey of the parcel (site/site_survey.pdf), '
                  'originally at 1"=30\', shown here at 1"=40\'. Property-line bearings, '
                  'easements and existing improvements are as surveyed; a current '
                  'boundary survey showing the proposed ADU is to be provided as the '
                  'permit requires.']),
        ('PLACEMENT', [f'S2 (the flat bedroom / closet / master bath wall) stucco '
                       f'face parallel to the 216.73\' south line, {_ft(SITE_S_FT)} '
                       f'from it. Nearest stucco to the 275.08\' west line '
                       f'{_ft(SITE_W_FT)}. As approved in RA-26-01 (11.5\' / 25.5\').',
                       'Dimensions on this sheet are to the stucco face (2" outside '
                       'the block).',
                       'STAKING: a Florida-licensed surveyor stakes the exterior '
                       'block-face corners from the S-101 building layout table after '
                       'permit; check by taping the diagonals. A form-board survey '
                       'confirms the setbacks before the footing pour.']),
        ('GRADES', ['Finished floor 6" minimum above finished grade at the walls. '
                    'Landings outside D1 and D2-OE about 4" below finished floor, '
                    'sloping away 1/4" per foot. Grade slopes away from the '
                    'building 6" in the first 10\' (FBC-R R401.3) or to swales.']),
        ('FIRE ACCESS', ['Fire department access to the ADU is the same as to the '
                         'primary residence: the existing limerock drive from '
                         'Hood Landing Road.']),
    ])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    src = fitz.open(SURVEY)
    g = 8 * U

    # ---- view 1: whole parcel, 1" = 40' (survey shown at 3/4) -----------
    clip1 = fitz.Rect(70, 22, 870, 592)
    f1 = 0.75                                    # 30' -> 40'
    v1 = View(page, clip1, f1, (dr.x0 + g, dr.y0 + g + 16 * U))
    v1.base(src)
    v1.poly(fx['ring'], color=BLUE, w=1.4, fill=(0.75, 0.8, 1.0), fill_opacity=0.6)
    _septic_draw(pen, v1, P, septic_facts(m, P), label=False)
    pen.text((v1.rect.x0, v1.rect.y0 - 5 * U), 'SITE PLAN, WHOLE PARCEL', 11, 'tbb')
    pen.text((v1.rect.x0 + pen.width('SITE PLAN, WHOLE PARCEL', 'tbb', 11 * U) + 8 * U,
              v1.rect.y0 - 5 * U), '1" = 40\' on ANSI C', 9)
    # the enlarged window (view 2)
    xs, ys = [p[0] for p in fx['ring']], [p[1] for p in fx['ring']]
    clip2 = fitz.Rect(min(xs) - 22, min(ys) - 34, max(xs) + 66,
                      fx['near_w'][1] + SITE_W_FT * SURVEY_PT_FT + 10)
    a, b = v1(clip2.tl), v1(clip2.br)
    page.draw_rect(fitz.Rect(a, b), color=RED, width=0.8, dashes='[4 3] 0')
    pen.text((b[0] + 5 * U, (a[1] + b[1]) / 2), 'PROPOSED', 8, 'tbb', color=BLUE)
    pen.text((b[0] + 5 * U, (a[1] + b[1]) / 2 + 10 * U), 'ADU', 8, 'tbb', color=BLUE)
    pen.text((b[0] + 5 * U, (a[1] + b[1]) / 2 + 20 * U), '(enlarged', 8, 'tb', color=RED)
    pen.text((b[0] + 5 * U, (a[1] + b[1]) / 2 + 30 * U), 'below)', 8, 'tb', color=RED)
    _survey_north(page, pen, (v1.rect.x0 + 60 * U, v1.rect.y1 - 40 * U))
    tb.scale_bar(pen, v1.rect.x0 + 140 * U, v1.rect.y1 + 14 * U, SURVEY_PT_FT * f1 / 12, 100)

    # ---- view 2: the ADU, 1" = 10' ---------------------------------------
    f2 = 3.0                                     # 30' -> 10'
    top2 = v1.rect.y1 + 34 * U
    avail = fitz.Rect(dr.x0 + g, top2, dr.x1 - g, dr.y1 - g)
    w2, h2 = clip2.width * f2, clip2.height * f2
    assert w2 <= avail.width and h2 <= avail.height, (w2, avail.width, h2, avail.height)
    v2 = View(page, clip2, f2, (avail.x0, avail.y0 + (avail.height - h2) / 2))
    v2.base(src, fade=0.75)
    page.draw_rect(v2.rect, color=BLACK, width=0.5)
    pen.text((v2.rect.x0, v2.rect.y0 - 4 * U), 'ADU PLACEMENT', 11, 'tbb')
    pen.text((v2.rect.x0 + pen.width('ADU PLACEMENT', 'tbb', 11 * U) + 8 * U,
              v2.rect.y0 - 4 * U), '1" = 10\' on ANSI C', 9)
    # property lines (redrawn bold over the faded base)
    for a_, b_ in ((LINE_TOP, LINE_BOT), (BOT_LEFT, LINE_BOT)):
        seg = _clip_seg(a_, b_, clip2)
        if seg:
            page.draw_line(v2(seg[0]), v2(seg[1]), color=BLACK, width=1.4)
    page.draw_rect(v2.rect, color=BLACK, width=0.5)
    # building: block face filled, stucco ring outline
    v2.poly([P(p) for p in P.ring(0.0)], color=(0.3, 0.3, 0.3), w=0.5,
            fill=(0.85, 0.85, 0.85))
    v2.poly([P(p) for p in P.ring(m.t)], color=(0.3, 0.3, 0.3), w=0.5,
            fill=(1, 1, 1))
    v2.poly(fx['ring'], color=BLUE, w=1.4)
    cc = v2(_centroid(fx['ring']))
    for i, s in enumerate(('PROPOSED ADU', 'CMU, 1 STORY',
                           f'{areas[0][1]:.0f} SF to stucco', '(950 SF max)')):
        pen.text((cc[0] - 14 * U, cc[1] - 14 * U + i * 12 * U), s, 9 if i else 10,
                 'tbb' if i == 0 else 'tb', color=BLUE, align='center')
    # septic (OSTDS), SW corner: under the setback dimensions
    sf = septic_facts(m, P)
    _septic_draw(pen, v2, P, sf)
    # setback dimensions
    s2a, s2b = (P(m.pt('S2', s, -P.env)) for s in (0.0, m.geo['S2']['L']))
    for p in (s2a, P(m.pt('S2', 0.45 * m.geo['S2']['L'], -P.env))):
        q = _foot(p, LINE_TOP, LINE_BOT)
        _dim(pen, v2(p), v2(q), _ft(SITE_S_FT), off=4)
    nw = fx['near_w']
    _dim(pen, v2(nw), v2(_foot(nw, BOT_LEFT, LINE_BOT)), _ft(fx['to_west']), off=-4,
         bg=True)
    # residence: arrow toward the corner (off the enlarged window if needed)
    nr = fx['near_r']
    rr = RESIDENCE_LR
    if clip2.contains(fitz.Point(rr)):
        _dim(pen, v2(nr), v2(rr), _ft(fx['to_residence']))
    else:
        ux, uy = _unit(nr, rr)
        e = (nr[0] + ux * 40, nr[1] + uy * 40)
        _dim(pen, v2(nr), v2(e), f"{_ft(fx['to_residence'])} to residence corner")
    # overall building extents in the S2 frame (stucco)
    _overall_dims(pen, v2, m, P, fx['ring'])
    # utilities, ODUs
    _utilities(pen, v2, m, P)
    _septic_dims(pen, v2, m, P, sf)
    # N arrow (true north, survey) for view 2, clear of the septic corner
    _survey_north(page, pen, (v2.rect.x1 - 34 * U, (v2.rect.y0 + v2.rect.y1) / 2 + 40 * U))
    tb.scale_bar(pen, v2.rect.x0 + 10 * U, v2.rect.y1 - 10 * U, SURVEY_PT_FT * f2 / 12, 20)

    # ---- data table beside view 2 --------------------------------------
    tx = v2.rect.x1 + 24 * U
    if dr.x1 - g - tx > 200 * U:
        rows = [('Parcel', 'Parcel "A", 1.22 ac (survey)'),
                ('Address', '11910 Hood Landing Rd, Jacksonville FL 32258'),
                ('Zoning relief', 'RA-26-01 (approved): ADU 950 SF max'),
                ('ADU footprint', f'{areas[0][1]:.1f} SF to stucco'),
                ('', f'{areas[1][1]:.1f} SF to block'),
                ('S2 to S line', ' / '.join(_ft(v) for v in fx['s2_to_south'])),
                ('To W line', _ft(fx['to_west'])),
                ('To residence', _ft(fx['to_residence'])),
                ('Floor', 'FF 6" min above finished grade'),
                ('Wind', 'Vult and exposure per EOR (see G-001)'),
                ('Sewage', f'OSTDS (septic), {SEPTIC_FLOW_GPD} gpd design flow'),
                ('Septic tank', f'{SEPTIC_TANK["gal"]} gal, 2 compartments, 4\'-6" x 7\'-0" precast'),
                ('Drainfield', f'{len(SEPTIC_LS)} nested L trenches, {sf["area"]:.0f} SF bottom')]
        tw = dr.x1 - g - tx
        _w, th = tb.table_block(pen, tx, avail.y0 + 20 * U, 'SITE DATA', ['ITEM', 'VALUE'],
                                rows, width=tw)
        # drainfield area required vs drawn
        req = []
        for soil, ld in SEPTIC_LOADING:
            row = [soil]
            for name, rd in SEPTIC_REDUCTIONS:
                if rd == 0.25 and ld < 0.8:
                    row.append('n/a')            # ATU credit: slightly limited only
                    continue
                a_ = septic_required(ld, rd)
                row.append(f'{a_:.0f} ' + ('fits' if a_ <= sf['area'] + 1e-6 else 'no'))
            req.append(row)
        ty = avail.y0 + 20 * U + th + 20 * U
        _w, th2 = tb.table_block(
            pen, tx, ty, f'DRAINFIELD AREA REQUIRED, SF (drawn: {sf["area"]:.0f} SF)',
            ['SOIL (TABLE III)'] + [n for n, _r in SEPTIC_REDUCTIONS], req, width=tw)
        left = tb.notes_block(pen, fitz.Rect(tx, ty + th2 + 14 * U, dr.x1 - g, dr.y1 - g),
                              [(h, [x.replace('AREA', f'{sf["area"]:.0f}') for x in ps])
                               for h, ps in SEPTIC_NOTES], cols=2)
        assert not left, (left, ty + th2, dr.y1)
    # ---- legend beside view 1 -------------------------------------------
    lx, ly = v1.rect.x1 + 30 * U, v1.rect.y0 + 20 * U
    pen.text((lx, ly), 'LEGEND', 9, 'tbb')
    for i, (col, w, dash, lab) in enumerate((
            (BLACK, 1.4, None, 'property line (survey)'),
            (BLUE, 1.4, None, 'proposed ADU, stucco face'),
            ((0.3, 0.3, 0.3), 0.5, None, 'CMU wall (block face to inside face)'),
            (GREEN, 1.2, '[4 2] 0', 'W: water service entry (underground, from the residence)'),
            (INDIGO, 1.2, '[4 2] 0', 'D: data conduit to the residence, 12" E of W (E-103)'),
            (RED, 1.2, '[4 2] 0', 'E: electric service entry (underground trench)'),
            (BLUE, 0.6, None, 'ODU-1..3 mini-split outdoor units on pads (M-102)'),
            (BLUE, 1.0, None, 'septic tank (grey), L-shaped drainfield trenches (blue)'),
            (BLUE, 1.0, '[6 2] 0', 'building sewer, cleanout (o) outside the S wall'),
            (RED, 0.8, '[4 3] 0', 'limit of the enlarged view'))):
        y = ly + (i + 1) * 14 * U
        page.draw_line((lx, y - 3 * U), (lx + 30 * U, y - 3 * U), color=col,
                       width=w, dashes=dash)
        pen.text((lx + 38 * U, y), lab, 8)
    src.close()
    return sh


def _centroid(pts):
    a = cx = cy = 0.0
    n = len(pts)
    for i in range(n):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % n]
        cr = x0 * y1 - x1 * y0
        a += cr
        cx += (x0 + x1) * cr
        cy += (y0 + y1) * cr
    return cx / (3 * a), cy / (3 * a)


def _survey_north(page, pen, p):
    """True-north arrow: on the survey, north points page-left (and a little
    down): the direction from the 216.73' line toward the 163.69' line, i.e.
    along the 275.08' line from LINE_BOT to BOT_LEFT."""
    ux, uy = _unit(LINE_BOT, BOT_LEFT)
    L = 34 * U
    tip = (p[0] + ux * L / 2, p[1] + uy * L / 2)
    tail = (p[0] - ux * L / 2, p[1] - uy * L / 2)
    nx, ny = -uy, ux
    h = 7 * U
    page.draw_line(tail, tip, color=BLACK, width=1.0)
    page.draw_polyline([(tip[0] - ux * 12 * U + nx * h, tip[1] - uy * 12 * U + ny * h), tip,
                        (tip[0] - ux * 12 * U - nx * h, tip[1] - uy * 12 * U - ny * h)],
                       color=BLACK, fill=BLACK, width=0.5, closePath=True)
    pen.text((tip[0] + ux * 6 * U - 4 * U, tip[1] + uy * 6 * U + 4 * U), 'N', 10, 'tbb',
             align='right')


def _overall_dims(pen, v, m, P, ring):
    """Overall stucco extents along S2 and across it, outside the building on
    the residence (north-west) side."""
    g = m.geo['S2']
    a, b = P(g['p0']), P(g['p1'])
    ux, uy = _unit(a, b)
    nx, ny = -uy, ux
    o = a
    us = [(p[0] - o[0]) * ux + (p[1] - o[1]) * uy for p in ring]
    ns = [(p[0] - o[0]) * nx + (p[1] - o[1]) * ny for p in ring]
    # which normal side is the building interior
    cn = sum(ns) / len(ns)
    far = max(ns) if cn > 0 else min(ns)
    near = min(ns) if cn > 0 else max(ns)
    sg = 1 if cn > 0 else -1
    off = far + sg * 4 * SURVEY_PT_FT
    p0 = (o[0] + ux * min(us) + nx * off, o[1] + uy * min(us) + ny * off)
    p1 = (o[0] + ux * max(us) + nx * off, o[1] + uy * max(us) + ny * off)
    L = (max(us) - min(us)) / SURVEY_PT_FT
    _dim(pen, v(p0), v(p1), _fi(L), color=BLACK)
    # across: beyond the max-u end
    uo = max(us) + 4 * SURVEY_PT_FT
    q0 = (o[0] + ux * uo + nx * near, o[1] + uy * uo + ny * near)
    q1 = (o[0] + ux * uo + nx * far, o[1] + uy * uo + ny * far)
    W = abs(far - near) / SURVEY_PT_FT
    _dim(pen, v(q0), v(q1), _fi(W), color=BLACK)
    # extension lines
    for pu, pn, qu, qn in ((min(us), None, None, None), (max(us), None, None, None)):
        k = us.index(pu)
        st = ring[k]
        en = (o[0] + ux * pu + nx * (off + sg * 1.5 * SURVEY_PT_FT),
              o[1] + uy * pu + ny * (off + sg * 1.5 * SURVEY_PT_FT))
        pen.page.draw_line(v(st), v(en), color=BLACK, width=0.3)
    for pn_ in (near, far):
        k = ns.index(pn_)
        st = ring[k]
        en = (o[0] + ux * (uo + 1.5 * SURVEY_PT_FT) + nx * pn_,
              o[1] + uy * (uo + 1.5 * SURVEY_PT_FT) + ny * pn_)
        pen.page.draw_line(v(st), v(en), color=BLACK, width=0.3)


def _fi(ft):
    tot = round(ft * 12)
    return f"{tot // 12}'-{tot % 12}\""


def _marker(pen, v, p, out, tag, col):
    """Service entry: a short dashed stub from the wall face outward and a
    lettered circle at its outer end (the legend names it)."""
    a, b = v(p), v(out)
    pen.page.draw_line(a, b, color=col, width=1.2, dashes='[4 2] 0')
    r = 6 * U
    pen.page.draw_circle(b, r, color=col, fill=(1, 1, 1), width=1.0)
    pen.text((b[0], b[1] + 3.2 * U), tag, 8, 'tbb', color=col, align='center')


def _utilities(pen, v, m, P):
    """Water + data (S2) and electric (E) service entries, ODUs on E."""
    env = d.INSUL_T + d.STUCCO_T
    # water: the P-MB-N bath / bedroom leg meets S2
    g = m.geo['S2']
    px = d._L2B
    s_w = (px[0] - g['p0'][0]) * g['u'][0] + (px[1] - g['p0'][1]) * g['u'][1]
    _marker(pen, v, P(m.pt('S2', s_w, -env)), P(m.pt('S2', s_w, -env - 40)), 'W', GREEN)
    # data: 12" E of the water (S2 runs E -> W), stub splayed E to clear W's tag
    s_d = s_w - gs.DATA_EAST
    _marker(pen, v, P(m.pt('S2', s_d, -env)), P(m.pt('S2', s_d - 30, -env - 40)), 'D', INDIGO)
    # electric: P-LV-BR meets E
    e = m.geo['E']
    B = gs.gf.part_by_id('P-LV-BR').pts[1]
    s_e = (B[0] - e['p0'][0]) * e['u'][0] + (B[1] - e['p0'][1]) * e['u'][1]
    _marker(pen, v, P(m.pt('E', s_e, -env)), P(m.pt('E', s_e, -env - 40)), 'E', RED)
    # ODUs along E (outside the stucco)
    for oid, _room, s0, s1 in gs.odus(m):
        q = [P(m.pt('E', s0, -env - 2)), P(m.pt('E', s1, -env - 2)),
             P(m.pt('E', s1, -env - 2 - 14)), P(m.pt('E', s0, -env - 2 - 14))]
        v.poly(q, color=BLUE, w=0.6, fill=(1, 1, 1))
        c = v(P(m.pt('E', (s0 + s1) / 2, -env - 9)))


def _clip_seg(a, b, r):
    """Segment a-b clipped to rect r (Liang-Barsky), or None."""
    t0, t1 = 0.0, 1.0
    dx, dy = b[0] - a[0], b[1] - a[1]
    for p_, q_ in ((-dx, a[0] - r.x0), (dx, r.x1 - a[0]),
                   (-dy, a[1] - r.y0), (dy, r.y1 - a[1])):
        if p_ == 0:
            if q_ < 0:
                return None
            continue
        t = q_ / p_
        if p_ < 0:
            t0 = max(t0, t)
        else:
            t1 = min(t1, t)
        if t0 > t1:
            return None
    return ((a[0] + t0 * dx, a[1] + t0 * dy), (a[0] + t1 * dx, a[1] + t1 * dy))


def _septic_dims(pen, v, m, P, sf):
    """Least setbacks: S line, W line, footing; trench width / spacing."""
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    parts = sf['parts']
    pts = [q for poly in [parts['tank']] + parts['trenches'] for q in poly]
    for a, b, key in ((LINE_TOP, LINE_BOT, 'to_south'), (BOT_LEFT, LINE_BOT, 'to_west')):
        q = min(pts, key=lambda q: abs(_dist_line(pg(q), a, b)))
        _dim(pen, v(pg(q)), v(_foot(pg(q), a, b)), _ft(sf[key]), size=8, off=3)
    # drainfield label, in the open ground west of the W wall, with a leader
    lo1, _as1, aw1 = SEPTIC_LS[0]
    tip = v(pg(_qW(parts['frame'], aw1 - 0.5, lo1 + TRENCH_W / 2)))
    lab = (tip[0] - 140 * U, tip[1] - 19 * U)
    l1 = f'{len(SEPTIC_LS)} L-shaped trenches 3\'-0" wide,'
    end = (lab[0] + pen.width(l1, 'tb', 8 * U) + 3 * U, lab[1] + 6.5 * U)
    pen.page.draw_line(end, tip, color=BLUE, width=0.5)
    for i, s_ in enumerate(('DRAINFIELD', l1, '2\'-0" apart, ' + f'{sf["area"]:.0f} SF')):
        pen.text((lab[0], lab[1] + i * 9.5 * U), s_, 8, 'tbb' if i == 0 else 'tb',
                 color=BLUE)
