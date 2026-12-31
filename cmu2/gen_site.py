"""C-101 site plan: the CMU2 ADU placed on the boundary survey
(site/site_survey.pdf, 1" = 30').

Placement: where the owner's corner stakes stand (Dec 28 2026):
  * the S2 wall's EIFS face runs parallel to the 216.73' (south) property
    line, SITE_S_FT from it: corner stakes 3 and 4 both tape 12'-10" to the fence;
  * the building is slid along that line until its nearest EIFS point is
    SITE_W_FT from the 275.08' (west) property line: the best fit of five
    tapes to the septic stakes (CORNER_TAPES).

Survey calibration (page points of the survey PDF, y down) is shared with
site/gen_site_plan.py.  On the survey, true north is toward the page's upper left (its
own arrow, SURVEY_NORTH; until 2026-12-27 the 275.08' line was taken for it, 28 degrees off);
the 216.73' line is the SOUTH boundary and the 275.08' line the WEST.
"""
import math
import os

import fitz

import design as d
import gen_cmu2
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
RESIDENCE_LR = (661.35, 380.80)  # existing residence, corner nearest the ADU (the house, not its patio)
RESIDENCE_TO = (46.7, 74.9)     # that corner to the S and W lines, ft, as printed on the survey: better than its page point
RESIDENCE_TAPE = 21.0           # corner stake 2 (gen_stakes) to that corner, ft (owner, 2026-12-31)
# corner stakes square to the fences, ft (owner, 2026-12-31).  The stakes stand turned a little clockwise from the plan, by 0.4 to
# 1.5 degrees: notes/site-septic.md.  Not used for the placement
S_FENCE_TAPES = {'ST3': 13 + 0.5 / 12, 'ST4': 13 + 2 / 12}
W_FENCE_TAPES = {'ST9': 23 + 8.75 / 12, 'ST1': 33 + 7 / 12}
RESIDENCE_TAPE_SE = 39 + 10 / 12    # corner stake 3 to the residence corner, ft (same day)
SURVEY_NORTH = ((336.25, 685.25), (183.5, 604.0))   # tail and tip of the survey's own north arrow
SURVEY_PT_FT = 2.4              # survey page points per foot (1" = 30')
K = SURVEY_PT_FT / 12           # survey points per plan inch

SITE_S_FT, SITE_W_FT = d.SITE_S_FT, d.SITE_W_FT

# the owner's tapes from the corner stakes (EIFS faces, gen_stakes) to the septic stakes, ft.  They fit the
# placement within 2".  The first and the last were sent as D1 and D2, swapped in the field notes (owner)
CORNER_TAPES = {('ST9', 'D2'): 19 + 1 / 12, ('ST9', 'D5'): 14 + 9 / 12, ('ST5', 'D5'): 19 + 5 / 12,
                ('ST5', 'D4'): 22 + 10 / 12, ('ST5', 'D1'): 43.0}

BLUE = (0, 0, 0.6)              # proposed work
RED = (0.75, 0, 0)
GREEN = (0, 0.45, 0)
INDIGO = (0.25, 0.32, 0.71)      # data (E-103)
TEAL = (0, 0.42, 0.5)            # roof water (A-302)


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
        self.env = d.INSUL_T + d.EIFS_T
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
        return gen_cmu2.offset_outline(self.m, -self.env if n is None else n)

    def _solve(self, ring):
        """T so the S2 EIFS line sits SITE_S_FT inside the 216.73' line and
        the nearest EIFS point is SITE_W_FT inside the 275.08' line."""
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
    res = _off_pt(septic_frame(P), *RESIDENCE_TO)
    nr = [c / 12 for c in P.inv(near_r)]
    return dict(
        s2_to_south=[ft(abs(_dist_line(p, LINE_TOP, LINE_BOT))) for p in s2],
        to_west=ft(abs(_dist_line(near_w, BOT_LEFT, LINE_BOT))),
        to_residence=math.dist(nr, res),        # by the survey's printed distances; the sheet gives the tape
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


def _dim(pen, a, b, s, color=BLUE, size=9, off=4.0, w=0.7, bg=False, at=0.5):
    """Dimension line a-b (page points) with arrowheads and its text, centred
    at fraction `at` of the way from a to b."""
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
    mid = (a[0] + (b[0] - a[0]) * at, a[1] + (b[1] - a[1]) * at)
    _text_along(pen, mid, a, b, s, size, color, 'tbb', off, bg)


def _ft(v):
    return f"{v:.1f}'"


# ---------------------------------------------------------------- septic
# OSTDS ZONE in the SW corner of the parcel, by the owner's stakes D1 to D5
# (field notes, 2026-12-27) and D6 (2026-12-28), which replace the limits of Dec 20.  Plan feet:
# x east, y north, the office block SW corner at (0, 0).
#   PALM: D5 and D6 are the ends of a quarter circle round a palm.  The ground inside
#     it is for the expansion area only.
#   INSTALL ZONE: inside D1-D2, D1-D3 and D2-D4, W of D3-D5, then round the palm from
#     D5 to D6.  D4-D5 is not a limit: the zone runs on to 5' from the building's EIFS
#     (62-6.005(2)).  Its E end past D6 is ours, not the owner's: the line from the palm
#     through D6, on to that setback.
#   EXPANSION AREA: E of that edge, only for the +50% open ground, not for the first
#     installation: 5' from the S line and the building, E to where it narrows to
#     3' (owner, 2026-12-27).  The strip along S2 is 2" narrower than that.  The notch slab does not limit it (patios: 62-6.005(2)(a)).
# The fences the stakes were taped from stand more or less on the property
# lines (owner, by the latest survey).  The septic tank and drainfield are designed
# and permitted by others after the soil evaluation; notes/site-septic.md.

# the owner's tapes, ft: every pair of stakes, and the stakes to the fences
SEPTIC_TAPES = {('D1', 'D2'): 22 + 3 / 12, ('D1', 'D3'): 19 + 8 / 12, ('D2', 'D3'): 26 + 1 / 12,
                ('D1', 'D4'): 25 + 3 / 12, ('D1', 'D5'): 23 + 8 / 12, ('D2', 'D4'): 12 + 8 / 12,
                ('D2', 'D5'): 22 + 8 / 12, ('D3', 'D4'): 18 + 7 / 12, ('D3', 'D5'): 7 + 9 / 12,
                ('D4', 'D5'): 12 + 4.5 / 12,
                # D6 (2026-12-28).  The third was sent as "6 to 1"; the owner confirmed it is 6 to 2
                ('D4', 'D6'): 13 + 1 / 12, ('D5', 'D6'): 4 + 5.5 / 12, ('D2', 'D6'): 24 + 10 / 12}
SEPTIC_FENCE = 5 + 4 / 12       # D1 and D3 to the S fence, D2 to the W fence
# least-squares fit of the 13 tapes of 2026-12-27 (all within 1/4"), then of D6's three (within
# 0.1"): ft along the S line from the parcel's SW corner, ft inside the S line
SEPTIC_STAKES = {'D1': (6.608, 5.333), 'D2': (11.684, 26.983), 'D3': (26.268, 5.333),
                 'D4': (23.914, 23.747), 'D5': (29.149, 12.532), 'D6': (33.153, 14.490)}
EXPANSION_MIN_W = 3.0           # the expansion area ends where it is narrower (owner, 2026-12-27)

SLAB_C, SLAB_FILL = (0.45, 0.45, 0.43), (0.90, 0.90, 0.88)
SEPTIC_FLOW_GPD = 200          # 62-6.008 Table I: 2 BR / 751-1,200 SF
SEPTIC_SETBACK = 5.0           # property lines, foundations (62-6.005)
UNOBSTRUCTED = 1.5             # 62-6.005(4)(a): open ground = 1.5 x drainfield


SEPTIC_NOTES = [
    ('OSTDS ZONE NOTES', [
        '1. NOT SETTLED until an independent certified evaluation of soil and '
        'water table. Tank and drainfield by others (DOH-Duval, 62-6), '
        'high-capacity chambers likely. 200 gpd (62-6.008). Confirm no JEA sewer.',
        '2. ST1 to ST6: the owner\'s stakes D1 to D6, taped 5\'-4" from the fences, which stand '
        'more or less on the property lines (owner, latest survey).',
        '3. INSTALL ZONE: tank and first drainfield. May pass ST4-ST5, to 5\' from '
        'the building (62-6.005), but not ST3-ST5 or the arc ST5-ST6 round the palm.',
        '4. EXPANSION, as far E as it is 3\' wide: for the 1.5x area only '
        '(62-6.005(4)). Build or pave on neither.',
        '5. Cedar, 25" DBH: 17\' outside (C-102). Survey well: 145\' away; '
        'check neighbours\' (75\').',
        '6. Sewer 4" from CO-1 (P-102) to the tank; the house drain may be revised until the drainfield\'s base level is set. Potable water lines 10\' from the '
        'system unless Sch 40 / sleeved (62-6.005(2)).']),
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


def _poly_area(pts):
    a = 0.0
    for i in range(len(pts)):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % len(pts)]
        a += x0 * y1 - x1 * y0
    return abs(a) / 2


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


def _clip_half(poly, keep):
    """Sutherland-Hodgman: the part of poly where keep(p) >= 0 (keep is
    affine, so edge crossings interpolate exactly)."""
    out = []
    for k in range(len(poly)):
        a, b = poly[k], poly[(k + 1) % len(poly)]
        ka, kb = keep(a), keep(b)
        if ka >= 0:
            out.append(a)
        if (ka >= 0) != (kb >= 0):
            t = ka / (ka - kb)
            out.append((a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])))
    return out


def _side(a, b):
    """keep(q) for _clip_half: >= 0 to the left of a -> b (plan, y up)."""
    return lambda q: (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])


def septic_stakes(P):
    """The owner's stakes D1 to D6, plan feet."""
    fr = septic_frame(P)
    o, u, n = fr['o'], fr['uS'], fr['nS']
    return {k: (o[0] + a * u[0] + b * n[0], o[1] + a * u[1] + b * n[1])
            for k, (a, b) in SEPTIC_STAKES.items()}


def palm_arc(D):
    """The palm's centre, the radius, and the quarter circle from D5 to D6 round it
    (3-deg chords), plan feet: 90 degrees with the palm S of D5-D6."""
    (x5, y5), (x6, y6) = D['D5'], D['D6']
    hx, hy = (x6 - x5) / 2, (y6 - y5) / 2
    c = ((x5 + x6) / 2 + hy, (y5 + y6) / 2 - hx)
    r, a5 = math.hypot(x5 - c[0], y5 - c[1]), math.atan2(y5 - c[1], x5 - c[0])
    mid = [(c[0] + r * math.cos(a5 - math.radians(3 * k)), c[1] + r * math.sin(a5 - math.radians(3 * k)))
           for k in range(1, 30)]
    return c, r, [D['D5'], *mid, D['D6']]


def _swap_vertex(poly, old, new):
    """poly with its vertex nearest to `old` replaced by the points `new`."""
    k = min(range(len(poly)), key=lambda i: math.dist(poly[i], old))
    return poly[:k] + new + poly[k + 1:]


def _cross_pt(a, b, c, e):
    """Where the lines a-b and c-e cross."""
    s = _side(a, b)
    kc, ke = s(c), s(e)
    t = kc / (kc - ke)
    return c[0] + t * (e[0] - c[0]), c[1] + t * (e[1] - c[1])


def _corner_arc(c, ra):
    """10-deg chords round a SW building corner c, from W of it to S of it."""
    return [(c[0] + ra * math.cos(math.radians(a)), c[1] + ra * math.sin(math.radians(a)))
            for a in range(180, 271, 10)]


def ostds_zone(m, P):
    """The install zone outline, plan feet (see the header comment)."""
    st = (d.INSUL_T + d.EIFS_T) / 12               # EIFS face, off the block
    ra = SEPTIC_SETBACK / math.cos(math.radians(5))  # 10-deg chords stay outside the setback
    D, far = septic_stakes(P), 80.0
    poly = [(-far, -st)] + _corner_arc((-st, -st), ra) + [(far, -st - ra), (far, -far), (-far, -far)]
    for a, b in (('D1', 'D3'), ('D2', 'D1'), ('D4', 'D2')):
        poly = _clip_half(poly, _side(D[a], D[b]))
    # E edge: D3, D5, round the palm to D6, then away from the palm to the setback
    c, _r, arc = palm_arc(D)
    poly = _clip_half(poly, _side(c, D['D6']))
    return _swap_vertex(poly, _cross_pt(c, D['D6'], D['D1'], D['D3']), arc[::-1] + [D['D3']])


def expansion_area(m, P, e_end=None):
    """The expansion area outline, plan feet: E of the install zone, 5' or more from the S line
    and from the building, as far E as it is EXPANSION_MIN_W wide (square to the S line).
    e_end: where it ends at the latest, ft along the S line (X-10, whose strip S of S2 is wide enough all along)."""
    D, fr = septic_stakes(P), septic_frame(P)
    o, u, n = fr['o'], fr['uS'], fr['nS']
    bldg = [(a / 12, b / 12) for a, b in
            gen_cmu2.offset_outline(m, -(d.INSUL_T + d.EIFS_T))]
    r = SEPTIC_SETBACK
    pt = lambda a, w: (o[0] + a * u[0] + (r + w) * n[0], o[1] + a * u[1] + (r + w) * n[1])

    def width(a):
        """Free width at `a` ft along the S line (0.01: the chords stay outside the setback)."""
        w = 0.0
        while w < 30:
            q = pt(a, w)
            gap = min(_seg_dist(q, bldg[k], bldg[(k + 1) % len(bldg)]) for k in range(len(bldg))) - r - 0.01
            if gap < 1e-4:
                break
            w += gap
        return w
    a, step, top = SEPTIC_STAKES['D3'][0] - 0.5, 0.25, []
    while width(a) >= EXPANSION_MIN_W and (e_end is None or a < e_end):
        top.append(pt(a, width(a)))
        a += step
        assert a < 100, 'the strip S of S2 is wide enough all along: give the area another E end'
    lo, hi = a - step, a
    if width(a) >= EXPANSION_MIN_W:                             # stopped by e_end
        lo = hi = e_end
    for _ in range(0 if lo == hi else 20):
        a = (lo + hi) / 2
        lo, hi = (a, hi) if width(a) >= EXPANSION_MIN_W else (lo, a)
    poly = top + [pt(lo, width(lo)), pt(lo, 0.0), pt(SEPTIC_STAKES['D3'][0] - 0.5, 0.0)]
    c, _r, arc = palm_arc(D)
    ends = pt(0.0, 0.0), pt(50.0, 0.0)                         # the 5' line
    poly = _clip_half(poly, _side(D['D6'], c))
    return _swap_vertex(poly, _cross_pt(c, D['D6'], *ends), [_cross_pt(D['D3'], D['D5'], *ends)] + arc)


def zone_facts(m, P=None, e_end=None):
    """Setback check (feet) and area of the install zone (zone, area) and of the
    expansion area (exp, exp_area); the setbacks are the least of the two."""
    P = P or Placement(m)
    z, x = ostds_zone(m, P), expansion_area(m, P, e_end)
    bldg = [(a / 12, b / 12) for a, b in
            gen_cmu2.offset_outline(m, -(d.INSUL_T + d.EIFS_T))]
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    to_line = lambda a, b: min(abs(_dist_line(pg(q), a, b)) for q in z + x) / SURVEY_PT_FT
    return dict(zone=z, area=_poly_area(z), exp=x, exp_area=_poly_area(x), stakes=septic_stakes(P),
                to_south=to_line(LINE_TOP, LINE_BOT), to_west=to_line(BOT_LEFT, LINE_BOT),
                to_building=min(_poly_dist(z, bldg), _poly_dist(x, bldg)))


def _zone_draw(pen, v, P, zf, label=True):
    """The install zone (hatched), the expansion area (plain), the stakes and
    the building sewer, in view v."""
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    z = zf['zone']
    v.poly([pg(q) for q in zf['exp']], color=BLUE, w=0.7 if label else 0.4, dashes='[2 2] 0',
           fill=(0.94, 0.97, 1.0), fill_opacity=0.7)
    v.poly([pg(q) for q in z], color=BLUE, w=1.0 if label else 0.6, dashes='[5 2] 0',
           fill=(0.85, 0.92, 1.0), fill_opacity=0.7)
    if not label:
        return
    # hatch at 45 deg, 2'-6" apart, clipped to the zone
    xs, ys = [q[0] for q in z], [q[1] for q in z]
    k0, k1 = min(xs) - max(ys), max(xs) - min(ys)
    k = k0
    while k < k1:
        off = [(q[0] - q[1] - k, q) for q in z]                # the zone is hollow at the palm: pairs of crossings
        cut = sorted((a[0] + ka / (ka - kb) * (b[0] - a[0]), a[1] + ka / (ka - kb) * (b[1] - a[1]))
                     for (ka, a), (kb, b) in zip(off, off[1:] + off[:1]) if (ka >= 0) != (kb >= 0))
        for a, b in zip(cut[::2], cut[1::2]):
            pen.page.draw_line(v(pg(a)), v(pg(b)), color=BLUE, width=0.3)
        k += 2.5
    # the stakes, and D4-D5, which the zone may pass
    D = zf['stakes']
    pen.page.draw_line(v(pg(D['D4'])), v(pg(D['D5'])), color=BLUE, width=0.6, dashes='[1 2] 0')
    c, r = v(pg(palm_arc(D)[0])), 4 * U                        # the palm: its centre, size not taped
    for i in range(8):
        a = math.radians(45 * i + 10)
        pen.page.draw_line(c, (c[0] + r * math.cos(a), c[1] + r * math.sin(a)), color=GREEN, width=0.8)
    for k, q in D.items():
        c, r = v(pg(q)), 2.2 * U
        pen.page.draw_line((c[0] - r, c[1] - r), (c[0] + r, c[1] + r), color=BLACK, width=1.0)
        pen.page.draw_line((c[0] - r, c[1] + r), (c[0] + r, c[1] - r), color=BLACK, width=1.0)
    # building sewer: CO-1 2'-6" outside the S wall (P-102), on S to the zone
    ye = max(q[1] for q in _clip_half(_clip_half(list(z), lambda q: q[0] - 1.99), lambda q: 2.01 - q[0]))
    so = [(2.0, -0.167), (2.0, -2.5), (2.0, ye)]
    pen.page.draw_polyline([v(pg(q)) for q in so], color=BLUE, width=1.0, dashes='[6 2] 0')
    pen.page.draw_circle(v(pg(so[1])), 2.5 * U, color=BLUE, fill=(1, 1, 1), width=0.7)
    e, (ux, uy) = v(pg(so[2])), _unit(v(pg(so[1])), v(pg(so[2])))
    pen.page.draw_polyline([(e[0] - 4 * U * ux + k * 3 * U * uy, e[1] - 4 * U * uy - k * 3 * U * ux) if k else e
                            for k in (-1, 0, 1)], color=BLUE, width=0.8)


def write_site_plan(m, doc, sheet_of):
    """Append C-101 to doc; returns the sheet dict."""
    from cmu2_model import fmt_fi
    fx = placement_facts(m)
    P = fx['P']
    areas = gen_cmu2.areas(m)
    sh = tb.new_sheet(doc, gs.fields(
        'C-101', sheet_of, 'SITE PLAN',
        'Parcel, setbacks, building placement',
        scale='1"=40\', 1"=10\'', file='cmu2/gen_site.py'), notes=[
        ('BASE', ['Boundary survey of the parcel, '
                  'drawn at 1"=30\', shown at 1"=40\'. A current boundary survey showing the ADU follows for the permit.']),
        ('PLACEMENT', [f'S2 (bedroom to master bath) EIFS '
                       f'face parallel to the 216.73\' south line, {_fi(SITE_S_FT)} from it. '
                       f'Nearest EIFS to the 275.08\' west line: '
                       f'{_ft(SITE_W_FT)}. RA-26-01 was approved with 11.5\' / 25.5\'.',
                       'NOT FINAL: placed by the owner\'s tapes from the corner stakes to the S fence, ST1, ST2, ST4 and ST5. The survey may '
                       'change it.',
                       'Dimensions are to the EIFS face, 2" outside the block.',
                       'STAKING: a Florida-licensed surveyor stakes the exterior '
                       'block-face corners from the S-101 building layout table after '
                       'permit. A form-board survey '
                       'confirms the setbacks before the slab pour.']),
        ('GRADES', [f'Finished floor {d.FF_GRADE:g}" above finished grade at the walls. '
                    f'Concrete slabs fill the entry alcove and the notch, {-d.DOOR_SLAB_TOP:g}" below '
                    'finished floor at the wall and falling to 1\' past the roof edge (S-101). Grade slopes away from the '
                    'building 6" in the first 10\' (FBC-R R401.3) or to swales.']),
        ('FIRE ACCESS, HOUSE NUMBER', ['By the limerock drive, as to the primary residence. Number: the signs now on the '
                                       'entrance gate and in front of the primary residence; City to confirm.']),
    ])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    src = fitz.open(SURVEY)
    g = 8 * U

    # ---- view 1: whole parcel, 1" = 40' (survey shown at 3/4) -----------
    clip1 = fitz.Rect(70, 22, 870, 592)
    f1 = 0.75                                    # 30' -> 40'
    v1 = View(page, clip1, f1, (dr.x0 + g, dr.y0 + g + 16 * U))
    v1.base(src)
    for q in gen_cmu2.door_slabs(m):
        v1.poly([P(p) for p in q['pts']], color=SLAB_C, w=0.5, fill=SLAB_FILL)
    v1.poly(fx['ring'], color=BLUE, w=1.4, fill=(0.75, 0.8, 1.0), fill_opacity=0.6)
    _zone_draw(pen, v1, P, zone_facts(m, P), label=False)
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
    _survey_north(page, pen, (v1.rect.x0 + 54 * U, v1.rect.y1 - 45 * U))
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
    # building: block face filled, EIFS ring outline
    v2.poly([P(p) for p in P.ring(0.0)], color=(0.3, 0.3, 0.3), w=0.5,
            fill=(0.85, 0.85, 0.85))
    v2.poly([P(p) for p in P.ring(m.t)], color=(0.3, 0.3, 0.3), w=0.5,
            fill=(1, 1, 1))
    for q in gen_cmu2.door_slabs(m):
        v2.poly([P(p) for p in q['pts']], color=SLAB_C, w=0.7, fill=SLAB_FILL)
        for a_, b_ in q['joints']:
            page.draw_line(v2(P(a_)), v2(P(b_)), color=SLAB_C, width=0.3)
    v2.poly(fx['ring'], color=BLUE, w=1.4)
    cc = v2(_centroid(fx['ring']))
    for i, s in enumerate(('PROPOSED ADU', 'CMU, 1 STORY',
                           f'Floor area {areas[0][1]:.0f} SF', '(950 SF max)')):
        pen.text((cc[0] - 14 * U, cc[1] - 14 * U + i * 12 * U), s, 9 if i else 10,
                 'tbb' if i == 0 else 'tb', color=BLUE, align='center')
    # septic (OSTDS), SW corner: under the setback dimensions
    sf = zone_facts(m, P)
    _zone_draw(pen, v2, P, sf)
    # setback dimensions
    for p in (P(m.pt('S2', 0.0, -P.env)), P(m.pt('S2', 0.45 * m.geo['S2']['L'], -P.env))):
        q = _foot(p, LINE_TOP, LINE_BOT)
        _dim(pen, v2(p), v2(q), _fi(SITE_S_FT), off=4, at=0.6)
    nw = fx['near_w']
    _dim(pen, v2(nw), v2(_foot(nw, BOT_LEFT, LINE_BOT)), _ft(fx['to_west']), off=-4,
         bg=True)
    # residence: arrow toward the corner (off the enlarged window if needed)
    nr = fx['near_r']
    rr = RESIDENCE_LR
    if clip2.contains(fitz.Point(rr)):
        _dim(pen, v2(nr), v2(rr), _fi(RESIDENCE_TAPE))
    else:
        ux, uy = _unit(nr, rr)
        e = (nr[0] + ux * 40, nr[1] + uy * 40)
        _dim(pen, v2(nr), v2(e), f"{_fi(RESIDENCE_TAPE)} to residence corner")
    # overall building extents in the S2 frame (EIFS)
    _overall_dims(pen, v2, m, P, fx['ring'])
    # utilities, ODUs
    _utilities(pen, v2, m, P)
    # roof water: the downspout, its foot and splash block; the strip kept for a later drain pipe (X-5)
    gut = gen_cmu2.gutter(m)
    _strip_draw(v2, P, gut)
    _foot_draw(v2, P, gut)
    q = P(gut['pipe'][1])
    pen.text((v2(q)[0] - 38 * U, v2(q)[1] - 28 * U), 'KEEP CLEAR', 8, 'tbb', color=TEAL, align='right')
    pen.text((v2(q)[0] - 38 * U, v2(q)[1] - 18 * U), 'for a later pipe', 8, color=TEAL, align='right')
    t = v2(P(gut['pipe'][0]))
    pen.text((t[0] + 14 * U, t[1] + 10 * U), 'DS', 8, 'tbb', color=TEAL)
    _zone_dims(pen, v2, m, P, sf)
    # N arrow (true north, survey) for view 2, clear of the septic corner
    _survey_north(page, pen, (v2.rect.x1 - 34 * U, (v2.rect.y0 + v2.rect.y1) / 2 - 30 * U))
    tb.scale_bar(pen, v2.rect.x0 + 10 * U, v2.rect.y1 - 10 * U, SURVEY_PT_FT * f2 / 12, 20)

    # ---- data table beside view 2 --------------------------------------
    tx = v2.rect.x1 + 24 * U
    if dr.x1 - g - tx > 200 * U:
        rows = [('Parcel', 'Parcel "A", 1.22 ac (survey)'),
                ('Address', '11910 Hood Landing Rd, Jacksonville FL 32258'),
                ('Zoning relief', 'RA-26-01 (approved): ADU 950 SF max'),
                ('Floor area', f'{areas[0][1]:.1f} SF, to the outside of the walls (EIFS)'),
                ('To block face', f'{areas[1][1]:.1f} SF'),
                ('S2 to S line', ' / '.join(_ft(v) for v in fx['s2_to_south'])),
                ('To W line', _ft(fx['to_west'])),
                ('Stakes to S fence', 'taped 13\'-0 1/2" (E end of S2), 13\'-2" (W end)'),
                ('Stakes to W fence', 'taped 23\'-8 3/4" (SW corner), 33\'-7" (NW corner)'),
                ('To residence', f'{_fi(RESIDENCE_TAPE)}, taped to the corner of the house'),
                ('Floor', f'FF {d.FF_GRADE:g}" above finished grade'),
                ('Entry, notch slabs', ' + '.join(f'{q["sf"]:.0f}' for q in gen_cmu2.door_slabs(m))
                 + ' SF (alcove + notch)'),
                ('Trees', 'No protected tree is removed; the cedar stays (C-102)'),
                ('Sewage', f'OSTDS (septic), {SEPTIC_FLOW_GPD} gpd design flow'),
                ('OSTDS zone', f'{sf["area"]:.0f} SF + {sf["exp_area"]:.0f} SF expansion; design by others')]
        tw = dr.x1 - g - tx
        _w, th = tb.table_block(pen, tx, avail.y0 + 13 * U, 'SITE DATA', ['ITEM', 'VALUE'],
                                rows, width=tw)
        left = tb.notes_block(pen, fitz.Rect(tx, avail.y0 + 13 * U + th + 14 * U, dr.x1 - g, dr.y1 - g),
                              SEPTIC_NOTES, cols=2)
        assert not left, (left, th, dr.y1)
    # ---- legend beside view 1 -------------------------------------------
    lx, ly = v1.rect.x1 + 30 * U, v1.rect.y0 + 12 * U
    pen.text((lx, ly), 'LEGEND', 9, 'tbb')
    for i, (col, w, dash, lab) in enumerate((
            (SLAB_C, 1.4, None, 'concrete slabs: entry alcove and notch'),
            (BLACK, 1.4, None, 'property line (survey)'),
            (BLUE, 1.4, None, 'proposed ADU, EIFS face'),
            ((0.3, 0.3, 0.3), 0.5, None, 'CMU wall (block face to inside face)'),
            (GREEN, 1.2, '[4 2] 0', 'W: water service entry (underground, from the residence)'),
            (INDIGO, 1.2, '[4 2] 0', 'D: data conduit to the residence, 12" E of W (E-103)'),
            (RED, 1.2, '[4 2] 0', 'E: electric feeder, underground, via the disconnect (E-101)'),
            (BLUE, 0.6, None, 'ODU-1..3 mini-split outdoor units on pads (M-102)'),
            (BLUE, 1.0, '[5 2] 0', 'OSTDS install zone (hatched): septic tank + drainfield by others'),
            (BLUE, 0.7, '[2 2] 0', 'OSTDS expansion area: not for the first installation'),
            (BLUE, 1.0, '[6 2] 0', 'building sewer from cleanout CO-1 (o) to the zone'),
            (TEAL, 1.6, None, 'DS: downspout, under the S2 eave to the E corner (A-302)'),
            (TEAL, 0.7, '[3 2] 0', 'strip kept clear for a later drain pipe'),
            (RED, 0.8, '[4 3] 0', 'limit of the enlarged view'))):
        y = ly + (i + 1) * 13.5 * U
        if i:
            page.draw_line((lx, y - 3 * U), (lx + 30 * U, y - 3 * U), color=col, width=w, dashes=dash)
        else:                                  # the slabs: filled, as on the plan
            page.draw_rect(fitz.Rect(lx, y - 7 * U, lx + 30 * U, y + U), color=SLAB_C, fill=SLAB_FILL, width=0.5)
        pen.text((lx + 38 * U, y), lab, 8)
    q = d.GUTTER
    rest = tb.notes_block(pen, fitz.Rect(lx + 14 * U, y + 12 * U, dr.x1 - g, avail.y0 + 8 * U), [('ROOF WATER', [
        'The gutter on the S, BD and S2 roof edges takes the whole roof to one downspout. Its pipe runs E under the S2 eave and '
        'comes down at the S2 / E corner; its foot turns the water E onto a splash block (A-302).',
        'Finish grade there: a shallow grassed swale, falling E, away from the house. Nothing drains toward the drainfield '
        '(62-6.006(5)), onto the neighbor, or within 1\' of the wall (FBC-R R318.5).',
        f'KEEP CLEAR, for a drain pipe later: a strip {q["keep"] / 12:g}\' wide from the downspout {q["pipe_run"] / 12:g}\' on to the E. No '
        f'concrete, equipment, tank or new tree in it; lines that cross it {q["cross"]:g}" deep or more.'])])
    assert not rest, rest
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


def true_north(m):
    """Degrees from plan north to true north, clockwise."""
    P = Placement(m)
    a, b = (P.inv(q) for q in SURVEY_NORTH)
    return math.degrees(math.atan2(b[0] - a[0], b[1] - a[1]))


def _survey_north(page, pen, p):
    """True-north arrow, as the survey's own (SURVEY_NORTH)."""
    ux, uy = _unit(*SURVEY_NORTH)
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
    """Overall EIFS extents along S2 and across it, outside the building on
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
    _dim(pen, v(p0), v(p1), _fi(L), color=BLACK, at=0.72)   # off the survey's 74.9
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


def _strip(P, gut, clip):
    """The strip kept clear for the later drain pipe, survey points: its center line cut at `clip`, half the width each side."""
    a, b = gut['pipe'][1:]
    L, h = math.dist(a, b), d.GUTTER['keep'] / 2
    a = tuple(a[i] - (b[i] - a[i]) / L * h for i in (0, 1))              # half a width behind the downspout
    c = _clip_seg(P(a), P(b), clip)
    return gen_cmu2.offset_pline(c, h * K) + gen_cmu2.offset_pline(c, -h * K)[::-1]


def _strip_draw(v, P, gut):
    m_ = d.GUTTER['keep'] / 2 * K + 1
    v.poly(_strip(P, gut, fitz.Rect(v.clip.x0 + m_, v.clip.y0 + m_, v.clip.x1 - m_, v.clip.y1 - m_)), color=TEAL, w=0.7, dashes='[3 2] 0')


def _foot_draw(v, P, gut):
    """The downspout in plan: its run under the S2 eave, its foot turned E, its splash block."""
    ds, r = gut['ds'], d.GUTTER['od'] / 2
    w, tip = ds['path'][-1][0], ds['foot'][0]
    v.poly([P(q) for q in ds['block']], color=TEAL, w=0.6, fill=(0.88, 0.88, 0.88))
    v.poly([P(q) for q in gen_cmu2.offset_pline([w, tip], r) + gen_cmu2.offset_pline([w, tip], -r)[::-1]], color=TEAL, w=0.7,
           fill=(1, 1, 1))
    run = [q[0] for q in ds['path'][1:5]]
    v.poly([P(q) for q in gen_cmu2.offset_pline(run, r) + gen_cmu2.offset_pline(run, -r)[::-1]], color=TEAL, w=0.7)
    v.page.draw_circle(v(P(w)), r * K * v.f, color=TEAL, fill=TEAL, width=0.5)


def _joint_later_det():
    """X-5 detail 1: the foot of the downspout with the pipe added; x = 0: EIFS face, out is minus; z = 0: grade."""
    q, blue = d.GUTTER, '#1f5f8f'
    det, t, xw = gs.Det(12), q['od'], -(q['gap'] + q['od'] / 2)
    kw = dict(fill='#dbe9f5', stroke=blue, sw=1.2)
    j0, j1 = q['foot']['joint']
    det.rect(-32, -18, 6, 0, fill='#eee4cc', stroke='none')
    det.rect(d.EIFS_T + d.INSUL_T, -14, 6, d.FF_GRADE, fill='#d6d6d6', sw=0.8)
    det.rect(0, d.FF_GRADE - 2, d.EIFS_T + d.INSUL_T, 26, fill='#f6cbd5', sw=0.5)
    det.rect(d.EIFS_T + d.INSUL_T, d.FF_GRADE, 6, 26, fill='#d6d6d6', sw=0.8)
    det.line([(-32, 0), (d.EIFS_T + d.INSUL_T, 0)], sw=1.8)
    p = [(xw, 26), (xw, -9), (-32, -9.3)]
    det.poly(gen_cmu2.offset_pline(p, t / 2) + gen_cmu2.offset_pline(p, -t / 2)[::-1], **kw)
    det.rect(xw - t / 2 - 0.4, 2, xw + t / 2 + 0.4, 10.5, **kw)
    det.rect(xw - t / 2 - 2.8, 4, xw - t / 2 - 0.4, 8.5, **kw)
    det.rect(xw - t / 2 - 0.4, j0, xw + t / 2 + 0.4, j1, fill='#555', stroke='#111', sw=0.8)
    det.leader((xw - t / 2, 22), (-14, 22), 'downspout, as it is', anchor='end')
    det.leader((xw - t / 2 - 0.4, (j0 + j1) / 2), (-14, 15.5), 'the same coupling', anchor='end')
    det.leader((xw - t / 2 - 2.8, 6.2), (-14, 8), 'tee, cleanout plug', anchor='end', col=blue)
    det.text((-31, -15.5), f'{q["pipe"]:g}" Schedule 40, all joints glued', 8, fill=blue)
    return det


def _outlet_later_det():
    """X-5 detail 2: the outlet in the bamboo grove, its end above the ground (solid); dashed: turned up."""
    q, blue = d.GUTTER, '#1f5f8f'
    det, t, up = gs.Det(12), q['od'], q['pipe_up']
    kw = dict(fill='#dbe9f5', stroke=blue, sw=1.2)
    gr = [(-26, 15.0), (-9, 6.0), (0, 0), (34, 0)]              # the ground, falling to the outlet
    det.poly(gr + [(34, -16), (-26, -16)], fill='#eee4cc', stroke='none')
    det.line(gr, sw=1.8)
    c = up + t / 2
    p = [(-26, c + 0.3), (6, c)]
    det.poly(gen_cmu2.offset_pline(p, t / 2) + gen_cmu2.offset_pline(p, -t / 2)[::-1], **kw)
    det.rect(6, c - t / 2 - 0.4, 7.2, c + t / 2 + 0.4, fill='#fff', stroke='#111', sw=1.0)
    det.rect(4, 0, 32, 3, fill='#d6d6d6', sw=0.8)
    alt = [(-26, -8), (20, -8.5), (20, up)]
    for s in (-1, 1):
        det.line(gen_cmu2.offset_pline(alt, s * t / 2), stroke=blue, sw=0.9, extra='stroke-dasharray="6 3"')
    det.dim((12, 0), (12, up), (0.01, 0), '')
    det.text((13.4, up / 2 + 0.8), f'{up:g}"', 8, weight='bold', fill='#0b5d3b')
    det.leader((6.8, c + t / 2), (12, 16), 'removable screen', col='#333')
    det.leader((28, 3), (28, 11), 'splash block', col='#333')
    det.text((-25, -14.5), 'dashed: turned up, if the ground does not fall enough', 8, fill=blue)
    return det


def write_later_drain(m, doc, sheet_of='Reference'):
    """X-5: the drain pipe from the downspout to the bamboo grove, put off (CMU2-20).  Returns the sheet dict."""
    fx, gut, q = placement_facts(m), gen_cmu2.gutter(m), d.GUTTER
    P, L = fx['P'], gut['pipe_len'] / 12
    rw = [P(p) for p in gut['pipe']]
    foot = _foot(rw[-1], LINE_TOP, LINE_BOT)
    to_s = math.dist(rw[-1], foot) / SURVEY_PT_FT
    sh = tb.new_sheet(doc, gs.fields('X-5', sheet_of, 'LATER: ROOF WATER PIPE', 'From the downspout to the bamboo grove',
                                     scale='As noted', file='cmu2/gen_site.py'), notes=[
        ('STATUS', ['Reference only. Put off: not in the contract or the permit set. It can go in any time after move-in, weeks or '
                    'years later. Until then the downspout empties onto a splash block (A-302, C-101).']),
        ('BUILT NOW, READY FOR IT', [
            f'- The foot of the downspout is held by a rubber coupling {q["foot"]["joint"][0]:g}" to {q["foot"]["joint"][1]:g}" above grade, so it comes off.',
            f'- A strip {q["keep"] / 12:g}\' wide on the pipe\'s route has no concrete, equipment, tank or new tree in it (C-101).',
            f'- Water, data and any other lines are {q["cross"]:g}" deep or more where they cross it.']),
        ('TO ADD IT', [
            'Have all buried lines located first (811), and find W, D and E by hand digging.',
            'Loosen the coupling and lift the foot off. Lay the pipe from the outlet up to the downspout. Put a tee with a cleanout under '
            'the coupling (detail 1). Move the splash block to the outlet.',
            'Leave the swale: it still takes the rain that falls on the ground.']),
        ('PIPE', [
            f'{q["pipe"]:g}" solid Schedule 40 PVC, {L:.0f}\' in all, at or below ground. Buried joints all glued, no holes: bamboo gets in at loose '
            'joints and open ends.',
            f'Fall 1/8" per ft at least, {gs.fin(round(L / 8 * 2) / 2)} over its length. It then carries about 105 gallons a minute; the roof gives '
            '59 at 5" of rain an hour.']),
        ('OUTLET', [
            f'Above the ground, its opening about {q["pipe_up"]:g}" up, clear of roots and runners (detail 2). Keep the bamboo cut back around it.',
            'If the ground does not fall enough, turn the end up. It still flows, but the pipe stays full between rains: the screen keeps '
            'mosquitoes out, and the cleanout is where to pump it out.']),
        ('LEVELS', ['Not known yet. The survey gives them at the downspout and the outlet.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    src = fitz.open(SURVEY)
    f, g = 6.0, 8 * U                                          # 1" = 30' -> 5'
    clip = fitz.Rect(rw[-1][0] - 34, rw[-1][1] - 12, max(p[0] for p in rw) + 34, rw[0][1] + 20)
    v = View(page, clip, f, (dr.x0 + g, dr.y0 + g + 16 * U))
    assert v.rect.y1 < dr.y1 - 24 * U and v.rect.x1 < dr.x1 - 200 * U, (v.rect, dr)
    v.base(src, fade=0.75)
    pen.text((v.rect.x0, v.rect.y0 - 5 * U), 'ROUTE', 11, 'tbb')
    pen.text((v.rect.x0 + pen.width('ROUTE', 'tbb', 11 * U) + 8 * U, v.rect.y0 - 5 * U), '1" = 5\' on ANSI C', 9)
    cut = lambda pts: _clip_poly(pts, clip)
    for pts, col, w, fill in ((P.ring(), BLUE, 1.4, (1, 1, 1)), (P.ring(0.0), (0.3, 0.3, 0.3), 0.5, (0.85, 0.85, 0.85)),
                              (P.ring(m.t), (0.3, 0.3, 0.3), 0.5, (1, 1, 1))):
        v.poly(cut([P(p) for p in pts]), color=col, w=w, fill=fill)
    for s in gen_cmu2.door_slabs(m):
        c = cut([P(p) for p in s['pts']])
        if len(c) > 2:
            v.poly(c, color=SLAB_C, w=0.7, fill=SLAB_FILL)
    seg = _clip_seg(LINE_TOP, LINE_BOT, clip)
    page.draw_line(v(seg[0]), v(seg[1]), color=BLACK, width=1.6)
    _text_along(pen, v(_mid(*seg, 0.62)), v(seg[0]), v(seg[1]), "S PROPERTY LINE, 216.73'", 9, BLACK, 'tbb', off=-13.0)
    _utilities(pen, v, m, P, clip)
    _strip_draw(v, P, gut)
    pipe = [v(p) for p in rw]
    page.draw_polyline(pipe, color=TEAL, width=q['od'] * K * f * 0.8, stroke_opacity=0.35)
    page.draw_polyline(pipe, color=TEAL, width=1.3, dashes='[7 2 2 2] 0')
    page.draw_circle(pipe[0], q['od'] / 2 * K * f, color=TEAL, fill=TEAL, width=0.5)
    page.draw_circle(pipe[-1], 3.5 * U, color=TEAL, fill=(1, 1, 1), width=1.3)
    _dim(pen, pipe[-1], v(foot), f"{to_s:.0f}'\u00b1", color=TEAL)
    _text_along(pen, _mid(pipe[1], pipe[2], 0.5), pipe[2], pipe[1], f"{q['pipe_run'] / 12:g}'", 10, TEAL, 'tbb', off=14.0)
    tx = pipe[-1][0] - 16 * U
    for i, s in enumerate(('OUTLET, detail 2', 'in the bamboo grove')):
        pen.text((tx, pipe[-1][1] + (3 + 10 * i) * U), s, 8, 'tb' if i else 'tbb', color=TEAL, align='right')
    for i, s in enumerate(('DOWNSPOUT,', 'detail 1')):
        pen.text((pipe[0][0] + 12 * U, pipe[0][1] + (16 + 10 * i) * U), s, 8, 'tbb', color=TEAL)
    c = v(P(m.pt('S2', m.geo['S2']['L'] * 0.35, 40)))
    pen.text((c[0], c[1]), 'ADU', 12, 'tbb', color=BLUE, align='right')
    page.draw_rect(v.rect, color=BLACK, width=0.5)
    _survey_north(page, pen, (v.rect.x0 + 40 * U, v.rect.y0 + 90 * U))
    tb.scale_bar(pen, v.rect.x0, v.rect.y1 + 16 * U, SURVEY_PT_FT * f / 12, 20)
    # details at the right
    x = v.rect.x1 + 30 * U
    h = (dr.y1 - dr.y0) * 0.42
    pr = gs.place_det(sh, _joint_later_det(), fitz.Rect(x, dr.y0 + g + 16 * U, dr.x1 - g, dr.y0 + h), '1  FOOT OF THE DOWNSPOUT, PIPE ADDED',
                      '', align='top', halign='left')
    gs.place_det(sh, _outlet_later_det(), fitz.Rect(x, pr.y1 + 56 * U, dr.x1 - g, dr.y1 - g), '2  OUTLET IN THE BAMBOO GROVE',
                 '', align='top', halign='left')
    # the notes that did not fit the strip, under the route
    if sh['overflow']:
        sh['overflow'] = tb.notes_block(pen, fitz.Rect(v.rect.x0, v.rect.y1 + 40 * U, v.rect.x1, dr.y1 - g), sh['overflow'], cols=2)
    src.close()
    return sh


def _mid(a, b, t=0.5):
    return a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t


def _clip_poly(pts, r):
    """Polygon pts clipped to rect r."""
    import gen_elev
    flip = lambda ps: [(y, x) for x, y in ps]
    a = gen_elev._clip_poly(list(pts), r.x0, r.x1)
    return flip(gen_elev._clip_poly(flip(a), r.y0, r.y1)) if len(a) > 2 else []


def _utilities(pen, v, m, P, clip=None):
    """Water + data (S2) and electric (E) service entries, ODUs on E."""
    env = d.INSUL_T + d.EIFS_T
    # water: the P-MB-N bath / bedroom leg meets S2
    g = m.geo['S2']
    px = d._L2B
    s_w = (px[0] - g['p0'][0]) * g['u'][0] + (px[1] - g['p0'][1]) * g['u'][1]
    seen = lambda p: clip is None or clip.contains(fitz.Point(P(p)))
    if seen(m.pt('S2', s_w, -env)):
        _marker(pen, v, P(m.pt('S2', s_w, -env)), P(m.pt('S2', s_w, -env - 62)), 'W', GREEN)    # its tag clear of the splash block
    # data: 12" E of the water (S2 runs E -> W), stub splayed E to clear W's tag
    s_d = s_w - gs.DATA_EAST
    if seen(m.pt('S2', s_d, -env)):
        _marker(pen, v, P(m.pt('S2', s_d, -env)), P(m.pt('S2', s_d - 30, -env - 40)), 'D', INDIGO)
    if clip:                                     # X-5: the S side only
        return
    # electric: P-LV-BR meets E
    e = m.geo['E']
    B = gs.gf.part_by_id('P-LV-BR').pts[1]
    s_e = (B[0] - e['p0'][0]) * e['u'][0] + (B[1] - e['p0'][1]) * e['u'][1]
    _marker(pen, v, P(m.pt('E', s_e, -env)), P(m.pt('E', s_e, -env - 40)), 'E', RED)
    # ODUs along E (outside the EIFS)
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


def _zone_dims(pen, v, m, P, sf):
    """The stakes' tapes to the fences, their names, and the zone's labels."""
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    z, D = sf['zone'], sf['stakes']
    for k, a, b in (('D1', LINE_TOP, LINE_BOT), ('D3', LINE_TOP, LINE_BOT), ('D2', BOT_LEFT, LINE_BOT)):
        q = pg(D[k])
        _dim(pen, v(q), v(_foot(q, a, b)), _fi(math.dist(q, _foot(q, a, b)) / SURVEY_PT_FT), size=8, off=3)
    for k, dx, dy, al in (('D1', -5, -4, 'right'), ('D2', 5, -4, 'left'), ('D3', -5, 10, 'right'),
                          ('D4', 5, 9, 'left'), ('D5', 5, -2.5, 'left'), ('D6', -5, -6, 'right')):
        c = v(pg(D[k]))
        k = k.replace('D', 'ST')                      # D is a door in this set
        w, x = pen.width(k, 'tbb', 8 * U), c[0] + dx * U
        x0 = x - w if al == 'right' else x
        pen.page.draw_rect(fitz.Rect(x0 - U, c[1] + (dy - 7.5) * U, x0 + w + U, c[1] + (dy + 1.5) * U), color=None, fill=(1, 1, 1))
        pen.text((c[0] + dx * U, c[1] + dy * U), k, 8, 'tbb', color=BLACK, align=al)
    c = v(pg(palm_arc(D)[0]))
    pen.text((c[0] + 7 * U, c[1] + 3 * U), 'PALM', 8, color=GREEN)
    c = _centroid([pg(q) for q in z])
    tip = v(c)
    lab = (v.rect.x0 + 14 * U, tip[1] + 18 * U)               # clear of the overall dimension's extension line
    l1 = 'tank + drainfield: design + permit'
    end = (lab[0] + pen.width(l1, 'tb', 8 * U) + 3 * U, lab[1] + 6.5 * U)
    pen.page.draw_line(end, tip, color=BLUE, width=0.5)
    for i, s_ in enumerate(('OSTDS INSTALL ZONE', l1, f'by others (DOH-Duval); {sf["area"]:.0f} SF')):
        pen.text((lab[0], lab[1] + i * 9.5 * U), s_, 8, 'tbb' if i == 0 else 'tb', color=BLUE)
    c = v(_centroid([pg(q) for q in sf['exp']]))
    for i, s_ in enumerate(('EXPANSION', f'{sf["exp_area"]:.0f} SF')):
        pen.text((c[0], c[1] + i * 9.5 * U), s_, 8, 'tb' if i else 'tbb', color=BLUE, align='center')
