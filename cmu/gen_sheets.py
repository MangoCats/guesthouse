"""Added ANSI C sheets (Dec 19): G-001 cover, A-501 curbless shower, A-502
grab-bar blocking, A-601 window / door schedule, M-101 ERV ducting, M-102
mini-split, E-101 power + alarms.  Each writer appends one page to a
PyMuPDF document; titleblock.write_set calls them in sheet order.

First-pass MEP layouts: symbol positions are listed in this file (MEP_*),
not design.py, because they are proposals for the trades to refine, not
geometry the rest of the model depends on."""
import datetime
import math

import fitz

import design as d
import gen_cmu
import gen_furnish as gf
from cmu_model import Model, add, fmt_fi
from titleblock import (BLACK, DRAWN_BY, MIN_PT, PLAN_K, PLAN_SCALE, U, body_svg,
                        new_sheet, notes_block, place_svg, scale_bar, table_block)

S = gen_cmu.S
TODAY = datetime.date.today().isoformat()
SRC = 'Generated from cmu/design.py (cmu/gen_sheets.py). First pass: see cmu/NOTES.md.'
PX8 = MIN_PT * U / (PLAN_K / S)          # plan px for 8 pt printed on 11x17

C_SA, C_RA, C_OA, C_EA, C_TR = '#1f6fd1', '#c0392b', '#2e8b57', '#8e5a2b', '#7d3cb5'
C_EL, C_LS, C_ALM = '#a0306a', '#0d7a8a', '#d14d00'


def fields(no, of, title, sub, scale=PLAN_SCALE, revs=None):
    return dict(sheet_title=title, sheet_sub=sub, sheet_no=no, sheet_of=of,
                date=TODAY, scale=scale, drawn=DRAWN_BY, file='cmu/gen_sheets.py',
                source=SRC, revisions=revs or [('A', TODAY, 'First issue')])


def north_arrow(page, pen, dr, k=None):
    x, y = dr.x0 + 12 * U, dr.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    if k:
        scale_bar(pen, x, y, k, 10)


def overflow_box(pen, sh, rect):
    if sh['overflow']:
        rest = notes_block(pen, rect, sh['overflow'])
        assert not rest, rest
        sh['overflow'] = []


# ==========================================================================
# plan bases and symbols (plan inches, gen_cmu.Svg px)
# ==========================================================================
BASE_FIX = ('counter', 'ref', 'dw', 'sink2', 'range', 'washer', 'dryer', 'lav',
            'toilet', 'shower', 'wh', 'cab')


def plan_base(m: Model, kinds=BASE_FIX, labels=True):
    """Quiet plan for overlays: walls one grey, partitions, doors, the
    fixed fixtures (no furniture), small grey room names."""
    v = gen_cmu.Svg(m)
    gen_cmu.draw_plan_body(v, m, 1, clean=True, rooms=False, op_labels=False,
                           lintel_tags=False, run_labels=False, arc_labels=False,
                           one_fill='#e4e4e4', erv=False, item_text=False,
                           roof=False, drop_items=('ext. shower',))
    v.out = v.out[:v.deco_from]
    for fx in sorted(d.FIXTURES, key=gf.fixture_order):
        if fx['kind'] in kinds:
            gf.draw_fixture(v, m, fx)
    for ds in d.DOOR_SWINGS:
        gf.draw_door(v, ds)
    if labels:
        lab = getattr(d, 'FURNISHED_LABELS', {})
        for r in d.ROOMS:
            lb = lab.get(r.name, (r.x, r.y))
            rot = gen_cmu.upright(lb[2] if len(lb) > 2 else (r.axis if r.rot else 0.0))
            v.text(lb[:2], r.name, size=15, fill='#9a9a9a', weight='bold', rot=rot, dy=5)
    v.deco_from = len(v.out)
    return v


def at_run(m, run, s, off=0.0):
    """(point on the finish face of run + off into the room, inward normal)."""
    return m.pt(run, s, m.t_in + off), m.geo[run]['n']


def at_part(pid, s, side, off=0.0):
    p = gf.part_by_id(pid)
    c, u = gf.part_at(p, s)
    n = gf.side_normal(u, side)
    return add(c, n, p.t / 2 + off), n


def where(m, spec, off=0.0):
    if spec[0] == 'run':
        return at_run(m, spec[1], spec[2], off)
    if spec[0] == 'part':
        return at_part(spec[1], spec[2], spec[3], off)
    if spec[0] == 'ext':                          # outside the stucco face
        env = d.INSUL_T + d.STUCCO_T
        return m.pt(spec[1], spec[2], -env - off), tuple(-c for c in m.geo[spec[1]]['n'])
    return (spec[1], spec[2]), (0.0, 1.0)


def pline_len(pts):
    return sum(math.dist(a, b) for a, b in zip(pts, pts[1:]))


def along(pts, f):
    """(point, heading deg) at fraction f of a polyline's length."""
    L, acc = pline_len(pts) * f, 0.0
    for a, b in zip(pts, pts[1:]):
        dd = math.dist(a, b)
        if acc + dd >= L - 1e-9:
            t = (L - acc) / dd if dd else 0.0
            return ((a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t),
                    math.degrees(math.atan2(b[1] - a[1], b[0] - a[0])))
        acc += dd
    a, b = pts[-2], pts[-1]
    return b, math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))


def duct(v, pts, dia, col, label='', f=0.5, dash=False, side=1.0):
    """Round duct as a translucent band dia wide, a centre line, a label."""
    v.pline(pts, stroke=col, sw=dia * S,
            extra='stroke-opacity="0.28" stroke-linejoin="round" stroke-linecap="round"')
    v.pline(pts, stroke=col, sw=1.3,
            extra='stroke-dasharray="9 5"' if dash else 'stroke-linejoin="round"')
    if label:
        p, h = along(pts, f)
        n = (-math.sin(math.radians(h)), math.cos(math.radians(h)))
        v.text(add(p, n, side * (dia / 2 + 6)), label, size=PX8 + 1, fill=col,
               weight='bold', rot=gen_cmu.upright(h), dy=4)


def register(v, p, n, col, tag, w=10.0, dep=3.0, tag_off=10.0):
    """Wall register / grille on a wall face at p (n = into the room)."""
    u = (n[1], -n[0])
    q = [add(add(p, u, -w / 2), n, 0), add(add(p, u, w / 2), n, 0),
         add(add(p, u, w / 2), n, dep), add(add(p, u, -w / 2), n, dep)]
    v.poly(q, fill='#fff', stroke=col, sw=1.4)
    for i in (1, 2, 3):
        a = add(add(p, u, -w / 2 + w * i / 4), n, 0)
        v.pline([a, add(a, n, dep)], stroke=col, sw=0.7)
    if tag:
        v.text(add(p, n, dep + tag_off), tag, size=PX8, fill=col, weight='bold', dy=4)


def receptacle(v, p, n, tag='', col=C_EL, kind='duplex'):
    """Duplex receptacle symbol on the wall face at p, its tag beyond."""
    c = add(p, n, 4.0)
    r = 3.2 * S
    x, y = v.X(c[0]), v.Y(c[1])
    v.add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="#fff" '
          f'stroke="{col}" stroke-width="1.2"/>')
    u = (n[1], -n[0])
    for sg in (-1, 1):                              # the two prongs
        a = add(add(c, u, -2.4), n, sg * 1.0)
        b = add(add(c, u, 2.4), n, sg * 1.0)
        v.pline([a, b], stroke=col, sw=1.0)
    if kind == '240':
        v.poly([add(c, n, 3.2), add(add(c, n, 6.5), u, -2.5), add(add(c, n, 6.5), u, 2.5)],
               fill=col, stroke='none')
    v.pline([p, add(p, n, 0.8)], stroke=col, sw=1.0)
    if tag:
        v.text(add(c, n, 9.5), tag, size=PX8, fill=col, dy=4)


def alarm(v, p, tag, col=C_ALM):
    x, y = v.X(p[0]), v.Y(p[1])
    v.add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{6.5 * S:.2f}" fill="#fff" '
          f'stroke="{col}" stroke-width="1.6"/>')
    v.text(p, tag, size=PX8 + 1, fill=col, weight='bold', dy=5)


def place_plan(sh, v, extra_bottom=0.0):
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 6 * U
    k = place_svg(page, body_svg(v.out),
                  fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x1 - g, dr.y1 - g - extra_bottom),
                  k=PLAN_K / S)
    north_arrow(page, pen, dr, S * k)
    return k


def crop_svg(elements, v, x0, y0, x1, y1):
    """The plan elements in a viewport over plan inches x0..x1, y0..y1."""
    X0, X1 = v.X(x0), v.X(x1)
    Y0, Y1 = v.Y(y1), v.Y(y0)
    w, h = X1 - X0, Y1 - Y0
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.3f}" height="{h:.3f}" '
            f'viewBox="0 0 {w:.3f} {h:.3f}"><g transform="translate({-X0:.3f},{-Y0:.3f})">'
            + ''.join(elements) + '</g></svg>')


def place_crop(page, svg, rect, k, align='top', out=None):
    """place_svg for a crop_svg viewport: clipped to the viewport."""
    import re
    from svgdash import undash
    w = float(re.search(r'<svg[^>]*\bwidth="([\d.]+)', svg).group(1))
    h = float(re.search(r'<svg[^>]*\bheight="([\d.]+)', svg).group(1))
    floor = MIN_PT * U / k + 1e-3
    svg = re.sub(r'font-size="([\d.]+)"',
                 lambda mm: f'font-size="{max(float(mm.group(1)), floor):.3f}"', svg)
    src = fitz.open('pdf', fitz.open('svg', undash(svg).encode('utf-8')).convert_to_pdf())
    pw, ph = w * k, h * k
    x0 = rect.x0 + (rect.width - pw) / 2
    y0 = rect.y0 if align == 'top' else rect.y0 + (rect.height - ph) / 2
    r = fitz.Rect(x0, y0, x0 + pw, y0 + ph)
    page.show_pdf_page(r, src, 0, clip=src[0].rect)
    if out is not None:
        out['rect'] = r
    return k


def fin(x):
    """Inches as 2-1/4" (fractions to 1/16), feet-inches past 12"."""
    if abs(x) >= 12:
        return fmt_fi(x)
    w = int(x + 1e-9)
    f = round((x - w) * 16)
    if f == 16:
        w, f = w + 1, 0
    if not f:
        return f'{w}"'
    n, dd = f, 16
    while n % 2 == 0:
        n, dd = n // 2, dd // 2
    return f'{w}-{n}/{dd}"' if w else f'{n}/{dd}"'


# ==========================================================================
# detail drawings: inches, y up, Q px per inch
# ==========================================================================
class Det:
    def __init__(self, ratio, Q=10.0):
        self.ratio, self.Q = ratio, Q
        self.k = 72.0 / ratio / Q                  # page pt per px
        self.out = []

    def fs(self, pt):                              # px for pt printed on 11x17
        return pt * U / self.k

    def P(self, p):
        return f'{p[0] * self.Q:.2f},{-p[1] * self.Q:.2f}'

    def poly(self, pts, fill='none', stroke='#000', sw=0.8, extra=''):
        dd = ' '.join(self.P(p) for p in pts)
        if fill != 'none':
            self.out.append(f'<polygon points="{dd}" fill="{fill}" stroke="none"/>')
        if stroke != 'none':
            self.out.append(f'<polyline points="{dd} {self.P(pts[0])}" fill="none" '
                            f'stroke="{stroke}" stroke-width="{sw}" {extra}/>')

    def rect(self, x0, y0, x1, y1, **kw):
        self.poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], **kw)

    def line(self, pts, stroke='#000', sw=0.8, extra=''):
        self.out.append(f'<polyline points="{" ".join(self.P(p) for p in pts)}" '
                        f'fill="none" stroke="{stroke}" stroke-width="{sw}" {extra}/>')

    def text(self, p, s, pt=8.0, anchor='start', fill='#111', weight='normal', rot=0.0):
        from html import escape
        x, y = p[0] * self.Q, -p[1] * self.Q
        tr = f' transform="rotate({-rot:.2f} {x:.2f} {y:.2f})"' if rot else ''
        self.out.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{self.fs(pt):.2f}" '
                        f'text-anchor="{anchor}" fill="{fill}" font-weight="{weight}"'
                        f'{tr}>{escape(s)}</text>')

    def dim(self, a, b, off, txt, col='#0b5d3b'):
        """Dimension a -> b offset by vector off (inches), text above."""
        pa, pb = add(a, off), add(b, off)
        L = math.hypot(*off) or 1.0
        o = (off[0] / L, off[1] / L)
        for r, q in ((a, pa), (b, pb)):
            self.line([add(r, o, 0.4), add(q, o, 0.8)], stroke=col, sw=0.6)
        self.line([pa, pb], stroke=col, sw=0.8)
        dd = math.dist(pa, pb) or 1.0
        u = ((pb[0] - pa[0]) / dd, (pb[1] - pa[1]) / dd)
        t = 0.5 * 24 / self.Q
        for c in (pa, pb):
            self.line([(c[0] - t * (u[0] + u[1]), c[1] - t * (u[1] - u[0])),
                       (c[0] + t * (u[0] + u[1]), c[1] + t * (u[1] - u[0]))],
                      stroke=col, sw=1.0)
        h = math.degrees(math.atan2(u[1], u[0]))
        if h > 90.01 or h < -89.99:
            h += 180
        nrm = (-math.sin(math.radians(h)), math.cos(math.radians(h)))
        mid = add(((pa[0] + pb[0]) / 2, (pa[1] + pb[1]) / 2), nrm, 0.35 * self.fs(8) / self.Q)
        self.text(mid, txt, 8, anchor='middle', fill=col, weight='bold', rot=h)

    def leader(self, p, q, txt, pt=8.0, anchor='start', col='#333'):
        self.line([p, q], stroke=col, sw=0.6)
        self.out.append(f'<circle cx="{p[0] * self.Q:.2f}" cy="{-p[1] * self.Q:.2f}" '
                        f'r="{0.8 * self.fs(8) / 8:.2f}" fill="{col}"/>')
        dx = 0.25 * self.fs(pt) / self.Q
        self.text((q[0] + (dx if anchor == 'start' else -dx), q[1] - 0.3 * self.fs(pt) / self.Q),
                  txt, pt, anchor=anchor, fill=col)

    def svg(self):
        return body_svg(self.out, pad=6.0)


def place_det(sh, det, rect, title, scale_txt, align='center'):
    """A detail in rect with its title (and scale) under it."""
    page, pen = sh['page'], sh['pen']
    r = fitz.Rect(rect.x0, rect.y0, rect.x1, rect.y1 - 26 * U)
    out = {}
    place_svg(page, det.svg(), r, k=det.k, align=align, out=out)
    pr = out['rect']
    y = pr.y1 + 14 * U
    pen.text((pr.x0, y), title, 10, 'tbb')
    pen.text((pr.x0, y + 12 * U), scale_txt, 8)
    return pr


# ==========================================================================
# G-001 cover
# ==========================================================================
SHEETS = [                                            # (no, title) in set order
    ('G-001', 'Cover sheet: project data, code basis, sheet index'),
    ('A-101', 'CMU plan: room dimensions (block layout, course 1)'),
    ('A-102', 'CMU plan: course 2 + footing, bearing-wall footing'),
    ('A-103', 'Roof plan, roof panel specification'),
    ('A-200', 'Elevations: all four'),
    ('A-201', 'North elevation'),
    ('A-202', 'South elevation'),
    ('A-203', 'East elevation'),
    ('A-204', 'West elevation'),
    ('A-501', 'Curbless shower: slab depression + under-slab drain'),
    ('A-502', 'Grab-bar blocking + bathroom wall details'),
    ('A-601', 'Window and door schedule'),
    ('M-101', 'Mechanical: ERV ducting'),
    ('M-102', 'Mechanical: mini-split heads, line sets, outdoor unit'),
    ('E-101', 'Electrical: panel, receptacles, GFCI / AFCI, alarms'),
]
SUPPLEMENTS = [('A-104', 'Supplement 1: furnished plan'),
               ('A-105', 'Supplement 2: corner stake tape distances')]


def write_cover(m: Model, doc, sheet_of):
    from gen_elev import roof_extremes
    hi, lo = roof_extremes(m)
    areas = dict(gen_cmu.areas(m))
    a_stucco = next(v for k, v in areas.items() if k.startswith('TOTAL'))
    a_block = next(v for k, v in areas.items() if k.startswith('to exterior block'))
    sh = new_sheet(doc, fields('G-001', sheet_of, 'COVER SHEET',
                               'Project data, code basis, sheet index', scale='NTS'),
                   notes=[
        ('GENERAL NOTES', [
            '1. This ANSI C set (cmu/out) governs. The IFP 11.29.2026 reference set '
            'and its A0xx / S5xx boilerplate are superseded where they differ.',
            '2. PRIVATE SINGLE-FAMILY ADU: accessibility features are voluntary. '
            'Not a public accommodation or covered multifamily dwelling: ADA '
            'Title III, 36 CFR 1191 and FBC-Accessibility do not apply; grab-bar '
            'blocking, the curbless shower and wide doors are owner options.',
            '3. Fire department access to the ADU: identical to the access for '
            'the primary residence (same driveway and address approach).',
            '4. Engineer of record (EOR) to confirm wind design, footings, '
            'lintels, tie beam, roof panel spans and connections.',
            '5. Dimensions: plan inches from the SW block corner; room dimensions '
            'finish face to finish face (1/4" skim on concrete, 1/2" plywood on studs).',
            '6. Open items and their status: cmu/NOTES.md.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    x0, y0 = dr.x0 + 30 * U, dr.y0 + 40 * U
    pen.text((x0, y0), 'ACCESSORY DWELLING UNIT', 26, 'tbb')
    pen.text((x0, y0 + 26 * U), 'CMU + cast-in-place concrete, one story', 14, 'tb')
    pen.text((x0, y0 + 46 * U), '11910 Hood Landing Rd., Jacksonville, FL 32258', 14, 'tb')
    pen.line((x0, y0 + 56 * U), (dr.x1 - 30 * U, y0 + 56 * U), 1.0)
    colw = (dr.width - 60 * U - 2 * 18 * U) / 3
    cx = [x0 + i * (colw + 18 * U) for i in range(3)]
    top = y0 + 70 * U
    hi_txt = hi[2] if isinstance(hi[2], str) else ''
    data = [('PROJECT DATA', [
        'Scope: new detached one-story accessory dwelling unit (ADU) on a lot '
        'with an existing single-family residence.',
        'Use: one-family dwelling accessory use; FBC-Residential. Construction: '
        '8" CMU + CIP concrete walls, structural insulated roof panels.',
        'Zoning: RR-Acre, City of Jacksonville. ADU size authority: Reasonable '
        'Accommodation RA-26-01 (approved 2026-06-10): up to 950 SF; personal to '
        'the applicants, does not run with the land (Ord. 656.112(f)). Withdrawn '
        'variance #6962 is replaced by RA-26-01.',
        f'Floor area: {a_stucco:.1f} SF to the outside of stucco; '
        f'{a_block:.1f} SF to the exterior block face. One story.',
        f'Roof: 2:12 monoslope; high point {hi_txt}.',
        'Fire sprinklers: not required (one- and two-family dwellings, Florida).',
        'Utilities: all-electric (no fuel-burning appliances, no attached garage).']),
        ('CODE BASIS', [
        'Permit applications submitted on or after 2026-12-31:',
        'Florida Building Code, 9th Edition (2026): Residential, Energy '
        'Conservation, Plumbing, Mechanical. ASCE 7-22 wind loads.',
        'National Electrical Code 2023 (NFPA 70), as adopted with the FBC 9th Ed.',
        'Florida Fire Prevention Code, 9th Edition (2026).',
        'If the application is filed BEFORE 2026-12-31 the 8th Edition (2023) '
        'FBC applies: confirm the edition with COJ Building Inspection at submittal.',
        'Accessibility: FBC-Accessibility / ADA not applicable (General Note 2).']),
        ('DESIGN CRITERIA', [
        'Risk Category II. Exposure: B or C per EOR.',
        'Wind: Vult per FBC 9th Ed. Fig. R301.2.1 / 1609.3(1) (ASCE 7-22) for the '
        'site, from the UF / FBC WindSpeed address lookup: EOR to fill in. The '
        '2007 Duval map puts Jacksonville\'s 120 mph line (older basic wind speed) '
        'here; the IFP S100 lists 130-140 mph Vult. Do not use 120 mph as Vult.',
        'Wind-borne debris region: per EOR. Impact-rated glazing and doors '
        'are specified regardless (A-601).',
        'Climate zone 2A (Duval): ceiling R-38 / U-0.030 prescriptive (A-103).',
        'Roof live load 20 psf; soil bearing 1,500 psf presumptive (FBC-R '
        'R401.4.1) unless tested.'])]
    ybot = top
    for i, sec in enumerate(data):
        o = {}
        rest = notes_block(pen, fitz.Rect(cx[i], top, cx[i] + colw, top + 330 * U), [sec],
                           size=8.5, out=o)
        assert not rest, rest
        ybot = max(ybot, o['y'])
    # sheet index under the text columns, left; key plan right
    yi = ybot + 24 * U
    rows = [(n, t, str(i + 1)) for i, (n, t) in enumerate(SHEETS)] + \
           [(n, t, '-') for n, t in SUPPLEMENTS]
    table_block(pen, x0, yi, 'SHEET INDEX', ('SHEET', 'TITLE', 'NO.'), rows, size=8.5)
    v = gen_cmu.Svg(m)
    gen_cmu.draw_plan_body(v, m, 1, clean=True, rooms=False, op_labels=False,
                           lintel_tags=False, run_labels=False, arc_labels=False,
                           one_fill='#bdbdbd', erv=False, item_text=False)
    els = v.out[:v.deco_from]
    for r in d.ROOMS:
        if not r.name.startswith('('):
            els.append(f'<text x="{v.X(r.x):.1f}" y="{v.Y(r.y):.1f}" font-size="34" '
                       f'text-anchor="middle" fill="#555" font-weight="bold">{r.name}</text>')
    kr = fitz.Rect(cx[1] + colw * 0.45, yi, dr.x1 - 30 * U, dr.y1 - 30 * U)
    place_svg(page, body_svg(els), kr)
    pen.text((kr.x0, kr.y1 + 12 * U), 'KEY PLAN (not to scale; plan north up)', 9, 'tbb')
    return sh


# ==========================================================================
# A-601 window / door schedule
# ==========================================================================
WINDOWS = {   # mark: (location, type / operation, notes)
    'W3-OW': ('Office, W wall', 'Casement', 'operable; screen'),
    'W3-K': ('Kitchen, W (sink)', 'Awning', 'operable; over the sink'),
    'W1': ('Kitchen, N (counter)', 'Slider, pass-through',
           'counter runs through (inside / outside); sill = counter'),
    'W2-BR': ('Bedroom, E wall', 'Twin casement, EGRESS',
              'each sash >= 5.7 SF net clear, >= 20" W, >= 24" H; sill 24" AFF'),
    'W2-LV': ('Living, E wall', 'Casement / fixed / casement', 'mulled unit'),
    'W3-MB': ('Master bath, BD wall', 'Casement, obscure laminated',
              'SAFETY GLAZING: within 60" of the shower (R308.4.5)'),
    'HW1': ('Kitchen, N wall, high', 'Fixed (direct set)', 'tie beam is the lintel'),
    'HW2': ('Living, N wall, high', 'Fixed (direct set)', 'tie beam is the lintel'),
    'HW3': ('Living, N wall, high', 'Fixed (direct set)', 'tie beam is the lintel'),
    'HW4': ('Kitchen, W wall, high', 'Fixed (direct set)', 'tie beam is the lintel'),
    'RW1': ('Living, NE bump, high', 'Fixed round (special)',
            'opening + support at its elevation'),
    'D1': ('Living, N: ENTRY', 'FG prehung, 42" slab, LH in',
           'cast jambs; 18" poured pier to W1; hinges on the E pour; '
           'low threshold; SAFETY GLAZING if glazed'),
    'D2-OE': ('Office, E to notch', 'FG prehung, 30" slab, RH out',
              'opens into the notch; SAFETY GLAZING if glazed'),
}


def schedule_rows(m: Model):
    lint = {}
    for li in m.lintels:
        for o in li['over']:
            lint[o] = li['id']
    for bl in m.beam_lintels:
        for o in bl['over']:
            lint[o] = f'{bl["id"]} (TB)'
    rows = []
    order = ['W3-OW', 'W3-K', 'W1', 'W2-BR', 'W2-LV', 'W3-MB', 'HW1', 'HW2', 'HW3',
             'HW4', 'RW1', 'D1', 'D2-OE']
    ops = {o.id: o for o in m.openings}
    for k in order:
        o = ops[k]
        loc, typ, note = WINDOWS[k]
        j0, j1 = m.op_s[k]
        r0, r1 = m.ro_s[k]
        sill = o.sill or 0.0
        head = m.frame_head(o)
        rw, rh = r1 - r0, head - sill
        mo = f'{fmt_fi(j1 - j0)} x {fmt_fi(rh)}'
        if o.kind == 'round':
            mo, ro, unit = '24" dia.', '24" dia.', '23-1/2" dia.'
        else:
            ro = f'{fmt_fi(rw)} x {fmt_fi(rh)}'
            unit = f'{fmt_fi(rw - 0.5)} x {fmt_fi(rh - 0.5)}'
        li = lint.get(k, 'TB' if o.high else '')
        rows.append((k, loc, typ, mo, ro, unit, f'{sill:g}" / {head:g}"', li))
    return rows


def write_schedule(m: Model, doc, sheet_of):
    sh = new_sheet(doc, fields('A-601', sheet_of, 'WINDOW + DOOR SCHEDULE',
                               'Direct-to-masonry impact units', scale='1:48 (elevations)'),
                   notes=[
        ('PRODUCT BASIS', [
            'Windows: Pella Impervia (fiberglass) impact / Hurricane Shield Series, '
            'or equal impact-rated units with a current Florida Product Approval '
            '(non-HVHZ) covering the size, the design pressure and a DIRECT-TO-'
            'MASONRY installation.',
            'Doors: fiberglass prehung impact-rated doors with Florida Product '
            'Approval; frames anchored through the jambs into the CIP jamb pours.',
            'Impact rating is by DESIGN PRESSURE (DP) for each opening, from the '
            'EOR\'s ASCE 7-22 components-and-cladding pressures, not by an mph label.']),
        ('INSTALLATION', [
            'Units sized to the masonry rough opening: unit = RO - 1/2" each way '
            '(1/4" shim / sealant joint). Field-measure ROs before ordering.',
            'Flangeless (block-frame) units, set with the frame flush to the '
            'exterior block face; anchors through the frame into grouted cells or '
            'the CIP pours, per the approval\'s anchor schedule (type, embedment, '
            'edge distance, spacing). Grout the jamb cells at the anchor zones.',
            'Before setting: liquid-applied flashing over the block opening '
            '(sill, jambs, head) and a sloped sill (pan or mortar wash).',
            'The 1-1/2" foam and 1/2" stucco return 2" into each opening to the '
            'frame: stucco casing bead 1/4" off the frame, backer rod + sealant. '
            'No anchor passes through the foam.',
            'No wood bucks (IFP S500 detail 6 superseded).'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    cols = ('MARK', 'LOCATION', 'TYPE / OPERATION', 'MO W x H', 'RO W x H',
            'UNIT', 'SILL / HEAD', 'LINTEL')
    rows = schedule_rows(m)
    g = 24 * U
    w, h = table_block(pen, dr.x0 + g, dr.y0 + g, 'WINDOW + DOOR SCHEDULE', cols, rows,
                       size=8, width=dr.width - 2 * g)
    assert w <= dr.width - 2 * g + 0.5, ('schedule too wide', w, dr.width - 2 * g)
    # unit elevations at 1:48, seen from outside
    det = Det(48, Q=10)
    x, y0 = 0.0, 0.0
    ops = {o.id: o for o in m.openings}
    for k, *_r in rows:
        if k == 'HW1':                     # second row: high windows + doors
            x, y0 = 0.0, -150.0
        o = ops[k]
        sill = o.sill or 0.0
        head = m.frame_head(o)
        r0, r1 = m.ro_s[k]
        W, H = r1 - r0, head - sill
        if o.kind == 'round':
            W, H = 24, 24
        P = lambda pts: [(px, py + y0) for px, py in pts]
        if o.kind == 'round':
            n = 24
            det.poly(P([(x + 12 + 12 * math.cos(2 * math.pi * i / n),
                         12 + 12 * math.sin(2 * math.pi * i / n)) for i in range(n)]),
                     fill='#eef4fb', stroke='#000', sw=1.0)
        else:
            det.rect(x, y0, x + W, y0 + H,
                     fill='#eef4fb' if o.kind != 'door' else '#f4efe6', stroke='#000', sw=1.0)
        typ = WINDOWS[k][1].lower()
        dash = 'stroke-dasharray="6 4"'
        if o.kind == 'door':
            hinge_r = (o.hinge_end() == 'end')      # seen from outside
            hx = x + (W if hinge_r else 0)
            ox = x + (0 if hinge_r else W)
            det.line(P([(ox, 0), (hx, H / 2), (ox, H)]), stroke='#555', sw=0.6, extra=dash)
        elif 'twin' in typ or 'casement / fixed' in typ:
            parts = 2 if 'twin' in typ else 3
            ww = W / parts
            for i in range(1, parts):
                det.line(P([(x + ww * i, 0), (x + ww * i, H)]), sw=0.8)
            for i in ([0, 1] if parts == 2 else [0, 2]):
                a = x + ww * i
                hl = i == 0                              # hinges outboard
                det.line(P([(a + (ww if hl else 0), 0), (a + (0 if hl else ww), H / 2),
                            (a + (ww if hl else 0), H)]), stroke='#555', sw=0.6, extra=dash)
        elif 'casement' in typ:
            det.line(P([(x + W, 0), (x, H / 2), (x + W, H)]), stroke='#555', sw=0.6, extra=dash)
        elif 'awning' in typ:
            det.line(P([(x, 0), (x + W / 2, H), (x + W, 0)]), stroke='#555', sw=0.6, extra=dash)
        elif 'slider' in typ:
            det.line(P([(x + W / 2, 0), (x + W / 2, H)]), sw=0.8)
            det.line(P([(x + W * 0.15, H / 2), (x + W * 0.4, H / 2)]), stroke='#555', sw=0.8)
        else:
            det.text((x + W / 2, y0 + H / 2 - 2), 'F', 9, anchor='middle', fill='#555')
        det.text((x + W / 2, y0 - 10), k, 9, anchor='middle', weight='bold')
        det.text((x + W / 2, y0 - 20), fmt_fi(W), 8, anchor='middle')
        det.text((x + W / 2, y0 - 29), f'x {fmt_fi(H)}', 8, anchor='middle')
        x += max(W, 34) + 22
    rem = [f'{k}: {WINDOWS[k][2]}' for k, *_r in rows if not k.startswith('HW')]
    rem.insert(6, 'HW1-HW4: the tie beam (TB) is the lintel')
    rem.append('MO masonry opening; RO frame rough opening (inside any CIP jamb '
               'pour); UNIT = RO - 1/2"; TB tie beam; AFF above finished floor')
    ry = dr.y0 + g + h + 16 * U
    rest = notes_block(pen, fitz.Rect(dr.x0 + g, ry, dr.x1 - g, ry + 130 * U),
                       [('REMARKS', rem)], cols=2)
    assert not rest, rest
    r = fitz.Rect(dr.x0 + g, ry + 150 * U, dr.x1 - g, dr.y1 - 40 * U)
    out = {}
    place_svg(page, det.svg(), r, k=det.k, align='top', out=out)
    pen.text((r.x0, out['rect'].y1 + 16 * U),
             'UNIT ELEVATIONS, seen from outside (frame RO; dashed: hinge side of the '
             'operating sash / leaf)', 10, 'tbb')
    pen.text((r.x0, out['rect'].y1 + 28 * U), '1:48 on ANSI C', 8)
    return sh


# ==========================================================================
# A-501 curbless shower
# ==========================================================================
SHOWER_RECESS = 2.25          # slab recess below the general slab top (in)
TILE_SET = 0.5                # tile + setting bed over the slab / mortar bed
TRENCH_DROP = 1.0             # grate top below FF at the trench


def shower_facts(m: Model):
    mb = gf.part_by_id('P-MB-N')
    A, B = mb.pts[2], mb.pts[3]
    L2 = math.dist(A, B)
    u = ((B[0] - A[0]) / L2, (B[1] - A[1]) / L2)
    pre = sum(math.dist(mb.pts[i], mb.pts[i + 1]) for i in range(2))
    d0, d1 = (s - pre for s in mb.doors[0])
    sh = next(f for f in d.FIXTURES if f['kind'] == 'shower')
    e = sh['pts'][-1]
    te = (e[0] - A[0]) * u[0] + (e[1] - A[1]) * u[1]
    tb = gf.trench_box(sh['trench'])
    far = max(tb[1] - p[1] for p in sh['pts'])
    near = min(tb[1] - q for q in (sh['pts'][-1][1],))
    return dict(door=(d0, d1), edge_end=te, gap=d0 - te, trench=tb, pts=sh['pts'],
                far=far, near=near, leg2=(A, B, u))


def write_shower(m: Model, doc, sheet_of):
    f = shower_facts(m)
    x0, y0, x1, y1 = f['trench']
    sl_far = TRENCH_DROP / (f['far'] / 12)
    sl_near = TRENCH_DROP / (f['near'] / 12)
    sh = new_sheet(doc, fields('A-501', sheet_of, 'CURBLESS SHOWER',
                               'Slab depression, trench drain, under-slab drain',
                               scale='As noted'), notes=[
        ('SHOWER FLOOR', [
            f'Slab recessed {fin(SHOWER_RECESS)} over the shower and 6" past its '
            'edge; box-out under the trench body per the drain maker.',
            f'Mortar bed sloped to the trench, {sl_far:.2f}"/ft (W) to '
            f'{sl_near:.2f}"/ft (E end of the edge); FBC-P 417.4 allows 1/4"-1/2"/ft. '
            f'Edge flush with the bath floor (FF 0); grate {fin(TRENCH_DROP)} below FF.',
            'Bonded waterproofing over the mortar bed, onto the trench flange, up '
            'the shower walls to 72" AFF min. (R307.2) and across the whole bath '
            'floor to the door, 4" up the other walls.',
            'Shower walls: cement board or foam tile board, not the 1/2" plywood '
            '(R702.4.2); NE (CMU): skim + membrane.']),
        ('DRAIN', [
            'Linear trench drain, 3" wide, 2" outlet, bonding flange listed for the '
            'membrane. 2" P-trap below the slab in a sleeved box-out.',
            '2" trap arm at 1/4"/ft, 8\'-0" max to the vent (FBC-P 906.1); vent '
            'in the master bath N wall: AAV in an accessible box, or through the '
            'roof panel with a sealed boot.',
            'Pressure-balance / thermostatic valve (FBC-P 424.3), 120 F max.']),
        ('WATER AT THE DOOR', [
            f'The shower edge meets the bath / bedroom wall {fin(f["gap"])} from the '
            'barn door\'s N jamb (detail 4).',
            'Safe: spray zone >= 5\'-0" from the doorway, or a fixed glass panel '
            '(34"+) at the edge by the door, and the bath floor sloped 1/8"/ft back '
            'to the shower.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 20 * U
    mb = gf.part_by_id('P-MB-N')
    A, B, u = f['leg2']
    nb = (u[1], -u[0])                        # bath side of leg 2

    def on_face(y):                           # leg 2 bath face at plan y
        q = add(A, nb, mb.t / 2)
        return (q[0] + (y - q[1]) * u[0] / u[1], y)

    # ---- (1) enlarged plan, 1:24
    v = plan_base(m, kinds=('shower', 'toilet', 'lav'), labels=False)
    v2 = gen_cmu.Svg(m)
    pts = f['pts']
    edge6 = [(208.25, pts[0][1] - 6), (pts[1][0] + 2, pts[1][1] - 6)]
    edge6.append(on_face(pts[-1][1] - 6 / math.cos(math.radians(29))))
    ring = [(208.25, y1 + 3)] + edge6 + [on_face(y1 + 3)]
    v2.poly(ring, fill='#fdf1d8', stroke='#b07800', sw=1.4, extra='stroke-dasharray="8 4"')
    v2.poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], fill='#555', stroke='#000', sw=0.8)
    for xa, ya in ((220, 58), (240, 62), (258, 74)):
        v2.pline([(xa, ya), (xa, y0 - 5)], stroke='#1f6fd1', sw=1.2)
        v2.poly([(xa, y0 - 2.5), (xa - 2, y0 - 8), (xa + 2, y0 - 8)], fill='#1f6fd1',
                stroke='none')
    oc = ((x0 + x1) / 2 - 8, (y0 + y1) / 2)
    v2.add(f'<circle cx="{v2.X(oc[0]):.1f}" cy="{v2.Y(oc[1]):.1f}" r="{1.6 * S:.1f}" '
           'fill="#fff" stroke="#c0392b" stroke-width="1.2"/>')
    v2.pline([oc, (oc[0], 107.75)], stroke='#c0392b', sw=1.2, extra='stroke-dasharray="5 3"')
    # section cut line A-A at x = XS
    XS = 236.0
    v2.pline([(XS, y1 + 12), (XS, pts[0][1] - 22)], stroke='#000', sw=1.0,
             extra='stroke-dasharray="14 4 3 4"')
    for yy in (y1 + 12, pts[0][1] - 22):
        v2.text((XS + 4, yy), '2', size=12, weight='bold', anchor='start', dy=4)
    els = v.out[:v.deco_from] + v2.out
    bx = (196, -32, 372, 124)
    k24 = (72 / 24) / S
    rp = fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x0 + dr.width * 0.50, dr.y0 + dr.height * 0.48)
    out = {}
    place_crop(page, crop_svg(els, v, *bx), rp, k24, align='top', out=out)
    pr = out['rect']
    T = lambda p: fitz.Point(pr.x0 + (v.X(p[0]) - v.X(bx[0])) * k24,
                             pr.y0 + (v.Y(p[1]) - v.Y(bx[3])) * k24)
    # plan callouts drawn on the page (crisp 8 pt)
    for p, q, txt in (((x1 - 4, y1 - 1.5), (296, 118), 'trench drain 3" (grate)'),
                      ((oc[0], 107.75), (296, 108), '2" outlet; vent in N wall'),
                      ((pts[1][0], pts[1][1] - 6), (296, 30), 'slab recess (dashed)'),
                      ((240, 66), (296, 44), 'slope to trench (arrows)'),
                      (pts[-1], (296, 72), 'shower edge meets the wall'),
                      (add(A, u, (f['door'][0] + f['door'][1]) / 2), (296, 58), 'barn door opening')):
        a_, b_ = T(p), T(q)
        page.draw_line(a_, b_, color=(0.25, 0.25, 0.25), width=0.5 * U)
        page.draw_circle(a_, 1.4 * U, color=(0.25, 0.25, 0.25), fill=(0.25, 0.25, 0.25))
        pen.text((b_.x + 3 * U, b_.y + 3 * U), txt, 8)
    pen.text((pr.x0, pr.y1 + 14 * U), '1  MASTER BATH: SHOWER PLAN', 10, 'tbb')
    pen.text((pr.x0, pr.y1 + 26 * U), '1:24 on ANSI C (1/2" = 1\'-0"); plan north up', 8)

    # ---- (2) section N-S at XS, 1:8, numbered callouts + key
    det = Det(8, Q=10)
    yN = 107.75 - mb.t / 2
    y_edge = pts[0][1] if XS <= pts[1][0] else pts[1][1]
    X = lambda y: yN - y
    slab_t, top = 4.0, -TILE_SET
    xe, xend = X(y_edge), X(y_edge - 10)
    rx1, rtop = X(y_edge - 6), -TILE_SET - SHOWER_RECESS
    tx0, tx1 = X(y1), X(y0)
    zt = -TRENCH_DROP - TILE_SET                  # mortar / tile base at the trench
    det.rect(-8, top - slab_t - 9, xend, top - slab_t, fill='#efe6d2', stroke='none')
    det.line([(-8, top - slab_t - 0.15), (xend, top - slab_t - 0.15)], stroke='#3a6', sw=1.0,
             extra='stroke-dasharray="4 3"')
    det.poly([(0, top - slab_t), (xend, top - slab_t), (xend, top), (rx1, top), (rx1, rtop),
              (tx1 + 2, rtop), (tx1 + 2, rtop - 3.5), (tx0 - 2, rtop - 3.5), (tx0 - 2, rtop),
              (0, rtop)], fill='#d8d8d8', stroke='#000', sw=1.0)
    det.poly([(tx1, rtop), (rx1, rtop), (rx1, top), (xe, top), (tx1, zt)],
             fill='#ece3c8', stroke='#555', sw=0.6)
    det.poly([(0, rtop), (tx0, rtop), (tx0, zt), (0, zt)], fill='#ece3c8', stroke='#555', sw=0.6)
    det.line([(0, zt + 0.06), (tx0, zt + 0.06)], stroke='#c0392b', sw=1.6)
    det.line([(tx1, zt + 0.06), (xe, top + 0.06), (xend, top + 0.06)], stroke='#c0392b', sw=1.6)
    det.line([(0, zt + TILE_SET), (tx0, zt + TILE_SET)], stroke='#000', sw=1.4)
    det.line([(tx1, zt + TILE_SET), (xe, 0), (xend, 0)], stroke='#000', sw=1.4)
    det.rect(tx0, zt - 2.75, tx1, zt + TILE_SET, fill='#9aa3ab', stroke='#000', sw=0.8)
    det.line([(tx0, zt + TILE_SET), (tx1, zt + TILE_SET)], stroke='#000', sw=2.0)
    oc_x = (tx0 + tx1) / 2
    zb = zt - 2.75
    det.line([(oc_x, zb), (oc_x, zb - 6), (oc_x, zb - 9), (oc_x + 3, zb - 11), (oc_x + 6, zb - 9),
              (oc_x + 6, zb - 7), (oc_x + 26, zb - 7 - 20 * 0.25 / 12)], stroke='#c0392b', sw=2.2)
    det.rect(-6.5, 0, -0.5, 16, fill='#f4f4f4', stroke='#000', sw=0.8)
    det.rect(-0.5, zt + TILE_SET, 0, 16, fill='#888', stroke='none')
    det.line([(0.06, zt + 0.06), (0.06, 16)], stroke='#c0392b', sw=1.6)
    det.text((-3.5, 17.5), 'N WALL', 8, anchor='middle')
    det.dim((tx1, 0), (xe, 0), (0, 5), fmt_fi(xe - tx1))
    det.dim((xend - 1.5, top), (xend - 1.5, rtop), (4, 0), fin(SHOWER_RECESS))
    keys = [((xe, 0), 'FF 0 at the shower edge: flush, curbless'),
            ((xe - 14, -0.25 - (xe - 14 - tx1) / (xe - tx1) * TRENCH_DROP * 0), 'tile on a mortar bed sloped to the trench'),
            (((tx0 + tx1) / 2, zt + TILE_SET), f'trench drain 3", grate {fin(TRENCH_DROP)} below FF'),
            ((0.06, 11), 'membrane (red) up the shower walls 72"; cement-board backer'),
            ((rx1, rtop - 0.2), 'slab recess ends 6" past the edge'),
            ((oc_x + 3, zb - 11), '2" P-trap below the slab, sleeved box-out'),
            ((oc_x + 18, zb - 7.2), '2" trap arm 1/4"/ft, <= 8 ft to the vent / AAV'),
            ((xend - 12, top - slab_t - 0.15), '4" slab on 10 mil vapor retarder')]
    offs = [(3, 6), (0, 7), (-4, 8), (4, 3), (-9, -5), (-6, -3), (3, -5), (7, -4)]
    for i, (p, _t) in enumerate(keys):
        bub = add(p, offs[i])
        det.line([p, bub], stroke='#333', sw=0.6)
        r_ = 1.7
        det.poly([(bub[0] + r_ * math.cos(2 * math.pi * j / 16), bub[1] + r_ * math.sin(2 * math.pi * j / 16))
                  for j in range(16)], fill='#fff', stroke='#333', sw=0.8)
        det.text((bub[0], bub[1] - 0.9), str(i + 1), 7.5, anchor='middle', weight='bold')
    rs = fitz.Rect(dr.x0 + g, dr.y0 + dr.height * 0.53, dr.x0 + dr.width * 0.72, dr.y1 - g)
    prs = place_det(sh, det, rs, '2  SECTION N-S THROUGH SHOWER + TRENCH',
                    '1:8 on ANSI C (1-1/2" = 1\'-0"); at the cut on plan 1', align='top')
    rest = notes_block(pen, fitz.Rect(dr.x0 + dr.width * 0.74, dr.y0 + dr.height * 0.55,
                                      dr.x1 - g, dr.y1 - g),
                       [('SECTION KEY', [f'{i + 1}  {t}' for i, (_p, t) in enumerate(keys)])])
    assert not rest, rest

    # ---- (3) drain schematic + (4) the door question, bottom row
    det = Det(36, Q=10)
    bx_ = [(0, 0, 'TRENCH DRAIN 3"', '2" outlet'), (60, 0, '2" P-TRAP', 'below slab'),
           (120, 0, 'TRAP ARM 2"', '<= 8 ft, 1/4"/ft'), (180, 16, 'VENT', 'AAV in N wall / roof boot'),
           (180, -16, 'BUILDING DRAIN', 'to sewer / septic')]
    for x, y, t1, t2 in bx_:
        det.rect(x, y - 7, x + 48, y + 7, fill='#fff', stroke='#c0392b', sw=1.0)
        det.text((x + 24, y + 1.2), t1, 8, anchor='middle', weight='bold')
        det.text((x + 24, y - 4.8), t2, 8, anchor='middle')
    for a, b in (((48, 0), (60, 0)), ((108, 0), (120, 0)), ((168, 0), (180, 16)),
                 ((168, 0), (180, -16))):
        det.line([a, b], stroke='#c0392b', sw=1.4)
    rd = fitz.Rect(dr.x0 + dr.width * 0.53, dr.y0 + dr.height * 0.36, dr.x1 - g,
                   dr.y0 + dr.height * 0.50)
    place_det(sh, det, rd, '3  SHOWER DRAIN SCHEMATIC', 'Not to scale', align='top')
    rest = notes_block(pen, fitz.Rect(dr.x0 + dr.width * 0.53, dr.y0 + g,
                                      dr.x1 - g, dr.y0 + dr.height * 0.36), [
        ('4  HOW FAR FROM THE BARN DOOR?', [
            'No code sets a distance for a curbless shower; water stays in by spray '
            'control and slope, not distance alone.',
            'Rule of thumb for an open (doorless, screenless) shower: keep the spray '
            'zone >= 5\'-0" from any opening or water-sensitive finish, with the floor '
            'sloping to the drain over that whole run.',
            f'Here the edge ends {fin(f["gap"])} from the barn door\'s N jamb and the '
            'door is on the bedroom side: water on the floor near the jamb runs toward '
            'the bedroom unless the bath floor slopes back to the shower.',
            'Options: (a) showerhead / hand shower on the NE wall aimed E-W, away from '
            'the door; (b) a fixed glass panel 34"-36" long on the edge from the bath / '
            'bedroom wall; (c) slope the whole bath floor 1/8"/ft to the shower with the '
            'membrane to a 1/4" beveled threshold at the barn door. (b) + (c) is the '
            'reliable combination.'])], size=8.5)
    assert not rest, rest
    overflow_box(pen, sh, fitz.Rect(dr.x0 + dr.width * 0.74, dr.y1 - 90 * U, dr.x1 - g, dr.y1 - g))
    return sh


# ==========================================================================
# A-502 grab-bar blocking
# ==========================================================================
def elev_wall(det, ox, L, H, title, items, base_note=''):
    """Interior elevation of a wall L long x H high at x offset ox: items =
    [('block', x0, x1, z0, z1, label) | ('bar', x0, x1, z, label) |
     ('vbar', x, z0, z1, label) | ('fix', x0, x1, z0, z1, label)
     | ('open', x0, x1, z0, z1, label) | ('dim', ...)]."""
    det.rect(ox, 0, ox + L, H, fill='#fafafa', stroke='#000', sw=1.0)
    for it in items:
        k = it[0]
        if k == 'block':
            _, a, b, z0, z1, lab = it
            det.rect(ox + a, z0, ox + b, z1, fill='#f6d7a7', stroke='#b07800', sw=0.8)
            if lab:
                det.text((ox + (a + b) / 2, z0 + 1.2), lab, 7.5, anchor='middle',
                         fill='#7a5200')
        elif k == 'bar':
            _, a, b, z, lab = it
            det.rect(ox + a, z - 0.75, ox + b, z + 0.75, fill='#3d4b5c', stroke='none')
            det.text((ox + (a + b) / 2, z + 7.5), lab, 7.5, anchor='middle', fill='#1d2b3c')
        elif k == 'vbar':
            _, x, z0, z1, lab = it
            det.rect(ox + x - 0.75, z0, ox + x + 0.75, z1, fill='#3d4b5c', stroke='none')
            det.text((ox + x + 2, (z0 + z1) / 2), lab, 7.5, fill='#1d2b3c')
        elif k == 'fix':
            _, a, b, z0, z1, lab = it
            det.rect(ox + a, z0, ox + b, z1, fill='none', stroke='#666', sw=0.8,
                     extra='stroke-dasharray="5 3"')
            det.text((ox + (a + b) / 2, z0 + 2), lab, 7.5, anchor='middle', fill='#555')
        elif k == 'open':
            _, a, b, z0, z1, lab = it
            det.rect(ox + a, z0, ox + b, z1, fill='#fff', stroke='#000', sw=0.8)
            det.text((ox + (a + b) / 2, (z0 + z1) / 2), lab, 7.5, anchor='middle', fill='#555')
    det.line([(ox - 4, 0), (ox + L + 4, 0)], sw=1.4)
    det.text((ox, H + 6), title, 9, weight='bold')
    if base_note:
        det.text((ox, -9), base_note, 7.5, fill='#555')
    # height marks
    for z in (33, 36):
        det.line([(ox + L + 1, z), (ox + L + 4, z)], stroke='#0b5d3b', sw=0.6)
        det.text((ox + L + 5, z - 1.2), f'{z}"', 7, fill='#0b5d3b')


def write_grab_bars(m: Model, doc, sheet_of):
    sh = new_sheet(doc, fields('A-502', sheet_of, 'GRAB-BAR BLOCKING',
                               'Bath wall elevations, blocking + backing',
                               scale='1:24 on ANSI C'), notes=[
        ('BLOCKING (WOOD WALLS)', [
            'Voluntary accessibility (G-001 note 2): blocking now so bars can be '
            'added later without opening walls.',
            'Solid 2x10 (or 2x12) blocking, flat between studs, flush with the stud '
            'face, centred at 34" AFF (covers 30"-40") along every bath wall shown; '
            'in the shower add a 2x10 band at 60"-84" (hand-shower slide bar) and '
            'full-height 2x6 blocking at the corners.',
            'Bars and fasteners for 250 lbf in any direction (ADA 609.8 basis), '
            '1-1/2" dia., 1-1/2" clear of the wall.',
            'Mark the blocking on a photo record before the plywood / backer goes on.']),
        ('CMU / CIP WALLS', [
            'S2 (toilet rear wall) and NE (shower W wall): fill the cells behind each '
            'future bar flange with grout (a grouted band at course 4-5, 24"-40" AFF) '
            'or use adhesive anchors with screen tubes in hollow cells.']),
        ('RELATED', [
            'Shower walls: cement board / foam tile board in place of the 1/2" plywood '
            '(R702.4.2) over the blocking.',
            'Controls on the shower side wall near the entry, 38"-48" AFF; hand '
            'shower on a slide bar, 59" hose (ADA 608.6 basis).',
            'MB toilet: the bath / closet wall runs 30 deg off the toilet axis and '
            'the barn door opening ends 43" from S2, so a 42" side bar (12"-54" '
            'from the rear wall) does not fit: swing-up bar on S2 (detail 3).',
            'Half bath toilet: 18" / 17" to the side walls (15" min., FBC-P 405.3.1).'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    mb = gf.part_by_id('P-MB-N')
    f = shower_facts(m)
    A, B, u = f['leg2']
    # wall lengths (finish faces)
    a2, b2 = gen_cmu.leg_face(mb, 2, 1)                      # bath face of leg 2
    L2 = math.dist(a2, b2)
    a1, b1 = gen_cmu.leg_face(mb, 1, 1)                      # bath face of leg 1
    L1 = math.dist(a1, b1)
    d0, d1 = f['door']
    sh_end = f['edge_end'] - (math.dist(A, a2) if False else 0.0)
    H = 96.0
    det = Det(24, Q=10)
    # 1: leg 2 bath face (looking E): N end at left
    tlet = m.pt('S2', d.MB_TOILET_S, m.t_in)
    t_from_s2 = L2 - 18 - mb.t / 2 * 0          # toilet centreline 18" from leg 2 face
    items = [
        ('block', 0, f['edge_end'], 30, 40, 'shower 2x10 @ 34"'),
        ('block', 0, f['edge_end'], 60, 84, 'slide bar 2x10'),
        ('open', d0, d1, 0, 84, 'BARN DOOR OPENING'),
        ('block', d1 + 1, L2, 30, 40, '2x10 @ 34"'),
        ('fix', L2 - 30, L2 - 2, 0, 30, 'toilet (skewed 30)'),
        ('vbar', 6, 36, 72, 'vertical bar'),
    ]
    elev_wall(det, 0, L2, H, '1  MB: BATH / CLOSET WALL, looking E',
              items, 'N (shower) at left; S2 at right')
    # 2: leg 1 bath face (shower back wall, looking N)
    ox2 = L2 + 34
    items = [('block', 0, L1, 30, 40, '2x10 @ 34"'), ('block', 0, L1, 60, 84, '2x10 slide bar'),
             ('block', 26, 46, 38, 48, ''), ('bar', 2, 38, 34.5, '36" bar'),
             ('fix', 30, 44, 41, 48, 'valve')]
    elev_wall(det, ox2, L1, H, '2  MB: N WALL, looking N', items, 'NE at left')
    # 3: S2 rear of the master bath toilet (CMU)
    ox3 = ox2 + L1 + 40
    L3 = 48.0
    items = [('block', 0, L3, 24, 40, 'GROUTED CELLS'),
             ('bar', 2, 38, 34.5, '36" rear bar'),
             ('fix', 10.5, 29.5, 0, 30, 'toilet'),
             ('fix', 33, 39, 26, 40, ''), ('vbar', 36, 40, 66, 'swing-up')]
    elev_wall(det, ox3, L3, H, '3  MB: S2 (CMU) AT TOILET', items, 'looking S')
    # 4: half bath, P-HB-E (toilet rear) + side walls in one strip
    hb = gf.part_by_id('P-HB-E')
    Lh = math.dist(*hb.pts)
    ox4 = 0.0
    det2 = Det(24, Q=10)
    items = [('block', 0, Lh, 30, 40, '2x10 @ 34"'), ('bar', Lh / 2 - 18, Lh / 2 + 18, 34.5,
                                                    '36" rear bar (future)'),
             ('fix', 18 - 9.5, 18 + 9.5, 0, 30, 'toilet')]
    elev_wall(det2, ox4, Lh, H, '4  HB: E WALL (toilet rear)', items, 'S at right')
    items = [('block', 0, 42, 30, 40, '2x10 @ 34"'), ('bar', 12, 42, 34.5, 'side bar')]
    elev_wall(det2, Lh + 40, 42, H, '5  HB: S WALL (N wall alike)', items, 'E 42"')
    rr = fitz.Rect(dr.x0 + 20 * U, dr.y0 + 30 * U, dr.x1 - 20 * U, dr.y0 + dr.height * 0.48)
    place_det(sh, det, rr, 'MASTER BATH ELEVATIONS', '1:24 on ANSI C (1/2" = 1\'-0")', align='top')
    rr = fitz.Rect(dr.x0 + 20 * U, dr.y0 + dr.height * 0.55, dr.x1 - 20 * U, dr.y1 - 20 * U)
    place_det(sh, det2, rr, 'HALF BATH ELEVATIONS', '1:24 on ANSI C (1/2" = 1\'-0")', align='top')
    overflow_box(pen, sh, fitz.Rect(dr.x0 + dr.width * 0.70, dr.y0 + dr.height * 0.58,
                                    dr.x1 - 20 * U, dr.y1 - 20 * U))
    return sh


# ==========================================================================
# M-101 ERV ducting
# ==========================================================================
def erv_routes(m: Model):
    """Duct centrelines (plan inches): OA, EA, SA main + bedroom branch, RA,
    passive transfer.  See cmu/NOTES.md for the reasoning."""
    mb = gf.part_by_id('P-MB-N')
    A, B = mb.pts[2], mb.pts[3]
    L2 = math.dist(A, B)
    u = ((B[0] - A[0]) / L2, (B[1] - A[1]) / L2)
    nl = (-u[1], u[0])                                  # bedroom / closet side
    face = mb.t / 2
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    nm = (it.n0 + it.n1) / 2
    ne_end, sw_end = m.pt('S2', s0, nm), m.pt('S2', s1, nm)
    eo = sum(m.op_s['ERV-OUT']) / 2
    ei = sum(m.op_s['ERV-IN']) / 2
    oa = [m.pt('E', ei, m.t_in), m.pt('E', ei, 16), ne_end]
    ea = [add(sw_end, m.geo['S2']['u'], 4), m.pt('S2', eo, nm), m.pt('S2', eo, m.t_in)]
    q = lambda t, dd: add(add(A, u, t), nl, face + dd)
    # SA and RA trunks up the bedroom side of leg 2, then W along leg 1
    sa_c, ra_c = 4.0, 11.0
    tclo = (L2 - 20)
    sa = [m.pt('S2', s1 + 6, 22), q(tclo, sa_c), q(-sa_c + 0.0, sa_c)]
    y_sa, y_ra = 107.75 + face + sa_c, 107.75 + face + ra_c
    xj_sa = sa[-1][0]
    sa = sa[:-1] + [(xj_sa, y_sa), (137.0, y_sa), (137.0, 99.75), (127.5 + 0.0, 99.75)]
    ra = [m.pt('S2', s1 + 2, 15), q(tclo + 4, ra_c), q(-ra_c, ra_c)]
    ra = ra[:-1] + [(ra[-1][0], y_ra), (214.0, y_ra), (214.0, 107.75)]
    # bedroom branch: from the SA main in the closet through P-CLO to its midpoint
    clo = gf.part_by_id('P-CLO')
    cm = ((clo.pts[0][0] + clo.pts[1][0]) / 2, (clo.pts[0][1] + clo.pts[1][1]) / 2)
    cu = ((clo.pts[1][0] - clo.pts[0][0]) / math.dist(*clo.pts),
          (clo.pts[1][1] - clo.pts[0][1]) / math.dist(*clo.pts))
    cn = (-cu[1], cu[0])                                # bedroom side (L of E->W)
    tee = m.pt('S2', (s1 + 6 + tclo) / 2 if False else s1 + 30, 22)
    br = [tee, add(cm, cn, -clo.t / 2 - 2), add(cm, cn, clo.t / 2)]
    tr = [(20.0, 103.5), (20.0, 152.5)]
    return dict(oa=oa, ea=ea, sa=sa, ra=ra, br=br, tr=tr, clo_face=(add(cm, cn, clo.t / 2), cn),
                unit=(ne_end, sw_end))


def write_erv(m: Model, doc, sheet_of):
    r = erv_routes(m)
    v = plan_base(m)
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    v.poly(gen_cmu.band(m, 'S2', s0, s1, it.n0, it.n1), fill='#dfe9f7', stroke='#123',
           sw=1.4)
    v.text(m.pt('S2', (s0 + s1) / 2, (it.n0 + it.n1) / 2), 'ERV', size=PX8 + 3,
           weight='bold', fill='#123', dy=5,
           rot=gen_cmu.upright(m.geo['S2']['h']))
    duct(v, r['oa'], 6, C_OA, 'OA 6" (insul.)', 0.35)
    duct(v, r['ea'], 6, C_EA, 'EA 6" (insul.)', 0.5)
    duct(v, r['sa'], 6, C_SA, 'SA 6"', 0.3, side=-1)
    duct(v, r['ra'], 6, C_RA, 'RA 6" (bath exhaust)', 0.3)
    duct(v, r['br'], 4, C_SA, 'SA 4" + damper', 0.25)
    duct(v, r['tr'], 6, C_TR, 'PASSIVE 6"', 0.5, dash=True, side=-1)
    # terminals
    for k, col, tag in (('ERV-IN', C_OA, 'OA HOOD'), ('ERV-OUT', C_EA, 'EA HOOD')):
        o = next(x for x in m.openings if x.id == k)
        sm = sum(m.op_s[k]) / 2
        p = m.pt(o.run, sm, -(d.INSUL_T + d.STUCCO_T))
        nrm = tuple(-c for c in m.geo[o.run]['n'])
        register(v, p, nrm, col, tag, w=9, dep=4, tag_off=12)
    register(v, (127.5, 99.75), (-1, 0), C_SA, 'S-1 OFFICE', w=6, dep=3)
    register(v, (214.0, 107.75 + 3.25), (0, 1), C_RA, 'E-1 HALF BATH', w=8, dep=3, tag_off=16)
    register(v, (214.0, 107.75 - 3.25), (0, -1), C_RA, 'E-2 MASTER BATH', w=8, dep=3,
             tag_off=10)
    p, n = r['clo_face']
    register(v, p, n, C_SA, 'S-2 BEDROOM', w=8, dep=3, tag_off=12)
    register(v, (20.0, 103.5), (0, -1), C_TR, 'T-1', w=10, dep=3)
    register(v, (20.0, 106.75 + 3.25), (0, 1), C_TR, '', w=10, dep=3)
    register(v, (20.0, 146.0), (0, -1), C_TR, '', w=10, dep=3)
    register(v, (20.0, 152.5), (0, 1), C_TR, 'T-2', w=10, dep=3)
    # separation check, OA hood to EA hood
    pi = m.pt('E', sum(m.op_s['ERV-IN']) / 2, 0)
    po = m.pt('S2', sum(m.op_s['ERV-OUT']) / 2, 0)
    sep = math.dist(pi, po)
    v.pline([pi, po], stroke='#555', sw=0.8, extra='stroke-dasharray="3 4"')
    v.text(((pi[0] + po[0]) / 2 + 26, (pi[1] + po[1]) / 2 - 18), f'{fmt_fi(sep)} OA-EA',
           size=PX8, fill='#555', rot=gen_cmu.upright(math.degrees(
               math.atan2(po[1] - pi[1], po[0] - pi[0]))))
    sh = new_sheet(doc, fields('M-101', sheet_of, 'MECHANICAL: ERV DUCTING',
                               'Supply, bath exhaust, outdoor air, transfer'), notes=[
        ('LEGEND', ['green OA: outdoor air to the ERV; brown EA: ERV exhaust out; '
                    'blue SA: supply to rooms; red RA: bath exhaust to the ERV; '
                    'purple dashed: passive transfer duct (no fan).',
                    'S-# supply register, E-# exhaust grille, T-# transfer grille.']),
        ('AIRFLOW', [
            'Continuous 40 cfm: E-1 + E-2 20 cfm each (FBC-R M1505.4.4: 20 cfm '
            'continuous per bath); S-1 office 20, S-2 bedroom 20 (balancing damper '
            'on the S-2 branch). Whole-house ventilation >= 30 cfm (M1505.4.3) met.',
            'Boost to 100 cfm on bath switches / timer (ERV controller).']),
        ('ROUTING', [
            'Ducts high, in a plywood soffit (bottom >= 7\'-6" AFF) along the bath / '
            'bedroom wall and the master bath N wall; no roof-panel penetrations.',
            'E-1 and E-2: one boot through the master bath / half bath wall (P-MB-N '
            'N leg) with a grille each side.',
            'SA to the office through the half bath ceiling soffit to S-1 on the '
            'P-HALL-E sliver (office NE corner).',
            'OA and EA ducts insulated with a vapor retarder (they carry outdoor '
            'air); hoods with backdraft dampers and 1/2" screens.']),
        ('TERMINATIONS', [
            f'EA hood {fmt_fi(sep)} from the OA hood (>= 10\'-0", FBC-R M1504.3); '
            '>= 3\'-0" from operable windows / doors and the property line.',
            'ERV-OUT moved to the first S2 block centre SW of midpoint that clears 10\'-0".']),
        ('DOORS', ['Half bath door: louvered or with a door grille (>= 30 sq in net) '
                   'for exhaust make-up air. Master bath barn door: surface sliding, '
                   'inherently vented at its edges.']),
        ('ERV MOUNTING', ['Closet, hung from the roof panel splines or set on a '
                          'wall-mounted shelf bracket; access panel hinged at the rear '
                          '(S2 side), opening toward the closet doors. See NOTES.md.'])])
    place_plan(sh, v, extra_bottom=130 * U)
    dr = sh['draw']
    overflow_box(sh['pen'], sh, fitz.Rect(dr.x0 + 200 * U, dr.y1 - 128 * U,
                                          dr.x1 - 8 * U, dr.y1 - 8 * U))
    return sh


# ==========================================================================
# M-102 mini-split
# ==========================================================================
ODU = dict(x0=150.0, y0=4.0, w=13.0, l=33.0)     # outdoor unit footprint (notch)


def write_minisplit(m: Model, doc, sheet_of):
    v = plan_base(m, kinds=BASE_FIX + ('ms',))
    o = ODU
    box = [(o['x0'], o['y0']), (o['x0'] + o['w'], o['y0']),
           (o['x0'] + o['w'], o['y0'] + o['l']), (o['x0'], o['y0'] + o['l'])]
    v.poly([(o['x0'] - 3, o['y0'] - 3), (o['x0'] + o['w'] + 3, o['y0'] - 3),
            (o['x0'] + o['w'] + 3, o['y0'] + o['l'] + 3), (o['x0'] - 3, o['y0'] + o['l'] + 3)],
           fill='#f0f0f0', stroke='#777', sw=0.8, extra='stroke-dasharray="4 3"')
    v.poly(box, fill='#cfe7ea', stroke=C_LS, sw=1.6)
    v.text((o['x0'] + o['w'] / 2, o['y0'] + o['l'] / 2), 'ODU', size=PX8 + 2, weight='bold',
           fill=C_LS, rot=90, dy=5)
    # clear zone in front (east)
    v.poly([(o['x0'] + o['w'] + 3, o['y0']), (o['x0'] + o['w'] + 27, o['y0']),
            (o['x0'] + o['w'] + 27, o['y0'] + o['l']), (o['x0'] + o['w'] + 3, o['y0'] + o['l'])],
           fill='none', stroke=C_LS, sw=0.8, extra='stroke-dasharray="3 3"')
    v.text((o['x0'] + o['w'] + 15, o['y0'] + o['l'] / 2), '24" CLEAR', size=PX8, fill=C_LS,
           rot=90, dy=4)
    lv = gf.part_by_id('P-LV-BR')
    c, u = gf.part_at(lv, 22.8)
    nb = gf.side_normal(u, 'R')
    head_br = add(c, nb, lv.t / 2 + 1)
    off = gf.part_by_id('P-OFF-N')
    co, uo = gf.part_at(off, 60)
    head_of = add(co, gf.side_normal(uo, 'R'), off.t / 2 + 1)
    ls1 = [(o['x0'], o['y0'] + o['l'] - 4), (140, 36), (140, 84), (124, 84),
           (124, 99), head_of]
    ls2 = [(o['x0'] + o['w'], o['y0'] + o['l'] - 2), (192, 40), (192, 84), (192, 100),
           (222, 140), (236, 140), head_br]
    duct(v, ls1, 2.5, C_LS, f'LS-1 office ~{pline_len(ls1) / 12:.0f} ft', 0.62, side=-1)
    duct(v, ls2, 3.5, C_LS, f'LS-2/3 ~{pline_len(ls2) / 12:.0f} ft', 0.30, side=-1)
    v.text(add(head_br, nb, 34), 'BR + LIV heads', size=PX8, fill=C_LS, dy=4)
    v.text(add(head_br, nb, 42), '(back to back)', size=PX8, fill=C_LS, dy=4)
    v.text(add(head_of, gf.side_normal(uo, 'R'), 15), 'OFFICE head', size=PX8, fill=C_LS, dy=4)
    receptacle(v, m.pt('OE', 42, -(d.INSUL_T + d.STUCCO_T)), (1, 0), 'DISC + GFCI', kind='240')
    sh = new_sheet(doc, fields('M-102', sheet_of, 'MECHANICAL: MINI-SPLIT',
                               'Heads, line sets, outdoor unit'), notes=[
        ('SYSTEM', [
            'One multi-zone heat-pump outdoor unit (ODU), three wall heads: '
            'living + bedroom (back to back over the bedroom door, P-LV-BR) and office '
            '(P-OFF-N). Size by Manual J / S (est. 1.5-2 ton total).',
            'ODU in the S part of the notch against the office E wall, on a pad '
            'or wall brackets, 6"-12" off the stucco, 24" clear in front; under the '
            'notch roof (keep discharge clear); clear of the D2 swing and the '
            'outdoor shower.']),
        ('LINE SETS', [
            'LS-1 up the OE wall, through it above D2, along the office N wall to '
            'the head. LS-2 / LS-3 up the notch, through NT into the half bath '
            'soffit, through P-HB-E to the heads. Insulated, in sealed sleeves; '
            'UV-protected line-hide outside.',
            'Lengths and lifts within the ODU maker\'s limits (typ. 82 ft per head).']),
        ('CONDENSATE', [
            'Office head: gravity in the P-OFF-N wall to the washer box (combination '
            'washer / condensate box, indirect via air gap).',
            'Living / bedroom heads: gravity with the line set to daylight in the '
            'notch (splash block), or a mini pump. Not into a dry stack or an '
            'untrapped / unprimed drain (cmu/NOTES.md).']),
        ('ELECTRICAL', ['240 V ODU circuit, disconnect within sight (NEC 440.14) and '
                        'a GFCI service receptacle within 25 ft (210.63) on OE. '
                        'NEC 2023 210.8(F): GFCI for the outdoor unit circuit unless '
                        'amended locally.'])])
    place_plan(sh, v)
    return sh


# ==========================================================================
# E-101 power + alarms
# ==========================================================================
MEP_RECEPT = [   # (where, tag, kind): first-pass receptacle layout
    (('run', 'S', 30), 'AFCI', ''), (('run', 'S', 106), 'AFCI', ''),
    (('run', 'W', 88), 'AFCI', ''), (('run', 'OE', 74), 'AFCI', ''),
    (('part', 'P-OFF-N', 104, 'R'), 'AFCI', ''),
    (('run', 'W', 128), 'DRYER 30A GFCI', '240'),
    (('part', 'P-HALL-E', 32, 'L'), 'WASHER GFCI', ''),
    (('part', 'P-HALL-E', 22, 'R'), 'GFCI', ''),
    (('run', 'W', 168), 'REF', ''), (('run', 'W', 192), 'GFCI', ''),
    (('run', 'W', 199.5), 'DW GFCI', ''),
    (('run', 'W', 261), 'RANGE 50A GFCI', '240'),
    (('run', 'W', 288), 'GFCI', ''), (('run', 'W', 312), 'GFCI', ''),
    (('run', 'N', 8), 'GFCI', ''),
    (('part', 'P-KIT-S', 100, 'L'), 'GFCI', ''), (('part', 'P-KIT-S', 140, 'L'), 'GFCI', ''),
    (('part', 'P-KIT-S', 212, 'L'), 'AFCI', ''),
    (('run', 'N', 148), 'AFCI', ''), (('run', 'B', 8), 'AFCI', ''),
    (('run', 'E', 105), 'AFCI', ''), (('part', 'P-LV-BR', 120, 'L'), 'AFCI', ''),
    (('part', 'P-LV-BR', 47, 'R'), 'AFCI', ''), (('part', 'P-LV-BR', 134, 'R'), 'AFCI', ''),
    (('run', 'E', 160), 'AFCI', ''), (('run', 'E', 262), 'AFCI', ''),
    (('part', 'P-MB-N', 78, 'L'), 'AFCI', ''),
    (('run', 'S2', 64), 'ERV', ''),
    (('run', 'BD', 74), 'GFCI', ''),
    (('ext', 'N', 152 - 6, 3), 'GFCI WR (front)', ''),
    (('ext', 'OE', 8, 3), 'GFCI WR (rear)', ''),
    (('ext', 'OE', 64, 3), 'ODU DISC + GFCI', '240'),
    (('part', 'P-WH', 16, 'L'), 'WH 30A (hardwired)', '240'),
]
MEP_ALARMS = [((309.1, 131.3), 'S'), ((246.0, 186.0), 'S/CO'), ((68.0, 62.0), 'S')]
PANEL_S = 153.3 - d.DAYBED_W - 15          # P-LV-BR, living face (A700 position)


def circuits():
    return [
        ('1-3', 'Range (or hardwire)', '240 V', '50 A 2P', 'GFCI'),
        ('5-7', 'Water heater', '240 V', '30 A 2P', 'disconnect'),
        ('9-11', 'Dryer', '240 V', '30 A 2P', 'GFCI (laundry)'),
        ('13-15', 'Mini-split ODU', '240 V', 'per maker', 'disc. + GFCI'),
        ('2', 'Kitchen ctr A', '120 V', '20 A', 'DF GFCI/AFCI'),
        ('4', 'Kitchen ctr B + W1', '120 V', '20 A', 'DF GFCI/AFCI'),
        ('6', 'Refrigerator', '120 V', '20 A', 'DF GFCI/AFCI'),
        ('8', 'Dishwasher / disposal', '120 V', '20 A', 'DF GFCI/AFCI'),
        ('10', 'Laundry (washer)', '120 V', '20 A', 'DF GFCI/AFCI'),
        ('12', 'Bathrooms (both)', '120 V', '20 A', 'GFCI'),
        ('14', 'Living + office receptacles', '120 V', '20 A', 'AFCI'),
        ('16', 'Bedroom + closet receptacles', '120 V', '20 A', 'AFCI'),
        ('17', 'Lighting + smoke alarms', '120 V', '15 A', 'AFCI'),
        ('18', 'ERV', '120 V', '15 A', 'AFCI'),
        ('19', 'Outdoor receptacles', '120 V', '20 A', 'GFCI, WR covers'),
    ]


def write_electrical(m: Model, doc, sheet_of):
    v = plan_base(m)
    for spec, tag, kind in MEP_RECEPT:
        p, n = where(m, spec)
        receptacle(v, p, n, tag, kind=kind)
    for p, tag in MEP_ALARMS:
        alarm(v, p, tag)
    # panel
    lv = gf.part_by_id('P-LV-BR')
    c, u = gf.part_at(lv, PANEL_S)
    nl = gf.side_normal(u, 'L')
    f0 = add(c, nl, lv.t / 2)
    q = [add(f0, u, -7.25), add(f0, u, 7.25), add(add(f0, u, 7.25), nl, -3.75),
         add(add(f0, u, -7.25), nl, -3.75)]
    v.poly(q, fill='#333', stroke='#000', sw=1)
    cl = [add(f0, u, -15), add(f0, u, 15), add(add(f0, u, 15), nl, 36), add(add(f0, u, -15), nl, 36)]
    v.poly(cl, fill='none', stroke=C_EL, sw=0.8, extra='stroke-dasharray="4 3"')
    v.text(add(f0, nl, 24), 'PANEL', size=PX8 + 2, fill=C_EL, weight='bold', dy=4,
           rot=gen_cmu.upright(math.degrees(math.atan2(u[1], u[0]))))
    v.text(add(f0, nl, 31), '30 x 36 clear', size=PX8, fill=C_EL, dy=4,
           rot=gen_cmu.upright(math.degrees(math.atan2(u[1], u[0]))))
    rows = circuits()
    sh = new_sheet(doc, fields('E-101', sheet_of, 'ELECTRICAL: POWER + ALARMS',
                               'Panel, receptacles, GFCI / AFCI, smoke / CO'), notes=[
        ('LEGEND', ['Circle with two bars: duplex receptacle (tag: protection / use); '
                    'triangle: 240 V outlet or connection. S: smoke alarm; S/CO: '
                    'combination smoke / CO alarm. Black box: panel, dashed 30" x 36" '
                    'working space (NEC 110.26).']),
        ('ALARMS', [
            'Smoke alarms in the bedroom and outside it (living, near the bedroom '
            'door) (FBC-R R314.3); office recommended (could serve as a bedroom). '
            'Hardwired, battery backup, interconnected (R314.4, R314.6); '
            'photoelectric, >= 10 ft from the range, >= 3 ft from bath doors and '
            'supply registers.',
            'CO alarm: not required when all-electric with no attached garage '
            '(R315, F.S. 553.885); the S/CO combination unit is voluntary. Required '
            'if any fuel-burning appliance is added.']),
        ('PROTECTION (NEC 2023)', [
            'GFCI: bathrooms, all kitchen receptacles incl. 240 V (210.8(A)), laundry, '
            'outdoors, dishwasher (210.8(D)), outdoor HVAC (210.8(F)).',
            'AFCI: all 120 V 15 / 20 A outlets in habitable rooms, closets, laundry '
            '(210.12); dual-function breakers where both apply.',
            'Receptacles: 210.52(A) 6 ft rule on walls >= 2 ft; counters 210.52(C); '
            'one front and one rear outdoor receptacle (210.52(E)); bath on a 20 A '
            'circuit (210.11(C)(3)).',
            'Tamper-resistant receptacles throughout (406.12).']),
        ('SERVICE', ['Feeder from the main house service or a separate service, by '
                     'load calculation (NEC 220.82); 100 A, 24-space panel assumed. '
                     'Panel in the 2x6 living / bedroom bearing wall (one stud bay; '
                     'header not needed for a 14-1/2" box).',
                     'Lighting and switching: next pass (R303.8 / 210.70).'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    band = 215 * U                       # bottom band: panel schedule + service notes
    k = place_plan(sh, v, extra_bottom=band - 6 * U)
    g = 8 * U
    cols = ('CKT', 'LOAD', 'V', 'BREAKER', 'PROTECTION')
    tw = sum(max(pen.width(str(r[i]), 'tbb' if r is cols else 'tb', 8 * U)
                 for r in [cols] + rows) + 8 * U for i in range(len(cols)))
    w, h = table_block(pen, dr.x1 - g - tw, dr.y1 - band, 'PANEL SCHEDULE (first pass)',
                       cols, rows, size=8)
    assert h <= band - g, ('panel schedule too tall', h, band)
    overflow_box(pen, sh, fitz.Rect(dr.x0 + 150 * U, dr.y1 - band, dr.x1 - 2 * g - tw,
                                    dr.y1 - g))
    return sh
