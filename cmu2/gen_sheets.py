"""Added ANSI C sheets (Dec 19): G-001 cover, A-501 curbless shower, A-502
grab-bar blocking, A-601 window / door schedule, M-101 ERV ducting, M-102
mini-split, E-101 power, E-102 lighting, E-103 alarms + data.  Each writer appends one page to a
PyMuPDF document; titleblock.write_set calls them in sheet order.

First-pass MEP layouts: symbol positions are listed in this file (MEP_*),
not design.py, because they are proposals for the trades to refine, not
geometry the rest of the model depends on."""
import datetime
import math
import re

import fitz

import design as d
import gen_cmu2
import gen_furnish as gf
from cmu2_model import Model, add, fmt_fi, fmt_in
from titleblock import (BLACK, DRAWN_BY, MIN_PT, PLAN_K, PLAN_RATIO, PLAN_SCALE, U, add_links, body_svg, limewash_links, link_words,
                        new_sheet, notes_block, place_svg, scale_bar, scale_label, scale_name, source, svg_links,
                        table_block)

S = gen_cmu2.S
TODAY = datetime.date.today().isoformat()
PX8 = MIN_PT * U / (PLAN_K / S)          # plan px for 8 pt printed on 11x17

C_SA, C_RA, C_OA, C_EA, C_TR = '#1f6fd1', '#c0392b', '#2e8b57', '#8e5a2b', '#7d3cb5'
C_EL, C_LS, C_ALM = '#a0306a', '#0d7a8a', '#d14d00'
C_DATA = '#3f51b5'                              # data / low voltage (E-103, C-101)


def fields(no, of, title, sub, scale=PLAN_SCALE, revs=None, file='cmu2/gen_sheets.py'):
    return dict(sheet_title=title, sheet_sub=sub, sheet_no=no, sheet_of=of,
                date=TODAY, scale=scale, drawn=DRAWN_BY, file=file,
                source=source(),
                revisions=revs or [('A', TODAY, 'First issue')])


# one line each on the sheet of every trade that needs it (sheet review R11 to R14)
HOLE_RULES = ('Never drill the tie beam, a lintel or a grouted cell (S-301, S-302).',
              'Seal every hole in an outside wall to the air barrier (G-003).')
TO_BLOCK = 'fasten to the block, never to the EIFS (A-301).'
PLYWOOD_LATER = 'The owner\'s 1/2" plywood goes on after the rough inspections (G-002): set {} for it.'


def north_arrow(page, pen, dr, k=None, at=None):
    x, y = at or (dr.x0 + 12 * U, dr.y1 - 12 * U)
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    if k:
        scale_bar(pen, x, y, k, 10)


def overflow_box(pen, sh, rect, cols=1):
    if sh['overflow']:
        rest = notes_block(pen, rect, sh['overflow'], cols=cols)
        assert not rest, rest
        sh['overflow'] = []


def corner_note(sh, title, lines, y=None, w=150, h=130):
    """A short note at the right edge of the drawing area, at its top or from page y."""
    dr = sh['draw']
    y = dr.y0 + 8 * U if y is None else y
    rest = notes_block(sh['pen'], fitz.Rect(dr.x1 - w * U, y, dr.x1 - 6 * U, y + h * U), [(title, list(lines))])
    assert not rest, rest


# ==========================================================================
# plan bases and symbols (plan inches, gen_cmu2.Svg px)
# ==========================================================================
BASE_FIX = ('counter', 'worktable', 'shelving', 'ref', 'dw', 'sink1', 'sink2', 'range', 'washer', 'dryer', 'lav',
            'toilet', 'shower', 'wh', 'cab')


def plan_base(m: Model, kinds=BASE_FIX, labels=True, label_at=None, ratio=PLAN_RATIO):
    """Quiet plan for overlays: walls one grey, partitions, doors, the
    fixed fixtures (no furniture), small grey room names.  label_at: room
    name (or the SHOWER fixture's label) -> (x, y[, heading]) replacing its
    FURNISHED_LABELS / ROOMS / fixture position here.  ratio: the scale it will be
    placed at."""
    v = gen_cmu2.Svg(m, min_px=PX8 * ratio / PLAN_RATIO + 0.01)
    gen_cmu2.draw_plan_body(v, m, 1, clean=True, rooms=False, op_labels=False,
                           lintel_tags=False, run_labels=False, arc_labels=False,
                           one_fill='#e4e4e4', erv=False, item_text=False,
                           roof=False, drop_items=('hose bibb',))
    v.out = v.out[:v.deco_from]
    for fx in sorted(d.FIXTURES, key=gf.fixture_order):
        if fx['kind'] in kinds:
            at = {'SHOWER': (236, 68.5), **(label_at or {})}.get(fx.get('label'))      # clear of the shower pipe
            gf.draw_fixture(v, m, dict(fx, label_at=at) if at else fx)
    for ds in d.DOOR_SWINGS:
        gf.draw_door(v, ds)
    if labels:
        lab = dict(getattr(d, 'FURNISHED_LABELS', {}), **(label_at or {}))
        for r in d.ROOMS:
            lb = lab.get(r.name, (r.x, r.y))
            rot = gen_cmu2.upright(lb[2] if len(lb) > 2 else (r.axis if r.rot else 0.0))
            v.text(lb[:2], r.name, size=15, fill='#9a9a9a', weight='bold', rot=rot, dy=5)
    v.deco_from = len(v.out)
    return v


def door_lite(o, r0, r1):
    """(s0, s1, z0, z1) of the glass in a block-wall door, centred in its rough
    opening r0..r1, z above the floor; None: a solid slab."""
    g = d.DOOR_LITE.get(o.id)
    return g and ((r0 + r1 - g['w']) / 2, (r0 + r1 + g['w']) / 2, g['z'], g['z'] + g['h'])


def elev_hinge_right(o):
    """A-601 unit elevation (seen from outside): is the door's hinge jamb on
    the right?  The run's start jamb is on your right (the clockwise walk
    runs to your left), so 'start' hinges draw right."""
    return o.hinge_end() == 'start'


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
    if spec[0] == 'ext':                          # outside the EIFS face
        env = d.INSUL_T + d.EIFS_T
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
               weight='bold', rot=gen_cmu2.upright(h), dy=4)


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


def callout(v, p, q, txt, col='#333', anchor='start', size=None):
    """Leader from p (a dot on the thing) to q, the text beyond q (plan in.)."""
    v.pline([p, q], stroke=col, sw=0.7)
    v.add(f'<circle cx="{v.X(p[0]):.2f}" cy="{v.Y(p[1]):.2f}" r="1.6" fill="{col}"/>')
    dx = 1.5 if anchor == 'start' else (-1.5 if anchor == 'end' else 0.0)
    lines = txt.split('\n')
    sz = size or PX8
    for i, ln in enumerate(lines):
        v.text((q[0] + dx, q[1]), ln, size=sz, fill=col, anchor=anchor, weight='bold',
               dy=sz * 0.35 + i * sz * 1.15, halo=True)


def receptacle(v, p, n, tag='', col=C_EL, kind='duplex', toff=13.5, half='', sm=False):
    """Duplex receptacle symbol on the wall face at p, its tag toff along n
    (negative: behind the wall, with a leader).  half = switch letter: a
    split receptacle, its outer half (filled) on that wall switch.  sm: a surface box."""
    c = add(p, n, 4.0)
    r = 3.2 * S
    x, y = v.X(c[0]), v.Y(c[1])
    v.add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="#fff" '
          f'stroke="{col}" stroke-width="1.2"/>')
    u = (n[1], -n[0])
    if half:
        v.poly([add(add(c, u, 3.2 * math.cos(math.pi * i / 12)), n,
                    3.2 * math.sin(math.pi * i / 12)) for i in range(13)],
               fill=col, stroke='none', extra='fill-opacity="0.45"')
        tag = f'{tag}/{half}' if tag else half
    if kind == '2g':                                # 2-gang: two duplexes
        tag = f'{tag} 2G'
    if sm:
        tag = f'{tag} SM'
    for sg in (-1, 1):                              # the two prongs
        a = add(add(c, u, -2.4), n, sg * 1.0)
        b = add(add(c, u, 2.4), n, sg * 1.0)
        v.pline([a, b], stroke=col, sw=1.0)
    if kind == '240':
        v.poly([add(c, n, 3.2), add(add(c, n, 6.5), u, -2.5), add(add(c, n, 6.5), u, 2.5)],
               fill=col, stroke='none')
    v.pline([p, add(p, n, 0.8)], stroke=col, sw=1.0)
    if tag:
        if toff > 20:
            v.pline([add(p, n, 7.5), add(p, n, toff - 5)], stroke=col, sw=0.5)
        v.text(add(p, n, toff), tag, size=PX8, fill=col, dy=4, halo=True)


def alarm_r(tag):
    """Plan radius (in.) of an alarm circle that holds its tag at 8 pt."""
    return max(6.5, (0.68 * len(tag) * PX8 / 2 + 2.5) / S)


def alarm(v, p, tag, col=C_ALM):
    x, y = v.X(p[0]), v.Y(p[1])
    v.add(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{alarm_r(tag) * S:.2f}" fill="#fff" '
          f'stroke="{col}" stroke-width="1.6"/>')
    v.text(p, tag, size=PX8, fill=col, weight='bold', dy=PX8 * 0.35)


def _src_page(svg, k):
    """The SVG as a one-page PDF (fonts floored as place_svg does)."""
    import re
    from svgdash import undash
    floor = MIN_PT * U / k + 1e-3
    svg = re.sub(r'font-size="([\d.]+)"',
                 lambda mm: f'font-size="{max(float(mm.group(1)), floor):.3f}"', svg)
    src = fitz.open('pdf', fitz.open('svg', undash(svg).encode('utf-8')).convert_to_pdf())
    src.fix_links = svg_links(svg)
    return src


def ink_box(pg):
    """Bounding box of what is actually drawn on a page: vector paths and
    text (glyph boxes), not the SVG's estimated extent."""
    r = fitz.Rect()
    for dw in pg.get_drawings():
        r |= dw['rect']
    for b in pg.get_text('dict')['blocks']:
        r |= fitz.Rect(b['bbox'])
    return r & pg.rect


def plan_ink(v, k=None):
    """(source PDF, ink box in its units, k) for a plan drawing."""
    k = k or PLAN_K / S
    src = _src_page(body_svg(v.out), k)
    return src, ink_box(src[0]), k


def place_ink(page, src, ink, k, rect, halign='center', valign='center'):
    """Place the inked part of src (scale k) in rect, centred on its ink."""
    pw, ph = ink.width * k, ink.height * k
    x0 = rect.x0 + (rect.width - pw) / 2 if halign == 'center' else rect.x0
    y0 = {'center': rect.y0 + (rect.height - ph) / 2, 'top': rect.y0,
          'bottom': rect.y1 - ph}[valign]
    r = fitz.Rect(x0, y0, x0 + pw, y0 + ph)
    page.show_pdf_page(r, src, 0, clip=ink)
    add_links(page, src.fix_links, r, k, origin=(ink.x0, ink.y0))
    return r


def place_plan(sh, v, extra_bottom=0.0, rect=None, valign='center', arrow_at=None):
    """The plan at PLAN_RATIO, centred in the drawing area (less extra_bottom) on
    its inked extent, so the white space is even on both sides."""
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 6 * U
    src, ink, k = plan_ink(v)
    rect = rect or fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x1 - g, dr.y1 - g - extra_bottom)
    sh['plan_rect'] = place_ink(page, src, ink, k, rect, valign=valign)
    north_arrow(page, pen, dr, S * k, at=arrow_at)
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
    add_links(page, svg_links(svg), r, k)
    if out is not None:
        out['rect'] = r
    return k


def table_h(n_rows, size=8):
    """Height of a titleblock.table_block with a head line and n_rows rows."""
    return size * U + 6 * U + (n_rows + 1) * size * U * 1.5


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
        self.tick = 0.5 * 24 / Q                   # dimension tick, half length (in.)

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

    def dim(self, a, b, off, txt, col='#0b5d3b', at='mid'):
        """Dimension a -> b offset by vector off (inches), text above (at='mid')
        or beyond its start, in line (at='start': horizontal dims only)."""
        pa, pb = add(a, off), add(b, off)
        L = math.hypot(*off) or 1.0
        o = (off[0] / L, off[1] / L)
        for r, q in ((a, pa), (b, pb)):
            self.line([add(r, o, 0.4), add(q, o, 0.8)], stroke=col, sw=0.6)
        self.line([pa, pb], stroke=col, sw=0.8)
        dd = math.dist(pa, pb) or 1.0
        u = ((pb[0] - pa[0]) / dd, (pb[1] - pa[1]) / dd)
        t = gen_cmu2.tick(u, self.tick)
        for c in (pa, pb):
            self.line([(c[0] - t[0], c[1] - t[1]), (c[0] + t[0], c[1] + t[1])], stroke=col, sw=1.0)
        h = math.degrees(math.atan2(u[1], u[0]))
        if h > 90.01 or h < -89.99:
            h += 180
        nrm = (-math.sin(math.radians(h)), math.cos(math.radians(h)))
        if at == 'start':
            q = add(pa, u, -1.2 * self.fs(8) / 8 * 8 / self.Q)
            self.text((q[0], q[1] - 0.35 * self.fs(8) / self.Q), txt, 8, anchor='end',
                      fill=col, weight='bold')
            return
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


def place_det(sh, det, rect, title, note='', align='center', title_x=None,
              halign='center', title_dy=0.0):
    """A detail in rect with its title under it (title_dy: moved down from there), then the
    scale it is drawn at and the note; a note 'Not to scale' stands alone."""
    page, pen = sh['page'], sh['pen']
    r = fitz.Rect(rect.x0, rect.y0, rect.x1, rect.y1 - 26 * U)
    out = {}
    place_svg(page, det.svg(), r, k=det.k, align=align, out=out, halign=halign)
    pr = out['rect']
    y = pr.y1 + 14 * U + title_dy
    tx = pr.x0 if title_x is None else max(pr.x0, title_x)
    pen.text((tx, y), title, 10, 'tbb')
    pen.text((tx, y + 12 * U), note if note == 'Not to scale' else scale_label(det.ratio, note), 8)
    return pr


# ==========================================================================
# G-001 cover
# ==========================================================================
SHEETS = [                                            # (no, title) in set order
    ('G-001', 'Cover sheet: project data, code basis, sheet index'),
    ('G-002', 'Work by the owner: plywood, purchases, what is put off'),
    ('G-003', 'Energy code: the R-20 route, air tests, the R-39 roof'),
    ('G-004', 'Checks, samples, papers to send, abbreviations'),
    ('C-101', 'Site plan: parcel, setbacks, building placement'),
    ('C-102', 'Tree plan: trees, root circles, distances'),
    ('S-001', 'Structural notes: assumptions, bar schedule, EOR questions'),
    ('S-101', 'Foundation plan: slab, entry and notch slabs, termite treatment'),
    ('S-102', 'Foundation steel and keep-out zones'),
    ('S-201', 'Roof framing: rafters, spans, roof layers'),
    ('S-301', 'Wall steel and keep-out zones: W, N, B walls'),
    ('S-302', 'Wall steel and keep-out zones: E, S, notch walls'),
    ('S-501', 'Steel details: foundation and masonry'),
    ('S-502', 'Steel details: roof, beams, bearing wall'),
    ('A-101', 'Floor plan: rooms, dimensions, window and door marks'),
    ('A-102', 'Masonry plan: block layout, courses 1 and 2'),
    ('A-103', 'Roof plan'),
    ('A-104', 'Door plan: opening widths and positions, barn door track'),
    ('A-105', 'Coves, ledges and soffits: plan, sections, sizes'),
    ('A-106', 'Framing plan: stud walls, sound insulation, fireblocking'),
    ('A-201', 'Elevations: north and south'),
    ('A-202', 'Elevations: east and west, and at the notch'),
    ('A-301', 'Wall section: slab, block wall, tie beam, roof edge'),
    ('A-302', 'Exterior details: window W1 and its counter, gutter'),
    ('A-303', 'Flashing: windows, doors, pipes, roof edges'),
    ('A-401', 'Bath elevations: blocking for later grab bars, shower tile'),
    ('A-402', 'Laundry: washer, dryer, dryer duct, clearances'),
    ('A-403', 'Walls with every trade: stud bays, living room wall cove'),
    ('A-404', 'Kitchen elevations: fixtures, outlets, heights'),
    ('A-501', 'Curbless shower: polished concrete floor, liner, trench drain'),
    ('A-601', 'Window and door schedule'),
    ('A-602', 'Finish schedule: rooms, paints; floor joints and polish'),
    ('A-603', 'Fixture and appliance schedule'),
    ('P-101', 'Plumbing: water supply, cold / hot, hot-water recirculation'),
    ('P-102', 'Plumbing: drain, waste + vent, cleanouts, building sewer'),
    ('P-103', 'Plumbing: shower piping elevations, hose bibb/rinse station'),
    ('P-104', 'Plumbing: under the slab, positions and levels'),
    ('M-101', 'Mechanical: ERV ducting'),
    ('M-102', 'Mechanical: mini-splits, line sets'),
    ('M-103', 'Mechanical: water heater, its panel, kitchen W wall'),
    ('E-101', 'Electrical: panel, receptacles, GFCI / AFCI'),
    ('E-102', 'Electrical: lighting, switching'),
    ('E-103', 'Electrical: smoke / CO alarms, data'),
]
# The City takes one PDF per folder (New Building - 1 & 2 Family Checklist, April 21, 2026):
# titleblock.write_parts cuts the set into these, by the sheet number's letter.  Every
# numbered sheet is in exactly one.  Only the structural one has to be sealed.
PARTS = [('architectural', 'GAPME'), ('structural', 'S'), ('site', 'C')]
SUPPLEMENTS = [('X-1', 'Reference: furnished plan'),            # unnumbered, in their own PDF (titleblock.write_reference)
               ('X-2', 'Reference: corner stake tape distances'),
               ('X-3', 'Reference: notch, future screen wall (S elevation)'),
               ('X-4', 'Reference: clearance circles, 5\'-0" and 3\'-0"'),
               ('X-5', 'Reference: roof water pipe to the bamboo grove, later'),
               ('X-6', 'Reference: heat pump water heater and its ducts, later'),
               ('X-7', 'Reference: LED strips, later'),
               ('X-8', 'Reference: panel seal, window motors, closet doors, later'),
               ('X-9', 'Reference: proposed septic layout, by gravity'),
               ('X-10', 'Reference: septic alternate, tank at the office wall'),
               ('X-11', 'Reference: shower option, ceiling head, N wall valve')]


def code_summary(m: Model):
    """[(item, value)]: the building code summary the City's checklist wants on the cover.
    The occupant load counts the floor inside the outside walls (gross floor area, FBC-B
    chapter 2); the volume is that floor up to the sloped ceiling, which lies in the plane of
    the tie beam's top (Model.tie_top), so it is the area times the height over its centroid."""
    from gen_elev import roof_outline
    inside, total = m.outline_area(m.t) / 144, m.outline_area(-(d.INSUL_T + d.EIFS_T)) / 144
    ring = gen_cmu2.offset_outline(m, m.t)
    cr = [(a[0] * b[1] - b[0] * a[1], a, b) for a, b in zip(ring, ring[1:] + ring[:1])]
    A2 = sum(c for c, _a, _b in cr)
    assert abs(abs(A2) / 288 - inside) < 0.5, (A2 / 288, inside)
    c = [sum(k * (a[i] + b[i]) for k, a, b in cr) / (3 * A2) for i in (0, 1)]
    volume = inside * m.tie_top(c) / 12
    r = roof_outline(m)
    roof = abs(sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(r, r[1:] + r[:1]))) / 288
    return [
        ('Code', 'FBC 9th Ed. (2026), Residential. FBC-B: Building'),
        ('Occupancy group', 'R-3, one-family dwelling (FBC-B 310)'),
        ('Occupant load', f'{inside:.0f} SF / 200 = {math.ceil(inside / 200)} people (FBC-B 1004.5)'),
        ('Construction type', 'V-B, no sprinklers (FBC-B 602)'),
        ('Floor live load', '40 psf, bedroom 30 psf (FBC-R R301.5)'),
        ('Enclosed area', f'{total:.1f} SF, to the outside of the walls'),
        ('Unenclosed area', f'{roof - total:.1f} SF under the roof: eaves, outside doors'),
        ('Conditioned space', f'{inside:.1f} SF, all of the inside; {round(volume, -1):,.0f} cu ft'),
        ('Roof ventilation', 'none: unvented, foam on the deck (R806.5)'),
        ('Fixed lighting', '100% high-efficacy, 45 lm/W min. (E-102)')]


KEY_RATIO = 96                    # cover key plan (true scale)
# key plan room names along a wall: MASTER BATH along the bath / bedroom wall
# (60 deg off plan E), BEDROOM and CLOSET along S2 (30 deg)
KEY_LABELS = {'MASTER BATH': (257.0, 52.0, -60.0, 30),
              'BEDROOM': (309.1, 131.3, 30.0, 34), 'CLOSET': (378.35, 43.64, 30.0, 34)}


def write_cover(m: Model, doc, sheet_of):
    from gen_elev import roof_extremes
    from gen_site import true_north
    hi, lo = roof_extremes(m)
    areas = dict(gen_cmu2.areas(m))
    a_eifs = next(v for k, v in areas.items() if k.startswith('TOTAL'))
    a_block = next(v for k, v in areas.items() if k.startswith('to exterior block'))
    sh = new_sheet(doc, fields('G-001', sheet_of, 'COVER SHEET',
                               'Project data, code basis, sheet index',
                               scale=scale_name(KEY_RATIO)),
                   notes=[
        ('GENERAL NOTES', [
            '1. PRIVATE SINGLE-FAMILY ADU: accessibility is voluntary. '
            'Not a public accommodation or covered multifamily dwelling: ADA '
            'Title III, 36 CFR 1191 and FBC-Accessibility do not apply; grab-bar '
            'blocking, the curbless shower and wide doors are owner options.',
            '2. Fire department access: the same as to the primary residence (C-101).',
            '3. The engineer of record (EOR) confirms all structure (S-001).',
            '4. Dimensions: feet and inches; positions from K19, the SW corner of the block (S-101). Room dimensions '
            'finish face to finish face (bare block, 1/2" plywood on studs). Inside walls are '
            'called P-...: their names are on A-104.',
            '5. Interior floors: polished, sealed concrete slab throughout (no '
            'tile), including the curbless shower (A-501).',
            '6. First pass: nothing here is signed or sealed. Items marked EOR, AHJ, '
            'TBD or "confirm" are open.',
            '7. BY THE OWNER: inside plywood, wood finish, some appliances: G-002. Finishes: A-602.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    x0, y0 = dr.x0 + 30 * U, dr.y0 + 27 * U
    pen.text((x0, y0), 'ACCESSORY DWELLING UNIT: CMU2', 26, 'tbb')
    pen.text((x0, y0 + 26 * U), 'Cost-down version. Concrete block (CMU) + cast-in-place concrete, one story', 14, 'tb')
    pen.text((x0, y0 + 46 * U), '11910 Hood Landing Rd., Jacksonville, FL 32258', 14, 'tb')
    pen.line((x0, y0 + 56 * U), (dr.x1 - 30 * U, y0 + 56 * U), 1.0)
    colw = (dr.width - 60 * U - 2 * 18 * U) / 3
    cx = [x0 + i * (colw + 18 * U) for i in range(3)]
    top = y0 + 67 * U
    hi_txt = hi[2] if isinstance(hi[2], str) else ''
    data = [('PROJECT DATA', [
        'Scope: new detached one-story accessory dwelling unit (ADU) on a lot '
        'with an existing single-family residence.',
        'Use: one-family dwelling accessory use; FBC-Residential. Construction: '
        '8" CMU + CIP concrete walls, wood rafter roof.',
        'Zoning: RR-Acre, City of Jacksonville. ADU size authority: Reasonable '
        'Accommodation RA-26-01 (approved 2026-06-10): up to 950 SF; personal to '
        'the applicants, does not run with the land (Ord. 656.112(f)). Withdrawn '
        'variance #6962 is replaced by RA-26-01.',
        f'Floor area: {a_eifs:.1f} SF, to the outside of the walls (EIFS). '
        f'To the exterior block face: {a_block:.1f} SF. One story.',
        f'Roof: 2:12 monoslope; high point {hi_txt}, above the finished floor.',
        'Utilities: all-electric (no fuel-burning appliances, no attached garage).']),
        ('CODE BASIS', [
        'Florida Building Code, 9th Edition (2026): Residential, Energy '
        'Conservation, Plumbing, Mechanical. ASCE 7-22 wind loads.',
        'National Electrical Code 2023 (NFPA 70), as adopted with the FBC 9th Ed.',
        'Florida Fire Prevention Code, 9th Edition (2026).',
        'Fire sprinklers: not required (one- and two-family dwellings, Florida).',
        'Accessibility: FBC-Accessibility / ADA not applicable (General Note 1).',
        'For the City, in three PDFs: architectural (G, A, P, M, E), structural (S), site (C).']),
        ('DESIGN CRITERIA', [
        f'Finished floor (FF): {d.FF_GRADE:g}" above finished grade. Slabs at the outside doors D1 and D2-OE: S-101.',
        'Wind speed, exposure, loads and soil bearing: S-001 only, set by the EOR.',
        'Glazing and outside doors: impact rated, whatever the wind-borne debris region (A-601).',
        'Energy: zone 2A, prescriptive route: G-003.']),
        ('SCALE AND NORTH, ALL SHEETS', [
        'The scales are true on 22 x 17 paper. On 11 x 17 the sheets print at 64.7%: use the scale bars.',
        f'Plan north is sheet up. True north is about {round(true_north(m)):g} degrees clockwise of it, by the survey\'s arrow (C-101).']),
        ('APPLIANCES AND FIXTURES', [
        'All of them in this set are examples of choices that work. The contractor may propose equivalents that meet the '
        'same specifications. EVERY REPLACEMENT NEEDS THE OWNER\'S APPROVAL BEFORE IT IS ORDERED OR BUILT FOR.'])]
    ybot = top
    for i, secs in enumerate((data[:1], data[1:2], data[2:])):
        o = {}
        rest = notes_block(pen, fitz.Rect(cx[i], top, cx[i] + colw, top + 330 * U), secs,
                           size=8.5, out=o)
        assert not rest, rest
        ybot = max(ybot, o['y'])
    # sheet index under the text columns, left; key plan right
    yi = ybot + 3 * U
    rows = [(n, t, str(i + 1)) for i, (n, t) in enumerate(SHEETS)]
    wi, hi = table_block(pen, x0, yi, 'SHEET INDEX', ('SHEET', 'TITLE', 'NO.'), rows, size=8,
                         spacing=1.07)
    assert yi + hi < sh['draw'].y1 - 4 * U, ('sheet index runs off the sheet', yi + hi, sh['draw'].y1 - 4 * U)
    v = gen_cmu2.Svg(m)
    gen_cmu2.draw_plan_body(v, m, 1, clean=True, rooms=False, op_labels=False,
                           lintel_tags=False, run_labels=False, arc_labels=False,
                           one_fill='#bdbdbd', erv=False, item_text=False)
    els = v.out[:v.deco_from]
    for r in d.ROOMS:
        if r.name.startswith('('):
            continue
        x, y, h, size = r.x, r.y, 0.0, 34
        if r.name in KEY_LABELS:                 # (x, y, heading along a wall, px)
            x, y, h, size = KEY_LABELS[r.name]
        rot = gen_cmu2.upright(h) if h else 0.0
        X, Y = v.X(x), v.Y(y)
        tr = f' transform="rotate({rot:.2f} {X:.1f} {Y:.1f})"' if rot else ''
        els.append(f'<text x="{X:.1f}" y="{Y + size * 0.35:.1f}" font-size="{size}" '
                   f'text-anchor="middle" fill="#555" font-weight="bold"{tr}>{r.name}</text>')
    kp = 72.0 / KEY_RATIO                     # page pt per real inch
    kr = fitz.Rect(x0 + wi + 6 * U, yi, dr.x1 - 12 * U, dr.y1 - 44 * U)
    src = _src_page(body_svg(els), kp / S)
    pr = place_ink(page, src, ink_box(src[0]), kp / S, kr, valign='top')
    assert pr.width <= kr.width + 0.5 and pr.height <= kr.height + 0.5, ('key plan', pr, kr)
    assert x0 + wi < pr.x0, ('sheet index runs into the key plan', x0 + wi, pr.x0)
    # its title and scale in the empty corner NE of the building
    xr = dr.x1 - 30 * U
    pen.text((xr, pr.y0 + 12 * U), 'KEY PLAN', 9, 'tbb', align='right')
    pen.text((xr, pr.y0 + 24 * U), 'plan north up', 8, align='right')
    scale_bar(pen, xr - 120 * kp, pr.y0 + 48 * U, kp, 10)
    # code summary under it, its foot level with the sheet index or lower
    rows = code_summary(m)
    size, sp = 8, 1.28
    h = (size + 2 + 4) * U + (len(rows) + 1) * size * sp * U
    ys = max(yi + hi - h, pr.y1 + 14 * U)
    assert ys + h < dr.y1 - 4 * U, ('code summary runs off the sheet', ys + h, dr.y1)
    w, _h = table_block(pen, pr.x0, ys, 'BUILDING CODE SUMMARY', ('ITEM', 'THIS BUILDING'), rows, size=size,
                        width=xr - pr.x0, spacing=sp)
    assert w <= xr - pr.x0 + 0.5, ('code summary too wide', w, xr - pr.x0)
    return sh


# ==========================================================================
# A-601 window / door schedule
# ==========================================================================
WINDOWS = {   # mark: (location, type / operation, notes)
    'W3-OW': ('Office, W wall', 'Casement', 'opens'),
    'W3-K': ('Kitchen, W (sink)', 'Awning', 'opens; over the sink'),
    'W1': ('Kitchen, N (counter)', 'Double slider, pass-thru',
           'both sashes slide, so either side opens; white vinyl; NO INSECT SCREEN; stands on the '
           f'granite counter (top {fmt_in(d.W1_CTR["top"])} AFF), CENTERED in the wall, not at its face: A-302; a '
           'sash within 24" of D1: SAFETY GLAZING in both (R308.4.2)'),
    'W2-BR': ('Bedroom, E wall', 'Twin casement, EGRESS',
              'each sash >= 5.7 SF net clear, >= 20" W, >= 24" H; sill 24" AFF; '
              'its insect screens come out by hand without tools'),
    'W2-LV': ('Living, E wall', 'Fixed, single lite',
              'one impact lite for the whole RO (~28 SF), no mullions; '
              'heavy (~250 lb): glass lifter / 3-person set'),
    'W3-MB': ('Master bath, BD wall', 'Casement, obscure laminated',
              'SAFETY GLAZING: within 60" of the shower (R308.4.5)'),
    'HW1': ('Kitchen, N wall, high', 'Awning, hand crank', 'tie beam is the lintel'),
    'HW2': ('Living, N wall, high', 'Awning, hand crank', 'tie beam is the lintel'),
    'HW3': ('Living, N wall, high', 'Awning, hand crank', 'tie beam is the lintel'),
    'RW1': ('Living, NE bump, high', 'Fixed round (special)',
            '24" round form in a poured infill, 3 courses high, cast with the tie '
            'beam, which carries it (S-301; EOR)'),
    'D1': ('Living, N: ENTRY', 'FG prehung, 42" slab, LH in',
           'cast jambs; 18" poured pier to W1; hinges on the E pour; '
           'low threshold; solid slab, no glass'),
    'D2-OE': ('Office, E to notch', 'FG prehung, 30" slab, RH out',
              f'3/4 LITE: fixed impact SAFETY GLASS (R308.4.1), about {d.DOOR_LITE["D2-OE"]["w"]:g}" x {d.DOOR_LITE["D2-OE"]["h"]:g}"'),
}


def window_glyph(typ, Q, line, text=None):
    """Operation marks for a window, seen from outside, in any drawing:
    Q(fx, fz) -> point, fx 0..1 left to right across the frame, fz 0..1 sill
    to head; line(pts, kind) with kind 'mull' (frame / mullion), 'meet'
    (sliding interlock), 'swing' (dashed: apex on the hinge side) or 'arrow';
    text(pt, s) for the F (fixed) marks.  Single casements hinge on the
    left as seen from outside (hand to be confirmed at order)."""
    t = typ.lower()
    sw = lambda pts: line([Q(*p) for p in pts], 'swing')
    if 'twin' in t:                                # two casements, hinged outboard
        line([Q(0.5, 0), Q(0.5, 1)], 'mull')
        sw([(0.5, 0), (0.0, 0.5), (0.5, 1)])
        sw([(0.5, 0), (1.0, 0.5), (0.5, 1)])
    elif 'double slider' in t:                     # both sashes slide, each toward the other
        line([Q(0.5, 0), Q(0.5, 1)], 'meet')
        line([Q(0.15, 0.5), Q(0.4, 0.5)], 'arrow')
        line([Q(0.85, 0.5), Q(0.6, 0.5)], 'arrow')
    elif 'casement' in t:
        sw([(1, 0), (0, 0.5), (1, 1)])
    elif 'awning' in t:                            # hinged at the head
        sw([(0, 0), (0.5, 1), (1, 0)])
    elif 'slider' in t:
        line([Q(0.5, 0), Q(0.5, 1)], 'meet')
        line([Q(0.15, 0.5), Q(0.4, 0.5)], 'arrow')
    elif text:                                     # fixed
        text(Q(0.5, 0.5), 'F')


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
             'RW1', 'D1', 'D2-OE']
    ops = {o.id: o for o in m.openings}
    for k in order:
        o = ops[k]
        loc, typ, note = WINDOWS[k]
        j0, j1 = m.mo_s[k]                       # actual masonry opening
        r0, r1 = m.ro_s[k]
        sill = o.sill or 0.0
        head = m.frame_head(o)
        rw, rh = r1 - r0, head - sill
        mo = f'{fmt_fi(j1 - j0)} x {fmt_fi(rh)}'
        if o.kind == 'round':
            mo, ro, unit = '24" dia.', '24" dia.', '23-1/2" dia.'
        else:
            ro = f'{fmt_fi(rw)} x {fmt_fi(rh)}'
            uh = d.W1_WIN['h'] if k == 'W1' else rh - 0.5      # W1 stands on its counter
            unit = f'{fmt_fi(rw - 0.5)} x {fmt_fi(uh)}'
        li = lint.get(k, 'TB' if o.high else '')
        rows.append((k, loc, typ, mo, ro, unit, f'{sill:g}" / {head:g}"', li))
    return rows


def outside_door_spec():
    """D1's and D2-OE's approvals, on A-601."""
    e, o = d.ENTRY_DOOR, d.D2_DOOR
    return [
        ('ENTRY DOOR D1', [
            f'Basis: {e["name"]}, solid, impact, Florida approval {e["approval"]} ({e["rev"]}, 9th Ed. 2026, not HVHZ), or equal.',
            f'Inswing: +{e["dp"][0]} / -{e["dp"][1]} psf. Frame at most {fmt_in(e["frame"])} wide, shims at most '
            f'{fmt_in(e["shim"])}, screwed straight into the poured jambs.',
            'Lock and deadbolt from the approval\'s list only (Kwikset for full pressure).',
            'Paint of D1 and D2-OE: A-602.']),
        ('OFFICE DOOR D2-OE', [
            f'Basis: {o["name"]}, Florida approval {o["approval"]}, or equal. Supplier to confirm that the approval in force '
            f'covers a 30" outswing slab with this glass, set straight into grouted block.']),
    ]


def write_schedule(m: Model, doc, sheet_of):
    sh = new_sheet(doc, fields('A-601', sheet_of, 'WINDOW + DOOR SCHEDULE',
                               'Impact-rated units',
                               scale='As noted'),
                   notes=[
        ('PRODUCT BASIS', [
            'Windows (W1: A-302): Pella Impervia (fiberglass) impact / Hurricane Shield Series, '
            'or equal impact-rated units with a current Florida Product Approval '
            '(non-HVHZ) for the size, design pressure and DIRECT-TO-MASONRY '
            f'installation. At most U-{d.ENERGY["win_u"]:g}, average SHGC {d.ENERGY["win_shgc"]:g} (G-003).',
            'Doors: fiberglass prehung impact-rated doors with Florida Product '
            'Approval. D1: through its cast jambs into the grouted block '
            'behind; D2-OE: into its grouted jamb cells, approved WITH its glass (limits as the windows).',
            'DESIGN PRESSURE (DP) of each opening: the EOR fills in the DP column (ASCE 7-22 components '
            'and cladding); not by an mph label.']),
        ('INSTALLATION', [
            'Units sized to the masonry rough opening: unit = RO - 1/2" each way '
            '(1/4" shim / sealant joint). Field-measure ROs before ordering.',
            'Flangeless (block-frame) units, set with the frame flush to the '
            'exterior block face (W1: mid-wall); anchors through the frame into grouted cells or '
            'the CIP pours, per the approval\'s anchor schedule (type, embedment, '
            'edge distance, spacing). Grout the jamb cells at the anchor zones.',
            'Flashing, sill pan, seals, water test: A-303.',
            'The EIFS (A-301) forms a 2" deep reveal: foam edges wrapped in base coat and mesh, '
            'held 1/2" off the frame, backer rod + sealant bonded to the base coat, not the finish. '
            'Diagonal mesh at the corners; sills slope out with a drip. No anchor passes through the foam.',
            'No wood bucks.'])])
    assert not sh['overflow'], sh['overflow']
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    cols = ('MARK', 'LOCATION', 'TYPE / OPERATION', 'MO W x H', 'RO W x H',
            'UNIT', 'SILL / HEAD', 'LINTEL', 'DP')
    rows = schedule_rows(m)
    g = 8 * U
    w, h = table_block(pen, dr.x0 + g, dr.y0 + g, 'WINDOW + DOOR SCHEDULE', cols, [(*r, 'EOR') for r in rows],
                       size=8, width=dr.width - 2 * g)
    assert w <= dr.width - 2 * g + 0.5, ('schedule too wide', w, dr.width - 2 * g)
    # unit elevations at 1:48, seen from outside
    det = Det(48, Q=10)
    x, y0 = 0.0, 0.0
    ops = {o.id: o for o in m.openings}
    for k, *_r in rows:
        if k == 'HW1':                     # second row: high windows + doors
            x, y0 = 0.0, -124.0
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
            hinge_r = elev_hinge_right(o)
            hx = x + (W if hinge_r else 0)
            ox = x + (0 if hinge_r else W)
            lite = door_lite(o, 0.0, W)
            if lite:
                a, b, z0, z1 = lite
                det.rect(x + a, y0 + z0, x + b, y0 + z1, fill='#eef4fb', stroke='#000', sw=0.8)
                det.text((x + W / 2, y0 + (z0 + z1) / 2 - 2), 'F', 9, anchor='middle', fill='#555')
            det.line(P([(ox, 0), (hx, H / 2), (ox, H)]), stroke='#555', sw=0.6, extra=dash)
        elif o.kind != 'round':
            def ln(pts, kind):
                if kind == 'swing':
                    det.line(pts, stroke='#555', sw=0.6, extra=dash)
                elif kind == 'arrow':
                    det.line(pts, stroke='#555', sw=0.8)
                    (ax, ay), (bx_, by_) = pts
                    sg = 1 if bx_ > ax else -1
                    det.line([(bx_ - sg * 2, by_ + 1.2), (bx_, by_), (bx_ - sg * 2, by_ - 1.2)],
                             stroke='#555', sw=0.8)
                else:
                    det.line(pts, sw=1.4 if kind == 'meet' else 0.8)
            window_glyph(typ, lambda fx, fz: (x + W * fx, y0 + H * fz), ln,
                         lambda pt, t_: det.text((pt[0], pt[1] - 2), t_, 9, anchor='middle',
                                                 fill='#555'))
        det.text((x + W / 2, y0 - 10), k, 9, anchor='middle', weight='bold')
        det.text((x + W / 2, y0 - 20), fmt_fi(W), 8, anchor='middle')
        det.text((x + W / 2, y0 - 29), f'x {fmt_fi(H)}', 8, anchor='middle')
        x += max(W, 34) + 22
    rem = [f'{k}: {WINDOWS[k][2]}' for k, *_r in rows if not k.startswith('HW')]
    opens = [k for k in WINDOWS if k[0] in 'WH' and 'Fixed' not in WINDOWS[k][1] and k != 'W1']
    assert opens == ['W3-OW', 'W3-K', 'W2-BR', 'W3-MB', 'HW1', 'HW2', 'HW3'], opens
    rem.insert(0, f'INSECT SCREENS, inside, in the contract: on every window that opens ({", ".join(opens[:4])}, HW1 to HW3), '
                  'except W1')
    rem.insert(7, 'HW1-HW3: hand crank, pole eye, 10 ft pole; TB is the lintel. Use an operator that '
                  'can take a motor; no motors in the contract (E-102)')
    # a jamb whose only block is set flush with an inside corner face has no
    # head joint to take the 3/16" in alternate courses: that MO is narrower
    hw = {k: m.mo_s[k][1] - m.mo_s[k][0] for k, *_r in rows if k.startswith('HW')}
    narrow = [k for k in hw if hw[k] < max(hw.values()) - 1e-6]
    if narrow:
        rem.insert(8, f'{", ".join(narrow)}: MO {fmt_in(max(hw.values()) - min(hw.values()))} '
                      'narrower: the one block between the jamb and the inside corner is '
                      'set flush with the corner in alternate courses')
    rem.append('Interior doors: A-104. MO masonry opening; RO frame rough opening (inside any CIP jamb '
               'pour); UNIT = RO - 1/2"; TB tie beam; AFF above finished floor')
    ry = dr.y0 + g + h + 16 * U
    rest = notes_block(pen, fitz.Rect(dr.x0 + g, ry, dr.x1 - g, ry + 146 * U),
                       [('REMARKS', rem)], cols=2)
    assert not rest, rest
    r = fitz.Rect(dr.x0 + g, ry + 152 * U, dr.x1 - g, dr.y1 - 40 * U)
    out = {}
    place_svg(page, det.svg(), r, k=det.k, align='top', out=out, halign='left')
    pen.text((r.x0, out['rect'].y1 + 16 * U),
             'UNIT ELEVATIONS, seen from outside', 10, 'tbb')
    pen.text((r.x0, out['rect'].y1 + 28 * U), scale_label(48) + '. Frame RO; dashed: hinge side of '
             'the operating sash / leaf', 8)
    rest = notes_block(pen, fitz.Rect(dr.x0 + 0.66 * dr.width, out['rect'].y0, dr.x1 - g, dr.y1 - 6 * U), outside_door_spec())
    assert not rest, rest
    assert link_words(page, [re.escape(d.ENTRY_DOOR['approval'])], d.ENTRY_DOOR['url'], underline=True)
    return sh


def wh_panel_facts():
    """The access opening in P-WH (plan x), the heater's front and the 30" x 30"
    working space in front of it: dict of plan inches."""
    p = gf.part_by_id('P-WH')
    wh = next(f for f in d.FIXTURES if f['kind'] == 'wh')
    cx, front = wh['at'][1], wh['at'][2] - wh['d'] / 2
    x0, x1 = (p.pts[0][0] + s for s in p.panel)
    sx = min(max(cx, x0 + d.WH_SPACE / 2), x1 - d.WH_SPACE / 2)    # space centre, in the opening
    # panel: outer layer over the furring and header, inner layer 1/4" inside the opening
    e = d.INT_SKIM + 0.125
    outer, inner = (d.W_IN + e, d.WH_E_IN - e), (x0 + 0.25, x1 - 0.25)
    H = d.WH_PANEL_H
    lb_now = 1.5 * (outer[1] - outer[0]) * (H + 0.5) / 144
    lb = (1.5 * (outer[1] - outer[0]) * (H + 0.5) + 2.5 * (inner[1] - inner[0]) * (H - 0.75)) / 144
    back = p.pts[0][1] - p.t / 2 + 2 * d.PLY_T + d.WH_MLV_T
    later = d.WH_AT[1] - d.WH_LATER['d'] / 2            # front of the heat pump heater to come
    assert later - back >= d.WH_FRONT_MIN, (later, back)
    return dict(open=(x0, x1), front=front, later=later, lb_now=lb_now, cx=cx, heater=wh, outer=outer, inner=inner,
                back=back, lb=lb,
                y=(p.pts[0][1] - p.t / 2, p.pts[0][1] + p.t / 2),
                space=(sx - d.WH_SPACE / 2, front - d.WH_SPACE, sx + d.WH_SPACE / 2, front),
                range_n=d.KIT_RANGE_S + d.RANGE['w'] / 2)


def wh_panel_det(m: Model):
    """Det (M-103): P-WH from the kitchen with the panel off, and right of it the plan with
    the working space, W at left in both."""
    f = wh_panel_facts()
    det = Det(24, Q=10)
    X0, X1 = d.W_IN, d.WH_E_IN                        # block faces
    (a, b), H = f['open'], d.WH_PANEL_H
    WOOD, EDGE, dash = '#f3e3c3', '#8e5a2b', 'stroke-dasharray="6 4"'
    tx = X1 + 13.0
    # elevation, z up from 0
    Z = 98.0
    det.rect(X0 - 7.625, -3, X1 + 7.625, 0, fill='#d9d9d9', stroke='#555', sw=0.6)     # slab
    for x0, x1 in ((X0 - 7.625, X0), (X1, X1 + 7.625)):
        det.rect(x0, 0, x1, Z, fill='#e4e4e4', stroke='#555', sw=0.6)
    for x0, x1 in ((X0, a), (b, X1)):
        det.rect(x0, 0, x1, H, fill=WOOD, stroke=EDGE, sw=0.8)
    det.rect(X0, H, X1, H + 1.5, fill=WOOD, stroke=EDGE, sw=0.8)
    for x in (X0, (X0 + X1) / 2 - 0.75, X1 - 1.5):
        det.rect(x, H + 1.5, x + 1.5, Z, fill=WOOD, stroke=EDGE, sw=0.6)
    e = d.INT_SKIM + 0.125
    det.rect(X0 + e, 0.25, X1 - e, H + 0.75, stroke='#a05a00', sw=1.4, extra=dash)
    det.dim((a, 0), (b, 0), (0, 28), fin(b - a))
    det.text(((a + b) / 2, 22), 'clear opening', 8, anchor='middle', fill='#0b5d3b')
    det.dim((X0, 0), (X0, H), (-11, 0), fmt_fi(H))
    for p, z, lines in (
            ((X1 - 3, 92), 97, ['pipes (P-101) and two', 'covered openings: above', 'the header (N wall view)']),
            ((30, H + 0.75), 80, ['2x6 header, flat']),
            ((X1 - e, 66), 71, ['panel (dashed), kitchen', f'side only: one 1/2" ply-', f'wood sheet, {5 * round(f["lb_now"] / 5):g} lb, screwed',
                                '12" o.c., not glued or', 'caulked, two pulls. Leave', 'the space behind it empty']),
            (((b + X1) / 2, 38), 38, ['furring each side: 2x6', '(1-1/2" x 5-1/2") flat,', 'anchored to bare CMU']),
            ((b - 5, 0), 16, ['NO SILL PLATE: slab and', 'floor finish run through', 'level'])):
        det.leader(p, (tx, z), lines[0])
        for i, t_ in enumerate(lines[1:]):
            det.text((tx + 1.0, z - 4.6 * (i + 1) - 1.2), t_, 8, fill='#333')
    det.text((X0 - 7.6, Z + 3), 'FROM THE KITCHEN, PANEL OFF', 8, weight='bold')
    # plan, right of the elevation
    top = 361.0                    # cut just past the heater
    o, dx = Z - top, 122.0
    X0, X1, a, b, tx = (q + dx for q in (X0, X1, a, b, tx))
    f = dict(f, cx=f['cx'] + dx)
    Y = lambda y: y + o
    w0, w1 = f['y']
    r1 = f['range_n']
    lo = r1 - 5.0
    det.rect(X0 - 7.625, Y(lo), X0, Y(top), fill='#e4e4e4', stroke='#555', sw=0.6)
    det.poly([(X1, Y(w0 + d.INT_SKIM)), (X1 + 7.625, Y(w0 + d.INT_SKIM)), (X1 + 7.625, Y(top)), (X1, Y(top))],
             fill='#e4e4e4', stroke='#555', sw=0.6)
    for x0, x1 in ((X0, a), (b, X1)):
        det.rect(x0, Y(w0 + d.PLY_T), x1, Y(w1 - d.PLY_T), fill=WOOD, stroke=EDGE, sw=0.8)
    det.rect(X0 + e, Y(w0), X1 - e, Y(w0 + d.PLY_T), fill='#d9b779', stroke='#a05a00', sw=0.6)
    det.rect(X0 + 0.25, Y(lo), X0 + 0.25 + d.RANGE['d'], Y(r1), fill='#fff', stroke='#555', sw=0.9)
    det.text((X0 + 13, Y(lo + 1.2)), 'RANGE', 8, anchor='middle', fill='#555')
    for q in ((X0, lo, X0 + d.INT_SKIM, w0), (X1, w0, X1 + 7.625, w0 + d.INT_SKIM)) if d.INT_SKIM else ():
        det.rect(q[0], Y(q[1]), q[2], Y(q[3]), fill='#999', stroke='#555', sw=0.4)
    sx0, sy0, sx1, sy1 = f['space']
    sx0, sx1 = sx0 + dx, sx1 + dx
    det.rect(sx0, Y(sy0), sx1, Y(sy1), fill='#e8f3ea', stroke='#2e7d32', sw=1.2, extra=dash)
    det.rect(X0 + e, Y(w0), X1 - e, Y(w0 + d.PLY_T), fill='none', stroke='#a05a00', sw=1.0, extra=dash)
    R = f['heater']['w'] / 2
    cy = f['front'] + R
    det.poly([(f['cx'] + R * math.cos(math.pi * i / 24), Y(cy + R * math.sin(math.pi * i / 24)))
              for i in range(48)], fill='#fff', stroke='#000', sw=1.0)
    det.text((f['cx'], Y(cy) - 1.5), f'WH {fin(2 * R)}', 8, anchor='middle')
    det.text(((sx0 + sx1) / 2, Y(sy0 + 9)), f'{d.WH_SPACE:g}" x {d.WH_SPACE:g}"', 8, anchor='middle', weight='bold', fill='#2e7d32')
    det.text(((sx0 + sx1) / 2, Y(sy0 + 4.2)), 'working space', 8, anchor='middle', fill='#2e7d32')
    det.dim((X0, Y(r1)), (X0, Y(f['front'])), (-11, 0), fin(f['front'] - r1))
    for p, z, lines in (
            ((f['cx'] + 6, Y(f['front'] + 1.8)), 97.0, ['heater: electric,', 'OWNER-SUPPLIED; its', 'covers face the kitchen']),
            ((X1, Y(332)), 80.0, ['disconnect flush in the', 'block (E-101)']),
            ((X1 - 6, Y(w0 + 0.25)), 69.0, ['panel, off for service:', 'face flush with the', 'finished N wall. Behind', 'it ALL UNFINISHED:', 'bare CMU']),
            ((sx1, Y(311)), 43.0, ['level floor, 30" deep from', "the heater's front; the SS", 'table stands here (not', 'fixed) and is lifted out',
                                   'first. AHJ TO ACCEPT the', 'space through the opening'])):
        det.leader(p, (tx, z), lines[0])
        for i, t_ in enumerate(lines[1:]):
            det.text((tx + 1.0, z - 4.6 * (i + 1) - 1.2), t_, 8, fill='#333')
    det.text((X0 - 7.6, Y(top) + 3), 'PLAN', 8, weight='bold')
    return det


def wh_panel_seal_det(m: Model):
    """Det, 1:4 (X-8, later): the P-WH panel's layers and gaskets.  A: plan cut at the W jamb
    (the header is the same), kitchen side down; B: the joint between its two
    pieces, C: at the floor, upright cuts with the kitchen side left."""
    f = wh_panel_facts()
    det = Det(4, Q=60)
    P, V, J = d.PLY_T, d.WH_MLV_T, d.WH_JAMB
    PLY, WOOD, EDGE, DARK, GREY, GAS = '#e3c48b', '#f3e3c3', '#8e5a2b', '#444', '#e4e4e4', '#1565c0'
    t2, t3 = P + V, 2 * P + V                         # back of the vinyl, of the inner layer
    layer = lambda *q, col=PLY: det.rect(*q, fill=col, stroke=EDGE if col == PLY else 'none', sw=0.9)
    seal = lambda *q: det.rect(*q, fill=GAS, stroke='none')

    def screw(a, b):
        det.line([a, b], sw=1.6)
        u = 0.16
        n = (0, u) if a[1] == b[1] else (u, 0)
        det.line([(a[0] - n[0], a[1] - n[1]), (a[0] + n[0], a[1] + n[1])], sw=3.0)

    def notes(rows, x):
        for p, y, lines in rows:
            det.leader(p, (x, y), lines[0])
            for i, t_ in enumerate(lines[1:]):
                det.text((x + 0.17, y - 0.74 * (i + 1) - 0.21), t_, 8, fill='#333')
    # A: jamb, x from the block face, y from the kitchen face
    xe, top = 7.2, 6.9
    det.rect(-2.2, -1.0, 0, top, fill=GREY, stroke='none')
    det.line([(0, -1.0), (0, top)], stroke='#555', sw=1.0)
    if d.INT_SKIM:
        det.rect(0, -1.0, d.INT_SKIM, 0, fill='#999', stroke='none')
    det.rect(0, P, J, P + 5.5, fill=WOOD, stroke=EDGE, sw=1.0)
    det.line([(J, P + 2.75), (-1.6, P + 2.75)], stroke='#555', sw=1.6)
    layer(d.INT_SKIM + 0.125, 0, xe, P)
    layer(J + 0.25, P, xe, t2, col=DARK)
    layer(J + 0.25, t2, xe, t3)
    seal(0.95, P, J - 0.05, P + 0.125)
    seal(J, P + 0.1, J + 0.25, t3)
    det.poly([(0, P), (0.24, P), (0, P - 0.24)], fill=GAS, stroke='none')
    det.poly([(0, P + 5.5), (0.3, P + 5.5), (0, P + 5.8)], fill=GAS, stroke='none')
    screw((0.72, -0.03), (0.72, 1.6))
    det.text((-2.2, top + 0.45), 'A  JAMB, from above (header alike)', 8, weight='bold')
    notes([((0.1, P + 5.6), 6.35, ['sealant, both edges of the 2x6']),
           ((-0.9, P + 2.75), 5.0, ['2x6 flat, anchored to the block']),
           ((J + 0.13, t3 - 0.1), 3.4, [f'foam strip; {fin(f["later"] - f["back"])} left to',
                                        f'the heater (GE: {d.WH_FRONT_MIN:g}")'])], 2.4)
    notes([((0.72, -0.05), -1.0, ['screws 8" o.c., finish washers']),
           ((1.2, P + 0.06), -1.85, ['1/8" x 1/2" closed-cell gasket, let in'])], 2.4)
    notes([((xe - 0.1, t2 + P / 2), 1.75, ['1/2" plywood']),
           ((xe - 0.1, P + V / 2), 0.85, ['vinyl, 1 lb/SF']),
           ((xe - 0.1, P / 2), -0.05, ['1/2" plywood'])], xe + 0.7)
    # B: the joint at height zj of the drawing
    ox, zj, lo, hi = 17.4, 1.9, -1.6, 5.9
    for a, b in ((zj + 0.03, hi), (lo, zj - 0.03)):
        layer(ox, a, ox + P, b)
    layer(ox + P, lo, ox + t2, zj, col=DARK)
    layer(ox + P, zj + 1.6, ox + t2, hi, col=DARK)
    layer(ox + t2, lo, ox + t3, zj + 1.5)
    layer(ox + t2, zj + 1.6, ox + t3, hi)
    seal(ox + P, zj + 0.15, ox + t2, zj + 1.35)
    screw((ox - 0.03, zj + 0.75), (ox + t3 - 0.05, zj + 0.75))
    det.text((ox - 0.8, top + 0.45), f'B  JOINT, {d.WH_PANEL_SPLIT:g}" AFF', 8, weight='bold')
    notes([((ox + P / 2, zj + 3.2), 5.4, ['upper piece:', 'off first']),
           ((ox + t2 - 0.05, zj + 1.1), 3.3, ['gasket, screws', '12" o.c.']),
           ((ox + P / 2, zj - 2.2), 0.6, ['lower piece'])], ox + 1.8)
    # C: at the floor
    ox = 26.6
    det.rect(ox - 1.2, -1.0, ox + 3.4, 0, fill='#d9d9d9', stroke='none')
    det.line([(ox - 1.2, 0), (ox + 3.4, 0)], stroke='#555', sw=1.0)
    layer(ox, 0.25, ox + P, 4.4)
    layer(ox + P, 0.25, ox + t2, 4.4, col=DARK)
    layer(ox + t2, 0.5, ox + t3, 4.4)
    c = (ox + t2 + 0.25, 0.25)
    det.poly([(c[0] + 0.3 * math.cos(math.pi * i / 12), c[1] + 0.25 * math.sin(math.pi * i / 12)) for i in range(24)],
             fill=GAS, stroke='none')
    det.text((ox - 1.2, top + 0.45), 'C  FLOOR', 8, weight='bold')
    notes([((c[0] + 0.1, 0.25), 2.6, ['bulb gasket on', 'the level floor'])], ox + 1.8)
    lb = 10 * round(f['lb'] / 10)
    for i, t_ in enumerate((f'About {lb} lb in all: two', 'pulls on each piece.')):
        det.text((ox + 1.9, 5.4 - 0.74 * i), t_, 8, fill='#333')
    return det


# ==========================================================================
# A-501 curbless shower
# ==========================================================================
TOP_T = 2.0                   # polished concrete topping over the liner (min.)
SHOWER_PITCH = 5 / 16        # in/ft: one plane, falling parallel to the bath /
                              # bedroom wall (FBC-P 421 1/4"-1/2"; 1/16" margin)
STRIP_PITCH = 0.125           # the 3" strip N of the trench falls to the grate
SLAB_T = 4.0
MB_STEP = 0.375               # bath floor below the bedroom at the barn door (owner, Dec 20)
MB_BEVEL = 2 * MB_STEP        # 1:2 bevel (ADA 303.3)
# subgrade under the recess edge: the slab bottom holds the recess depth for
# BOTTOM_SET past the edge line, then rises at 45 deg to the normal 4" bottom,
# so the slab is >= 4" thick around the re-entrant corner (a vertical step
# under the edge would leave a 2" neck) and the vapor retarder has no sharp
# corner to tear on
BOTTOM_SET = 4.0 * math.sqrt(2) - 4.0 + 0.5        # 2.16": 4" min. at the corner
# Shower outlet (and the 2" P-trap under it) 14-3/4" from the trench's W end:
# the trap hub stays FTG_CLEAR off the NE slab edge's inside face (at the W end
# it sat over the NE / NT corner).  The trench body falls to it from
# both ends; the grate still follows the floor plane (lowest at the W end).
# 14-3/4" also keeps the trap's 12" pit in the slab off the thickened edge.
SHOWER_OUTLET_IN = 14.75
TRAP_R = 1.5                                         # 2" PVC trap hub, half its OD


def shower_outlet():
    """Plan point of the shower trench outlet = the 2" P-trap inlet."""
    sh = next(f for f in d.FIXTURES if f['kind'] == 'shower')
    tx0, ty0, _tx1, ty1 = gf.trench_box(sh['trench'])
    return (tx0 + SHOWER_OUTLET_IN, (ty0 + ty1) / 2)


def choice_links(page, *keys):
    """The owner's page behind the name of each choice (d.KIT_FAUCET ...) on a sheet; each must be there."""
    for k in keys:
        q = getattr(d, k)
        assert link_words(page, [re.escape(q['name'])], q['url'], underline=True), (k, q['name'])


def shower_facts(m: Model):
    """Dec 20 layout: the edge runs from the barn door's N jamb to the block
    face, turned clockwise half way from square-to-leg-2 to plan E-W; the
    floor is one plane falling at SHOWER_PITCH square to the edge (toward
    plan N by W) to the trench, so the grate falls west to the outlet."""
    mb = gf.part_by_id('P-MB-N')
    A, B = mb.pts[2], mb.pts[3]
    L2 = math.dist(A, B)
    u = ((B[0] - A[0]) / L2, (B[1] - A[1]) / L2)
    pre = sum(math.dist(mb.pts[i], mb.pts[i + 1]) for i in range(2))
    d0, d1 = (s - pre for s in mb.doors[0])
    sh = next(f for f in d.FIXTURES if f['kind'] == 'shower')
    (w, e), _i, down = gf.shower_edge(m, sh)
    te = (e[0] - A[0]) * u[0] + (e[1] - A[1]) * u[1]
    tb = gf.trench_box(sh['trench'])
    yF = d.MB_Y - mb.t / 2

    def run(p):                               # horizontal run from the edge line
        return (p[0] - e[0]) * down[0] + (p[1] - e[1]) * down[1]

    def drop(p):
        return SHOWER_PITCH * run(p) / 12
    return dict(door=(d0, d1), edge_end=te, gap=d0 - te, trench=tb, pts=[w, e],
                ring=gf.shower_ring(m, sh, yF), run=run, drop=drop, down=down,
                grate=(drop((tb[0], tb[1])), drop((tb[2], tb[1]))), leg2=(A, B, u),
                yF=yF)


def write_shower(m: Model, doc, sheet_of):
    f = shower_facts(m)
    x0, y0, x1, y1 = f['trench']
    df = dwv_facts(m)
    arm = round(pline_len(df['routes']['br']['shower'][:3]))     # trap to V1
    gw, ge = f['grate']                       # grate below FF: W end, E end
    assert 0.25 < SHOWER_PITCH <= 0.5 and gw > ge > 0             # FBC-P 421
    assert abs(f['gap']) < 0.01, f['gap']          # edge flush with the barn door jamb
    sh = new_sheet(doc, fields('A-501', sheet_of, 'CURBLESS SHOWER',
                               'Polished concrete floor, liner, trench drain',
                               scale='As noted'), notes=[
        ('SHOWER FLOOR', [
            f'Polished, sealed concrete (no tile): a {fin(TOP_T)} min. topping over a '
            'PVC liner in a pre-sloped slab recess.',
            f'One plane falling {fin(SHOWER_PITCH)}/ft square to the edge line (FBC-P '
            '421 1/4"-1/2"/ft) from the edge to the trench. '
            f'The grate follows the floor: {fin(ge)} below bath FF at the E end, {fin(gw)} '
            'at the W end; the trench body falls to its outlet from both ends.',
            f'3" strip N of the trench falls {fin(STRIP_PITCH)} to the grate; a wall-flange '
            'trench tight to the N wall removes it.',
            'Edge line: from the barn door\'s N jamb, 15 deg off plan E-W, to the '
            'block face. '
            'Recess = the shower area N of it; sawcut + sealant joint on the line.',
            f'Bath floor: polished slab, {fin(MB_STEP)} below the house FF (detail 4), sloped '
            '1/8"/ft to the shower edge. Heights here are from that edge, "bath FF".',
            'Shower walls: tile, backer board and above the tile, A-401. Membrane up to the top of the tile, '
            'lapped over the liner.']),
        ('LINER (FBC-P 421)', [
            '40 mil PVC on the pre-slope to the weep holes; up the walls 3" (2"+ '
            'above FF), up the edge step to FF - 1/4". 24 h flood test before the '
            'topping. Curbless: no threshold to rise 2" above; the bath floor '
            'sloping back stands in for it (AHJ to accept).'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 20 * U
    rest = notes_block(pen, fitz.Rect(dr.x0 + dr.width * 0.53, dr.y0 + g, dr.x1 - g, dr.y0 + dr.height * 0.27), [
        ('OPEN SHOWER', [
            'No glass panel, no screen, no curb. The overhead head is mid-shower and sprays straight down; the hand shower is '
            'beside the valve (P-103). The whole barn door opening is outside the edge line.']),
        ('DRAIN', [
            f'Trench 3", 2" outlet {fin(SHOWER_OUTLET_IN)} from the W end, off the '
            'slab edge; clamp flange + weeps. 2" P-trap below the slab; its 1/2" primer '
            'tap takes the living / bedroom condensate (M-102).',
            f'Trap arm 1/4"/ft, about {fin(arm)} to V1, its vent (8\'-0" max), then the 3" main (P-102).',
            'Pressure-balance / thermostatic valve (FBC-P 412).'])], size=8.5)
    assert not rest, rest
    mb = gf.part_by_id('P-MB-N')
    A, B, u = f['leg2']
    nb = (u[1], -u[0])                        # bath side of leg 2
    yF = d.MB_Y - mb.t / 2                    # bath face of the master bath N wall

    def on_face(y):                           # leg 2 bath face at plan y
        q = add(A, nb, mb.t / 2)
        return (q[0] + (y - q[1]) * u[0] / u[1], y)

    # ---- (1) enlarged plan, 1:24
    v = plan_base(m, kinds=('shower', 'toilet', 'lav'), labels=False, ratio=24)
    v2 = gen_cmu2.Svg(m)
    pts = f['pts']
    ring = f['ring']                          # recess = shower area
    dn = f['down']
    nb = (dn[1], -dn[0])                      # along the edge, toward the jamb
    v2.poly(ring, fill='#fdf1d8', stroke='#b07800', sw=1.4, extra='stroke-dasharray="8 4"')
    # contours (dashed) every 1/2" of fall, inside the shower S of the trench
    w_, e_ = pts
    for zc in (0.5, 1.0):
        rc = zc * 12 / SHOWER_PITCH
        o = add(w_, dn, rc)
        segs, cur = [], []
        for i in range(0, 1201):
            q = add(o, nb, -40 + i * 0.1)
            if gen_cmu2.inside_ring(q, ring) and q[1] < y0 - 0.3:
                cur.append(q)
            elif cur:
                segs.append(cur)
                cur = []
        if cur:
            segs.append(cur)
        for sg in segs:
            if len(sg) > 20:
                v2.pline([sg[0], sg[-1]], stroke='#1f6fd1', sw=0.7,
                         extra='stroke-dasharray="3 3"')
        if segs:
            lg = max(segs, key=len)
            v2.text(lg[len(lg) // 2], f'-{fin(zc)}', size=8, fill='#1f6fd1',
                    anchor='middle', dy=-2)
    v2.poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], fill='#555', stroke='#000', sw=0.8)
    for fr in (0.55, 0.75, 0.9):              # fall arrows, parallel to the leg
        p0_ = add(w_, (e_[0] - w_[0], e_[1] - w_[1]), fr)
        p1_ = add(p0_, dn, (y0 - 5 - p0_[1]) / dn[1])
        tip = add(p0_, dn, (y0 - 1.5 - p0_[1]) / dn[1])
        v2.pline([add(p0_, dn, 2), p1_], stroke='#1f6fd1', sw=1.2)
        v2.poly([tip, add(add(tip, dn, -6), nb, 2), add(add(tip, dn, -6), nb, -2)],
                fill='#1f6fd1', stroke='none')
    oc = shower_outlet()                      # outlet, clear of the NE slab edge
    v2.pline([(x1 - 4, y1 + 1.2), (oc[0] + 4, y1 + 1.2)], stroke='#1f6fd1', sw=0.8)
    v2.poly([(oc[0] + 1, y1 + 1.2), (oc[0] + 5, y1 + 2.4), (oc[0] + 5, y1)], fill='#1f6fd1',
            stroke='none')                    # the trench body falls to the outlet
    v2.pline([(x0 + 1, y1 + 1.2), (oc[0] - 4, y1 + 1.2)], stroke='#1f6fd1', sw=0.8)
    v2.poly([(oc[0] - 1, y1 + 1.2), (oc[0] - 5, y1 + 2.4), (oc[0] - 5, y1)], fill='#1f6fd1',
            stroke='none')                    # ... from both ends
    for xa in (226, 244):                     # the strip N of the trench falls to it
        v2.pline([(xa, yF - 0.4), (xa, y1 + 0.6)], stroke='#1f6fd1', sw=1.0)
    v2.add(f'<circle cx="{v2.X(oc[0]):.1f}" cy="{v2.Y(oc[1]):.1f}" r="{1.6 * S:.1f}" '
           'fill="#fff" stroke="#c0392b" stroke-width="1.2"/>')
    v2.pline(df['routes']['br']['shower'], stroke='#c0392b', sw=1.2, extra='stroke-dasharray="5 3"')
    # section cut 2: through the outlet, parallel to the leg (true slope)
    up = (-dn[0], -dn[1])
    c_n = add(oc, dn, (yF - oc[1]) / dn[1])   # on the N wall face
    xe_cut = f['run'](c_n)                    # cut length to the edge line
    c_a, c_b = add(c_n, dn, -9), add(c_n, up, xe_cut + 8)
    v2.pline([c_a, c_b], stroke='#000', sw=1.0, extra='stroke-dasharray="14 4 3 4"')
    for q, k, anc in ((c_a, -4, 'end'), (c_b, 4, 'start')):   # c_a's left: clear of the contours
        v2.text(add(q, (1, 0), k), '2', size=12, weight='bold', anchor=anc, dy=4)
    els = v.out[:v.deco_from] + v2.out
    bx = (196, -40, 372, 124)
    k24 = (72 / 24) / S
    rp = fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x0 + dr.width * 0.50, dr.y0 + dr.height * 0.48)
    out = {}
    place_crop(page, crop_svg(els, v, *bx), rp, k24, align='top', out=out)
    pr = out['rect']
    T = lambda p: fitz.Point(pr.x0 + (v.X(p[0]) - v.X(bx[0])) * k24,
                             pr.y0 + (v.Y(p[1]) - v.Y(bx[3])) * k24)
    door_mid = add(A, u, (f['door'][0] + f['door'][1]) / 2)
    arr = add(add(w_, (e_[0] - w_[0], e_[1] - w_[1]), 0.75), dn, 20)
    for p, q, txt in (((x1 - 4, y1 - 1.5), (296, 118), f'trench 3", grate -{fin(ge)} (E end)'),
                      (oc, (296, 108),
                       f'2" outlet, grate -{fin(f["drop"]((oc[0], y0)))}'),   # S edge, as gw / ge
                      (add(w_, nb, 6), (296, 16), 'slab recess = shower area (dashed)'),
                      (arr, (296, 44), f'one plane, {fin(SHOWER_PITCH)}/ft fall'),
                      (pts[-1], (296, 72), 'edge: bath FF, from the jamb'),
                      (door_mid, (296, 58), 'barn door: 3/8" beveled step down (4)'),
                      (add(w_, nb, 30), (296, 30), 'contours: fall below FF (dashed)')):
        a_, b_ = T(p), T(q)
        page.draw_line(a_, b_, color=(0.25, 0.25, 0.25), width=0.5 * U)
        page.draw_circle(a_, 1.4 * U, color=(0.25, 0.25, 0.25), fill=(0.25, 0.25, 0.25))
        tw = pen.width(txt, 'tb', 8 * pen.u)         # white backing: clear of the plan lines
        page.draw_rect(fitz.Rect(b_.x + 1.5 * U, b_.y - 5.5 * U, b_.x + 4.5 * U + tw,
                                 b_.y + 5.5 * U), color=None, fill=(1, 1, 1))
        pen.text((b_.x + 3 * U, b_.y + 3 * U), txt, 8)
    pen.text((pr.x0, pr.y1 + 14 * U), '1  MASTER BATH: SHOWER PLAN', 10, 'tbb')
    pen.text((pr.x0, pr.y1 + 26 * U), scale_label(24, '; plan north up'), 8)

    # ---- (2) section along the fall at cut 2, 1:8, numbered callouts + key
    det = Det(8, Q=10)
    X = lambda y: (yF - y) / dn[1]            # along the cut from the N wall face
    tx0, tx1 = X(y1), X(y0)                   # trench N / S edges
    xe = xe_cut                               # shower edge (bath FF)
    xend = xe + 12
    zt = -SHOWER_PITCH * (xe - tx1) / 12      # grate top / topping at the trench

    def fin_z(x):                             # finished surface
        if x <= tx0:
            return zt + STRIP_PITCH * (1 - x / tx0)
        if x < tx1:
            return zt
        if x <= xe:
            return zt + (x - tx1) * SHOWER_PITCH / 12
        return 0.0
    xs = [0.0, tx0, tx1, xe]
    top = [(x, fin_z(x)) for x in xs]
    rec = [(x, z - TOP_T) for x, z in top]    # recess top (pre-slope) = liner
    zb = rec[1][1] - 2.75                     # trench body bottom
    # subgrade + vapor retarder
    det.rect(-8, min(r[1] for r in rec) - SLAB_T - 9, xend, -SLAB_T, fill='#efe6d2',
             stroke='none')
    step = -rec[3][1]                          # recess depth at the edge (= TOP_T)
    xb0, xb1 = xe + BOTTOM_SET, xe + BOTTOM_SET + step     # 45 deg rise
    under = [(x, z - SLAB_T) for x, z in rec] + [(xb0, rec[3][1] - SLAB_T),
                                                 (xb1, -SLAB_T), (xend, -SLAB_T)]
    det.line([(-8, -SLAB_T - 0.15)] + [(x, z - 0.15) for x, z in under], stroke='#3a6',
             sw=1.0, extra='stroke-dasharray="4 3"')
    # structural slab: full height past the edge, recessed + pre-sloped under the shower
    slab = ([(0, rec[0][1]), (tx0 - 1.5, rec[1][1]), (tx0 - 1.5, zb - 1.5),
             (tx1 + 1.5, zb - 1.5), (tx1 + 1.5, rec[2][1]), (xe, rec[3][1]),
             (xe, 0), (xend, 0)] + list(reversed(under)))
    det.poly(slab, fill='#d8d8d8', stroke='#000', sw=1.0)
    # topping (polished, sealed): strip + shower floor
    det.poly([(0, rec[0][1]), (0, top[0][1]), (tx0, top[1][1]), (tx0, rec[1][1])],
             fill='#c9c9c9', stroke='#555', sw=0.6)
    det.poly([(tx1, rec[2][1]), (tx1, top[2][1]), (xe, top[3][1]), (xe, rec[3][1])],
             fill='#c9c9c9', stroke='#555', sw=0.6)
    det.line([(0, top[0][1]), (tx0, top[1][1])], stroke='#000', sw=1.6)
    det.line([(tx1, top[2][1]), (xe, 0), (xend, 0)], stroke='#000', sw=1.6)
    # liner (red): up the wall, on the pre-slope into the drain flange, up the step
    det.line([(0.06, 3.0), (0.06, rec[0][1] + 0.06), (tx0 - 0.4, rec[1][1] + 0.06)],
             stroke='#c0392b', sw=1.8)
    det.line([(tx1 + 0.4, rec[2][1] + 0.06), (xe - 0.06, rec[3][1] + 0.06),
              (xe - 0.06, -0.25)], stroke='#c0392b', sw=1.8)
    # trench body + grate
    det.rect(tx0, zb, tx1, zt, fill='#9aa3ab', stroke='#000', sw=0.8)
    det.line([(tx0, zt), (tx1, zt)], stroke='#000', sw=2.0)
    for xx in (tx0 - 0.6, tx1 + 0.6):         # clamping flanges at the liner
        det.line([(xx - 0.6, rec[1][1] + 0.2), (xx + 0.6, rec[1][1] + 0.2)], sw=1.4)
    oc_x = (tx0 + tx1) / 2
    za = MB_STEP - df['arm'][1]               # the arm at the trap: level with the 3" main (P-102)
    assert zb - za > 1.5 + TRAP_R, ('no room for the trap under the trench', zb, za)
    det.line([(oc_x, zb), (oc_x, za - 2), (oc_x + 3, za - 4), (oc_x + 6, za - 2),
              (oc_x + 6, za), (oc_x + 26, za - 20 * 0.25 / 12)], stroke='#c0392b', sw=2.2)
    det.line([(oc_x + 3, za - 4), (oc_x + 3, za - 7), (-7, za - 7)], stroke='#0d7a8a',
             sw=1.0, extra='stroke-dasharray="3 2"')            # primer line from the air gap
    # N wall: wall board + backer, membrane
    det.rect(-6.5, rec[0][1], -0.5, 16, fill='#f4f4f4', stroke='#000', sw=0.8)
    det.rect(-0.5, top[0][1], 0, 16, fill='#888', stroke='none')
    det.line([(0.12, 2.0), (0.12, 16)], stroke='#c0392b', sw=1.2,
             extra='stroke-dasharray="2 1.5"')
    det.text((-3.5, 17.5), 'N WALL', 8, anchor='middle')
    det.dim((tx1, 0), (xe, 0), (0, 5), fmt_fi(xe - tx1))
    keys = [((xe, 0), f'bath FF at the shower edge (house FF - {fin(MB_STEP)}): flush, curbless; sawcut + sealant joint'),
            ((tx1 + (xe - tx1) * 0.55, fin_z(tx1 + (xe - tx1) * 0.55)),
             f'polished topping {fin(TOP_T)} min., one plane {fin(SHOWER_PITCH)}/ft (no tile)'),
            ((oc_x, zt), f'trench 3", grate {fin(-zt)} below FF here ({fin(ge)} E, {fin(gw)} W); '
             'liner clamp flange'),
            ((tx0 / 2, fin_z(tx0 / 2)), f'3" strip N of the trench falls {fin(STRIP_PITCH)} to the grate'),
            ((tx1 + (xe - tx1) * 0.35, rec[2][1] + (rec[3][1] - rec[2][1]) * 0.35 + 0.06),
             'PVC liner on the pre-sloped slab recess; up the wall and the edge step'),
            ((0.12, 11), 'wall membrane, over the liner, up to the top of the tile (A-401); backer board'),
            ((xb0 + step / 2, rec[3][1] - SLAB_T + step / 2),
             f'slab recess starts on the edge line; slab bottom (subgrade) rises at '
             f'45 deg from {fin(BOTTOM_SET)} past it: 4" min. around the corner'),
            ((oc_x + 3, za - 4), '2" P-trap below the slab, 1/2" trap-primer tap'),
            ((-3, za - 7), 'condensate from the air-gap box (M-102) to the primer tap'),
            ((oc_x + 18, za - 0.2), '2" trap arm 1/4"/ft, <= 8 ft to V1, its vent; then the 3" main (P-102)'),
            ((xend - 6, -SLAB_T - 0.15), '4" slab (polished) on 10 mil vapor retarder')]
    offs = [(3, 6), (8, 9), (2, 11), (-10, 0), (6, -5), (4, 3), (4, -6), (-6, -3),
            (0, -4), (3, -5), (4, -4)]
    for i, (p, _t) in enumerate(keys):
        bub = add(p, offs[i])
        det.line([p, bub], stroke='#333', sw=0.6)
        r_ = 1.7
        det.poly([(bub[0] + r_ * math.cos(2 * math.pi * j / 16), bub[1] + r_ * math.sin(2 * math.pi * j / 16))
                  for j in range(16)], fill='#fff', stroke='#333', sw=0.8)
        det.text((bub[0], bub[1] - 0.9), str(i + 1), 7.5, anchor='middle', weight='bold')
    rs = fitz.Rect(dr.x0 + g, dr.y0 + dr.height * 0.53, dr.x0 + dr.width * 0.72, dr.y1 - g)
    place_det(sh, det, rs, '2  SECTION THROUGH SHOWER + TRENCH, ALONG THE FALL',
              '; cut 2 on plan 1, through the outlet, '
              'square to the edge line', align='top')
    key_end = {}
    rest = notes_block(pen, fitz.Rect(dr.x0 + dr.width * 0.74, dr.y0 + dr.height * 0.53,
                                      dr.x1 - g, dr.y1 - g),
                       [('SECTION KEY', [f'{i + 1}  {t}' for i, (_p, t) in enumerate(keys)])], out=key_end)
    assert not rest, rest

    # ---- (3) drain schematic
    det = Det(36, Q=10)
    bw, bp = 56, 64                                    # box width, pitch
    bx_ = [(0, 0, 'TRENCH 3"', '2" outlet'), (bp, 0, '2" P-TRAP', 'primer tap'),
           (2 * bp, 0, 'TRAP ARM 2"', '<= 8 ft, 1/4"/ft'), (3 * bp, 16, 'VENT V1', '2", W side (P-102)'),
           (3 * bp, -16, 'MAIN 3"', 'wet vent; to septic'),
           (bp, 24, 'AIR GAP (box)', 'condensate, M-102')]
    for x, y, t1, t2 in bx_:
        col = '#0d7a8a' if 'AIR' in t1 else '#c0392b'
        det.rect(x, y - 7, x + bw, y + 7, fill='#fff', stroke=col, sw=1.0)
        det.text((x + bw / 2, y + 1.2), t1, 8, anchor='middle', weight='bold')
        det.text((x + bw / 2, y - 4.8), t2, 8, anchor='middle')
    for a, b in (((bw, 0), (bp, 0)), ((bp + bw, 0), (2 * bp, 0)), ((2 * bp + bw, 0), (3 * bp, 16)),
                 ((2 * bp + bw, 0), (3 * bp, -16))):
        det.line([a, b], stroke='#c0392b', sw=1.4)
    det.line([(bp + bw / 2, 17), (bp + bw / 2, 7)], stroke='#0d7a8a', sw=1.4, extra='stroke-dasharray="3 2"')
    rd = fitz.Rect(dr.x0 + dr.width * 0.53, dr.y0 + dr.height * 0.405, dr.x1 - g,
                   dr.y0 + dr.height * 0.525)
    place_det(sh, det, rd, '3  SHOWER DRAIN SCHEMATIC', 'Not to scale', align='top')

    # ---- (4) the barn door step (owner, Dec 20: 3/8", beveled)
    det = Det(4, Q=10)
    z_b = lambda x: -MB_STEP - max(0.0, x - MB_BEVEL) * 0.125 / 12
    top5 = [(-10.0, 0.0), (0.0, 0.0), (MB_BEVEL, -MB_STEP), (6.0, z_b(6.0))]
    det.poly(top5 + [(6.0, -2.6), (-10.0, -2.6)], fill='#d8d8d8', stroke='none')
    det.line(top5, stroke='#000', sw=1.6)
    det.line([(0.0, 0.0), (MB_BEVEL, -MB_STEP)], stroke='#555', sw=3.0)     # edge profile
    for x0_ in (-10.0, 6.0):                                                   # break lines
        det.line([(x0_, 0.2), (x0_, -2.8)], stroke='#555', sw=0.6, extra='stroke-dasharray="3 2"')
    det.line([(-10.0, -2.6), (6.0, -2.6)], stroke='#555', sw=0.6, extra='stroke-dasharray="6 3"')
    det.line([(-6.5, 3.2), (-6.5, 0.0)], stroke='#888', sw=0.6, extra='stroke-dasharray="3 2"')
    det.line([(0.0, 3.2), (0.0, 0.0)], stroke='#888', sw=0.6, extra='stroke-dasharray="3 2"')
    bd = gf.barn_door()
    b0, b1 = (-6.5 - q for q in bd['n_slab'])
    det.rect(b1, d.BARN['gap'], b0, 3.2, fill='#f3e3c3', stroke='#8e5a2b', sw=0.8)  # door leaf
    det.text((-3.25, 2.2), 'opening', 7.5, anchor='middle', fill='#555')
    det.text((-8.5, -1.6), 'BEDROOM', 7.5, weight='bold')
    det.text((0.8, -1.9), 'BATH', 7.5, weight='bold')
    keys5 = [(((b0 + b1) / 2, d.BARN['gap']), f'Barn door, {fin(d.BARN["gap"])} over bedroom FF'),
             ((-3.0, 0.0), 'Bedroom FF through the opening'),
             ((MB_BEVEL / 2, -MB_STEP / 2), '3/8" step, 1:2 bevel (ADA 303.3)'),
             ((0.15, -0.1), 'Edge profile in the pour'),
             ((4.5, z_b(4.5)), 'Bath FF, 1/8"/ft to the shower'),
             ((4.6, -1.5), 'One pour, step form at the door')]
    for i, (p_, txt) in enumerate(keys5):
        zt_ = 3.0 - i * 1.15
        det.line([p_, (7.0, zt_)], stroke='#333', sw=0.5)
        det.text((7.4, zt_ - 0.3), txt, 7.5)
    rs5 = fitz.Rect(dr.x0 + dr.width * 0.53, dr.y0 + dr.height * 0.27, dr.x1 - g,
                    dr.y0 + dr.height * 0.42)
    place_det(sh, det, rs5, '4  BARN DOOR STEP', '', align='top', title_dy=-9 * U)
    overflow_box(pen, sh, fitz.Rect(dr.x0 + dr.width * 0.74, key_end['y'] + 10 * U, dr.x1 - g, dr.y1 - 4 * U))
    return sh


# ==========================================================================
# A-401 bath elevations
# ==========================================================================
LATER_BAR = 'stroke-dasharray="4 2.2"'


def elev_wall(det, ox, L, H, title, items, base_note='', marks=True):
    """Interior elevation of a wall L long x H high at x offset ox: items =
    [('block', x0, x1, z0, z1, label) | ('grout', x0, x1, z0, z1) | ('bar', x0, x1, z, label), a later grab bar |
     ('vbar', x, z0, z1, label), the same upright | ('rail', ...), a real one | ('solid', x0, x1, z0, z1, label) |
     ('poly', points) | ('fix', x0, x1, z0, z1, label)
     | ('open', x0, x1, z0, z1, label; '\\n' stacks lines) | ('text', x, z, label)
     | ('wc', x, view, label): design.TOILET, a PDF link over it; x = its centre
       (view 'front') or its tank back, facing left (view 'side')]."""
    det.rect(ox, 0, ox + L, H, fill='#fafafa', stroke='#000', sw=1.0)
    for it in items:
        k = it[0]
        if k == 'block':
            _, a, b, z0, z1, lab = it
            det.rect(ox + a, z0, ox + b, z1, fill='#f6d7a7', stroke='#b07800', sw=0.8)
            if lab:
                det.text((ox + (a + b) / 2, z0 + 0.5), lab, 7.5, anchor='middle',
                         fill='#7a5200')                  # under a bar at 34-1/2"
        elif k == 'grout':
            _, a, b, z0, z1 = it
            det.rect(ox + a, z0, ox + b, z1, fill='#c9c4ba', stroke='#777', sw=0.6)
        elif k == 'solid':
            _, a, b, z0, z1, lab = it
            det.rect(ox + a, z0, ox + b, z1, fill='#fff', stroke='#333', sw=1.0)
            if lab:
                det.text((ox + (a + b) / 2, (z0 + z1) / 2 - 1.2), lab, 7.5, anchor='middle', fill='#333')
        elif k == 'poly':
            det.poly([(ox + x, z) for x, z in it[1]], fill='#fff', stroke='#333', sw=1.0)
        elif k == 'bar':
            _, a, b, z, lab = it
            det.rect(ox + a, z - 0.75, ox + b, z + 0.75, fill='#fff', stroke='#1d2b3c', sw=1.0, extra=LATER_BAR)
            det.text((ox + (a + b) / 2, z + 7.5), lab, 7.5, anchor='middle', fill='#1d2b3c')
        elif k in ('vbar', 'rail'):
            _, x, z0, z1, lab = it
            later = k == 'vbar'
            det.rect(ox + x - 0.75, z0, ox + x + 0.75, z1, fill='#fff' if later else '#3d4b5c', stroke='#1d2b3c' if later else 'none',
                     sw=1.0, extra=LATER_BAR if later else '')
            det.text((ox + x + 2, (z0 + z1) / 2), lab, 7.5, fill='#1d2b3c')
        elif k == 'fix':
            _, a, b, z0, z1, lab = it
            det.rect(ox + a, z0, ox + b, z1, fill='none', stroke='#666', sw=0.8,
                     extra='stroke-dasharray="5 3"')
            det.text((ox + (a + b) / 2, z0 + 2), lab, 7.5, anchor='middle', fill='#555')
        elif k == 'wc':
            _, a, view, lab = it
            sx = 1 if view == 'front' else -1
            q = [[(ox + a + sx * x, z) for x, z in pl]
                 for pl in gf.toilet_profile(d.TOILET, view)]
            for pl in q:
                det.poly(pl, stroke='#444', sw=0.8)
            xs, zs = zip(*(p for pl in q for p in pl))
            det.out.append('<g class="fixlink" data-url="{}" data-box="{:.2f},{:.2f},{:.2f},'
                           '{:.2f}"></g>'.format(d.TOILET['url'], min(xs) * det.Q, -max(zs) * det.Q,
                                                 max(xs) * det.Q, -min(zs) * det.Q))
            det.text((ox + a + (0 if view == 'front' else -17.5), 8), lab, 7.5,
                     anchor='middle', fill='#555')
        elif k == 'open':
            _, a, b, z0, z1, lab = it
            det.rect(ox + a, z0, ox + b, z1, fill='#fff', stroke='#000', sw=0.8)
            ls = lab.split('\n')
            for i, ln in enumerate(ls):            # stacked, centred on the opening
                det.text((ox + (a + b) / 2, (z0 + z1) / 2 + 4.5 * ((len(ls) - 1) / 2 - i)),
                         ln, 7.5, anchor='middle', fill='#555')
        elif k == 'text':
            _, x, z, lab = it
            det.text((ox + x, z), lab, 7.5, anchor='middle', fill='#1d2b3c')
        elif k == 'tile':                                # stacked courses down from the top, whole tiles from x0
            _, a, b, top, w, h = it
            det.rect(ox + a, 0, ox + b, top, fill='#e6eff5', stroke='none')
            for i in range(1, int(top / h) + 1):
                det.line([(ox + a, top - i * h), (ox + b, top - i * h)], stroke='#a9bfcd', sw=0.5)
            for i in range(1, math.ceil((b - a) / w)):
                det.line([(ox + a + i * w, 0), (ox + a + i * w, top)], stroke='#a9bfcd', sw=0.5)
        elif k in ('dash', 'line'):
            _, x0, z0, x1, z1, col = it
            det.line([(ox + x0, z0), (ox + x1, z1)], stroke=col, sw=1.0 if k == 'dash' else 1.8,
                     extra='stroke-dasharray="6 3"' if k == 'dash' else '')
    det.line([(ox - 4, 0), (ox + L + 4, 0)], sw=1.4)
    det.text((ox, H + 6), title, 9, weight='bold')
    if base_note:
        det.text((ox, -9), base_note, 7.5, fill='#555')
    if not marks:
        return
    for z in (33, 36):                                   # height marks
        det.line([(ox + L + 1, z), (ox + L + 4, z)], stroke='#0b5d3b', sw=0.6)
    det.text((ox + L + 5, 34.5 - 1.3), '33"-36"', 8, fill='#0b5d3b')


REAR_BAR_Z = 35.25           # rear bars, centre: top at 36", 1-1/2"+ clear over the 32.8" tank


# ==========================================================================
# A-104 door plan: every door opening, its width and position
# ==========================================================================
C_DOOR = '#0b5d3b'


def part_s_at(pid, leg, q, n):
    """Distance along partition pid (from its start) where the centreline of
    its leg meets the line through q with normal n."""
    p = gf.part_by_id(pid)
    a, b = p.pts[leg], p.pts[leg + 1]
    L = math.dist(a, b)
    u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
    t = ((q[0] - a[0]) * n[0] + (q[1] - a[1]) * n[1]) / (u[0] * n[0] + u[1] * n[1])
    return sum(math.dist(*e) for e in zip(p.pts[:leg], p.pts[1:leg + 1])) + t


# the half bath door's gap over the finished floor (owner, Dec 25): the air EG-1 takes out, M-101
D5_GAP = 1.0
D4_GAP = 0.75                        # laundry / kitchen door: makeup air low (design.T3, A-402)


def door_openings(m: Model):
    """Every door opening, as A-104 dimensions it: dicts of mark, room, leaf,
    op (operation), s0, s1 (opening edges along its wall), refs (s of the wall
    faces it is measured from, None: not square / not used, with their names)
    and at(s, off) -> plan point off the dimensioned face.  Interior: the
    framed rough opening, from the finish faces of the cross walls.  Block
    walls: the masonry opening, from the block corners of the run."""
    out = []
    for oid, room, op in (('D1', 'Entry, living N wall', 'LH inswing'),
                          ('D2-OE', 'Office, E to the notch', 'RH outswing')):
        o = next(x for x in m.openings if x.id == oid)
        out.append(dict(mark=oid, room=room, leaf=f'{o.leaf:g}"', op=op, kind='MO',
                        s=m.mo_s[oid], refs=(0.0, m.geo[o.run]['L']),
                        names=('W block corner', 'E block corner') if oid == 'D1' else
                              ('N block corner', 'S block corner'),
                        at=lambda s, off, r=o.run: m.pt(r, s, -d.INSUL_T - d.EIFS_T - off)))
    face = lambda run: (m.pt(run, 0.0, m.t_in), m.geo[run]['n'])
    x_ = lambda x: ((x, 0.0), (1.0, 0.0))
    hall_w, hall_e = x_(d.HALL_X - d.T6 / 2), x_(d.HALL_X + d.T6 / 2)
    mb, u = gf.part_by_id('P-MB-N'), d._L2U
    bed = (add(mb.pts[2], (-u[1], u[0]), mb.t / 2), (-u[1], u[0]))    # its bedroom face
    for mark, pid, k, leg, side, room, op, r0, r1, names in (
            ('D3', 'P-OFF-N', 0, 0, 'R', 'Office / laundry', 'E hinge, into laundry',
             face('W'), hall_w, ('W wall', 'half bath wall')),
            ('D4', 'P-KIT-S', 0, 0, 'R', 'Laundry / kitchen', 'W hinge, into kitchen',
             face('W'), hall_w, ('W wall', 'half bath wall')),
            ('D5', 'P-KIT-S', 1, 0, 'R', 'Half bath / kitchen', 'W hinge, into kitchen',
             hall_e, x_(d.HB_E_X - d.T6 / 2), ('laundry wall', 'bedroom wall')),
            ('D6', 'P-LV-BR', 0, 0, 'L', 'Bedroom / living', 'E hinge, into bedroom',
             None, face('E'), ('', 'E wall')),
            ('D7', 'P-CLO', 1, 0, 'L', 'Bedroom closet, W', 'no door: open',
             None, bed, ('', 'master bath wall')),
            ('D8', 'P-CLO', 0, 0, 'L', 'Bedroom closet, E', 'no door: open',
             face('E'), None, ('E wall', '')),
            ('D9', 'P-MB-N', 0, 2, 'R', 'Master bath / bedroom', 'barn door, parks N',
             None, face('S2'), ('', 'S2 wall'))):
        ds = next(x for x in d.DOOR_SWINGS if (x['part'], x['door']) == (pid, k))
        a, b = sorted(gf.part_by_id(pid).doors)[k]
        barn, pair = ds.get('kind') == 'barn', ds.get('hinge') == 'pair'
        e = 0.0 if barn else d.DOOR_RO_EXTRA / 2
        leaf = (f'{d.BARN["slab"][0]:g}" slab' if barn else
                'none' if ds.get('later') else f'2 x {(b - a - 1) / 2:g}"' if pair else f'{b - a - 1:g}"')
        out.append(dict(mark=mark, room=room, leaf=leaf, op=op, kind='RO', s=(a - e, b + e),
                        refs=tuple(part_s_at(pid, leg, *q) if q else None for q in (r0, r1)),
                        names=names, at=lambda s, off, p=pid, sd=side: at_part(p, s, sd, off)[0]))
    return out


# the inside walls' names, on A-104 only: (wall, s of the name's middle)
WALL_NAMES = (('P-KIT-S', 22), ('P-LV-BR', 100), ('P-HALL-E', 26), ('P-HB-E', 17), ('P-MB-N', 84),
              ('P-OFF-N', 99), ('P-CLO', 63), ('P-WH', 20.4))


def wall_names(v, at={}, halo=False):
    """Each inside wall's name, inside the wall.  at: {wall: another s}."""
    for pid, s in WALL_NAMES:
        s = at.get(pid, s)
        c, u = gf.part_at(gf.part_by_id(pid), s)
        v.text(c, pid, size=PX8, fill=C_WALLNAME, weight='bold', halo=halo,
               rot=gen_cmu2.upright(math.degrees(math.atan2(u[1], u[0]))), dy=4)


C_WALLNAME = '#7a4a10'


def write_doors(m: Model, doc, sheet_of):
    """A-104: door plan, every opening's width and position, and the table."""
    v = plan_base(m, kinds=(), label_at={
        'LAUNDRY': (108, 122), 'HALF BATH': (172, 108), 'OFFICE': (75, 50),
        'CLOSET': (410, 58, 30), 'MASTER BATH': (236, 50), 'BEDROOM': (352, 140, 30),
        '(ext. notch)': (172, -4)})
    ops = door_openings(m)
    rows = []

    def seg_dim(at, off, a, b, shift=0.0, past=False):
        """Dimension a -> b along a wall, off its face; too tight for its text:
        the text goes past the line, moved `shift` along it (past: always there)."""
        p, q = at(a, 0.0), at(b, 0.0)
        c = at(a, off)
        w = (c[0] - p[0], c[1] - p[1])
        if q[0] < p[0] - 1e-6:                     # left to right: text above its line
            p, q = q, p
        txt, tight = fin(abs(b - a)), past or 7.5 < abs(b - a) < 14
        gen_cmu2.dim_line(v, p, q, w, '' if tight else txt, size=PX8 + 1, col=C_DOOR)
        if tight:                                  # no room between the ticks: past the line
            h = math.degrees(math.atan2(q[1] - p[1], q[0] - p[0]))
            e = (math.cos(math.radians(h)), math.sin(math.radians(h)))
            v.text(add(add(((p[0] + q[0]) / 2, (p[1] + q[1]) / 2), w, 1 + 5.5 / off), e, shift),
                   txt, size=PX8 + 1, fill=C_DOOR, weight='bold',
                   rot=gen_cmu2.upright(h), dy=4, halo=True)

    wall_names(v)
    by = {o['mark']: o for o in ops}
    pier = (by['D8']['s'][1], by['D7']['s'][0])    # closet wall between the pairs
    seg_dim(by['D7']['at'], 11.0, *pier)
    # half bath door RO to the 150 deg corner of P-KIT-S / P-LV-BR, living side
    kit = lambda s, off: at_part('P-KIT-S', s, 'L', off)[0]
    seg_dim(kit, 21.0, by['D5']['s'][1], d.KIT_E - d.W_IN)
    for o in ops:
        s0, s1 = o['s']
        off = {'D1': 12.0, 'D2-OE': 8.0, 'D9': 8.0, 'D7': 11.0, 'D8': 11.0}.get(o['mark'], 9.0)
        segs = [(o['refs'][0], s0), (s0, s1), (s1, o['refs'][1])]
        for a, b in segs:
            if a is None or b is None:
                continue
            between = (a, b) == (s0, s1) and None not in o['refs'] and b - a < 45    # a dimension at each side
            seg_dim(o['at'], 21.0 if between and o['mark'] == 'D2-OE' else off, a, b, 0.0 if between else -6.0 if o['refs'][0] is not None else 7.0,  # toward the opening
                    past=between and o['mark'] != 'D2-OE')
        mid = o['at']((s0 + s1) / 2, 0.0)
        far = o['at']((s0 + s1) / 2, 1.0)
        n = (far[0] - mid[0], far[1] - mid[1])
        t = d.INSUL_T + d.EIFS_T + m.t / 2 if o['kind'] == 'MO' else 3.25
        t = 15.0 if o['mark'] == 'D9' else t                # beside its dimension
        v.text(add(mid, n, -t), o['mark'], size=PX8 + 1, fill='#a01818', weight='bold',
               dy=4, halo=True)
        other = {('D7', 0): 'D8', ('D8', 1): 'D7'}
        pos = lambda i: (f'{fin(pier[1] - pier[0])}, {other[o["mark"], i]} opening'
                         if (o['mark'], i) in other else
                         '-' if o['refs'][i] is None else
                         f'{fin(abs(o["s"][i] - o["refs"][i]))}, {o["names"][i]}')
        rows.append((o['mark'], o['room'], o['leaf'], f'{fin(s1 - s0)} {o["kind"]}',
                     pos(0), pos(1), o['op']))
    a, b = m.ro_s['D1']
    sh = new_sheet(doc, fields('A-104', sheet_of, 'DOOR PLAN',
                               'Opening widths, positions; barn door'), notes=[
        ('DIMENSIONS', [
            'Green: door openings, their positions along each wall. Red: door marks.',
            f'Interior doors (D3-D9): RO, the framed rough opening, from finish face to '
            f'RO edge. Finish = the bare block, {d.PLY_T:g}" plywood on studs: '
            'allow for it when setting out studs before the finishes go on.',
            f'RO = leaf width + {1 + d.DOOR_RO_EXTRA:g}" (jambs and shims): check against the '
            'prehung unit before framing.',
            'Brown: inside wall names, as on all sheets.',
            'Block-wall doors (D1, D2-OE): MO, the masonry opening, from the block corners.',
            f'D1: jambs poured inside the MO leave a {fin(b - a)} frame RO, '
            f'{fin(a - m.mo_s["D1"][0])} in from its W edge.']),
        ('RELATED', [
            'Exterior door units, heights and lintels: A-601. Water heater panel: M-103. Room dimensions: A-101. '
            'Bath side of the barn door wall: A-401.',
            'D5: the E edge of its RO lines up with the front of the half bath toilet. The dimension E of it '
            'runs to the 150-degree corner with the bedroom wall. Cove there: A-403.',
            f'D5: hang the leaf {fin(D5_GAP)} above the finished floor; D4: {fin(D4_GAP)}. No thresholds: the half bath\'s '
            'exhaust air and the dryer\'s makeup air come in under them (M-101, A-402).',
            f'D3-D6: RO {d.CLOSET_RO_H:g}" high from the finished floor (6\'-8" leaves).',
            'Inside plywood: by the owner (G-002).']),
        ('BARN DOOR (D9)', [
            f'RO {fin(d.MB_DOOR[1] - d.MB_DOOR[0])} x {fmt_fi(d.BARN["ro_h"])} high, lined to {d.BARN["opening"][0]:g}" x '
            f'{d.BARN["opening"][1]:g}". Open, the slab clears all of it; closed, it laps {d.BARN["lap"]:g}" each side. '
            'Details 1, 2.'])])
    sh['overflow'].append(('HANGING THE BARN DOOR', [
        f'Slab {fin(d.BARN["gap"])} (1/2" to 1") over the bedroom floor: set the track to suit the slab and hangers on hand.',
        f'Track drilled {d.BARN["track"]["cc"]:g}" on centre: every lag in a stud or the header. No lag between '
        'studs: water lines (P-103).']))
    band = 165 * U
    dr = sh['draw']
    place_plan(sh, v, extra_bottom=band)
    cols = ('MARK', 'DOOR', 'LEAF', 'OPENING', 'W / N EDGE, FROM', 'E / S EDGE, FROM', 'OPERATION')
    x = dr.x0 + 188 * U
    w, h = table_block(sh['pen'], x, dr.y1 - band + 8 * U, 'DOOR OPENINGS', cols, rows)
    assert x + w < dr.x1 - 4 * U and h < band - 12 * U, (x + w, dr.x1, h, band)
    # past the drawing area's edge: the svg box allows more for the labels than they take
    place_det(sh, barn_elev(), fitz.Rect(dr.x1 - 330 * U, dr.y0 + 8 * U, dr.x1 + 46 * U, dr.y0 + 340 * U),
              '1  D9, FROM THE BEDROOM', '', align='top', halign='right',
              title_x=dr.x1 - 185 * U)
    place_det(sh, barn_sect(), fitz.Rect(dr.x0 + 6 * U, dr.y1 - 230 * U, dr.x0 + 186 * U, dr.y1 - 54 * U),
              '2  D9, HEAD AND FOOT', '', align='top', halign='left')
    overflow_box(sh['pen'], sh, fitz.Rect(dr.x1 - 165 * U, dr.y1 - 296 * U, dr.x1 - 6 * U, dr.y1 - 162 * U))
    half = lambda x: f'{x - 0.5:.0f}-1/2"'                       # in inches, as doors are sold
    rest = notes_block(sh['pen'], fitz.Rect(dr.x1 - 114 * U, dr.y0 + 214 * U, dr.x1 - 4 * U, dr.y0 + 344 * U), [
        ('CLOSET, D7 AND D8', [
            f'Open: no doors or jambs. Frame both {half(by["D7"]["s"][1] - by["D7"]["s"][0])} x {half(d.CLOSET_RO_H)} '
            'high from the finished floor, the standard size for prehung 5\'-0" x 6\'-8" pairs.',
            'Raw edges: owner\'s plywood strips (G-002). Casings, both sides: contractor.'])])
    assert not rest, rest
    rest = notes_block(sh['pen'], fitz.Rect(dr.x0 + 8 * U, dr.y0 + 8 * U, dr.x0 + 250 * U, dr.y0 + 84 * U), [
        ('INSIDE DOORS', [
            f'D3 to D6, and the slab of D9: {fin(d.INT_DOOR["t"])} thick, SOLID CORE ({d.INT_DOOR["core"]}) to keep sound in, painted '
            f'the color of the outside doors, {d.DOOR_PAINT["color"].upper()} (A-602).',
            f'They are heavy. D3 to D6: up to {d.INT_DOOR["lb"]} lb each, three hinges, a 3" screw through each into the stud. '
            f'D9: up to {d.INT_DOOR["barn_lb"]} lb, track and hangers rated {d.INT_DOOR["track_lb"]} lb or more.'])])
    assert not rest, rest
    assert link_words(sh['page'], [d.DOOR_PAINT['color'].upper()], d.DOOR_PAINT['color_url'], underline=True)
    return sh


C_LEAF = dict(fill='#f7ecd6', stroke='#8e5a2b')


def barn_elev():
    """A-104 detail 1: the bath / bedroom wall from the bedroom (N at right): the barn door
    open (solid) and closed (dash-dot), its track, board and lags (gf.barn_door)."""
    b, f = d.BARN, gf.barn_door()
    det = Det(32, Q=10)
    det.tick = 1.4
    mb, clo = gf.part_by_id('P-MB-N'), gf.part_by_id('P-CLO')
    T1 = (clo.pts[0][0] - d.MB_CORNER[0]) * d._L2U[0] + (clo.pts[0][1] - d.MB_CORNER[1]) * d._L2U[1] - clo.t / 2
    bed0 = -mb.t / 2 * math.tan(math.radians(30))
    X = lambda t: T1 - t
    R = lambda t, z, **kw: det.rect(X(t[1]), z[0], X(t[0]), z[1], **kw)
    TOP, zt, (z0, z1) = 98.0, f['z_track'], f['z_slab']
    R((bed0, T1), (0, TOP), fill='#fafafa', stroke='none')
    for t in (bed0, T1):                                         # the room's corners; the wall goes on up
        det.line([(X(t), 0), (X(t), TOP)], sw=1.0)
    det.line([(X(T1), TOP), (X(bed0), TOP)], stroke='#777', sw=0.6, extra='stroke-dasharray="9 3 2 3"')
    det.line([(X(T1) - 3, 0), (X(bed0) + 3, 0)], sw=1.6)
    R(f['fin'], (0, b['opening'][1]), fill='#fff', stroke='#000', sw=1.0)
    a0, a1, az0, az1 = XS_ACCESS
    R((a0, a1), (az0, az1), fill='none', stroke='#555', sw=0.7)
    R(f['board'], b['board'][1:], fill='#fff', stroke='#8e5a2b', sw=0.8)
    R(f['open'], (z0, z1), sw=1.2, **C_LEAF)
    R(f['closed'], (z0, z1), fill='none', stroke='#8e5a2b', sw=0.8, extra='stroke-dasharray="12 5 3 5"')
    R(f['track'], (zt - b['track']['h'] / 2, zt + b['track']['h'] / 2), fill='#444', stroke='#222', sw=0.4)
    for t in (f['open'][0] + 5, f['open'][1] - 5):               # hangers
        R((t - 1, t + 1), (z1 - 6, zt + 3.4), fill='#444', stroke='none')
    for t in f['lags']:
        det.out.append(f'<circle cx="{X(t) * 10:.1f}" cy="{-zt * 10:.1f}" r="7" fill="#fff" stroke="#222" stroke-width="1.5"/>')
    R(f['guide'], (0, 2.0), fill='#444', stroke='none')
    mid = lambda t: X(sum(t) / 2)
    for i, s in enumerate(('open', f'{b["slab"][0]:g}" x {b["slab"][1]:g}"', 'slab')):
        det.text((mid(f['open']), 53 - 6.2 * i), s, 8, anchor='middle', fill='#5b3a1a')
    det.dim((X(f['fin'][1]), 0), (X(f['fin'][0]), 0), (0, -7), fin(b['opening'][0]))
    det.dim((X(f['open'][0]), 0), (X(bed0), 0), (0, -7), fin(f['open'][0] - bed0))
    det.dim((X(f['track'][1]), TOP), (X(f['track'][0]), TOP), (0, 5), f'track {fmt_fi(b["track"]["L"])}')
    tm = 63.0                                                    # in the opening, clear of its middle
    det.dim((X(tm), 0), (X(tm), b['opening'][1]), (0.001, 0), fmt_fi(b['opening'][1]))
    det.dim((X(f['closed'][1] + 4.5), 0), (X(f['closed'][1] + 4.5), zt), (0.001, 0), fmt_fi(zt))
    xr = X(bed0) + 4
    for p, z, ls in (((f['track'][0] + 2, zt), 92, ['track on a 1x6', 'board; 5 lags at', f'{b["track"]["cc"]:g}" on centre']),
                     ((a0, 50), 62, ['shutoff (P-103):', 'left bare']),
                     ((f['open'][0] + 4, 27), 34, [f'open: {fin(b["jamb"])} clear of', 'the finished', 'opening']),
                     ((sum(f['guide']) / 2, 1), 10, ['floor guide'])):
        det.leader((X(p[0]), p[1]), (xr, z), ls[0])
        for i, s in enumerate(ls[1:], 1):
            det.text((xr + 1.0, z - 1.6 - 6.2 * i), s, 8, fill='#333')
    det.text((mid(f['fin']) - 9.5, 40), 'closed: dash-dot', 8, anchor='middle', fill='#5b3a1a', rot=90)
    return det


def barn_sect():
    """A-104 detail 2: section across the wall at the opening, the slab closed: head and foot,
    the height between them cut out.  x = depth off the bedroom face (bedroom at right)."""
    b, f = d.BARN, gf.barn_door()
    det = Det(8, Q=10)
    det.tick = 0.55
    WOOD = dict(fill='#f3e3c3', stroke='#8e5a2b', sw=0.8)
    CUT = 72.0                                                   # height taken out
    LO, HI, TOP = 5.0, 77.0, 91.0                                # foot up to LO, head from HI
    T, ply, zt = d.T6, d.PLY_T, f['z_track']
    (z0, z1), (n0, n1), tr = f['z_slab'], f['n_slab'], b['track']
    z = lambda q: q if q > HI - 1e-6 else q + CUT                # foot redrawn under the head
    ro, op = b['ro_h'], b['opening'][1]
    for x0, x1 in ((-T, ply - T), (-ply, 0.0)):                  # plywood skins
        det.rect(x0, ro, x1, TOP, fill='#e7d3a8', stroke='#8e5a2b', sw=0.6)
    for x0 in (ply - T, -ply - 1.5):                             # (2) 2x8 header, cripples over it
        det.rect(x0, ro, x0 + 1.5, ro + b['header'], **WOOD)
        det.line([(x0, ro), (x0 + 1.5, ro + b['header'])], stroke='#8e5a2b', sw=0.5)
        det.line([(x0, ro + b['header']), (x0 + 1.5, ro)], stroke='#8e5a2b', sw=0.5)
    det.rect(ply - T, ro + b['header'], -ply, TOP, fill='#fbf4e4', stroke='#8e5a2b', sw=0.6)
    det.rect(-T, op, 0.0, op + b['jamb'], **WOOD)                # head liner
    bt, bz0, bz1 = b['board']
    det.rect(0, bz0, bt, bz1, **WOOD)
    det.rect(0, op, bt, bz0, fill='#fff', stroke='#8e5a2b', sw=0.8)       # casing, under the board
    det.rect(-T - bt, op, -T, bz0, fill='#fff', stroke='#8e5a2b', sw=0.8)
    # slab, hanger, wheel, track, lag
    det.poly([(n0, HI), (n1, HI), (n1, z1), (n0, z1)], sw=1.0, **C_LEAF)
    det.rect(n0, z(z0), n1, z(LO), sw=1.0, **C_LEAF)
    h = tr['h'] / 2
    det.rect(f['n_track'][0] - 0.25, zt + h, f['n_track'][1] + 0.25, zt + h + 2.7, fill='#bbb', stroke='#333', sw=0.8)
    det.rect(n1, z1 - 6, n1 + 0.25, zt + h + 2.4, fill='#444', stroke='none')
    det.rect(f['n_track'][1], zt + h + 1.2, n1 + 0.25, zt + h + 1.5, fill='#444', stroke='none')
    det.rect(bt, zt - 0.35, f['n_track'][0], zt + 0.35, fill='#ddd', stroke='#333', sw=0.7)
    det.rect(f['n_track'][0], zt - h, f['n_track'][1], zt + h, fill='#444', stroke='#222', sw=0.6)
    det.line([(f['n_track'][1] + 0.2, zt), (-ply - 1.5, zt)], stroke='#c0392b', sw=2.4)
    # foot
    det.rect(-T - 1.5, z(-1.8), n1 + 1.2, z(0), fill='#d8d8d8', stroke='none')
    det.line([(-T - 1.5, z(0)), (n1 + 1.2, z(0))], sw=1.6)
    gx = (n0 + n1) / 2
    det.rect(gx - 0.15, z(0), gx + 0.15, z(1.6), fill='#444', stroke='none')
    for zz in (z(LO), HI):                                       # break lines
        det.line([(-T - 1.5, zz), (n1 + 1.5, zz)], stroke='#777', sw=0.6, extra='stroke-dasharray="9 3 2 3"')
    det.text((-T / 2, (z(LO) + z(0)) / 2 - 0.4), 'opening', 8, anchor='middle', fill='#555')
    det.text((-T / 2, z(-1.3)), 'bedroom FF', 8, anchor='middle', fill='#333')
    det.text((-T + 0.1, 78.0), '< BATH', 8, fill='#555')
    xr = n1 + 1.9
    for p, zq, ls in (
            ((n1 + 0.2, zt + h + 2.0), 90.6, ['hanger, wheel: kit']),
            ((f['n_track'][1], zt + 0.5), 88.4, ['flat track, centre', f'{fmt_fi(zt)} AFF']),
            ((1.2, zt), 85.0, ['5/16" lags, spacers,', '1-1/2" into framing']),
            ((bt - 0.15, bz0 + 0.5), 81.6, ['1x6 board, screwed', 'to studs, header']),
            ((n1 - 0.3, 78.0), 78.2, [f'slab {fin(b["slab"][2])} thick']),
            ((n1 - 0.3, z(z0) + 0.02), z(2.9), [f'{fin(b["gap"])} gap', '(1/2" to 1")']),
            ):
        det.leader((p[0], p[1]), (xr, zq), ls[0])
        for i, s in enumerate(ls[1:], 1):
            det.text((xr + 0.25, zq - 0.35 - 1.4 * i), s, 8, fill='#333')
    det.leader((gx, z(0.3)), (xr, z(-1.0)), 'floor guide')
    det.leader((ply - T + 0.7, ro + 5.5), (-T - 1.6, ro + 6.5), '(2) 2x8', anchor='end')
    det.text((-T - 1.85, ro + 4.75), 'header', 8, anchor='end', fill='#333')
    det.dim((-T - bt, z(0)), (-T - bt, op), (-1.6, 0), fmt_fi(op))
    return det


def cove_facts():
    """The living cove (design.COVE): finished sides (s along P-KIT-S), levels AFF, depths and
    the devices in its bay; rel(s) = inches from the half bath door's RO toward the corner."""
    c, p = d.COVE, gf.part_by_id(d.COVE['part'])
    ro = p.doors[-1][1] + d.DOOR_RO_EXTRA / 2
    lin, (z0, z1) = c['lining'], c['z']
    s = (c['bay'][0] + lin, c['bay'][1] - lin)
    hid = (z0, z0 + c['panel'])
    return dict(s=s, z_hid=hid, z_cove=(hid[1] + c['shelf'], z1 - lin), depth=p.t - d.PLY_T,
                depth_hid=p.t - 2 * d.PLY_T, ro=ro, corner=d.KIT_E - d.W_IN, t=p.t,
                rel=lambda q: q - ro)


def cove_det(m: Model):
    """Det 1:12: the cove from the living room, plywood and panel off (door at the right), and
    a cut through its centre looking plan E (living side left)."""
    f = cove_facts()
    det = Det(12, Q=20)
    WOOD, EDGE, PLY = '#f3e3c3', '#8e5a2b', '#e3c48b'
    dash = 'stroke-dasharray="5 3"'
    (a, b), (z0, z1), lin = d.COVE['bay'], d.COVE['z'], d.COVE['lining']
    L, H = f['corner'] - f['ro'], 67.5
    X = lambda s: L - f['rel'](s)                    # seen from the living room: E at the left
    R = lambda s0, s1, y0, y1, **k: det.rect(X(s1), y0, X(s0), y1, **k)
    st = lambda s0, s1, y0=1.5, y1=H, **k: R(s0, s1, y0, y1, fill=WOOD, stroke=EDGE, sw=0.8, **k)
    ro = f['ro']
    R(ro, f['corner'], -3.0, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    R(ro, f['corner'], 0, 1.5, fill='#cfdcb4', stroke=EDGE, sw=0.8)
    for k in range(3):                               # jack, two kings
        st(ro + 1.5 * k, ro + 1.5 * (k + 1))
    hb = gf.part_by_id('P-HB-E')
    e0 = hb.pts[0][0] - hb.t / 2 + d.PLY_T - d.W_IN  # the bedroom / half bath wall's framing
    st(e0, f['corner'])
    st(a - 1.5, a)
    st(b, b + 1.5)
    st(a, b, z0 - 1.5, z0)
    st(a, b, z1, z1 + 1.5)
    for q in ((a, a + lin, z0, z1), (b - lin, b, z0, z1), (a + lin, b - lin, z1 - lin, z1),
              (a + lin, b - lin, f['z_hid'][1], f['z_cove'][0])):
        R(*q, fill=PLY, stroke=EDGE, sw=0.7)
    R(*f['s'], *f['z_hid'], fill='#fbf6ea', stroke='#a05a00', sw=1.4, extra=dash)
    R(a + lin, b - lin, *d.COVE['back'][1:], fill='#f6d7a7', stroke='#b07800', sw=0.8)  # grab-bar blocking
    R(ro + 4.5, a - 1.5, 29.375, 38.625, fill='#f6d7a7', stroke='#b07800', sw=0.8)
    # boxes and cables
    bw, bh = COVE_BOX
    for s, z, col, t_, w in ((COVE_LOW_S, COVE_LOW_Z, C_EL, '27', bw), (COVE_REC_S, COVE_DEV_Z, C_EL, '27', COVE_REC_W),
                             (DATA_J5_S, DATA_J5_Z, C_DATA, 'J5', bw)):          # J7 under it
        R(s - w / 2, s + w / 2, z - bh / 2, z + bh / 2, fill='#fff', stroke=col, sw=1.2)
        det.text((X(s), z + (-0.5 if z == COVE_LOW_Z else 0.3)), t_, 8, anchor='middle', fill=col, weight='bold')
    det.text((X(COVE_REC_S), COVE_DEV_Z - 1.6), '2G', 8, anchor='middle', fill=C_EL)
    det.text((X(DATA_J5_S), DATA_J5_Z - 1.6), 'J7', 8, anchor='middle', fill=C_DATA, weight='bold')
    far = f['corner'] - 7.6                          # down the narrow bay beside the corner
    dd = 'stroke-dasharray="2 2"'
    det.line([(X(e0), DATA_J4_Z), (X(far + 1.2), DATA_J4_Z), (X(far + 1.2), COVE_DEV_Z),
              (X(DATA_J5_S + bw / 2), COVE_DEV_Z)], stroke=C_DATA, sw=1.2, extra=dd)
    det.line([(X(e0), COVE_WIRE_Z + 2), (X(far), COVE_WIRE_Z), (X(COVE_LOW_S), COVE_WIRE_Z)],
             stroke=C_EL, sw=1.2, extra=dd)
    det.line([(X(COVE_LOW_S), COVE_LOW_Z + bh / 2), (X(COVE_LOW_S), COVE_DEV_Z - bh / 2)],
             stroke=C_EL, sw=1.2, extra=dd)
    R(d.HB_SWITCH_S - 1.9, d.HB_SWITCH_S + 1.9, 48 - bh / 2, 48 + bh / 2, stroke='#555', sw=1.0, extra=dash)
    R(d.HB_SWITCH_S - BOOST_BOX[0] / 2, d.HB_SWITCH_S + BOOST_BOX[0] / 2, BOOST_HB_Z - BOOST_BOX[1] / 2,
      BOOST_HB_Z + BOOST_BOX[1] / 2, stroke='#555', sw=1.0, extra=dash)
    import gen_struct as st_
    for *_q, k, pid, s in st_.sill_anchors(m):                        # tie-downs
        if k == 'tie' and pid == d.COVE['part'] and s > ro:
            R(s - 0.95, s + 0.95, 1.5, 17.0, stroke='#555', sw=1.0, extra=dash)
    # dimensions
    det.tick = 0.6
    det.dim((X(b), H), (X(a), H), (0, 2.0), fin(b - a))
    det.dim((X(a), H), (X(ro), H), (0, 2.0), fin(a - ro))
    det.dim((0, 0), (X((a + b) / 2), 0), (0, -5.0), fin(L / 2))
    det.dim((X((a + b) / 2), 0), (L, 0), (0, -5.0), fin(L / 2))
    for i, z in enumerate((f['z_cove'][1], f['z_cove'][0], z0)):
        det.dim((0, 0), (0, z), (-2.6 - 3.4 * i, 0), fin(z))
    det.text((X((a + b) / 2), 52), 'NICHE', 9, anchor='middle', weight='bold')
    det.text((X((a + b) / 2), 49.2), '13-1/2" x 23-1/4"', 8, anchor='middle')
    assert (f['s'][1] - f['s'][0], f['z_cove'][1] - f['z_cove'][0]) == (13.5, 23.25)
    det.text((X((a + b) / 2), 46.6), f'{fin(f["depth"])} deep', 8, anchor='middle')
    det.text((0, H + 6.2), 'FROM THE LIVING ROOM, PANEL OFF', 8, weight='bold')
    det.text((0, -9.2), 'bedroom corner', 8, fill='#555')
    det.text((L, -9.2), 'half bath door', 8, anchor='end', fill='#555')
    # section through the centre, y from the living face
    ox = L + 11.0
    q = lambda y0, y1, v0, v1, col=PLY: det.rect(ox + y0, v0, ox + y1, v1, fill=col, stroke=EDGE, sw=0.8)
    P, t = d.PLY_T, f['t']
    det.rect(ox - 3, -3.0, ox + t + 3, 0, fill='#d9d9d9', stroke='#555', sw=0.6)
    q(P, t - P, 0, 1.5, '#cfdcb4')
    q(t - P, t, 0, H)
    q(0, P, 0, z0)
    q(0, P, z1 - lin, H)
    q(P, t - P, z0 - 1.5, z0, WOOD)
    q(P, t - P, z1, z1 + 1.5, WOOD)
    q(P, t - P, z1 - lin, z1)
    bk, bz0, bz1 = d.COVE['back']
    q(t - P - bk, t - P, bz0, bz1, '#f6d7a7')                         # grab-bar blocking
    q(0, t - P - bk - 1.5, f['z_hid'][1], f['z_cove'][0])             # shelf, cord slot in front of it
    q(t - P - bk, t - P, f['z_hid'][1], f['z_cove'][0])
    q(0, P, f['z_hid'][0] + 0.125, f['z_hid'][1] - 0.125, '#d9b779')
    det.rect(ox + t - P - 2.4, COVE_DEV_Z - bh / 2, ox + t - P, COVE_DEV_Z + bh / 2, fill='#fff', stroke=C_EL, sw=1.2)
    det.dim((ox, H), (ox + t - P, H), (0, 2.0), fin(f['depth']))
    det.text((ox - 1.5, H + 6.2), 'CUT AT THE CENTER', 8, weight='bold')
    tx = ox + t + 3.0
    for p_, z, lines in (
            ((ox + t / 2, z1 + 0.75), 66.0, ['2x6 flat between the studs, top and', 'bottom. No stud is cut: bearing wall']),
            ((ox + t - P / 2, 57), 58.5, ['back: the half bath\'s 1/2" plywood']),
            ((ox + t / 2, z1 - lin / 2), 53.0, ['1/2" plywood lining, top and sides']),
            ((ox + t - P - bk - 0.75, f['z_cove'][0]), 46.5, ['cord slot, 1-1/2" x 6", in the 3/4" shelf,', 'just in front of the 2x10']),
            ((ox + P / 2, 37.8), 39.5, [f'removable panel, {fin(d.COVE["panel"])} high, flush: magnets',
                                      'or screws; two 1" holes for fingers', 'and air']),
            ((ox + t - P - 1.2, COVE_DEV_Z), 32.0, ['27: 2-gang, two duplexes, in a cutout of', 'the 2x10. J5 J7 (data) in a surface box on',
                                          'its face. Cords and power supplies stay', 'in this lined space, out of the wall']),
            ((ox + t - P - bk / 2, bz0 + 0.8), 21.0, ['flat 2x10 stud to stud, tight to the', 'plywood: half bath grab bar (A-401)']),
            ((ox + P / 2, COVE_LOW_Z), 14.6, ['27 again, 16" AFF, for the room'])):
        det.leader(p_, (tx, z), lines[0])
        for i, t_ in enumerate(lines[1:]):
            det.text((tx + 0.5, z - 2.35 * (i + 1) - 0.6), t_, 8, fill='#333')
    for i, t_ in enumerate(('Dashed: tie-down (S-102, EOR) at the door\'s', 'studs; $i $m, BOOST boxes, half bath face.',
                            'Dotted: cables, through the studs', 'nearer the corner.')):
        det.text((ox + t + 3.5, 9.0 - 2.5 * i), t_, 8, fill='#333')
    return det


def shower_tile(m: Model):
    """Shower wall tile (design.SHOWER_TILE): whole courses from the lowest floor at the walls to the last one under
    the overhead pipe.  courses, top (lowest, highest AFF, by the tile's true height), under: from there to the pipe."""
    q, p = d.SHOWER_TILE, d.SHOWER_PIPE
    low = -(MB_STEP + shower_facts(m)['grate'][0])                # the trench's W end, below the house FF
    under = p['z'] - p['od'] / 2
    tops = lambda n: [low + n * (h + q['joint']) for h in q['h']]
    n = max(i for i in range(1, 12) if tops(i)[1] < under)
    assert tops(n + 1)[0] > under and tops(n)[0] + MB_STEP > 72, tops(n)          # R307.2: 6 ft over the bath floor
    return dict(courses=n, top=tops(n), under=[under - z for z in tops(n)[::-1]], low=low)


def _ends(m, run):
    """s of the run's inside corners, block face."""
    g, t = m.geo[run], []
    for q in gen_cmu2.offset_outline(m, m.t):
        r_ = (q[0] - g['p0'][0], q[1] - g['p0'][1])
        if abs(r_[0] * g['n'][0] + r_[1] * g['n'][1] - m.t) < 0.02:
            t.append(r_[0] * g['u'][0] + r_[1] * g['u'][1])
    return min(t), max(t)


BD_ENDS = lambda m: _ends(m, 'BD')
S2_END_S = lambda m: _ends(m, 'S2')[1]


def write_grab_bars(m: Model, doc, sheet_of):
    import gen_struct as st
    global MB_DOOR_FROM_S2, HB_SIDES
    d9 = next(o for o in door_openings(m) if o['mark'] == 'D9')
    MB_DOOR_FROM_S2 = d9['refs'][1] - d9['s'][1]        # to S2's finish face
    HB_SIDES = (d.HB_TOILET_S, d.KIT_Y - d.MB_Y - d.T6 - d.HB_TOILET_S)     # to the S, N finish faces
    assert min(HB_SIDES) >= 15 and MB_DOOR_FROM_S2 > 36 + 2, (HB_SIDES, MB_DOOR_FROM_S2)
    sh = new_sheet(doc, fields('A-401', sheet_of, 'BATH ELEVATIONS',
                               'Blocking for later grab bars; shower tile',
                               scale='As noted'), notes=[
        ('BLOCKING (WOOD WALLS)', [
            'Voluntary accessibility (G-001 note 1): blocking now, so that bars can be '
            'added later without opening walls. DASHED BARS: LATER, by the owner.',
            'Solid 2x10 (or 2x12) blocking, flat between studs, flush with the stud '
            'face, centred at 34" AFF (a 2x10 spans about 29-3/8" to 38-5/8") along '
            'every bath wall shown; '
            'in the shower add a 2x10 band at 60"-84" (hand-shower slide bar) and '
            'full-height 2x6 blocking at the corners.',
            'Bars and fasteners for 250 lbf in any direction (ADA 609.8 basis), '
            '1-1/2" dia., 1-1/2" clear of the wall.',
            'Mark the blocking on a photo record before the plywood (by the owner, G-002) / backer goes on.']),
        ('BLOCK WALLS', [
            'S2 behind the toilet, NE in the shower: the cells behind the bar ends are filled with grout from the slab to '
            f'{fmt_fi(st.GRAB_Z)}, no bar (grey here, GB on S-302). Done while the block goes up.']),
        ('TOILETS', [
            f'Both: Glacier Bay N2428E-17, {d.TOILET["w"]:g}" x {d.TOILET["d"]:g}" x '
            f'{d.TOILET["h"]:g}" high, rim {d.TOILET["rim_z"]:g}" + {d.TOILET["seat"]:g}" seat, '
            f'{d.TOILET["rough_in"]:g}" rough-in. Rear bars: top at 36", over the tank.'])])
    related = [
        ('MASTER BATH', [
            'Shower valve on the bath / bedroom wall, mid-shower (1, P-101), 38"-48" AFF; '
            'hand shower 12" S (right) of it on a slide bar, 59" hose (ADA 608.6 basis).',
            'Toilet: the bath / closet wall is parallel to its axis, 18" from the '
            f'centreline; the barn door opening ends {fin(MB_DOOR_FROM_S2)} from S2. '
            'Bars: side 24", 12"-36" from S2 (1; no 42" bar); rear on S2 optional (3).']),
        ('HALF BATH', [
            f'Toilet: centred, {fin(HB_SIDES[0])} to each side wall (15" min., FBC-P 405.3.1). '
            f'Side bars: 24" on the S wall (5), 18" on the N wall (6), '
            f'{fin(sum(HB_SIDES) - 6)} clear between them.',
            'N wall: the wall niche of the living room (A-403) takes the stud bay behind the bar, so its '
            'blocking is a 2x10 at the back of the niche\'s lined space. Bar screws 2" long at most.']),
        ('SINKS (8, 9)', [
            f'Half bath: {d.HB_SINK["name"]}, on 2x8 blocking (A-403). Master bath: {d.MB_SINK["name"]}, bolted to the block. '
            f'Faucets: {d.BATH_FAUCET["name"]} or equal, {d.BATH_FAUCET["about"]}, no deck plate. No mirrors: the owner hangs framed ones after move-in.'])]
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    mb = gf.part_by_id('P-MB-N')
    f = shower_facts(m)
    A, B, u = f['leg2']
    # wall lengths (finish faces)
    a2, b2 = gen_cmu2.leg_face(mb, 2, 1)                      # bath face of leg 2
    t2 = (a2[0] - A[0]) * u[0] + (a2[1] - A[1]) * u[1]       # its corner, off the centreline's
    L2 = f['door'][1] - t2 + MB_DOOR_FROM_S2                 # to S2's finish face
    a1, b1 = gen_cmu2.leg_face(mb, 1, 1)                      # bath face of leg 1
    L1 = math.dist(a1, b1)
    d0, d1 = (t - t2 for t in f['door'])         # along the bath face
    sh_end = f['edge_end'] - t2
    H = 100.0
    det = Det(24, Q=10)
    # 1: leg 2 bath face (looking E): N end at left
    tlet = m.pt('S2', d.MB_TOILET_S, m.t_in)
    ps = (MB_FACE_Y - d.SHOWER_PIPE['y']) / -d._L2U[1]    # overhead pipe, from the N wall face
    so = spout_point()[0] - (shower_valve()[0] - shower_valve()[1])   # catch box outlet
    sv = shower_valve()[1]                       # valve centre from the N wall face
    t_from_s2 = L2 - 18 - mb.t / 2 * 0          # toilet centreline 18" from leg 2 face
    tl = shower_tile(m)
    top = sum(tl['top']) / 2
    tile = lambda a, b: ('tile', a, b, top, d.SHOWER_TILE['w'] + 0.125, 12.03)
    edge = lambda a, b: ('line', a, top, b, top, '#2f6283')              # over the blocking
    items = [
        tile(0, sh_end),
        ('block', 0, sh_end, 30, 40, 'shower 2x10 @ 34"'),
        ('block', 0, sh_end, 60, 84, ''), ('text', 20.6, 61.0, '2x10 slide bar'),
        ('open', d0 + d.BARN['jamb'], d1 - d.BARN['jamb'], 0, d.BARN['opening'][1], 'BARN DOOR\nOPENING\n(A-104)'),
        ('block', d1 + 1, L2, 30, 40, '2x10 @ 34"'),
        ('wc', L2 - d.TOILET_GAP, 'side', 'toilet'),
        ('bar', L2 - 36, L2 - 12, 34.5, '24" side bar'),
        ('vbar', 6, 36, 72, ''), ('text', 10, 75, 'vertical bar'),
        ('rail', sv + HAND_S, 48, 66, ''), ('text', 22, 55, 'hand shower'),
        ('block', ps - 5, ps + 5, *PIPE_BLOCK, ''),  # solid blocking, overhead pipe
        ('fix', ps - 1.75, ps + 1.75, d.SHOWER_PIPE['z'] - 1.5, d.SHOWER_PIPE['z'] + 1.5, ''),
        ('text', ps + 19, 91, 'overhead pipe'),
        ('block', sv - 10, sv + 10, 40, 48, ''),     # valve backing
        ('fix', sv - 7, sv + 7, 41, 48, 'valve'),
        ('fix', so - 0.6, so + 0.6, XS_SPOUT['z'] - 0.6, XS_SPOUT['z'] + 0.6, ''),
        ('fix', d1 + 4.1, d1 + 7.9, 46.1, 49.9, ''),                    # $j $k, and the ERV timer beside it
        ('fix', d1 + BOOST_MB_T - d.MB_DOOR[1] - BOOST_BOX[0] / 2, d1 + BOOST_MB_T - d.MB_DOOR[1] + BOOST_BOX[0] / 2,
         46.1, 49.9, ''), ('text', d1 + 21.0, 57.0, '$j $k, BOOST;'), ('text', d1 + 21.0, 52.3, 'under: FAN, BT2'),
        ('fix', d1 + 4.85, d1 + 7.15, FAN_SW_Z - 1.875, FAN_SW_Z + 1.875, ''),
        ('fix', d1 + BOOST_MB_T - d.MB_DOOR[1] - 1.15, d1 + BOOST_MB_T - d.MB_DOOR[1] + 1.15, BT2_Z - 1.875, BT2_Z + 1.875, ''),
        ('text', so + 18, 23, 'shutoff drain, 28" (P-103)'), edge(0, sh_end),
        ('text', d1 - 4, 87, 'plywood, to the ceiling'),
    ]
    elev_wall(det, 0, L2, H, '1  MB: BATH / CLOSET WALL, looking E',
              items, 'N (shower) at left; S2 at right')
    # 2: leg 1 bath face (shower back wall, looking N)
    ox2 = L2 + 25
    items = [tile(0, L1), ('block', 0, L1, 30, 40, '2x10 @ 34"'), ('block', 0, L1, 60, 84, '2x10 slide bar'),
             ('bar', 2, 38, 34.5, '36" bar'), edge(0, L1), ('text', L1 / 2, 87.0, 'top of the tile')]
    elev_wall(det, ox2, L1, H, '2  MB: N WALL, looking N', items, 'NE at left')
    # 3: S2 rear of the master bath toilet (CMU)
    ox3 = ox2 + L1 + 25
    L3 = 48.0
    x3 = lambda s: 20.0 + s - d.MB_TOILET_S                      # S2 runs W, to the right here
    L3 = x3(S2_END_S(m))
    items = [*[('grout', max(x3(s) - st.CELL_HALF, 0), x3(s) + st.CELL_HALF, 0, z) for r_, s, z in st.grab_cells(m) if r_ == 'S2'],
             ('grout', 20.0 + 9.0, L3, 0, H), ('text', L3 - 4.5, 70.0, 'solid'), ('text', L3 - 4.5, 65.5, 'corner'),
             ('bar', 8, 32, REAR_BAR_Z, ''), ('text', 20, 43.5, '24" rear bar (optional)'),
             ('wc', 20, 'front', 'toilet')]
    elev_wall(det, ox3, L3, H, '3  MB: S2 (CMU) AT TOILET', items, 'looking S')
    # 7: the shower's W wall: the block (NE) from the angled corner, then the frame end of leg 0
    ys = gen_cmu2.offset_outline(m, m.t)
    y_c = min((q for q in ys if abs(q[0] - (d.NE_IN + d.INT_SKIM)) < 0.05), key=lambda q: q[1])[1]
    L8, Lb = MB_FACE_Y - y_c, d.NT_IN + d.INT_SKIM - y_c
    zb = m.cmu_top('NE', 10.0)
    s0_ = y_c - m.geo['NE']['p0'][1]                              # NE's s at the angled corner's finish
    items = [tile(0, L8), *[('grout', s - s0_ - st.CELL_HALF, s - s0_ + st.CELL_HALF, 0, z) for r_, s, z in st.grab_cells(m) if r_ == 'NE'],
             ('bar', 12 - s0_, 36 - s0_, 34.5, ''), ('text', 24 - s0_, 38.5, '24" bar'), ('dash', 0, zb, Lb, zb, '#777'), ('dash', Lb, 0, Lb, H, '#c0392b'),
             edge(0, L8), ('text', Lb / 2, 50, 'BLOCK (NE)'), ('text', Lb / 2, 45.5, 'leveled with mortar'),
             ('text', (Lb + L8) / 2, 50, 'frame'), ('text', 16, 94.5, 'poured beam'), ('text', 16, 84.4, 'block'),
             ('fix', d.SHOWER_PIPE['y'] - y_c - 1.75, d.SHOWER_PIPE['y'] - y_c + 1.75, d.SHOWER_PIPE['z'] - 1.5,
              d.SHOWER_PIPE['z'] + 1.5, ''), ('text', Lb / 2, 14, 'dashed red: soft joint')]
    elev_wall(det, ox3 + 48.0 + 18, L8, H, '7  MB: SHOWER W WALL', items, 'angled corner at left; N wall at right', marks=False)
    # 4: half bath, P-HB-E (toilet rear) + side walls in one strip
    hb = gf.part_by_id('P-HB-E')
    Lh = math.dist(*hb.pts)
    ox4 = 0.0
    det2 = Det(24, Q=10)
    items = [('block', 0, Lh, 30, 40, ''), ('text', Lh / 2, 36.8, '2x10 @ 34"'),
             ('bar', Lh - d.HB_TOILET_S - 12, Lh - d.HB_TOILET_S + 12, REAR_BAR_Z, '24" rear bar (future)'),
             ('wc', Lh - d.HB_TOILET_S, 'front', 'toilet')]
    elev_wall(det2, ox4, Lh, H, '4  HB: E WALL', items, 'S at right')
    Ls = 40.0                                    # of each side wall, from the E wall's finish
    items = [('block', 0, Ls, 30, 40, '2x10 @ 34"'), ('bar', *d.HB_BAR_S, 34.5, '24" side bar')]
    elev_wall(det2, Lh + 24, Ls, H, '5  HB: S WALL', items, 'E at left', marks=False)
    # 6: N wall, E at right: D5, the cove behind (A-403), the switches
    f = cove_facts()
    e_ = lambda s: (d.HB_E_X - d.T6 / 2) - (d.W_IN + s)        # P-KIT-S s -> from the E wall's finish
    X = lambda e: Ls - e
    (c0, c1), sw = (e_(s) for s in d.COVE['bay']), e_(d.HB_SWITCH_S)
    items = [('open', 0, X(d.HB_DOOR_OFF), 0, d.INT_DOOR['ro_h'], 'D5'),
             ('block', X(d.HB_DOOR_OFF), X(c1), 30, 40, ''),     # door studs, then blocking
             ('fix', X(c0), X(c1), *d.COVE['z'], ''), ('text', X((c0 + c1) / 2), 57.5, 'niche'),
             ('text', X((c0 + c1) / 2), 53.5, 'behind'), ('text', X((c0 + c1) / 2), 49.5, '(A-403)'),
             ('fix', X(sw) - 1.9, X(sw) + 1.9, 46.1, 49.9, ''),
             ('fix', X(sw) - BOOST_BOX[0] / 2, X(sw) + BOOST_BOX[0] / 2, BOOST_HB_Z - BOOST_BOX[1] / 2,
              BOOST_HB_Z + BOOST_BOX[1] / 2, ''), ('text', X(sw) + 8.0, 68.0, '$i $m, BOOST'),
             ('bar', X(d.HB_BAR_N[1]), X(d.HB_BAR_N[0]), 34.5, ''),     # its label under it: BOOST is over it
             ('text', X(sum(d.HB_BAR_N) / 2), 30.6, '18" side bar')]
    elev_wall(det2, Lh + 24 + Ls + 8, Ls, H, '6  HB: N WALL', items, 'E at right', marks=False)
    # 8: half bath, the sink on P-HALL-E, looking W: S at left
    ox8, a8 = Lh + 24 + 2 * Ls + 8 + 16, d.INT_SKIM
    L8b, X8 = PHE_L - a8, lambda s: s - a8
    q = d.HB_SINK
    vi = next(w[0][2] for w in WALL_LIGHTS if w[1] == 'Vi')
    items = [*[('block', X8(a), X8(b), *PHE_SINK_BLK_Z, '') for a, b in PHE_SINK_BLK],
             ('solid', X8(PHE_SINK_S), X8(PHE_SINK_S) + q['w'], q['rim'] - q['h'], q['rim'], ''),
             ('text', X8(PHE_SINK_S) + q['w'] / 2, 23.5, f'sink, rim {fmt_fi(q["rim"])}'),
             ('fix', X8(PHE_REC14_S) - 1.15, X8(PHE_REC14_S) + 1.15, PHE_REC14_Z - 1.9, PHE_REC14_Z + 1.9, ''),
             ('text', X8(PHE_REC14_S) + 1.0, PHE_REC14_Z + 5.0, f'14, {fmt_fi(PHE_REC14_Z)}'),
             ('fix', *(X8(vi) + e * d.LIGHT_BAR['w'] / 2 for e in (-1, 1)), *(PHE_VI_Z + e * d.LIGHT_BAR['h'] / 2 for e in (-1, 1)), ''), ('text', X8(vi), PHE_VI_Z + 5.0, f'light Vi, {fmt_fi(PHE_VI_Z)}'),
             ('text', X8(vi), 60.0, 'no mirror')]
    elev_wall(det2, ox8, L8b, H, '8  HB: SINK WALL', items, 'looking W: S at left', marks=False)
    # 9: master bath sink wall BD, looking SW: S2 at left, the shower at right
    b0, b1 = BD_ENDS(m)
    ox9, X9 = ox8 + L8b + 22, lambda s: s - b0
    w3, q = m.op_s['W3-MB'], d.MB_SINK
    o3 = next(o for o in m.openings if o.id == 'W3-MB')
    sl, pc = X9(d.MB_LAV_S) - q['w'] / 2, X9(d.MB_PED_S)
    items = [('open', X9(w3[0]), X9(w3[1]), o3.sill, o3.head, 'W3-MB'),
             ('solid', pc - 4.85, pc + 4.85, 0, 28.0, ''), ('solid', sl, sl + q['w'], q['h'] - 5.5, q['h'], ''),
             ('text', pc - 13.5, 14.0, 'pedestal'), ('text', pc + 5, 21.5 + 14.5, f'sink, rim {fin(q["h"])}'),
             *[('solid', X9(s_) - d.MB_EMT['od'] / 2, X9(s_) + d.MB_EMT['od'] / 2, z_, H, '')            # the conduits, on the block
               for s_, z_ in ((d.MB_REC_S, REC_MB_Z + 2.25), (d.MB_LIGHT['s'], d.MB_LIGHT['z'] + d.LIGHT_BAR['h'] / 2))],
             ('text', X9((d.MB_REC_S + d.MB_LIGHT['s']) / 2), 93.0, 'EMT,'), ('text', X9((d.MB_REC_S + d.MB_LIGHT['s']) / 2), 89.0, 'painted'),
             ('solid', X9(d.MB_REC_S) - 1.375, X9(d.MB_REC_S) + 1.375, REC_MB_Z - 2.25, REC_MB_Z + 2.25, ''),
             ('text', X9(d.MB_REC_S) + 10.0, REC_MB_Z - 0.5, f'14, {fmt_fi(REC_MB_Z)}'),
             ('fix', *(X9(d.MB_LIGHT['s']) + e * d.LIGHT_BAR['w'] / 2 for e in (-1, 1)),
              *(d.MB_LIGHT['z'] + e * d.LIGHT_BAR['h'] / 2 for e in (-1, 1)), ''),
             ('text', X9(d.MB_LIGHT['s']), d.MB_LIGHT['z'] - 7.0, f'light Lj, {fmt_fi(d.MB_LIGHT["z"])}'),
             ('text', X9(84.0), 93.0, 'later fan:'), ('text', X9(84.0), 89.0, 'in the ceiling'),
             ('text', X9(d.MB_PED_S), 62.0, 'no mirror'), ('text', X9(sum(w3) / 2), 24.0, 'block: bath paint'), ('text', X9(sum(w3) / 2), 20.0, '(A-602)')]
    elev_wall(det2, ox9, b1 - b0, H, '9  MB: SINK WALL (BLOCK BD)', items, 'looking SW: S2 at left; shower at right', marks=False)
    det2.line([(Lh + 24 + Ls + 8 + X(sw), z_) for z_ in (67.0, 49.9)], stroke='#555', sw=0.6)
    rr = fitz.Rect(dr.x0 + 20 * U, dr.y0 + 30 * U, dr.x1 - 20 * U, dr.y0 + dr.height * 0.48)
    place_svg(page, det.svg(), rr, k=det.k, align='top')           # its title over it: the shower notes are below
    pen.text((dr.x0 + 8 * U, dr.y0 + 14 * U), 'MASTER BATH ELEVATIONS', 10, 'tbb')
    pen.text((dr.x0 + 8 * U, dr.y0 + 26 * U), scale_label(24, ''), 8)
    rr = fitz.Rect(dr.x0 - 6 * U, dr.y0 + dr.height * 0.60, dr.x1 - 20 * U, dr.y1 - 20 * U)
    hb_r = place_det(sh, det2, rr, 'HALF BATH; MASTER BATH SINK WALL', '', align='top',
                     halign='left', title_x=dr.x0 + 8 * U)
    q = d.SHOWER_TILE
    rest = notes_block(pen, fitz.Rect(dr.x0 + 8 * U, dr.y0 + dr.height * 0.362, dr.x0 + dr.width * 0.462, dr.y0 + dr.height * 0.59), [
        ('SHOWER WALLS (details 1, 2, 7)', [
            f'TILE: 12 x 24 rectified ceramic or porcelain, laid flat, stacked, {fin(q["joint"])} joints. {tl["courses"]} courses, whole '
            f'at the lowest floor, cut to the slope elsewhere: top about {fmt_fi(round(tl["top"][0]))} to '
            f'{fmt_fi(round(tl["top"][1]))} AFF, {math.floor(tl["under"][0])}" to {math.ceil(tl["under"][1])}" under the overhead pipe. '
            'Metal trim on the top edge, sealed.',
            f'FRAME: cement backer board, HardieBacker 500 or equal, not plywood (R702.4.2), up to the ceiling. BLOCK: no board; '
            f'about {fin(q["level"])} of mortar to level it. Set the {fin(L8 - Lb)} frame end so that its board is flush '
            f'with the mortar: studs about {fin(round((q["board"] - q["level"]) * 16) / 16)} behind the block.',
            'MEMBRANE on both, up to the top of the tile. SOFT JOINT: silicone in the grout color, no grout, where block meets '
            'frame and in every inside corner, on up through the finish.',
            'ABOVE THE TILE: thin cement skim coat over board, block and beam (board joints taped in mortar), then '
            f'bath paint, color {d.LIMEWASH_HIGH["color"].upper()} (A-602). From the barn door jamb on: plywood to the ceiling.'])], cols=2)
    assert not rest, rest
    rest = notes_block(pen, fitz.Rect(dr.x0 + dr.width * 0.49, dr.y0 + dr.height * 0.362, dr.x1 - 10 * U, dr.y0 + dr.height * 0.59), related, cols=2)
    assert not rest and not sh['overflow'], (rest, sh['overflow'])
    limewash_links(page)
    choice_links(page, 'BATH_FAUCET')
    return sh


# ==========================================================================
# P-101 domestic water: cold, hot, hot-water recirculation
# ==========================================================================
C_HW, C_CW, C_RC = '#c0392b', '#1f6fd1', '#b03a7a'
PIPE_OFF = 1.6                       # hot / cold / return side by side in a 2x6 wall (plan in.)
C_MIX = '#7d3cb5'                    # mixed water, shower valve to heads
C_EOR = '#d35400'                    # marked for the engineer's approval
MB_STUB_Y = 8.75                     # MB sink H / C / R risers, off the BD finish face:
                                     # inside the pedestal, in front of the trap
MB_DROP_Y = 3.4                      # its drain riser: at the pedestal's open back
DOOR_BAY = 7.5                       # riser N of the barn door RO: king + jack studs (3")
                                     # + half the bundle + room to work
MB_NB = (d._L2U[1], -d._L2U[0])      # out of the bath / bedroom wall into the bath
MB_FACE_Y = d.MB_Y - d.T6 / 2        # bath face of the master bath N wall
HAND_S = 12.0                        # hand shower slide bar, S (right) of the valve (Dec 24, owner)
XSHOWER_S = 28.0                     # hose bibb/rinse station: SHWR's centre, off the notch corner
HB_Z = d.HB_ABOVE + d.HB_UP - d.FF_GRADE       # HB-1, HB-2: sleeve and bibb, AFF
HB2_OFF = 1.5                        # HB-2 E of the bath / closet wall's centre: its pipe stays in that wall
PIPE_R6 = 4.25                       # under the slab: outside of the R-6 bundle to the hot line
PIPE_COVE = 3.0                      # hot line in a cove box: off the wall finish face
FTG_CLEAR = 3.0                      # under-slab pipe (its outside) to the thickened
                                     # edge's inside face, min.: no pipe along it (FBC-P 307.5)


def ftg_inner(m: Model):
    """The thickened slab edge's inside face, a closed ring (plan in.):
    EDGE_W in from the exterior block face."""
    return gen_cmu2.offset_outline(m, d.EDGE_W)


def ftg_clear(ring, p, r=0.0):
    """Clearance (in.) from a pipe of radius r at p to the slab edge's inside
    face (ring from ftg_inner): + inside of it, <= 0 over it."""
    def seg(a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        L2 = dx * dx + dy * dy or 1.0
        t = max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2))
        return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)
    dmin = min(seg(a, b) for a, b in zip(ring, ring[1:] + ring[:1]))
    return (dmin if gen_cmu2.inside_ring(p, ring) else -dmin) - r


def offset_pline(pts, off):
    """Polyline offset by off to the left of its direction (mitred)."""
    out = []
    n = len(pts)
    for i in range(n):
        segs = []
        if i > 0:
            segs.append((pts[i - 1], pts[i]))
        if i < n - 1:
            segs.append((pts[i], pts[i + 1]))
        ns = []
        for a, b in segs:
            L = math.dist(a, b)
            ns.append((-(b[1] - a[1]) / L, (b[0] - a[0]) / L))
        nx, ny = sum(q[0] for q in ns), sum(q[1] for q in ns)
        Ln = math.hypot(nx, ny)
        nx, ny = nx / Ln, ny / Ln
        k = 1.0 / max(nx * ns[0][0] + ny * ns[0][1], 0.3)
        out.append((pts[i][0] + nx * off * k, pts[i][1] + ny * off * k))
    return out


def hb1_s():
    """W run s of hose bibb HB-1: the middle of the first 8" module (grid from
    the SW corner) whose inside face lies wholly N of P-WH's WH-room face."""
    wh = gf.part_by_id('P-WH')
    y = wh.pts[0][1] + wh.t / 2
    return (math.ceil(y / 8.0 - 1e-9) * 8.0) + 4.0


def hb2_s(m: Model):
    """S2 run s of hose bibb HB-2: straight out of the bath / closet wall's last stud bay, in one block cell."""
    g = m.geo['S2']
    return (d._L2B[0] - g['p0'][0]) * g['u'][0] + (d._L2B[1] - g['p0'][1]) * g['u'][1] - HB2_OFF


def rinse_z(m: Model):
    """The hose bibb/rinse station AFF: HB_ABOVE over the notch slab there."""
    y = m.pt('NE', m.geo['NE']['L'] - XSHOWER_S, 0)[1]
    return gen_cmu2.door_slabs(m)[1]['z'](y) + d.HB_ABOVE


def shower_valve():
    """(t, s) of the master bath shower valve on the bath / bedroom wall
    (P-MB-N leg 2): the middle of the shower's extent along that wall, from
    the N wall face to the shower edge at the barn door's N jamb (Dec 24,
    owner).  t from the leg's corner point, s from the N wall face."""
    a, _b = gen_cmu2.leg_face(gf.part_by_id('P-MB-N'), 2, 1)
    u = d._L2U
    t = lambda p: (p[0] - d.MB_CORNER[0]) * u[0] + (p[1] - d.MB_CORNER[1]) * u[1]
    mid = (t(a) + t(d.SHOWER_END)) / 2
    return mid, mid - t(a)


def mb_sink_s(x):
    """s along BD of a point x in. from the master bath sink's left (S) end."""
    return d.MB_LAV_S - d.MB_SINK['w'] / 2 + x


def plumb_points(m: Model):
    """Fixture supply points (plan in.) and the hot trunk, routed HIGH
    (Dec 20 owner): in the LED cove boxes where a cove runs (kitchen W wall,
    over the range vent; the kitchen face of P-KIT-S), otherwise in
    the frame walls: WH -> P-WH -> out into the kitchen W cove -> E in the P-KIT-S cove (over
    the laundry and half bath doors) -> through P-KIT-S, down P-HB-E -> E in
    P-MB-N leg 1 and S in leg 2 (the bath / bedroom wall), past the shower
    valve and the overhead pipe (the rinse station's cold teed off into it), to the
    stud bay N of the barn door -> down and under the slab, FTG_CLEAR off the slab edge, to
    the master bath sink on the CMU pier (loop end), the last leg square to BD,
    rising inside the pedestal.  Returns (pts, trunk, n_wall,
    cove): trunk[:n_wall] is above the slab, the rest under it; trunk
    indices cove[0]..cove[1] are in the cove boxes."""
    env = d.INSUL_T + d.EIFS_T
    # MB sink stubs: up inside the pedestal, in front of the trap; the turn
    # square to BD (lav_q) keeps the H / C / R bundle FTG_CLEAR off the slab edge
    ftg_in = d.EDGE_W
    lav_mb = at_run(m, 'BD', d.MB_PED_S, MB_STUB_Y)[0]
    lav_q = at_run(m, 'BD', d.MB_PED_S, ftg_in + FTG_CLEAR + PIPE_R6 - m.t_in)[0]
    corner = d.MB_CORNER
    turn = add(corner, d._L2U, d.MB_DOOR[0] - DOOR_BAY)     # stud bay N of the barn door
    # tank supply 6" to the LEFT of the bowl centre as you face the toilet
    # (fill valve side), which on S2 is toward the service riser (-s)
    wc_mb = at_run(m, 'S2', d.MB_TOILET_S - 6, 6)[0]
    kw = gf.part_by_id('P-KIT-W')
    kit = gf.part_by_id('P-KIT-S')
    hall = gf.part_by_id('P-HALL-E')
    hbe = gf.part_by_id('P-HB-E')
    wh_w = gf.part_by_id('P-WH')
    xk, yk = kw.pts[0][0], kit.pts[0][1]
    hx, ex, my = hall.pts[0][0], hbe.pts[0][0], d.MB_Y
    g2 = m.geo['S2']
    s_j = ((d._L2B[0] - g2['p0'][0]) * g2['u'][0] + (d._L2B[1] - g2['p0'][1]) * g2['u'][1])
    riser = add(d._L2B, d._L2U, d.DT - 4.0)        # 4" in from the S2 block face
    pts = dict(
        wh=d.WH_AT, wh_in=(d.WH_AT[0] - 8.0, d.WH_AT[1] - 8.0), shutoff=riser,
        svc=m.pt('S2', s_j, -env - 14), svc_j=m.pt('S2', s_j, 0.0),
        # one H + C drop, straight down off the wall lines (Dec 25) in the chase N of the
        # refrigerator; its stops on the chase's face; flex along the wall to the
        # sink (bowl centre), the open space (C) and the refrigerator's ice maker (C)
        kdrop=(d.W_IN + d.INT_SKIM + d.WATER_CHASE[1] + 3.1, d.WATER_CHASE_S + d.WATER_CHASE[0] / 2),
        sink=(18.5, d.KIT_SINK_S - 22.5 + 1.5 + 9.0), dw=(18.5, d.KIT_DW_S),
        ref=(18.5, d.KIT_REF_S),
        laundry=(hx, 128.0), wc_hb=(ex - d.T6 / 2 - 4, d.MB_Y + d.T6 / 2 + 24),
        shower=add(add(corner, d._L2U, shower_valve()[0]), MB_NB, d.T6 / 2 - 0.5),
        hand=add(add(corner, d._L2U, shower_valve()[0] + HAND_S), MB_NB, d.T6 / 2 - 0.5),
        xstop=add(add(corner, d._L2U, sum(XS_ACCESS[:2]) / 2), MB_NB, -d.T6 / 2),
        xshower=m.pt('NE', m.geo['NE']['L'] - XSHOWER_S, -env - 3),
        lav_mb=lav_mb, lav_q=lav_q, turn=turn, hbe2=corner, wc_mb=wc_mb,
        # HB-1 (Dec 20 (2)): mid the first full 8" module whose inside face is
        # all inside the WH room (N of P-WH's WH-side face), fed in the WH room
        hb1=m.pt('W', hb1_s(), -env - 3), hb2=m.pt('S2', hb2_s(m), -env - 3),
        hall=(hx, yk), hbe=(ex, my), xk=xk, yk=yk, wh_wall=wh_w.pts[0][1])
    # kitchen W cove: stacked on the wall, behind the later exhaust duct (gen_hpwh.water; drawn
    # side by side, the cold 3/4" off the finish), out of P-WH
    xc = d.W_IN + d.INT_SKIM + 0.75 + PIPE_OFF
    yc = yk + kit.t / 2 + PIPE_COVE                    # kitchen cove, off P-KIT-S
    pts.update(xc=xc, yc=yc)
    trunk = [(d.WH_AT[0], d.WH_AT[1] - d.WH_LATER['d'] / 2 + 1.0), (d.WH_AT[0], wh_w.pts[0][1]), (xc, wh_w.pts[0][1]),
             (xc, yc), (ex, yc), (ex, yk), (ex, my), corner, turn, lav_q, lav_mb]
    return pts, trunk, 9, (2, 4)


def plumb_lines(m: Model):
    """{'H': hot supply, 'R': recirc return, 'C': cold} polylines, the
    branches [(kind, pts)], and the under-slab pieces ('slab': [pts])."""
    pts, tr, nw, cove = plumb_points(m)
    H = list(tr)
    R = offset_pline(tr, PIPE_OFF)
    mb = gf.part_by_id('P-MB-N')
    leg2 = mb.pts[2:]                                  # bath / bedroom leg, N -> S2
    # cold: WH inlet <- P-KIT-W <- P-KIT-S <- P-HB-E <- P-MB-N leg 1 <- over
    # the barn door in leg 2 <- the service riser at S2 (listed from the WH)
    cpath = tr[1:7] + [leg2[0], leg2[1]]
    C = offset_pline(cpath, -PIPE_OFF)
    C = [pts['wh_in'], (C[0][0], pts['wh_in'][1])] + C[:-1] + [pts['shutoff']]
    xk, yk, hx, ex, my = pts['xk'], pts['yk'], pts['hall'][0], pts['hbe'][0], pts['hbe'][1]
    xc, yc = pts['xc'], pts['yc']
    o = PIPE_OFF
    br = []
    # kitchen: ONE H + C drop from the W cove beside the refrigerator (cold is the
    # wall-side line, x - o); flex connectors run along the wall, low, to the
    # sink (H + C), the ice maker under the counter (C) and the refrigerator (C)
    q = pts['kdrop']
    stops = {}
    for k_ in 'HC':
        x = xc - (o if k_ == 'C' else 0.0)
        stop = (q[0], q[1] + (1.5 if k_ == 'H' else -1.5))
        br.append((k_, [(x, q[1]), stop]))
        stops[k_] = stop
    flex = []
    for key, kinds in (('sink', 'HC'), ('dw', 'C'), ('ref', 'C')):
        for k_ in kinds:
            yy = pts[key][1] + (1.5 if k_ == 'H' else -1.5)
            xf = q[0] - (1.5 if k_ == 'C' else 0.0)
            flex.append((k_, [stops[k_], (xf, stops[k_][1]), (xf, yy), (pts[key][0], yy)]))
    # laundry + half bath lav: from the P-KIT-S cove through the wall and
    # down P-HALL-E, one stud bay
    q = pts['laundry']
    br.append(('H', [(hx, yc), (hx, yk), (q[0], q[1])]))
    br.append(('C', [(hx + 2, yc - o), (hx + 2, yk), (q[0] + 2, q[1])]))
    # half bath toilet, cold, off P-HB-E
    br.append(('C', [(ex - o, pts['wc_hb'][1]), pts['wc_hb']]))
    # shower valve on P-MB-N leg 2: H + C teed off the trunks passing behind it
    t_ = shower_valve()[0]
    for k_, ds, dn in (('H', -o, 0.0), ('C', o, o)):
        q = add(pts['hbe2'], d._L2U, t_ + ds)
        br.append((k_, [add(q, MB_NB, dn), add(q, MB_NB, d.T6 / 2 - 0.5)]))
    # cold to the MB sink: teed off the cold trunk in leg 2, down with the hot
    cl = offset_pline(tr[nw - 2:], -o)[1:]
    # the hose bibb/rinse station (cold only, CMU2-22): teed off in leg 2 into the overhead
    # shower pipe, through the NE block, then S and down on the wall face
    q = pts['xshower']
    y0 = d.SHOWER_PIPE['y']
    def in_leg2(y, dn):                                # a line dn off leg 2's centre, at plan y
        p_ = add(pts['hbe2'], MB_NB, dn)
        return add(p_, d._L2U, (y - p_[1]) / d._L2U[1])
    br.append(('C', [in_leg2(y0 - 1.0, o), (q[0], y0 - 1.0), q]))
    # mixed water: the valve to the overhead head, and to the hand shower S of it
    vq, dn = pts['shower'], d.T6 / 2 - 0.5
    mix = [[vq, in_leg2(y0, dn), (d.SHOWER_PIPE['head'][0], y0)], [vq, pts['hand']]]
    # master bath toilet + the S2 hose bibb, cold, off the service riser
    br.append(('C', [pts['shutoff'], pts['wc_mb']]))
    br.append(('C', [pts['shutoff'], pts['hb2']]))
    # W hose bibb HB-1, cold, through the W wall in the WH room off the WH inlet
    br.append(('C', [pts['wh_in'], (pts['wh_in'][0], pts['hb1'][1]), pts['hb1']]))
    slab = [H[nw - 1:], R[nw - 1:], cl]
    return dict(H=H, R=R, C=C, br=br, pts=pts, slab=slab, cl=cl, n_wall=nw, cove=cove,
                flex=flex, mix=mix)


def eor_mark(v, m, d0):
    """P-101 / P-102: the slab edge's inside face at the master bath sink and
    the mark on its pipes there, for the EOR's approval; d0: the pipes' start
    off the BD finish face.  Returns the callout point."""
    e = d.EDGE_W - m.t_in                                  # its inside face off the finish face
    a, b = (at_run(m, 'BD', d.MB_PED_S + s, e)[0] for s in (-15, 19))
    v.pline([a, b], stroke='#555', sw=1.0, extra='stroke-dasharray="6 3"')
    q = [at_run(m, 'BD', d.MB_PED_S + s, y)[0]
         for s, y in ((-4.6, d0), (4.6, d0), (4.6, 12.0), (-4.6, 12.0))]
    v.pline(q + [q[0]], stroke=C_EOR, sw=1.6, extra='stroke-linejoin="round"')
    return q[0]


PLUMB_FIXTURES = [   # (fixture, hot, cold, branch, WSFU private) FBC-P Table E103.3(2)
    ('Kitchen sink', 'yes', 'yes', '1/2"', 1.4),
    ('Ice maker: cold stop', '', 'yes', '3/8"', 1.4),
    ('Refrigerator ice maker', '', 'yes', '1/4"', 0.0),
    ('Clothes washer (box)', 'yes', 'yes', '1/2"', 1.4),
    ('Half bath lavatory', 'yes', 'yes', '3/8"', 0.7),
    ('Half bath toilet (tank)', '', 'yes', '3/8"', 2.2),
    ('Shower: overhead + hand (diverter)', 'yes', 'yes', '1/2"', 1.4),
    ('Hose bibb/rinse station', '', 'yes', '1/2"', 1.0),
    ('Master bath lavatory (loop end)', 'yes', 'yes', '3/8"', 0.7),
    ('Master bath toilet (tank)', '', 'yes', '3/8"', 2.2),
    ('Hose bibbs BIB-1, BIB-2', '', 'yes', '1/2"', 3.5),
]


def write_plumbing(m: Model, doc, sheet_of):
    L_ = plumb_lines(m)
    pts = L_['pts']
    v = plan_base(m, label_at={'BEDROOM': (360, 180, 30), 'KITCHEN': (215, 298)})
    loop_ft = (pline_len(L_['H']) + pline_len(L_['R'])) / 12
    for kind, pl in L_['br']:
        v.pline(pl, stroke=C_HW if kind == 'H' else C_CW, sw=1.6,
                extra='stroke-linejoin="round"')
    c0, c1 = L_['cove']                      # in the LED cove boxes: gold halo
    v.pline(L_['H'][c0:c1 + 1], stroke='#e0a000', sw=9.0,
            extra='stroke-linejoin="round" stroke-opacity="0.35"')
    for pl in L_['slab']:                    # under-slab pieces: grey halo
        v.pline(pl, stroke='#bbbbbb', sw=7.0, extra='stroke-linejoin="round" '
                'stroke-opacity="0.6"')
    v.pline(L_['cl'], stroke=C_CW, sw=1.8, extra='stroke-linejoin="round"')
    v.pline(L_['C'], stroke=C_CW, sw=1.8, extra='stroke-linejoin="round"')
    v.pline(L_['H'], stroke=C_HW, sw=1.8, extra='stroke-linejoin="round"')
    v.pline(L_['R'], stroke=C_RC, sw=1.4, extra='stroke-dasharray="7 4" stroke-linejoin="round"')
    v.pline(data_service(m)['pts'][:2], stroke=C_DATA, sw=1.4,
            extra='stroke-dasharray="7 2 1.5 2"')                # data stub (E-103)
    v.pline([pts['svc'], pts['svc_j'], pts['shutoff']], stroke=C_CW, sw=2.4,
            extra='stroke-dasharray="10 3"')
    # risers / stops at the fixtures
    def dot(p, col, r=1.8):
        v.add(f'<circle cx="{v.X(p[0]):.2f}" cy="{v.Y(p[1]):.2f}" r="{r * S:.2f}" '
              f'fill="#fff" stroke="{col}" stroke-width="1.3"/>')
    for kind, pl in L_['br']:
        dot(pl[-1], C_HW if kind == 'H' else C_CW)
    for pl in L_['mix']:                     # mixed water
        v.pline(pl, stroke=C_MIX, sw=1.6, extra='stroke-linejoin="round"')
        dot(pl[-1], C_MIX, r=1.2)
    for kind, pl in L_['flex']:              # appliance flex connectors: dashed
        v.pline(pl, stroke=C_HW if kind == 'H' else C_CW, sw=1.0,
                extra='stroke-dasharray="3 2" stroke-linejoin="round"')
        dot(pl[-1], C_HW if kind == 'H' else C_CW, r=1.2)
    # shutoff valve (bow tie), pump + check on the return at the WH
    q = pts['shutoff']
    v.poly([add(q, (-2.5, -2)), add(q, (2.5, 2)), add(q, (2.5, -2)), add(q, (-2.5, 2))],
           fill=C_CW, stroke=C_CW, sw=1.0)
    pump = L_['R'][0]
    v.add(f'<circle cx="{v.X(pump[0]):.2f}" cy="{v.Y(pump[1]):.2f}" r="{3.2 * S:.2f}" '
          f'fill="{C_RC}" stroke="#000" stroke-width="0.8"/>')
    eor = eor_mark(v, m, 6.5)
    for p_, q_, txt, col, anc in (
            (pts['svc'], (372, 4), 'WATER SERVICE 1", underground\nfrom the main house; rises in\n'
             'the bath / closet wall at S2;\nmain shutoff, closet access panel', C_CW, 'start'),
            (pts['wh_in'], (-36, 352), 'WH cold inlet + stop', C_CW, 'end'),
            ((60.0, pts['yc']), (64, 199), 'H + R + C in the cove boxes\n(A-105), over the doors',
             '#333', 'start'),
            ((pts['xc'], 251.0), (64, 262), 'H + R + C on the wall, behind\nthe cove\'s empty space (M-103)', '#333', 'start'),
            (pts['turn'], (298, 97), 'H, R, C down in the stud bay N of\nthe barn door, then '
             'under the slab\n(grey) to the MB sink', '#333', 'start'),
            (eor, (196, -34), 'EOR TO APPROVE: sink pipes at the\nslab edge, up inside the '
             'pedestal', C_EOR, 'end'),
            (pump, (64, 282), 'recirc pump + check valve on the\nreturn; expansion tank; '
             'T&P ends over the pan', C_RC, 'start'),
            (pts['kdrop'], (64, 239), 'kitchen H + C: ONE drop, in the\nchase N of REF (M-103); flex (dashed)\n'
             'to the sink H/C, the refrigerator (C)\nand the ice maker (C)', '#333', 'start'),
            (pts['laundry'], (153.5, 181), 'washer box + HB lav H/C:\none stud bay, back to back',
             '#333', 'start'),
            (pts['wc_hb'], (262, 172), 'HB toilet C', '#333', 'start'),
            (pts['xstop'], (296, 156), 'rinse station shutoff behind an\naccess door, bedroom face (P-103)', '#333', 'start'),
            (pts['shower'], (290, 133), 'shower valve; mixed (purple) to\nthe hand shower 12" S and to the\noverhead pipe + head', '#333',
             'start'),
            (pts['xshower'], (126, 54), 'HOSE BIBB/RINSE\nSTATION, 4\'-0" above\nthe slab, cold only: via\nthe overhead pipe, then\n45 deg down (P-103)', '#333', 'end'),
            (pts['lav_mb'], (196, -8), 'MB pedestal sink H/C:\nEND OF THE RECIRC LOOP', C_RC, 'end'),
            (pts['wc_mb'], (282, -54), 'MB toilet C', '#333', 'end'),
            (pts['hb2'], (328, -60), f'BIB-2 hose bibb,\n{fmt_fi(d.HB_ABOVE + d.HB_UP)} above grade', '#333', 'start'),
            (data_service(m)['pts'][0], (345, -46), 'D: data conduit, 12" E (E-103)',
             C_DATA, 'start'),
            (pts['hb1'], (-40, 300), f'BIB-1 hose bibb,\n{fmt_fi(d.HB_ABOVE + d.HB_UP)} above grade\n(fed in the WH room)', '#333', 'end')):
        callout(v, p_, q_, txt, col, anc)
    sh = new_sheet(doc, fields('P-101', sheet_of, 'PLUMBING: WATER SUPPLY',
                               'Cold, hot + hot-water recirculation loop'), notes=[
        ('LEGEND', ['Red hot; blue cold; purple mixed; dashed magenta recirc return. '
                    'Halo: gold in the cove boxes, grey under slab. Circle: fixture stop. Bow tie: main shutoff. Dot: '
                    'pump. Drains: P-102.']),
        ('ROUTING', [
            'Service: under the S2 slab edge, up the closet / bath wall\'s last stud bay; '
            'main shutoff (+ PRV if > 80 psi) at a closet panel.',
            'H, R and C run HIGH: in the cove boxes (A-105) on the '
            'kitchen W wall (clear of the cove\'s empty space, M-103; tested before the cove is closed) and P-KIT-S (over the doors); '
            'elsewhere in the frame walls: P-WH, P-HB-E, '
            'P-MB-N (cold over the barn door).',
            'Cove: no fittings but the kitchen tees, cold insulated; air '
            'vent at the high point. Wall holes per R602.6, plates within '
            '1-1/4" of a face. In the CMU: the shower pipe sleeve, both hose bibbs (S-301, S-302).',
            f'Overhead shower pipe, {fmt_fi(d.SHOWER_PIPE["z"])} AFF, square to NE: the head\'s mixed '
            'line + the rinse station\'s cold (shutoff, drain-down: P-103).',
            'Under slab only from the bay N of the barn door to the MB sink: '
            'continuous, sleeved, 3" off the slab edge but at the sink (EOR). PEX-A: 1" service, 3/4" trunks, 1/2" / 3/8" branches.']),
        ('RECIRCULATION', [
            'Hot trunk WH - kitchen - washer + HB lav - shower - MB lav; 1/2" '
            f'return (loop ~{loop_ft:.0f} ft). Pump, check, off switch at the WH; starts '
            'only by push buttons BT1, BT2 (E-103; FBC-EC R403.5.1.1). R-6 ON HOT + RETURN '
            'THROUGHOUT: 1" foam.']),
    ])
    fixt = ('WATER HEATER, FIXTURES', [
            'WH, the owner\'s (E-101): stop, unions, expansion tank. '
            'Pressure-balance shower valve. Faucets, shower head: A-603.',
            f'ICE MAKER, 24", under the counter, BY THE OWNER (example: {d.ICE["name"]}): cold stop, filter. Its drain: P-102.',
            'Hose bibbs: vacuum breakers (ASSE 1011). 4\'-1", not 4\'-0": ladder wire there.'])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    rows = [(f, h, c, b, f'{w:g}' if w else '-') for f, h, c, b, w in PLUMB_FIXTURES]
    rows.append(('TOTAL', '', '', '', f'{sum(r[4] for r in PLUMB_FIXTURES):g}'))
    cols = ('FIXTURE', 'HOT', 'COLD', 'BRANCH', 'WSFU')
    band = table_h(len(rows)) + 14 * U
    place_plan(sh, v, extra_bottom=band)
    g = 8 * U
    tw = sum(max(pen.width(str(r[i]), 'tbb' if r is cols else 'tb', 8 * U)
                 for r in [cols] + rows) + 8 * U for i in range(len(cols)))
    table_block(pen, dr.x1 - g - tw, dr.y1 - band, 'FIXTURE SUPPLY SCHEDULE', cols, rows, size=8)
    # loop schematic
    det = Det(48, Q=10)
    chain = [('WH', 'pump + check'), ('KITCHEN SINK', ''), ('WASHER', '+ HB lav'),
             ('SHOWER', 'head + hand'), ('MB LAV', 'loop end')]
    bw, sp = 64, 78
    for i, (t1, t2) in enumerate(chain):
        x = i * sp
        det.rect(x, -11, x + bw, 11, fill='#fff', stroke=C_HW, sw=1.0)
        det.text((x + bw / 2, 2), t1, 8, anchor='middle', weight='bold')
        det.text((x + bw / 2, -7), t2, 8, anchor='middle')
        if i:
            det.line([(x - (sp - bw), 4), (x, 4)], stroke=C_HW, sw=1.4)
    xe = (len(chain) - 1) * sp + bw
    det.line([(xe - bw / 2, -11), (xe - bw / 2, -22), (bw / 2, -22), (bw / 2, -11)],
             stroke=C_RC, sw=1.2, extra='stroke-dasharray="4 2.5"')
    det.text((xe / 2, -31), '1/2" recirculation return; hot + return R-6', 8, anchor='middle',
             fill=C_RC)
    rd = fitz.Rect(dr.x0 + 10 * U, dr.y1 - band, dr.x1 - 2 * g - tw, dr.y1 - 60 * U)
    place_det(sh, det, rd, 'HOT-WATER LOOP', 'Not to scale', align='top')
    corner_note(sh, 'HOLES AND STUBS', [*HOLE_RULES, PLYWOOD_LATER.format('stubs and valves')])
    corner_note(sh, *fixt, y=dr.y0 + dr.height * 0.155)
    overflow_box(pen, sh, fitz.Rect(dr.x0 + 205 * U, dr.y1 - 92 * U, dr.x1 - 2 * g - tw,
                                    dr.y1 - g), cols=2)
    b = PHE_BOX
    rest = notes_block(pen, fitz.Rect(dr.x0 + 8 * U, dr.y0 + 190 * U, dr.x0 + 172 * U, dr.y0 + 330 * U), [
        ('WASHER OUTLET BOX', [
            f'{d.WASHER_BOX["name"]} or equal. It needs:',
            'Quarter-turn valves with hammer arrestors. Ends and rings to suit the PEX used.',
            'A 2" drain, and a way in for the office condensate, with an air gap.',
            f'At most {fin(b[1] - b[0])} wide, {fin(b[3] - b[2])} high, {fin(b[4])} deep: the half bath pipes are behind it (A-403).'])])
    assert not rest, rest
    choice_links(page, 'WASHER_BOX')
    return sh


# ==========================================================================
# P-102 drain, waste and vent (DWV)
# ==========================================================================
C_DWV, C_VNT, C_CO = '#5d4037', '#2e7d32', '#000000'
DWV_MAIN_Y = 124.0        # main E-W run under the half bath + laundry (N of the HB WC
                          # junction, 17" S of the P-KIT-S thickened footing)
DWV_MAIN_X = 24.0         # main N-S run under the office, clear of the W slab edge
DWV_EAST_X = 240.0        # MB run N from the lav junction: E of the shower trap and the
                          # MB lav supply leg (P-101), so neither crosses it
DWV_LAV_Y = 40.0          # MB lav junction on it
DWV_V1_X = 217.5          # V1 in the master bath N wall: the shower's drain passes the slab edge's
                          # corner FTG_CLEAR off
DWV_HB_RUN = 14.0         # HB toilet: its leg W before the 45 deg wye into the main
DWV_WYE_GAP = 12.0        # from its wye to the shower's, along the main
DWV_SLOPE = 0.25          # branches, in. per ft
DWV_MAIN_SLOPE = 0.125    # the 3" main (FBC-P 704.1): over the slab edge's bottom bars (owner's sheet review, R10)
DWV_INV0 = 10.0           # upstream invert (master bath toilet), in. below FF
WH_PAN_S, WH_COND_S = 340.0, 348.0     # W run s of the heater's two drains (3/4", FBC-P 504.6, 504.7): cell centres
DWV_FIXTURES = [   # (fixture, trap, fixture drain, DFU private, vent) FBC-P 709.1, 909.1
    ('Kitchen sink', '1-1/2"', '2"', 2, 'its 2" drain (915)'),
    ('Clothes washer (standpipe)', '2"', '2"', 2, 'V3 1-1/2", P-HALL-E'),
    ('Half bath lavatory', '1-1/4"', '1-1/2"', 1, 'V3 (back to back, 911)'),
    ('Half bath toilet', 'integral', '3"', 3, 'the 3" main (wet vent, 912)'),
    ('Shower, trench drain', '2"', '2"', 2, 'V1 2" (the one dry vent)'),
    ('Master bath lavatory', '1-1/4"', '2"', 1, 'its 2" drain (915)'),
    ('Master bath toilet', 'integral', '3"', 3, 'the 3" main (wet vent, 912)'),
    ('WH pan; spare condensate line', '-', '3/4" each', 0, 'to daylight, W wall; 2nd capped'),
    ('Mini-split condensate (3)', '-', 'indirect', 0, 'M-102'),
    ('Ice maker, by its drain pump', '-', 'indirect', 0, 'air gap at the kitchen sink'),
]


def dwv_routes(m: Model):
    """Under-slab drains (plan in.), vents and cleanouts for P-102.
    One 3" building drain: from the master bath toilet NW beside BD, N past the shower, W under the half bath and laundry (y = DWV_MAIN_Y),
    S under the office (x = DWV_MAIN_X) and out under the S wall to the
    C-101 cleanout 2'-6" outside (2'-0" E of the SW corner)."""
    env = d.INSUL_T + d.EIFS_T
    fx = {f.get('label', f['kind']) + str(i): f for i, f in enumerate(d.FIXTURES)}
    def fpt(kind, n, back=None):
        f = [f for f in d.FIXTURES if f['kind'] == kind][n]
        o, fr = gf.frame(m, f)
        return add(o, fr, f['d'] / 2 if back is None else back)
    wc_mb = fpt('toilet', 1, d.TOILET['rough_in'] - d.TOILET_GAP)     # off the finish face
    wc_hb = fpt('toilet', 0, d.TOILET['rough_in'] - d.TOILET_GAP)
    # MB sink: trap inside the pedestal, its arm back to a tee (plugged on top) at the
    # pedestal's open back; the 2" riser stands over the slab edge,
    # crossed square and sleeved (EOR to approve)
    lav_mb = at_run(m, 'BD', d.MB_PED_S, MB_DROP_Y)[0]
    lav_q = at_run(m, 'BD', d.MB_PED_S, 20.25 - m.t_in)[0]     # FTG_CLEAR off the slab edge
    lav_hb = at_part('P-HALL-E', d.HB_DRAIN_S, 'R', 5.0)[0]
    washer = at_part('P-HALL-E', 32, 'L', 1)[0]
    trap = shower_outlet()                              # A-501, clear of the slab edge
    sink_y = d.KIT_SINK_S - 22.5 + 1.5 + 9.0           # bowl centre (S end)
    # kitchen: tee (plugged on top) in the sink base, the drop FTG_CLEAR + the 2"
    # pipe off the W slab edge (in the furring wall it was over it)
    ftg_in = d.EDGE_W
    sink_x = ftg_in + FTG_CLEAR + 1.2                  # 2" PVC: 2-3/8" OD
    x, y = DWV_MAIN_X, DWV_MAIN_Y
    xe = DWV_EAST_X
    # the master bath toilet is the upstream end: 1/16 bend, then square into a 1/8 bend at j
    j = (xe, DWV_LAV_Y)
    c, s_ = math.cos(math.radians(22.5)), math.sin(math.radians(22.5))
    k1 = add(wc_mb, (-c, s_), (sum(wc_mb) - sum(j)) / (c - s_))
    main = [wc_mb, k1, j, (xe, y), (x, y), (x, -env), (x, -30.0)]
    # V1's foot (Dec 25, W outlet): on the shower's drain, under the master bath N wall; the vent
    # rises straight off it (FBC-P 905.4).  The one dry vent of the 3" wet vent is the shower's own
    # vent, one wet-vented fixture (the MB toilet) upstream of it (912.2.1)
    v1 = (DWV_V1_X, d.MB_Y)
    v3 = (d.HALL_X, d.NT_IN + PHE_V3_S)                # beside the washer box (M-102)
    # the shower and the HB toilet each on their own wye: they are wet vented by the main
    w = DWV_HB_RUN
    k = abs(wc_hb[1] - y)
    hbj = (wc_hb[0] - w - k, y)
    xs = hbj[0] + DWV_WYE_GAP
    shower = [trap, (trap[0], v1[1] - (trap[0] - v1[0])), v1, (v1[0], y - (v1[0] - xs)), (xs, y)]
    br = dict(
        lav_mb=[lav_mb, lav_q, (lav_q[0], sum(j) - lav_q[0])],       # 45 deg into the toilet's 3"
        wc_hb=[wc_hb, (wc_hb[0] - w, wc_hb[1]), hbj], shower=shower,
        v3=[v3, (v3[0], y)],
        kitchen=[(sink_x, sink_y), (x, sink_y - (x - sink_x)), (x, y)])
    pan = [(13.0, WH_PAN_S), (-env - 14.0, WH_PAN_S)]   # WH pan drain to daylight; T&P ends over the pan
    cond = [(14.0, WH_COND_S), (-env - 14.0, WH_COND_S)]     # its condensate, beside it
    vents = dict(V1=v1, V3=v3)
    co = {'CO-1': (x, -30.0), 'CO-2': (64.0, y), 'CO-3': (xe, DWV_LAV_Y + 6.0)}   # CO-2 clear of the dryer
    return dict(main=main, br=br, pan=pan, cond=cond, vents=vents, co=co, trap=trap,
                washer=washer, lav_hb=lav_hb, wc_hb=wc_hb, wc_mb=wc_mb, lav_mb=lav_mb,
                sink=(sink_x, sink_y))


# The dry vents overhead (Dec 25, owner: one outlet, no hole in the roof, on the W side).  V1, 2":
# up the master bath N wall off the shower's drain, over the ERV ducts in the half bath soffit, W on
# the half bath's LED ledge, through P-HALL-E, along the laundry face of P-KIT-S, out through the
# tie beam (design PLBG-VENT), under the overhang and up past the roof's W edge.  V3, 1-1/2": up
# P-HALL-E into V1.  z are pipe centres AFF
VENT_OD = {'V1': 2.375, 'V3': 1.9}
VENT_SLOPE = 0.125        # in. per ft, both
VENT_WALL_Z = 107.0       # V1 leaves the master bath N wall: under its top plates
VENT_HB_OFF = 1.3         # V1's rise in the soffit, off that wall's half bath face
VENT_EDGE_OFF = 3.25      # V1 outdoors: its centre past the roof's edge (metal trim, a gap)
VENT_OVER = 8.0           # its open end over the standing seams beside it (FBC-P 903.1.1: 6")


def roof_top_z(m: Model, p):
    """Top of the standing seams over plan point p."""
    return m.tie_top(p) + d.ROOF_T * math.hypot(1.0, d.ROOF_SLOPE) + d.ROOF_SEAM


def vent_routes(m: Model):
    """{'V1', 'V3'}: the vents as [(x, y, z)] from the foot up; V1 ends in the open air
    past the roof's W edge, V3 where it joins V1."""
    r = dwv_routes(m)
    (xf, yf), v3 = r['vents']['V1'], r['vents']['V3']
    o = next(q for q in m.openings if q.id == 'PLBG-VENT')
    yk = m.pt('W', sum(m.op_s[o.id]) / 2, 0.0)[1]        # along P-KIT-S, both rooms
    yc = d.NT_IN + PHE_V3_TURN_S                         # through P-HALL-E
    xe, xw, j = d.HALL_X + d.T6 / 2 + 2.0, d.HALL_X - d.T6 / 2 - 2.0, yk - yc
    ys = yf + d.T6 / 2 + VENT_HB_OFF
    xo = -(d.INSUL_T + d.EIFS_T + d.ROOF_OVERHANG) - VENT_EDGE_OFF
    plan = [(xf, ys), (xf, yk), (xe + j, yk), (xe, yc), (d.HALL_X, yc), (xw, yc), (xw - j, yk),
            (m.t / 2, yk), (xo, yk)]
    at = [0.0]
    for a, b in zip(plan, plan[1:]):
        at.append(at[-1] + math.dist(a, b))
    z = lambda i: m.pen_z(o) + (at[i] - at[-2]) / 12 * VENT_SLOPE          # level with its sleeve at wall W
    f = dwv_facts(m)
    v1 = [(xf, yf, -f['foot']), (xf, yf, VENT_WALL_Z), (xf, ys, VENT_WALL_Z)] + \
         [(*p, z(i)) for i, p in enumerate(plan)] + [(xo, yk, roof_top_z(m, (xo, yk)) + VENT_OVER)]
    v3_ = [(*v3, PHE_LAV_ARM_Z), (*v3, PHE_V3_Z), (v3[0], yc, PHE_V3_Z + (yc - v3[1]) / 12 * VENT_SLOPE),
           (v3[0], yc, z(4))]
    return dict(V1=v1, V3=v3_)


def len3(pl):
    return sum(math.dist(a, b) for a, b in zip(pl, pl[1:]))


def vent_facts(m: Model):
    """V1's open end against FBC-P 903.1 and 903.5, and the vents' lengths (906.2, 906.3)."""
    r = vent_routes(m)
    p, z = r['V1'][-1][:2], r['V1'][-1][2]
    near = []                                          # (id, distance, the open end over its top)
    for o in m.openings:
        intake = o.id == 'ERV-IN'
        if not intake and (o.kind not in ('window', 'door') or o.id == 'W2-LV'):
            continue                                   # W2-LV and RW1 are fixed
        s0, s1 = m.op_s[o.id]
        dist = gen_cmu2.seg_dist(p, m.pt(o.run, s0, 0.0), m.pt(o.run, s1, 0.0))
        head = m.pen_z(o) + o.width / 2 if intake else o.head
        near.append((o.id, dist, z - head))
    return dict(routes=r, p=p, z=z, grade=z + d.FF_GRADE, over=z - roof_top_z(m, p), near=sorted(near, key=lambda q: q[1]),
                len={k: len3(q) for k, q in r.items()})


def dwv_facts(m: Model):
    """Lengths, fall and inverts of the 3" building drain; the shower drain's centre
    at the main and at the trap, and at V1's foot, in. below FF."""
    r = dwv_routes(m)
    run = pline_len(r['main'][:-1])                    # to the EIFS face
    fall = run / 12 * DWV_MAIN_SLOPE
    dfu = sum(f[3] for f in DWV_FIXTURES)
    a = r['br']['shower']
    zm = DWV_INV0 - 1.55 + pline_len(r['main'][:4] + [a[-1]]) / 12 * DWV_MAIN_SLOPE
    return dict(run=run, fall=fall, inv_up=DWV_INV0, inv_out=DWV_INV0 + fall, dfu=dfu, routes=r,
                arm=(zm, zm - pline_len(a) / 12 * DWV_SLOPE), foot=zm - pline_len(a[2:]) / 12 * DWV_SLOPE)


def write_dwv(m: Model, doc, sheet_of):
    f = dwv_facts(m)
    r = f['routes']
    v = plan_base(m, label_at={'BEDROOM': (372, 84, 30), 'OFFICE': (102, 14)})
    halo = 'stroke-linejoin="round" stroke-opacity="0.6"'
    v.pline(r['main'], stroke='#bbbbbb', sw=8.0, extra=halo)
    for k, pl in r['br'].items():
        if k != 'v3':
            v.pline(pl, stroke='#bbbbbb', sw=6.0, extra=halo)
    v.pline(r['main'][:-2], stroke=C_DWV, sw=2.6, extra='stroke-linejoin="round"')
    v.pline(r['main'][-3:], stroke=C_DWV, sw=2.6, extra='stroke-dasharray="9 3"')
    for k, pl in r['br'].items():
        v.pline(pl, stroke=C_DWV, sw=1.8 if k in ('lav_mb', 'kitchen', 'v3') else 2.2,
                extra='stroke-linejoin="round"')
    for k in ('pan', 'cond'):
        v.pline(r[k], stroke=C_SA, sw=1.0, extra='stroke-dasharray="4 2"')
    # condensate (M-102): office head -> washer box; living + bedroom -> air gap -> trap primer
    ls = ls_routes(m)
    for pl in (ls['c_of'], ls['c_lb'], [ls['ag'], r['trap']]):
        v.pline(pl, stroke=C_SA, sw=0.9, extra='stroke-dasharray="3 2" stroke-linejoin="round"')
    # overhead vents (dashed), cleanouts (filled circle in a ring)
    vf = vent_facts(m)
    for k, pl in vf['routes'].items():
        v.pline([q[:2] for q in pl], stroke=C_VNT, sw=2.0 if k == 'V1' else 1.5,
                extra='stroke-dasharray="7 3" stroke-linejoin="round"')
    def ring(p, rr, fill, col, sw=1.3):
        v.add(f'<circle cx="{v.X(p[0]):.2f}" cy="{v.Y(p[1]):.2f}" r="{rr * S:.2f}" '
              f'fill="{fill}" stroke="{col}" stroke-width="{sw}"/>')
    ex = -(d.INSUL_T + d.EIFS_T + d.ROOF_OVERHANG)                         # the roof's W edge there
    v.pline([(ex, vf['p'][1] + q) for q in (-22.0, 22.0)], stroke='#555', sw=1.0, extra='stroke-dasharray="6 3"')
    for k, p in r['co'].items():
        ring(p, 2.6, '#fff', C_CO, 1.2)
        ring(p, 1.3, C_CO, C_CO, 0.6)
    ring(r['trap'], 1.8, '#fff', C_DWV, 1.2)
    eor = eor_mark(v, m, 1.0)
    on = lambda k, i, q=0.5: tuple(a + (b - a) * q for a, b in zip(*(p[:2] for p in vf['routes'][k][i:i + 2])))
    for p_, q_, txt, col, anc in (
            (r['vents']['V1'], (262, 236), 'V1 2", the one dry vent:\noff the shower drain, up\ninside this wall', C_VNT, 'start'),
            (r['vents']['V3'], (124, 196), 'V3 1-1/2" in P-HALL-E: washer\n+ HB lav, back to back (A-403)',
             C_VNT, 'start'),
            ((62.0, vf['p'][1]), (66, 219), 'V1: half bath ledge,\nthen this laundry wall', C_VNT, 'start'),
            (vf['p'], (-22, 186), 'VENT OUTLET: V1\nup past the roof\nedge (dashed;\ndetail)', C_VNT, 'end'),
            (r['sink'], (64, 250), 'kitchen sink: 2" drain, no\nvent of its own; the ice maker\'s\npump drains to it via an air gap', C_DWV, 'start'),
            (r['lav_mb'], (196, 11), 'MB sink: 2"\ndrain, no vent\nof its own', C_DWV, 'end'),
            (eor, (196, -20), 'EOR TO APPROVE: sink drain across\nthe slab edge, square, sleeved', C_EOR, 'end'),
            (r['co']['CO-1'], (40, -40), 'CO-1 2-way cleanout to grade;\n'
             'building sewer 4" to the\nseptic tank (C-101)', C_CO, 'start'),
            (r['co']['CO-2'], (42, 91), 'CO-2 floor cleanout\n(laundry, wye on the\nmain), flush cover', C_CO, 'start'),
            (r['co']['CO-3'], (196, 78), 'CO-3 floor\ncleanout (MB,\ndry floor),\nflush cover', C_CO, 'end'),
            ((DWV_MAIN_X, 60.0), (30, 57), '3" building drain\nunder the slab, 1/8"/ft:\nW under the laundry +\nhalf bath, S under\nthe office', C_DWV,
             'start'),
            (r['trap'], (299, 88), 'shower trap 2"', C_DWV, 'start'),
            (r['br']['wc_hb'][1], (262, 170), 'HB toilet 3",\non its own wye', C_DWV, 'start'),
            (r['wc_mb'], (300, -62), 'MB toilet 3"', C_DWV, 'start'),
            (r['cond'][1], (-22, 364), 'WH pan drain, 3/4", and\nspare condensate line, 3/4",\ncapped: 6"-24" above\n'
             'grade, 12" off the wall;\nT&P ends over the pan', C_SA, 'end'),
            (ls['ag'], (300, 132), 'condensate (M-102): living + BR\nheads -> air gap -> '
             'shower\ntrap primer; office head ->\nwasher box port', C_SA, 'start')):
        callout(v, p_, q_, txt, col, anc)
    # where the vents rise: an open circle, drawn over the leader's dot (a ring with a dot reads as a
    # vent through the roof, and there is none)
    for p in [*r['vents'].values(), vf['p']]:
        ring(p, 1.8, '#fff', C_VNT, 1.4)
    near = [q for q in vf['near'] if q[1] < 120]
    lot = vent_lot(m, vf['p'])
    sh = new_sheet(doc, fields('P-102', sheet_of, 'PLUMBING: DRAIN, WASTE + VENT',
                               'Drains, vents, cleanouts, sewer'), notes=[
        ('LEGEND', ['Brown: drain under the slab (grey halo); dashed: building sewer. '
                    'Green: vent, dashed overhead; small circle: where it rises. Ring: cleanout. '
                    'Dashed blue: indirect waste / condensate.']),
        ('BUILDING DRAIN', [
            'NOT FINAL: may be revised until the drainfield\'s base level is set. Positions: P-104.',
            f'3", {f["run"] / 12:.0f} ft at {fin(DWV_MAIN_SLOPE)}/ft, no less (704.1; {f["fall"]:.1f}" fall): use a level, firm bedding. Invert '
            f'~{f["inv_up"]:.0f}" below FF at the MB toilet, ~{f["inv_out"]:.0f}" at the S wall (KO1, S-501). Branches 1/4"/ft.',
            f'{f["dfu"]} DFU (709.1); 3" carries 36 at 1/8"/ft (710.1). Clear of the slab edge\'s '
            'bearing planes (307.5) or sleeved; MB sink drain: EOR to approve.']),
        ('VENTS', [
            'One outlet, on the W side; no hole in the roof, no air admittance valves.',
            'V1, the shower\'s vent, is the dry vent of the 3" main, which wet-vents both baths (912; 10 DFU), '
            'one toilet upstream of it (912.2.1). V3: washer + HB lav (911). Kitchen, MB '
            'sinks: 2" combination drain and vent (915).',
            f'Outlet {fmt_fi(math.floor(vf["grade"]))} above grade, {math.floor(lot / 12)} ft off the lot line (903.1.4: 10 ft), '
            f'{fmt_fi(math.floor(min(q[2] for q in near)))} over the W windows (903.5: 3 ft). Vents drain back (905.2). AHJ to '
            'accept 912, 915, the outlet.']),
        ('CLEANOUTS + TEST', [
            'CO-1 at the sewer junction; CO-2, CO-3 in the floor, flush brass, none in the '
            'shower (708: < 40 ft apart). PVC Sch 40 DWV; test with 10 ft of water (no air: plastic) before the pour (312).'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    rows = [(a, b, c, str(dd), e) for a, b, c, dd, e in DWV_FIXTURES]
    rows.append(('TOTAL', '', '', str(f['dfu']), '3" building drain, 4" sewer'))
    cols = ('FIXTURE', 'TRAP', 'DRAIN', 'DFU', 'VENT')
    band = table_h(len(rows)) + 14 * U
    place_plan(sh, v, extra_bottom=band)
    g = 8 * U
    tw = sum(max(pen.width(str(rr[i]), 'tbb' if rr is cols else 'tb', 8 * U)
                 for rr in [cols] + rows) + 8 * U for i in range(len(cols)))
    table_block(pen, dr.x1 - g - tw, dr.y1 - band, 'FIXTURE DRAIN + VENT SCHEDULE', cols, rows,
                size=8)
    # stack / riser schematic: building drain left (downstream) to right
    det = Det(60, Q=10)
    items = [('CO-1', 'to tank', None), ('KITCHEN', '', '915'),
             ('WASHER', '+ HB lav', 'V3'), ('HB WC', '', '912'), ('SHOWER', '', 'V1'),
             ('MB LAV', '', '915'), ('MB WC', '', '912')]
    sp, base, roof, hdr = 56, 0.0, 36.0, 27.0
    xe = (len(items) - 1) * sp
    xw, xo = 0.62 * sp, 0.2 * sp                                                  # wall W; the riser past the edge
    det.line([(0, base), (xe, base)], stroke=C_DWV, sw=16)
    det.line([(-20, base), (0, base)], stroke=C_DWV, sw=16, extra='stroke-dasharray="30 10"')
    det.line([(xo + 8, roof), (xe + 30, roof)], stroke='#888', sw=4)
    det.text((xe + 34, roof - 1.5), 'ROOF', 8, fill='#888')
    det.rect(xw - 3, base + 4, xw + 3, roof, fill='#e3e3e3', stroke='#777', sw=4)             # wall W
    det.line([(4 * sp, hdr - 1.5), (xo, hdr + 1.5), (xo, roof + 9)], stroke=C_VNT, sw=10)
    det.text((xo - 4, roof + 1), 'V1, open', 8, fill=C_VNT, weight='bold', anchor='end')
    for i, (t1, t2, vt_) in enumerate(items):
        xx = i * sp
        if vt_ is None:
            det.line([(xx, base), (xx, base + 9)], stroke=C_CO, sw=9)
        elif vt_[0] == '9':
            det.text((xx + 2.5, base + 6), {'912': 'wet vent', '915': '2" (915)'}[vt_], 8, fill=C_VNT)
        else:
            det.line([(xx, base), (xx, hdr - 1.5 if vt_ == 'V1' else hdr - 0.4)], stroke=C_VNT, sw=10)
            det.text((xx + 2.5, base + 11), {'V1': 'V1 2"', 'V3': 'V3 1-1/2"'}[vt_], 8, fill=C_VNT, weight='bold')
        if vt_ is not None:
            det.line([(xx - 10, base + 7), (xx - 10, base + 2), (xx - 4, base)], stroke=C_DWV,
                     sw=7)
        det.text((xx, base - 8), t1, 8, anchor='middle', weight='bold')
        if t2:
            det.text((xx, base - 16), t2, 8, anchor='middle')
    rd = fitz.Rect(dr.x0 + 10 * U, dr.y1 - band, dr.x1 - 2 * g - tw, dr.y1 - 60 * U)
    place_det(sh, det, rd, 'STACK + VENT DIAGRAM', 'Not to scale', align='top')
    det, key = vent_edge_det(m)
    # up into the corner, clear of wall E: the box counts the turned dimension text as level,
    # which leaves 34 U blank at its top
    rv = fitz.Rect(dr.x1 - 240 * U, dr.y0 - 28 * U, dr.x1 - 4 * U, dr.y0 + 202 * U)
    pr = place_det(sh, det, rv, 'VENT AT ROOF EDGE', '', align='top', halign='right')
    rest = notes_block(pen, fitz.Rect(dr.x1 - 108 * U, pr.y1 + 34 * U, dr.x1 - 4 * U, pr.y1 + 112 * U),
                       [('', ['Section looking N'] + [f'{i + 1}  {t}' for i, t in enumerate(key)])])
    assert not rest, rest
    corner_note(sh, 'SEE ALSO', ['Shower drain, liner, trap: A-501. Shower pipes: P-103.', *HOLE_RULES],
                y=dr.y0 + dr.height * 0.62)
    return sh


def vent_lot(m: Model, p):
    """Least distance from plan point p to the lot lines (in.)."""
    import gen_site
    pl = gen_site.Placement(m)
    lot = [pl.inv(q) for q in (gen_site.LINE_TOP, gen_site.LINE_BOT, gen_site.BOT_LEFT, gen_site.TL_251)]
    return min(gen_cmu2.seg_dist(p, a, b) for a, b in zip(lot, lot[1:] + lot[:1]))


def vent_edge_det(m: Model):
    """(Det, its numbered key): V1 through wall W's tie beam, under the overhang and up past
    the roof's edge."""
    import gen_struct as st
    v1 = vent_routes(m)['V1']
    y, xo, r = v1[-1][1], v1[-1][0], VENT_OD['V1'] / 2
    zs, ze, zo = v1[-3][2], v1[-2][2], v1[-1][2]          # at the wall, at the elbow, the open end
    zb, zt = m.cmu_top('W', y), m.tie_top(m.pt('W', y))
    kr = math.hypot(1.0, d.ROOF_SLOPE)
    ex, env, t = -(d.INSUL_T + d.EIFS_T + d.ROOF_OVERHANG), d.INSUL_T + d.EIFS_T, m.t
    zp, zm = zt + d.ROOF_T * kr, roof_top_z(m, (ex, y))
    x1, lo = t + 9.0, zb - 4.5
    det = Det(16, Q=10)
    det.rect(0, lo, t, zb, fill='#ececec', stroke='#555', sw=0.7)                           # block
    det.rect(0, zb, t, zt, fill='#d6d6d6', stroke='#333', sw=0.9)                           # tie beam
    det.rect(-d.INSUL_T, lo, 0, zt, fill='#f7cdd8', stroke='#999', sw=0.5)
    det.rect(-env, lo, -d.INSUL_T, zt, fill='#8a8580', stroke='none')
    det.rect(ex, zt, x1, zp, fill='#fdf3cf', stroke='#8a7a40', sw=0.8)                      # roof edge
    det.rect(ex - 0.6, zp - 3.0, x1, zm, fill='none', stroke='none')
    det.poly([(ex - 0.5, zp - 3.5), (ex, zp - 3.5), (ex, zp), (x1, zp), (x1, zm), (ex - 0.5, zm)],
             fill='#5b7085', stroke='#333', sw=0.5)                                         # metal and its edge trim
    for (q, s0) in zip(st.tie_bars(m, 'W'), (0, 1)):
        (_s0, z0), (_s1, z1) = q[1]
        zz = z0 + (z1 - z0) * (y - _s0) / (_s1 - _s0)
        for x in (2.0, t - 2.0):
            det.poly([(x + 0.31 * math.cos(math.pi * i / 6), zz + 0.31 * math.sin(math.pi * i / 6)) for i in range(12)],
                     fill='#c0392b', stroke='#c0392b', sw=0.4)
    det.rect(-env, zs - 1.75, t, zs + 1.75, fill='#fff', stroke='#333', sw=0.8)             # sleeve
    det.poly([(x1, zs - r + 0.1), (xo - r, ze - r), (xo - r, zo), (xo + r, zo), (xo + r, ze + r), (x1, zs + r + 0.1)],
             fill='#fff', stroke=C_VNT, sw=1.6)
    zc = zt + 4.0                                                                           # clamp on the roof's edge
    det.rect(xo - r - 0.4, zc - 0.6, ex, zc + 0.6, fill='none', stroke='#333', sw=1.0)
    det.tick = 0.9
    det.line([(ex, zm), (xo - 6.0, zm)], stroke='#0b5d3b', sw=0.5)
    det.dim((xo - 5.0, zm), (xo - 5.0, zo), (0, 0), f'{fin(zo - zm)} (6" min.)')
    key = []
    for p, q, txt in (
            ((xo + r, zo - 1.5), (ex + 4.0, zo - 1.5), 'Open end, bird screen'),
            ((xo, zc - 0.6), (xo - 5.0, zc - 5.0), 'Clamp; paint the PVC'),
            ((t - 1.0, zs + 1.2), (t + 5.0, zs + 6.0), '3" sleeve, tie beam (EOR)'),
            ((ex + 9.0, zp + 0.8), (ex + 9.0, zm + 4.5), 'No hole in the roof')):
        det.line([p, q], stroke='#333', sw=0.6)
        key.append(txt)
        det.poly([(q[0] + 1.7 * math.cos(math.pi * j / 8), q[1] + 1.7 * math.sin(math.pi * j / 8)) for j in range(16)],
                 fill='#fff', stroke='#333', sw=0.8)
        det.text((q[0], q[1] - 0.9), str(len(key)), 7.5, anchor='middle', weight='bold')
    det.text((t / 2, lo + 0.9), 'W', 9, anchor='middle', weight='bold')
    return det, key


# ==========================================================================
# P-103 shower piping elevations (Dec 24)
# ==========================================================================
# hose bibb/rinse station's shutoff (cold only since CMU2-22, owner, 2026-12-27; before, hot and cold) in the
# bath / bedroom wall (owner, Dec 24): in the strip of its bedroom face the parked barn door leaves bare.
# t along P-MB-N leg 2 from MB_CORNER, z AFF
XS_Z = 44.0
XS_ACCESS = (2.25, 10.25, 41.0, 49.0)              # access door t0, t1, z0, z1 (8 x 8)
XS_LOOP = (3.0, 9.5)                               # down leg, up leg
# foam wall: in the frame wall, outdoors; depth: the loop's risers off the bedroom skin.
# No foam below the access door's head: the valve
XS_FOAM, XS_FOAM_OUT, XS_DEPTH = 0.5, 0.375, 2.0
XS_RUN_Z = 74.0                                    # from the up leg S to the pipe
MIX_RUN_Z = 78.0                                   # both then rise in the pipe's own stud bay
PIPE_BLOCK = (d.SHOWER_PIPE['z'] - 4.625, d.SHOWER_PIPE['z'] + 4.625)      # its 2x10, bath side: the cold
                                                   # trunk (HBE_PIPE_Z) passes behind it
XS_BOX = (2.75, 9.75, 38.5, 41.25)                 # catch box t0, t1, bottom, rim
XS_PORT_Z = 42.9                                   # mouth of the drain tube
XS_SPOUT = dict(z=28.0, proud=0.25, od=1.05)       # its 3/4" drain's flat outlet: centre AFF, under
                                                   # the 30"-40" bar blocking; past the tile
MB2_STUDS = ((-1.4, 0.1), (0.6, 2.1), (16.6, 18.1), (32.6, 34.1), (46.14, 47.64))


def barn_leaf():
    """(t0, t1) of the parked (open) barn door leaf on P-MB-N leg 2, as
    gen_furnish.draw_door draws it."""
    return gf.barn_door()['open']


def shower_piping(m: Model):
    """P-103 geometry: wall t of the overhead pipe's two lines; on the NE face, as (S of the
    notch corner, z), the rinse station's cold supply, 45 deg down and then plumb to its hose bibb, the lowest point."""
    pp = d.SHOWER_PIPE
    t_at = lambda y: (y - d.MB_CORNER[1]) / d._L2U[1]
    tp = {'M': t_at(pp['y']), 'C': t_at(pp['y'] - 1)}
    yc = m.pt('NE', m.geo['NE']['L'], 0)[1]
    a, b = yc - (pp['y'] - 1), XSHOWER_S
    return dict(tp=tp, ext=[(a, pp['z']), (b, pp['z'] - (b - a)), (b, rinse_z(m))], yc=yc)


def spout_point():
    """(t, plan point) of the catch box outlet on the bath face of P-MB-N
    leg 2, in line with the middle of the trench: water runs down the tile
    to the grate's E end."""
    sh = next(f for f in d.FIXTURES if f['kind'] == 'shower')
    _x0, y0, _x1, y1 = gf.trench_box(sh['trench'])
    n = d.T6 / 2
    t = ((y0 + y1) / 2 - d.MB_CORNER[1] - n * MB_NB[1]) / d._L2U[1]
    return t, add(add(d.MB_CORNER, d._L2U, t), MB_NB, n)


def drain_cups(m: Model):
    """Cups the stop-and-drain valve lets out: 1/2" PEX (0.92 gal/100 ft)
    from the valve up to the high point at the overhead pipe."""
    return (shower_piping(m)['tp']['C'] - XS_LOOP[1] + d.SHOWER_PIPE['z'] - XS_Z) / 12 * 0.0092 * 16


def write_shower_piping(m: Model, doc, sheet_of):
    f = shower_piping(m)
    pp = d.SHOWER_PIPE
    lt0, lt1 = barn_leaf()
    a0, a1, az0, az1 = XS_ACCESS
    bed0 = -d.T6 / 2 * math.tan(math.radians(30))         # bedroom face's N end (corner)
    sh = new_sheet(doc, fields('P-103', sheet_of, 'SHOWER PIPING ELEVATIONS',
                               'Overhead pipe, hose bibb/rinse station',
                               scale='As noted'), notes=[
        ('HOSE BIBB/RINSE STATION', [
            f'COLD ONLY. A standard hose bibb, {fmt_fi(d.HB_ABOVE)} above the slab, with a vacuum breaker '
            '(ASSE 1011) that lets the line drain.']),
        ('ITS SHUTOFF', [
            f'One 1/2" quarter-turn stop-and-drain valve, {XS_Z:g}" AFF, tagged, behind an 8" x 8" flush access '
            f'door in the {fin(lt0 - bed0)} of bedroom wall the open barn door leaves bare. '
            'Foam stops at the door head.']),
        ('FREEZE DRAIN-DOWN', [
            'Close the shutoff, open the hose bibb (the lowest point), then the shutoff\'s drain port: under 1 cup, '
            'into the catch box. High point at the pipe\'s frame-wall end: the line falls both ways from it.']),
        ('CATCH BOX + DRAIN', [
            'Open-top box under the shutoff, also catches drips (not a burst). The port\'s tube ends 1-1/2" above the rim: air gap.',
            f'3/4" drain, no trap, sloped out to a flat outlet {fin(XS_SPOUT["proud"])} proud of the tile, '
            f'{XS_SPOUT["z"]:g}" AFF: under the grab bar and its blocking, in line with the trench grate '
            '(detail 5). Collar in the wall membrane, sealant at the tile.',
            'FBC-P 802.1.3, 802.3.1 (9th Ed.). Plumber / AHJ to accept the '
            'shower as receptor.']),
        ('OVERHEAD PIPE', [
            f'{pp["od"]:g}" 304 stainless tube, centre {fmt_fi(pp["z"])} AFF. EOR: tube and ends survive a person '
            'hanging (misuse): 300 lb, more if swinging. 4" sleeve, 4-3/4" from the notch '
            'corner, cast in the tie beam (S-302).'
            ' No joints inside. Foam: detail 6.']),
        ('OUTDOOR RUN', [
            'On the EIFS, 45 deg down, then plumb to the hose bibb: copper or stainless (no PEX in '
            'sunlight), 3/8" foam in a UV jacket, standoff clamps anchored in the block. Seal and slope the sleeve. '
            'Hose bibb fixed to the block. Hand shower: backflow protection.']),
        ('RELATED', ['P-101, A-401, A-501. Studs assumed: keep the access and pipe bays clear.'])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    ceil = lambda t: m.tie_top(add(d.MB_CORNER, d._L2U, t))
    WOOD = dict(fill='#f3e3c3', stroke='#8e5a2b', sw=0.7)
    DASH = 'stroke-dasharray="6 4"'
    COL = {'H': C_HW, 'C': C_CW, 'M': C_MIX, 'R': C_RC}

    # ---- 1: the bath / bedroom wall from the bedroom, its face removed
    det = Det(16, Q=10)
    T1 = 58.0
    X = lambda t: T1 - t                                  # N at right
    L = lambda pts, k_, sw=2.6, extra='': det.line([(X(t), z) for t, z in pts],
                                                   stroke=COL[k_], sw=sw, extra=extra)
    R = lambda t0, t1, z0, z1, **kw: det.rect(X(t1), z0, X(t0), z1, **kw)
    j = d.MB_DOOR[0]                                      # rough opening's N jamb
    R(bed0, T1, -3, 0, fill='#d9d9d9', stroke='#555', sw=0.7)
    R(bed0, j, 0, 1.5, **WOOD)
    det.poly([(X(bed0), ceil(bed0) - 3), (X(T1), ceil(T1) - 3), (X(T1), ceil(T1)),
              (X(bed0), ceil(bed0))], **WOOD)
    for t0, t1 in MB2_STUDS:
        det.poly([(X(t0), 1.5), (X(t1), 1.5), (X(t1), ceil(t1) - 3), (X(t0), ceil(t0) - 3)], **WOOD)
    bd, bf = d.BARN, gf.barn_door()
    R(47.64, j, 1.5, bd['ro_h'], **WOOD)
    R(47.64, T1, bd['ro_h'], bd['ro_h'] + bd['header'], **WOOD)
    tp = f['tp']
    R(18.1, 32.6, 40, 48, fill='#f6d7a7', stroke='#b07800', sw=0.6, extra=DASH)    # bath side
    b0, b1 = next((a[1], b[0]) for a, b in zip(MB2_STUDS, MB2_STUDS[1:])
                  if a[1] < tp['M'] < b[0])                    # the pipe's bay
    R(b0, b1, *PIPE_BLOCK, fill='#f6d7a7', stroke='#b07800', sw=0.6, extra=DASH)
    zt = dict(zip('HRC', HBE_PIPE_Z))
    turn = j - DOOR_BAY
    for k_, o in (('H', 0.0), ('R', -PIPE_OFF), ('C', PIPE_OFF)):
        ex = 'stroke-dasharray="7 4"' if k_ == 'R' else ''
        L([(bed0, zt[k_]), (turn + o, zt[k_]), (turn + o, -3)], k_, extra=ex)
    L([(turn, zt['C']), (T1, zt['C'])], 'C')               # on to the service riser
    sv = shower_valve()[0]
    for k_, o in (('H', -PIPE_OFF), ('C', PIPE_OFF)):
        L([(sv + o, zt[k_]), (sv + o, 46)], k_, 2.0)
    L([(sv, 46), (sv, MIX_RUN_Z), (tp['M'], MIX_RUN_Z), (tp['M'], pp['z'])], 'M')
    L([(sv, 46), (sv + HAND_S, 46)], 'M')
    dn, up = XS_LOOP
    L([(dn, zt['C']), (dn, XS_Z), (up, XS_Z), (up, XS_RUN_Z), (tp['C'], XS_RUN_Z), (tp['C'], pp['z'])], 'C')
    xm = (a0 + a1) / 2
    R(xm - 1.2, xm + 1.2, XS_Z - 0.7, XS_Z + 0.7, fill='#fff', stroke=C_CW, sw=1.4)
    det.out.append(f'<circle cx="{X(tp["M"]) * 10:.1f}" cy="{-pp["z"] * 10:.1f}" '
                   f'r="{pp["od"] * 5:.1f}" fill="none" stroke="#000" stroke-width="1.4"/>')
    det.out.append(f'<circle cx="{X(sv + HAND_S) * 10:.1f}" cy="-460" r="7" fill="#fff" '
                   f'stroke="{C_MIX}" stroke-width="1.6"/>')
    R(sv - 3, sv + 3, 41, 47, fill='#fff', stroke='#333', sw=1.0)
    R(a0, a1, az0, az1, fill='none', stroke='#000', sw=2.0)
    R(lt0, lt1, *bf['z_slab'], fill='none', stroke='#555', sw=1.2, extra='stroke-dasharray="12 5 3 5"')
    zk = bf['z_track']                                    # the barn door's track, board and lags (A-104)
    R(bf['board'][0], T1, *bd['board'][1:], fill='none', stroke='#555', sw=0.9, extra='stroke-dasharray="6 4"')
    R(bf['track'][0], T1, zk - bd['track']['h'] / 2, zk + bd['track']['h'] / 2, fill='none', stroke='#222', sw=1.4)
    for t in bf['lags']:
        if t < T1:
            det.out.append(f'<circle cx="{X(t) * 10:.1f}" cy="{-zk * 10:.1f}" r="5" fill="#222"/>')
    ts = spout_point()[0]
    det.line([(X(ts), XS_BOX[2]), (X(ts), XS_SPOUT['z'])], stroke=C_DWV, sw=2.4)
    R(*XS_BOX, fill='#fff', stroke=C_DWV, sw=1.4)
    det.out.append(f'<circle cx="{X(ts) * 10:.1f}" cy="{-XS_SPOUT["z"] * 10:.1f}" r="8" fill="#fff" '
                   f'stroke="{C_DWV}" stroke-width="1.6"/>')
    xr = X(bed0) + 6
    for p, z, ls in (
            ((bed0 + 1, zt['R']), 103, ['H, R (recirc), C high in the wall,', 'from the half bath wall (P-101)']),
            ((up, XS_RUN_Z), 82, ['cold to the rinse station,', '1/2" foam: up, S to the', 'pipe (high point there)']),
            ((a0, az1 - 1), 60, ['8" x 8" flush access door,', 'hinged on this side']),
            ((xm, XS_Z), 46, [f'rinse shutoff {XS_Z:g}" AFF']),
            ((lt0, 27), 30, ['barn door leaf, open', f'(dash-dot); {fin(lt0 - bed0)} of', 'wall left bare']),
            ((ts, 33), 17, ['catch box, 3/4" drain to', 'the shower face (5)'])
            ):
        det.leader((X(p[0]), p[1]), (xr, z), ls[0])
        for i, s in enumerate(ls[1:], 1):
            det.text((xr + 0.4, z - 0.5 - 3.3 * i), s, 8, fill='#333')
    for p, z, ls in (
            ((tp['M'], pp['z'] + 1.5), 98, ['overhead pipe', f'{fmt_fi(pp["z"])} AFF, blocking', 'on the bath side']),
            ((T1 - 1.2, zk), 82, ['barn door track', 'and board; its', 'lags hit studs or', 'header (A-104)']),
            ((turn, 58), 62, ['H, R, C down to', 'the slab']),
            ((sv, 44), 44, ['shower valve,', 'bath side; mixed', 'lines purple']),
            ((sv + HAND_S, 46), 22, ['hand shower', 'outlet, bath', 'side'])):
        det.leader((X(p[0]), p[1]), (-3, z), ls[0], anchor='end')
        for i, s in enumerate(ls[1:], 1):
            det.text((-3.4, z - 0.5 - 3.3 * i), s, 8, anchor='end', fill='#333')
    det.text((X(T1 - 4), 45), 'DOOR OPENING', 8, anchor='middle', fill='#555', rot=90)
    det.dim((X(lt0), 0), (X(bed0), 0), (0, -6.5), fin(lt0 - bed0))
    det.dim((X(j), 0), (X(lt0), 0), (0, -6.5), 'open barn door')

    # ---- 2: the access door opening, enlarged
    d2 = Det(8, Q=10)
    d2.tick = 0.45
    Y = lambda t: a1 - t
    for t0, t1 in ((0.6, 2.1),):
        d2.rect(Y(t1), az0 - 4.7, Y(t0), az1 + 3.6, **WOOD)
    d2.rect(0, az0, a1 - a0, az1, fill='#fafafa', stroke='#000', sw=2.0)
    r, z = pp['pex'] / 2 + XS_FOAM, XS_Z                    # foam, down to the door's head
    for t in XS_LOOP:
        d2.rect(Y(t) - r, az1 + 0.2, Y(t) + r, az1 + 3.6, fill='#e9e4f2', stroke='#777', sw=0.7)
    d2.line([(Y(dn), az1 + 2.6), (Y(dn), z), (Y(up), z), (Y(up), az1 + 2.6)], stroke=C_CW, sw=6.0, extra='stroke-linejoin="round"')
    d2.rect(Y(xm) - 1.2, z - 0.55, Y(xm) + 1.2, z + 0.55, fill='#fff', stroke=C_CW, sw=2.0)
    d2.rect(Y(xm) - 0.9, z + 0.75, Y(xm) + 0.9, z + 1.1, fill=C_CW, stroke='none')         # lever
    d2.rect(Y(xm) - 0.2, z + 0.55, Y(xm) + 0.2, z + 0.75, fill=C_CW, stroke='none')
    d2.line([(Y(xm) - 0.65, z - 0.55), (Y(xm) - 0.65, XS_PORT_Z)], stroke='#333', sw=3.0)
    d2.leader((Y(xm) + 0.6, z), (a1 - a0 + 3.2, z + 1.4), f'COLD, {z:g}" AFF')
    d2.rect(Y(XS_BOX[1]), XS_BOX[2], Y(XS_BOX[0]), XS_BOX[3], fill='#e8f1ee', stroke=C_DWV, sw=2.0)
    ts = spout_point()[0]
    d2.line([(Y(ts), XS_BOX[2]), (Y(ts), XS_BOX[2] - 2.2)], stroke=C_DWV, sw=5.0)
    d2.leader((Y(xm) - 0.65, XS_PORT_Z + 0.1), (a1 - a0 + 3.2, 43.4), 'drain tube, 1-1/2" over')
    d2.text((a1 - a0 + 3.6, 41.5), 'the box rim', 8, fill='#333')
    d2.leader((Y(4.0), 39.6), (a1 - a0 + 3.2, 39.4), 'catch box, rim at the sill')
    d2.leader((Y(ts), XS_BOX[2] - 1.6), (a1 - a0 + 3.2, 36.6), '3/4" drain (detail 5)')
    d2.leader((Y(1.4), 47.4), (a1 - a0 + 3.2, 47.8), 'corner studs, hinge side')
    d2.leader((Y(dn), az1 + 2.4), (a1 - a0 + 3.2, az1 + 2.0), f'{fin(XS_FOAM)} foam')
    d2.dim((0, az0 - 4.7), (a1 - a0, az0 - 4.7), (0, -1.9), fin(a1 - a0))
    d2.dim((0, az0), (0, az1), (-1.2, 0), fin(az1 - az0))

    # ---- 3: outside, the notch's E wall (NE) looking E, N at left
    d3 = Det(16, Q=10)
    LN = m.geo['NE']['L']
    top = lambda e: m.tie_top(m.pt('NE', LN - e, 0))
    zs = lambda e: gen_cmu2.door_slabs(m)[1]['z'](m.pt('NE', LN - e, 0)[1])           # the notch slab's top
    d3.poly([(-4, zs(0)), (0, zs(0)), (LN + 4, zs(LN + 4)), (LN + 4, zs(LN + 4) - d.DOOR_SLAB_T), (-4, zs(0) - d.DOOR_SLAB_T)],
            fill='#d9d9d9', stroke='#555', sw=0.7)
    d3.poly([(0, zs(0)), (LN, zs(LN)), (LN, top(LN)), (0, top(0))], fill='#f3f0ea', stroke='#000', sw=1.4)
    d3.line([(0, 0), (LN, 0)], stroke='#555', sw=0.6, extra='stroke-dasharray="8 4"')
    d3.text((LN - 0.6, 0.8), 'finished floor', 8, anchor='end', fill='#555')
    sg = [LN * i / 480 for i in range(481)]
    ct = [m.cmu_top('NE', min(max(LN - e, 0.01), LN - 0.01)) for e in sg]
    d3.line(list(zip(sg, ct)), stroke='#999', sw=0.7, extra='stroke-dasharray="4 3"')
    for z in range(8, int(min(ct)), 8):
        d3.line([(0, z), (LN, z)], stroke='#ddd', sw=0.4)
    ye = f['yc'] - pp['y']
    for s0, s1, zb in d.BEAM_DROPS['NE']:                           # the beam's step down for the sleeve
        d3.rect(LN - s1, zb, LN - s0, m.cmu_top('NE', (s0 + s1) / 2, drops=False), fill='#e6d2a6', stroke='#777', sw=0.8)
    d3.out.append(f'<circle cx="{ye * 10:.1f}" cy="{-pp["z"] * 10:.1f}" r="26" fill="#fff" '
                  f'stroke="#000" stroke-width="1.2"/>')
    xs = XSHOWER_S
    zx = rinse_z(m)
    d3.line(f['ext'], stroke=C_CW, sw=3.0, extra='stroke-linejoin="round"')
    d3.rect(xs - 0.8, zx - 3.2, xs + 0.8, zx, fill='#fff', stroke='#333', sw=1.2)   # the hose bibb: spout, vacuum breaker
    d3.out.append(f'<circle cx="{xs * 10:.1f}" cy="{-zx * 10:.1f}" r="14" fill="#fff" stroke="{C_CW}" stroke-width="2"/>')
    d3.line([(xs - 1.9, zx), (xs + 1.9, zx)], stroke='#333', sw=2.2)                # its handle
    xl = LN + 7
    for p, z, ls in (((ye + 2.6, pp['z']), 98, [f'4" sleeve, {fmt_fi(pp["z"])} AFF,', f'{fin(ye)} from the corner,', 'cast in the tie beam,', 'stepped down there (EOR)']),
                     ((f['ext'][1][0], f['ext'][1][1] - 2), 72, ['cold supply: 45 deg', 'down, then plumb']),
                     ((xs + 1.9, zx), 50, ['HOSE BIBB, vacuum', 'breaker; lowest point', 'of the line'])):
        d3.leader(p, (xl, z), ls[0])
        for i, s in enumerate(ls[1:], 1):
            d3.text((xl + 0.5, z - 0.6 - 3.3 * i), s, 8, fill='#333')
    d3.dim((ye, -10), (xs, -10), (0, -5), fin(xs - ye))
    d3.dim((xs, -10), (LN, -10), (0, -5), fin(LN - xs))
    d3.dim((xs, zs(xs)), (xs, zx), (0.001, 0), f'{fmt_fi(d.HB_ABOVE)} above the slab')
    d3.dim((0, 0), (0, pp['z']), (-8, 0), f'{fmt_fi(pp["z"])} AFF')

    # ---- 4: section along the pipe, looking N
    d4 = Det(24, Q=10)
    d4.tick = 1.6
    xa, xb = gf.pipe_ends(m)
    s_ = LN - ye
    bx0, bx1 = m.pt('NE', s_, 0)[0], m.pt('NE', s_, m.t)[0]
    fx = m.pt('NE', s_, -(d.INSUL_T + d.EIFS_T))[0]
    wx = xb + d.T6 / -d._L2U[1]                               # the slanted wall, cut E-W
    O = lambda x, z: (x - fx, z)
    zc = lambda x: m.tie_top((x, pp['y']))
    d4.poly([O(fx - 14, 0), O(wx + 8, 0), O(wx + 8, -3), O(fx - 14, -3)], fill='#d9d9d9', stroke='#555', sw=0.7)
    bt = m.cmu_top('NE', s_)
    d4.poly([O(fx, 0), O(bx0, 0), O(bx0, zc(bx0)), O(fx, zc(fx))], fill='#f7d5dd', stroke='#555', sw=0.6)
    d4.poly([O(bx0, 0), O(bx1, 0), O(bx1, bt), O(bx0, bt)], fill='#d4d4d4', stroke='#000', sw=1.0)
    d4.poly([O(bx0, bt), O(bx1, bt), O(bx1, zc(bx1)), O(bx0, zc(bx0))], fill='#d9bf8a', stroke='#000', sw=1.0)
    d4.poly([O(xb, 0), O(wx, 0), O(wx, zc(wx)), O(xb, zc(xb))], **WOOD)
    d4.line([O(fx - 12, zc(fx - 12)), O(wx + 8, zc(wx + 8))], sw=1.2)
    z, r_ = pp['z'], pp['od'] / 2
    d4.rect(bx0 - fx, z - 2, bx1 - fx, z + 2, fill='#fff', stroke='#000', sw=0.8)
    d4.rect(0, z - r_, xb - fx, z + r_, fill='#fff', stroke='#000', sw=1.4)
    hx, dia = pp['head']
    xo = -3.0
    xw = xb - fx + 3.2
    d4.line([(xw + 1.6, z - 10), (xw + 1.6, z - 0.8), (xo + 1.2, z - 0.8), (xo + 1.2, z - 6)], stroke=C_CW, sw=2.0)
    d4.line([(xw - 1.4, z - 10), (xw - 1.4, z), (hx - fx, z), (hx - fx, z - r_ - 1.5)], stroke=C_MIX, sw=2.0)
    d4.rect(hx - fx - dia / 2, z - r_ - 2.3, hx - fx + dia / 2, z - r_ - 1.5, fill='#555', stroke='#000', sw=0.8)
    zh = z - r_ - 2.3
    d4.dim((hx - fx, 0), (hx - fx, zh), (0.001, 0), fmt_fi(math.floor(zh * 8 + 1e-6) / 8))
    d4.dim((xa - fx, 0), (hx - fx, 0), (0, -8), fin(hx - xa))
    d4.dim((hx - fx, 0), (xb - fx, 0), (0, -8), fin(xb - hx))
    xl = hx - fx + dia / 2 + 0.7
    for p, zz, ls in (((xl + 10, z - r_ + 0.6), 78, ['3" tube', 'with its', 'lines (6)']),
                      ((xw + 1.6, z - 8), 63, ['blocking at', 'the pipe', '(EOR)'])):
        end = p[0] > xb - fx                               # in the wall: from the words' right end
        d4.leader(p, (xb - fx - 2, zz) if end else (xl, zz), ls[0], anchor='end' if end else 'start')
        for i, s in enumerate(ls[1:], 1):
            d4.text((xb - fx - 2.5, zz - 0.6 - 5.0 * i) if end else (xl + 0.5, zz - 0.6 - 5.0 * i), s, 8,
                    anchor='end' if end else 'start', fill='#333')
    d4.leader((bx1 - fx - 2, z - 3), (bx1 - fx + 3, 65), 'sleeve in')
    for i, t_ in enumerate(('the tie', 'beam (EOR)')):
        d4.text((bx1 - fx + 3.8, 59.4 - 5.0 * i), t_, 8, fill='#333')
    d4.text((-6, 40), 'NOTCH', 8, anchor='middle', fill='#555', rot=90)
    d4.text(((xa + hx) / 2 - fx, 20), 'SHOWER', 8, anchor='middle', fill='#555')

    # ---- 5: section square to that wall at the spout: bath left, bedroom right
    d5 = Det(12, Q=10)
    h = d.T6 / 2
    ge = shower_facts(m)['grate'][1]                       # grate below FF at this end
    bx, sp = h - 3.0, XS_SPOUT                             # drain line off the wall centre
    d5.rect(-h, -4, 10, 0, fill='#d8d8d8', stroke='#555', sw=0.7)
    d5.rect(-13, -4, -h, -ge, fill='#9aa3ab', stroke='#000', sw=0.8)
    d5.line([(-13, -ge), (-h, -ge)], sw=2.2)
    for a_, b_ in ((-h, -h + 0.5), (h - 0.5, h)):
        if a_ < 0:
            d5.rect(a_, 0, b_, 57, fill='#ececec', stroke='#555', sw=0.6)
        else:
            d5.rect(a_, 0, b_, az0, fill='#ececec', stroke='#555', sw=0.6)
            d5.rect(a_, az1, b_, 57, fill='#ececec', stroke='#555', sw=0.6)
    d5.rect(-h + 0.5, 0, h - 0.5, 1.5, **WOOD)
    d5.rect(-h + 0.5, 30, -h + 2.0, 40, fill='#f6d7a7', stroke='#b07800', sw=0.7)
    d5.line([(h + 0.1, az0), (h + 0.1, az1)], sw=2.0)       # access door
    d5.out.append(f'<circle cx="{(h - XS_DEPTH) * 10:.1f}" cy="{-XS_Z * 10:.1f}" r="8" fill="#fff" '
                  f'stroke="{C_CW}" stroke-width="2"/>')
    d5.rect(h - 4.0, XS_BOX[2], h - 0.6, XS_BOX[3], fill='#e8f1ee', stroke=C_DWV, sw=1.4)
    xo = -h - sp['proud']
    d5.line([(bx, XS_BOX[2]), (bx, sp['z'] + 0.3), (xo, sp['z'])], stroke=C_DWV,
            sw=4.5, extra='stroke-linejoin="round"')
    d5.line([(xo - 0.15, sp['z'] - 0.6), (xo - 0.15, -ge)], stroke=C_DWV, sw=1.0,
            extra='stroke-dasharray="3 3"')
    d5.rect(xo - 1.6, 36, xo - 0.35, 57, fill='#3d4b5c', stroke='none')            # vertical bar
    d5.line([(-h - 0.12, -ge), (-h - 0.12, 3)], stroke='#c0392b', sw=2.4)       # liner turn-up
    d5.dim((-10.5, 0), (-10.5, sp['z']), (-0.001, 0), fmt_fi(sp['z']))
    d5.line([(-13, 0), (-h, 0)], stroke='#0b5d3b', sw=0.6, extra='stroke-dasharray="5 3"')
    d5.text((-10.5, 45), 'BATH', 8, anchor='middle', fill='#555')
    for p, z_, ls in (((h - 2.0, XS_Z), 52, ['shutoff, access door']),
                      ((h - 1.5, 40), 42, ['catch box']),
                      ((-h + 1.2, 36), 35, ['bar blocking']),
                      ((-0.5, sp['z'] + 0.15), 27, ['3/4" drain, under the', 'blocking, sloped out']),
                      ((-h, sp['z'] - 0.4), 18, ['collar in the membrane;', 'flat end, 1/4" proud']),
                      ((-h - 0.12, 2.6), 7, ['liner'])):
        d5.leader(p, (h + 5, z_), ls[0])
        for i, s_t in enumerate(ls[1:], 1):
            d5.text((h + 5.4, z_ - 0.5 - 2.5 * i), s_t, 8, fill='#333')
    d5.text((-13, -7), f'trench grate, {fin(ge)} below FF', 8, fill='#333')

    # ---- 6: across the tube, each side of the head
    d6 = Det(3, Q=10)                  # 1:3, third size: a small pipe part
    ring = lambda x, z_, q, **kw: d6.poly([(x + q * math.cos(math.pi * i / 24), z_ + q * math.sin(math.pi * i / 24))
                                           for i in range(48)], **kw)
    for x0, side, ls in ((0.0, 'W', ['Head to the', 'block wall']), (4.3, 'E', ['Frame wall', 'to the head'])):
        ring(x0, 0, pp['od'] / 2, fill='#c9ced4', stroke='#000', sw=1.0)
        ring(x0, 0, pp['id'] / 2, fill='#fff', stroke='#000', sw=0.6)
        for k_, (x, z_, foam) in pp['inside'][side].items():
            if foam:
                ring(x0 + x, z_, pp['pex'] / 2 + foam, fill='#e9e4f2', stroke='#777', sw=0.6)
                d6.text((x0, -2.9), 'overhead R-3', 8, anchor='middle', weight='bold', fill=COL[k_])
            ring(x0 + x, z_, pp['pex'] / 2, fill=COL[k_], stroke='none')
        for i, s in enumerate(ls):
            d6.text((x0, -1.95 - 0.46 * i), s, 8, anchor='middle', weight='bold')
    for i, s in enumerate(('R-3: 1/2" foam, 1-5/8" outside.', 'Blue: the rinse station\'s cold,', 'bare in the tube.')):
        d6.text((-1.5, -3.55 - 0.46 * i), s, 8, fill='#333')

    mid, ym = dr.x0 + dr.width * 0.55, dr.y0 + dr.height * 0.555
    lx, rx = dr.x0 + 10 * U, mid + 8 * U
    place_det(sh, det, fitz.Rect(lx, dr.y0 + 12 * U, mid, ym),
              '1  BATH / BEDROOM WALL FROM THE BEDROOM, FACE REMOVED',
              '; N at right', align='top', title_x=lx)
    place_det(sh, d3, fitz.Rect(rx, dr.y0 + 12 * U, dr.x1 - 8 * U, ym),
              '3  NOTCH E WALL (NE), LOOKING E', '; N at left', align='top')
    place_det(sh, d2, fitz.Rect(lx + 4 * U, ym + 6 * U, lx + 209 * U, dr.y1 - 8 * U),
              '2  RINSE SHUTOFF, DOOR OPEN', '', align='top', halign='left',
              title_x=lx + 4 * U)
    place_det(sh, d5, fitz.Rect(lx + 212 * U, ym + 6 * U, mid + 6 * U, dr.y1 - 8 * U),
              '5  CATCH BOX DRAIN', '; looking N', align='top')
    place_det(sh, d4, fitz.Rect(dr.x1 - 351 * U, ym + 6 * U, dr.x1 - 166 * U, dr.y1 - 8 * U),
              '4  SECTION ALONG THE OVERHEAD PIPE, LOOKING N', '', align='top',
              halign='left')
    place_det(sh, d6, fitz.Rect(dr.x1 - 190, dr.y0 + 322, dr.x1 - 8, dr.y0 + 592),
              '6  INSIDE THE 3" TUBE', ', looking E', align='top', title_x=dr.x1 - 220)
    overflow_box(pen, sh, fitz.Rect(lx + 4 * U, dr.y1 - 119 * U, lx + 204 * U, dr.y1 - 4 * U))
    q = d.SHOWER_HEAD
    rest = notes_block(pen, fitz.Rect(dr.x1 - 158 * U, dr.y0 + 424 * U, dr.x1 - 8 * U, dr.y0 + 600 * U), [
        ('SHOWER HEAD', [
            f'{q["name"]} or equal: {q["about"]}, 1/2" thread, {q["gpm"]:g} gpm at most.',
            f'Its weight, about {math.ceil(q["lb"])} lb, hangs from a fitting fixed to the 3" tube, not from the water line.',
            'Set it level, its sides square to the block wall.'])])
    assert not rest, rest
    choice_links(page, 'SHOWER_HEAD')
    return sh

# ==========================================================================
# M-101 ERV ducting
# ==========================================================================
# Dec 25 (owner, "option 3"): both hoods stay and every port gets the maker's 2'-0" of straight
# duct, so the exhaust leaves the unit toward E and doubles back over it.  Two levels in the
# closet: the ports' (mid unit) and ERV_UP_Z, on top of the unit's rails.
# s, n: along S2 from the E corner, in from its block face; z AFF
ERV_CFM = {'SR-1': (10, 25), 'SR-2': (20, 50), 'SR-3': (10, 25), 'EG-1': (20, 50), 'EG-2': (20, 50)}   # continuous, boost
ERV_STRAIGHT = 24.0       # from each port to the first elbow
ERV_LOW_Z = sum(d.ERV_HANG['unit']) / 2
ERV_UP_Z = 98.5           # the exhaust 1/4" over the rails (its saddle), 1/2" under the ceiling at the SW one
ERV_ELL = 6.0             # a 6" elbow, centreline radius
ERV_WRAP = {'OA': 8.0, 'EA': 8.0}     # outside the insulation; the rest is bare
ERV_EA_N = 14.5           # the exhaust's way back, along S2
ERV_EA_LOW = (78.0, 94.4)  # it falls with the ceiling: from this s, past the rails, to this z at its drop
ERV_SA_Z = 97.0           # the 5" supply W from the tee, over the office's, to the rafter bay (d.ERV_BAY)
ERV_TEE = 5.4             # the supply tee, half its length
ERV_RA_N, ERV_SA_N = 22.5, 28.5                    # past the exhaust's drop
ERV_RA_OFF, ERV_SA_OFF = 4.85, 10.85               # off the bath / bedroom wall, bedroom side
ERV_SA_HEAD_S = 148.5     # the office supply passes P-CLO over door 2's header
ERV_CLO_Z = (91.2, 91.5)  # RA, SA under P-CLO's top plates
ERV_BATH_Z = 107.0        # bedroom notch and P-HB-E: over the H pipe, under the top plates
ERV_E2 = (241.0, 91.0)    # EG-2: x, z through P-MB-N leg 1, under the C pipe
ERV_E1_X = 220.5          # EG-1: in the half bath soffit, facing down, clear of V1 (P-102)
ERV_HB_X = 196.0          # the office supply turns S in the half bath, W of P-MB-N leg 1


def bay_facts(m: Model):
    """The supply over the ceiling (d.ERV_BAY, CMU2-34).  bay: x between the two rafters, both pieces of each; x: the duct's middle;
    boot: where it comes up out of the closet; sr2, sr3: the registers; red: y where it narrows; end: y of its cap; wall: y of P-LV-BR's
    middle on its line; block_l, cut: that wall's block between the rafters, its length and what is cut of it (length, height);
    side: duct to rafter; up: duct to foam; ft: (flat, oval)."""
    import gen_struct as st
    q, w = d.ERV_BAY, d.RAFTER_W
    a, b = (next(r for r in st.rafters(m) if r['no'] == n) for n in q['no'])
    bay = (max(a['x'], a['xs']) + w / 2, min(b['x'], b['xs']) - w / 2)
    x = sum(bay) / 2
    it = next(i for i in m.items if i.id == 'ERV')
    g2, n_hi = m.geo['S2'], d.ERV_HANG['port'][1]
    p = m.pt('S2', m.item_span(it)[1], n_hi)
    boot = (x, p[1] + (x - p[0]) * g2['u'][1] / g2['u'][0])
    (xa, ya), (xb, yb) = gf.part_by_id('P-LV-BR').pts
    f = (yb - ya) / (xb - xa)
    k = math.hypot(1, f)
    red, end = q['sr2'] + q['reg'][1] / 2 + 6.0, q['sr3'] + q['reg'][1] / 2 + 2.0
    return dict(bay=bay, x=x, boot=boot, sr2=(x, q['sr2']), sr3=(x, q['sr3']), red=red, end=end, wall=ya + f * (x - xa), skew=f,
                block_l=(bay[1] - bay[0]) * k, cut=(q['cut'][0] * k + w * abs(f), q['cut'][1]), side=(bay[1] - bay[0] - q['duct'][0]) / 2,
                up=d.ROOF_LAYERS[1][1] - d.ROOF_FOAM - q['duct'][1], ft=((red - boot[1]) / 12, (end - red) / 12))


def bay_det(m: Model):
    """Det 1:8: the flat supply duct between its two rafters at the bedroom register, looking N."""
    q, f = d.ERV_BAY, bay_facts(m)
    det = Det(8)
    g, h, t = d.RAFTER_SEAT, d.ROOF_LAYERS[1][1], d.ROOF_LAYERS[2][1]
    x0, x1 = f['bay'][0] - f['x'] - 2.2, f['bay'][1] - f['x'] + 2.2
    a, b = x0 + 0.7, x1 - 0.7                                                  # the rafters' inside faces, S pieces
    det.rect(x0, g + h - d.ROOF_FOAM, x1, g + h, fill='#fdf3c8', sw=0.6)
    for u in (a - 1.5, b):
        det.rect(u, g, u + 1.5, g + h, fill='#f3e3c3', sw=0.9)
    det.rect(x0, g + h, x1, g + h + t, fill='#b98f5a', sw=0.7)
    det.rect(x0, 0, x1, g, fill='#e3e3e3', sw=0.6)
    (w, dh), (rw, _rd) = q['duct'], q['reg']
    det.rect(-w / 2, g, w / 2, g + dh, fill='#fff', stroke=C_SA, sw=1.8)
    det.rect(-rw / 2, 0, rw / 2, g, fill='#fff', stroke=C_SA, sw=1.0)
    det.rect(-rw / 2 - 0.8, -0.35, rw / 2 + 0.8, 0, fill=C_SA, stroke=C_SA, sw=0.6)
    x = x1 + 1.6
    for p, z, s in (((x1 - 2.6, g + h - 1.4), 10.0, f'foam, {fin(d.ROOF_FOAM)}'), ((b + 0.7, g + 5.6), 7.6, f'rafters {q["no"][0]}, {q["no"][1]}'),
                    ((w / 2 - 0.6, g + dh - 0.7), 5.2, 'flat duct, bare'), ((x1 - 0.8, g / 2), 2.8, 'gypsum'),
                    ((rw / 2, -0.2), 0.4, 'register')):
        det.leader(p, (x, z), s)
    det.text((0, g + 1.2), f'{fin(w)} x {fin(dh)}', 8, anchor='middle', fill=C_SA, weight='bold')
    return det


def erv_ducts(m: Model):
    """Every ERV duct, [dict(id, sys, dia, od, pts)]: pts its centreline (x, y, z AFF) from the
    ERV out (OA: from the hood in); od over the insulation.  Square corners stand for elbows."""
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    n_lo, n_hi = d.ERV_HANG['port']
    zl, zu, t = ERV_LOW_Z, ERV_UP_Z, m.t_in
    env = d.INSUL_T + d.EIFS_T
    P = lambda s, n, z: (*m.pt('S2', s, n), z)
    ops = {o.id: o for o in m.openings}
    ei, eo = (sum(m.op_s[k]) / 2 for k in ('ERV-IN', 'ERV-OUT'))
    zi, zo = m.pen_z(ops['ERV-IN']), m.pen_z(ops['ERV-OUT'])
    LE = m.geo['E']['L']                                 # E s = LE - n: the corner is square
    ni = LE - ei
    oa = [P(-env, ni, zi), P(t + 3.0, ni, zi), P(s0, n_lo, zl)]
    sr = s0 - ERV_STRAIGHT - ERV_ELL                     # the exhaust's riser
    sl, z2_ = ERV_EA_LOW
    ea = [P(s0, n_hi, zl), P(sr, n_hi, zl), P(sr, ERV_EA_N, zu), P(sl, ERV_EA_N, zu), P(eo, ERV_EA_N, z2_), P(eo, ERV_EA_N, zo),
          P(eo, -env, zo)]
    # supply: straight to a tee; 5" up and on W to the boot under its rafter bay (bay_facts), 4" on to the office
    st = s1 + ERV_STRAIGHT + ERV_TEE
    mb, clo = gf.part_by_id('P-MB-N'), gf.part_by_id('P-CLO')
    g2 = m.geo['S2']
    S2 = lambda p: tuple(sum((p[k] - g2['p0'][k]) * g2[a][k] for k in (0, 1)) for a in 'un')
    clo_in = S2(clo.pts[0])[1] + clo.t / 2               # its bedroom face
    ebr = [P(st, n_hi, zl), P(st, n_hi, ERV_SA_Z), (*bay_facts(m)['boot'], ERV_SA_Z)]
    # both long runs: N through P-CLO, up the bedroom side of the bath / bedroom wall, into the
    # notch N of the master bath
    sf = S2(mb.pts[2])[0] - mb.t / 2                     # bedroom face of leg 2
    yf = d.MB_Y + mb.t / 2                               # N face of leg 1
    sra, ssa = sf - ERV_RA_OFF, sf - ERV_SA_OFF
    yra, ysa = yf + ERV_RA_OFF, yf + ERV_SA_OFF
    at_y = lambda s, y: (y - g2['p0'][1] - s * g2['u'][1]) / g2['n'][1]
    (zcr, zcs), zb = ERV_CLO_Z, ERV_BATH_Z
    x2, z2 = ERV_E2
    ra = [P(s1, n_lo, zl), P(s1 + ERV_STRAIGHT, n_lo, zl), P(s1 + 38.0, ERV_RA_N, zl + 1.5), P(sra, ERV_RA_N, zcr),
          P(sra, clo_in + 0.6, zcr), P(sra, at_y(sra, yra), zb), (x2, yra, zb)]
    e1 = [(x2, yra, zb), (ERV_E1_X, yra, zb), (ERV_E1_X, yra, zb - 5.0)]
    e2 = [(x2, yra, zb), (x2, yra, z2), (x2, d.MB_Y - mb.t / 2, z2)]
    ys1, xs1 = 99.75, d.HALL_X - d.T6 / 2                # SR-1, on the office face of P-HALL-E
    office = [P(st, n_hi, zl), P(st + 7.5, ERV_SA_N, zl + 0.5), P(st + 23.0, ERV_SA_N, zl + 1.5),
              P(ERV_SA_HEAD_S, ERV_SA_N, zcs), P(ERV_SA_HEAD_S, clo_in + 0.6, zcs), P(ssa, clo_in + 16.0, zcs + 2.5),
              P(ssa, at_y(ssa, ysa), zb), (d.HB_E_X - d.T6 / 2, ysa, zb), (ERV_HB_X, ysa, PHE_SA_Z),
              (ERV_HB_X, ys1, PHE_SA_Z), (xs1, ys1, PHE_SA_Z)]
    D = lambda id_, sys_, dia, pts, od=None: dict(id=id_, sys=sys_, dia=dia, od=od or float(dia), pts=pts)
    return [D('OA', 'OA', 6, oa, ERV_WRAP['OA']), D('EA', 'EA', 6, ea, ERV_WRAP['EA']),
            D('SA', 'SA', 6, [P(s1, n_hi, zl), P(st, n_hi, zl)]), D('SA5', 'SA', 5, ebr),
            D('SA4', 'SA', 4, office), D('RA', 'RA', 6, ra), D('EG-1', 'RA', 4, e1), D('EG-2', 'RA', 4, e2)]


def erv_routes(m: Model):
    """M-101 in plan (plan inches): the ducts, registers, grilles, dampers (VD-2, VD-3 are in their registers), transfer.  See
    cmu2/notes/mechanical.md for the reasoning."""
    ducts = {q['id']: q for q in erv_ducts(m)}
    def flat(pts):                                       # plan view: a riser is one point
        out = []
        for p in pts:
            if not out or math.dist(p[:2], out[-1]) > 0.05:
                out.append(tuple(p[:2]))
        return out
    plan = {k: flat(q['pts']) for k, q in ducts.items()}
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    bf = bay_facts(m)
    u2 = m.geo['S2']['u']
    x2, yra = plan['EG-2'][0]
    dampers = {'D1': (m.pt('S2', s1 + ERV_STRAIGHT + ERV_TEE + 18.0, ERV_SA_N), u2),
               'D4': ((ERV_E1_X + 3.0, yra), (-1.0, 0.0)), 'D5': ((x2, d.MB_Y), (0.0, -1.0))}
    return dict(ducts=ducts, plan=plan, ebr=plan['SA5'], tr=[(20.0, 103.5), (20.0, 152.5)],
                s1=(plan['SA4'][-1], (-1.0, 0.0)), s2=bf['sr2'], s3=bf['sr3'], bay=bf,
                e1=plan['EG-1'][-1], e2=(plan['EG-2'][-1], (0.0, -1.0)), dampers=dampers,
                unit=(m.pt('S2', s0, (it.n0 + it.n1) / 2), m.pt('S2', s1, (it.n0 + it.n1) / 2)))


def erv_hoods(m: Model):
    """(OA sleeve, EA sleeve) at the block face, plan, and their distance apart."""
    pi = m.pt('E', sum(m.op_s['ERV-IN']) / 2, 0)
    po = m.pt('S2', sum(m.op_s['ERV-OUT']) / 2, 0)
    return pi, po, math.dist(pi, po)


def fan_facts(m: Model):
    """The later master bath fan (d.LATER_FAN, CMU2-26): its rafter bay, duct, block cut and outlet.  bay: x between the
    rafters; no: their numbers; wall: y of BD on the duct's line (EIFS face, outside and inside block face); block: y of the
    2x10 block over BD's outside face; cut: (length along that block, height); block_l: the block's length; duct_l; ceil(y): ceiling
    plane; win: from the outlet's grille to the W3-MB opening, straight; gaps: grille to BD's finish and to the notch beam's."""
    import gen_struct as st
    q, g = d.LATER_FAN, m.geo['BD']
    (ux, uy), (nx, ny) = g['u'], g['n']
    x, env = q['x'], d.INSUL_T + d.EIFS_T
    xs = [(r['xs'], r['no']) for r in st.rafters(m)]
    lo = max(p for p in xs if p[0] < x)
    hi = min(p for p in xs if p[0] > x)
    bay = (lo[0] + d.RAFTER_W / 2, hi[0] - d.RAFTER_W / 2)

    def at(n, x_=x):                                          # y of the line n inside BD's outside block face, at x_
        s = (x_ - g['p0'][0] - nx * n) / ux
        return g['p0'][1] + uy * s + ny * n
    out = (x, q['out'])
    r = q['round'] / 2
    jamb = m.op_s['W3-MB'][1]
    o = next(o for o in m.openings if o.id == 'W3-MB')
    ceil = lambda y: m.tie_top((x, y))
    p = m.pt('BD', jamb, -env)
    win = math.hypot(math.dist(p, out) - r, ceil(out[1]) - d.SOFFIT_T - o.head)
    off = -env - ((out[0] - g['p0'][0]) * nx + (out[1] - g['p0'][1]) * ny)      # outlet's middle to BD's finish
    end = q['at'][1] - q['housing'] / 2                        # the duct's inside end: at the housing
    return dict(bay=bay, no=(lo[1], hi[1]), wall=(at(-env), at(0.0), at(m.t)), at=at, block=(at(0.0), at(d.RAFTER_W)),
                cut=(q['cut'][0] / abs(ux) + d.RAFTER_W * abs(uy / ux), q['cut'][1]), block_l=(bay[1] - bay[0]) / abs(ux),
                out=out, end=end, duct_l=end - out[1], ceil=ceil, win=win,
                gaps=(off - r, out[1] - r - (gen_cmu2.notch_beam(m)['y1'] + d.EIFS_T)), box=q['at'])


def fan_det(m: Model):
    """Det 1:16: the later bath fan's duct over wall BD's tie beam, cut along the duct, looking W: S at the left."""
    q, f = d.LATER_FAN, fan_facts(m)
    det = Det(16)
    det.tick = 0.9
    g, h, t = d.RAFTER_SEAT, d.ROOF_LAYERS[1][1], d.ROOF_LAYERS[2][1]
    z0 = f['ceil'](f['wall'][1])
    z = lambda y: f['ceil'](y) - z0
    band = lambda a, b, lo, hi, **k: det.poly([(a, z(a) + lo), (b, z(b) + lo), (b, z(b) + hi), (a, z(a) + hi)], **k)
    (ye, yo, yi), (b0, b1) = f['wall'], f['block']
    nb, y0, y1, low = gen_cmu2.notch_beam(m)['y1'], 3.0, 57.0, -9.0
    band(y0, y1, g, g + h, fill='#f3e3c3', sw=0.8)                             # the rafter past it
    band(b1, y1, g + h - d.ROOF_FOAM, g + h, fill='#fdf3c8', sw=0.6)
    band(y0, y1, g + h, g + h + t, fill='#b98f5a', sw=0.7)
    band(y0, y1, g + h + t, g + h + t + 1.0, fill='#5b7083', sw=0.5)
    for a, b in ((y0, nb), (yo, yi)):                                          # notch beam; BD's tie beam; their plates
        det.poly([(a, low), (b, low), (b, z(b) + g - 1.5), (a, z(a) + g - 1.5)], fill='#e9cf8f', sw=1.0)
        band(a, b, g - 1.5, g, fill='#b9d3a2', sw=0.8)
    det.poly([(ye, low), (yo, low), (yo, z(yo)), (ye, z(ye))], fill='#f6cdd6', stroke='#555', sw=0.5)
    band(nb, ye, g - d.SOFFIT_T, g, fill='#777', sw=0.4)
    band(yi, y1, 0, g, fill='#e3e3e3', sw=0.6)
    band(b0, b1, g + q['cut'][1], g + h, fill='#d9b779', sw=1.1)               # what the cut leaves of the block
    (w, l, bh), (_dw, dh), oy = q['body'], q['duct'], q['out']
    lift = (q['cut'][1] - dh) / 2
    band(oy + l / 2, f['end'], g + lift, g + lift + dh, fill='#fff', stroke=C_EA, sw=1.6)
    band(oy - l / 2, oy + l / 2, g, g + bh, fill='#fff', stroke=C_EA, sw=1.6)
    band(oy - q['round'] / 2, oy + q['round'] / 2, g - d.SOFFIT_T - 0.6, g - d.SOFFIT_T, fill='#333', sw=0.5)       # blank plate
    band(f['end'], f['end'] + 0.5, g + lift, g + lift + dh, fill='#333', sw=0.5)                                    # cap
    fy, hs = q['at'][1], q['housing'] / 2
    dash = 'stroke-dasharray="4 2.5"'
    band(fy - hs, fy + hs, 0.0, q['depth'], stroke=C_EL, sw=1.2, extra=dash)
    band(fy - q['grille'] / 2, fy + q['grille'] / 2, -0.8, 0.0, stroke=C_EL, sw=1.2, extra=dash)
    band(fy - 1.6, fy + 1.6, 0.0, 2.4, fill='#f3dfe9', stroke=C_EL, sw=1.2)
    x = y1 + 4.0
    for p, y, s in (((34.0, z(34.0) + g + h - 2.0), 21.0, 'foam as everywhere, over the duct'),
                    ((b0 + 0.9, z(b0) + g + 6.0), 17.3, f'2x10 block, cut {fin(math.ceil(f["cut"][0] * 4) / 4)} x {fin(f["cut"][1])} (EOR)'),
                    ((35.5, z(35.5) + g + 2.0), 13.6, '4" oval duct, cap inside'),
                    ((fy + hs - 0.8, z(fy) + 1.4), 9.9, 'dashed: the fan, LATER'),
                    ((fy, z(fy) + 0.8), 6.2, 'blank box in the ceiling'),
                    ((yi - 2.0, -4.0), -1.2, 'wall BD: tie beam, no hole'),
                    ((oy, z(oy) + g - 0.7), -6.6, 'soffit outlet, blank plate')):
        det.leader(p, (x, y), s)
    return det


ERV_COL = {'OA': C_OA, 'EA': C_EA, 'SA': C_SA, 'RA': C_RA}


def write_erv(m: Model, doc, sheet_of):
    r = erv_routes(m)
    # CLOSET in the clear floor W of the exhaust's drop
    v = plan_base(m, label_at={'CLOSET': (*m.pt('S2', 145.5, 13.6), 30), 'BEDROOM': (352, 134, 30)})
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    lower = [k for k in r['ducts'] if k != 'EA']
    for k in lower:
        duct(v, r['plan'][k], r['ducts'][k]['dia'], ERV_COL[r['ducts'][k]['sys']])
    v.poly(gen_cmu2.band(m, 'S2', s0, s1, it.n0, it.n1), fill='#dfe9f7', stroke='#123', sw=1.4)
    duct(v, r['plan']['EA'], 6, C_EA)                    # it passes over the unit
    v.text(m.pt('S2', (s0 + s1) / 2, 20.6), 'ERV', size=PX8 + 1, weight='bold', fill='#123', dy=4,
           rot=gen_cmu2.upright(m.geo['S2']['h']), halo=True)
    # the supply over the ceiling, flat, then oval; balancing dampers
    bf, by = r['bay'], d.ERV_BAY
    duct(v, [bf['boot'], (bf['x'], bf['red'])], by['duct'][0], C_SA)
    duct(v, [(bf['x'], bf['red']), (bf['x'], bf['end'])], by['small'][0], C_SA)
    side = {'D4': -9.0, 'D5': 0.0}
    for tag, (dp, du) in r['dampers'].items():
        nn = (-du[1], du[0])
        v.pline([add(dp, nn, -3.6), add(dp, nn, 3.6)], stroke='#000', sw=1.6)
        v.add(f'<circle cx="{v.X(dp[0]):.2f}" cy="{v.Y(dp[1]):.2f}" r="{0.9 * S:.2f}" '
              f'fill="#000"/>')
        q = {'D5': (dp[0] + 10.0, dp[1] - 0.4)}.get(tag) or add(dp, nn, side.get(tag, 8.0))
        v.text(q, f'V{tag[0]}-{tag[1:]}', size=PX8, fill='#000', weight='bold', dy=4, halo=True)
    duct(v, r['tr'], 6, C_TR, dash=True)
    # terminals
    hoods = {}
    for k, col in (('ERV-IN', C_OA), ('ERV-OUT', C_EA)):
        o = next(x for x in m.openings if x.id == k)
        sm = sum(m.op_s[k]) / 2
        p = m.pt(o.run, sm, -(d.INSUL_T + d.EIFS_T))
        nrm = tuple(-c for c in m.geo[o.run]['n'])
        register(v, p, nrm, col, '', w=9, dep=4)
        hoods[k] = add(p, nrm, 4)
    for k, col in (('s1', C_SA), ('e2', C_RA)):
        p, n = r[k]
        register(v, p, n, col, '', w=6 if k == 's1' else 8, dep=3)
    rx, ry = (x / 2 for x in by['reg'])
    for q, col, hx, hy in ((r['e1'], C_RA, 4, 4), (r['s2'], C_SA, rx, ry), (r['s3'], C_SA, rx, ry)):      # these face down: a cross
        sq = [add(q, (a, b)) for a, b in ((-hx, -hy), (hx, -hy), (hx, hy), (-hx, hy))]
        v.poly(sq, fill='#fff', stroke=col, sw=1.4)
        for a, b in ((0, 2), (1, 3)):
            v.pline([sq[a], sq[b]], stroke=col, sw=0.8)
    t1, t2 = (20.0, 103.5), (20.0, 152.5)
    for q, nn in ((t1, (0, -1)), ((20.0, 106.75 + 3.25), (0, 1)), ((20.0, 146.0), (0, -1)),
                  (t2, (0, 1))):
        register(v, q, nn, C_TR, '', w=10, dep=3)
    t3x = gf.part_by_id('P-KIT-S').pts[0][0] + sum(d.LAUNDRY_DOOR) / 2     # T-3, over D4
    for y, nn in ((146.0, (0, -1)), (152.5, (0, 1))):
        register(v, (t3x, y), nn, C_TR, '', w=d.T3['w'], dep=3)
    ff, fq = fan_facts(m), d.LATER_FAN                    # the later bath fan (CMU2-26): duct now, fan dashed
    duct(v, [(fq['x'], ff['end']), ff['out']], fq['duct'][0], '#333')
    fan_sq = [add(fq['at'], (a, b), fq['grille'] / 2) for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    v.poly(fan_sq, fill='none', stroke='#333', sw=1.0, extra='stroke-dasharray="4 3"')
    v.add(f'<circle cx="{v.X(fq["x"]):.2f}" cy="{v.Y(fq["out"]):.2f}" r="{fq["round"] / 2 * S:.2f}" fill="#fff" stroke="#333" '
          'stroke-width="1.2"/>')
    # callouts into open floor / outside the walls (plan inches)
    P2 = lambda s, n: m.pt('S2', s, n)
    cfm = lambda k: f'{ERV_CFM[k][0]} cfm'
    leg2 = lambda k, f: along(r['plan'][k][-5 if k == 'SA4' else -3:][:2], f)[0]
    (p1, _n1), (pe2, _n) = r['s1'], r['e2']
    for pt_, q, txt, col, anc in (
            (P2(30.0, 12.9), (474, 121), 'OA 6" insulated\n(outdoor air in)', C_OA, 'start'),
            (hoods['ERV-IN'], (482, 98), 'ERV FRESH AIR hood', C_OA, 'start'),
            (P2(96.0, ERV_EA_N), (384, -26), 'EA 6" insulated: out of the unit\'s E end,\nback over it, '
             'down and out through S2', C_EA, 'start'),
            (hoods['ERV-OUT'], (350, -24), 'ERV EXHAUST\nhood', C_EA, 'end'),
            (ff['out'], (219, 3), 'LATER BATH FAN:\nduct over tie beam', '#333', 'end'),
            (leg2('SA4', 0.72), (322, 153), 'SA 4" to the office', C_SA, 'start'),
            (leg2('RA', 0.48), (322, 119), 'RA 6" bath exhaust', C_RA, 'start'),
            ((bf['x'], 192.0), (470, 150), f'SA over the ceiling, between\nrafters {by["no"][0]} and {by["no"][1]}', C_SA, 'start'),
            (add(r['s2'], (4, 0)), (352, 100), f'SR-2 BEDROOM,\n{cfm("SR-2")}', C_SA, 'start'),
            (add(r['s3'], (-4, 0)), (300, 262), f'SR-3 LIVING,\n{cfm("SR-3")}', C_SA, 'end'),
            (add(p1, (-1, 0), 3), (70, 92), f'SR-1 OFFICE,\n{cfm("SR-1")}', C_SA, 'end'),
            (r['e1'], (262, 222), f'EG-1 HALF BATH, {cfm("EG-1")}', C_RA, 'middle'),
            (add(pe2, (0, -1), 3), (196.5, 60), f'EG-2 MASTER\nBATH, {cfm("EG-2")}', C_RA, 'end'),
            (along(r['tr'], 0.5)[0], (64, 213), f'PASSIVE 6" transfer, {fmt_fi(d.XFER["z"])} AFF\n(office to kitchen)',
             C_TR, 'start'),
            (add(t1, (0, -1), 3), (26, 68), 'T-1', C_TR, 'start'),     # W of SR-1
            (add(t2, (0, 1), 3), (64, 227), 'T-2', C_TR, 'start'),
            ((t3x, 155.5), (88, 191), f'T-3 {d.T3["w"]:g}" x {d.T3["h"]:g}", {fmt_fi(d.T3["z"])} AFF\n'
             f'(dryer air; D4 gap {fin(D4_GAP)})', C_TR, 'start')):
        callout(v, pt_, q, txt, col, anc)
    # separation check, OA hood to EA hood
    pi, po, sep = erv_hoods(m)
    v.pline([pi, po], stroke='#555', sw=0.8, extra='stroke-dasharray="3 4"')
    q = m.pt('S2', 62.0, -13.0)
    v.text(q, f'{fmt_fi(sep)} OA-EA', size=PX8, fill='#555', rot=gen_cmu2.upright(math.degrees(
        math.atan2(po[1] - pi[1], po[0] - pi[0]))))
    boost = lambda *ks: ' / '.join(str(ERV_CFM[k][1]) for k in ks)
    sh = new_sheet(doc, fields('M-101', sheet_of, 'MECHANICAL: ERV DUCTING',
                               'Supply, bath exhaust, outdoor air, transfer'), notes=[
        ('LEGEND', ['Green OA outdoor air; brown EA exhaust; blue SA supply; red '
                    'RA bath exhaust; purple dashed transfer. Grilles: SR-# supply, EG-# '
                    'exhaust, T-# transfer. VD-#: balancing damper.']),
        ('AIRFLOW', [
            f'Continuous 40 cfm: SR-1 office {ERV_CFM["SR-1"][0]}, SR-2 bedroom {ERV_CFM["SR-2"][0]}, SR-3 living '
            f'{ERV_CFM["SR-3"][0]}; EG-1, EG-2 {ERV_CFM["EG-1"][0]} each (FBC-R M1507.4). Whole house by '
            f'M1507.3: {vent_cfm(m, 1):.0f} cfm, {vent_cfm(m, 2):.0f} if the office counts as a bedroom.',
            f'Boost 100 cfm: supply {boost("SR-1", "SR-2", "SR-3")}, exhaust {boost("EG-1", "EG-2")}, by a timer '
            'at each bath\'s light switch (BOOST, E-102; two at most).',
            f'VD-1 office; VD-2 bedroom, VD-3 living, in their {fin(d.ERV_BAY["reg"][0])} x {fin(d.ERV_BAY["reg"][1])} registers; VD-4 half bath, VD-5 master bath, behind their grilles. '
            'Set and TESTED BALANCED at start-up: the energy code route needs it (G-003).']),
        ('DUCTS', [
            'OA, EA 6", insulated, ~8" over the jacket. RA 6", then 4" to each bath. '
            'SA 6" at the unit, then 5" to the ceiling, 4" to the office. Smooth metal, joints sealed.',
            'At each port: 6" of flexible duct, then straight to 2\'-0" before the first elbow (maker: 2 to 3 ft).',
            'EA lies on the ERV\'s rails, on wide saddles: it goes in before the rails. OA, EA '
            'fall to their hoods.']),
        ('TERMINATIONS', [
            f'ERV exhaust hood {fmt_fi(sep)} from the fresh air hood (>= 10\'-0", M1506); >= 3\'-0" '
            'from operable openings and the property line. Fresh air: bird screen, no flap; exhaust: flap.'])])
    more = [
        ('OTHER VENTS', [
            'RANGE HOOD VENT: 6" sleeve in block 1" N of the range centre, '
            f'{fmt_fi(m.pen_z(next(o for o in m.openings if o.id == "RANGE-VENT")))} AFF, flapped wall cap; hood 400 cfm at most. Hood sizes: A-302. '
            f'DRYER VENT: {fin(d.DRYER_VENT["d"])} core, {fmt_fi(d.DRYER_VENT["s"])} on W, '
            f'{fmt_fi(d.DRYER_VENT["z"])} AFF: A-402.']),
        ('ROUTING', [
            'Nothing goes through the roof. RA and the office SA pass P-CLO just under its top plates (RA beside '
            'D7, SA over D7\'s header), then run up the bedroom side of the bath wall in a plywood '
            'soffit that rises with the ceiling (A-105).',
            f'EG-2: down to {fmt_fi(ERV_E2[1])} AFF, through the shower wall under the water pipes. '
            'EG-1 and the SA: through P-HB-E over the pipes (A-403) into the half bath soffit; EG-1 in its '
            'underside, the SA on to SR-1.',
            f'SA, bedroom and living: 5" W to a boot in the closet ceiling, flat duct between rafters {by["no"][0]} and {by["no"][1]} to SR-2, 4" oval over P-LV-BR '
            f'to SR-3 (cut block: S-001, question 18). IN BEFORE FOAM AND GYPSUM.']),
        ('DOORS + ERV', [f'Half bath door D5: a {fin(D5_GAP)} gap under its leaf, {36 * D5_GAP:.0f} sq in, lets in the air '
                         'EG-1 takes out (A-104). The barn door vents at its edges.',
                         'ERV: basis of design Panasonic FV-11ES1, 28-5/8" x 20-1/2" x 10", 51 lb, hung flat, '
                         'filter door down (reached through opening D8), controls toward the closet front, '
                         'standard ports; nothing is fastened to the rafters.'])]
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    band = 190 * U
    corner_note(sh, 'HOLES IN BLOCK WALLS', HOLE_RULES, y=dr.y0 + dr.height * 0.40)
    fr = lambda a, b, c, e: fitz.Rect(dr.x0 + dr.width * a, dr.y0 + dr.height * b, dr.x0 + dr.width * c, dr.y0 + dr.height * e)
    k0, k1 = ff['no']
    rest = notes_block(pen, fr(0.44, 0.54, 0.755, 0.75), [('LATER BATH FAN: DUCT ONLY', [
        f'The fan is NOT IN CONTRACT. Now, before the foam and the gypsum: {fin(fq["duct"][0])} x {fin(fq["duct"][1])} (4" oval) metal duct between rafters '
        f'{k0} and {k1}, over BD\'s tie beam, falling out with the roof; outlet with a flap in the notch soffit, 3\'-0" or more from W3-MB. '
        'Seal the joints, and the duct to the block. Cap it inside; blank plate on a gasket outside.',
        f'Later: cut a {fin(fq["housing"] + 0.25)} square hole round the blank box (E-102), add a fan at most {fin(fq["depth"])} deep, 50 to 100 cfm, listed for '
        f'insulated ceilings; GFCI. Examples: {fq["name"]}; outlet {fq["outlet"]} (maker to OK the 2:12 roof).',
        'CITY TO CONFIRM: a ducted outlet in a closed soffit (FBC-R M1501.1).'])])
    assert not rest, rest
    place_det(sh, fan_det(m), fitz.Rect(dr.x0 + 8 * U, dr.y0 + dr.height * 0.505, dr.x0 + dr.width * 0.43, dr.y1 - 246 * U),
              'LATER BATH FAN: DUCT OVER BD', '. Looking W', align='bottom', halign='left')
    place_plan(sh, v, extra_bottom=band, valign='top',
               arrow_at=(dr.x0 + dr.width * 0.775, dr.y0 + dr.height * 0.742))
    place_det(sh, bay_det(m), fitz.Rect(dr.x0 + dr.width * 0.765, dr.y0 + dr.height * 0.543, dr.x1 - 4 * U, dr.y0 + dr.height * 0.69),
              'SUPPLY OVER THE CEILING', '. At SR-2', align='top', halign='left')
    place_det(sh, erv_hang_det(m), fitz.Rect(dr.x1 - 232 * U, dr.y0 + 6 * U, dr.x1 - 4 * U,
                                             dr.y0 + dr.height * 0.36),
              'HANGING THE ERV', '. Cut, looking SW', align='top', halign='left',
              title_x=dr.x1 - 215 * U)
    x0 = dr.x0 + dr.width * 0.438
    w = (dr.x1 - x0) / 2
    for i, up in enumerate((False, True)):
        z = ERV_UP_Z if up else ERV_LOW_Z
        place_det(sh, erv_level_det(m, up), fitz.Rect(x0 + i * w, dr.y1 - 182 * U, x0 + (i + 1) * w - 4 * U, dr.y1 - 4 * U),
                  f'{"UPPER" if up else "LOWER"} CLOSET DUCTS, S2 BELOW', f'. {fmt_fi(z)} AFF',
                  align='bottom', halign='left')
    rest = notes_block(pen, fitz.Rect(dr.x0 + 8 * U, dr.y1 - 240 * U, x0 - 12 * U, dr.y1 - 4 * U), sh['overflow'] + more)
    assert not rest, rest
    sh['overflow'] = []
    return sh


ERV_LEVEL_S = 131.0       # the enlarged closet plans stop here
ERV_LEVEL_CUT = 92.5      # z between the two levels


def clip_z(pts, f):
    """Pieces of a 3-D polyline where f(p) >= 0 (f linear along each segment)."""
    out, cur = [], []
    for a, b in zip(pts, pts[1:]):
        fa, fb = f(a), f(b)
        if fa >= 0 and not cur:
            cur = [a]
        if fa * fb < 0:
            t = fa / (fa - fb)
            q = tuple(p_ + (q_ - p_) * t for p_, q_ in zip(a, b))
            cur.append(q)
            if fb < 0:
                out.append(cur)
                cur = []
        if fb >= 0:
            cur.append(b)
    if len(cur) > 1:
        out.append(cur)
    return out


def erv_level_det(m: Model, upper):
    """Det 1:32: the closet's E part in plan at the ERV's ports, or above the unit; S2 at the
    bottom, x = -s."""
    det = Det(32)
    g2, h = m.geo['S2'], d.ERV_HANG
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    env, t, tf, smax = d.INSUL_T + d.EIFS_T, d.WALL_T, m.t_in, ERV_LEVEL_S
    clo = gf.part_by_id('P-CLO')
    nc = sum((clo.pts[0][k] - g2['p0'][k]) * g2['n'][k] for k in (0, 1))
    c0, c1, ntop = nc - clo.t / 2, nc + clo.t / 2, nc + clo.t / 2 + 1.5
    R = lambda sa, sb, na, nb, **k: det.rect(-sa, na, -sb, nb, **k)
    # walls: E (right) and S2 (bottom), foam + EIFS outside
    R(-env, smax, -env, 0, fill='#f6cdd6', stroke='#555', sw=0.5)
    R(-env, 0, -env, ntop, fill='#f6cdd6', stroke='#555', sw=0.5)
    R(0, smax, 0, t, fill='#e4e4e4', sw=0.8)
    R(0, t, 0, ntop, fill='#e4e4e4', sw=0.8)
    R(tf, smax, c0, c1, fill='#f3e3c3', stroke='#8e5a2b', sw=0.8)
    sc = sum((clo.pts[0][k] - g2['p0'][k]) * g2['u'][k] for k in (0, 1))
    for i, (a, b) in enumerate(clo.doors):               # openings under the cut, dashed
        a, b = sc + a, min(sc + b, smax)
        R(a, b, c0, c1, stroke='#8e5a2b', sw=0.7, extra='stroke-dasharray="4 3"')
        det.text((-(a + b) / 2, c0 + 1.0), f'door {("D8", "D7")[i]} under', 7.5, anchor='middle', fill='#8e5a2b')
    det.line([(-smax, -env - 1.5), (-smax, ntop + 0.5)], stroke='#555', sw=0.7, extra='stroke-dasharray="8 3 2 3"')
    ops = {o.id: sum(m.op_s[o.id]) / 2 for o in m.openings if o.id.startswith('ERV')}
    oi, ox = (next(o for o in m.openings if o.id == k) for k in ('ERV-IN', 'ERV-OUT'))
    ni = m.geo['E']['L'] - ops['ERV-IN']
    unit = dict(stroke='#123', sw=1.3)
    if upper:
        R(s0, s1, it.n0, it.n1, extra='stroke-dasharray="5 3"', **unit)
    else:
        R(s0, s1, it.n0, it.n1, fill='#dfe9f7', **unit)
    to = lambda p: (-sum((p[k] - g2['p0'][k]) * g2['u'][k] for k in (0, 1)),
                    sum((p[k] - g2['p0'][k]) * g2['n'][k] for k in (0, 1)), p[2])
    if upper:                                              # rails and ledgers, under the ducts
        for a in h['at']:
            R(s0 + a - h['t'] / 2, s0 + a + h['t'] / 2, tf, c0, fill='#e6cf9f', stroke='#8e5a2b', sw=0.8)
        for a, b in ((tf, tf + h['t']), (c0 - h['t'], c0)):
            R(s0 + h['at'][0] - h['past'] + 1.0, s0 + h['at'][1] + h['past'] - 1.0, a, b, fill='#e6cf9f', stroke='#8e5a2b', sw=0.8)
    sign = 1 if upper else -1
    ends = []
    for q in erv_ducts(m):
        col = ERV_COL[q['sys']]
        for pc in clip_z([to(p) for p in q['pts']], lambda p: sign * (p[2] - ERV_LEVEL_CUT)):
            for pd in clip_z(pc, lambda p: p[0] + smax):
                for pe in clip_z(pd, lambda p: ntop - p[1]):
                    pl = [p[:2] for p in pe]
                    if pline_len(pl) < 0.05:
                        ends.append((pl[0], q))
                        continue
                    if q['od'] > q['dia']:
                        det.line(pl, stroke=col, sw=q['od'] * det.Q, extra='stroke-opacity="0.13" stroke-linejoin="round"')
                    det.line(pl, stroke=col, sw=q['dia'] * det.Q, extra='stroke-opacity="0.30" stroke-linejoin="round"')
                    det.line(pl, stroke=col, sw=1.0)
    def ring(p, dia, col, down):                       # a duct seen end on: x away, dot toward you
        pts = [(p[0] + dia / 2 * math.cos(math.pi * k / 12), p[1] + dia / 2 * math.sin(math.pi * k / 12)) for k in range(24)]
        det.poly(pts, fill='#fff', stroke=col, sw=1.4)
        c = dia / 2 * 0.707
        if down:
            det.line([(p[0] - c, p[1] - c), (p[0] + c, p[1] + c)], stroke=col, sw=0.9)
            det.line([(p[0] - c, p[1] + c), (p[0] + c, p[1] - c)], stroke=col, sw=0.9)
        else:
            det.poly([(p[0] + 0.7 * math.cos(math.pi * k / 6), p[1] + 0.7 * math.sin(math.pi * k / 6)) for k in range(12)],
                     fill=col, stroke='none')
    n_lo, n_hi = h['port']
    sr, st = s0 - ERV_STRAIGHT - ERV_ELL, s1 + ERV_STRAIGHT + ERV_TEE
    eo = ops['ERV-OUT']
    T = lambda s, n, txt, col, **k: det.text((-s, n - 1.0), txt, 8, anchor=k.pop('anchor', 'middle'), fill=col, weight='bold', **k)
    if not upper:
        ring((-st, n_hi), 5.0, C_SA, False)
        ring((-eo, ERV_EA_N), 6.0, C_EA, False)
        T((s0 + s1) / 2, (it.n0 + it.n1) / 2, 'ERV', '#123')
        T(27.0, ni + 0.4, 'OA 6"', C_OA)
        T(33.0, n_hi, 'EA 6"', C_EA)
        T(86.0, n_hi, 'SA 6"', C_SA)
        T(86.0, n_lo, 'RA 6"', C_RA)
        for p, q, txt, col, an in (
                ((-eo, ERV_EA_N + 1.5), (-124.0, c1 + 10.5), f'EA down, out S2 at {fmt_fi(m.pen_z(ox))} AFF', C_EA, 'start'),
                ((-st, n_hi + 1.5), (-100.0, c1 + 5.5), 'SA 5" up', C_SA, 'start'),
                ((-sr - 0.6, 21.5), (3.0, c1 + 10.5), 'EA up, back over', C_EA, 'end'),
                ((-3.0, ni), (3.0, c1 + 5.5), f'OA sleeve, {fmt_fi(m.pen_z(oi))} AFF', C_OA, 'end')):
            det.leader(p, q, txt, col=col, anchor=an)
        T(121.5, ERV_SA_N, 'SA 4"', C_SA)
        T(119.0, ERV_RA_N, 'RA 6"', C_RA)
        # the maker's straight runs, under wall S2
        for a, b, txt in ((s0, s0 - ERV_STRAIGHT, fmt_fi(ERV_STRAIGHT)), (s1, s0, fmt_fi(s1 - s0)), (s1 + ERV_STRAIGHT, s1, fmt_fi(ERV_STRAIGHT))):
            det.dim((-a, -env), (-b, -env), (0, -6.0), txt)
        det.dim((-s0, -env), (-tf, -env), (0, -12.5), f'{fmt_fi(s0 - tf)} OA')
        det.dim((-eo, -env), (0, -env), (0, -19.0), f'{fmt_fi(eo)} to the EA sleeve')
    else:
        for a in h['at']:                                  # the chains, on the rails
            for n in h['eye']:
                det.poly([(-(s0 + a) + 0.8 * math.cos(math.pi * k / 6), n + 0.8 * math.sin(math.pi * k / 6)) for k in range(12)],
                         fill='#222', stroke='none')
        ring((-st, n_hi), 5.0, C_SA, True)
        ring((-eo, ERV_EA_N), 6.0, C_EA, True)
        T((s0 + s1) / 2, ERV_EA_N, 'EA 6"', C_EA)
        T(st + 14.0, n_hi, 'SA 5"', C_SA)
        T((s0 + s1) / 2, (it.n0 + it.n1) / 2, 'ERV below', '#123')
        det.leader((-eo, ERV_EA_N + 1.5), (-124.0, c1 + 10.5), 'EA down to its sleeve', col=C_EA)
        det.leader((-st, n_hi + 1.5), (-100.0, c1 + 5.5), 'SA 5" from the tee; W to the boot', col=C_SA)
        det.leader((-(s0 + h['at'][1]), 33.0), (-64.0, c1 + 10.5), 'rail; a chain at each dot')
        det.dim((-(s0 + h['at'][1]), -env), (-(s0 + h['at'][0]), -env), (0, -6.0), fmt_fi(h['at'][1] - h['at'][0]) + ' rails')
        det.dim((-eo, -env), (-sr, -env), (0, -12.5), f'{fmt_fi(eo - sr)}, EA back over the ERV')
    return det


def erv_hang_facts(m: Model):
    """Across the closet at the ERV's middle, n in from S2's outside face: s, the unit's and
    P-CLO's faces, the rails' s, and the ceiling z(n)."""
    h, g = d.ERV_HANG, m.geo['S2']
    it = next(i for i in m.items if i.id == 'ERV')
    s0, s1 = m.item_span(it)
    clo = gf.part_by_id('P-CLO')
    nc = sum((clo.pts[0][k] - g['p0'][k]) * g['n'][k] for k in (0, 1))
    s = (s0 + s1) / 2
    rails = [s0 + a for a in h['at']]
    return dict(s=s, unit=(it.n0, it.n1), clo=(nc - clo.t / 2, nc + clo.t / 2),
                face=d.WALL_T + d.INT_SKIM, rails=rails, ledger=(rails[0] - h['past'], rails[1] + h['past']),
                ceil=lambda n, q=s: m.tie_top(m.pt('S2', q, n)))


def erv_hang_det(m: Model):
    """Det 1:16: the ERV under two rails, S2 at the left, the closet front P-CLO at the right."""
    f, h = erv_hang_facts(m), d.ERV_HANG
    det = Det(16)
    WOOD, EDGE = '#f3e3c3', '#8e5a2b'
    z, t, (c0, c1), lo = f['ceil'], d.WALL_T, f['clo'], 68.0
    (u0, u1), (r0, r1), lt = h['unit'], h['rail'], h['t']
    env = d.INSUL_T + d.EIFS_T
    band_ = lambda n0, n1, a, b, **k: det.poly([(n0, z(n0) + a), (n1, z(n1) + a), (n1, z(n1) + b),
                                                (n0, z(n0) + b)], **k)
    det.rect(-env, lo, 0, 88, fill='#f6cdd6', stroke='#555', sw=0.5)
    det.poly([(-env, 88), (0, 88), (0, z(0)), (-env, z(-env))], fill='#f6cdd6', stroke='#555', sw=0.5)
    det.rect(0, lo, t, 88, fill='#ececec', sw=0.8)
    det.line([(0, 80), (t, 80)], stroke='#888', sw=0.6)
    det.poly([(0, 88), (t, 88), (t, z(t) + d.RAFTER_SEAT - 1.5), (0, z(0) + d.RAFTER_SEAT - 1.5)], fill='#e9cf8f', sw=1.0)
    gy, (rh, rt) = d.RAFTER_SEAT, (q for _n, q in d.ROOF_LAYERS[1:])
    band_(0, t, gy - 1.5, gy, fill='#b9d3a2', sw=0.8)
    band_(-env, c1 + 2, gy, gy + rh, fill=WOOD, sw=1.0)
    band_(1.5, c1 + 2, gy + rh - d.ROOF_FOAM, gy + rh, fill='#fdf3c8', sw=0.6)
    band_(-env, c1 + 2, gy + rh, gy + rh + rt, fill='#b98f5a', sw=0.8)
    band_(t, c1 + 2, 0, gy, fill='#e3e3e3', sw=0.6)
    g, hp = d.WALL_GAP, d.HEAD_PLATE                            # P-CLO over its door
    band_(c0 + d.PLY_T, c1 - d.PLY_T, -hp, 0, fill='#d9b779', stroke=EDGE, sw=0.8)
    band_(c0 + d.PLY_T, c1 - d.PLY_T, -hp - g - 3, -hp - g, fill=WOOD, stroke=EDGE, sw=0.8)
    det.poly([(c0 + d.PLY_T, 84), (c1 - d.PLY_T, 84), (c1 - d.PLY_T, z(c1) - hp - g - 3.1),
              (c0 + d.PLY_T, z(c0) - hp - g - 3)], fill=WOOD, stroke=EDGE, sw=0.8)
    det.rect(c0 + d.PLY_T, d.CLOSET_RO_H, c1 - d.PLY_T, 84, fill=WOOD, stroke=EDGE, sw=0.8)
    for a, b in ((c0, c0 + d.PLY_T), (c1 - d.PLY_T, c1)):
        det.poly([(a, d.CLOSET_RO_H), (b, d.CLOSET_RO_H), (b, z(b) - g), (a, z(a) - g)], fill='#b98f5a', stroke=EDGE, sw=0.6)
    det.rect(f['face'], r0, f['face'] + lt, r1, fill='#b9d3a2', sw=1.1)
    det.rect(c0 - lt, r0, c0, r1, fill=WOOD, sw=1.1)
    det.rect(f['face'] + lt, r0, c0 - lt, r1, fill='#e6cf9f', sw=1.0)      # the SW rail, past the unit's end
    for a, b in ((f['face'] - 1.7, f['face'] + lt), (c0 - lt, c0 + 2.0)):
        det.line([(a, (r0 + r1) / 2), (b, (r0 + r1) / 2)], stroke='#7d3cb5', sw=1.8)
    circ = lambda n, q, dia, **k: det.poly([(n + dia / 2 * math.cos(math.pi * i / 12), q + dia / 2 * math.sin(math.pi * i / 12))
                                            for i in range(24)], **k)
    e0, e1 = f['unit']
    n_lo, n_hi = h['port']
    zp = u0 + h['plate']
    det.rect(h['hang'][0] - 0.6, zp - 0.5, h['hang'][1] + 0.6, zp + 0.2, fill='#777', stroke='none')   # L plates
    det.rect(e0, u0, e1, u1, fill='#dfe9f7', stroke='#123', sw=1.2)
    for q, q1 in zip(h['hang'], h['eye']):                       # chains, past the unit's end, up its rail
        det.line([(q, zp), (q1, (r0 + r1) / 2)], stroke='#333', sw=1.5, extra='stroke-dasharray="2.5 1.5"')
        circ(q1, (r0 + r1) / 2, 0.9, fill='#333', stroke='none')
    for q in (n_lo, n_hi):
        circ(q, ERV_LOW_Z, 6.0, stroke='#123', sw=0.7, extra='stroke-dasharray="3 2"')
    for n, dia, od, col, tx in ((ERV_EA_N, 6.0, ERV_WRAP['EA'], C_EA, 'EA'),):
        circ(n, ERV_UP_Z, od, fill='#f4f4f4', stroke='#999', sw=0.6)
        circ(n, ERV_UP_Z, dia, fill='#fff', stroke=col, sw=1.2)
        det.text((n, ERV_UP_Z - 1.0), tx, 8, anchor='middle', weight='bold', fill=col)
    det.text(((e0 + e1) / 2, u0 + 1.6), 'ERV', 9, anchor='middle', weight='bold')
    det.tick = 0.9
    det.dim((f['face'], lo + 2.0), (c0, lo + 2.0), (0, 0), fmt_fi(c0 - f['face']))
    det.dim((e0 + 5.0, lo + 3.5), (e0 + 5.0, u0), (0, 0), '')
    det.text((e0 + 7.0, (lo + u0) / 2 + 0.6), fmt_fi(u0) + ' AFF', 8, fill='#0b5d3b', weight='bold')
    xl, yl = f['face'] + lt / 2, z(20) + d.ROOF_T + 8.5
    det.leader((xl, r1 - 0.7), (xl, yl), 'PT 2x4 ledger on the S2 tie beam,')
    det.text((xl + 0.4, yl - 3.2), '1/4" concrete screws, 1-1/2" into it', 8, fill='#333')
    x = c1 + 4.0
    for p_, y, lines in (
            ((c1 + 0.5, z(c1) + 5), 119.8, ('rafters: nothing is', 'fastened to them')),
            ((c0 + 2.2, z(c0 + 2.2) - hp - g / 2), 112.9, ('gap over the wall P-CLO:', 'S-502 detail 7')),
            ((ERV_EA_N + 4.0, ERV_UP_Z), 106.0, ('EA lies on the rails,', 'on wide saddles')),
            ((c0 - lt / 2, r1 - 0.6), 99.1, ('2x4 ledger, screws into', 'every stud of P-CLO')),
            ((c0 - 2.6, r0 + 1.0), 92.2, ('(2) 2x4 rails on edge, in', f'hangers, {fmt_fi(r0)} AFF')),
            ((h['hang'][1], zp), 78.4, ('four chains, 66 lb each,', f'to L plates {fin(h["hang"][1] - h["hang"][0])} apart')),
            ((n_hi, ERV_LOW_Z - 3.0), 71.5, ('ports, on both ends', f'{fin(n_hi - n_lo)} apart'))):
        det.leader(p_, (x, y), lines[0])
        det.text((x + 0.4, y - 3.2), lines[1], 8, fill='#333')
    return det


# ==========================================================================
# M-102 mini-split
# ==========================================================================
# three single-zone systems; outdoor units on the E wall, NW from W2-BR
ODU_W, ODU_D, ODU_STANDOFF, ODU_GAP = 32.0, 13.0, 6.0, 12.0
ODU_TOP = d.MINISPLIT['pad'] + d.MINISPLIT['odu'][2]      # above grade
ODU_FROM_WINDOW = 6.0                  # ODU-1 casing to the W2-BR NW jamb (RO)
ODU_SERVES = ('BEDROOM', 'LIVING', 'OFFICE')
LS_RISER_S = d.E_S0 + 133.5            # E s: riser + sleeve into the living cove, within 1-1/2" of a cell's centre
LS_SLEEVE_Z = 100.0                    # sleeve centre AFF (course 13)
LS_COVE = 4.0                          # line-set run off the P-LV-BR living face


def odus(m: Model):
    """[(id, serves, s0, s1)] along E, ODU-1 next to the bedroom window."""
    j0 = m.op_s['W2-BR'][0]
    out, s1 = [], j0 - ODU_FROM_WINDOW
    for i, room in enumerate(ODU_SERVES):
        out.append((f'ODU-{i + 1}', room, s1 - ODU_W, s1))
        s1 -= ODU_W + ODU_GAP
    return out


def ms_heads():
    """{room: (point on the wall face, inward normal)} of the wall heads."""
    out = {}
    for fx, room in zip([f for f in d.FIXTURES if f['kind'] == 'ms'],
                        ('LIVING', 'BEDROOM', 'OFFICE')):
        _, pid, sp, side = fx['at']
        out[room] = at_part(pid, sp, side)
    return out


def ls_routes(m: Model):
    """Plan polylines of the three line sets (inside part) and the shared
    exterior run, plus condensate routes."""
    # Dec 20 owner: all three line sets in the LIVING cove box on P-LV-BR
    # (with strip b); LS-3 goes on W in the kitchen cove on P-KIT-S (strip a)
    # to the laundry / half bath wall P-HALL-E, down it to P-OFF-N and into
    # the office: nothing crosses the middle of a ceiling.
    lv = gf.part_by_id('P-LV-BR')
    kit = gf.part_by_id('P-KIT-S')
    hall = gf.part_by_id('P-HALL-E')
    heads = ms_heads()
    pen_in = m.pt('E', LS_RISER_S, m.t_in)
    def cove(sp, off=LS_COVE):
        c, u = gf.part_at(lv, sp)
        return add(c, gf.side_normal(u, 'L'), lv.t / 2 + off)
    L = math.dist(*lv.pts)
    s_end = L - 2
    br = [pen_in, cove(s_end), cove(22.8 + 6), gf.part_at(lv, 22.8 + 6)[0],
          heads['BEDROOM'][0]]
    lvr = [pen_in, cove(s_end, 6), cove(22.8 + 3, 6), heads['LIVING'][0]]
    off_h = heads['OFFICE'][0]
    ky = kit.pts[0][1] + kit.t / 2 + 8                 # kitchen cove, 8" off P-KIT-S
    # corner of the two cove lines (P-LV-BR living face offset 8 meets y = ky)
    c8 = cove(0.0, 8)
    lu = gf.part_at(lv, 0.0)[1]
    corner = (c8[0] + (ky - c8[1]) / lu[1] * lu[0], ky)
    hx = hall.pts[0][0]
    # LS-3: down P-HALL-E, then W inside P-OFF-N (non-bearing: over a flat
    # header at the office door) to the head over that door
    offn = gf.part_by_id('P-OFF-N').pts[0][1]
    of = [pen_in, cove(s_end, 8), corner, (hx, ky), (hx, kit.pts[0][1]),
          (hx, offn), (off_h[0], offn), off_h]
    # condensate: office head -> washer box; living + bedroom -> air gap -> trap primer
    wb = at_part('P-HALL-E', 32, 'L', 1)[0]
    c_of = [off_h, (d.HALL_X - 4, 106.75), (d.HALL_X, 110.0), (d.HALL_X, wb[1])]
    ag = (d.HB_E_X, d.MB_Y + d.T6 / 2 + 3)             # air-gap box in P-HB-E, half bath face, S end (A-403)
    c_lb = [heads['BEDROOM'][0], lv.pts[0], (d.HB_E_X, d.KIT_Y - d.T6 / 2 - 1), ag]
    return dict(br=br, lv=lvr, of=of, pen_in=pen_in, heads=heads, c_of=c_of,
                c_lb=c_lb, ag=ag, wb=wb)


def ls_lengths(m: Model):
    """Line-set length (ft) per room: exterior run + riser + plan run + drop."""
    r = ls_routes(m)
    grade = d.FF_GRADE
    rise = LS_SLEEVE_Z + grade - 12.0                  # from 12" above grade
    out = {}
    for (oid, room, s0, s1), key in zip(odus(m), ('br', 'lv', 'of')):
        ext = abs((s0 + s1) / 2 - LS_RISER_S) + 12
        drop = 24.0 if room == 'OFFICE' else 12.0
        out[room] = (ext + rise + pline_len(r[key]) + drop) / 12
    return out


def vent_cfm(m: Model, bedrooms):
    """Whole-house ventilation by the FBC-R M1507.3 formula (cfm)."""
    return 0.01 * m.outline_area(-d.INSUL_T - d.EIFS_T) / 144 + 7.5 * (bedrooms + 1)


# wall brackets of the three heat pump controllers (FBC-EC R403.1.1), M-102
TSTAT_Z = 48.0
TSTATS = [(('part', 'P-LV-BR', 124.0, 'L'), 'T1'), (('part', 'P-LV-BR', 62.0, 'R'), 'T2'), (('part', 'P-OFF-N', 98.0, 'R'), 'T3')]


def write_minisplit(m: Model, doc, sheet_of):
    v = plan_base(m, kinds=BASE_FIX + ('ms',))
    env = d.INSUL_T + d.EIFS_T
    r = ls_routes(m)
    lens = ls_lengths(m)
    for oid, room, s0, s1 in odus(m):
        n0, n1 = -env - ODU_STANDOFF, -env - ODU_STANDOFF - ODU_D
        v.poly(gen_cmu2.band(m, 'E', s0, s1, n0, n1), fill='#cfe7ea', stroke=C_LS, sw=1.6)
        v.poly(gen_cmu2.band(m, 'E', s0, s1, n1 - 2, n1 - 26), fill='none', stroke=C_LS,
               sw=0.7, extra='stroke-dasharray="3 3"')
        v.text(m.pt('E', (s0 + s1) / 2, (n0 + n1) / 2), oid, size=PX8 + 1, weight='bold',
               fill=C_LS, rot=gen_cmu2.upright(m.geo['E']['h']), dy=4)
        # disconnect on the wall above the unit, mid-length
        v.poly(gen_cmu2.band(m, 'E', (s0 + s1) / 2 - 2.5, (s0 + s1) / 2 + 2.5, -env, -env - 3),
               fill=C_EL, stroke='none')
    # exterior line-hide behind the units, ~12" above grade, to the riser
    lo = odus(m)[-1]
    ext = [m.pt('E', (lo[2] + lo[3]) / 2, -env - 2), m.pt('E', LS_RISER_S, -env - 2)]
    duct(v, ext, 4.0, C_LS)
    riser = m.pt('E', LS_RISER_S, -env - 2)
    v.add(f'<circle cx="{v.X(riser[0]):.2f}" cy="{v.Y(riser[1]):.2f}" r="{3.0 * S:.2f}" '
          f'fill="#fff" stroke="{C_LS}" stroke-width="1.4"/>')
    duct(v, [riser, r['pen_in']], 4.0, C_LS)
    for key in ('br', 'lv', 'of'):
        duct(v, r[key], 2.5, C_LS)
    # living cove / line-set box along P-LV-BR, kitchen cove along P-KIT-S
    # E of P-HALL-E (E-102)
    lv = gf.part_by_id('P-LV-BR')
    L = math.dist(*lv.pts)
    def cv(sp, off):
        c, u = gf.part_at(lv, sp)
        return add(c, gf.side_normal(u, 'L'), lv.t / 2 + off)
    v.poly([cv(0, 0), cv(L, 0), cv(L, 11), cv(0, 11)], fill='none', stroke='#777', sw=0.8,
           extra='stroke-dasharray="6 3"')
    kit = gf.part_by_id('P-KIT-S')
    y0k = kit.pts[0][1] + kit.t / 2
    hx = gf.part_by_id('P-HALL-E').pts[0][0] - 3
    v.poly([(hx, y0k), (kit.pts[1][0], y0k), (kit.pts[1][0], y0k + 11), (hx, y0k + 11)],
           fill='none', stroke='#777', sw=0.8, extra='stroke-dasharray="6 3"')
    # condensate (dashed) + air gap / washer box
    for c in ('c_of', 'c_lb'):
        v.pline(r[c], stroke='#1f6fd1', sw=1.2, extra='stroke-dasharray="5 3"')
    for q in (r['ag'], r['wb']):
        v.poly([add(q, (-2.5, -2.5)), add(q, (2.5, -2.5)), add(q, (2.5, 2.5)), add(q, (-2.5, 2.5))],
               fill='#fff', stroke='#1f6fd1', sw=1.2)
    for spec, tag in TSTATS:
        p, n = where(m, spec)
        c = add(p, n, 0.6)
        v.poly([add(c, (n[1], -n[0]), k) if not j else add(add(c, (n[1], -n[0]), k), n, j) for k, j in ((-3, 0), (3, 0), (3, 2.4), (-3, 2.4))],
               fill=C_LS, stroke='#000', sw=0.5)
        v.text(add(p, n, 17.0 if tag == 'T1' else 9.0), tag, size=PX8 + 1, fill=C_LS, weight='bold', dy=4, halo=True)
    h = r['heads']
    o1, o2, o3 = odus(m)
    for p_, q, txt, col, anc in (
            (m.pt('E', (o1[2] + o1[3]) / 2, -env - ODU_STANDOFF - ODU_D), (486, 196),
             f'ODU-1 bedroom, 6k\n{fin(ODU_FROM_WINDOW)} from W2-BR', C_LS, 'start'),
            (m.pt('E', (o2[2] + o2[3]) / 2, -env - ODU_STANDOFF - ODU_D), (452, 262),
             'ODU-2 kitchen /\nliving, 12k', C_LS, 'start'),
            (m.pt('E', (o3[2] + o3[3]) / 2, -env - ODU_STANDOFF - ODU_D), (420, 330),
             'ODU-3 office, 6k\n(under fixed W2-LV)', C_LS, 'start'),
            (riser, (486, 160), f'riser + sleeve\n@ {fmt_fi(LS_SLEEVE_Z)} AFF', C_LS, 'start'),
            (along(r['lv'], 0.45)[0], (250, 262), 'line sets in\ncove C3 (A-105)', C_LS, 'start'),
            (h['BEDROOM'][0], (282, 120), f'BR head, LS-1 ~{lens["BEDROOM"]:.0f} ft', C_LS, 'start'),
            (h['LIVING'][0], (206, 236), f'LIV head, LS-2 ~{lens["LIVING"]:.0f} ft', C_LS, 'start'),
            (along(r['of'], 0.62)[0], (150, 214), f'LS-3 ~{lens["OFFICE"]:.0f} ft: cove C2\n(P-KIT-S), down P-HALL-E', C_LS, 'middle'),
            (h['OFFICE'][0], (60, 80), 'OFFICE head', C_LS, 'middle'),
            (r['wb'], (60, 196), 'washer box\ncondensate port', '#1f6fd1', 'start'),
            (r['ag'], (196, 72), 'air-gap box\nin P-HB-E\n(A-403), to the\nshower trap\nprimer', '#1f6fd1', 'end')):
        callout(v, p_, q, txt, col, anc)
    sh = new_sheet(doc, fields('M-102', sheet_of, 'MECHANICAL: MINI-SPLITS',
                               'Three systems: heads, line sets, outdoor units'), notes=[
        ('SYSTEMS', [
            'Three single-zone heat pumps, one outdoor unit (ODU) each: ODU-1 bedroom, '
            'ODU-2 living, ODU-3 office. Heads: living + bedroom back to back over the '
            'bedroom door D6 (P-LV-BR), office over D3 (P-OFF-N).',
            f'SIZES: 6k bedroom, 12k kitchen / living, 6k office, {1000 * sum(d.MINISPLIT["size"].values()):,} BTU/h in all, '
            'inverter. Manual J by zone (loads: below) and Manual S confirm them BEFORE ORDERING.',
            f'ENERGY CODE (G-003): each system at least {d.ENERGY["seer2"]:g} SEER2 and {d.ENERGY["hspf2"]:g} HSPF2, no '
            'electric heat strips. This earns the credits the roof route needs.',
            'Heads are over doors on purpose: a clear floor for filter cleaning and service.',
            f'ODUs on the E wall going NW from W2-BR: ODU-1 {fin(ODU_FROM_WINDOW)} from '
            f'the W2-BR NW jamb, {fin(ODU_GAP)} between units; ODU-3 under W2-LV '
            f'(fixed). Each on a pad, {d.MINISPLIT["pad"]:g}" high, 6" off the EIFS, 24" clear in front. Tops {ODU_TOP:.0f}" '
            'above grade at most: under the casement sashes and the W2-LV sill.']),
        ('LINE SETS', [
            'Line-hide behind the units ~12" above grade to the riser just N of the '
            f'P-LV-BR junction; sleeve through E at {fmt_fi(LS_SLEEVE_Z)} AFF, up in the '
            'corner into cove C3 along P-LV-BR (A-105). LS-1 '
            'passes through P-LV-BR at the back-to-back heads; LS-2 drops to the '
            'living head. LS-3 continues W in cove C2 on P-KIT-S to '
            'P-HALL-E, along it high in its 2x6 stud bays (A-403) '
            'and through P-OFF-N over the door header to the office head. Nothing '
            'crosses a ceiling. LS-3: check the maker\'s longest run (example: 65 ft).']),
        ('CONDENSATE (indirect)', [
            'Office head: in P-OFF-N to the washer box condensate port (air gap).',
            'Living + bedroom heads: in P-LV-BR to its W end, down P-HB-E to an air-'
            'gap fitting in an access box low in its half bath face, S end (A-403), '
            'then 1/2" in a sleeve under the slab (P-104) to the shower P-trap\'s primer '
            'tap (A-501): it keeps that trap primed. 1/8"/ft fall; insulate in walls.']),
        ('ELECTRICAL', ['Three 240 V circuits (E-101); a disconnect within sight of each '
                        'ODU (NEC 440.14); one GFCI service receptacle within 25 ft '
                        '(210.63); GFCI breakers (210.8(F)) of a kind the unit maker accepts.']),
        ('OUTSIDE WALLS', [*HOLE_RULES, 'Line-hide and brackets: ' + TO_BLOCK])])
    dr, band = sh['draw'], 150 * U     # bottom band: notes that do not fit the strip
    place_plan(sh, v, extra_bottom=band)
    assert sh['plan_rect'].y0 >= dr.y0, ('M-102 plan above the drawing area', sh['plan_rect'])
    for y_, (h_, ls_) in ((0.01, ('EXAMPLE UNITS', [
            f'{d.MINISPLIT["name"]}: 6k {" + ".join(d.MINISPLIT["models"][6])}; 12k {" + ".join(d.MINISPLIT["models"][12])}; or equal (G-001). Drawn at their size: heads '
            f'{fin(d.MINISPLIT["head"][0])} x {fin(d.MINISPLIT["head"][1])} x {fin(d.MINISPLIT["head"][2])} high, outdoor units {fin(d.MINISPLIT["odu"][0])} x '
            f'{fin(d.MINISPLIT["odu"][1])} x {fin(d.MINISPLIT["odu"][2])} high. Larger ones may not fit. Give the moisture (latent) capacity of each.'])),
                          (0.45, ('CONTROLLERS T1, T2, T3', [
            f'A programmable controller for each heat pump, wireless, on a wall bracket {fmt_fi(TSTAT_Z)} AFF: T1 living, T2 bedroom, T3 office. '
            'Out of the sun and of the head\'s air (G-003).'])),
                          (0.60, ('LOADS FOR MANUAL J', [
            'Two people sleep here; up to 6 often share a late afternoon meal, sometimes more. '
            f'24" ice maker, {d.ICE["heat"]:,} BTU/h into the kitchen (example). Induction range, hood 400 cfm at most, vented dryer, washer, '
            'refrigerator. ERV 40 cfm, 100 on boost. Ceilings follow the roof.']))):
        corner_note(sh, h_, ls_, y=dr.y0 + dr.height * y_, w=165)
    overflow_box(sh['pen'], sh, fitz.Rect(dr.x0 + 300 * U, dr.y1 - 184 * U,
                                          dr.x1 - 8 * U, dr.y1 - 8 * U))
    return sh


# ==========================================================================
# E-101 power (E-103 alarms + data)
# ==========================================================================
def _mb_leg2_s(t):
    """s along P-MB-N's polyline for t along its bath / bedroom leg."""
    return d.MB_Y - d.NT_IN + d.MB_CORNER[0] - d.MB_X + t


# panel circuits: (ckt, load, V, breaker, protection)
CIRCUITS = [
    ('1-3', 'Range (hardwired)', '240 V', '50 A 2P', 'GFCI'),
    ('5-7', 'Water heater (hardwired)', '240 V', '30 A 2P', 'disc., WH room'),
    ('9-11', 'Dryer', '240 V', '30 A 2P', 'GFCI'),
    ('13-15', 'ODU-1 (bedroom, 6k)', '240 V', 'per maker', 'GFCI, disc.'),
    ('17-19', 'ODU-2 (living, 12k)', '240 V', 'per maker', 'GFCI, disc.'),
    ('21-23', 'ODU-3 (office, 6k)', '240 V', 'per maker', 'GFCI, disc.'),
    ('2', 'Kitchen counter K-A', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('4', 'Kitchen counter K-B', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('6', 'Kitchen counter K-C', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('8', 'Refrigerator', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('10', 'Ice maker, under counter', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('12', 'Washer', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('14', 'Bathrooms (both)', '120 V', '20 A', 'GFCI'),
    ('16', 'Living, kitchen general', '120 V', '20 A', 'AFCI'),
    ('18, 27', 'Bedroom (A, B); 27 + niche', '120 V', '20 A each', 'AFCI'),
    ('28, 30', 'Office (A, B)', '120 V', '20 A each', 'AFCI'),
    ('20', 'Lighting + smoke alarms', '120 V', '15 A', 'AFCI'),
    ('22', 'Strip outlets, sink light', '120 V', '15 A', 'DF GFCI/AFCI'),
    ('24', 'ERV', '120 V', '15 A', 'AFCI'),
    ('25', 'Range hood', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('26', 'Outdoor + ODU service rec.', '120 V', '20 A', 'GFCI'),
    ('29-31', 'Surge protector (225.42)', '240 V', 'per maker', '-'),
    ('32', 'Hot water pump, WH room', '120 V', '20 A', 'DF GFCI/AFCI'),
    ('34', 'Later bath fan: cable only', '120 V', 'later', 'GFCI, later'),
]
# the 18" poured pier between W1 and D1 (x 128 to 146) takes K-A and the entry switches side
# by side, in boxes 2-1/2" deep at most: the pier's two bars (S-301) pass behind them
PIER_RECEPT_X, PIER_SWITCH_X = 131.5, 140.0
# high windows, CMU2-10: hand cranks now; for later motors, a box over the entry switches, a box under
# each sill and 18/4 cable in surface raceway just under the sills, on W into the kitchen W cove
HW_LV_Z = 109.5           # raceway centre AFF, under the 9'-4" sills

# kitchen: W counter, dishwasher, range (wall W s; surface boxes, SURFACE_RECEPT below)
REC_DW_S, REC_RANGE_S = 216.0, 300.0
# flush boxes fed from the coves (CMU2-25, owner): conduit up the box's own cell to a hole behind the cove
# (gen_struct.cove_drops).  The grouted sill courses run 16" past the windows, so K-A sits over W3-K's and
# 16 over W2-LV's.  26, outside: over ODU-2, clear of its disconnect and of the line sets' riser and sleeve
KIT_KA_S, REC_LV_S, REC_SVC_S = 204.0, 108.0, 125.0
REC_KA_Z, REC_KB_Z, REC_LV_Z, REC_SVC_Z, REC_MB_Z = 52.0, 44.0, 28.0, 36.0, 44.0
# range hood: its outlet hides in the hood's duct cover, S of the 6" duct (RANGE-VENT, s 282.56)
REC_HOOD_S, REC_HOOD_Z = 277.6, 84.0
REC_PUMP_S = 26.0         # hot water pump: WR, 10" N of the heater's disconnect
# outdoor emergency disconnect (NEC 225.41): on E, between its N corner and W2-LV; the feeder runs from it
# underground, past the outdoor units' pads, to its entry under the slab (elec_service)
EMERG_S, EMERG_W, EMERG_D, EMERG_OFF = 12.0, 12.0, 6.0, 23.0
REC_REF_S = 14.0          # refrigerator: P-KIT-S s, kitchen face, in the gap beside its case
# 6 counter-level GFCI receptacles on 3 circuits, neighbours on different
# circuits: (where, circuit)
KITCHEN_COUNTER = [
    (('run', 'W', KIT_KA_S), '2'),                      # W counter, S of the sink (over DW)
    (('run', 'W', d.KIT_SST_S), '4'),             # over the SS work table
    (('run', 'N', 56 - d.N_X0), '6'),                   # W1 counter, W end
    (('run', 'N', PIER_RECEPT_X - d.N_X0), '2'),        # W1 counter, E end (18" poured pier)
    (('part', 'P-KIT-S', 100, 'L'), '4'),     # behind the shelving, laundry wall
    (('part', 'P-KIT-S', 140, 'L'), '6'),
]
# office: two circuits, each on the laundry wall (P-OFF-N) and on the S wall
# 30 on the laundry wall: the same offset W of the office E wall finish as
# 30 on the S wall (S s 30 from the office SE block corner), Dec 20 (11)
OFF_REC30_S = d.OE_X - 30 - d.W_IN
# 28 on P-OFF-N sits as far off the W wall as 28 on the S wall (S s 106: 22"
# off the W block face), Dec 20 (33); J3 (s 12-1/4") is W of it
OFF_REC28_S = 22.0
OFFICE_RECEPT = [(('part', 'P-OFF-N', OFF_REC28_S, 'R'), '28'),
                 (('part', 'P-OFF-N', OFF_REC30_S, 'R'), '30'),
                 (('run', 'S', 30), '30'), (('run', 'S', 106), '28')]
# bedroom: two circuits, each on the living wall (P-LV-BR) and on one of the
# other two frame walls: 18 on the closet front (E corner), 27 on the bedroom
# face of the half bath wall P-HB-E (Dec 20 (8) owner: off the bath wall)
HB_REC_W, HB_REC_D = 4.0, 3.5   # 27 is a 2-gang (two duplexes), Dec 20 (30)
HB_REC_S = 1.5 + HB_REC_W / 2   # P-HB-E s: box on the N side of the S end stud (Dec 20 (15))
BEDROOM_RECEPT = [(('part', 'P-LV-BR', 47, 'R'), '18'), (('part', 'P-LV-BR', 134, 'R'), '27'),
                  (('part', 'P-CLO', 5, 'R'), '18'),
                  (('part', 'P-HB-E', HB_REC_S, 'R'), '27')]
# split receptacles, one half on a wall switch (E-102): (wall, s) -> switch.
# The office has no light fixture: $f / $n switch receptacles 30 / 28 (NEC
# 210.70(A)(1) Ex. 1); the bedroom's $p / $q switch 18 (closet) / 27 (living)
SWITCHED_RECEPT = {('P-OFF-N', OFF_REC30_S): 'f', ('S', 106): 'n',
                   ('P-CLO', 5): 'p', ('P-LV-BR', 134): 'q'}
# 2-gang receptacles (two duplexes): bedroom 27 and every office receptacle
# (Dec 20 (30); asked as "4-gang" in (16) / (17), meaning two duplexes); on a
# split one, the top half of each duplex is switched
RECEPT_KIND = {('P-HB-E', HB_REC_S): '2g', **{(w[1], w[2]): '2g' for w, _c in OFFICE_RECEPT}}
# surface boxes on the block (CMU2-9, owner): nothing is set in the wall for them.  (wall, s) ->
# (centre AFF, box, where its raceway comes from).  The other boxes in block are flush, since CMU2-25
# also K-A, K-B and the living room's 16.
# 10 stays behind the dishwasher, in the 4" under the 28" deep counter: its raceway drops in the
# 1" gap between counter and sink and enters the box from the N side, never from the top.
# 1-3 is just N of the range, under the work table's top and over its shelf: reached by moving the
# table; its conduit drops in the 1-1/2" gap between range and table.
# CMU2-11 (owner): Legrand Wiremold 700 steel raceway, white, and its boxes.  Not 1-3: the 700 takes
# #10 wire at most and a 50 A circuit needs #8 or #6, so it keeps a steel box and 3/4" EMT, painted.
SM_BOX = {                # box -> width, height, depth (Legrand ED532R18)
    '5748WH': (2.875, 4.625, 1.75),        # 1-gang
    '5748-2WH': (4.75, 4.75, 1.75),        # 2-gang
    'steel': (4.6875, 4.6875, 2.125),      # 4-11/16" square
    'cast': (2.75, 4.5, 2.0),              # 1-gang cast box, threaded for EMT (type FS)
}
SM_RACEWAY = (0.75, 21 / 32)               # 700: width, depth
SM_FILL_12 = 7                             # 700: #12 THHN, at most (40% fill)
HW_LV_OD = 0.17                            # window cable 18/4: four rise together from box HW
SURFACE_RECEPT = {
    ('W', REC_DW_S): (18.0, '5748WH', 'N side'),
    ('W', REC_RANGE_S): (20.0, 'steel', 'S side'),
    ('W', REC_HOOD_S): (REC_HOOD_Z, '5748WH', 'cove'),
    ('S', 106): (18.0, '5748-2WH', 'laundry'),
    ('S', 30): (18.0, '5748-2WH', 'box 28'),
    ('WR', REC_PUMP_S): (48.0, '5748WH', 'over P-WH'),
    ('BD', d.MB_REC_S): (REC_MB_Z, 'cast', 'ceiling'),         # in EMT, bd_drops (CMU2-29)
}
# receptacles not at the standard height: (wall, s) -> centre AFF (E-101 tag "+54\"")
# the living cove (design.COVE): in the hidden space a 2-gang 27 (two duplexes, owner) on the
# door-side lining and J5, single-gang, across from it; under them an ordinary 27 on the door-side stud
COVE_BOX, COVE_REC_W = (2.25, 3.75), 4.0
COVE_LOW_S, COVE_LOW_Z = d.COVE['bay'][0] + COVE_BOX[0] / 2, 16.0
COVE_REC_S, COVE_DEV_Z = d.COVE['bay'][0] + d.COVE['lining'] + COVE_REC_W / 2, 35.0
COVE_WIRE_Z = 24.0      # 27's cable through the corner-side stud
ERV_REC = ('S2', 68)    # 24, in a cell, on the wall under the hung ERV, in reach of its cord (M-101)
RECEPT_Z = {('P-KIT-S', COVE_LOW_S): COVE_LOW_Z, ('P-KIT-S', COVE_REC_S): COVE_DEV_Z, ERV_REC: 68.0,
            ('W', KIT_KA_S): REC_KA_Z, ('W', d.KIT_SST_S): REC_KB_Z, ('E', REC_LV_S): REC_LV_Z}
# dryer receptacle on the laundry face of P-OFF-N, beside the dryer's S side,
# in the W stud bay (J3 on the office face is 4-1/4" E of it)
# lights beside the outside doors (run, s, tag), 6'-0" AFF: Xd in the poured pier, in its middle, between its bars; Xg on D2-OE's
# latch side, in the first open cell past the jamb's bar (sheet review D11, 2026-12-28)
DOOR_LIGHTS, DOOR_LIGHT_Z = (('N', 80.0, 'Xd'), ('OE', 60.0, 'Xg')), 72.0
DRYER_REC_S = 8.0    # beside J5 (Dec 20 (31))
# P-HALL-E stud bays (review group 5): the 4'-2 3/8" laundry / half bath wall,
# 2x6, non-bearing, s from its S end (the notch N wall) and z AFF; drawn on
# M-102.  Studs frame a 14-1/2" plumbing bay around the washer box / HB lav
# (both centred s 32) and two backers take the P-OFF-N junction.
PHE_L = d.KIT_Y - d.T6 / 2 - d.NT_IN
PHE_OFF0 = 106.75 - d.T6 / 2 - d.NT_IN           # P-OFF-N faces on P-HALL-E's W face
PHE_OFF1 = 106.75 + d.T6 / 2 - d.NT_IN
PHE_STUDS = [(0.0, 1.5), (PHE_OFF0, PHE_OFF0 + 1.5), (PHE_OFF1 - 1.5, PHE_OFF1),
             (24.25, 25.75), (40.25, 41.75), (PHE_L - 1.5, PHE_L)]
PHE_STUD_D = 5.5
PHE_BORE_MAX = 0.6 * PHE_STUD_D                   # FBC-R R602.6(2), non-bearing
PHE_BOX = (27.0, 37.0, 43.5, 52.5, 3.625)          # washer box s0, s1, z0, z1, depth (6" up for the pedestal)
PHE_TRAP_Z = 12.0                                  # washer trap 6"-18" AFF (FBC-P 802.4.3)
PHE_LAV_ARM_Z, PHE_LAV_STOP_Z = 18.0, 21.0
PHE_V3_S, PHE_V3_OD = 38.5, 2.375                  # 2" PVC drain, beside the box; its vent: 1-1/2"
PHE_V3_Z, PHE_V3_TURN_S = 108.0, 45.0              # the vent turns N, then up into V1
PHE_H_Z, PHE_C_Z = 106.0, 104.0                    # from the kitchen cove, high
PHE_J23_Z, PHE_LS_Z = 102.0, 99.0
PHE_COND_Z = 92.0                                  # office condensate enters at P-OFF-N
PHE_COND_S = 27.75                                 # its drop into the box (S of H / C)
PHE_SA_Z = 104.0                                   # 4" SA to SR-1, centre (M-101)
PHE_REC12_S, PHE_REC12_Z = 17.5, 42.0              # washer receptacle, laundry face
PHE_REC14_S, PHE_REC14_Z = 20.0, 40.0              # HB lav GFCI, half bath face
PHE_VI_Z = 80.0
# half bath sink (wall hung, 44 lb): s of its left end; 2x8 blocking flat on the
# half bath face behind its two bolts, in the bays beside the plumbing bay
PHE_SINK_S = d.HB_DRAIN_S - d.HB_SINK['drain'][0]
PHE_SINK_BLK = ((PHE_STUDS[2][1], PHE_STUDS[3][0]), (PHE_STUDS[4][1], PHE_STUDS[5][0]))
PHE_SINK_BLK_Z = (28.0, 35.25)
MEP_RECEPT = [   # (where, circuit tag, kind): first-pass receptacle layout
    *[(w, c, RECEPT_KIND.get((w[1], w[2]), '')) for w, c in OFFICE_RECEPT],
    (('part', 'P-OFF-N', DRYER_REC_S, 'L'), '9-11', '240'),   # laundry face, Dec 20 (33)
    (('part', 'P-HALL-E', PHE_REC12_S, 'L'), '12', ''),   # off the P-OFF-N junction
    (('part', 'P-HALL-E', PHE_REC14_S, 'R'), '14', ''),
    (('part', 'P-KIT-S', REC_REF_S, 'L'), '8', ''), (('run', 'W', REC_DW_S), '10', ''),
    (('run', 'W', REC_RANGE_S), '1-3', '240'), (('run', 'W', REC_HOOD_S), '25', ''),
    *[(w, 'K-' + 'ABC'[('2', '4', '6').index(c)], '') for w, c in KITCHEN_COUNTER],
    (('part', 'P-KIT-S', COVE_LOW_S, 'L'), '27', ''),   # living face, under the cove (Dec 25)
    (('part', 'P-KIT-S', COVE_REC_S, 'L'), '27', '2g'),   # in the cove's hidden space
    # living, E of D1 (210.52(A)): 3'-1" from the door, then 6'-8", then 10'-11" to E; all
    # on a cell centre, clear of the bars at the corners and beside RW1 (S-301)
    (('run', 'NB', 12), '16', ''), (('run', 'B', 268 - d.B_X0), '16', ''),
    (('run', 'E', REC_LV_S), '16', ''), (('part', 'P-LV-BR', 120, 'L'), '16', ''),
    *[(w, c, RECEPT_KIND.get((w[1], w[2]), '')) for w, c in BEDROOM_RECEPT],
    (('run', *ERV_REC), '24', ''),
    (('run', 'BD', d.MB_REC_S), '14', ''),
    (('ext', 'NB', 20, 3), '26', ''),            # round the corner from D1's hinges, in an open cell (sheet review D11)
    (('ext', 'OE', DOOR_LIGHTS[1][1], 3), '26', ''),
    (('run', 'WR', d.WH_N - 332), '5-7', '240'),       # flush in the block: P-WH is the access panel
    (('run', 'WR', REC_PUMP_S), '32', ''),
]
# smoke / CO alarms (E-103), all wall-mounted high (top 4"-12" below the
# ceiling, within 36" of its high side): bedroom and office on their frame
# walls (P-LV-BR, P-OFF-N), living on the short NB block wall, near the high side (Dec 25:
# off N, where the water heater's intake duct covered it; the living room's frame walls are
# on the LOW side of the 2:12 ceiling).  NFPA 72
# 29.11.3.4(4): >= 36" from a supply outlet (heads, ERV supplies), edge to edge.
ALARM_HEAD_CLEAR = 36.0
ALARM_DIA = 5.5                     # typical hardwired alarm
# office (Dec 20 (10) owner): P-OFF-N office face, W end: the head centred
# over the door leaves 36" to the alarm's E edge
OFFICE_ALARM_S = (d.OFFICE_HEAD_S - d.OFFICE_HEAD_W / 2 - ALARM_HEAD_CLEAR - ALARM_DIA / 2)
LIVING_ALARM_S = 25.0              # 4-1/2" clear of the corner with B, as far from the intake as it goes
MEP_ALARMS = [(('part', 'P-LV-BR', 95, 'R'), 'S'),
              (('part', 'P-OFF-N', OFFICE_ALARM_S, 'R'), 'S'),   # office: frame wall, W end
              (('run', 'NB', LIVING_ALARM_S), 'S/CO')]
ALARM_DROP = 8.0                   # the living one's middle, below the ceiling
PANEL_S = 153.3 - d.DAYBED_W - 15          # P-LV-BR, living face


def alarm_drop(m: Model):
    """The living alarm's wire (CMU2-32): a cable from the bedroom's alarm through C3 and C2, up inside P-KIT-S, N along one
    rafter bay, then raceway on the face of NB to a round surface box behind the alarm.  dict(s, z, top: ceiling, at: the raceway's
    middle, bay: its rafters' numbers, clear: raceway to the nearer rafter, show: raceway in view over the alarm, riser_s:
    along P-KIT-S, cable: plan points, ft: cable length)."""
    import gen_struct as st
    s = LIVING_ALARM_S
    p = m.pt('NB', s, m.t + SM_RACEWAY[1] / 2)
    xs = sorted((r['x'], r['no']) for r in st.rafters(m) if r['n'])
    lo, hi = max(r for r in xs if r[0] < p[0]), min(r for r in xs if r[0] > p[0])
    top, z = m.tie_top(p), m.tie_top(p) - ALARM_DROP
    kit = gf.part_by_id('P-KIT-S')
    riser_s = p[0] - kit.pts[0][0]
    riser = gf.part_at(kit, riser_s)[0]
    bed = next(sp for sp, _t in MEP_ALARMS if sp[1] == 'P-LV-BR')[2]
    cable = [at_part('P-LV-BR', bed, 'R')[0], at_part('P-LV-BR', bed, 'L', 4.0)[0], at_part('P-LV-BR', 3.0, 'L', 4.0)[0],
             at_part('P-KIT-S', riser_s, 'L', 4.0)[0], riser, p]
    run = sum(math.dist(a, b) for a, b in zip(cable, cable[1:-1])) + math.dist(riser, p) * math.hypot(1, d.ROOF_SLOPE)
    return dict(s=s, z=z, top=top, at=p, bay=(lo[1], hi[1]), clear=min(p[0] - lo[0], hi[0] - p[0]) - (d.RAFTER_W + SM_RACEWAY[0]) / 2,
                show=ALARM_DROP - ALARM_DIA / 2, riser_s=riser_s, cable=cable, ft=math.ceil((run + 60.0) / 12))


def living_alarm_to_intake(m: Model):
    """Inches, edge to edge: the living alarm on NB to the open end of the water
    heater's later intake duct (X-6), whose grille stops at the N wall's face."""
    from gen_hpwh import routes
    (x, y), _n = where(m, next(sp for sp, _t in MEP_ALARMS if sp[1] == 'NB'))
    return math.dist((x, y - ALARM_DIA / 2),
                     (d.WH_DUCT['intake_x'] + 1.5, routes(m)['n_face'] - 0.25))


SVC_OFF = 24.0                             # under-slab conduit: off the P-LV-BR centreline, 16"
                                           # off its footing, so the deeper trench (25") stays
                                           # outside a 45 deg line down from the footing's edge


def elec_service(m: Model):
    """Underground electric service / feeder (Dec 19 owner): trench to the
    P-LV-BR / E junction, square under the slab edge SVC_OFF N of it, under the
    slab beside P-LV-BR, then square under its footing, up into the panel's stud bay."""
    lv = gf.part_by_id('P-LV-BR')
    A, B = lv.pts
    L = math.dist(A, B)
    u = ((B[0] - A[0]) / L, (B[1] - A[1]) / L)
    nl = gf.side_normal(u, 'L')                         # living side (panel face)
    g = m.geo['E']
    s_j = (B[0] - g['p0'][0]) * g['u'][0] + (B[1] - g['p0'][1]) * g['u'][1]
    env = d.INSUL_T + d.EIFS_T
    out = add(m.pt('E', s_j, -env - 8), nl, SVC_OFF)       # from the trench, behind ODU-2
    c, _u = gf.part_at(lv, PANEL_S)
    pts = [out, add(m.pt('E', s_j, 0.0), nl, SVC_OFF),
           add(c, nl, SVC_OFF), c]
    nrm, p0 = tuple(-c for c in g['n']), g['p0']
    s_in = (out[0] - p0[0]) * g['u'][0] + (out[1] - p0[1]) * g['u'][1]
    disc = m.pt('E', EMERG_S, -env)                        # emergency disconnect, on the EIFS face
    feed = [add(disc, nrm, EMERG_D / 2), m.pt('E', EMERG_S, -env - EMERG_OFF), m.pt('E', s_in, -env - EMERG_OFF), out]
    return dict(pts=pts, s_j=s_j, run_ft=pline_len(pts) / 12, feed=feed, disc=disc, s_in=s_in)


# Data (Dec 20 (3) owner): a hardwired link to the primary residence.
DATA_EAST = 12.0        # conduit enters 12" E of the water riser (closet side of S2)
DATA_ENC_S = 25.5       # P-HB-E s of the pull box PB centre (N stud bay, Dec 20 (15))
DATA_PB_W, DATA_PB_D = 12.0, 4.0    # PB 12" x 12" x 4" screw cover (8 x 1-1/2" trade size)
DATA_STUB_S = 30.0      # P-HB-E s where the conduit rises into the PB bottom
# P-HB-E s of the plate by the router shelf, box on the S side of the middle stud (Dec 20 (15)): J1 (residence), J2
# (office), J4 + J6 (niche), J8, J10, J12, J14 (eaves, gen_data).  2-gang since CMU2-31: a 1-gang plate holds six
DATA_PLATE = ('J1', 'J2', 'J4', 'J6', 'J8', 'J10', 'J12', 'J14')
DATA_JACK_W = 4.0
DATA_JACK_S = 16.0 - DATA_JACK_W / 2
DATA_J5_S = d.COVE['bay'][1] - d.COVE['lining'] - COVE_BOX[0] / 2   # J5 J7, 2-port: the cove's hidden space, corner side
DATA_J5_Z = COVE_DEV_Z
DATA_J4_Z = 60.5        # J4-J5, J6-J7 cables: N out of the J box through P-HB-E's studs
# J3 (Dec 20 (32) owner): office face of the office / laundry wall P-OFF-N,
# 1'-0" from the W wall finish, 16" AFF (P-OFF-N s from the W block face)
DATA_J3_S = d.INT_SKIM + 12.0
DATA_J3_Z = 16.0
DATA_CONDUIT = '1-1/2"'
HB_COVE_OFF = 3.0       # J2-J3 cable: in the half bath cove, off the P-KIT-S face


def data_service(m: Model):
    """Underground data conduit (Dec 20 (3) owner): from the primary
    residence, into the slab 12" E of the water riser (the closet end of the
    bath / bedroom leg of P-MB-N, which is square to S2), straight under the
    slab beside that leg to the bedroom notch, up into the pull box PB
    in P-HB-E's bedroom face.  J3 (office) is fed from J2 up P-HB-E into the
    half bath LED cove (strip m, on P-KIT-S), W along it, down P-HALL-E to
    the office / laundry wall, W inside it over the office door header and
    down to J3 (Dec 20 (8), (32) owner)."""
    env = d.INSUL_T + d.EIFS_T
    g2 = m.geo['S2']
    s_w = ((d._L2B[0] - g2['p0'][0]) * g2['u'][0] + (d._L2B[1] - g2['p0'][1]) * g2['u'][1])
    s_d = s_w - DATA_EAST                             # S2 runs E -> W: east is -s
    east = tuple(-c for c in g2['u'])
    up = tuple(-c for c in d._L2U)                    # along the leg, S2 -> MB_CORNER
    top = add(add(d._L2B, east, DATA_EAST), up, math.dist(d._L2B, d.MB_CORNER))
    hbe = gf.part_by_id('P-HB-E')
    stub, u = gf.part_at(hbe, DATA_STUB_S)
    enc = gf.part_at(hbe, DATA_ENC_S)[0]
    nb = gf.side_normal(u, 'R')                        # bedroom (notch) face
    pts = [m.pt('S2', s_d, -env - 30), m.pt('S2', s_d, 0.0), top, stub]
    j12 = at_part('P-HB-E', DATA_JACK_S, 'R')
    j3 = at_part('P-OFF-N', DATA_J3_S, 'R')
    hall = gf.part_by_id('P-HALL-E')
    hx = hall.pts[0][0]
    yc = d.KIT_Y - d.T6 / 2 - HB_COVE_OFF                 # in the half bath cove
    yo = gf.part_by_id('P-OFF-N').pts[0][1]               # in the office / laundry wall
    office = [j12[0], (j12[0][0], yc), (hx, yc), (hx, yo), (j3[0][0], yo), j3[0]]
    # J4 -> J5: N through P-HB-E's studs, into P-KIT-S, W and down to J5 (cove, A-403)
    j5 = at_part('P-KIT-S', DATA_J5_S, 'L')
    hb_x, ky = hbe.pts[0][0], gf.part_by_id('P-KIT-S').pts[0][1]
    tv = [j12[0], (hb_x, j12[0][1]), (hb_x, ky), (j5[0][0], ky), j5[0]]
    return dict(pts=pts, s_d=s_d, s_w=s_w, stub=stub, enc=enc, u=u, nb=nb, t=hbe.t,
                j12=j12, j3=j3, j5=j5, office=office, tv=tv,
                run_ft=pline_len(pts[1:]) / 12)


def _x_lines(p, u, q, w):
    """Intersection of the lines p + t u and q + r w."""
    det = u[0] * -w[1] - u[1] * -w[0]
    t = ((q[0] - p[0]) * -w[1] - (q[1] - p[1]) * -w[0]) / det
    return (p[0] + u[0] * t, p[1] + u[1] * t)


def router_shelf(m: Model):
    """Router / switch shelf (Dec 20 (31) owner): triangular, filling the
    bedroom notch between P-HB-E and P-MB-N leg 1, its front edge flush with
    the bedroom face of the bath / bedroom leg (leg 2, parallel to the E wall)
    carried on NW; the tip stops square on P-LV-BR's bedroom face.  Returns
    the plan polygon (corner, along leg 1, front edge at P-LV-BR, along
    P-HB-E) and its s span on P-HB-E from the S end."""
    def face(pid, i, side):
        p = gf.part_by_id(pid)
        a, b = p.pts[i], p.pts[i + 1]
        L = math.dist(a, b)
        u = ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
        return add(a, gf.side_normal(u, side), p.t / 2), u
    hb, l1, l2, lv = (face('P-HB-E', 0, 'R'), face('P-MB-N', 1, 'L'),
                      face('P-MB-N', 2, 'L'), face('P-LV-BR', 0, 'R'))
    pts = [_x_lines(*hb, *l1), _x_lines(*l1, *l2), _x_lines(*l2, *lv), _x_lines(*lv, *hb)]
    y0 = gf.part_by_id('P-HB-E').pts[0][1]
    return dict(pts=pts, s=(pts[0][1] - y0, pts[3][1] - y0),
                legs=(math.dist(pts[0], pts[1]), math.dist(pts[0], pts[3])))


# hot water pump on demand (sheet review 2, D12): two push buttons and their low-voltage wires to the pump's
# control, E-103.  BT1 on the block S of W3-K, BT2 under the master bath's BOOST timer, beside the FAN box
BT1_S, BT1_Z, BT2_Z = 213.5, 52.0, 42.75
C_BTN = '#1b7a3d'


def pump_wires(m: Model):
    """{'pump': box 32's point, 'BT1': (point, normal, route), 'BT2': ...}: the wires follow the cold line."""
    pump, _n = where(m, ('run', 'WR', REC_PUMP_S))
    C = plumb_lines(m)['C']
    b1, n1 = where(m, ('run', 'W', BT1_S))
    b2, n2 = where(m, ('part', 'P-MB-N', _mb_leg2_s(BOOST_MB_T), 'R'))
    start = [pump, (C[2][0], pump[1]), C[2], C[3]]
    end = add(b2, n2, -d.T6 / 2)
    return {'pump': pump, 'BT1': (b1, n1, start + [(C[3][0], b1[1]), b1]), 'BT2': (b2, n2, start + C[4:-1] + [end, b2])}


def data_jack(v, p, n, tag, col=C_DATA, toff=10.0, tu=0.0):
    """Data outlet: a filled diamond on the wall face, tag along n (tu: slid along the wall)."""
    c = add(p, n, 3.2)
    u = (n[1], -n[0])
    v.poly([add(c, n, 2.6), add(c, u, 2.6), add(c, n, -2.6), add(c, u, -2.6)],
           fill=col, stroke='#000', sw=0.6)
    if tag:
        v.text(add(add(p, n, toff), u, tu), tag, size=PX8, fill=col, dy=4, halo=True)


def draw_data(v, m, labels=True):
    """The data conduit, pull box PB, jacks and router shelf on a plan."""
    ds = data_service(m)
    sp = router_shelf(m)['pts']                         # router shelf (dashed), under the rest
    v.poly(sp, fill='#f1e6d2', stroke=C_DATA, sw=0.8, extra='stroke-dasharray="3 2"')
    v.pline(ds['pts'], stroke=C_DATA, sw=1.6, extra='stroke-dasharray="7 2 1.5 2"')
    v.pline(ds['office'], stroke=C_DATA, sw=0.9, extra='stroke-dasharray="2 2"')
    v.pline(ds['tv'], stroke=C_DATA, sw=0.9, extra='stroke-dasharray="2 2"')
    c, u, nb, t = ds['stub'], ds['u'], ds['nb'], ds['t']
    f = add(ds['enc'], nb, t / 2)                      # bedroom face
    w2 = DATA_PB_W / 2
    q = [add(f, u, -w2), add(f, u, w2), add(add(f, u, w2), nb, -DATA_PB_D),
         add(add(f, u, -w2), nb, -DATA_PB_D)]
    v.poly(q, fill='#dfe3f6', stroke=C_DATA, sw=1.0)
    v.add(f'<circle cx="{v.X(c[0]):.2f}" cy="{v.Y(c[1]):.2f}" r="{1.6 * S:.2f}" '
          f'fill="{C_DATA}" stroke="#000" stroke-width="0.6"/>')
    data_jack(v, *ds['j12'], '')
    data_jack(v, *ds['j3'], 'J3' if labels else '', toff=6.0, tu=-8.0)   # E of the alarm
    data_jack(v, *ds['j5'], 'J5 J7' if labels else '', toff=12.0)
    return ds


def circuits():
    return CIRCUITS


def odu_disc(m: Model):
    """[(point, outward normal, circuit)] for the ODU disconnects on E."""
    env = d.INSUL_T + d.EIFS_T
    nrm = tuple(-c for c in m.geo['E']['n'])
    return [(m.pt('E', (s0 + s1) / 2, -env), nrm, c)
            for (oid, _r, s0, s1), c in zip(odus(m), ('13-15', '17-19', '21-23'))]


def write_electrical(m: Model, doc, sheet_of):
    # room names clear of the feeder callout (LIVING) and the BD receptacle 14
    v = plan_base(m, label_at={
        'LIVING': (255, 290), 'MASTER BATH': (268, 44), 'WH': (17, 328),
        'SHELVES': at_part('P-KIT-S', d.KIT_SHELF_S, 'L', 24)[0]})
    out_w = -(m.t_in + d.INSUL_T + d.EIFS_T + 9)     # W wall tags: outside the wall
    for spec, tag, kind in MEP_RECEPT:
        p, n = where(m, spec)
        z = RECEPT_Z.get((spec[1], spec[2]))
        if spec[1:3] == ('P-KIT-S', COVE_LOW_S):          # the cove's two: symbols stacked, one tag
            tag = ''
        elif spec[1:3] == ('P-KIT-S', COVE_REC_S):
            p, tag = add(p, n, 7.6), f'{tag} +{COVE_LOW_Z:g}", +{z:g}"'
        elif z:
            tag = f'{tag} +{z:g}"'
        sm = spec[1:3] in SURFACE_RECEPT
        receptacle(v, p, n, tag, kind=kind,
                   toff=out_w - (5 if sm else 9 if z else 0) if spec[:2] == ('run', 'W') else 19 if spec[1] == 'E' else 21 if spec[1] == 'P-HB-E' else 13.5,
                   half=SWITCHED_RECEPT.get((spec[1], spec[2]), ''), sm=sm)
    env = d.INSUL_T + d.EIFS_T
    es = elec_service(m)                               # under the tags
    v.pline(es['feed'], stroke=C_EL, sw=2.0, extra='stroke-dasharray="10 3 2 3"')
    v.poly(gen_cmu2.band(m, 'E', EMERG_S - EMERG_W / 2, EMERG_S + EMERG_W / 2, -env, -env - EMERG_D),
           fill='#333', stroke='#000', sw=1)
    v.poly(gen_cmu2.band(m, 'E', EMERG_S - 15, EMERG_S + 15, -env - EMERG_D, -env - EMERG_D - 36),
           fill='none', stroke=C_EL, sw=0.8, extra='stroke-dasharray="4 3"')
    callout(v, add(es['disc'], tuple(-c for c in m.geo['E']['n']), EMERG_D), (344, 384),
            'EMERGENCY DISCONNECT,\noutdoors, 30" x 36" clear', C_EL, 'start')
    for p, n, tag in odu_disc(m):
        receptacle(v, p, n, tag, kind='240', toff=ODU_STANDOFF + ODU_D + 12)
    svc = m.pt('E', REC_SVC_S, -env)                  # ODU service GFCI, over ODU-2
    receptacle(v, svc, tuple(-c for c in m.geo['E']['n']), '')
    for oid, _r, s0, s1 in odus(m):                    # the ODUs, faint
        v.poly(gen_cmu2.band(m, 'E', s0, s1, -env - ODU_STANDOFF, -env - ODU_STANDOFF - ODU_D),
               fill='none', stroke='#999', sw=0.8, extra='stroke-dasharray="4 3"')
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
    callout(v, add(f0, nl, 18), (262, 262), 'PANEL\n30" x 36" clear', C_EL, 'end')
    v.pline(es['pts'], stroke=C_EL, sw=2.0, extra='stroke-dasharray="10 3 2 3"')
    q0 = es['pts'][-1]
    v.add(f'<circle cx="{v.X(q0[0]):.2f}" cy="{v.Y(q0[1]):.2f}" r="{2.2 * S:.2f}" '
          f'fill="{C_EL}" stroke="#000" stroke-width="0.8"/>')
    callout(v, es['pts'][0], (424, 184), 'U/G ELECTRIC FEEDER:\nunder the edge and slab,\n'
            f'{fin(SVC_OFF - d.BEARING_FTG_W / 2)} off the P-LV-BR footing,\nsquare under it to the panel', C_EL, 'start')
    p3, n3, _t = odu_disc(m)[-1]                     # the N-most, clear of the feeder label
    callout(v, add(p3, n3, 7.5), (400, 340), 'ODU disconnects (240 V)',
            C_EL, 'start')
    callout(v, add(svc, tuple(-c for c in m.geo['E']['n']), 7.5), (417, 277), f'26 +{REC_SVC_Z:g}", outside,\nover ODU-2 (GFCI)', C_EL, 'start')
    rows = circuits()
    sh = new_sheet(doc, fields('E-101', sheet_of, 'ELECTRICAL: POWER',
                               'Panel, receptacles, GFCI / AFCI'), notes=[
        ('LEGEND', ['Circle with two bars: duplex receptacle, tagged with its panel '
                    'circuit (W-wall tags outside the wall). Half filled: split '
                    'receptacle, one half on a wall switch (30/f: circuit 30, switch $f, '
                    'E-102). 2G: 2-gang, two duplexes. SM: surface box (table). Triangle: 240 V outlet / '
                    'disconnect. K-A / K-B / K-C: '
                    'kitchen circuits 2 / 4 / 6. Black box: panel, dashed: 30" x 36" '
                    'working space (NEC 110.26). Alarms and data: E-103.']),
        ('KITCHEN COUNTERS', [
            'Six counter-level GFCI receptacles on three 20 A circuits (K-A 2, K-B 4, '
            'K-C 6; two each, neighbours on different circuits): W counter and corner table '
            '(flush, fed from the cove), both ends of the W1 counter (window between), two behind '
            'the shelving on the laundry wall. NEC 210.11(C)(1), 210.52(C).']),
        ('OFFICE + BEDROOM', [
            'Office: circuits 28 + 30, one of each on the laundry wall and on the S '
            'wall (surface mounted). No light fixture: $f switches half of 30 '
            '(N wall), $n half of 28 (S wall), NEC 210.70(A)(1) Ex. 1. All four are '
            '2-gang (on a split one the top half of each duplex is switched).',
            'Bedroom: circuits 18 + 27, one of each on the living wall; 18 on the '
            'closet front (E corner), 27 on the half bath wall (a 2-gang at its S end, '
            '5\'-0" AFF; it also powers the router on the shelf: E-103). $p switches half of '
            '18 (closet), $q half of 27 (living wall). None on CMU walls. 27 also '
            'feeds two on the living face of the half bath wall: 16" AFF, and 35" in the '
            'cove, behind its panel, beside J5 J7 (2-gang, A-403).']),
        ('PROTECTION (NEC 2023)', [
            'GFCI: baths, kitchen incl. 240 V, laundry, outdoors, circuit 10, outdoor HVAC '
            '(210.8). AFCI: 120 V 15 / 20 A outlets in habitable rooms, kitchen, '
            'laundry, closets (210.12); DF breakers where both. TR (406.12). Outside '
            '(26): weather-resistant, covers that close over a plug (406.9(B)).']),
        ('SERVICE', [
            'Feeder: breaker at the residence (220.82 load calc.), underground to the EMERGENCY DISCONNECT on E '
            f'(225.41): 125 A, raintight, {fmt_fi(EMERG_S)} from the N corner, handle 5\'-0" above grade, marked as '
            '225.41 asks. Then underground past the outdoor units\' pads, under the slab beside P-LV-BR, up into the panel bay.',
            'Panel in P-LV-BR: 125 A, 40 spaces, main breaker (225.31 / 225.32); neutral and ground separate. Type 2 '
            'surge protector on 29-31 (225.42).']),
        ('WALLS', [*HOLE_RULES, 'Disconnects, outside lights: ' + TO_BLOCK, PLYWOOD_LATER.format('boxes')])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    g = 8 * U
    cols = ('CKT', 'LOAD', 'BREAKER', 'PROTECTION')
    tables = [('PANEL SCHEDULE: 120 V', [r for r in rows if r[2] != '240 V']),
              ('PANEL: 240 V', [r for r in rows if r[2] == '240 V'])]
    # plan + schedules as one block, centred top to bottom in the drawing area
    src, ink, k = plan_ink(v)
    hp = ink.height * k
    ht = max(table_h(len(rr)) for _h, rr in tables)
    gap = 54 * U                                   # the plan's S corner; the surface box note beside it
    if hp + gap + ht > dr.height - 2 * g:          # tight: close the gap first
        gap = max(4 * U, dr.height - 2 * g - hp - ht)
    y0 = dr.y0 + (dr.height - (hp + gap + ht)) / 2
    sh['plan_rect'] = place_ink(page, src, ink, k,     # left: the notes stand E of it
                                fitz.Rect(dr.x0 + 6 * U, y0, dr.x1 - 6 * U, y0 + hp), halign='left')
    north_arrow(page, pen, dr, S * k)
    x = dr.x1 - g
    for head, rr in tables:
        rr = [(r[0], r[1], r[3], r[4]) for r in rr]
        tw = sum(max(pen.width(str(r[i]), 'tbb' if r is cols else 'tb', 8 * U)
                     for r in [cols] + rr) + 8 * U for i in range(len(cols)))
        x -= tw
        w, h = table_block(pen, x, y0 + hp + gap, head, cols, rr, size=8)
        tables_w = tw
        assert abs(h - table_h(len(rr))) < 0.01, (h, table_h(len(rr)))
        assert y0 + hp + gap + h <= dr.y1 - 6 * U, ('panel schedule runs off the sheet', dr, hp, h, ink)
        x -= 12 * U
    # surface boxes: their table W of the panel's two, the rules under the 240 V one
    x240, yt = x + 12 * U, y0 + hp + gap
    head, cols = 'SURFACE BOXES (SM)', ('CKT', 'AFF', 'BOX', 'FED FROM')
    ckt = {spec[1:3]: tag for spec, tag, _k in MEP_RECEPT}
    sm = [(ckt[q], f'{q[0]} {z:g}"', box, how) for q, (z, box, how) in SURFACE_RECEPT.items()]
    tw = sum(max(pen.width(str(r[i]), 'tbb' if r is cols else 'tb', 8 * U) for r in [cols] + sm) + 8 * U
             for i in range(len(cols)))
    assert dr.x0 + g + tw < x240 - 6 * U, ('surface box table over the panel schedule', tw, x240 - 6 * U - dr.x0 - g)
    table_block(pen, dr.x0 + g, yt, head, cols, sm, size=8)
    y1 = yt + table_h(len(tables[1][1])) + 6 * U
    rest = notes_block(pen, fitz.Rect(x240, y1, x240 + tables_w, dr.y1 - g), [('HOW THE SURFACE BOXES GO ON', [
        'Legrand Wiremold 700 steel raceway (700WH), its boxes and fittings, white. All on the face of the '
        'block, nothing in its cells or the slab. Other boxes on block walls are set in the wall, wired as S-301 and '
        'S-302 say.',
        'Exposed work only (NEC 386): change to cable at the cove or frame wall, in a box that can be '
        'reached. #12: 7 wires at most. Pull a ground wire.'])], cols=1)
    assert not rest, rest
    # the two hidden ones, under the office, over the tables
    rest = notes_block(pen, fitz.Rect(dr.x0 + g, yt - 80, x240 + 0.6 * tables_w, yt - 4 * U), [
        ('SURFACE BOXES 10, 1-3 AND 25', [
            '10: raceway into the SIDE of the box, not its top; box and plug 4" deep at most.',
            '1-3: NOT Wiremold (wire over #10): 4-11/16" steel box, 3/4" EMT, painted to match. Move the table to '
            'reach it. 25: in the hood\'s duct cover, S of the duct.'])], cols=1)
    assert not rest, rest
    b, e = bd_drops(m), d.MB_EMT
    rest = notes_block(pen, fitz.Rect(x240 + 1.05 * tables_w, yt - 128 * U, dr.x1 - g, yt - 4 * U), [
        ('MASTER BATH SINK WALL: 14 AND LIGHT Lj', [
            'Nothing in the slab or the block. Cables: inside the frame walls and up P-MB-N, then S over the ceiling, under the '
            f'foam: the light\'s between rafters {b["Lj"]["bay"][0]} and {b["Lj"]["bay"][1]}, the outlet\'s between {b["14"]["bay"][0]} and {b["14"]["bay"][1]} '
            '(S-201). Drill no rafter. In before the ceiling closes.',
            f'Then down the face of the block (A-401 detail 9) in {e["size"]} EMT, painted as the wall. NOT Wiremold: this bath is damp. '
            'Raintight fittings; screws 1-1/4" deep at most. No joint over the ceiling: each cable runs on to its box, bushing at the '
            'top. Seal the hole in the ceiling. Electrician to confirm the cable type.'])], cols=1)
    assert not rest, rest
    overflow_box(pen, sh, fitz.Rect(dr.x0 + dr.width * 0.775, dr.y0 + g, dr.x1 - g,
                                    dr.y0 + dr.height * 0.56))
    return sh


# P-HB-E stud-bay check (review item 11): everything in the 34" half bath /
# bedroom wall, as s along the wall from its S end (P-MB-N) and z AFF.
HBE_STUD_D = 5.5                 # 2x6
HBE_STUDS = [(0.0, 1.5), (16.0, 17.5), (32.5, 34.0)]
HBE_BORE_MAX = 0.6 * HBE_STUD_D  # FBC-R R602.6(2), non-bearing stud
HBE_SW_W = 7.5625                # 4-gang box, $e $p $q + $3b (Dec 25, owner)
HBE_SW_S = 23.125 + HBE_SW_W / 2         # its centre: the S end as the old 3-gang, $3b at the N end, by the door
HBE_PIPE_Z = (103.0, 98.75, 95.0)          # H, R, C bored through, high
HBE_DEV_Z = 60.0                 # J1 J2 plate + receptacle 27 centres (Dec 20 (14))
HBE_PB_Z = 16.0                  # pull box centre AFF (Dec 20 (15))
HBE_SW_Z = 48.0
# router shelf (Dec 20 (15)): top half way between the plate bottoms (4-1/2"
# plates on the 5'-0" boxes) and the 4-gang plate top
HBE_SHELF_Z = ((HBE_DEV_Z - 2.25) + (HBE_SW_Z + 2.25)) / 2
HBE_SHELF_T = 0.75               # shelf plan: router_shelf (triangular, Dec 20 (31))
HBE_COND_Z = 92.0                # condensate enters at the N end, falls 1/4"/ft


def hbe_items(m: Model):
    """Boxes [(name, face, s0, s1, z0, z1, depth)] (face 'B' bedroom, 'H' half
    bath, depth from that face) and runs [(name, kind, pts, od)] in P-HB-E."""
    hbe = gf.part_by_id('P-HB-E')
    y0 = hbe.pts[0][1]
    pts = plumb_points(m)[0]
    s_wc = pts['wc_hb'][1] - y0                        # half bath toilet stop
    ag = ls_routes(m)['ag']
    s_cd = ag[1] - y0                                  # condensate drop
    de0, de1 = DATA_ENC_S - DATA_PB_W / 2, DATA_ENC_S + DATA_PB_W / 2
    zd, zp = HBE_DEV_Z, HBE_PB_Z
    pb0, pb1 = zp - DATA_PB_W / 2, zp + DATA_PB_W / 2
    boxes = [('PB data pull box', 'B', de0, de1, pb0, pb1, DATA_PB_D),
             ('receptacle 27', 'B', HB_REC_S - HB_REC_W / 2, HB_REC_S + HB_REC_W / 2,
              zd - 1.875, zd + 1.875, HB_REC_D),
             ('J plate, 8 jacks', 'B', DATA_JACK_S - DATA_JACK_W / 2, DATA_JACK_S + DATA_JACK_W / 2, zd - 1.5, zd + 1.5,
              1.5),
             ('$e $p $q $3b 4-gang', 'B', HBE_SW_S - HBE_SW_W / 2, HBE_SW_S + HBE_SW_W / 2, HBE_SW_Z - 1.75,
              HBE_SW_Z + 1.75, 3.5),
             ('condensate air gap', 'H', s_cd - 1.25, s_cd + 2.75, 4.0, 10.0, 3.0)]
    zc = HBE_COND_Z - (34.0 - s_cd) / 48.0
    # H and R carry R-6 insulation (owner, 84; FBC-E R403.5.3 asks R-3): 1" wall
    runs = [('H', 'H', [(0.0, HBE_PIPE_Z[0]), (34.0, HBE_PIPE_Z[0])], d.WATER_OD['H']),
            ('R', 'R', [(0.0, HBE_PIPE_Z[1]), (34.0, HBE_PIPE_Z[1])], d.WATER_OD['R']),
            ('C', 'C', [(0.0, HBE_PIPE_Z[2]), (34.0, HBE_PIPE_Z[2])], 0.875),
            ('toilet cold', 'C', [(s_wc, HBE_PIPE_Z[2]), (s_wc, 8.0)], 0.625),
            ('condensate', 'K', [(34.0, HBE_COND_Z), (s_cd, zc), (s_cd, 10.0)], 1.05),
            ('data conduit', 'D', [(DATA_STUB_S, 0.0), (DATA_STUB_S, pb0)], 1.9),
            ('J1 cable', 'd', [(de0, pb1 - 2.0), (DATA_JACK_S, pb1 - 2.0),
                               (DATA_JACK_S, zd - 1.5)], 0.3),
            ('J2-J3 cable', 'd', [(DATA_JACK_S + 1.5, zd + 1.5), (DATA_JACK_S + 1.5, 106.0),
                                  (34.0, 106.0)], 0.3),                  # with the four to the eaves: a 1" bundle
            ('J4-J5 cable', 'd', [(DATA_JACK_S + DATA_JACK_W / 2, DATA_J4_Z), (34.0, DATA_J4_Z)], 0.3)]
    # M-101: the half bath exhaust and the office supply cross the wall over the H pipe
    dk = {q['id']: q for q in erv_ducts(m)}
    ducts = [(k, dk[k]['sys'], (dk[k]['pts'][i][1] - y0, dk[k]['pts'][i][2]), dk[k]['od'])
             for k, i in (('EG-1', 0), ('SA4', 7))]
    return dict(boxes=boxes, runs=runs, ducts=ducts, s_wc=s_wc, s_cd=s_cd)


def hbe_elev(m: Model):
    """Det: P-HB-E from the bedroom, studs, boxes and runs, numbered key."""
    it = hbe_items(m)
    hbe = gf.part_by_id('P-HB-E')
    ceil = lambda s: m.tie_top(gf.part_at(hbe, s)[0])
    det = Det(32, Q=10)
    det.rect(-6, -2, 40, 0, fill='#d9d9d9', stroke='#555', sw=0.6)         # slab
    sl = (ceil(34) - ceil(0)) / 34
    det.line([(-12, ceil(0) - 12 * sl), (35, ceil(0) + 35 * sl)],
             stroke='#555', sw=0.8)                                           # panel
    gap = d.HEAD_PLATE + d.WALL_GAP                                          # S-502 detail 7
    for z0, z1 in ((gap + 3, gap), (d.HEAD_PLATE, 0)):                       # top plates, head plate
        det.poly([(0, ceil(0) - z0), (34, ceil(34) - z0), (34, ceil(34) - z1), (0, ceil(0) - z1)],
                 fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    det.rect(0, 0, 34, 1.5, fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    for a, b in HBE_STUDS:
        det.poly([(a, 1.5), (b, 1.5), (b, ceil(b) - 3), (a, ceil(a) - 3)],
                 fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    col = {'H': C_HW, 'R': C_RC, 'C': C_CW, 'K': C_LS, 'D': C_DATA, 'd': C_DATA}
    for name, kind, pts, od in it['runs']:
        extra = 'stroke-dasharray="6 4"' if kind in 'Rde' else ''
        det.line(pts, stroke=col[kind], sw=2.4 if od > 1 else 1.4, extra=extra)
    for name, face, s0, s1, z0, z1, dep in it['boxes']:
        c = C_DATA if name[0] in 'PJ' else (C_LS if 'air' in name else C_EL)
        det.rect(s0, z0, s1, z1, fill='#fff' if face == 'B' else 'none', stroke=c,
                 sw=1.0, extra='' if face == 'B' else 'stroke-dasharray="3 2"')
    for _k, sys_, (s, z), od in it['ducts']:             # through the wall, end on
        det.out.append(f'<circle cx="{s * 10:.2f}" cy="{-z * 10:.2f}" r="{od / 2 * 10:.2f}" fill="#fff" '
                       f'stroke="{ERV_COL[sys_]}" stroke-width="1.6"/>')
    rs = router_shelf(m)
    det.rect(rs['s'][0], HBE_SHELF_Z - HBE_SHELF_T, rs['s'][1], HBE_SHELF_Z,
             fill='#c8a06a', stroke='#7a5a2b', sw=0.8)                  # router shelf
    zd, zp = HBE_DEV_Z, HBE_PB_Z
    key = [(it['ducts'][1][2], f'ERV ducts 4" (M-101), centres {fmt_fi(ERV_BATH_Z)} AFF, between the H pipe and the top '
            'plates: EG-1 half bath exhaust (S, red), the office supply (blue)'),
           ((DATA_JACK_S + 1.5, 85.0), 'Data (E-103): J2, J8, J10, J12, J14 cables up bay 1, N through one 1-1/8" hole a stud; J2-J3 '
            'to the half bath ledge, the four on to the top of C2'),
           ((10.0, HBE_PIPE_Z[1]), 'Water supply (PEX, P-101) bored high: H hot, R hot water recirc '
            'return, C cold. H, R: R-6 insulation, 3" and 2-3/4" holes; C 1"; '
            '< 60%, 1-1/4" from faces'),
           ((it['s_cd'], 75.0), 'Condensate 3/4" PVC (M-102) falls 1/4"/ft to the S end, '
            'drops in bay 1 behind receptacle 27 (3-1/2" + 1.05") to the air gap'),
           ((DATA_JACK_S, zd), 'Data plate, 2-gang, 8 jacks of 12, 5\'-0" AFF, on the S side of the middle '
            'stud; J4, J6 cables N through the studs at 5\'-0", into P-KIT-S, W and down to J5 J7'),
           ((HB_REC_S - 1.0, zd), 'Receptacle 27: 2-gang (two duplexes), 5\'-0" AFF, '
            'box on the N side of the S stud; powers the router and its gear'),
           ((9.0, HBE_SHELF_Z), f'Router / switch shelf, triangular, top {fmt_fi(HBE_SHELF_Z)} '
            f'AFF; front edge flush with the bed / bath wall\'s bedroom face; '
            f'{fin(rs["legs"][1])} x {fin(rs["legs"][0])}, cleats on both walls'),
           ((HBE_SW_S + HBE_SW_W / 2, HBE_SW_Z), '$e $p $q $3b 4-gang box, 48" AFF (E-102)'),
           ((it['s_wc'], 36.0), 'Half bath toilet cold drop behind the 4-gang and PB '
            '(4" + 5/8" of 5-1/2")'),
           ((DATA_ENC_S + 6.0, zp + 4.0), 'Pull box PB 12" x 12" x 4", screw cover, centred '
            '16" AFF (8 x the 1-1/2" conduit); J1 cable through the middle stud'),
           ((it['s_cd'] + 2.75, 7.0), 'Condensate air gap, half bath face, low (box 4" x 6" '
            'x 3"), to the shower trap primer under the slab')]
    import textwrap
    xb, zb = 44.0, 120.0
    for i, (p, txt) in enumerate(key):
        lines = textwrap.wrap(txt, 70)
        h = len(lines) * 5.8 + 3.0                                       # row pitch follows its line count
        zb -= h / 2
        det.line([p, (xb - 3.2, zb)], stroke='#333', sw=0.5)
        det.out.append(f'<circle cx="{xb * 10:.2f}" cy="{-zb * 10:.2f}" r="32" '
                       f'fill="#fff" stroke="#333" stroke-width="0.8"/>')
        det.text((xb, zb - 1.6), str(i + 1), 7.5, anchor='middle', weight='bold')
        for k, ln in enumerate(lines):
            det.text((xb + 6, zb - 1.6 + (len(lines) - 1) * 2.9 - k * 5.8), ln, 7.5)
        zb -= h / 2
    det.dim((0, 0), (34, 0), (0, -10.5), "2'-10\"", at='start')
    det.dim((1.5, 0), (16, 0), (0, -3.5), '14-1/2"', at='start')
    ang = math.degrees(math.atan2(ceil(34) - ceil(0), 34.0))
    det.text((2.0, ceil(2.0) + 1.5), 'Ceiling', 7.5, fill='#555', rot=ang)
    return det


def phe_items(m: Model):
    """Boxes [(name, face, s0, s1, z0, z1, depth)] (face 'H' half bath, 'L'
    laundry / office; depth from that face) and runs [(name, kind, pts, od)]
    in P-HALL-E, s from its S end, z AFF (review group 5)."""
    L, o0, o1 = PHE_L, PHE_OFF0, PHE_OFF1
    jo = (o0 + o1) / 2                                  # P-OFF-N centre on the W face
    b0, b1, bz0, bz1, bd = PHE_BOX
    sa = 99.75 - d.NT_IN                                # SA centre s (M-101)
    boxes = [('washer box', 'L', b0, b1, bz0, bz1, bd),
             ('receptacle 12', 'L', PHE_REC12_S - 1.0, PHE_REC12_S + 1.0,
              PHE_REC12_Z - 1.5, PHE_REC12_Z + 1.5, 3.0),
             ('receptacle 14', 'H', PHE_REC14_S - 1.0, PHE_REC14_S + 1.0,
              PHE_REC14_Z - 1.5, PHE_REC14_Z + 1.5, 3.0),
             ('Vi box', 'H', d.HB_DRAIN_S - 2.0, d.HB_DRAIN_S + 2.0, PHE_VI_Z - 2.0, PHE_VI_Z + 2.0, 1.5),
             ('SR-1 register', 'L', sa - 2.5, sa + 2.5, PHE_SA_Z - 2.5, PHE_SA_Z + 2.5, 0.0)]
    zc = PHE_COND_Z - (PHE_COND_S - o1) / 48.0          # 1/4"/ft toward the box
    zv = vent_routes(m)['V3'][-1][2]                    # V1 crosses the wall here (P-102)
    runs = [('SA 4"', 'S', [(sa, PHE_SA_Z)], 4.0),
            ('H', 'H', [(L, PHE_H_Z), (29.0, PHE_H_Z), (29.0, bz1)], 0.625),
            ('C', 'C', [(L, PHE_C_Z), (35.0, PHE_C_Z), (35.0, bz1)], 0.625),
            ('lav H', 'H', [(29.0, bz1 + 4.0), (28.0, bz1 + 2.0), (28.0, PHE_LAV_STOP_Z)], 0.5),
            ('lav C', 'C', [(35.0, bz1 + 4.0), (36.0, bz1 + 2.0), (36.0, PHE_LAV_STOP_Z)], 0.5),
            ('J2-J3 cable', 'd', [(L, PHE_J23_Z), (jo, PHE_J23_Z)], 0.3),
            ('LS-3', 'K', [(L, PHE_LS_Z), (jo, PHE_LS_Z)], 1.4),
            ('condensate', 'k', [(o1, PHE_COND_Z), (PHE_COND_S, zc), (PHE_COND_S, bz1)], 1.05),
            ('standpipe', 'W', [((b0 + b1) / 2, bz0), ((b0 + b1) / 2, PHE_TRAP_Z),
                                (PHE_V3_S, PHE_TRAP_Z - 1.0)], 2.375),
            ('lav arm', 'W', [(d.HB_DRAIN_S, PHE_LAV_ARM_Z), (PHE_V3_S, PHE_LAV_ARM_Z - 0.4)], 1.9),
            ('drain', 'W', [(PHE_V3_S, PHE_LAV_ARM_Z), (PHE_V3_S, 0.0)], 2.375),
            ('V3', 'V', [(PHE_V3_S, PHE_LAV_ARM_Z), (PHE_V3_S, PHE_V3_Z), (PHE_V3_TURN_S, PHE_V3_Z),
                         (PHE_V3_TURN_S, zv)], VENT_OD['V3']),
            ('V1', 'O', [(PHE_V3_TURN_S, zv)], VENT_OD['V1'])]
    return dict(boxes=boxes, runs=runs, sa=sa, jo=jo)


def phe_elev(m: Model):
    """Det: P-HALL-E from the half bath, studs, boxes and runs, numbered key."""
    it = phe_items(m)
    hall = gf.part_by_id('P-HALL-E')
    L = PHE_L
    ceil = lambda s: m.tie_top(gf.part_at(hall, min(max(s, 0.0), L))[0])
    det = Det(32, Q=10)
    det.rect(-6, -2, L + 6, 0, fill='#d9d9d9', stroke='#555', sw=0.6)      # slab
    sl = (ceil(L) - ceil(0)) / L
    det.line([(-6, ceil(0) - 6 * sl), (L + 1, ceil(0) + (L + 1) * sl)],
             stroke='#555', sw=0.8)                                         # panel
    gap = d.HEAD_PLATE + d.WALL_GAP                                        # S-502 detail 7
    for z0, z1 in ((gap + 3, gap), (d.HEAD_PLATE, 0)):                     # top plates, head plate
        det.poly([(0, ceil(0) - z0), (L, ceil(L) - z0), (L, ceil(L) - z1), (0, ceil(0) - z1)],
                 fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    det.rect(0, 0, L, 1.5, fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    for a, b in PHE_STUDS:
        det.poly([(a, 1.5), (b, 1.5), (b, ceil(b) - 3), (a, ceil(a) - 3)],
                 fill='#f3e3c3', stroke='#8e5a2b', sw=0.6)
    for a, b in PHE_SINK_BLK:                                # sink blocking
        det.rect(a, PHE_SINK_BLK_Z[0], b, PHE_SINK_BLK_Z[1], fill='#f6d7a7', stroke='#b07800',
                 sw=0.6)
    col = {'H': C_HW, 'C': C_CW, 'K': C_LS, 'k': C_LS, 'd': C_DATA, 'W': C_DWV,
           'V': C_VNT, 'S': C_SA}
    for name, kind, pts, od in it['runs']:
        if kind in 'SO':                                  # duct or vent through the wall: circle
            c = pts[0]
            det.out.append(f'<circle cx="{c[0] * 10:.2f}" cy="{-c[1] * 10:.2f}" '
                           f'r="{od / 2 * 10:.2f}" fill="{"#eaf1fb" if kind == "S" else "#fff"}" '
                           f'stroke="{C_SA if kind == "S" else C_VNT}" '
                           f'stroke-width="1.2"/>')
            continue
        sw = 2.8 if od >= 1.9 else (1.8 if od > 1 else 1.2)
        extra = 'stroke-dasharray="6 4"' if kind == 'd' else ''
        det.line(pts, stroke=col[kind], sw=sw, extra=extra)
    for name, face, s0, s1, z0, z1, dep in it['boxes']:
        c = C_SA if name.startswith('SR-1') else (C_DWV if 'washer' in name else C_EL)
        det.rect(s0, z0, s1, z1, fill='#fff' if face == 'H' else 'none', stroke=c,
                 sw=1.0, extra='' if face == 'H' else 'stroke-dasharray="3 2"')
    sk, x0 = d.HB_SINK, PHE_SINK_S                          # the sink, in front of the wall
    x1, z0, z1 = x0 + sk['w'], sk['rim'] - sk['h'], sk['rim']
    det.rect(x0, z0, x1, z1, fill='none', stroke='#222', sw=0.9)
    bx, ro = x0 + sk['bowl'][0], sk['d'] - sk['bowl'][1]
    for x in (bx - ro, bx + ro):
        det.line([(x, z0), (x, z1)], stroke='#222', sw=0.5)
    for x, z in sk['bolts']:
        det.line([(x0 + x - 1, z), (x0 + x + 1, z)], stroke='#222', sw=0.8)
        det.line([(x0 + x, z - 1), (x0 + x, z + 1)], stroke='#222', sw=0.8)
    det.out.append('<g class="fixlink" data-url="{}" data-box="{:.2f},{:.2f},{:.2f},{:.2f}"></g>'
                   .format(sk['url'], x0 * det.Q, -z1 * det.Q, x1 * det.Q, -z0 * det.Q))
    b0, b1, bz0, bz1, bd = PHE_BOX
    zo = (ceil(PHE_OFF0) - 3 + 1.5) / 2
    det.rect(PHE_OFF0, 1.5, PHE_OFF1, ceil(PHE_OFF1) - 3, fill='none', stroke='#8e5a2b',
             sw=0.5, extra='stroke-dasharray="2 2"')     # P-OFF-N behind (W face)
    bay = PHE_STUDS[4][0] - PHE_STUDS[3][1]
    key = [((it['sa'], PHE_SA_Z + 2.5), f'SR-1 supply: 4" SA, centre {fmt_fi(PHE_SA_Z)}, through bay 1, '
            f'{fin(PHE_OFF0 - 1.5)} clear; '
            'register on the office face (M-101)'),
           ((it['jo'], zo + 20), 'P-OFF-N meets the W face: two backer studs; LS-3, the '
            'J2-J3 cable and the office condensate turn W between them'),
           ((44.0, PHE_LS_Z), f'LS-3 (M-102) + J2-J3 Cat 6 (E-103): S high from the coves, '
            f'W over the header of D3; holes <= {fin(PHE_BORE_MAX)} (R602.6), on the '
            'laundry side of V3'),
           ((44.0, PHE_H_Z), 'H + C (P-101) from cove C2, S above the line set, '
            f'down to the box valves; HB lav H / C behind the box ({fin(PHE_STUD_D - bd)} '
            f'left) to stops {fmt_fi(PHE_LAV_STOP_Z)} AFF'),
           (((b0 + b1) / 2, bz1), f'Washer box (P-101) {fin(b1 - b0)} x {fin(bz1 - bz0)} x '
            f'{fin(bd)}, laundry face, top {fmt_fi(bz1)} AFF; 2" standpipe to the trap '
            f'{fmt_fi(PHE_TRAP_Z)} AFF (FBC-P 802.4.3)'),
           ((PHE_COND_S, 70.0), 'Office head condensate 3/4" (M-102): in P-OFF-N, N at '
            '1/4"/ft, down into the box condensate port (air gap)'),
           ((PHE_V3_S, 70.0), f'V3 1-1/2" (P-102), washer + HB lav common vent (911): up beside the box, '
            f'N through one stud {fmt_fi(PHE_V3_Z)} AFF, up into V1 2", which crosses the wall there'),
           ((d.HB_DRAIN_S, PHE_LAV_ARM_Z), f'HB lav 1-1/2" trap arm {fmt_fi(PHE_LAV_ARM_Z)} AFF into '
            'V3; 2" drain to the 3" main under the slab (P-102)'),
           ((PHE_REC12_S, PHE_REC12_Z), f'Receptacle 12 (washer, laundry face) '
            f'{fmt_fi(PHE_REC12_Z)}, clear of P-OFF-N; 14 (HB GFCI, half bath face) '
            f'{fmt_fi(PHE_REC14_Z)} (E-101)'),
           ((PHE_SINK_BLK[0][0] + 7.0, 30.0), f'HB sink SM-WS325 (wall hung, 44 lb): rim '
            f'{fmt_fi(sk["rim"])} AFF; 2x8 blocking behind its bolts (+), '
            f'{fin(sk["bolts"][1][0] - sk["bolts"][0][0])} apart; Vi light {fmt_fi(PHE_VI_Z)} '
            'AFF over the bowl (E-102)')]
    import textwrap
    xb, zb = L + 10.0, ceil(L) + 4.0
    for i, (p, txt) in enumerate(key):
        lines = textwrap.wrap(txt, 78)
        h = max(len(lines), 2) * 6.2 + 1.0          # row pitch follows its line count
        zb -= h / 2
        det.line([p, (xb - 3.2, zb)], stroke='#333', sw=0.5)
        det.out.append(f'<circle cx="{xb * 10:.2f}" cy="{-zb * 10:.2f}" r="32" '
                       f'fill="#fff" stroke="#333" stroke-width="0.8"/>')
        det.text((xb, zb - 1.6), str(i + 1), 7.5, anchor='middle', weight='bold')
        for k_, ln in enumerate(lines):
            det.text((xb + 6, zb - 1.6 + (len(lines) - 1) * 3.1 - k_ * 6.2), ln, 7.5)
        zb -= h / 2
    assert zb > -20.0, ('P-HALL-E key runs below the dimensions', zb)
    det.dim((0, 0), (L, 0), (0, -18.5), fmt_fi(L))
    det.dim((PHE_STUDS[3][1], 0), (PHE_STUDS[4][0], 0), (0, -9.0), fin(bay))   # under the slab
    ang = math.degrees(math.atan2(ceil(L) - ceil(0), L))
    det.text((2.0, ceil(2.0) + 1.5), 'Ceiling', 7.5, fill='#555', rot=ang)
    return det


def write_alarms_data(m: Model, doc, sheet_of):
    """E-103: smoke / CO alarms and the data service (out of E-101)."""
    # BEDROOM in the open, clear of the J1 J2 J4 callout and the data conduit
    v = plan_base(m, label_at={'BEDROOM': (362, 181, 30), 'OFFICE': (100, 79), 'LIVING': (262, 272)})
    for spec, tag in MEP_ALARMS:
        p, n = where(m, spec)
        v.pline([p, add(p, n, 4)], stroke=C_ALM, sw=1.2)
        alarm(v, add(p, n, 4 + alarm_r(tag)), tag)
    ad = alarm_drop(m)
    v.pline(ad['cable'], stroke=C_ALM, sw=1.1, extra='stroke-dasharray="6 2.5" stroke-linejoin="round"')
    import gen_data as gd
    eave = gd.draw_eave_runs(v, m)
    ds = draw_data(v, m)
    callout(v, add(ds['enc'], ds['nb'], 4), (318, 157),
            'DATA PULL BOX PB:\n12" x 12" x 4", 16" AFF;\nthe conduit ends here',
            C_DATA, 'start')
    callout(v, add(ds['j12'][0], ds['j12'][1], 4), (300, 122),
            f'DATA PLATE, 8 jacks:\n{" ".join(DATA_PLATE[:4])}\n{" ".join(DATA_PLATE[4:])}; router\nshelf below (54" AFF)',
            C_DATA, 'start')
    callout(v, along(ds['pts'], 0.05)[0], (268, -38),
            f'U/G DATA {DATA_CONDUIT} PVC\nfrom the residence, 12" E\nof the water; pull tape in',
            C_DATA, 'end')
    callout(v, along(ds['office'], 0.45)[0], (150, 223),
            'J2-J3 cable: up P-HB-E, W on the\nhalf bath ledge, down\n'
            'P-HALL-E, W in the office wall\nover the door header', C_DATA, 'middle')
    callout(v, add(ds['j3'][0], ds['j3'][1], 4), (80, 32),
            'J3 office data, 16" AFF,\n1\'-0" from the W wall', C_DATA, 'middle')
    callout(v, add(ds['j5'][0], ds['j5'][1], 4), (214, 208),
            'J5, J7: wall niche,\nbehind its panel,\n35" AFF (A-403)', C_DATA, 'start')
    for r_, (q, anc) in zip(eave, (((84, 396), 'start'), ((-22, 394), 'end'), ((305, 400), 'start'), ((-6, -27), 'start'))):
        callout(v, r_['box'], q, f'{r_["b"]}: {r_["where"].replace("Overhang, o", "soffit o").replace("W1 and D1", "W1, D1")}', C_DATA, anc)
    pw = pump_wires(m)
    for k in ('BT1', 'BT2'):
        p, n, route = pw[k]
        v.pline(route, stroke=C_BTN, sw=1.2, extra='stroke-dasharray="4 2.5"')
        c = add(p, n, 3.0)
        v.add(f'<circle cx="{v.X(c[0]):.2f}" cy="{v.Y(c[1]):.2f}" r="{2.4 * S:.2f}" fill="{C_BTN}" stroke="#000" stroke-width="0.6"/>')
    for p, q, txt, anc in ((add(pw['BT1'][0], pw['BT1'][1], 3), (64, 252), f'BT1: pump button, {fmt_fi(BT1_Z)} AFF,\nsurface box, raceway from C1', 'start'),
                           (add(pw['BT2'][0], pw['BT2'][1], 3), (372, 6), f'BT2: pump button,\n{fmt_fi(BT2_Z)} AFF, under BOOST', 'start'),
                           (pw['pump'], (71, 353), 'hot water pump and\nits control (32, E-101)', 'start')):
        callout(v, p, q, txt, C_BTN, anc)
    lab = {'P-LV-BR': ('BEDROOM S: high on the\nliving wall, >= 36" from\nthe head',
                       (292, 251), 'end'),
           'P-OFF-N': ('OFFICE S: high on the\nlaundry wall, 36" from\nthe head',
                       (33, 69), 'start'),
           'NB': ('LIVING S/CO: high on the\nshort NB block wall,\nsurface box', (250, 300), 'middle')}
    for spec, tag in MEP_ALARMS:
        p, n = where(m, spec)
        txt, q, anc = lab[spec[1]]
        callout(v, add(p, n, 4 + 2 * alarm_r(tag)), q, txt, C_ALM, anc)
    sh = new_sheet(doc, fields('E-103', sheet_of, 'ELECTRICAL: ALARMS + DATA',
                               'Smoke / CO alarms, data service, pump buttons'), notes=[
        ('LEGEND', ['S: smoke alarm, S/CO: combination smoke / CO, wall-mounted high. '
                    'Diamond: data jacks; PB: data pull box (recessed, P-HB-E '
                    'bedroom face). Dash-dot: underground data conduit; dotted: data cables; solid blue: their conduits over the '
                    'ceiling; squares: soffit boxes; purple: the rafters beside them (S-201). Green: the hot water pump\'s buttons.']),
        ('ALARMS', [
            'Wall-mounted, top 4"-12" below the ceiling, within 36" of the high side of '
            'the 2:12 ceiling (NFPA 72 17.7.3.2.4, 29.11.3.4). Bedroom and office on '
            'their frame walls (living wall; laundry wall, W end); living on the short '
            f'NB block wall, on a {SINK_LIGHT_BOX[0]} surface box that its base covers.',
            f'LIVING S/CO, WIRE (dashed): 14/3 from the bedroom\'s alarm through coves C3 and C2, up inside P-KIT-S and its top plates '
            f'(5/8" hole), N between rafters {ad["bay"][0]} and {ad["bay"][1]} (S-201) under the foam. Drill no rafter. Then '
            f'{fin(round(ad["show"]))} of Wiremold 700 down the block; the cable runs on in it to the box, no joint over the ceiling (electrician to confirm). '
            'In before the ceiling closes; seal the hole.',
            'Each >= 36" from a supply outlet, edge to edge (NFPA 72 29.11.3.4(4)): '
            'mini-split heads and ERV supplies. The office spot assumes a head no '
            f'wider than {fin(d.OFFICE_HEAD_W)} placed as on M-102: re-check with the chosen unit.',
            'Hardwired on circuit 20, battery backup, interconnected, photoelectric '
            '(FBC-R R314); >= 10 ft from the range (R314.3.1). CO is not required in an '
            'all-electric dwelling without an attached garage (R315): S/CO voluntary.'])])
    data = [
        ('DATA (D)', [
            f'{DATA_CONDUIT} PVC from the residence, 12" E of the water entry, under '
            'the slab and its edge to the pull box PB; its own conduit, sweeps, pull '
            'tape left in.',
            'Cable: Cat 6. Router / switch on the triangular shelf, on 27.',
            'Later: an ADU solar export-limit link to the residence (no back-feed to '
            'the JEA grid) + room for two more such cables.']),
        ('J8 TO J15: TO THE EAVES', [
            'Contractor, now: conduit, cable, soffit boxes, both ends on jacks, tested. Owner, later: cameras, a PoE switch on the '
            'shelf, a surge protector on each of the four, grounded.',
            'Cat 6, solid copper, rated for indoors and outdoors. On top of the coves, not in them with the power cables.',
            'Conduits in before the ceiling foam: there is no way in later. Seal them: G-003.',
            f'Holes {fin(gd.HOLE)}: the engineer first (S-001, question 19). None in a tie beam.']),
    ]
    btn = ('HOT WATER PUMP: PUSH BUTTONS', [
            'BT1, BT2: a push on either starts the pump (P-101); it stops by itself when the hot water has come round. Never on a clock or all the '
            'time (G-003). An off switch at the pump.',
            'Low-voltage cable from each to the pump\'s control in the water heater alcove, over P-WH: C1; for BT2 also C2, P-HB-E, '
            'P-MB-N over the barn door. Lay it before the coves and walls are closed.',
            'Wireless buttons with their receiver at the pump: ask the owner; then no cable.'])
    dr = sh['draw']
    assert not sh['overflow'], sh['overflow']
    band = 122 * U
    top, out = 178 * U, {}
    pr = place_det(sh, gd.eave_det(m), fitz.Rect(dr.x0 + 8 * U, dr.y0 + 8 * U, dr.x1 - 195 * U, dr.y0 + top),
                   'J8 TO J15: FROM A COVE TO THE SOFFIT', '. Along the rafter bay, N at the left; most of its length left out.', align='top', halign='left')
    assert pr.y1 < dr.y0 + top, pr
    place_plan(sh, v, rect=fitz.Rect(dr.x0 + 6 * U, dr.y0 + top, dr.x1 - 76 * U, dr.y1 - band),
               arrow_at=(dr.x1 - 205, dr.y1 - 22 * U))
    rest = notes_block(sh['pen'], fitz.Rect(dr.x1 - 185 * U, dr.y0 + 8 * U, dr.x1 - 6 * U, dr.y0 + 440 * U), [btn, *data], out=out)
    assert not rest, rest
    w, h = table_block(sh['pen'], dr.x0 + 8 * U, dr.y1 - band + 4 * U, 'DATA CABLES', ('JACKS', 'TO', 'WAY', 'DRILLS', 'SOFFIT OVER GRADE', 'CABLE'), gd.table(m))
    assert h < band - 8 * U and w < dr.width - 16 * U, (w, h, band)
    return sh


# ==========================================================================
# E-102 lighting
# ==========================================================================
STRIP_DROP = 12.0            # every LED strip: 1'-0" below the ceiling
LEDGE = 7.0                  # cove ledge depth off the wall
# cove C4 (CMU2-34; the 5" supply was in it, and in one on the bedroom's E wall): only as long as the cables of the outlets on
# wall E need it, from C3 to this E s, and as high as their conduits' holes (gen_struct.cove_drops) need to stay hidden
C4_COVE = dict(s=104.0, d=LEDGE, h=9.0)
COVE_PLY = 0.5
CLO_LEDGE_W, CLO_LEDGE_T, CLO_STRIP_OFF = 6.0, 0.75, 4.0     # closet strip l, d.WALL_GAP under the ceiling


def bedroom_e_span(m: Model):
    """E run s of the bedroom E wall: P-LV-BR bedroom face to P-CLO bedroom face."""
    E = m.geo['E']
    sE = lambda p: (p[0] - E['p0'][0]) * E['u'][0] + (p[1] - E['p0'][1]) * E['u'][1]
    lv, clo = gf.part_by_id('P-LV-BR'), gf.part_by_id('P-CLO')
    return sE(lv.pts[1]) + lv.t / 2, sE(clo.pts[0]) - clo.t / 2


def strip_runs(m: Model, off=None, joins=None):
    """[(name, wall, s0, s1, z(s))] of the later LED strips (run s / part s); z
    follows the 2:12 ceiling, STRIP_DROP below it.  off, joins: other plan offsets and corners
    than the strips' (COVE_FRONT, COVE_JOINS: the front edges of the coves they will sit on)."""
    W = m.geo['W']
    s_n = d.KIT_Y + d.T6 / 2 - W['p0'][1]                    # kitchen face of P-KIT-S
    s_wh = d.N_IN - d.INT_SKIM - W['p0'][1] - 12.0           # short of the later intake duct (X-6)
    zw = lambda s: m.tie_top(m.pt('W', s, m.t_in)) - STRIP_DROP
    # kitchen W: unbroken, 1'-0" over the range vent sleeve (Dec 24)
    runs = [('KITCHEN W', 'W', s_n, s_wh, zw)]
    # living: E wall from the NE corner to the living face of P-LV-BR: on C4, then on a ledge, also later
    lv = gf.part_by_id('P-LV-BR')
    ze = lambda s: m.tie_top(m.pt('E', s, m.t_in)) - STRIP_DROP
    runs.append(('LIVING E', 'E', d.E_S0 + 4.0, living_e_face_s(m) - 2, ze))
    def z_part(pid):
        def z(sp):
            return m.tie_top(gf.part_at(gf.part_by_id(pid), sp)[0]) - STRIP_DROP
        return z
    # strip a continued (Dec 20 owner, replaces Lc): the whole kitchen face
    # of P-KIT-S, W wall skin to the P-LV-BR corner
    kit = gf.part_by_id('P-KIT-S')
    runs.append(('KITCHEN S', 'P-KIT-S', 1.0, math.dist(*kit.pts), z_part('P-KIT-S')))
    # strip b continued: the whole living face of P-LV-BR, from the kitchen
    # strip's corner to the E wall (it houses the line sets, M-102)
    L = math.dist(*lv.pts)
    runs.append(('LIVING LV', 'P-LV-BR', 0.0, L - 2, z_part('P-LV-BR')))
    # bedroom: P-LV-BR bedroom face, from past the head to the E wall face
    runs.append(('BEDROOM', 'P-LV-BR', 48.0, L - lv.t / 2 - 3, z_part('P-LV-BR')))
    # strip e continued on the bedroom's E wall, on a ledge, also later
    b0, b1 = bedroom_e_span(m)
    runs.append(('BEDROOM E', 'E', b0 + 1.0, b1 - 1.0, ze))
    # strip m (Dec 20 (8) owner): half bath face of P-KIT-S, P-HALL-E to
    # P-HB-E finish faces; it also carries the J2-J3 data cable (E-103)
    x0 = kit.pts[0][0]
    runs.append(('HALF BATH', 'P-KIT-S', d.HALL_X + d.T6 / 2 - x0 + 1.0,
                 d.HB_E_X - d.T6 / 2 - x0 - 1.0, z_part('P-KIT-S')))
    # strip l (Dec 20 (11) owner, replaces Ll): DOWN-firing, under a 6" x 3/4"
    # ledge just under the closet ceiling along the closet face of P-CLO, the
    # strip CLO_STRIP_OFF off the wall
    clo = gf.part_by_id('P-CLO')
    zc = lambda sp: m.tie_top(gf.part_at(clo, sp)[0]) - d.WALL_GAP - CLO_LEDGE_T
    runs.append(('CLOSET', 'P-CLO', 1.0, math.dist(*clo.pts) - 1.0, zc))
    return join_strip_corners(m, runs, off, joins)


def cove_runs(m: Model):
    """strip_runs along the front edges of the coves and ledges built now (COVE_FRONT); C4 is shorter than its strip."""
    return [(q[0], q[1], C4_COVE['s'], *q[3:]) if q[0] == 'LIVING E' else q for q in strip_runs(m, COVE_FRONT, COVE_JOINS)]


def living_e_face_s(m: Model):
    """s on the E run where the living face of P-LV-BR meets it."""
    lv = gf.part_by_id('P-LV-BR')
    E = m.geo['E']
    p_lv = add(lv.pts[1], gf.side_normal(gf.part_at(lv, 1)[1], 'L'), lv.t / 2)
    return (p_lv[0] - E['p0'][0]) * E['u'][0] + (p_lv[1] - E['p0'][1]) * E['u'][1]


def strip_line(m: Model, name, wall, offs=None):
    """A strip's centreline in plan: (point at s = 0, plan offset per unit s)."""
    sd, off = STRIP_SIDE.get(name, 'R'), (offs or STRIP_OFF).get(name, 4.0)
    a0, a1 = strip_pts(m, wall, 0.0, off, sd), strip_pts(m, wall, 1.0, off, sd)
    return a0, (a1[0] - a0[0], a1[1] - a0[1])


def join_strip_corners(m: Model, runs, off=None, joins=None):
    """Trim / extend the two strips at each STRIP_JOINS corner so they end
    where their centrelines cross: they meet at the corner, neither runs past."""
    runs = [list(r) for r in runs]
    for (na, ea), (nb, eb) in joins or STRIP_JOINS:
        ra = next(r for r in runs if r[0] == na)     # KITCHEN W: its first (S) piece
        rb = next(r for r in runs if r[0] == nb)
        (a0, da), (b0, db) = strip_line(m, na, ra[1], off), strip_line(m, nb, rb[1], off)
        det = da[0] * -db[1] - da[1] * -db[0]
        rx, ry = b0[0] - a0[0], b0[1] - a0[1]
        ra[2 + ea] = (rx * -db[1] - ry * -db[0]) / det
        rb[2 + eb] = (da[0] * ry - da[1] * rx) / det
    return [tuple(r) for r in runs]


# strips on the L side of their partition (default R)
STRIP_SIDE = {'KITCHEN S': 'L', 'LIVING LV': 'L', 'CLOSET': 'L'}
STRIP_SWITCH = {'KITCHEN W': 'a', 'KITCHEN S': 'a', 'LIVING E': 'b', 'LIVING LV': 'b',
                'BEDROOM': 'e', 'BEDROOM E': 'e', 'HALF BATH': 'm', 'CLOSET': 'l'}
# strips at the coves' front edges; the closet strip under its ledge
STRIP_OFF = {'KITCHEN W': d.WH_COVE_W - 1.5, 'CLOSET': CLO_STRIP_OFF}
STRIP_BELOW = {'CLOSET': d.WALL_GAP + CLO_LEDGE_T}          # below the ceiling (else STRIP_DROP)
# square corners where one switch's strips turn: ((name, end), (name, end)),
# end 0 = s0, 1 = s1; they meet on their centrelines (join_strip_corners)
STRIP_JOINS = [(('KITCHEN W', 0), ('KITCHEN S', 0)), (('LIVING E', 1), ('LIVING LV', 1)),
               (('BEDROOM', 1), ('BEDROOM E', 0))]
# built now: depth of the cove or ledge under each strip (0: none now, the wall's face)
COVE_FRONT = {'KITCHEN W': d.WH_COVE_W, 'KITCHEN S': d.KIT_COVE_D, 'LIVING E': C4_COVE['d'], 'LIVING LV': d.KIT_COVE_D,
              'BEDROOM': 0.0, 'BEDROOM E': 0.0, 'HALF BATH': LEDGE, 'CLOSET': 0.0}
COVE_JOINS = STRIP_JOINS + [(('KITCHEN S', 1), ('LIVING LV', 0))]


def strip_pts(m: Model, wall, s, off, side='R'):
    if wall in m.geo:
        return m.pt(wall, s, m.t_in + off)
    p = gf.part_by_id(wall)
    c, u = gf.part_at(p, s)
    return add(c, gf.side_normal(u, side), p.t / 2 + off)


def _mb_leg1_s(x):
    """s along P-MB-N's polyline at plan x on its half bath / bath leg."""
    return d.MB_Y - d.NT_IN + x - d.MB_X


# Light fixtures: all on interior FRAME walls (none on the ceiling, none on
# the CMU), except the lights over the kitchen and master bath sinks and the two code-required exterior door lights.  (where,
# tag): the first letter is the type, the rest its switch.
LAUNDRY_DOOR_C = (d.LAUNDRY_DOOR[0] + d.LAUNDRY_DOOR[1]) / 2
OFFICE_DOOR_C = (d.OFFICE_DOOR[0] + d.OFFICE_DOOR[1]) / 2
# switch boxes beside D4 (E, laundry face: shelving on the kitchen face) and D3 (W, office): clear of the RO studs
SW_D4_S = d.LAUNDRY_DOOR[1] + d.DOOR_RO_EXTRA / 2 + 4.375
# ERV boost timers (owner, Dec 25), 1-gang low-voltage boxes at the baths' light switches.  Master
# bath: beside $j $k, on the side away from the door.  Half bath: under $i $m; its bay is 5-1/8"
# wide, no room beside.
BOOST_BOX = (2.25, 3.75)
BOOST_MB_T, BOOST_MB_Z = d.MB_DOOR[1] + 6 + 3.9, 48.0      # t along the bath / bedroom leg
BOOST_HB_Z = 42.75
FAN_SW_Z = 42.75       # blank 1-gang box under $j $k for a later bath fan's timer (owner, Dec 28): no room for a third gang beside
SW_D3_S = d.OFFICE_DOOR[0] - d.DOOR_RO_EXTRA / 2 - 5.125
# CMU2-15 (owner, Dec 26): the strips, channels, power supplies and controllers are the owner's, after the
# certificate of occupancy.  Built now: the switches and one switched outlet each, STRIP_OUT_UP over the
# cove or ledge the strip will sit on (over V1 on the half bath's), clear of the top plates; the closet's
# under its later ledge.  All in stud bays that already hold a box lower down: a the $3a switch, b and e
# the bedroom's / living room's receptacles on the other face, m $i $m, l $l.  (where, switch)
STRIP_OUT_UP, STRIP_OUT_CLO = 5.5, 4.0
STRIP_OUTLETS = [(('part', 'P-KIT-S', SW_D4_S, 'L'), 'a'), (('part', 'P-LV-BR', 134.0, 'L'), 'b'),
                 (('part', 'P-LV-BR', 120.0, 'R'), 'e'), (('part', 'P-CLO', 78.0, 'L'), 'l'),
                 (('part', 'P-KIT-S', d.HB_SWITCH_S, 'R'), 'm')]
# kitchen sink light (owner, Dec 26; it was a bare lampholder over the P-KIT-S cove): the kitchen's own
# light, on $a, with its own on / off switch.  On the block over W3-K, centred on it, in a Wiremold round
# box (diameter, depth); its raceway comes down from the W cove.  Not on the cove, whose bottom comes off
SINK_LIGHT_Z, SINK_LIGHT_BOX = 88.0, ('5738WH', 4.75, 1.0)
SINK_LIGHT_CORD_Z = 66.0  # end of its pull cord, AFF: its switch is out of reach over the counter
W3K_C = next(o.offset + o.width / 2 for o in d.OPENINGS if o.id == 'W3-K')
WALL_LIGHTS = [
    # office: no fixture (Dec 20 (8) owner): $f / $n switch receptacle halves
    # laundry: one over each door, both on $h (Dec 20 (8) owner)
    (('run', 'W', W3K_C), 'La'),         # over the kitchen sink
    (('part', 'P-KIT-S', LAUNDRY_DOOR_C, 'R'), 'Lh'),         # over the kitchen door
    (('part', 'P-OFF-N', OFFICE_DOOR_C, 'L'), 'Lh'),         # over the office door
    (('part', 'P-HALL-E', d.HB_DRAIN_S, 'R'), 'Vi'),                    # half bath vanity
    (('part', 'P-MB-N', _mb_leg1_s(222.0), 'R'), 'Wk'),       # shower, wet-rated, high
    (('run', 'BD', d.MB_LIGHT['s']), 'Lj'),                  # over the master bath sink (CMU2-28), on a surface box (CMU2-29)
]


ROUND_LIGHTS = ('Wk', 'Xd', 'Xg')       # design.LIGHT_ROUND; Vi, Lj, Lh: LIGHT_BAR; La: open


# centers of the lights, AFF.  Lj and Wk had none until sheet review 2 (2026-12-28): Wk in line
# with EG-2 beside it, under the pipes and ducts that cross the wall
LIGHT_Z = {'La': SINK_LIGHT_Z, 'Lh': d.LH_D4_Z, 'Vi': PHE_VI_Z, 'Lj': d.MB_LIGHT['z'], 'Wk': ERV_E2[1], 'Xd': DOOR_LIGHT_Z,
           'Xg': DOOR_LIGHT_Z}
SWITCH_Z, RECEPT_STD_Z, KIT_REC_Z, REF_REC_Z = 48.0, 18.0, 48.0, 48.0
DRYER_REC_Z = PHE_REC12_Z      # the washer's height: over the pedestals, in reach past the dryer (2026-12-28)


def electrical_heights():
    """E-102: ([(light or switch, center AFF)], [(outlet, center AFF)])."""
    z, sm = fmt_fi, {k: v[0] for k, v in SURFACE_RECEPT.items()}
    lights = [
        ('La, kitchen sink; Lh, over D3 and D4', f'{z(LIGHT_Z["La"])}; {z(LIGHT_Z["Lh"])}'),
        ('Vi, Lj, over the bath sinks', z(LIGHT_Z['Vi'])), ('Wk, shower', z(LIGHT_Z['Wk'])),
        ('Xd, Xg, outside doors', z(LIGHT_Z['Xd'])), ('All switches; BOOST, master bath', z(SWITCH_Z)),
        ('BOOST, half bath; FAN under $j $k', z(BOOST_HB_Z))]
    assert LIGHT_Z['Vi'] == LIGHT_Z['Lj'] and BOOST_HB_Z == FAN_SW_Z and BOOST_MB_Z == HBE_SW_Z == SWITCH_Z
    outlets = [
        ('All not named here, inside and out', z(RECEPT_STD_Z)),
        ('Living 16, wall E', z(REC_LV_Z)),
        ('27: niche, low, high; half bath wall', f'{z(COVE_LOW_Z)}; {z(COVE_DEV_Z)}; {z(HBE_DEV_Z)}'),
        ('K-A over the sink counter; K-B, wall W', f'{z(REC_KA_Z)}; {z(REC_KB_Z)}'),
        ('Other K outlets, refrigerator 8', z(KIT_REC_Z)),
        ('Range 1-3; hood 25', f'{z(sm["W", REC_RANGE_S])}; {z(sm["W", REC_HOOD_S])}'),
        ('Washer 12, dryer 9-11', z(PHE_REC12_Z)),
        ('14: half bath; master bath', f'{z(PHE_REC14_Z)}; {z(REC_MB_Z)}'),
        ('ERV 24; heater 5-7, pump 32', f'{z(RECEPT_Z[ERV_REC])}; {z(sm["WR", REC_PUMP_S])}'),
        ('26 over ODU-2', z(REC_SVC_Z))]
    return lights, outlets


def bd_drops(m: Model):
    """The two conduits down the block over the master bath sink (CMU2-29): {tag: dict(s, at: its middle at the ceiling, bay: the
    numbers of the rafters it comes down between, clear: from the conduit to the nearer one, top: ceiling, z: its bottom)}."""
    import gen_struct as st
    q, out = d.MB_EMT, {}
    xs = sorted((r['xs'], r['no']) for r in st.rafters(m))
    for tag, s, z in (('14', d.MB_REC_S, REC_MB_Z + SM_BOX['cast'][1] / 2), ('Lj', d.MB_LIGHT['s'], d.MB_LIGHT['z'])):
        p = m.pt('BD', s, m.t + q['off'])
        lo, hi = max(r for r in xs if r[0] < p[0]), min(r for r in xs if r[0] > p[0])
        out[tag] = dict(s=s, at=p, bay=(lo[1], hi[1]), clear=min(p[0] - lo[0], hi[0] - p[0]) - (d.RAFTER_W + q['od']) / 2,
                        top=m.tie_top(p), z=z)
    return out


def strip_outlet_z(m: Model, spec):
    """Centre AFF of a strip outlet (STRIP_OUTLETS)."""
    zc = m.tie_top(gf.part_at(gf.part_by_id(spec[1]), spec[2])[0])
    if spec[1] == 'P-CLO':
        return zc - d.WALL_GAP - CLO_LEDGE_T - STRIP_OUT_CLO
    return zc - STRIP_DROP + STRIP_OUT_UP


def write_lighting(m: Model, doc, sheet_of, later=False):
    """E-102: fixtures, switches, coves and the switched outlets.  later: X-7, the owner's LED strips."""
    # LAUNDRY between the dryer and the door swing (clear of $h), SHOWER clear of Wk
    v = plan_base(m, label_at={'LAUNDRY': (49.0, 128, 90), 'SHOWER': (236, 68.5),
                               'CLOSET': (*m.pt('S2', 145.5, 13.6), 30)})
    runs = strip_runs(m)
    rows = []
    lines = []
    LATER = '#f7e3a6'                            # the owner's strips, after occupancy (CMU2-15)
    for name, wall, s0, s1, zf in runs:
        sd = STRIP_SIDE.get(name, 'R')
        pts = [strip_pts(m, wall, s0 + (s1 - s0) * i / 12, STRIP_OFF.get(name, 4.0), sd)
               for i in range(13)]
        if later:
            v.pline(pts, stroke=LATER, sw=5.0, extra='stroke-linecap="butt"')
        lines.append(pts)
    if later:
        for (na, ea), (nb, eb) in STRIP_JOINS:      # mitre the band at each square corner
            ra = next(r for r in runs if r[0] == na)
            rb = next(r for r in runs if r[0] == nb)
            def near(r, e):
                sd, off = STRIP_SIDE.get(r[0], 'R'), STRIP_OFF.get(r[0], 4.0)
                return strip_pts(m, r[1], r[2 + e] + (6.0 if e == 0 else -6.0), off, sd)
            c = strip_pts(m, ra[1], ra[2 + ea], STRIP_OFF.get(na, 4.0), STRIP_SIDE.get(na, 'R'))
            v.pline([near(ra, ea), c, near(rb, eb)], stroke=LATER, sw=5.0,
                    extra='stroke-linecap="butt" stroke-linejoin="miter"')
        for pts in lines:
            v.pline(pts, stroke='#7a5200', sw=1.0, extra='stroke-dasharray="6 3"')
    for name, wall, s0, s1, zf in runs:
        rows.append((name, s1 - s0, zf(s0), zf(s1)))
        if later and name in ('HALF BATH', 'CLOSET', 'BEDROOM', 'BEDROOM E', 'LIVING E'):      # its ledge, dashed outline
            sd = STRIP_SIDE.get(name, 'R')
            w_ = CLO_LEDGE_W if name == 'CLOSET' else LEDGE
            v.poly([strip_pts(m, wall, s0, 0, sd), strip_pts(m, wall, s1, 0, sd),
                    strip_pts(m, wall, s1, w_, sd), strip_pts(m, wall, s0, w_, sd)],
                   fill='none', stroke='#7a5200', sw=0.7, extra='stroke-dasharray="3 2"')
    if not later:                               # the coves and the half bath ledge, their front edges
        for name, wall, s0, s1, _z in cove_runs(m):
            w_, sd = COVE_FRONT[name], STRIP_SIDE.get(name, 'R')
            if not w_:
                continue
            s1 += 12.0 if name == 'KITCHEN W' else 0.0                    # its cove runs on to P-WH
            ln = [strip_pts(m, wall, s_, w_, sd) for s_ in (s0, s1)]
            if name == 'LIVING E':
                ln.insert(0, strip_pts(m, wall, s0, 0, sd))               # its free end
            v.pline(ln, stroke='#7a5200', sw=1.0, extra='stroke-dasharray="6 3"')
    label = {'KITCHEN W': 'a: kitchen W', 'KITCHEN S': 'a: P-KIT-S',
             'LIVING E': 'b: living E', 'LIVING LV': 'b: P-LV-BR liv.',
             'BEDROOM': 'e: P-LV-BR bed.', 'BEDROOM E': 'e: bedroom E',
             'HALF BATH': 'm: half bath (P-KIT-S)', 'CLOSET': 'l: closet (DOWN, ledge)'}
    rows = sorted([(label[r[0]],) + tuple(r[1:]) for r in rows], key=lambda r: r[0][0])
    # what is built now for each switch, in the row of its first strip
    at = {'a': 'back of $3a', 'l': 'back of $l', 'm': 'over $i $m'}
    now = {k: '{}, {} AFF'.format(at.get(k) or fmt_fi(round(math.dist(*gf.part_by_id(q[1]).pts) - q[2])) + ' from E',
                                  fmt_fi(round(strip_outlet_z(m, q)))) for q, k in STRIP_OUTLETS}
    first = {r[0][0]: r[0] for r in reversed(rows)}
    rows = [(n_, fmt_fi(L_), f'{fmt_fi(z0)} - {fmt_fi(z1)}', now[n_[0]] if first[n_[0]] == n_ else 'same')
            for n_, L_, z0, z1 in rows]
    if not later:
        room = {'a': 'Kitchen', 'b': 'Living', 'e': 'Bedroom', 'l': 'Closet', 'm': 'Half bath'}
        rows = [(f'${k}', room[k], *now[k][:-4].rsplit(', ', 1)) for k in room]
    env = d.INSUL_T + d.EIFS_T
    walls = [(where(m, spec, 1), tag) for spec, tag in WALL_LIGHTS] + \
            [((m.pt(r_, s_, -env - 1), tuple(-c for c in m.geo[r_]['n'])), t_) for r_, s_, t_ in DOOR_LIGHTS]
    for (p, n), tag in walls:
        u = (n[1], -n[0])
        if tag == 'La' or tag in ROUND_LIGHTS:   # half-round on the wall; the wet-rated ones blue
            w_ = 4.5 if tag == 'La' else d.LIGHT_ROUND['w'] / 2
            arc = [add(add(p, u, w_ * math.cos(math.pi * i / 10)), n,
                       4.5 * math.sin(math.pi * i / 10)) for i in range(11)]
            v.poly(arc, fill='#fff6d8' if tag == 'La' else '#d8ecff',
                   stroke='#7a5200', sw=1.4)
        else:                                    # the bar, its real length
            w_ = d.LIGHT_BAR['w'] / 2
            v.poly([add(p, u, -w_), add(p, u, w_), add(add(p, u, w_), n, 3),
                    add(add(p, u, -w_), n, 3)], fill='#fff6d8', stroke='#7a5200', sw=1.4)
        at = m.pt('BD', 47.0, m.t_in + 7) if tag == 'Lj' else add(p, n, 10)          # Lj: beside the sink
        v.text(at, tag, size=PX8, fill='#7a5200', weight='bold', dy=4, halo=True)
    for spec, k in STRIP_OUTLETS:                # switched outlets for the later strips (CMU2-15)
        p, n = where(m, spec)
        receptacle(v, p, n, '' if k == 'm' else f'${k}')      # m: its switch's label is there
    # provision for later motors on the high windows (CMU2-10): raceway and boxes on the N wall's face
    lv = lambda x: add(*where(m, ('run', 'N', x - d.N_X0)), 2.5)
    hw = [o.offset + d.N_X0 + o.width / 2 for o in d.OPENINGS if o.id in ('HW1', 'HW2', 'HW3')]
    y = lv(hw[0])[1]
    cx = lines[0][0][0] - 5.0                    # on top of the W cove
    if not later:
        v.pline([(cx, lines[0][0][1]), (cx, y), (max(hw), y)], stroke=C_DATA, sw=1.6, extra='stroke-dasharray="7 2 1.5 2"')
        for x in hw:
            v.poly([(x - 3, y - 2), (x + 3, y - 2), (x + 3, y + 2), (x - 3, y + 2)], fill='#dfe3f6', stroke=C_DATA, sw=1.0)
        callout(v, (hw[1] - 12, y), (70, 262), 'LV: cable + 3 boxes for LATER\nwindow motors, HW1-HW3', C_DATA, 'start')
        fb = d.LATER_FAN['at']                                          # blank box in the ceiling, where the later bath fan goes
        v.poly([add(fb, (sx, sy), 2.0) for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))], fill='#f3dfe9', stroke=C_EL, sw=1.0)
        callout(v, fb, (188, -4), 'FAN: blank box in the\nceiling, for a LATER fan', C_EL, 'end')
        p, n = where(m, ('part', 'P-MB-N', _mb_leg2_s(BOOST_MB_T), 'R'))
        callout(v, add(p, n, 5), (330, -4), 'BOOST timer; under it\nFAN: box for a LATER fan switch', '#111', 'start')
    # switches: (where, label)
    sw = [(('run', 'N', PIER_SWITCH_X - d.N_X0), '$3a $3b\n$d' + ('' if later else ' HW')),
          (('part', 'P-HB-E', HBE_SW_S, 'R'), '$e $p $q\n$3b'), (('part', 'P-OFF-N', SW_D3_S, 'R'), '$f $n $g'),
          (('part', 'P-KIT-S', SW_D4_S, 'R'), '$h\n$3a'),
          (('part', 'P-KIT-S', d.HB_SWITCH_S, 'R'), '$i $m\nBOOST'),
          (('part', 'P-MB-N', _mb_leg2_s(d.MB_DOOR[1] + 6), 'R'), '$j $k'),   # S side, clear of the shower
          (('part', 'P-MB-N', _mb_leg2_s(BOOST_MB_T), 'R'), ''),               # its timer, beside it
          (('part', 'P-CLO', 76, 'R'), '$l')]
    for spec, lab in sw:
        p, n = where(m, spec)
        v.pline([p, add(p, n, 5)], stroke='#333', sw=1.2)
        at = add(p, n, 11)
        if spec[2] == SW_D4_S:                  # its label W of the washer
            at = (at[0] - 5.5, at[1])
        for k, line in enumerate(lab.split('\n') if lab else ()):
            if later and line.startswith('BOOST'):
                continue
            v.text(at, line, size=PX8, fill='#111', weight='bold', dy=4 + k * PX8 * 1.1, halo=True)
    for name, wall, s0, s1, zf in runs:
        mid = strip_pts(m, wall, (s0 + s1) / 2, STRIP_OFF.get(name, 4.0), STRIP_SIDE.get(name, 'R'))
        if name == 'KITCHEN S':
            mid = strip_pts(m, wall, 190.0, 4.0, 'L')
        q = {'KITCHEN W': (64, 217), 'KITCHEN S': (150, 190), 'LIVING E': (300, 300) if later else (296, 298),
             'LIVING LV': (228, 237), 'BEDROOM': (318, 186), 'BEDROOM E': (470, 150),
             'HALF BATH': (168, 66), 'CLOSET': (418, 22)}[name]
        txt = {'KITCHEN W': 'a: LATER, up-light on the front\nedge of the duct cove (M-103)',
               'KITCHEN S': 'a: LATER, continues\nalong the P-KIT-S cove',
               'LIVING E': 'b: LATER, up-light on C4 and\na ledge N of it, also later',
               'LIVING LV': 'b: LATER, along P-LV-BR\n(cove box: line sets, M-102)',
               'BEDROOM': 'e: LATER, up-light on\na ledge, also later',
               'BEDROOM E': 'e: LATER, on a ledge\non the E wall, also later',
               'HALF BATH': 'm: LATER, on the\nhalf bath ledge (now:\nV1, J2-J3 data)',
               'CLOSET': 'l: LATER, facing DOWN under a\n6" x 3/4" ledge, also later, 3/4"\nunder the ceiling'}[name]
        if not later:
            txt = {'KITCHEN W': 'C1: cove,\nwater lines', 'KITCHEN S': 'C2: cove along P-KIT-S',
                   'LIVING E': 'C4: cove,\ncables', 'LIVING LV': 'C3: cove, line sets',
                   'HALF BATH': 'LG1: ledge,\nvent V1,\nJ2-J3 data'}.get(name)
            if not txt:
                continue
            if name == 'HALF BATH':
                q = (157, 66)              # clear of the block wall and of SHOWER
            s0, s1 = next(q_[2:4] for q_ in cove_runs(m) if q_[0] == name)
            mid = strip_pts(m, wall, 190.0 if name == 'KITCHEN S' else (s0 + s1) / 2, COVE_FRONT[name], STRIP_SIDE.get(name, 'R'))
        callout(v, mid, q, txt, '#7a5200', 'end' if name == 'LIVING E' and not later else 'start')
    ref = [
        ('STATUS', ['Reference only. Put off: not in the contract or the permit set. By the owner, any time after move-in. '
                    'Pale dashed band: LED strip. Circle with two bars: its outlet, already there. $: its switch.']),
        ('BUILT NOW, READY FOR IT', [
            'Switches $a $b $e $l $m, plain on / off, and a switched outlet for each (table). The coves and the half bath ledge, '
            'tops flat and clear (A-105).']),
        ('TO ADD THEM', [
            'Bedroom: 7" ledges on P-LV-BR and the E wall, 1\'-0" below the ceiling, on brackets into the studs and the block. Living room: the '
            'same on the E wall, from C4 to the corner. The paint line is at their tops (A-602). Closet: a '
            f'{fin(CLO_LEDGE_W)} x {fin(CLO_LEDGE_T)} ledge on P-CLO, {fin(d.WALL_GAP)} under the ceiling, the strip under it facing down.',
            'Ask the City first whether it wants a permit. Strips in aluminum channels at the front edges of the coves, light up. The kitchen, living and bedroom strips '
            'meet at the corners.',
            'Listed plug-in Class 2 24 V supplies, one at each outlet, and their wire on top of the coves, never inside with the '
            'water lines. Size each supply for the strip lengths in the table.',
            'The switches cut the supplies\' power: use controllers that come back on after a power cut. Dim on the 24 V side; '
            'NO wall dimmers, they feed outlets (NEC 404.14(E)).',
            'Closet: enclosed (diffused) channel, >= 6" from the storage space (NEC 410.16(C)(2)).']),
        ('IF THE HEATER (X-6) COMES', [
            'Strip a stops 1\'-0" short of P-WH, clear of that heater\'s air intake. The '
            'cove\'s top, with the strip on it, stays when its front comes off for the exhaust duct.'])]
    sh = new_sheet(doc, fields('X-7', sheet_of, 'LATER: LED STRIPS', 'On the coves, by the owner') if later else
                   fields('E-102', sheet_of, 'ELECTRICAL: LIGHTING', 'Fixtures, switching'), notes=ref if later else [
        ('LEGEND', ['Dashed brown: cove or ledge, 1\'-0" below the ceiling. Circle with two bars: switched outlet over it. Rectangle: bar light. '
                    'Half-round: round light, blue: wet-rated. A light\'s second letter is its switch: $a .. $q ($3 = 3-way). $f $n $p $q '
                    'switch split receptacles (E-101). HW, LV: see HIGH WINDOWS. BOOST: ERV timer (M-101), '
                    f'Panasonic FV-SWLV1060, own 1-gang box, 18/4 cable: beside $j $k; under $i $m, {fmt_fi(BOOST_HB_Z)} AFF.']),
        ('FIXTURES', [
            f'All LED, 45 lm/W min. (FBC-EC R404.1), set to {d.LIGHT_K} K. No ceiling lights; the only box in the ceiling is FAN. Every fixture is on an '
            'interior FRAME wall, except La, Lj and the exterior door lights Xd / Xg '
            '(on the CMU; Xd, Xg: mounting block through the foam / EIFS).',
            f'La: kitchen sink light, LED, hardwired, on $a, with its OWN on / off switch: pull cord to {fmt_fi(SINK_LIGHT_CORD_Z)} AFF. Centred over '
            f'W3-K, {fmt_fi(SINK_LIGHT_Z)} AFF, on the block, in a Wiremold {SINK_LIGHT_BOX[0]} box, 700 raceway from the W cove (E-101). Under 10 lb, base '
            'over 5" wide.',
            'Master bath: Lj over the sink ($j), on a round surface box its base covers, wired from $j over the ceiling and down in painted EMT (E-101). Wk, high on the shower\'s N wall, is the shower\'s '
            'only light ($k): listed for WET locations (NEC 410.10(D)). '
            'Closet: no light, a switched outlet ($l). Half bath: Vi over the sink ($i). Laundry: '
            'Lh over each door, both on $h. 3-way: a at the entry and in the laundry (by D4); b at the entry and '
            'in the bedroom. Office: no fixture; $f / $n switch half of '
            'receptacles 30 / 28 (NEC 210.70(A)(1) Ex. 1). Bedroom: $p / $q switch '
            'half of 18 / 27.']),
        ('COVES AND SWITCHED OUTLETS', [
            'Coves C, ledges LG: sizes and sections on A-105. Tops flat and clear.',
            'Switches $a $b $e $l $m feed one outlet each (table), over the coves: plain on / off, NO dimmers '
            '(NEC 404.14(E)). They are for LED strips on the coves and, $m, the half bath ledge LG1: by the owner after the certificate of occupancy: strips '
            'NOT IN CONTRACT.']),
        ('REQUIRED', [
            'Switched lights in the kitchen, baths, laundry and at each exterior door: La, Vi, Lj, Wk, Lh, Xd, Xg. In the other '
            'rooms a switched outlet will do: living $b, bedroom $p $q, office $f $n (NEC 210.70(A), FBC-R R303.8). '
            'Circuits 20 + 22 (E-101).', PLYWOOD_LATER.format('boxes')])])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    band = 150 * U
    place_plan(sh, v, extra_bottom=band - 6 * U)
    g = 8 * U
    if not later:
        from gen_build import inch
        b_, o_ = d.LIGHT_BAR, d.LIGHT_ROUND
        lw, lh = table_block(pen, dr.x0 + g, dr.y0 + g + 2 * U, 'LIGHT FIXTURES', ('MARK', 'WHERE', 'EXAMPLE, OR EQUAL', 'SIZE', 'LUMENS'), [
            ('Vi, Lj, Lh (2)', 'Both baths, laundry', f'{b_["name"]}, matte black', f'{inch(b_["w"])} long', f'{b_["lm"]:,}'),
            ('Wk, Xd, Xg', 'Shower, outside doors', f'{o_["name"]}, black, wet-listed', f'{fin(o_["w"])} round, {fin(o_["d"])} deep', f'{o_["lm"]:,}'),
            ('La', 'Kitchen sink', 'Open: the owner picks it later', 'See FIXTURES', '-')], size=8)
        assert dr.y0 + g + lh < dr.y0 + 100 * U and dr.x0 + g + lw < dr.x0 + dr.width * 0.75, (lw, lh)
        choice_links(page, 'LIGHT_BAR', 'LIGHT_ROUND')
        rest = notes_block(pen, fitz.Rect(dr.x0 + g, dr.y1 - band - 76 * U, dr.x0 + 340 * U, dr.y1 - band - 2 * U), [
            ('HIGH WINDOWS: MOTORS LATER, NOT IN CONTRACT', [
                'HW1-HW3: hand cranks (A-601). Motorized opening is WANTED IN FUTURE. Do NOT install motors, keypad, rain sensor or '
                'power supply. Install only (LV): box HW, 1-gang, over $3a $3b $d; a box under each sill; '
                '18/4 cable (0.17" thick at most) from HW to each and to the top of the kitchen cove for a later 24 V supply; Wiremold 700, '
                f'5748WH boxes, {fmt_fi(HW_LV_Z)} AFF. Blank covers, HW marked "future window motors"; 12" spare, no power.'])])
        assert not rest, rest
        rest = notes_block(pen, fitz.Rect(dr.x0 + 356 * U, dr.y1 - band - 76 * U, dr.x0 + 566 * U, dr.y1 - band - 2 * U), [
            ('BATH FAN: LATER, NOT IN CONTRACT', [
                f'Install only (FAN): a 1-gang box under $j $k, {fmt_fi(FAN_SW_Z)} AFF; an airtight box in the ceiling at the fan (M-101). '
                f'12/2 cable from panel space 34 to the first, 12/3 on to the second: inside P-MB-N, over the barn door, up between rafters '
                f'{fan_facts(m)["no"][0]} and {fan_facts(m)["no"][1]}; drill no rafter. Blank covers "later bath fan"; no breaker.'])])
        assert not rest, rest
    cols = ('STRIP', 'LENGTH', 'HEIGHT AFF', 'ITS OUTLET, BUILT NOW') if later else ('SWITCH', 'ROOM', 'WHERE', 'CENTER AFF')
    tw = sum(max(pen.width(str(r[i]), 'tbb' if r is cols else 'tb', 8 * U)
                 for r in [cols] + rows) + 8 * U for i in range(len(cols)))
    w, h = table_block(pen, dr.x1 - g - tw, dr.y1 - band, 'LED STRIPS' if later else 'SWITCHED OUTLETS OVER THE COVES', cols, rows, size=8)
    assert h <= band - g
    if not later:                              # sections of the coves: A-105
        xh, yh = dr.x0 + g, dr.y1 - band + 4 * U
        lights, outlets = electrical_heights()
        w1, h1 = table_block(pen, xh, yh, 'HEIGHTS: LIGHTS, SWITCHES', ('ITEM', 'CENTER AFF'), lights, size=8, spacing=1.35)
        w2, h2 = table_block(pen, xh + w1 + 10 * U, yh, 'HEIGHTS: OUTLETS (E-101)', ('OUTLET', 'CENTER AFF'), outlets, size=8,
                             spacing=1.35)
        assert yh + h2 < dr.y1 - 4 * U and xh + w1 + 10 * U + w2 < dr.x1 - g - tw - 6 * U, (yh + h2, dr.y1, w1, w2, tw)
        assert yh + h1 < dr.y1 - 54 * U, ('over the north arrow', yh + h1, dr.y1)
        overflow_box(pen, sh, fitz.Rect(dr.x0 + dr.width * 0.76, dr.y0 + g, dr.x1 - g,
                                        dr.y0 + dr.height * 0.43))
        return sh
    # cove details (1:16): kitchen / living ledge, bedroom cove box
    det = Det(16, Q=10)
    pipe = lambda x, z, k: det.poly([(x + VENT_OD[k] / 2 * math.cos(math.pi * i / 10),
                                      z + VENT_OD[k] / 2 * math.sin(math.pi * i / 10)) for i in range(20)],
                                    fill='#fff', stroke=C_VNT, sw=1.2)
    for ox, title, box in ((0, 'LEDGE', False),
                           (28, 'COVE BOX', True)):
        det.rect(ox - 8, -14, ox, 12, fill='#ececec', stroke='#000', sw=0.8)     # wall
        if box:
            det.rect(ox, -6, ox + 11, 0, fill='#f6e7c8', stroke='#7a5200', sw=1.0)
            for cx_ in (ox + 3, ox + 6.5):                                      # line sets
                det.poly([(cx_ + 1.3 * math.cos(2 * math.pi * k / 12),
                           -3 + 1.3 * math.sin(2 * math.pi * k / 12)) for k in range(12)],
                         fill='#cfe7ea', stroke=C_LS, sw=0.6)
            det.text((ox + 1, -9), 'line sets', 7.5, fill=C_LS)
        else:
            det.rect(ox, -1, ox + LEDGE, 0, fill='#f6e7c8', stroke='#7a5200', sw=1.0)
            det.line([(ox + 0.5, -1), (ox + 0.5, -10)], stroke='#555', sw=0.8)       # bracket
            pipe(ox + 1.5, 2.0, 'V1')
            det.text((ox + 2, -4.2), 'half bath: 2"', 7.5, fill=C_VNT)
            det.text((ox + 2, -6.8), 'vent (P-102)', 7.5, fill=C_VNT)
        x2 = ox + (11 if box else LEDGE)
        if later:
            det.rect(x2 - 2.2, 0, x2 - 0.4, 0.7, fill=LATER, stroke='#7a5200', sw=0.6, extra='stroke-dasharray="2 1.5"')
        det.rect(ox - 2.5, STRIP_OUT_UP - 1.9, ox, STRIP_OUT_UP + 1.9, fill='#fff', stroke=C_EL, sw=1.2)      # the outlet
        det.text((ox - 7.4, STRIP_OUT_UP + 2.6), 'outlet', 7.5, fill=C_EL)
        for a in (60, 90, 120) if later else ():
            det.line([(x2 - 1.3, 0.8), (x2 - 1.3 + 6 * math.cos(math.radians(a)),
                                         0.8 + 6 * math.sin(math.radians(a)))],
                     stroke='#e0a000', sw=0.6, extra='stroke-dasharray="1.5 1"')
        det.text((ox - 8, 14), title, 8, weight='bold')
        if later:
            det.text((ox + 1, 8), 'strip', 7.5, fill='#7a5200')
    rd = fitz.Rect(dr.x0 + 118 * U, dr.y1 - band, dr.x1 - g - tw - 10 * U, dr.y1 - g)
    place_det(sh, det, rd, 'COVE DETAILS', '', align='top',
              title_x=dr.x0 + 200 * U)          # clear of the scale bar and the table
    # closet ledge (strip l, down-firing), its own detail right of the plan
    if later:
        dc = Det(16, Q=10)
        dc.rect(-6, 0, 0, 12, fill='#ececec', stroke='#000', sw=0.8)            # P-CLO
        dc.line([(-6, 12 + d.WALL_GAP), (16, 12 + d.WALL_GAP)], stroke='#000', sw=0.8)   # ceiling
        dc.rect(0, 12 - CLO_LEDGE_T, CLO_LEDGE_W, 12, fill='#fff', stroke='#7a5200', sw=1.0, extra='stroke-dasharray="3 2"')
        zo = 12 - CLO_LEDGE_T - STRIP_OUT_CLO
        dc.rect(-2.5, zo - 1.9, 0, zo + 1.9, fill='#fff', stroke=C_EL, sw=1.2)
        dc.text((-6.6, zo - 0.7), 'outlet', 7.5, anchor='end', fill=C_EL)
        xs = CLO_STRIP_OFF
        dc.rect(xs - 0.9, 12 - CLO_LEDGE_T - 0.7, xs + 0.9, 12 - CLO_LEDGE_T, fill=LATER,
                stroke='#7a5200', sw=0.6, extra='stroke-dasharray="2 1.5"')
        for a in (-60, -90, -120):
            dc.line([(xs, 10.4), (xs + 6 * math.cos(math.radians(a)),
                                  10.4 + 6 * math.sin(math.radians(a)))],
                    stroke='#e0a000', sw=0.6, extra='stroke-dasharray="1.5 1"')
        dc.text((7, 9), f'ledge {fin(CLO_LEDGE_W)} x {fin(CLO_LEDGE_T)}', 7.5, fill='#7a5200')
        dc.text((7, 6), 'and strip, down,', 7.5, fill='#7a5200')
        dc.text((7, 3), f'{fin(CLO_STRIP_OFF)} off the wall', 7.5, fill='#7a5200')
        dc.text((-6, 0.5 - 3), 'closet side', 7.5)
        place_det(sh, dc, fitz.Rect(dr.x1 - 135 * U, dr.y1 - band - 84 * U, dr.x1 - g,
                                    dr.y1 - band - 2 * U), 'CLOSET LEDGE', '')
    overflow_box(pen, sh, fitz.Rect(dr.x0 + dr.width * 0.76, dr.y0 + g, dr.x1 - g,
                                    dr.y0 + dr.height * 0.43))
    return sh
