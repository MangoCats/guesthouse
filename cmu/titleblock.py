"""Standard ANSI C (22 x 17 in) landscape sheet: a bold border and a
MangoCats title strip, for the CMU drawings (plans, elevations, roof,
overlays, furnished plans).  Sized so it also prints on 11x17 (tabloid):
reduced to fit, 11/17 = 64.7%.

Rules the format keeps:
  * every piece of text is >= MIN_PT (8 pt) when the sheet is printed on
    11x17, so >= MIN_PT * U = 12.36 pt on the ANSI C page; min_font_pt()
    checks a finished PDF (as printed on 11x17), drawings placed into it
    included;
  * it reads in black and white: linework and text are black, colour is
    only an accent (the wordmark letters carry a black outline, so a light
    letter still prints);
  * no filled backgrounds: the paper stays white.

Layout (points, 72 / in; page 1584 x 1224):
  border       bold, 1" binding margin left, 1/2" top / right / bottom
  title strip  4.50" wide on the right, full height:
               company | project | notes (free) | revisions | fields |
               sheet title | sheet number
               (laid out in 11x17 print points, then placed at U = 17/11)
  drawing area the rest: 16.000" x 16.000"

Use:
    doc = fitz.open()
    sh = new_sheet(doc, dict(sheet_title='CMU PLAN', sheet_no='C-101', ...),
                   notes=[('LEGEND', [...]), ...])
    k = place_svg(sh['page'], svg_text, sh['draw'])          # a drawing
    doc.save(path); assert min_font_pt(path) >= MIN_PT
"""
import os
import re
import subprocess

import fitz

HERE = os.path.dirname(os.path.abspath(__file__))
BRAND = os.path.join(HERE, 'brand')

PAGE_W, PAGE_H = 22 * 72.0, 17 * 72.0    # ANSI C, landscape
PRINT_W, PRINT_H = 17 * 72.0, 11 * 72.0  # 11x17 (tabloid), landscape
U = 17 / 11                               # ANSI C pt per 11x17 printed pt
MIN_PT = 8.0                              # smallest text, printed on 11x17
M_BIND, M = 72.0, 36.0                    # binding (left) margin, others
DRAW_W = 16.0 * 72                        # drawing area exactly 16.000" wide
PAD = 5.0                                 # (strip: 11x17 print points)

FRAME = fitz.Rect(M_BIND, M, PAGE_W - M, PAGE_H - M)
STRIP_W = FRAME.width - DRAW_W            # 4.50" title strip
STRIP = fitz.Rect(FRAME.x1 - STRIP_W, FRAME.y0, FRAME.x1, FRAME.y1)
DRAW = fitz.Rect(FRAME.x0, FRAME.y0, STRIP.x0, FRAME.y1)

BLACK = (0, 0, 0)
ACCENT = (0x80 / 255, 0, 0)               # MangoCats maroon (#800000)
# the website wordmark's letter colours, M-a-n-g-o-C-a-t-s
WORDMARK = [('M', '#dc6000'), ('a', '#903f01'), ('n', '#e16745'),
            ('g', '#c40026'), ('o', '#f2d64b'), ('C', '#a67e4e'),
            ('a', '#b5733a'), ('t', '#a0622a'), ('s', '#903f01')]

_FONTS = {   # name: (Windows font file, built-in fallback)
    'tb': ('verdana.ttf', 'helv'),
    'tbb': ('verdanab.ttf', 'hebo'),
    'mark': ('comicbd.ttf', 'hebo'),
}

DEFAULTS = dict(
    company='MangoCats',
    project=['Guest house (ADU), CMU option', '11910 Hood Landing Rd.'],
    sheet_title='SHEET TITLE', sheet_sub='', sheet_no='X-000', sheet_of='',
    scale='AS NOTED', date='', drawn='', checked='', version='', file='',
    source='', revisions=[], notes_title='NOTES',
)


def rgb(h):
    h = h.lstrip('#')
    return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))


def git_version():
    try:
        return subprocess.run(['git', 'describe', '--always'], cwd=HERE,
                              capture_output=True, text=True, timeout=10
                              ).stdout.strip()
    except Exception:
        return ''


def _fonts(page):
    """Register the sheet fonts on the page: Verdana (the MangoCats
    website's face) and Comic Sans Bold for the wordmark, else the
    PDF base fonts."""
    out = {}
    for name, (ff, base) in _FONTS.items():
        path = os.path.join(os.environ.get('WINDIR', r'C:\Windows'), 'Fonts', ff)
        if os.path.exists(path):
            page.insert_font(fontname=name, fontfile=path)
            out[name] = (name, fitz.Font(fontfile=path))
        else:
            out[name] = (base, fitz.Font(base))
    return out


class _Pen:
    """Text and lines on a page; sizes and line widths are given in 11x17
    print points and drawn at u page points each (u = U on the ANSI C
    page, 1 on the title strip, which is placed at U)."""
    def __init__(self, page, u=1.0):
        self.page = page
        self.u = u
        self.f = _fonts(page)

    def width(self, s, font, size):
        return self.f[font][1].text_length(s, fontsize=size)

    def text(self, p, s, size, font='tb', color=BLACK, align='left', **kw):
        assert size >= MIN_PT, (s, size)
        size *= self.u
        w = self.width(s, font, size)
        x = p[0] - (w / 2 if align == 'center' else w if align == 'right' else 0)
        self.page.insert_text((x, p[1]), s, fontname=self.f[font][0],
                              fontsize=size, color=color, **kw)
        return w

    def fit(self, rect, s, size, font='tb', min_size=MIN_PT, align=0,
            color=BLACK):
        """Text wrapped into rect at the largest size from `size` down to
        min_size that fits; at min_size it is clipped.  Returns the size."""
        sz = size
        while True:
            rc = self.page.insert_textbox(rect, s, fontname=self.f[font][0],
                                          fontsize=sz, align=align, color=color)
            if rc >= 0:
                return sz
            if sz <= min_size:
                break
            sz = max(min_size, sz - 0.5)
        # still too long at min_size: hard-wrap by characters
        lines, cur = [], ''
        for ch in s:
            if self.width(cur + ch, font, sz) > rect.width - 2 and cur:
                lines.append(cur)
                cur = ch
            else:
                cur += ch
        lines.append(cur)
        self.page.insert_textbox(rect + (0, 0, 0, 40), '\n'.join(lines),
                                 fontname=self.f[font][0], fontsize=sz,
                                 align=align, color=color)
        return sz

    def clip(self, s, width, font='tb', size=MIN_PT):
        """s cut to fit width, with an ellipsis when cut."""
        if self.width(s, font, size) <= width:
            return s
        while s and self.width(s + '\u2026', font, size) > width:
            s = s[:-1]
        return s.rstrip() + '\u2026'

    def line(self, a, b, w=0.6, color=BLACK):
        self.page.draw_line(a, b, color=color, width=w * self.u)

    def rect(self, r, w=0.6, color=BLACK):
        self.page.draw_rect(r, color=color, width=w * self.u)

    def label(self, r, s):
        """Small caps field label in the top-left of cell r."""
        self.text((r.x0 + 3, r.y0 + 9), s.upper(), MIN_PT, 'tb')


def _wordmark(pen, r):
    """MangoCats wordmark centred in r: the website's mango and kitten
    flanking the name; each letter its website colour with a black
    outline (prints in black and white)."""
    img = 0.78 * r.height
    gap = 4
    size = 30.0
    while True:
        w = sum(pen.width(c, 'mark', size) for c, _ in WORDMARK)
        tot = img + gap + w + gap + img
        if tot <= r.width - 2 * PAD or size <= 14:
            break
        size -= 0.5
    x = r.x0 + (r.width - tot) / 2
    yc = r.y0 + r.height / 2
    for f, x0 in (('AniMango.gif', x), ('MangoCat.gif', x + tot - img)):
        path = os.path.join(BRAND, f)
        if os.path.exists(path):
            pm = fitz.Pixmap(path)
            pen.page.insert_image(fitz.Rect(x0, yc - img / 2, x0 + img, yc + img / 2),
                                  pixmap=pm)
    cx = x + img + gap
    base = yc + size * 0.34
    for c, col in WORDMARK:
        pen.page.insert_text((cx, base), c, fontname=pen.f['mark'][0], fontsize=size,
                             fill=rgb(col), color=BLACK, render_mode=2,
                             border_width=0.035)
        cx += pen.width(c, 'mark', size)


def new_sheet(doc, fields=None, notes=()):
    """Add an ANSI C landscape page with the border and title strip filled
    from `fields` (see DEFAULTS) and `notes` ([(heading, [paragraph, ...])]
    for the strip's free notes area).  Returns dict(page, draw, pen): the
    drawing area and a pen for it (sizes in 11x17 print points)."""
    f = dict(DEFAULTS, **(fields or {}))
    if not f['version']:
        f['version'] = git_version()
    page = doc.new_page(width=PAGE_W, height=PAGE_H)
    _Pen(page, U).rect(FRAME, 1.6)                         # bold border
    sdoc = fitz.open()
    spage = sdoc.new_page(width=STRIP_W / U, height=STRIP.height / U)
    _strip(_Pen(spage), f, notes)
    page.show_pdf_page(STRIP, sdoc, 0)
    return dict(page=page, draw=fitz.Rect(DRAW), pen=_Pen(page, U))


def _strip(pen, f, notes):
    """The title strip on its own page, in 11x17 print points."""
    sw, sh_ = pen.page.rect.width, pen.page.rect.height
    # title strip, top down
    pen.line((0, 0), (0, sh_), 1.2)
    x0, x1 = 0.0, sw
    y = 0.0

    def box(h, w=0.6):
        nonlocal y
        r = fitz.Rect(x0, y, x1, y + h)
        y += h
        pen.line((x0, y), (x1, y), w)
        return r

    r = box(58)                                            # company
    _wordmark(pen, fitz.Rect(r.x0, r.y0 + 2, r.x1, r.y1 - 2))
    pen.line((x0 + PAD, r.y1 - 3), (x1 - PAD, r.y1 - 3), 1.0, ACCENT)

    n = len(f['project'])
    r = box(16 + 13 * n)                                   # project
    pen.label(r, 'project')
    for i, s in enumerate(f['project']):
        pen.fit(fitz.Rect(r.x0 + 3, r.y0 + 12 + 13 * i, r.x1 - 3, r.y0 + 27 + 13 * i),
                s, 10 if i == 0 else 9, 'tbb' if i == 0 else 'tb')

    # bottom-up for the fixed blocks, so the notes take what is left
    yb = sh_

    def box_up(h, w=0.6):
        nonlocal yb
        r = fitz.Rect(x0, yb - h, x1, yb)
        yb -= h
        pen.line((x0, yb), (x1, yb), w)
        return r

    r = box_up(46, 1.2)                                    # sheet number
    half = x0 + sw * 0.62
    pen.line((half, r.y0), (half, r.y1))
    pen.label(fitz.Rect(x0, r.y0, half, r.y1), 'drawing no.')
    pen.fit(fitz.Rect(x0 + 3, r.y0 + 12, half - 3, r.y1), f['sheet_no'], 24, 'tbb',
            align=1)
    pen.label(fitz.Rect(half, r.y0, x1, r.y1), 'sheet')
    pen.fit(fitz.Rect(half + 3, r.y0 + 16, x1 - 3, r.y1), f['sheet_of'], 14, 'tbb',
            align=1)

    r = box_up(58)                                         # sheet title
    pen.label(r, 'sheet title')
    pen.fit(fitz.Rect(r.x0 + 3, r.y0 + 12, r.x1 - 3, r.y1 - (14 if f['sheet_sub'] else 2)),
            f['sheet_title'], 12, 'tbb')
    if f['sheet_sub']:
        pen.fit(fitz.Rect(r.x0 + 3, r.y1 - 15, r.x1 - 3, r.y1), f['sheet_sub'], 9)

    cells = [('drawn', f['drawn']), ('checked', f['checked']),
             ('date', f['date']), ('scale', f['scale']),
             ('version', f['version']), ('file', f['file'])]
    ch = 27
    r = box_up(ch * 3)                                     # fields
    xm = x0 + sw / 2
    for i, (k, v) in enumerate(cells):
        cr = fitz.Rect(x0 if i % 2 == 0 else xm, r.y0 + ch * (i // 2),
                       xm if i % 2 == 0 else x1, r.y0 + ch * (i // 2 + 1))
        pen.label(cr, k)
        pen.fit(fitz.Rect(cr.x0 + 3, cr.y0 + 11, cr.x1 - 2, cr.y1), v or '', 9)
        if i % 2 == 0:
            pen.line((xm, cr.y0), (xm, cr.y1))
        if i // 2:
            pen.line((cr.x0, cr.y0), (cr.x1, cr.y0))

    revs = list(f['revisions'])[-4:]
    rr = 12.5
    r = box_up(13 + rr * 4)                                # revisions
    # REV column 22.8 pt; DATE column: 3 pt either side of the widest
    # possible date, NNNN-NN-NN with N the font's widest numeral
    nd = max('0123456789', key=lambda c: pen.width(c, 'tb', MIN_PT))
    c1 = x0 + 24 * 0.95
    c2 = c1 + 3 + pen.width(f'{nd * 4}-{nd * 2}-{nd * 2}', 'tb', MIN_PT) + 3
    pen.label(r, 'rev')
    rev_c = x0 + 3 + pen.width('REV', 'tb', MIN_PT) / 2   # centre of the heading
    pen.text((c1 + 3, r.y0 + 9), 'DATE', MIN_PT)
    pen.text((c2 + 3, r.y0 + 9), 'DESCRIPTION', MIN_PT)
    for i in range(4):
        yy = r.y0 + 13 + rr * i
        pen.line((x0, yy), (x1, yy), 0.4)
    for c in (c1, c2):
        pen.line((c, r.y0), (c, r.y1), 0.4)
    for i, (rv, dt, ds) in enumerate(revs):
        yy = r.y0 + 13 + rr * i + 9.5
        pen.text((rev_c, yy), str(rv), MIN_PT, align='center')
        pen.text((c1 + 3, yy), str(dt), MIN_PT)
        pen.text((c2 + 3, yy), pen.clip(str(ds), x1 - c2 - 5), MIN_PT)

    notes_r = fitz.Rect(x0, y, x1, yb)
    if f['source']:                                        # source, foot of notes
        sr = fitz.Rect(x0 + 3, yb - 26, x1 - 3, yb - 1)
        pen.fit(sr, f['source'], MIN_PT)
        notes_r.y1 = sr.y0
    pen.label(notes_r, f['notes_title'])
    notes_block(pen, fitz.Rect(notes_r.x0 + 3, notes_r.y0 + 14, notes_r.x1 - 3,
                               notes_r.y1), notes)


def notes_block(pen, rect, sections, size=MIN_PT):
    """Write [(heading or None, [paragraph, ...]), ...] into rect at `size`
    (>= 8 pt printed).  Returns the y where the text ended."""
    y = rect.y0
    for head, paras in sections:
        if head:
            y += size + 2
            pen.text((rect.x0, y), head, size + 1, 'tbb')
            y += 3
        for p in paras:
            words, line = p.split(), ''
            for w in words:
                t = (line + ' ' + w).strip()
                if pen.width(t, 'tb', size) > rect.width and line:
                    y += size * 1.22
                    pen.text((rect.x0, y), line, size)
                    line = w
                else:
                    line = t
            if line:
                y += size * 1.22
                pen.text((rect.x0, y), line, size)
            y += 2
        y += 4
    return y


def place_svg(page, svg, rect, min_pt=MIN_PT, align='center'):
    """Fit an SVG drawing (its own width / height) into rect on the ANSI C
    page, uniformly scaled; text that would print under min_pt on 11x17 is
    enlarged to min_pt.  Returns the scale factor (page pt per SVG px)."""
    w = float(re.search(r'<svg[^>]*\bwidth="([\d.]+)', svg).group(1))
    h = float(re.search(r'<svg[^>]*\bheight="([\d.]+)', svg).group(1))
    k = min(rect.width / w, rect.height / h)
    floor = min_pt * U / k + 1e-3
    svg = re.sub(r'font-size="([\d.]+)"',
                 lambda mm: f'font-size="{max(float(mm.group(1)), floor):.3f}"', svg)
    src = fitz.open('pdf', fitz.open('svg', svg.encode('utf-8')).convert_to_pdf())
    pw, ph = w * k, h * k
    x0 = rect.x0 + (rect.width - pw) / 2
    y0 = rect.y0 + (rect.height - ph) / 2 if align == 'center' else rect.y0
    page.show_pdf_page(fitz.Rect(x0, y0, x0 + pw, y0 + ph), src, 0)
    return k


def min_font_pt(path_or_doc):
    """Smallest text size over every page, in points as printed on 11x17
    landscape (each page reduced / enlarged to fit)."""
    doc = fitz.open(path_or_doc) if isinstance(path_or_doc, str) else path_or_doc
    sizes = [s['size'] * min(PRINT_W / pg.rect.width, PRINT_H / pg.rect.height)
             for pg in doc for b in pg.get_text('dict')['blocks']
             for ln in b.get('lines', ()) for s in ln['spans'] if s['text'].strip()]
    return min(sizes) if sizes else None


def write_template(path):
    """The blank format, with placeholder fields."""
    doc = fitz.open()
    sh = new_sheet(doc, dict(
        sheet_title='SHEET TITLE', sheet_sub='subtitle / view', sheet_no='X-000',
        sheet_of='1 OF 1', date='YYYY-MM-DD', drawn='initials', checked='initials',
        file='cmu/gen_*.py', source='Source: IFP 11.29.2026 + changeNotes.',
        revisions=[('A', 'YYYY-MM-DD', 'Description of the revision')]),
        notes=[('LEGEND', ['Legend, key and notes for the drawing go here, 8 pt '
                           'minimum printed on 11x17.']),
               ('NOTES', ['North arrow and scale bar go in the drawing area.'])])
    pen = sh['pen']
    d = sh['draw']
    pen.text((d.x0 + d.width / 2, d.y0 + d.height / 2), 'DRAWING AREA', 12,
             align='center')
    pen.text((d.x0 + d.width / 2, d.y0 + d.height / 2 + 16 * U),
             f'{d.width / 72:.3f}" x {d.height / 72:.3f}" (ANSI C)', 9, align='center')
    doc.save(path)
    return path


def body_svg(elements, pad=4.0):
    """A standalone SVG of drawing elements (plan px), cropped to their
    bounding box."""
    from gen_cmu import svg_bbox
    bx0, by0, bx1, by1 = svg_bbox(elements)
    bx0, by0, bx1, by1 = bx0 - pad, by0 - pad, bx1 + pad, by1 + pad
    w, h = bx1 - bx0, by1 - by0
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.3f}" '
            f'height="{h:.3f}" viewBox="0 0 {w:.3f} {h:.3f}">'
            f'<g transform="translate({-bx0:.3f},{-by0:.3f})">'
            + ''.join(elements) + '</g></svg>')


def write_rooms_example(m, path):
    """The rooms-dimension plan on the standard ANSI C sheet (a worked
    example)."""
    import datetime
    import design
    import gen_cmu
    v = gen_cmu.Svg(m)
    gen_cmu.draw_plan_body(v, m, 1, clean=True)
    legend = [f'{nm}: {desc}' for nm, desc in (
        ('grey', 'full block 8x8x16'), ('light blue', 'half block 8x8x8'),
        ('tan', 'cast-in-place concrete'), ('pink', 'insulation 1.5"'),
        ('dark grey', 'stucco 0.5"'))]
    doc = fitz.open()
    sh = new_sheet(doc, dict(
        sheet_title='CMU PLAN: ROOM DIMENSIONS', sheet_sub='Block layout, course 1',
        sheet_no='A-101', sheet_of='1 OF 1', date=datetime.date.today().isoformat(),
        scale='SEE SCALE BAR',
        drawn='MangoCats', file='cmu/titleblock.py',
        source='Source: IFP 11.29.2026 A100 / A200 + changeNotes. Generated from '
               'cmu/design.py.',
        revisions=[('A', datetime.date.today().isoformat(), 'Standard 11x17 sheet'),
                   ('B', datetime.date.today().isoformat(), 'ANSI C sheet')]),
        notes=[
            ('LEGEND', legend + ['Green: clear room dimensions, block face / '
                                 'partition face to face (doorways counted as wall).']),
            ('FLOOR AREA', ['925.5 SF total, to outside of stucco.',
                            '901.8 SF to the exterior block face.',
                            '808.5 SF inside the block face.']),
            ('NOTES', ['Plan north is sheet up, not true north.',
                       'ANSI C sheet; prints on 11x17 at 64.7%: use the scale bar.',
                       'Text under 8 pt printed on 11x17 is set to 8 pt.'])])
    page, pen = sh['page'], sh['pen']
    d = sh['draw']
    g = 6 * U
    k = place_svg(page, body_svg(v.out[:v.deco_from]),
                  fitz.Rect(d.x0 + g, d.y0 + g, d.x1 - g, d.y1 - g))
    ratio = 72 / (gen_cmu.S * k)          # plan inches per sheet inch
    ft = 12 * gen_cmu.S * k                # sheet pt per foot
    # north arrow + 5' graphic scale, bottom left of the drawing area
    x, y = d.x0 + 12 * U, d.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    for i in range(5):
        page.draw_rect(fitz.Rect(x + i * ft, y - 4 * U, x + (i + 1) * ft, y),
                       color=BLACK, fill=BLACK if i % 2 == 0 else None, width=0.8)
    for i in (0, 5):
        pen.text((x + i * ft, y - 7 * U), f"{i}'", MIN_PT, align='center')
    pen.text((x + 5 * ft + 8 * U, y), f'1:{ratio:.0f} on ANSI C, '
             f'1:{ratio * U:.0f} on 11x17', MIN_PT)
    doc.save(path)
    return path


def write(m):
    """gen_cmu.py hook: the blank format and the rooms-plan example."""
    out = os.path.join(HERE, 'out')
    for p in (write_template(os.path.join(out, 'cmu_sheet_template_ansic.pdf')),
              write_rooms_example(m, os.path.join(out, 'cmu_rooms_ansic.pdf'))):
        assert min_font_pt(p) >= MIN_PT - 1e-3, (p, min_font_pt(p))
