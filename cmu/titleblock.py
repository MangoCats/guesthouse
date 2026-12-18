"""Standard 11x17 (tabloid) landscape sheet: border, zone grid and a
MangoCats title strip, for the CMU drawings (plans, elevations, roof,
overlays, furnished plans).

Rules the format keeps:
  * every piece of text is >= MIN_PT (8 pt) printed on 11x17 paper:
    min_font_pt() checks a finished PDF, including drawings placed into it;
  * it reads in black and white: linework and text are black, colour is
    only an accent (the wordmark letters carry a black outline, so a light
    letter still prints);
  * no filled backgrounds: the paper stays white.

Layout (points, 72 / in; page 1224 x 792):
  trim frame   1" binding margin left, 1/2" top / right / bottom
  zone band    12 pt inside the frame: columns 1-8, rows A-D (8 pt)
  title strip  2.75" wide on the right, full height:
               company | project | notes (free) | revisions | fields |
               sheet title | sheet number
  drawing area the rest: 12.42" x 9.67"

Use:
    doc = fitz.open()
    sh = new_sheet(doc, dict(sheet_title='CMU PLAN', sheet_no='C-101', ...))
    k = place_svg(sh['page'], svg_text, sh['draw'])          # a drawing
    notes_block(sh['page'], sh['notes'], [('LEGEND', [...]), ...])
    doc.save(path); assert min_font_pt(path) >= MIN_PT
"""
import os
import re
import subprocess

import fitz

HERE = os.path.dirname(os.path.abspath(__file__))
BRAND = os.path.join(HERE, 'brand')

PAGE_W, PAGE_H = 1224.0, 792.0           # 17 x 11 in, landscape
MIN_PT = 8.0                              # smallest text allowed, printed
M_BIND, M = 72.0, 36.0                    # binding (left) margin, others
ZONE = 12.0                               # zone band width
COLS, ROWS = 8, 'ABCD'
STRIP_W = 198.0                           # 2.75" title strip
PAD = 5.0

FRAME = fitz.Rect(M_BIND, M, PAGE_W - M, PAGE_H - M)
INNER = fitz.Rect(FRAME.x0 + ZONE, FRAME.y0 + ZONE,
                  FRAME.x1 - ZONE, FRAME.y1 - ZONE)
STRIP = fitz.Rect(INNER.x1 - STRIP_W, INNER.y0, INNER.x1, INNER.y1)
DRAW = fitz.Rect(INNER.x0, INNER.y0, STRIP.x0, INNER.y1)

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
    def __init__(self, page):
        self.page = page
        self.f = _fonts(page)

    def width(self, s, font, size):
        return self.f[font][1].text_length(s, fontsize=size)

    def text(self, p, s, size, font='tb', color=BLACK, align='left', **kw):
        assert size >= MIN_PT, (s, size)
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
        self.page.draw_line(a, b, color=color, width=w)

    def rect(self, r, w=0.6, color=BLACK):
        self.page.draw_rect(r, color=color, width=w)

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


def new_sheet(doc, fields=None):
    """Add an 11x17 landscape page with the border, zones and title strip
    filled from `fields` (see DEFAULTS).  Returns dict(page, draw, notes):
    the drawing area and the free notes rectangle in the strip."""
    f = dict(DEFAULTS, **(fields or {}))
    if not f['version']:
        f['version'] = git_version()
    page = doc.new_page(width=PAGE_W, height=PAGE_H)
    pen = _Pen(page)

    # frame, zone band, zone ticks and labels
    pen.rect(FRAME, 1.6)
    pen.rect(INNER, 0.6)
    cw = INNER.width / COLS
    rh = INNER.height / len(ROWS)
    for i in range(COLS):
        xm = INNER.x0 + (i + 0.5) * cw
        for y in (FRAME.y0 + ZONE - 3, FRAME.y1 - 3):
            pen.text((xm, y), str(i + 1), MIN_PT, align='center')
        if i:
            x = INNER.x0 + i * cw
            pen.line((x, FRAME.y0), (x, INNER.y0), 0.6)
            pen.line((x, INNER.y1), (x, FRAME.y1), 0.6)
    for j, ch in enumerate(ROWS):
        ym = INNER.y0 + (j + 0.5) * rh + 3
        for x in (FRAME.x0 + ZONE / 2, FRAME.x1 - ZONE / 2):
            pen.text((x, ym), ch, MIN_PT, align='center')
        if j:
            y = INNER.y0 + j * rh
            pen.line((FRAME.x0, y), (INNER.x0, y), 0.6)
            pen.line((INNER.x1, y), (FRAME.x1, y), 0.6)

    # title strip, top down
    pen.line((STRIP.x0, STRIP.y0), (STRIP.x0, STRIP.y1), 1.2)
    x0, x1 = STRIP.x0, STRIP.x1
    y = STRIP.y0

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
    yb = STRIP.y1

    def box_up(h, w=0.6):
        nonlocal yb
        r = fitz.Rect(x0, yb - h, x1, yb)
        yb -= h
        pen.line((x0, yb), (x1, yb), w)
        return r

    r = box_up(46, 1.2)                                    # sheet number
    half = x0 + STRIP_W * 0.62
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
    xm = x0 + STRIP_W / 2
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
    c1, c2 = x0 + 24, x0 + 88
    pen.label(r, 'rev')
    pen.text((c1 + 3, r.y0 + 9), 'DATE', MIN_PT)
    pen.text((c2 + 3, r.y0 + 9), 'DESCRIPTION', MIN_PT)
    for i in range(4):
        yy = r.y0 + 13 + rr * i
        pen.line((x0, yy), (x1, yy), 0.4)
    for c in (c1, c2):
        pen.line((c, r.y0), (c, r.y1), 0.4)
    for i, (rv, dt, ds) in enumerate(revs):
        yy = r.y0 + 13 + rr * i + 9.5
        pen.text((x0 + 3, yy), str(rv), MIN_PT)
        pen.text((c1 + 3, yy), str(dt), MIN_PT)
        pen.text((c2 + 3, yy), pen.clip(str(ds), x1 - c2 - 5), MIN_PT)

    notes = fitz.Rect(x0, y, x1, yb)
    if f['source']:                                        # source, foot of notes
        sr = fitz.Rect(x0 + 3, yb - 26, x1 - 3, yb - 1)
        pen.fit(sr, f['source'], MIN_PT)
        notes.y1 = sr.y0
    pen.label(notes, f['notes_title'])
    notes = fitz.Rect(notes.x0 + 3, notes.y0 + 14, notes.x1 - 3, notes.y1)
    return dict(page=page, draw=fitz.Rect(DRAW), notes=notes, pen=pen)


def notes_block(page_or_sheet, rect, sections, size=MIN_PT):
    """Write [(heading or None, [paragraph, ...]), ...] into rect at `size`
    (>= 8 pt).  Returns the y where the text ended."""
    sh = page_or_sheet if isinstance(page_or_sheet, dict) else None
    pen = sh['pen'] if sh else _Pen(page_or_sheet)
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
    """Fit an SVG drawing (its own width / height) into rect, uniformly
    scaled; text that would print under min_pt is enlarged to min_pt.
    Returns the scale factor."""
    w = float(re.search(r'<svg[^>]*\bwidth="([\d.]+)', svg).group(1))
    h = float(re.search(r'<svg[^>]*\bheight="([\d.]+)', svg).group(1))
    k = min(rect.width / w, rect.height / h)
    floor = min_pt / k + 1e-3
    svg = re.sub(r'font-size="([\d.]+)"',
                 lambda mm: f'font-size="{max(float(mm.group(1)), floor):.3f}"', svg)
    src = fitz.open('pdf', fitz.open('svg', svg.encode('utf-8')).convert_to_pdf())
    pw, ph = w * k, h * k
    x0 = rect.x0 + (rect.width - pw) / 2
    y0 = rect.y0 + (rect.height - ph) / 2 if align == 'center' else rect.y0
    page.show_pdf_page(fitz.Rect(x0, y0, x0 + pw, y0 + ph), src, 0)
    return k


def min_font_pt(path_or_doc):
    """Smallest text size, in points as printed, over every page."""
    doc = fitz.open(path_or_doc) if isinstance(path_or_doc, str) else path_or_doc
    sizes = [s['size'] for pg in doc for b in pg.get_text('dict')['blocks']
             for ln in b.get('lines', ()) for s in ln['spans'] if s['text'].strip()]
    return min(sizes) if sizes else None


def write_template(path):
    """The blank format, with placeholder fields."""
    doc = fitz.open()
    sh = new_sheet(doc, dict(
        sheet_title='SHEET TITLE', sheet_sub='subtitle / view', sheet_no='X-000',
        sheet_of='1 OF 1', date='YYYY-MM-DD', drawn='initials', checked='initials',
        file='cmu/gen_*.py', source='Source: IFP 11.29.2026 + changeNotes.',
        revisions=[('A', 'YYYY-MM-DD', 'Description of the revision')]))
    pen = sh['pen']
    d = sh['draw']
    pen.text((d.x0 + d.width / 2, d.y0 + d.height / 2), 'DRAWING AREA', 12,
             align='center')
    pen.text((d.x0 + d.width / 2, d.y0 + d.height / 2 + 16),
             f'{d.width / 72:.2f}" x {d.height / 72:.2f}"', 9, align='center')
    notes_block(sh, sh['notes'], [
        ('LEGEND', ['Legend, key and notes for the drawing go here, 8 pt '
                    'minimum.']),
        ('NOTES', ['North arrow and scale bar go in the drawing area.'])])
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
    """The rooms-dimension plan on the standard sheet (a worked example)."""
    import datetime
    import design
    import gen_cmu
    v = gen_cmu.Svg(m)
    gen_cmu.draw_plan_body(v, m, 1, clean=True)
    doc = fitz.open()
    sh = new_sheet(doc, dict(
        sheet_title='CMU PLAN: ROOM DIMENSIONS', sheet_sub='Block layout, course 1',
        sheet_no='A-101', sheet_of='1 OF 1', date=datetime.date.today().isoformat(),
        scale='SEE SCALE BAR',
        drawn='MangoCats', file='cmu/titleblock.py',
        source='Source: IFP 11.29.2026 A100 / A200 + changeNotes. Generated from '
               'cmu/design.py.',
        revisions=[('A', datetime.date.today().isoformat(), 'Standard 11x17 sheet')]))
    page, pen = sh['page'], sh['pen']
    d = sh['draw']
    k = place_svg(page, body_svg(v.out[:v.deco_from]), fitz.Rect(d.x0 + 6, d.y0 + 6,
                                                                 d.x1 - 6, d.y1 - 6))
    ratio = 72 / (gen_cmu.S * k)          # plan inches per printed inch
    ft = 12 * gen_cmu.S * k                # printed pt per foot
    # north arrow + 5' graphic scale, bottom left of the drawing area
    x, y = d.x0 + 12, d.y1 - 12
    page.draw_polyline([(x, y - 18), (x + 6, y - 40), (x + 12, y - 18), (x + 6, y - 23),
                        (x, y - 18)], color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18, y - 26), 'PLAN N', 9, 'tbb')
    for i in range(5):
        page.draw_rect(fitz.Rect(x + i * ft, y - 4, x + (i + 1) * ft, y),
                       color=BLACK, fill=BLACK if i % 2 == 0 else None, width=0.5)
    for i in (0, 5):
        pen.text((x + i * ft, y - 7), f"{i}'", MIN_PT, align='center')
    pen.text((x + 5 * ft + 8, y), f'1:{ratio:.0f}', MIN_PT)
    legend = [f'{nm}: {desc}' for nm, desc in (
        ('grey', 'full block 8x8x16'), ('light blue', 'half block 8x8x8'),
        ('tan', 'cast-in-place concrete'), ('pink', 'insulation 1.5"'),
        ('dark grey', 'stucco 0.5"'))]
    notes_block(sh, sh['notes'], [
        ('LEGEND', legend + ['Green: clear room dimensions, block face / '
                             'partition face to face (doorways counted as wall).']),
        ('FLOOR AREA', [f'925.5 SF total, to outside of stucco.',
                        '901.8 SF to the exterior block face.',
                        '808.5 SF inside the block face.']),
        ('NOTES', ['Plan north is sheet up, not true north.',
                   'Text under 8 pt at this scale is set to 8 pt.'])])
    doc.save(path)
    return path


def write(m):
    """gen_cmu.py hook: the blank format and the rooms-plan example."""
    out = os.path.join(HERE, 'out')
    for p in (write_template(os.path.join(out, 'cmu_sheet_template_11x17.pdf')),
              write_rooms_example(m, os.path.join(out, 'cmu_rooms_11x17.pdf'))):
        assert min_font_pt(p) >= MIN_PT - 1e-6, (p, min_font_pt(p))
