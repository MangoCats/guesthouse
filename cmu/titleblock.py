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
import math
import os
import re
import subprocess

import fitz
from svgdash import undash  # noqa: E402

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

DRAWN_BY = 'Claude Opus 5.5'     # DRAWN credit on every sheet
PLAN_K = 72 / 36                 # plan sheets at 1:36: page pt per real inch
PLAN_SCALE = '1:36 on ANSI C'
DEFAULTS = dict(
    company='MangoCats',
    project=['CMU ADU PDQ', '11910 Hood Landing Rd.'],
    sheet_title='SHEET TITLE', sheet_sub='', sheet_no='X-000', sheet_of='',
    scale='AS NOTED', date='', drawn=DRAWN_BY, checked='', version='', file='',
    source='', revisions=[], notes_title='NOTES',
)


def rgb(h):
    h = h.lstrip('#')
    return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))


def git_version():
    try:
        return subprocess.run(['git', 'describe', '--always', '--dirty=+'], cwd=HERE,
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
    for the strip's free notes area).  Returns dict(page, draw, pen,
    overflow): the drawing area, a pen for it (sizes in 11x17 print
    points) and the notes that did not fit in the strip."""
    f = dict(DEFAULTS, **(fields or {}))
    if not f['version']:
        f['version'] = git_version()
    page = doc.new_page(width=PAGE_W, height=PAGE_H)
    _Pen(page, U).rect(FRAME, 1.6)                         # bold border
    sdoc = fitz.open()
    spage = sdoc.new_page(width=STRIP_W / U, height=STRIP.height / U)
    overflow = _strip(_Pen(spage), f, notes)
    page.show_pdf_page(STRIP, sdoc, 0)
    return dict(page=page, draw=fitz.Rect(DRAW), pen=_Pen(page, U), overflow=overflow)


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
    sr = fitz.Rect(half + 3, r.y0 + 16, x1 - 3, r.y1)
    # largest size <= 14 at which no word has to break (e.g. 'Supplement 1')
    big = min(14.0, *((sr.width - 4) / pen.width(w_, 'tbb', 1.0)
                      for w_ in f['sheet_of'].split()))
    if big < 14:
        sr.y0 -= 6
    pen.fit(sr, f['sheet_of'], max(MIN_PT, big), 'tbb', align=1)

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
    return notes_block(pen, fitz.Rect(notes_r.x0 + 3, notes_r.y0 + 14, notes_r.x1 - 3,
                                      notes_r.y1), notes)


def notes_block(pen, rect, sections, size=MIN_PT, cols=1, gap=12.0, out=None):
    """Write [(heading or None, [paragraph, ...]), ...] into rect at `size`
    (8 pt or more as printed on 11x17; the pen's u scales it to the page),
    flowing down `cols` columns.  Returns the sections, or the tails of
    sections, that did not fit (a continued section keeps its heading)."""
    u = pen.u
    sz = size * u                                  # page points
    lead = sz * 1.22
    cw = (rect.width - gap * u * (cols - 1)) / cols
    col, y = 0, rect.y0

    def wrap_(p):
        out, line = [], ''
        for w in p.split():
            t = (line + ' ' + w).strip()
            if pen.width(t, 'tb', sz) > cw and line:
                out.append(line)
                line = w
            else:
                line = t
        return out + ([line] if line else [])

    def room(h):
        nonlocal col, y
        if y + h <= rect.y1:
            return True
        if col + 1 < cols:
            col, y = col + 1, rect.y0
            return y + h <= rect.y1
        return False

    for i, (head, paras) in enumerate(sections):
        hh = (sz + 2 * u + 3 * u) if head else 0.0
        first = (wrap_(paras[0]) if isinstance(paras[0], str) else ['', ''])\
            if paras else []
        # the heading keeps company with what its first paragraph needs: all of
        # it if short (<= 4 lines, never split), else its first 2 lines
        need = len(first) if len(first) <= 4 else 2
        if not room(hh + lead * need):
            return [(head, list(paras))] + list(sections[i + 1:])
        x = rect.x0 + col * (cw + gap * u)
        if head:
            y += sz + 2 * u
            pen.text((x, y), head, size + 1, 'tbb')
            y += 3 * u
        for j, p in enumerate(paras):
            if not isinstance(p, str):             # ('table', cols, rows)
                th = (len(p[2]) + 1) * sz * 1.5
                if not room(th):
                    return [(head, list(paras[j:]))] + list(sections[i + 1:])
                x = rect.x0 + col * (cw + gap * u)
                table_block(pen, x, y + 2 * u, None, p[1], p[2], size)
                y += th + 6 * u
                continue
            lines = wrap_(p)
            # short paragraphs (<= 4 lines) stay whole; longer ones may split
            # after their first 2 lines
            if not room(lead * (len(lines) if len(lines) <= 4 else 2)):
                return [(head, list(paras[j:]))] + list(sections[i + 1:])
            x = rect.x0 + col * (cw + gap * u)
            for k, ln in enumerate(lines):
                if not room(lead):              # the rest of this paragraph goes on
                    rest = [' '.join(lines[k:])] + list(paras[j + 1:])
                    return [(head, rest)] + list(sections[i + 1:])
                x = rect.x0 + col * (cw + gap * u)
                y += lead
                pen.text((x, y), ln, size)
            y += 2 * u
        y += 4 * u
    if out is not None:
        out.update(y=y, col=col)
    return []


def table_block(pen, x, y, head, cols, rows, size=MIN_PT, width=None, spacing=1.5):
    """A ruled table at (x, y) (top left, page points): bold `head` above,
    a bold header row, one row per entry; column widths fit the widest
    cell (or are stretched to `width`).  Returns (width, height)."""
    u = pen.u
    sz = size * u
    pad = 4 * u
    lead = sz * spacing
    ws = [max(pen.width(str(r[i]), 'tbb' if r is cols else 'tb', sz)
              for r in [cols] + list(rows)) + 2 * pad for i in range(len(cols))]
    if width and width > sum(ws):
        extra = (width - sum(ws)) / len(ws)
        ws = [w + extra for w in ws]
    W = sum(ws)
    yy = y
    if head:
        yy += sz + 2 * u
        pen.text((x, yy), head, size + 1, 'tbb')
        yy += 4 * u
    top = yy
    for j, r in enumerate([cols] + list(rows)):
        xx = x
        for i, c in enumerate(r):
            pen.text((xx + pad, yy + lead - (lead - sz) / 2 - 1.5 * u), str(c), size,
                     'tbb' if j == 0 else 'tb')
            xx += ws[i]
        yy += lead
        pen.line((x, yy), (x + W, yy), 0.8 if j == 0 else 0.4)
    pen.line((x, top), (x + W, top), 0.8)
    xx = x
    for w in [0] + ws:
        xx += w
        pen.line((xx, top), (xx, yy), 0.4)
    return W, yy - y


def svg_links(svg):
    """Links drawn into an SVG (gen_furnish.draw_fixture's empty "fixlink"
    groups): [(url, Rect in the SVG's own units)]."""
    t = re.search(r'translate\((-?[\d.]+),(-?[\d.]+)\)', svg)
    dx, dy = (float(t.group(1)), float(t.group(2))) if t else (0.0, 0.0)
    return [(u, fitz.Rect(*map(float, b.split(','))) + (dx, dy, dx, dy))
            for u, b in re.findall(r'class="fixlink" data-url="([^"]+)" data-box="([^"]+)"', svg)]


def add_links(page, links, r, k, origin=(0.0, 0.0)):
    """Clickable areas on the page for svg_links of a drawing placed in r at
    scale k, its point `origin` at r's top left; none outside r."""
    for url, b in links:
        q = fitz.Rect(r.x0 + (b.x0 - origin[0]) * k, r.y0 + (b.y0 - origin[1]) * k,
                      r.x0 + (b.x1 - origin[0]) * k, r.y0 + (b.y1 - origin[1]) * k) & r
        if not q.is_empty:
            page.insert_link({'kind': fitz.LINK_URI, 'from': q, 'uri': url})


def place_svg(page, svg, rect, min_pt=MIN_PT, align='center', k=None, out=None,
              halign='center'):
    """Place an SVG drawing (its own width / height) in rect on the ANSI C
    page, uniformly scaled: by k (page pt per SVG unit) when given, else to
    fit.  Centred across; vertically centred, or at the top (align='top').
    Text that would print under min_pt on 11x17 is enlarged to min_pt.
    Returns k; `out` (a dict) receives the placed rect."""
    w = float(re.search(r'<svg[^>]*\bwidth="([\d.]+)', svg).group(1))
    h = float(re.search(r'<svg[^>]*\bheight="([\d.]+)', svg).group(1))
    if k is None:
        k = min(rect.width / w, rect.height / h)
    floor = min_pt * U / k + 1e-3
    svg = re.sub(r'font-size="([\d.]+)"',
                 lambda mm: f'font-size="{max(float(mm.group(1)), floor):.3f}"', svg)
    src = fitz.open('pdf', fitz.open('svg', undash(svg).encode('utf-8')).convert_to_pdf())
    pw, ph = w * k, h * k
    x0 = rect.x0 if halign == 'left' else rect.x0 + (rect.width - pw) / 2
    y0 = rect.y0 + (rect.height - ph) / 2 if align == 'center' else rect.y0
    r = fitz.Rect(x0, y0, x0 + pw, y0 + ph)
    page.show_pdf_page(r, src, 0)
    add_links(page, svg_links(svg), r, k)
    if out is not None:
        out['rect'] = r
    return k


def scale_bar(pen, x, y, k, feet=10):
    """Graphic scale bar, left end at (x, y) (its baseline): `feet` one-foot
    cells for k page pt per real inch, 0' and end labels above.  No ratio
    label: the SCALE block in the title strip gives it."""
    page, u = pen.page, pen.u
    ft = 12 * k
    step = 1 if feet <= 5 else 2
    n = feet // step
    for i in range(n):
        page.draw_rect(fitz.Rect(x + i * ft * step, y - 4 * u, x + (i + 1) * ft * step, y),
                       color=BLACK, fill=BLACK if i % 2 == 0 else None, width=0.5 * u)
    for i in (0, n):
        pen.text((x + i * ft * step, y - 7 * u), f"{i * step}'", MIN_PT, align='center')


def scale_text(k):
    """'1:N on ANSI C, 1:M on 11x17' for k page pt per real inch."""
    r = 72 / k
    return f'1:{r:.0f} on ANSI C, 1:{r * U:.0f} on 11x17'


def save(doc, path):
    """Save with the embedded fonts subset to the glyphs used (Verdana and
    Comic Sans whole are ~1.5 MB a sheet)."""
    try:
        doc.subset_fonts()
    except Exception:                      # (fontTools missing: save whole)
        pass
    doc.save(path, garbage=3, deflate=True)
    return path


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
    return save(doc, path)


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


# X-4 room labels clear of the fixtures and the circle: (x, y, heading, px)
X4_LABEL_AT = {'HALF BATH': (174, 101.5, 0.0, 18), 'MASTER BATH': (279, 37, -60.0, 14)}


def write_clearance_sheet(m, doc, sheet_of='Reference'):
    """Append X-4: A-101 with the appliances and fixtures of the E-101 base,
    the room dimensions at 25% opacity and the 5'-0" clearance circle in the
    shower (design.MB_TURNING_CIRCLE) and the 3'-0" one in the half bath
    (design.HB_CLEAR_CIRCLE)."""
    import design
    import gen_furnish as gf
    import gen_sheets as gs

    def fixtures(v):
        for fx in sorted(design.FIXTURES, key=gf.fixture_order):
            if fx['kind'] in gs.BASE_FIX:
                gf.draw_fixture(v, m, fx)
    from gen_cmu import fixture_front, temp_circles
    (_l, c, rad), = temp_circles(m, design.HB_CLEAR_CIRCLE)
    a, b = (fixture_front(m, p) for p in design.HB_CLEAR_CIRCLE[0]['between'])
    gap = ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2) ** 0.5 / 2 - rad
    into = c[1] + rad - (design.KIT_Y - design.T6 / 2)
    s0, s1 = next(o['s'] for o in gs.door_openings(m) if o['mark'] == 'D5')
    half = (rad ** 2 - (rad - into) ** 2) ** 0.5     # where it crosses the wall face
    assert gap > 0 and into > 0 and s0 + design.W_IN < c[0] - half and \
        c[0] + half < s1 + design.W_IN, (gap, into)
    return write_rooms_sheet(
        m, doc, sheet_of, sheet_no='X-4', fixtures=fixtures,
        label_at=X4_LABEL_AT, title='CMU PLAN: BATH CLEARANCES',
        sub='A-101 with the 5\'-0" and 3\'-0" circles', dim_opacity=0.25,
        circles=design.MB_TURNING_CIRCLE + design.HB_CLEAR_CIRCLE,
        extra_notes=['Reference: not a numbered sheet of the set. Room dimensions, '
                     'faded here, are on A-101.',
                     'The 5\'-0" circle touches the W block wall and the E frame wall. It '
                     'passes the shower edge (no curb) and clears the lav.',
                     f'The 3\'-0" circle is midway between the half bath toilet and sink, '
                     f'{gs.fin(gap)} clear of each. Its N edge is {gs.fin(into)} inside the D5 '
                     'doorway (A-104); the door swings away, into the kitchen.'])


def write_rooms_sheet(m, doc, sheet_of='1 OF 1', sheet_no='A-101',
                      title='CMU PLAN: ROOM DIMENSIONS',
                      sub='Block layout, course 1', dim_opacity=1.0, circles=None,
                      extra_notes=(), fixtures=None, label_at=None):
    """Append A-101, the rooms-dimension plan, on the standard ANSI C sheet
    (also X-4, write_clearance_sheet)."""
    import datetime
    import design
    import gen_cmu
    v = gen_cmu.Svg(m)
    gen_cmu.draw_plan_body(v, m, 1, clean=True, dim_opacity=dim_opacity,
                           circles=circles, fixtures=fixtures,
                           label_at=label_at)
    if not extra_notes:                               # A-101, not X-4
        gen_cmu.draw_pavers(v, m)
    legend = [f'{nm}: {desc}' for nm, desc in (
        ('grey', 'full block 8x8x16 (actual 7-5/8 x 7-5/8 x 15-5/8)'), ('light blue', 'half block 8x8x8'),
        ('tan', 'cast-in-place concrete'), ('pink', 'insulation 1.5"'),
        ('dark grey', 'stucco 0.5"'))]
    sh = new_sheet(doc, dict(
        sheet_title=title, sheet_sub=sub,
        sheet_no=sheet_no, sheet_of=sheet_of, date=datetime.date.today().isoformat(),
        scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu/titleblock.py',
        source='Source: IFP 11.29.2026 A100 / A200 + changeNotes. Generated from '
               'cmu/design.py.',
        revisions=[('A', datetime.date.today().isoformat(), 'Standard 11x17 sheet'),
                   ('B', datetime.date.today().isoformat(), 'ANSI C sheet')]),
        notes=[
            ('LEGEND', legend + ['Green: clear room dimensions, '
                                 'finish face to finish face: skim coat on block, plywood on '
                                 'studs (doorways counted as wall).']),
            ('FLOOR AREA', [f'{m.outline_area(-design.INSUL_T - design.STUCCO_T) / 144:.1f} SF '
                            'total, to outside of stucco.',
                            f'{m.outline_area(0) / 144:.1f} SF to the exterior block face.',
                            f'{m.outline_area(m.t) / 144:.1f} SF inside the block face.']),
            ('NOTES', [*extra_notes, 'Plan north is sheet up, not true north.',
                       *([] if extra_notes else [            # A-101 only
                           'Door openings and positions: A-104. Pavers: C-101, A-301.',
                           'Block: 8" module, actual 7-5/8" x 7-5/8" x 15-5/8" units '
                           'with 3/8" joints; block-jambed masonry openings are '
                           'nominal + 3/8" (cmu_report.md).']),
                       'ANSI C sheet; prints on 11x17 at 64.7%: use the scale bar.',
                       'Text under 8 pt printed on 11x17 is set to 8 pt.'])])
    assert not sh['overflow'], (sheet_no, sh['overflow'])
    page, pen = sh['page'], sh['pen']
    d = sh['draw']
    g = 6 * U
    k = place_svg(page, body_svg(v.out[:v.deco_from]),
                  fitz.Rect(d.x0 + g, d.y0 + g, d.x1 - g, d.y1 - g),
                  k=PLAN_K / gen_cmu.S)
    # north arrow + 10' graphic scale, bottom left of the drawing area
    x, y = d.x0 + 12 * U, d.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    scale_bar(pen, x, y, gen_cmu.S * k, 10)
    if sh['overflow']:              # strip full: the rest along the bottom
        rest = notes_block(pen, fitz.Rect(d.x0 + 200 * U, d.y1 - 40 * U, d.x1 - g,
                                          d.y1 - g), sh['overflow'], cols=2)
        assert not rest, rest
    return doc


def _place_plan_centred(sh, v, k, rect=None):
    """Place a plan body (v.out up to its decorations) at scale k, centred on
    its inked extent in rect (default: the drawing area); the plan N arrow
    and scale bar at the bottom left.  Returns the placed rectangle."""
    import gen_cmu
    import gen_sheets as gs
    page, pen, d = sh['page'], sh['pen'], sh['draw']
    g = 6 * U
    rect = rect or fitz.Rect(d.x0 + g, d.y0 + g, d.x1 - g, d.y1 - g)
    src = gs._src_page(body_svg(v.out[:v.deco_from]), k)
    ink = gs.ink_box(src[0])
    assert ink.width * k <= rect.width + 0.5 and ink.height * k <= rect.height + 0.5, \
        (sh['page'].number, ink.width * k, rect.width, ink.height * k, rect.height)
    r = gs.place_ink(page, src, ink, k, rect)
    x, y = d.x0 + 12 * U, d.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    scale_bar(pen, x, y, gen_cmu.S * k, 10)
    return r


def _course2_body(m, footing):
    import gen_cmu
    v = gen_cmu.Svg(m)
    gen_cmu.draw_plan_body(v, m, 2, clean=True, rooms=False, roof=False,
                           footing=footing, erv=False, op_labels=False,
                           footing_dims=footing, lintel_tags=False, item_text=False,
                           partition_opacity=0.25,
                           drop_items=('W1 counter',))
    return v


def _base_legend(m):
    return [('grey', 'full block 8x8x16 (actual 7-5/8 x 7-5/8 x 15-5/8)'),
            ('light blue', 'half block 8x8x8'),
            ('tan', 'cast-in-place concrete'), ('pink', 'insulation 1.5"'),
            ('dark grey', 'stucco 0.5"')]


def write_course2_sheet(m, doc, sheet_of='1 OF 1'):
    """Append A-102, the masonry plan: course 2 block layout (no room labels
    / dimensions, ERV, door / window text, roof edge or footing: the footing
    is on S-101)."""
    import datetime
    import design
    import gen_cmu
    v = _course2_body(m, footing=False)
    legend = [f'{nm}: {desc}' for nm, desc in _base_legend(m) + [
        ('dashed blue box', 'precast lintel (overhead)'),
        ('faint', 'partitions (reference)')]]
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='MASONRY PLAN: COURSE 2', sheet_sub='Block layout, course 2',
        sheet_no='A-102', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu/titleblock.py',
        source='Source: IFP 11.29.2026 A100 / A200 + changeNotes.',
        revisions=[('A', today, 'ANSI C sheet')]),
        notes=[
            ('LEGEND', legend),
            ('COURSE 2', [
                'Even courses: a run STARTING at a corner passes through '
                f'(reversed at {", ".join(c.id for c in design.CHAIN if getattr(c, "flip", False))}). '
                'Wall labels give each run\'s block count.',
                'Head joints 3/8" on the 8" module throughout; S and NT keep their '
                'nominal block counts, every joint exactly 3/8" (cmu_report.md). '
                'Foundation: S-101.']),
            ('NOTES', ['Plan north is sheet up, not true north.',
                       'ANSI C sheet; prints on 11x17 at 64.7%: use the scale bar.'])])
    assert not sh['overflow'], sh['overflow']
    _place_plan_centred(sh, v, PLAN_K / gen_cmu.S)
    return doc


def layout_points(m):
    """S-101 building layout table: the exterior block-face key points (the
    K-numbers of out/cmu_points.csv), E / N in plan inches from K19 (office
    SW block corner).  Corners carry their interior angle, arc centres their
    radius.  The CIP leg joints (J:) are left out.  Returns [(K, kid, (E, N), note, label_dir)]."""
    import math
    import gen_cmu
    from cmu_model import Arc, Corner
    kp = gen_cmu.stake_points(m)
    org = next(p for kid, _, p, _, _ in kp if kid == 'C_SW')
    chain = m.chain
    idx = {e.id: i for i, e in enumerate(chain)}

    def unit(a, b):
        L = math.hypot(b[0] - a[0], b[1] - a[1])
        return ((b[0] - a[0]) / L, (b[1] - a[1]) / L)
    rows = []
    for i, (kid, desc, p, r, _) in enumerate(kp):
        if kid.startswith('J:'):      # CIP legs: on the plan
            continue
        q = (p[0] - org[0], p[1] - org[1])
        if kid.startswith('C:'):
            rows.append((f'K{i + 1}', kid, q, f'{kid[2:]} ctr, R {gen_cmu.fmt_fi(r)}', None))
            continue
        if kid.startswith('C_'):
            j = idx[kid]
            a, b = chain[j - 1], chain[(j + 1) % len(chain)]
            ua, ub = m.geo[a.id]['u'], m.geo[b.id]['u']
            cr = ua[0] * ub[1] - ua[1] * ub[0]
            ang = 180 + math.degrees(math.atan2(cr, ua[0] * ub[0] + ua[1] * ub[1]))
            d = (ub[0] - ua[0], ub[1] - ua[1])
            sg = 1 if cr < 0 else -1                       # right turn: convex
            L = math.hypot(*d)
            rows.append((f'K{i + 1}', kid, q, f'{ang:.2f}\u00b0',
                         (sg * d[0] / L, sg * d[1] / L)))
            continue
        # tangent point: label square in from the wall ahead
        nxt = kid.split(':')[1].split('/')[1]
        n = m.geo[nxt]['n'] if 'n' in m.geo[nxt] else None
        if n is None:                                      # an arc ahead
            prv = kid.split(':')[1].split('/')[0]
            n = m.geo[prv]['n']
        rows.append((f'K{i + 1}', kid, q, 'tangent', n))
    return rows


def _layout_marks(v, rows):
    """Red K-number marks at the layout points, spliced into the plan body
    (before its north arrow / scale bar)."""
    import gen_cmu
    head, tail = v.out[:v.deco_from], v.out[v.deco_from:]
    v.out = head
    for k, kid, q, _, dr in rows:
        if dr is None:
            continue
        v.add(f'<circle cx="{v.X(q[0]):.1f}" cy="{v.Y(q[1]):.1f}" r="2.4" '
              f'fill="#fff" stroke="#c00" stroke-width="1"/>')
        off = 22 if kid.startswith('C_') else 16
        v.text((q[0] + dr[0] * off, q[1] + dr[1] * off), k, size=9, fill='#c00',
               weight='bold', dy=3)
    v.deco_from = len(v.out)
    v.out += tail


def write_foundation_sheet(m, doc, sheet_of='1 OF 1'):
    """Append S-101, the foundation plan: monolithic slab with a thickened edge (dashed,
    typical width, overall), the interior bearing-wall thickened slab, over
    the course 2 block layout.  Structural: for the EOR to complete and seal."""
    import datetime
    import design
    import gen_cmu
    from cmu_model import fmt_in
    v = _course2_body(m, footing=True)
    rows = layout_points(m)
    _layout_marks(v, rows)
    import gen_sheets as gs
    tail = v.out[v.deco_from:]                    # the MB sink drain, for the EOR
    del v.out[v.deco_from:]
    gs.callout(v, gs.eor_mark(v, m, 1.0), (268, 50), 'EOR TO APPROVE:\nsink drain at the\n'
               'slab edge (P-102)', gs.C_EOR)
    inv = gs.dwv_facts(m)['inv_out']              # the 3" building drain, S wall
    gs.callout(v, (gs.DWV_MAIN_X, design.EDGE_W / 2), (34, 66),
               f'EOR TO APPROVE: 3" drain\n~{inv:.0f}" below FF, through the\n{design.EDGE_D:g}" edge: '
               'deepen it here', gs.C_EOR)
    v.deco_from = len(v.out)
    v.out += tail
    x0, y0, x1, y1 = gen_cmu.footing_extents(m)
    legend = [f'{nm}: {desc}' for nm, desc in _base_legend(m) + [
        ('dashed', f'inside face of the thickened slab edge, {fmt_in(design.EDGE_W)} in from the '
         'exterior block face (its outside face)'),
        ('grey band', 'bearing-wall thickened slab'),
        ('faint', 'partitions (reference)')]]
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='FOUNDATION PLAN', sheet_sub='Monolithic slab, thickened edge',
        sheet_no='S-101', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu/titleblock.py',
        source='Source: IFP S100 notes + changeNotes. First pass for the EOR.',
        revisions=[('A', today, 'ANSI C sheet (from A-102)')]),
        notes=[
            ('LEGEND', legend),
            ('MONOLITHIC SLAB', [
                f'{gs.SLAB_T:g}" slab and a continuous {design.EDGE_W:g}" wide x '
                f'{design.EDGE_D:g}" deep thickened edge in one pour, under the CMU and '
                'the CIP corners, every return and the doors.',
                f'Outside to outside: {gen_cmu.fmt_fi(x1 - x0)} E-W, '
                f'{gen_cmu.fmt_fi(y1 - y0)} N-S. FF {design.FF_GRADE:g}" above grade. 1,500 psf presumptive. '
                'Dowels, bars: EOR.']),
            ('BEARING WALLS', [
                'P-KIT-S + P-LV-BR: LOAD-BEARING (roof mid-span), one line W wall '
                'to E wall.',
                f'Thickened slab {design.BEARING_FTG_W:g}" wide x {design.BEARING_FTG_D:g}" '
                'below the slab, 2-#5 cont., #5 L-bars into the slab edge; '
                '2x6 @ 16", double top plate, PT sill; headers (2-2x10 min.) at '
                'the laundry, half bath and bedroom doors. EOR to confirm.']),
            ('SLEEVES', [
                'Under / through the slab edge, before the pour: water 1" (S2, bath / closet wall), '
                'data 1-1/2" 12" E of it, feeder at P-LV-BR / E, 3" drain 2\'-0" E of '
                'the SW corner. EOR TO APPROVE: MB sink drain '
                '1-1/2" through the slab edge at BD, up inside the pedestal (P-102).',
                'Sleeves 2 sizes up, sealed; none through the thickened slab but the '
                'feeder sweep (EOR).']),
            ('LAYOUT', [
                'E / N from K19 (office SW block corner), north up; K9-K11 (S2) // '
                'the S property line (C-101). First pass: the EOR confirms sizes, '
                'reinforcing, connections and seals.']),
            ('EOR TO CONFIRM', [
                'Bearing, eccentric wall, uplift, flood elevation. Wet-season water '
                '21" provisional, 12" or less possible: borings govern.',
                'If this slab is not structurally sound, the EOR may propose '
                'another foundation.'])])
    import gen_sheets as gs
    d = sh['draw']
    pen = sh['pen']
    # building layout table, top left (two halves side by side)
    tx, ty = d.x0 + 8 * U, d.y0 + 8 * U
    fmt = gen_cmu.fmt_fi
    body = [(k, fmt(q[0]), fmt(q[1]), note) for k, _, q, note, _ in rows]
    half = (len(body) + 1) // 2
    cols = ('PT', 'E', 'N', 'ANGLE')
    w1, h1 = table_block(pen, tx, ty, 'BUILDING LAYOUT: EXTERIOR BLOCK FACE',
                         cols, body[:half])
    w2, h2 = table_block(pen, tx + w1 + 10 * U, ty, ' ', cols, body[half:])
    assert tx + w1 + 10 * U + w2 < d.x1 - 372 * U - 6 * U, 'layout table too wide'
    g = 6 * U
    ny = ty + max(h1, h2)
    pr = _place_plan_centred(sh, v, PLAN_K / gen_cmu.S,
                             rect=fitz.Rect(d.x0 + g, ny + 3 * U, d.x1 - g, d.y1 - 22 * U))
    gs.overflow_box(sh['pen'], sh, fitz.Rect(d.x1 - 372 * U, d.y0 + 8 * U,
                                             d.x1 - 8 * U, ny), cols=3)
    _slab_edge_detail(sh, pr)
    return doc


def _slab_edge_detail(sh, pr):
    """S-101: the monolithic slab's edge, a boxed 1:16 section with its key on
    the open living / kitchen floor, and the site preparation notes outside
    the E wall.  pr: the placed plan (page points)."""
    import design
    import gen_sheets as gs
    from cmu_model import fmt_in
    page, pen = sh['page'], sh['pen']
    w, dp, ff = design.EDGE_W, design.EDGE_D, design.FF_GRADE
    t, st = design.WALL_T, gs.SLAB_T
    xe, zg = 33.0, -ff                      # slab cut line; finished grade
    foam = zg + 6                           # foam + stucco stop 6" above grade
    det = gs.Det(16)
    det.rect(-9, -dp - 3, xe, zg, fill='#efe6d2', stroke='none')
    det.rect(0, zg, xe, -st, fill='#efe6d2', stroke='none')
    x2 = w                                  # inside face vertical: under-slab pipes run
                                            # 3" clear of it (P-101, P-102)
    det.poly([(0, 0), (xe, 0), (xe, -st), (x2, -st), (w, -dp), (0, -dp)],
             fill='#d8d8d8', sw=1.2)
    det.line([(xe, -st - 0.4), (x2 + 0.2, -st - 0.4), (w + 0.2, -dp - 0.4), (0, -dp - 0.4)],
             stroke='#3a6', sw=1.0, extra='stroke-dasharray="4 3"')
    det.line([(-9, zg), (0, zg)], sw=1.6)
    det.rect(0, 0, t, 8, fill='#cfcfcf')
    det.line([(0, 8), (0, 9)], sw=0.8)
    det.line([(t, 8), (t, 9)], sw=0.8)
    det.rect(-design.INSUL_T, foam, 0, 9, fill='#f6cdd6', sw=0.6)
    det.rect(-design.INSUL_T - design.STUCCO_T, foam, -design.INSUL_T, 9, fill='#777', sw=0.6)
    det.line([(t / 2, 9), (t / 2, -dp + 4), (t / 2 + 6, -dp + 4)], stroke='#c0392b', sw=2.0)
    for x in (3.5, w - 3.5):
        det.poly([(x + 0.45 * math.cos(math.pi * i / 6), -dp + 3.4 + 0.45 * math.sin(math.pi * i / 6))
                  for i in range(12)], fill='#c0392b', stroke='#c0392b')
    det.dim((0, -dp), (w, -dp), (0, -4.5), fmt_in(w))
    det.dim((xe, -dp), (xe, 0), (3.5, 0), fmt_in(dp))
    det.dim((-9, -dp), (-9, zg), (-2.5, 0), fmt_in(dp - ff))
    det.dim((-9, zg), (-9, 0), (-2.5, 0), fmt_in(ff))
    keys = [((x2 + 9, -st / 2), (x2 + 9, 4), f'{fmt_in(st)} slab, one pour with the edge'),
            ((w - 3.5, -dp + 3.4), (w - 2, -dp + 9), '(2) #5 continuous, bottom (EOR)'),
            ((t / 2, -5), (t / 2 + 6, -7), 'dowels to the grouted cells (EOR)'),
            ((x2 + 7, -st - 0.4), (x2 + 9, -st - 5), '10 mil vapor retarder'),
            ((-1, foam), (-5, foam + 6), 'foam + stucco stop 6" above grade')]
    for i, (p, q, _t) in enumerate(keys):
        det.line([p, q], stroke='#333', sw=0.6)
        det.poly([(q[0] + 1.9 * math.cos(math.pi * j / 8), q[1] + 1.9 * math.sin(math.pi * j / 8))
                  for j in range(16)], fill='#fff', stroke='#333', sw=0.8)
        det.text((q[0], q[1] - 0.95), str(i + 1), 8, anchor='middle', weight='bold')
    # the box: clear floor between the entry door swing and the bearing line
    x0, y0 = pr.x0 + EDGE_BOX[0], pr.y0 + EDGE_BOX[1]
    box = fitz.Rect(x0, y0, x0 + EDGE_BOX[2], y0 + EDGE_BOX[3])
    page.draw_rect(box, color=BLACK, fill=(1, 1, 1), width=1.0 * U)
    pen.text((box.x0 + 5 * U, box.y0 + 12 * U),
             'MONOLITHIC SLAB: THICKENED EDGE', 9, 'tbb')
    r = gs.place_det(sh, det, fitz.Rect(box.x0 + 5 * U, box.y0 + 15 * U, box.x1, box.y1 - 2 * U),
                     'SECTION, 1:16 on ANSI C', '', align='top', halign='left')
    rest = notes_block(pen, fitz.Rect(r.x1 + 6 * U, box.y0 + 20 * U, box.x1 - 4 * U, box.y1 - 2 * U),
                       [('KEY', [f'{i + 1}: {k[2]}' for i, k in enumerate(keys)])])
    assert not rest, rest
    x0, y0 = pr.x0 + PREP_BOX[0], pr.y0 + PREP_BOX[1]
    rest = notes_block(pen, fitz.Rect(x0, y0, x0 + PREP_BOX[2], y0 + PREP_BOX[3]), [
        ('SITE PREPARATION', [
            'Strip rooty topsoil under the slab and 3\' beyond; dig out large roots. '
            'Test holes set the depth.',
            'Proof-roll; refill with clean sand in 8" lifts, 95% modified Proctor, tested.',
            f'Edge {fmt_in(dp - ff)} below grade, on firm clean sand; check the trench '
            'for roots before the pour. Inside face vertical: form it if the sand '
            'will not stand.'])])
    assert not rest, rest


# where they go, page points from the placed plan's top left: x, y, w, h
EDGE_BOX = (113, 241, 405, 225)
PREP_BOX = (786, 60, 254, 230)


def bearing_faces(m):
    """The interior bearing line (P-KIT-S + P-LV-BR) as one polyline W -> E,
    and its north / south stud faces (plywood excluded: the studs bear)."""
    import design as d
    import gen_cmu
    by = {p.id: p for p in d.PARTITIONS}
    legs = []
    for pid in d.BEARING_WALLS:
        q = by[pid].pts
        legs += list(zip(q[:-1], q[1:]))
    line = [legs[0][0]]
    for (a, b), (c, e) in zip(legs, legs[1:]):
        line.append(gen_cmu._line_x(a, (b[0] - a[0], b[1] - a[1]), c,
                                    (e[0] - c[0], e[1] - c[1])))
    line.append(legs[-1][1])
    h = 5.5 / 2
    return line, gen_cmu.offset_pline(line, h), gen_cmu.offset_pline(line, -h)


def _ray_y(ring, x, y, up):
    """First crossing of the vertical ray from (x, y) (north if up) with the
    closed polygon ring; None if none."""
    best = None
    n = len(ring)
    for i in range(n):
        (x0, y0), (x1, y1) = ring[i], ring[(i + 1) % n]
        if (x0 - x) * (x1 - x) > 0 or x0 == x1:
            continue
        yy = y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        if (yy > y + 1e-6) if up else (yy < y - 1e-6):
            if best is None or abs(yy - y) < abs(best - y):
                best = yy
    return best


def roof_spans(m):
    """Clear spans of the roof panels (plan N-S), block inside face to the
    bearing line's stud faces: [('N' | 'S', x, y_from, y_to, length)], the
    longest each side first."""
    import gen_cmu
    line, nf, sf = bearing_faces(m)
    ring = gen_cmu.offset_outline(m, m.t)
    out = {'N': [], 'S': []}
    for side, face, up in (('N', nf, True), ('S', sf, False)):
        for (a, b) in zip(face[:-1], face[1:]):
            n = int(abs(b[0] - a[0]))
            for i in range(n + 1):
                x = a[0] + (b[0] - a[0]) * i / max(n, 1)
                y = a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0])
                yy = _ray_y(ring, x, y, up)
                if yy is not None:
                    out[side].append((side, x, y, yy, abs(yy - y)))
    return [max(out['N'], key=lambda r: r[4]), max(out['S'], key=lambda r: r[4])]


def notch_beam(m):
    """Plan centreline of the CIP beam over the notch (gen_cmu.notch_beam)."""
    import gen_cmu
    q = gen_cmu.notch_beam(m)
    y = (q['y0'] + q['y1']) / 2
    return (q['x0'], y), (q['x1'], y)


def write_roof_framing_sheet(m, doc, sheet_of='1 OF 1'):
    """Append S-201, roof framing: the SIP roof panels on the three bearing
    lines (N block wall + tie beam, the interior 2x6 bearing line, the S
    block walls + tie beam), the longest clear spans, the planned aluminum
    beam over the notch, and the panel specification.  Structural first pass
    for the EOR."""
    import datetime
    import design as d
    import gen_cmu
    from cmu_model import fmt_fi, fmt_in
    v = gen_cmu.Svg(m)
    gen_cmu.draw_plan_body(v, m, 1, clean=True, rooms=False, roof=False, footing=False,
                           op_labels=False, lintel_tags=False, run_labels=False,
                           arc_labels=False, one_fill='#cfcfcf', erv=False,
                           item_text=False, partition_opacity=0.25)
    cut = v.deco_from
    els = v.out[:cut]
    v.out = els
    ring = gen_cmu.roof_outline(m)
    v.pline(ring + [ring[0]], stroke='#000', sw=2.2)
    line, nf, sf = bearing_faces(m)
    v.pline(line, stroke='#c05a00', sw=6.0, extra='stroke-opacity="0.85"')
    C = '#1a5e9a'
    (b0, b1) = notch_beam(m)
    nb = gen_cmu.notch_beam(m)
    v.poly(nb['pts'], fill='#dbe7f3', stroke=C, sw=1.6, extra='stroke-dasharray="10 4"')
    v.text(((b0[0] + b1[0]) / 2, nb['y0'] - 12),
           f'CONCRETE BEAM {fmt_in(m.t)} x {fmt_in(d.NOTCH_BEAM['depth'], 2)} (EOR)', size=11,
           fill=C, weight='bold')
    v.text(((b0[0] + b1[0]) / 2, nb['y0'] - 22),
           f'{fmt_fi(nb["clear"])} clear, underside {fmt_fi(nb["z"])} AFF', size=9, fill=C)
    eb = gen_cmu.entry_beam(m)
    v.poly([(eb['x0'], eb['y0']), (eb['x1'], eb['y0']), (eb['x1'], eb['y1']), (eb['x0'], eb['y1'])],
           fill='#dbe7f3', stroke=C, sw=1.6, extra='stroke-dasharray="10 4"')
    xm = (eb['x0'] + eb['x1']) / 2
    depth = f'{fmt_in(eb["depth"][0], 2)}'
    for y_, t_, sz, wt in ((eb['y0'] - 8, f'CONCRETE BEAM {fmt_in(m.t)} x {depth} (EOR)', 11, 'bold'),
                           (eb['y0'] - 17, f'{fmt_fi(eb["clear"])} clear, underside '
                                           f'{fmt_fi(eb["z"])} AFF', 9, 'normal')):
        v.text((xm, y_), t_, size=sz, fill=C, weight=wt)
    spans = roof_spans(m)
    for side, x, y0_, y1_, L in spans:
        gen_cmu.dim_line(v, (x, y0_), (x, y1_), (0, 0),
                         f'{fmt_fi(L)} max. clear span ({side})', size=12, col=C)
    for x, y in ((90, 250), (300, 300), (60, 60), (330, 60)):
        v.pline([(x, y - 30), (x, y + 30)], stroke='#555', sw=1.2)
        for yy, sg in ((y + 30, -1), (y - 30, 1)):
            v.poly([(x, yy), (x - 4, yy + 8 * sg), (x + 4, yy + 8 * sg)], fill='#555',
                   stroke='none')
    for y_, t_ in ((306, 'BEARING: N block wall'), (299, '+ tie beam (high side)')):
        v.text((105, y_), t_, size=11, fill='#c05a00', weight='bold')   # W of the D1 swing
    v.text((120, 158), 'BEARING LINE: 2x6 P-KIT-S + P-LV-BR (S-101)', size=11,
           fill='#c05a00', weight='bold')
    v.text((20, -36), 'BEARING: S block walls + tie beam (low side)', size=11,
           fill='#c05a00', weight='bold', anchor='start')
    v.deco_from = len(v.out)
    nmax, smax = spans
    panel = [
        'Innova MgO / plywood SIP, 10-1/4": 12 mm MgO (interior) + 9-1/4" EPS II + '
        '1/2" CDX, FL 16979 (confirm); about R-38 / U-0.028: meets FBC-EC 9th Ed. '
        'CZ2 ceiling U-0.030.',
        f'Panels span plan N-S (2:12 monoslope, high N). Longest clear spans: '
        f'{fmt_fi(nmax[4])} N of the bearing line, {fmt_fi(smax[4])} S of it.',
        'No published span / spline tables: spans, spline type, fastening and '
        'deflection by Innova engineering + EOR.']
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='ROOF FRAMING', sheet_sub='SIP roof panels, bearing lines, spans',
        sheet_no='S-201', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu/titleblock.py',
        source='Source: Innova SIP data + changeNotes. First pass for the EOR.',
        revisions=[('A', today, 'Spec moved from A-103')]),
        notes=[
            ('ROOF PANEL', panel),
            ('BEARING + BEAM', [
                'Bearing: N block wall + tie beam; the 2x6 bearing line (S-101); S '
                'block walls + tie beam. Studs aligned under the splines.',
                f'Notch beam: CIP, {fmt_in(d.NOTCH_BEAM["depth"], 2)} deep at its S face, '
                'office S wall to the master bath wall; panels bear on it. Bars into '
                'the tie beams, uplift anchors: EOR.',
                'Entry beam: CIP tie beam carried on, WR to NB; panels bear on it, '
                f'{fmt_fi(eb["past"])} past it. Bars, uplift anchors: EOR.']),
            ('CONNECTIONS', [
                'Panel-to-tie-beam uplift straps / screws and the ledger at the '
                'bearing line per Innova + EOR for the ASCE 7-22 C&C pressures '
                '(G-001 wind data).',
                'MgO face: no NFPA 275 listing found; add 1/2" gypsum or obtain one '
                '(FBC-R R316.4).']),
            ('LEGEND', ['Heavy black: roof edge. Orange: bearing line. Blue dashed: '
                        'beams. Arrows: panel span.'])])
    assert not sh['overflow'], sh['overflow']
    _place_plan_centred(sh, v, PLAN_K / gen_cmu.S)
    return doc


def write_roof_sheet(m, doc, sheet_of='1 OF 1'):
    """Append A-103, the roof plan (gen_roof's plan body) on the standard
    ANSI C sheet; corners and roof notes in the title strip (the panel
    specification is on S-201)."""
    import datetime
    import math
    import design as d
    import gen_roof
    from cmu_model import fmt_fi
    from gen_cmu import roof_outline
    from gen_elev import roof_extremes
    ring = roof_outline(m)
    hi, lo = roof_extremes(m)
    ref = m.geo[d.STAKE_REF]['p']
    rows, eaves = [], []
    for rid, p, desc in gen_roof.corners(m):
        z = m.tie_top(p)
        rows.append((rid, fmt_fi(p[0] - ref[0]), fmt_fi(p[1] - ref[1]),
                     fmt_fi(z + d.ROOF_PANEL + d.ROOF_SEAM)))
        eaves.append(f'{rid} {desc.split(" eave")[0].replace(" / ", "/")}')
    A = gen_roof.poly_area(ring) / 144
    f = math.sqrt(1 + d.ROOF_SLOPE ** 2)
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='ROOF PLAN', sheet_sub='CMU ADU, view from above the roof',
        sheet_no='A-103', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu/gen_roof.py',
        source='Source: IFP 11.29.2026 A300 + changeNotes. Generated from '
               'cmu/design.py.',
        revisions=[('A', today, 'ANSI C sheet')]),
        notes=[
            ('ROOF', [f'{d.ROOF_SLOPE * 12:g}:12 monoslope, down to plan south; '
                      f'{A:.1f} SF plan, {A * f:.1f} SF on the slope.',
                      f'Panel {d.ROOF_PANEL:g}" (ROOF PANEL); standing-seam metal '
                      f'(~{d.ROOF_SEAM:g}" seams, drawn @ {gen_roof.SEAM_OC:g}" o.c.).',
                      f'Overhang {d.ROOF_OVERHANG:g}" past the stucco face; S edge '
                      'runs over to the BD eave line (roofs the notch); sharp eave '
                      'corners.',
                      f'High: {hi[2]}. Low: {lo[2]}.']),
            ('CORNERS', [f'dx, dy from {d.STAKE_REF}; ROOF: top of roof (seam) '
                         'from FF.',
                         ('table', ('', 'dx', 'dy', 'ROOF'), rows),
                         'Eaves meeting at each corner: ' + ', '.join(eaves) + '.']),
            ('LEGEND', ['Heavy black: roof edge; dashed grey: stucco face below; '
                        'green: dimensions. Plan north is sheet up. Use the scale bar '
                        '(prints on 11x17 at 64.7%).'])])
    page, pen = sh['page'], sh['pen']
    dr = sh['draw']
    g = 6 * U
    k = place_svg(page, body_svg(gen_roof.draw(m, body_only=True)),
                  fitz.Rect(dr.x0 + g, dr.y0 + g, dr.x1 - g, dr.y1 - 40 * U),
                  k=PLAN_K / gen_roof.K)
    x, y = dr.x0 + 12 * U, dr.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    kk = gen_roof.K * k
    scale_bar(pen, x, y, kk, 10)
    rest = notes_block(pen, fitz.Rect(dr.x1 - 160 * U, dr.y0 + 72 * U, dr.x1 - 24 * U,
                                      dr.y0 + 262 * U),
                       [('ROOF PANEL', ['10-1/4" Innova MgO / plywood SIP; specification, '
                                        'spans, bearing lines and the notch beam: S-201.'])])
    assert not rest, rest
    assert not sh['overflow'], sh['overflow']        # strip notes must all fit
    return doc


def write_furnished_sheet(m, doc, sheet_of='Supplement 1'):
    """Append the furnished plan (gen_furnish's body: appliances, fixtures,
    furniture, door swings) on the standard ANSI C sheet at 1:36."""
    import datetime
    import gen_cmu
    import gen_furnish
    v = gen_cmu.Svg(m)
    gen_furnish.draw_furnished_body(v, m, plain=True)
    deco, v.out = v.out[v.deco_from:], v.out[:v.deco_from]
    gen_furnish.draw_sightlines(v, m)
    v.deco_from = len(v.out)
    v.out += deco
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='CMU PLAN: FURNISHED', sheet_sub='Appliances, fixtures, doors',
        sheet_no='X-1', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu/gen_furnish.py',
        source='Source: FIXTURES and DOOR_SWINGS in cmu/design.py. '
               'Generated from it.',
        revisions=[('A', today, 'ANSI C sheet')]),
        notes=[('KEY', list(gen_furnish.KEY_LINES) + [
                   'blue / red: view into the bedroom through the bath door, from 1" '
                   'inside the S / N edge of the bath window']),
               ('DOORS', gen_furnish.doors_list(m)),
               ('FIXTURES', list(gen_furnish.FIXTURE_LINES)),
               ('NOTES', ['Supplement: not a numbered sheet of the set. Room '
                          'dimensions on A-101.',
                          'Plan north is sheet up, not true north. Use the scale bar '
                          '(prints on 11x17 at 64.7%).'])])
    page, pen = sh['page'], sh['pen']
    d = sh['draw']
    g = 6 * U
    k = place_svg(page, body_svg(v.out[:v.deco_from]),
                  fitz.Rect(d.x0 + g, d.y0 + g, d.x1 - g, d.y1 - g),
                  k=PLAN_K / gen_cmu.S)
    x, y = d.x0 + 12 * U, d.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    scale_bar(pen, x, y, gen_cmu.S * k, 10)
    if sh['overflow']:                  # strip full: the rest bottom right
        rest = notes_block(pen, fitz.Rect(d.x1 - 440 * U, d.y1 - 100 * U, d.x1 - g,
                                          d.y1 - g), sh['overflow'], cols=2)
        assert not rest, rest
    for words, fx in ((gen_furnish.SINK_LINK, gen_furnish.design.MB_SINK),
                      (gen_furnish.HB_SINK_LINK, gen_furnish.design.HB_SINK),
                      (gen_furnish.REF_LINK, gen_furnish.design.FRIDGE),
                      (gen_furnish.RANGE_LINK, gen_furnish.design.RANGE),
                      (gen_furnish.SST_LINK, gen_furnish.design.SST),
                      (gen_furnish.KSINK_LINK, gen_furnish.design.KSINK),
                      (gen_furnish.WH_LINK, gen_furnish.design.WH),
                      (gen_furnish.TOILET_LINK, gen_furnish.design.TOILET)):
        hits = page.search_for(words)                 # the note's words link too
        assert hits, words
        for q in hits:
            page.insert_link({'kind': fitz.LINK_URI, 'from': q, 'uri': fx['url']})
            page.draw_line(q.bl - (0, 1.5), q.br - (0, 1.5), color=(0.05, 0.25, 0.7), width=0.7)
    return sh


TAPE_SCALE = 60                  # X-2 stake outline at 1:60 on ANSI C


def write_tape_sheet(m, doc, sheet_of='Supplement 2'):
    """Append the corner-stake tape-distance table (gen_stakes) on the
    standard ANSI C sheet: the table fills the drawing area's width inside
    1/2" borders (top, left, right); the labelled stake outline is centred in
    the space below it at 1:60; stake descriptions in the title strip."""
    import datetime
    import math
    import design as d
    import gen_stakes
    from cmu_model import fmt_fi
    from gen_cmu import offset_outline
    env = d.INSUL_T + d.STUCCO_T
    stc = gen_stakes.stakes(m, -env)
    ids = [s[0] for s in d.CORNER_STAKES]
    desc = {s[0]: s[1] for s in d.CORNER_STAKES}
    nbr = {frozenset(pr) for pr in zip(ids, ids[1:] + ids[:1])}
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='CORNER STAKE TAPE DISTANCES', sheet_sub='Stucco face, corner to corner',
        sheet_no='X-2', sheet_of=sheet_of, date=today,
        scale=f'1:{TAPE_SCALE} on ANSI C',
        drawn=DRAWN_BY, file='cmu/gen_stakes.py',
        source='Stakes: CORNER_STAKES in cmu/design.py. Generated from it.',
        revisions=[('A', today, 'ANSI C sheet')]),
        notes=[('STAKES', [f'{sid}: {desc[sid]}' for sid in ids]),
               ('NOTES', ['Bold = adjacent corners (perimeter).',
                          'Each corner is the exact intersection of two extended '
                          f'stucco faces ({d.INSUL_T:g}" insulation + {d.STUCCO_T:g}" '
                          f'stucco = {env:g}" outside the block face).',
                          'Blue dashed: the extended faces, from the wall to the '
                          f'stake. Outline 1:{TAPE_SCALE} (scale bar); plan north up (sheet axes).',
                          'Field aid only. The permit layout is the S-101 table '
                          '(exterior block face, K-numbers).'])])
    page, pen = sh['page'], sh['pen']
    dr = sh['draw']
    B = 36.0                                         # 1/2" borders
    x0, y0 = dr.x0 + B, dr.y0 + B
    W = dr.width - 2 * B
    f = W / (50 + 72 * len(ids))                     # gen_stakes' proportions
    cw0, cw, rh = 50 * f, 72 * f, 27 * f
    blue, grey = (0.87, 0.90, 0.95), (0.93, 0.93, 0.93)
    sz_h, sz = 11 * f / U, 9.5 * f / U               # 11x17 print points

    def cell(x, y, w, fill, s, bold):
        page.draw_rect(fitz.Rect(x, y, x + w, y + rh), color=(0.33, 0.33, 0.33),
                       fill=fill, width=0.5 * U)
        size = sz_h if bold == 'h' else sz
        pen.text((x + w / 2, y + rh / 2 + size * U * 0.36), s, size,
                 'tbb' if bold else 'tb', align='center')
    cell(x0, y0, cw0, blue, '', 'h')
    for j, b in enumerate(ids):
        cell(x0 + cw0 + j * cw, y0, cw, blue, b, 'h')
    for i, a in enumerate(ids):
        yy = y0 + (i + 1) * rh
        cell(x0, yy, cw0, blue, a, 'h')
        for j, b in enumerate(ids):
            v = '-' if a == b else fmt_fi(math.dist(stc[a], stc[b]))
            cell(x0 + cw0 + j * cw, yy, cw, grey if a == b else None, v,
                 frozenset((a, b)) in nbr)
    # labelled outline, scaled to the space under the table
    ry0 = y0 + (len(ids) + 1) * rh + 30 * U
    ry1 = dr.y1 - B
    rx0, rx1 = x0, x0 + W
    outline = offset_outline(m, -env)
    pts = outline + list(stc.values())
    mnx, mxx = min(p[0] for p in pts), max(p[0] for p in pts)
    mny, mxy = min(p[1] for p in pts), max(p[1] for p in pts)
    pad = 30 * U                                     # room for the ST labels
    k = 72 / TAPE_SCALE                              # page pt per real inch
    assert k <= min((rx1 - rx0 - 2 * pad) / (mxx - mnx),
                    (ry1 - ry0 - 2 * pad) / (mxy - mny)), 'X-2 outline does not fit'
    ox = (rx0 + rx1) / 2 - (mnx + mxx) / 2 * k
    oy = (ry0 + ry1) / 2 + (mny + mxy) / 2 * k
    T = lambda p: fitz.Point(ox + p[0] * k, oy - p[1] * k)
    page.draw_polyline([T(p) for p in outline] + [T(outline[0])],
                       color=(0.25, 0.25, 0.25), fill=grey, width=0.8 * U)
    for sid, _, a_, b_ in d.CORNER_STAKES:
        for r in (a_, b_):
            q = gen_stakes.nearest_face_point(m, r, stc[sid], -env)
            if math.dist(q, stc[sid]) > 0.5:
                page.draw_line(T(q), T(stc[sid]), color=(0.12, 0.44, 0.82),
                               width=0.7 * U, dashes=f'[{3 * U:.1f} {2 * U:.1f}] 0')
    ccx, ccy = (mnx + mxx) / 2, (mny + mxy) / 2
    for sid in ids:
        c = T(stc[sid])
        page.draw_circle(c, 2.6 * U, color=(0.8, 0, 0), fill=(0.8, 0, 0))
        dx, dy = stc[sid][0] - ccx, stc[sid][1] - ccy
        dd = math.hypot(dx, dy) or 1
        pen.text((c.x + 16 * U * dx / dd, c.y - 16 * U * dy / dd + 4 * U), sid, 10,
                 'tbb', color=(0.8, 0, 0), align='center')
    scale_bar(pen, dr.x0 + 12 * U, dr.y1 - 12 * U, k, 10)
    return sh


SET_NAME = 'cmu_set_ansic.pdf'
_OLD = ('cmu_rooms_ansic.pdf', 'cmu_elevations_ansic.pdf',
        'cmu_elev_north_ansic.pdf', 'cmu_elev_south_ansic.pdf',
        'cmu_elev_east_ansic.pdf', 'cmu_elev_west_ansic.pdf')


def write_set(m, path):
    """All ANSI C drawing sheets as pages of one PDF, in sheet order
    (gen_sheets.SHEETS): G-001 cover, C-101 site plan, S-101 foundation,
    S-201 roof framing, A-101 rooms plan, A-102 course 2, A-103 roof plan, A-104 door plan,
    A-201 elevations (all four), A-202..A-205, A-301 wall section, A-401 enlarged baths, A-501
    shower, A-601 schedule, P-101 water supply, P-102 DWV, P-103 shower piping, M-101 ERV, M-102 mini-split, M-103 water heater ducts,
    E-101 power, E-102 lighting, E-103 alarms + data; then the reference sheets X-1 (furnished
    plan), X-2 (stake tape distances), X-3 (notch screen wall) and X-4 (A-101 with the
    bath clearance circles), outside
    the n OF N numbering."""
    import gen_elev
    import gen_hpwh
    import gen_sheets as gs
    import gen_site
    n = len(gs.SHEETS)
    of = lambda i: f'{i} OF {n}'
    doc = fitz.open()
    sheets = [gs.write_cover(m, doc, of(1)),
              gen_site.write_site_plan(m, doc, of(2))]
    write_foundation_sheet(m, doc, of(3))
    write_roof_framing_sheet(m, doc, of(4))
    write_rooms_sheet(m, doc, of(5))
    write_course2_sheet(m, doc, of(6))
    write_roof_sheet(m, doc, of(7))
    sheets.append(gs.write_doors(m, doc, of(8)))
    gen_elev.write_ansic(m, doc, lambda i: of(i + 9))
    import gen_section
    for i, w in enumerate((gen_section.write_wall_section, gs.write_grab_bars, gs.write_shower, gs.write_schedule,
                           gs.write_plumbing, gs.write_dwv, gs.write_shower_piping, gs.write_erv, gs.write_minisplit,
                           gen_hpwh.write_hpwh, gs.write_electrical, gs.write_lighting,
                           gs.write_alarms_data)):
        sheets.append(w(m, doc, of(14 + i)))
    for sh in sheets:                   # strip notes that did not fit were placed
        assert not sh['overflow'], sh['overflow']
    write_furnished_sheet(m, doc, 'Reference')     # not counted in n OF N
    write_tape_sheet(m, doc, 'Reference')
    import gen_notch
    ns = gen_notch.write_notch_screen(m, doc, 'Reference')
    assert not ns['overflow'], ns['overflow']
    write_clearance_sheet(m, doc, 'Reference')
    assert len(doc) == n + len(gs.SUPPLEMENTS)
    for pg, (no, _) in zip(doc, gs.SHEETS + gs.SUPPLEMENTS):
        assert no in pg.get_text().replace('\xad', '-'), (no, pg.number)
    return save(doc, path)


def write_blank(m):
    """gen_cmu.py --all hook: the blank sheet format."""
    p = write_template(os.path.join(HERE, 'out', 'cmu_sheet_template_ansic.pdf'))
    assert min_font_pt(p) >= MIN_PT - 1e-3, (p, min_font_pt(p))


def write(m):
    """gen_cmu.py hook: the ANSI C sheet set."""
    out = os.path.join(HERE, 'out')
    p = write_set(m, os.path.join(out, SET_NAME))
    assert min_font_pt(p) >= MIN_PT - 1e-3, (p, min_font_pt(p))
    for f in _OLD:                       # superseded by the set
        q = os.path.join(out, f)
        if os.path.exists(q):
            os.remove(q)
