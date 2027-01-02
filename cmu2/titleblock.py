"""Standard ANSI C (22 x 17 in) landscape sheet: a bold border and a
MangoCats title strip, for the CMU2 drawings (plans, elevations, roof,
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
    sh = new_sheet(doc, dict(sheet_title='CMU2 PLAN', sheet_no='C-101', ...),
                   notes=[('LEGEND', [...]), ...])
    k = place_svg(sh['page'], svg_text, sh['draw'])          # a drawing
    doc.save(path); assert min_font_pt(path) >= MIN_PT
"""
import functools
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

DRAWN_BY = 'Claude Opus 5.6'     # DRAWN credit on every sheet


SET_FILE = 'cmu2_set_ansic.pdf'     # the FILE box of every permit sheet


def source(end='First pass, not for construction.'):
    """The line at the foot of the notes (FILE names the script).  Only the rough floor
    plan came from the architect's drawings (unsigned, unsealed), so no
    sheet cites them as its source."""
    return end
# Every scale in the set can be read off a printed triangular scale: ratio -> its name.
ARCH_SCALES = {128: '3/32" = 1\'-0"', 96: '1/8" = 1\'-0"', 64: '3/16" = 1\'-0"', 48: '1/4" = 1\'-0"',
               32: '3/8" = 1\'-0"', 24: '1/2" = 1\'-0"', 16: '3/4" = 1\'-0"', 12: '1" = 1\'-0"',
               8: '1-1/2" = 1\'-0"', 4: '3" = 1\'-0"', 1: 'FULL SIZE'}     # architect's: buildings
MECH_SCALES = {n: f'1:{n}' for n in (2, 3, 5, 6)}                  # engineer's: small mechanical parts
SITE_SCALES = {12 * n: f'1" = {n}\'' for n in (5, 10, 20, 30, 40, 50, 60)}  # engineer's: site (5: the 50 edge)


def scale_name(ratio, site=False):
    """'1/4" = 1\'-0"' for 48: the drawn ratio as the triangular scale names it; a ratio
    that no edge has is an error."""
    return (SITE_SCALES if site else {**MECH_SCALES, **ARCH_SCALES})[ratio]


def scale_label(ratio, note='', site=False):
    """The line under a drawing's title."""
    return f'{scale_name(ratio, site)} on ANSI C{note}'


PLAN_RATIO = 48                  # plan sheets
PLAN_K = 72 / PLAN_RATIO         # page pt per real inch
PLAN_SCALE = scale_name(PLAN_RATIO)
DEFAULTS = dict(
    company='MangoCats',
    project=['CMU2 ADU PDQ: COST-DOWN', '11910 Hood Landing Rd.'],   # tells this set from cmu/'s
    sheet_title='SHEET TITLE', sheet_sub='', sheet_no='X-000', sheet_of='',
    scale='AS NOTED', date='', drawn=DRAWN_BY, checked='', version='', file='',
    source='', revisions=[], notes_title='NOTES',
)


def plan_px(ratio=PLAN_RATIO):
    """The smallest text on a sheet, 8 pt printed on 11x17, in px of a gen_cmu2 plan drawn at ratio."""
    from gen_cmu2 import S
    return MIN_PT * U / (72 / ratio / S) + 0.01


def rgb(h):
    h = h.lstrip('#')
    return tuple(int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))


@functools.lru_cache(maxsize=None)
def git_version():
    """The commit, with a + when this design's own files have uncommitted changes (out/ not counted)."""
    def git(*a):
        return subprocess.run(['git', *a], cwd=HERE, capture_output=True, text=True, timeout=10).stdout.strip()
    try:
        v = git('describe', '--always')
        return v + ('+' if v and git('status', '--porcelain', '--untracked-files=no', '--', '.', ':(exclude)out') else '')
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
             ('version', f['version']), ('file', f['file'] if f['sheet_no'].startswith('X') else SET_FILE)]
    ch = 27
    r = box_up(ch * 3)                                     # fields
    xm = x0 + sw / 2
    for i, (k, v) in enumerate(cells):
        cr = fitz.Rect(x0 if i % 2 == 0 else xm, r.y0 + ch * (i // 2),
                       xm if i % 2 == 0 else x1, r.y0 + ch * (i // 2 + 1))
        pen.label(cr, 'scale (22 x 17)' if k == 'scale' else k)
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

    def more(h, begun):                            # heading of a section's tail
        return f'{h} (cont.)' if h and begun and not h.endswith('(cont.)') else h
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
            if pen.width(head, 'tbb', (size + 1) * u) > cw:
                head = head.replace(' (cont.)', '')
            pen.text((x, y), head, size + 1, 'tbb')
            y += 3 * u
        for j, p in enumerate(paras):
            if not isinstance(p, str):             # ('table', cols, rows)
                th = (len(p[2]) + 1) * sz * 1.5
                if not room(th):
                    return [(more(head, j), list(paras[j:]))] + list(sections[i + 1:])
                x = rect.x0 + col * (cw + gap * u)
                table_block(pen, x, y + 2 * u, None, p[1], p[2], size)
                y += th + 6 * u
                continue
            lines = wrap_(p)
            # short paragraphs (<= 4 lines) stay whole; longer ones may split
            # after their first 2 lines
            if not room(lead * (len(lines) if len(lines) <= 4 else 2)):
                return [(more(head, j), list(paras[j:]))] + list(sections[i + 1:])
            x = rect.x0 + col * (cw + gap * u)
            for k, ln in enumerate(lines):
                if not room(lead):              # the rest of this paragraph goes on
                    rest = [' '.join(lines[k:])] + list(paras[j + 1:])
                    return [(more(head, True), rest)] + list(sections[i + 1:])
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
    x0 = {'left': rect.x0, 'right': rect.x1 - pw}.get(halign, rect.x0 + (rect.width - pw) / 2)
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
        file='cmu2/gen_*.py', source=source(),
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
    from gen_cmu2 import svg_bbox
    bx0, by0, bx1, by1 = svg_bbox(elements)
    bx0, by0, bx1, by1 = bx0 - pad, by0 - pad, bx1 + pad, by1 + pad
    w, h = bx1 - bx0, by1 - by0
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.3f}" '
            f'height="{h:.3f}" viewBox="0 0 {w:.3f} {h:.3f}">'
            f'<g transform="translate({-bx0:.3f},{-by0:.3f})">'
            + ''.join(elements) + '</g></svg>')


# X-4 room labels clear of the furniture and the circles: (x, y, heading, px)
X4_LABEL_AT = {'HALF BATH': (174, 101.5, 0.0, 18), 'MASTER BATH': (279, 37, -60.0, 14),
               'KITCHEN': (122, 181, 0.0, 18), 'LIVING': (267, 265, 0.0, 18),
               'BEDROOM': (365.6, 89, 30.0, 18), 'OFFICE': (68, 77.5, 0.0, 18)}
X4_DOOR_TEXT_AT = {'D1': (150.6, 402)}         # outside, N of the door: circles fill the room side


def write_clearance_sheet(m, doc, sheet_of='Reference'):
    """Append X-4: A-101 with the appliances, fixtures and furniture of X-1
    (all of design.FIXTURES), the room dimensions at 25% opacity and the 5'-0" clearance circle in the
    shower (design.MB_TURNING_CIRCLE) and the 3'-0" one in the half bath
    (design.HB_CLEAR_CIRCLE), plus those at three doors and two kitchen
    edges (design.DOOR_CIRCLES, KIT_CIRCLES)."""
    import design
    import gen_furnish as gf
    import gen_sheets as gs

    def fixtures(v):
        for fx in sorted(design.FIXTURES, key=gf.fixture_order):
            gf.draw_fixture(v, m, fx)
    from gen_cmu2 import fixture_front, temp_circles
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
        label_at=X4_LABEL_AT, op_label_at=X4_DOOR_TEXT_AT,
        dims_avoid=gf.footprints(m), title='CMU2 PLAN: CLEARANCES',
        sub='A-101 with the 5\'-0" and 3\'-0" circles', dim_opacity=0.25,
        circles=design.MB_TURNING_CIRCLE + design.HB_CLEAR_CIRCLE +
        design.DOOR_CIRCLES + design.KIT_CIRCLES,
        extra_notes=['Reference: not a numbered sheet of the set. Room dimensions, '
                     'faded here, are on A-101.',
                     'Appliances, fixtures and furniture as on X-1.',
                     'The 5\'-0" circle touches the W block wall and the E frame wall. It '
                     'passes the shower edge (no curb) and clears the lav.',
                     f'The half bath 3\'-0" circle is midway between toilet and sink, '
                     f'{gs.fin(gap)} clear of each. Its N edge is {gs.fin(into)} inside the D5 '
                     'doorway (A-104); the door swings away, into the kitchen.',
                     'Other 3\'-0" circles: centred on three doors, touching the dashed door '
                     'line; at the middle of the table under W1; at the front of the '
                     '30" counter, in line with the sink drain.'])


# the owner's part of the inside work (CMU2-8), on G-002
OWNER_PLYWOOD = [
    'Supplies and puts up the 1/2" plywood on the inside stud walls and over the raw edges of the two closet openings '
    '(A-104). Supplies and applies the finish on all inside wood: plywood, coves, trim; not the doors, which the contractor paints (A-602). All plywood gets the same matte clear finish, but P-WH over C1 and trim T: white (A-602); the kitchen\'s water chase: as the wall (M-103). Both by the owner.',
    'Starts after the rough framing, electrical, plumbing and mechanical inspections pass. Done before '
    'the doors, trim, sinks, toilets and device covers go on.',
    'The contractor sets boxes, pipes and door jambs for it, and still does the shower walls, water '
    'heater panel, coves and soffits, trim, ceiling, limewash and bath paint (not on wood), and all other paint, inside and out (A-602).',
    'The plywood holds up the tops of the walls that do not carry the roof (S-502, detail 7): put it up '
    'before the final inspection. EOR: which walls need it, and the nailing.']


def door_slab_spec():
    """The poured slabs at the doors (owner, Dec 26, CMU2-19), on S-101."""
    import design as d
    w, dp = d.DOOR_SLAB_EDGE
    return [
        f'{d.DOOR_SLAB_T:g}" concrete, 3,000 psi, {-d.DOOR_SLAB_TOP:g}" below FF at the back wall, falling 1/4" per ft (2% minimum, FBC-R R401.3): the '
        'entry\'s to plan N, the notch\'s to plan S. Broom finish.',
        f'Dashed: open outer edges thickened to {dp:g}", {w:g}" wide at the bottom; run it {w:g}" on past the wall corners. '
        '(2) #5 bars, bent round corners, 3" from the soil; welded wire in the slab. EOR to confirm.',
        'Own pour, not tied to the house slab: 1/2" rubber strip between (ASTM D1752), sealed on top. No foam or wood fiber.',
        'Thin lines: joints sawn 1" deep within 12 hours. On compacted, treated soil. Keep covered until the job is done.']


def limewash_spec():
    """The finish on the inside of the block (CMU2-12), on A-602."""
    import design
    from cmu2_model import fmt_fi
    q, hi, bp = design.LIMEWASH, design.LIMEWASH_HIGH, design.BATH_PAINT
    return [
        f'{q["name"]}. WALLS: color {q["color"].upper()} ({q["sku"]}), on the inside of all block, '
        'poured piers and tie beams, but not in the master bath. NO skim coat, filler, primer or sealer under it. '
        'Behind the water heater panel only the samples.',
        f'CEILING, and the BLOCK ABOVE THE COVES up to it: color {hi["color"].upper()} ({hi["range"]} whites). On gypsum: a '
        'water-based sealing primer, then the maker\'s Lime-Prep primer, both WHITE. On block '
        f'down to the tops of C1, C4 and trim T, {fmt_fi(design.LEVEL_COVE[1])} AFF; bedroom E wall: the top 1\'-0". '
        f'PLYWOOD: clear, but {hi["wood"]} over C1 and T is this white.',
        f'MASTER BATH: NO LIMEWASH. 2 coats of acrylic bath paint, {bp["finish"]}, {bp["name"]} ({bp["no"]}) or equal, matched to '
        f'the maker\'s color cards: {q["color"].upper()} on the bare block, concrete, conduits; {hi["color"].upper()} on the '
        'ceiling (mold-resistant gypsum) and in the shower above the tile (A-401). Wall over the barn door and '
        'beside the toilet: plywood, to the ceiling.',
        f'Its PRIMER: on block, concrete and skim coat, {bp["primer"]} or equal, NO block '
        'filler: the block shows. On gypsum, a water-based sealing primer. Paint maker to OK both.',
        'The block stays in view: clean, unchipped units, concave joints, no smears or patches. No form oil on '
        'poured concrete.',
        'By brush: 2 thin coats, a third if needed, 24 hours apart, bare block misted first; its densifier in the last.',
        'Kitchen W wall: 2 coats of its matte sealer on top. Wipeable, not splashproof.',
        '55 to 90 F, humidity under 80%. Each wall in one go. Before the plywood, raceway and trim. '
        'Cover the floor.']


LIMEWASH_SAMPLES = [
    'Owner\'s OK on each. Colors: a few loose blocks, before the walls go up; a primed piece of gypsum. '
    'Bath paint: both colors on primed block, beside the cards. Coats, brushwork, sealer: 3 x 4 ft '
    'high in the water heater alcove, before the heater is set.',
    'Doors: a painted piece. The makers of D1 and D2-OE OK the dark color.']


def limewash_links(page):
    """The paint's name opens the maker's color collection; each color's name opens its own page."""
    import design
    q, hi, e, bp = design.LIMEWASH, design.LIMEWASH_HIGH, design.EIFS_COLOR, design.BATH_PAINT
    n = {k: link_words(page, [pat], url, underline=True) for k, pat, url in (
        ('name', r'James Alexander Limewash(?: Paint)?', q['collection']),
        ('wall', re.escape(q['color'].upper()) + rf'(?: \({q["sku"]}\))?', q['url']),
        ('high', re.escape(hi['color'].upper()), hi['url']),
        ('bath', re.escape(bp['name']), bp['url']),
        ('eifs', re.escape(f'"{e["color"]}"'), e['url']))}
    assert any(n.values()), n
    return n


def write_rooms_sheet(m, doc, sheet_of='1 OF 1', sheet_no='A-101',
                      title='FLOOR PLAN: ROOM DIMENSIONS',
                      sub='Openings by mark (A-601, A-104)', dim_opacity=1.0, circles=None,
                      extra_notes=(), fixtures=None, label_at=None,
                      op_label_at=None, dims_avoid=()):
    """Append A-101, the rooms-dimension plan, on the standard ANSI C sheet
    (also X-4, write_clearance_sheet)."""
    import datetime
    import design
    import gen_cmu2
    import gen_build
    import gen_furnish as gf
    import gen_sheets as gs
    v = gen_cmu2.Svg(m, min_px=plan_px())
    if not extra_notes:                               # A-101, not X-4
        fixtures, label_at = (lambda v: gen_build.draw_fixtures(v, m)), gen_build.LABEL_AT
        dims_avoid = [p for fx, p in zip([f for f in design.FIXTURES if f['kind'] != 'shower'], gf.footprints(m))
                      if fx['kind'] in gs.BASE_FIX and fx['kind'] not in ('toilet', 'lav')]
    gen_cmu2.draw_plan_body(v, m, 1, clean=True, dim_opacity=dim_opacity,
                           circles=circles, fixtures=fixtures,
                           label_at=label_at, op_label_at=op_label_at,
                           dims_avoid=dims_avoid, joints=False, run_flags=False, lintels=False,
                           lintel_tags=False, op_labels=bool(extra_notes), item_text=bool(extra_notes),
                           run_shift=None if extra_notes else {'E': 14, 'NE': 20})
    if not extra_notes:                               # A-101, not X-4
        gen_cmu2.draw_door_slabs(v, m, label=False)
        _opening_marks(v, m, gen_build.mark_plan)
    legend = ['Grey: block. Tan: poured concrete (CIP: a corner\'s two legs). Pink: 1-1/2" foam. Dark grey: EIFS coats.']
    sh = new_sheet(doc, dict(
        sheet_title=title, sheet_sub=sub,
        sheet_no=sheet_no, sheet_of=sheet_of, date=datetime.date.today().isoformat(),
        scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu2/titleblock.py',
        source=source(),
        revisions=[('A', datetime.date.today().isoformat(), 'First issue')]),
        notes=[
            ('LEGEND', legend + ['Green: clear room dimensions, '
                                 'finish face to finish face: bare block, plywood on '
                                 'studs (doorways counted as wall).']),
            ('FLOOR AREA', [f'{m.outline_area(-design.INSUL_T - design.EIFS_T) / 144:.1f} SF, '
                            'to the outside of the walls (EIFS).',
                            *([] if extra_notes else [      # A-101 only
                                f'Other measures: {m.outline_area(0) / 144:.1f} SF to the exterior '
                                f'block face, {m.outline_area(m.t) / 144:.1f} SF inside the block.'])]),
            ('NOTES', list(extra_notes)) if extra_notes else ('WHERE TO LOOK', [
                'Dark red: windows and outside doors, sizes and types on A-601 (HW, RW: high windows). Brown D3 to D9: inside doors, A-104.',
                'Block layout, lintels: A-102. Corner points: S-101. Coves, soffits: A-105. Finishes, paint: A-602.',
                f'EGRESS: escape window. SG: safety glass. D9: {design.BARN["opening"][0]:g}" clear, 29" needed (R320).',
                'Light grey outside the doors: entry and notch slabs, S-101.',
                'Inside plywood and other work by the owner: G-002.'])])
    assert not sh['overflow'], (sheet_no, sh['overflow'])
    page, pen = sh['page'], sh['pen']
    d = sh['draw']
    g = 6 * U
    k = place_svg(page, body_svg(v.out[:v.deco_from]),
                  fitz.Rect(d.x0 + g, d.y0 + g, d.x1 - g, d.y1 - g),
                  k=PLAN_K / gen_cmu2.S)
    # north arrow + 10' graphic scale, bottom left of the drawing area
    x, y = d.x0 + 12 * U, d.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    scale_bar(pen, x, y, gen_cmu2.S * k, 10)
    if not extra_notes:
        gen_build.fixture_key(pen, d.x1 - g, d.y0 + g, m)
    if sh['overflow']:              # strip full: the rest along the bottom
        rest = notes_block(pen, fitz.Rect(d.x0 + 200 * U, d.y1 - 40 * U, d.x1 - g,
                                          d.y1 - g), sh['overflow'], cols=2)
        assert not rest, rest
    return doc


# (n inward from the block face, shift along the wall) of a mark on A-101; default: inside the wall line
MARK_AT = {'W1': (14, 0), 'W3-K': (-13, 0), 'HW1': (-13, 13), 'HW2': (-13, 0), 'HW3': (-13, -9), 'RW1': (15, 0), 'W3-MB': (15, 13), 'D1': (12, 0), 'D2-OE': (14, 0)}


MARK_OFF = {}          # inside doors: off the wall's face (default: in the wall's middle)


def _opening_marks(v, m, more=None):
    """A-101: the A-601 mark at each window and outside door, along its wall."""
    import gen_cmu2
    head, tail = v.out[:v.deco_from], v.out[v.deco_from:]
    v.out = head
    for o in m.openings:
        if o.kind not in ('window', 'round', 'door'):
            continue
        s0, s1 = m.op_s[o.id]
        n, ds = MARK_AT.get(o.id, (15, 0))
        v.text(m.pt(o.run, (s0 + s1) / 2 + ds, n), o.id, size=11, fill='#8b1a1a', weight='bold', dy=4, halo=True,
               rot=gen_cmu2.upright(m.geo[o.run]['h']))
    import design
    import gen_sheets as gs
    for q in gs.door_openings(m):                     # the inside doors, in the wall
        if q['kind'] == 'MO':
            continue
        a, b = q['s']
        (xa, ya), (xb, yb) = q['at'](a, 0.0), q['at'](b, 0.0)
        v.text(q['at']((a + b) / 2, MARK_OFF.get(q['mark'], -design.T6 / 2)), q['mark'], size=11, fill=gs.C_WALLNAME, weight='bold', dy=4,
               halo=True, rot=gen_cmu2.upright(math.degrees(math.atan2(yb - ya, xb - xa))))
    if more:
        more(v, m)
    v.deco_from = len(v.out)
    v.out += tail


def _place_plan_centred(sh, v, k, rect=None):
    """Place a plan body (v.out up to its decorations) at scale k, centred on
    its inked extent in rect (default: the drawing area); the plan N arrow
    and scale bar at the bottom left.  Returns the placed rectangle."""
    import gen_cmu2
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
    scale_bar(pen, x, y, gen_cmu2.S * k, 10)
    return r


def _course2_body(m, footing, course=2, ratio=PLAN_RATIO):
    """Masonry of one course (A-102), or the foundation plan's walls (S-101, footing: no block joints)."""
    import gen_cmu2
    v = gen_cmu2.Svg(m, min_px=plan_px(ratio))
    gen_cmu2.draw_plan_body(v, m, course, clean=True, rooms=False, roof=False,
                           footing=footing, erv=False, op_labels=False,
                           footing_dims=footing, lintel_tags=not footing, item_text=False,
                           partition_opacity=0.25, joints=not footing, run_flags=False, lintels=not footing,
                           label_slide=1.6 if ratio > PLAN_RATIO else 1.0,
                           drop_items=('W1 counter',))
    return v


def _base_legend(m):
    return [('grey', 'full block 8x8x16 (actual 7-5/8 x 7-5/8 x 15-5/8)'),
            ('light blue', 'half block 8x8x8'),
            ('tan', 'cast-in-place concrete'), ('pink', 'insulation 1.5"'),
            ('dark grey', 'EIFS coats 0.5"')]


COURSES_RATIO = 64               # A-102: two plans, one above the other


def write_course2_sheet(m, doc, sheet_of='1 OF 1'):
    """Append A-102, the masonry plan: the block layout of course 1 and of course 2, one above the
    other at 3/16" (the only place it is drawn), and the blocks of each run counted."""
    import datetime
    import design
    import gen_cmu2
    import gen_sheets as gs
    from cmu2_model import fmt_fi
    flips = [r for r in layout_points(m) if any(c.id == r[1] and getattr(c, 'flip', False) for c in design.CHAIN)]
    legend = [f'{nm}: {desc}' for nm, desc in _base_legend(m) + [
        ('dashed blue box', 'precast lintel (overhead), L-number; "beam": the tie beam is the lintel'),
        ('faint', 'partitions (reference)')]]
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='MASONRY PLAN', sheet_sub='Block layout, courses 1 and 2',
        sheet_no='A-102', sheet_of=sheet_of, date=today, scale=scale_name(COURSES_RATIO),
        drawn=DRAWN_BY, file='cmu2/titleblock.py',
        source=source(),
        revisions=[('A', today, 'First issue')]),
        notes=[
            ('LEGEND', legend),
            ('COURSES', [
                'Course 1 and every odd course as the upper plan, even courses as the lower one; under a window sill the course runs on. '
                'Even courses: a run STARTING at a corner passes through '
                f'(reversed at {", ".join(r[0] for r in flips)}, S-101).',
                'Head joints 3/8" on the 8" module throughout; S and NT keep their '
                'nominal block counts, every joint exactly 3/8". Block-jambed masonry openings are nominal + 3/8".',
                'Corner points: S-101. Steel, grouted cells: S-301, S-302. Lintels and openings: A-601.'])])
    assert not sh['overflow'], sh['overflow']
    page, pen, d = sh['page'], sh['pen'], sh['draw']
    g, k = 6 * U, 72 / COURSES_RATIO
    top = d.y0 + g
    H = (d.height - 2 * g - 4 * U) / 2
    x1 = d.x0 + g
    for c in (1, 2):
        v = _course2_body(m, False, c, COURSES_RATIO)
        _layout_marks(v, flips)
        src = gs._src_page(body_svg(v.out[:v.deco_from]), k / gen_cmu2.S)
        ink = gs.ink_box(src[0])
        r = gs.place_ink(page, src, ink, k / gen_cmu2.S, fitz.Rect(d.x0 + 2 * g, top, d.x1, top + H), halign='left', valign='top')
        assert r.height <= H + 0.5 and r.x1 < d.x1, (r, H)
        pen.text((d.x0 + 2 * g, r.y1 - 8 * U), f'COURSE {c}', 11, 'tbb')
        top += H + 4 * U
        x1 = max(x1, r.x1)
    gs.north_arrow(page, pen, d, k, at=(x1 + 14 * U, d.y1 - 12 * U))
    rows, tot = [], [0, 0, 0, 0]
    for ln in m.lines:
        if ln.mat == 'CIP':
            continue
        n = [m.run_stats(ln.id, c)[0][q] for c in (1, 2) for q in ('full', 'half')]
        assert not m.run_stats(ln.id, 1)[1] and not m.run_stats(ln.id, 2)[1], ln.id        # no cut blocks
        tot = [a + b for a, b in zip(tot, n)]
        rows.append((ln.id, fmt_fi(m.geo[ln.id]['L']), *(str(q) for q in n)))
    rows.append(('ALL', '', *(str(q) for q in tot)))
    x = x1 + 14 * U
    w, h = table_block(pen, x, d.y0 + g + 2 * U, 'BLOCKS IN EACH RUN', ('RUN', 'LENGTH', 'CRS 1 FULL', 'CRS 1 HALF', 'CRS 2 FULL', 'CRS 2 HALF'), rows)
    assert x + w < d.x1 - 2 * U, (x + w, d.x1)
    rest = notes_block(pen, fitz.Rect(x, d.y0 + g + h + 16 * U, d.x1 - g, d.y1 - g), [
        ('READING IT', ['No block is cut in either course. Lengths: outside block face. CRS: course. Plans and '
                        'counts leave out every window and door: under a sill the course runs on (S-301, S-302).'])])
    assert not rest, rest
    return doc


def layout_points(m):
    """S-101 building layout table: the exterior block-face key points (the
    K-numbers of out/cmu2_points.csv), E / N in plan inches from K19 (office
    SW block corner).  Corners carry their interior angle, arc centres their
    radius.  The CIP leg joints (J:) are left out.  Returns [(K, kid, (E, N), note, label_dir)]."""
    import math
    import gen_cmu2
    from cmu2_model import Arc, Corner
    kp = gen_cmu2.stake_points(m)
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
            rows.append((f'K{i + 1}', kid, q, f'{kid[2:]} ctr, R {gen_cmu2.fmt_fi(r)}', None))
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
    import gen_cmu2
    head, tail = v.out[:v.deco_from], v.out[v.deco_from:]
    v.out = head
    for k, kid, q, _, dr in rows:
        if dr is None:
            continue
        v.add(f'<circle cx="{v.X(q[0]):.1f}" cy="{v.Y(q[1]):.1f}" r="2.4" '
              f'fill="#fff" stroke="#c00" stroke-width="1"/>')
        off = 22 if kid.startswith('C_') else 16
        v.text((q[0] + dr[0] * off, q[1] + dr[1] * off), k, size=9, fill='#c00',
               weight='bold', dy=3, halo=True)
    v.deco_from = len(v.out)
    v.out += tail


def write_foundation_sheet(m, doc, sheet_of='1 OF 1'):
    """Append S-101, the foundation plan: monolithic slab with a thickened edge (dashed,
    typical width, overall), the interior bearing-wall thickened slab, the slabs
    at the two outside doors.  Structural: for the EOR to complete and seal."""
    import datetime
    import design
    import gen_cmu2
    from cmu2_model import fmt_in
    import gen_sheets as gs
    v = _course2_body(m, footing=True)
    rows = layout_points(m)
    tail = v.out[v.deco_from:]                    # under the K-numbers: the shower recess
    del v.out[v.deco_from:]
    rec = _shower_recess(v, m)
    v.deco_from = len(v.out)
    v.out += tail
    _layout_marks(v, rows)
    tail = v.out[v.deco_from:]                    # the MB sink drain, for the EOR
    del v.out[v.deco_from:]
    gs.callout(v, gs.eor_mark(v, m, 1.0), (120, -42), 'KO2, EOR TO APPROVE: sink\ndrain at the slab edge (S-102)', gs.C_EOR)
    inv = gs.dwv_facts(m)['inv_out']              # the 3" building drain, S wall
    gs.callout(v, (gs.DWV_MAIN_X, design.EDGE_W / 2), (34, 66),
               f'KO1, EOR TO APPROVE:\n3" drain ~{inv:.0f}" below FF,\nthrough the {design.EDGE_D:g}" edge\n(S-501)', gs.C_EOR)
    gw = gs.shower_facts(m)['grate'][0]
    gs.callout(v, rec['label'], (292, 151), 'SHOWER RECESS (A-501):\n'
               f'top of slab {fmt_in(gs.TOP_T)}" below the\nbath floor at the slanted\nline, up to {gs.fin(gs.TOP_T + gw)} at the\n'
               f'trench; {gs.SLAB_T:g}" thick under it\ntoo. Trench and trap pit:\npermanent forms'.replace('""', '"'),
               C_REC)
    gs.callout(v, rec['step'], (318, 84), f'BATH FLOOR: {fmt_in(gs.MB_STEP)} below FF\nfrom this door on, one pour',
               C_REC)
    v.deco_from = len(v.out)
    v.out += tail
    gen_cmu2.draw_door_slabs(v, m)
    x0, y0, x1, y1 = gen_cmu2.footing_extents(m)
    legend = [
        'Grey: block (A-102). Tan: poured concrete (CIP: a corner\'s two legs). Pink: foam. Dark grey: EIFS. Light grey: door slabs.',
        f'Dashed: thickened edge, {fmt_in(design.EDGE_W)} in from the outside block face; band under the '
        'bearing walls.',
        'Faint: partitions. Blue: shower recess.']
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='FOUNDATION PLAN', sheet_sub='Monolithic slab, thickened edge',
        sheet_no='S-101', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu2/titleblock.py',
        source=source('First pass for the EOR.'),
        revisions=[('A', today, 'First issue')]),
        notes=[
            ('LEGEND', legend),
            ('MONOLITHIC SLAB', [
                f'{gs.SLAB_T:g}" slab and a continuous {design.EDGE_W:g}" wide x '
                f'{design.EDGE_D:g}" deep thickened edge in one pour, under the CMU and '
                'the CIP corners, every return and the doors. Steel: S-102, S-501.',
                f'Outside to outside: {gen_cmu2.fmt_fi(x1 - x0)} E-W, '
                f'{gen_cmu2.fmt_fi(y1 - y0)} N-S. FF {design.FF_GRADE:g}" above grade.',
                'S2 (K9-K11) is parallel to the S property line (C-101).']),
            ('BEARING WALLS', [
                'P-KIT-S + P-LV-BR: LOAD-BEARING (roof mid-span), W wall to E wall.',
                f'Thickened slab {design.BEARING_FTG_W:g}" wide, {design.BEARING_FTG_D:g}" '
                f'below the slab ({fmt_in(design.BEARING_FTG_D + gs.SLAB_T)} in all). 2x6 @ 16", double top plate, '
                'PT sill, (2) 2x10 headers at the three doors.']),
            ('SLAB FINISH, SLEEVES', [
                'Joints, flatness, curing, polish: A-602. All pipes and conduits at the edge and the bearing footing: S-102, KO1 to KO9. '
                'Sleeve two pipe sizes up there, both ends sealed. Risers through the slab: thin sleeve '
                '(0.010" at most), clamped (R318.2).']),
            ('EOR TO CONFIRM', [
                'Everything structural: S-001. If this slab is not sound, the EOR may propose another foundation.'])])
    assert not sh['overflow'], sh['overflow']
    import gen_sheets as gs
    d = sh['draw']
    pen = sh['pen']
    # building layout table, top left (two halves side by side)
    tx, ty = d.x0 + 8 * U, d.y0 + 8 * U
    fmt = gen_cmu2.fmt_fi
    body = [(k, fmt(q[0]), fmt(q[1]), note) for k, _, q, note, _ in rows]
    half = (len(body) + 1) // 2
    cols = ('PT', 'E', 'N', 'ANGLE')
    w1, h1 = table_block(pen, tx, ty, 'BUILDING LAYOUT: OUTSIDE BLOCK FACE, FROM K19',
                         cols, body[:half])
    w2, h2 = table_block(pen, tx + w1 + 10 * U, ty, ' ', cols, body[half:])
    assert tx + w1 + 10 * U + w2 < d.x1 - 372 * U - 6 * U, 'layout table too wide'
    g = 6 * U
    ny = ty + max(h1, h2)
    pr = _place_plan_centred(sh, v, PLAN_K / gen_cmu2.S,
                             rect=fitz.Rect(d.x0 + g, ny + 1.5 * U, d.x0 + g + 11.7 * 72, ny + 1.5 * U + 10.15 * 72))
    pen.text((d.x1 - 372 * U, d.y0 + 18 * U), 'TERMITE TREATMENT (FBC-R R318)', 9, 'tbb')
    rest = notes_block(pen, fitz.Rect(d.x1 - 372 * U, d.y0 + 21 * U, d.x1 - 6 * U, ny + 2 * U),
                       [(None, TERMITE)], cols=3, gap=9.0)
    assert not rest, rest
    _slab_edge_detail(sh, ny)
    import gen_section
    gen_section._door_slab(sh, m, fitz.Rect(d.x0 + 60 * U, d.y1 - 152 * U, d.x1 - g - EDGE_BOX[0] - 4 * U, d.y1 - 2 * U), ratio=24)
    rest = notes_block(pen, fitz.Rect(d.x1 - g - PREP_BOX[0], ny + 20 * U + PREP_BOX[1], d.x1 - g, d.y1 - g - EDGE_BOX[1] - 4 * U), [
        ('ENTRY AND NOTCH SLABS', door_slab_spec())])
    assert not rest, rest
    return doc


C_REC = '#1f6fd1'                                  # the shower recess on S-101
TERMITE = [
    'Soil treatment by a licensed pest control firm under the whole slab and in the trenches: after digging '
    'and compaction, before the vapor retarder. Soil moved or rained on later: treat it again.',
    'No stakes or chair legs through the retarder.',
    'Trench, trap pit, other box-outs: permanent plastic or metal forms, so nobody digs there later.',
    'Entry and notch slabs: treat the soil under them just before their pour.',
    'After final grading: a barrier down the outside of the edge.',
    'No foam within 6" of the soil. Certificate to the building department.',
    'Or a bait system: contract signed before the pour.']


def _shower_recess(v, m):
    """S-101: the shower recess in the slab (dashed, tinted), its trench and trap pit,
    and the step in the floor at the barn door.  Returns the callout points."""
    import gen_sheets as gs
    f = gs.shower_facts(m)
    v.poly(f['ring'], fill=C_REC, stroke='none', extra='fill-opacity="0.13"')
    v.poly(f['ring'], stroke=C_REC, sw=1.4, extra='stroke-dasharray="5 3"')
    x0, y0, x1, y1 = f['trench']
    v.poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)], stroke=C_REC, sw=1.0)
    tx = gs.shower_outlet()[0]                     # the trap below the outlet, boxed 12" x 12"
    v.poly([(tx - 6, f['yF'] - 12), (tx + 6, f['yF'] - 12), (tx + 6, f['yF']), (tx - 6, f['yF'])],
           stroke=C_REC, sw=1.0)
    A, _B, u = f['leg2']
    p, q = ((A[0] + u[0] * s, A[1] + u[1] * s) for s in f['door'])
    v.pline([p, q], stroke=C_REC, sw=2.6)
    a, b = f['ring'][-2], f['ring'][-1]
    return dict(label=(a[0] + (b[0] - a[0]) * 0.35, a[1] + (b[1] - a[1]) * 0.35),
                step=((p[0] + q[0]) / 2, (p[1] + q[1]) / 2))


def _slab_edge_detail(sh, ny):
    """S-101: the monolithic slab's edge, a boxed section with its key at the
    bottom right, and the site preparation notes right of the E wall, under the
    termite notes (which end at ny)."""
    import design
    import gen_sheets as gs
    from cmu2_model import fmt_in
    page, pen = sh['page'], sh['pen']
    w, dp, ff = design.EDGE_W, design.EDGE_D, design.FF_GRADE
    t, st = design.WALL_T, gs.SLAB_T
    xe, zg = 33.0, -ff                      # slab cut line; finished grade
    foam = zg + 6                           # foam + EIFS stop 6" above grade
    det = gs.Det(16)
    det.rect(-9, -dp - 3, xe, zg, fill='#efe6d2', stroke='none')
    det.rect(0, zg, xe, -st, fill='#efe6d2', stroke='none')
    x2 = w                                  # inside face vertical: under-slab pipes run
                                            # 3" clear of it (P-101, P-102)
    det.poly([(0, 0), (xe, 0), (xe, -st), (x2, -st), (w, -dp), (0, -dp)],
             fill='#d8d8d8', sw=1.2)
    det.line([(xe, -st - 0.4), (x2 + 0.2, -st - 0.4), (w + 0.2, -dp - 0.4), (0, -dp - 0.4)],
             stroke='#3a6', sw=1.0, extra='stroke-dasharray="4 3"')
    det.line([(w, -dp), (xe, -dp + xe - w)], stroke='#555', sw=0.8, extra='stroke-dasharray="3 2"')      # the slope allowed
    det.line([(-9, zg), (0, zg)], sw=1.6)
    det.rect(0, 0, t, 8, fill='#cfcfcf')
    det.line([(0, 8), (0, 9)], sw=0.8)
    det.line([(t, 8), (t, 9)], sw=0.8)
    det.rect(-design.INSUL_T, foam, 0, 9, fill='#f6cdd6', sw=0.6)
    det.rect(-design.INSUL_T - design.EIFS_T, foam, -design.INSUL_T, 9, fill='#777', sw=0.6)
    det.line([(t / 2, 9), (t / 2, -dp + 4), (t / 2 + 6, -dp + 4)], stroke='#c0392b', sw=2.0)
    for x in (3.5, w - 3.5):
        for zc in (-dp + 3.4, -2.5):
            det.poly([(x + 0.45 * math.cos(math.pi * i / 6), zc + 0.45 * math.sin(math.pi * i / 6))
                      for i in range(12)], fill='#c0392b', stroke='#c0392b')
    det.line([(2.0, -13), (2.0, -1.5), (xe, -1.5)], stroke='#c0392b', sw=1.2)
    dots = [(x, -st - 1.3) for x in range(int(w) + 2, int(xe), 2)]       # treated soil
    dots += [(w + 1.3, z) for z in range(int(-st) - 3, int(-dp), -2)] + [(x, -dp - 1.3) for x in range(0, int(w) + 2, 2)]
    dots += [(-1.3, z) for z in range(int(zg) - 1, int(-dp), -2)]
    for x, z in dots:
        det.poly([(x + 0.32 * math.cos(math.pi * i / 4), z + 0.32 * math.sin(math.pi * i / 4)) for i in range(8)],
                 fill='#8a5a00', stroke='none')
    det.dim((0, -dp), (w, -dp), (0, -5.4), fmt_in(w))
    det.dim((xe, -dp), (xe, 0), (3.5, 0), fmt_in(dp))
    det.dim((-9, -dp), (-9, zg), (-2.5, 0), fmt_in(dp - ff))
    det.dim((-9, zg), (-9, 0), (-2.5, 0), fmt_in(ff))
    keys = [((x2 + 9, -st / 2), (x2 + 9, 4), f'{fmt_in(st)} slab, one pour with the edge'),
            ((w - 3.5, -dp + 3.4), (w - 2, -dp + 9), 'bars, dowels: S-501'),
            ((x2 + 7, -st - 0.4), (x2 + 9, -st - 5), '10 mil vapor retarder'),
            ((-1, foam), (-5, foam + 6), 'foam + EIFS stop 6" above grade'),
            ((-1.3, zg - 7), (-5.5, zg - 5), 'termite treatment'),
            ((x2 + 13, -dp + 13), (x2 + 13, -dp + 6), 'dashed: slope allowed where no pipe is near')]
    for i, (p, q, _t) in enumerate(keys):
        det.line([p, q], stroke='#333', sw=0.6)
        det.poly([(q[0] + 1.9 * math.cos(math.pi * j / 8), q[1] + 1.9 * math.sin(math.pi * j / 8))
                  for j in range(16)], fill='#fff', stroke='#333', sw=0.8)
        det.text((q[0], q[1] - 0.95), str(i + 1), 8, anchor='middle', weight='bold')
    dr, g = sh['draw'], 6 * U
    box = fitz.Rect(dr.x1 - g - EDGE_BOX[0], dr.y1 - g - EDGE_BOX[1], dr.x1 - g, dr.y1 - g)
    page.draw_rect(box, color=BLACK, fill=(1, 1, 1), width=1.0 * U)
    pen.text((box.x0 + 5 * U, box.y0 + 12 * U),
             'MONOLITHIC SLAB: THICKENED EDGE', 9, 'tbb')
    r = gs.place_det(sh, det, fitz.Rect(box.x0 + 5 * U, box.y0 + 15 * U, box.x1, box.y1 - 2 * U),
                     'SECTION', '', align='top', halign='left')
    rest = notes_block(pen, fitz.Rect(r.x1 + 6 * U, box.y0 + 20 * U, box.x1 - 4 * U, box.y1 - 2 * U),
                       [('KEY', [f'{i + 1}: {k[2]}' for i, k in enumerate(keys)])])
    assert not rest, rest
    rest = notes_block(pen, fitz.Rect(dr.x1 - g - PREP_BOX[0], ny + 20 * U, dr.x1 - g, ny + 20 * U + PREP_BOX[1]), [
        ('SITE PREPARATION', [
            'Strip rooty topsoil under the slab and 3\' beyond; dig out large roots. '
            'Test holes set the depth.',
            'Proof-roll; refill with clean sand in 8" lifts, 95% modified Proctor, tested.',
            f'Edge {fmt_in(dp - ff)} below grade, on firm clean sand; check the trench '
            'for roots before the pour. Inside face vertical: form it if the sand '
            'will not stand.',
            f'Or slope it, 45 deg at most, where no pipe or box-out lies within {dp - st + 3:g}" of it (P-104). Keep the {w:g}" at the bottom. EOR to confirm.',
            'Wet-season water: about 33" down, maybe 12". Borings govern.'])])
    assert not rest, rest


EDGE_BOX = (405, 240)                              # their sizes on S-101, page points
PREP_BOX = (254, 285)


def bearing_faces(m):
    """The interior bearing line (P-KIT-S + P-LV-BR) as one polyline W -> E,
    and its north / south stud faces (plywood excluded: the studs bear)."""
    import design as d
    import gen_cmu2
    by = {p.id: p for p in d.PARTITIONS}
    legs = []
    for pid in d.BEARING_WALLS:
        q = by[pid].pts
        legs += list(zip(q[:-1], q[1:]))
    line = [legs[0][0]]
    for (a, b), (c, e) in zip(legs, legs[1:]):
        line.append(gen_cmu2._line_x(a, (b[0] - a[0], b[1] - a[1]), c,
                                    (e[0] - c[0], e[1] - c[1])))
    line.append(legs[-1][1])
    h = 5.5 / 2
    return line, gen_cmu2.offset_pline(line, h), gen_cmu2.offset_pline(line, -h)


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
    """Clear spans of the rafters (plan N-S), block inside face to the
    bearing line's stud faces: [('N' | 'S', x, y_from, y_to, length)], the
    longest each side first."""
    import gen_cmu2
    line, nf, sf = bearing_faces(m)
    ring = gen_cmu2.offset_outline(m, m.t)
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
    # the first of the longest, 5" along it or more where that is as long: its dimension
    # line then stands clear of the wall and its text, E of it, of the heavier rafters
    import gen_struct as st
    js = st.tie_rafters(m)
    best = []
    for q in (out['N'], out['S']):
        r = max(q, key=lambda r: r[4])
        best.append(next((t for t in q if t[1] >= r[1] + 5 and t[4] > r[4] - 1e-6
                          and not any(t[1] - 2 < j < t[1] + 14 for j in js)), r))
    return best


def notch_beam(m):
    """Plan centreline of the CIP beam over the notch (gen_cmu2.notch_beam)."""
    import gen_cmu2
    q = gen_cmu2.notch_beam(m)
    y = (q['y0'] + q['y1']) / 2
    return (q['x0'], y), (q['x1'], y)


def write_roof_framing_sheet(m, doc, sheet_of='1 OF 1'):
    """Append S-201, roof framing: the 2x10 rafters on the three bearing
    lines (N block wall + tie beam, the interior 2x6 bearing line, the S
    block walls + tie beam), their lengths, the longest clear spans, the
    notch beam, the tails over the entry and the roof's layers (energy code: G-003).  Structural first pass for the EOR."""
    import datetime
    import design as d
    import gen_cmu2
    import gen_sheets as gs
    import gen_struct as st
    from cmu2_model import fmt_fi, fmt_in
    v = gen_cmu2.Svg(m, min_px=plan_px())
    gen_cmu2.draw_plan_body(v, m, 1, clean=True, rooms=False, roof=False, footing=False,
                           op_labels=False, lintel_tags=False, run_labels=False,
                           arc_labels=False, one_fill='#cfcfcf', erv=False,
                           item_text=False, partition_opacity=0.25)
    cut = v.deco_from
    els = v.out[:cut]
    v.out = els
    ring = gen_cmu2.roof_outline(m)
    v.pline(ring + [ring[0]], stroke='#000', sw=2.2)
    line, nf, sf = bearing_faces(m)
    rafters, ties = st.rafters(m), st.tie_rafters(m)
    for q in rafters:                             # both pieces of each; heavier over a tie-down
        w_ = 1.9 if q['x'] in ties else 1.0
        for x, piece in ((q['x'], q['n']), (q['xs'], q['s'])):
            if piece:
                v.pline([(x, piece[0]), (x, piece[1])], stroke=C_JOINT, sw=w_)
    for p_, q_ in st.lookouts(m):
        v.pline([p_, q_], stroke=C_JOINT, sw=1.0)
    ff = gs.fan_facts(m)                          # the later bath fan's duct cuts one block over BD (CMU2-26)
    v.poly([(x, ff['at'](n, x)) for x, n in ((ff['bay'][0], 0.0), (ff['bay'][1], 0.0), (ff['bay'][1], d.RAFTER_W), (ff['bay'][0], d.RAFTER_W))],
           fill='#c00', stroke='#c00', sw=1.0)
    gs.callout(v, (d.LATER_FAN['x'], sum(ff['block']) / 2), (196, 66), 'BLOCK CUT FOR A DUCT:\nM-101; S-001, question 18', '#c00', 'end')
    v.pline(line, stroke='#c05a00', sw=6.0, extra='stroke-opacity="0.85"')
    bf = gs.bay_facts(m)                          # the ERV's supply cuts one over the bearing wall (CMU2-34)
    v.poly([(x, bf['wall'] + bf['skew'] * (x - bf['x']) + e_) for x, e_ in ((bf['bay'][0], -1.5), (bf['bay'][1], -1.5), (bf['bay'][1], 1.5), (bf['bay'][0], 1.5))],
           fill='#c00', stroke='#c00', sw=1.0)
    gs.callout(v, (bf['x'], bf['wall']), (316, 250), 'BLOCK CUT FOR A DUCT:\nM-101; S-001, question 18', '#c00', 'end')
    e0 = m.geo['E']['p0'][0]
    on_e = [q['no'] for q in rafters if q['x'] > e0]          # N ends on wall E
    for q in rafters:                             # rafter numbers, outside the high edge
        x = q['x']
        y = st.roof_edge_y(m, x)[1] + (9 if x < 300 else 16)
        v.add(f'<circle cx="{v.X(x):.1f}" cy="{v.Y(y):.1f}" r="{5.6 * gen_cmu2.S:.1f}" fill="#fff" '
              f'stroke="{C_JOINT}" stroke-width="1.2"/>')
        v.text((x, y), str(q['no']), size=11, fill=C_JOINT, weight='bold', dy=4)
    C = '#1a5e9a'
    (b0, b1) = notch_beam(m)
    nb = gen_cmu2.notch_beam(m)
    v.poly(nb['pts'], fill='#dbe7f3', stroke=C, sw=1.6, extra='stroke-dasharray="10 4"')
    v.text(((b0[0] + b1[0]) / 2, nb['y0'] - 12),
           f'CONCRETE BEAM {fmt_in(m.t)} x {fmt_in(d.NOTCH_BEAM['depth'], 2)} (EOR)', size=11,
           fill=C, weight='bold', halo=True)
    v.text(((b0[0] + b1[0]) / 2, nb['y0'] - 22),
           f'{fmt_fi(nb["clear"])} clear, underside {fmt_fi(nb["z"])} AFF', size=9, fill=C, halo=True)
    tl = st.entry_tails(m)                        # no beam over the entry (CMU2-33)
    xm, yn = (m.geo['WR']['p0'][0] + m.geo['NB']['p0'][0]) / 2, m.geo['N']['p0'][1]
    for y_, t_, sz, wt in ((yn + 27, f'NO BEAM: RAFTERS {tl["no"][0]} TO {tl["no"][1]} RUN PAST WALL N', 11, 'bold'),
                           (yn + 18, f'{fmt_fi(tl["tail"])} past the block; S-001, question 6', 9, 'normal')):
        v.text((xm, y_), t_, size=sz, fill=C_JOINT, weight=wt, halo=True)
    spans = roof_spans(m)
    for side, x, y0_, y1_, L in spans:            # drawn N to S: the text then sits E of the line
        near = any(x - 2 < j < x + 14 for j in ties)
        gen_cmu2.dim_line(v, (x, max(y0_, y1_)), (x, min(y0_, y1_)), (-12, 0) if near else (0, 0),
                         f'{fmt_fi(L)} max. clear span ({side})', size=12, col=C)
    for x, y in ((90, 250), (300, 300), (60, 60), (330, 60)):
        v.pline([(x, y - 30), (x, y + 30)], stroke='#555', sw=1.2)
        for yy, sg in ((y + 30, -1), (y - 30, 1)):
            v.poly([(x, yy), (x - 4, yy + 8 * sg), (x + 4, yy + 8 * sg)], fill='#555',
                   stroke='none')
    for y_, t_ in ((306, 'BEARING: N block wall'), (299, '+ tie beam (high side)')):
        v.text((105, y_), t_, size=11, fill='#c05a00', weight='bold', halo=True)   # W of the D1 swing
    for off, t_ in ((45, 'BEARING: E block wall'), (37, f'+ tie beam (rafters {on_e[0]} to {on_e[-1]})')):
        v.text(m.pt('E', 250, -off), t_, size=11, fill='#c05a00', weight='bold', halo=True,
               rot=gen_cmu2.upright(m.geo['E']['h']))
    v.text((120, 158), 'BEARING LINE: 2x6 P-KIT-S + P-LV-BR; ALL RAFTERS LAP ON IT', size=11,
           fill='#c05a00', weight='bold', halo=True)
    v.text((20, -36), 'BEARING: S block walls + tie beam (low side)', size=11,
           fill='#c05a00', weight='bold', anchor='start', halo=True)
    v.deco_from = len(v.out)
    nmax, smax = spans
    roof = [
        f'Bottom to top: {d.ROOF_LAYERS[0][0].split()[0]} {fmt_in(d.ROOF_LAYERS[0][1])}; 2x10 rafters '
        f'{d.RAFTER_OC:g}" apart; 19/32" plywood, nailed as the diaphragm; underlayment; standing-seam metal (A-103).',
        f'Insulation R-{d.ROOF_R}: {gs.fin(d.ROOF_FOAM)} open-cell spray foam on the underside of the plywood, '
        'every bay, to the blocks over the walls. No roof vents. Soffits: closed, painted (A-103).',
        f'Energy code, and the R-39 roof if R-{d.ROOF_R} is refused: G-003. DECIDE BEFORE THE METAL GOES ON.']
    stock = {}                                    # boards to buy, by length: 2 ft steps, 1" to trim
    for q in rafters:
        for L in (q['n_len'], q['s_len']):
            if L:
                b_ = 2 * math.ceil((L + 1.0) / 24)
                stock[b_] = stock.get(b_, 0) + 1
    longest = max(max(q['n_len'] or 0, q['s_len']) for q in rafters)
    assert longest <= st.LUMBER_MAX, longest
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='ROOF FRAMING', sheet_sub='Rafters, bearing lines, roof layers',
        sheet_no='S-201', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu2/titleblock.py',
        source=source('First pass for the EOR.'),
        revisions=[('A', today, 'First issue')]),
        notes=[
            ('ROOF', roof),
            ('RAFTERS', [
                f'Southern Pine No. 2. Longest clear spans: {fmt_fi(nmax[4])} N of the bearing line, '
                f'{fmt_fi(smax[4])} S of it (span table: 18\'-9", wind not counted).',
                f'Lookouts, 2x10 at 24", past the first and last rafter. 2x10 along the roof edge, metal fascia over it (A-103).']),
            ('BEARING + BEAM', [
                f'N, E and S block walls + tie beam (E: rafters {on_e[0]} to {on_e[-1]}); the 2x6 bearing '
                'line (S-101).',
                'Rafters bear on the notch beam (bars: S-502, EOR). No beam over the entry.']),
            ('CONNECTIONS', [
                'S-502: a tie at both ends of every rafter. S-102: tie-downs under every third one. '
                'Sizes by the EOR for the ASCE 7-22 pressures.',
                'Data conduit holes, 4 blocks and rafter 1: E-103.']),
            ('LEGEND', ['Heavy black: roof edge. Orange: bearing line. Purple: rafters, heavier over '
                        'a tie-down; their numbers. Blue dashed: notch beam.'])])
    assert not sh['overflow'], sh['overflow']
    _place_plan_centred(sh, v, PLAN_K / gen_cmu2.S)
    dr, pen = sh['draw'], sh['pen']
    ls = sorted(stock)                            # under the plan, W
    table_block(pen, dr.x0 + 186 * U, dr.y1 - 62 * U, 'RAFTER BOARDS, 2x10, BEFORE THE END CUTS',
                ('LENGTH', *(f"{b_}'" for b_ in ls)), [('COUNT', *(str(stock[b_]) for b_ in ls))])
    return doc


C_JOINT = '#7d3cb5'


def roof_metal_spec():
    """The standing seam roof's metal, CMU2-16 (A-103)."""
    import design
    q = design.ROOF_METAL
    return [
        f'{q["name"].upper()} steel ({q["spec"]}), {q["finish"]}: panels, drip edge, fascia and trim alike.',
        'Panel, gauge and clips: by the panel\'s Florida approval, for this deck, 2:12 and the EOR\'s pressures. Underlayment, edges: A-303.',
        'No copper or lead on it or draining onto it. A barrier between it and treated wood. Keep wet '
        'mortar and EIFS base coat off; rinse spills.',
        f'Before ordering: the maker\'s warranty in writing for this address. Nearest brackish water: {q["brackish"]}.']


def eaves_spec():
    """The finished, weather-protected roof edge, all round (A-103; owner, 2026-12-26)."""
    return [
        'Edge and soffits: all by the contractor, finished before the final inspection. No bare wood left in view.',
        'EDGE: fascia of the roof\'s metal over the whole face of the 2x10, its top lapped under the drip edge, its '
        'bottom turned under.']


def soffit_spec():
    """The soffit and its paint (A-103; owner, 2026-12-26)."""
    import design
    import gen_sheets as gs
    return [
        f'Overhangs, entry and notch: {gs.fin(design.SOFFIT_T)} fiber cement, factory primed, Florida approved for the '
        'EOR\'s pressures. Stainless or hot-dip galvanized fasteners. One capped outlet, notch: M-101.',
        'PAINT: to match the EIFS, A-602.']


# solar panels are not drawn; what the roof must allow for them (A-103, notes/envelope.md)
SOLAR_LATER = ('Clamps on the seams only, no holes in the roof: aluminum, with stainless setscrews. No bare copper wire on or '
               'over the metal. No cutting or drilling over it. '
               'Before ordering the roof: its maker\'s OK in writing. Loads: S-001 question 16.',)


def write_roof_sheet(m, doc, sheet_of='1 OF 1'):
    """Append A-103, the roof plan (gen_roof's plan body) on the standard
    ANSI C sheet; corners and roof notes in the title strip (the roof's
    layers are on S-201)."""
    import datetime
    import math
    import design as d
    import gen_roof
    from cmu2_model import fmt_fi, fmt_in
    from gen_cmu2 import roof_outline
    ring = roof_outline(m)
    ref = m.geo['C_SW']['p']                      # K19, as S-101
    rows, eaves = [], []
    for rid, p, desc in gen_roof.corners(m):
        z = m.tie_top(p)
        rows.append((rid, fmt_fi(p[0] - ref[0]), fmt_fi(p[1] - ref[1]),
                     fmt_fi(z + d.ROOF_T + d.ROOF_SEAM)))
        eaves.append(f'{rid} {desc.split(" eave")[0].replace(" / ", "/")}')
    A = gen_roof.poly_area(ring) / 144
    f = math.sqrt(1 + d.ROOF_SLOPE ** 2)
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='ROOF PLAN', sheet_sub='CMU2 ADU, view from above the roof',
        sheet_no='A-103', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu2/gen_roof.py',
        source=source(),
        revisions=[('A', today, 'First issue')]),
        notes=[
            ('ROOF', [f'{d.ROOF_SLOPE * 12:g}:12 monoslope, down to plan south; '
                      f'{A:.1f} SF plan, {A * f:.1f} SF on the slope.',
                      f'Rafter roof, {fmt_in(d.ROOF_T)} thick; layers, spans: S-201. Energy code, R-39 option: G-003. Standing-seam metal '
                      f'(~{d.ROOF_SEAM:g}" seams, drawn @ {gen_roof.SEAM_OC:g}" o.c.).',
                      f'Overhang {d.ROOF_OVERHANG:g}" past the EIFS face; S edge '
                      'runs over to the BD eave line (roofs the notch); sharp eave '
                      'corners.']),
            ('CORNERS', ['From K19 (S-101). ROOF: top of seam, from FF.',
                         ('table', ('', 'E', 'N', 'ROOF'), rows),
                         'Eaves meeting at each corner: ' + ', '.join(eaves) + '.']),
            ('LEGEND', ['Heavy black: roof edge; blue: gutter, black dot: '
                        'outlet; dashed: downspout, circle: its drop (A-302); dashed grey: EIFS face.']),
            ('SOLAR PANELS LATER', list(SOLAR_LATER))])
    page, pen = sh['page'], sh['pen']
    dr = sh['draw']
    g = 6 * U
    k = place_svg(page, body_svg(gen_roof.draw(m, body_only=True)),
                  fitz.Rect(dr.x0 + 16 * U, dr.y0 + 72 * U, dr.x1 - 100 * U, dr.y1 - 76 * U),
                  k=PLAN_K / gen_roof.K)
    x, y = dr.x0 + 12 * U, dr.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    kk = gen_roof.K * k
    scale_bar(pen, x, y, kk, 10)
    for r, sec in ((fitz.Rect(dr.x1 - 274 * U, dr.y0 + 3 * U, dr.x1 - 4 * U, dr.y0 + 71 * U),
                    ('EAVES', eaves_spec())),               # over the N edge's extension line
                   (fitz.Rect(dr.x1 - 142 * U, dr.y0 + 80 * U, dr.x1 - 4 * U, dr.y0 + 270 * U),
                    ('SOFFITS', soffit_spec()))):
        rest = notes_block(pen, r, [sec])
        assert not rest, rest
    rest = notes_block(pen, fitz.Rect(dr.x0 + 190 * U, dr.y1 - 72 * U, dr.x1 - 6 * U, dr.y1 - 3 * U),
                       [('ROOF METAL', roof_metal_spec())])                  # the band under the plan
    assert not rest, rest
    assert not sh['overflow'], sh['overflow']        # strip notes must all fit
    return doc


def write_furnished_sheet(m, doc, sheet_of='Supplement 1'):
    """Append the furnished plan (gen_furnish's body: appliances, fixtures,
    furniture, door swings) on the standard ANSI C sheet."""
    import datetime
    import gen_cmu2
    import gen_furnish
    v = gen_cmu2.Svg(m, min_px=plan_px())
    gen_furnish.draw_furnished_body(v, m, plain=True)
    deco, v.out = v.out[v.deco_from:], v.out[:v.deco_from]
    gen_furnish.draw_sightlines(v, m)
    v.deco_from = len(v.out)
    v.out += deco
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='CMU2 PLAN: FURNISHED', sheet_sub='Appliances, fixtures, doors',
        sheet_no='X-1', sheet_of=sheet_of, date=today, scale=PLAN_SCALE,
        drawn=DRAWN_BY, file='cmu2/gen_furnish.py',
        source='Source: FIXTURES and DOOR_SWINGS in cmu2/design.py. '
               'Generated from it.',
        revisions=[('A', today, 'First issue')]),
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
                  k=PLAN_K / gen_cmu2.S)
    x, y = d.x0 + 12 * U, d.y1 - 12 * U
    page.draw_polyline([(x, y - 18 * U), (x + 6 * U, y - 40 * U), (x + 12 * U, y - 18 * U),
                        (x + 6 * U, y - 23 * U), (x, y - 18 * U)],
                       color=BLACK, fill=BLACK, width=0.6)
    pen.text((x + 18 * U, y - 26 * U), 'PLAN N', 9, 'tbb')
    scale_bar(pen, x, y, gen_cmu2.S * k, 10)
    if sh['overflow']:                  # strip full: the rest bottom right
        rest = notes_block(pen, fitz.Rect(d.x1 - 440 * U, d.y1 - 112 * U, d.x1 - g,
                                          d.y1 - g), sh['overflow'], cols=2)
        assert not rest, rest
    for words, fx in ((gen_furnish.SINK_LINK, gen_furnish.design.MB_SINK),
                      (gen_furnish.HB_SINK_LINK, gen_furnish.design.HB_SINK),
                      (gen_furnish.REF_LINK, gen_furnish.design.FRIDGE),
                      (gen_furnish.RANGE_LINK, gen_furnish.design.RANGE),
                      (gen_furnish.SST_LINK, gen_furnish.design.SST),
                      (gen_furnish.SST60_LINK, gen_furnish.design.SST60),
                      (gen_furnish.SHELF_LINK, gen_furnish.design.SHELF),
                      (gen_furnish.KSINK_LINK, gen_furnish.design.KSINK),
                      (gen_furnish.TOILET_LINK, gen_furnish.design.TOILET),
                      (gen_furnish.WASHER_LINK, gen_furnish.design.WASHER),
                      (gen_furnish.DRYER_LINK, gen_furnish.design.DRYER)):
        hits = page.search_for(words)                 # the note's words link too
        assert hits, words
        for q in hits:
            page.insert_link({'kind': fitz.LINK_URI, 'from': q, 'uri': fx['url']})
            page.draw_line(q.bl - (0, 1.5), q.br - (0, 1.5), color=(0.05, 0.25, 0.7), width=0.7)
    return sh


TAPE_RATIO = 64                  # X-2 stake outline


def write_tape_sheet(m, doc, sheet_of='Supplement 2'):
    """Append the corner-stake tape-distance table (gen_stakes) on the
    standard ANSI C sheet: the table fills the drawing area's width inside
    1/2" borders (top, left, right); the labelled stake outline is centred in
    the space below it at 3/16" = 1'-0"; stake descriptions in the title strip."""
    import datetime
    import math
    import design as d
    import gen_stakes
    from cmu2_model import fmt_fi
    from gen_cmu2 import offset_outline
    env = d.INSUL_T + d.EIFS_T
    stc = gen_stakes.stakes(m, -env)
    ids = [s[0] for s in d.CORNER_STAKES]
    desc = {s[0]: s[1] for s in d.CORNER_STAKES}
    nbr = {frozenset(pr) for pr in zip(ids, ids[1:] + ids[:1])}
    today = datetime.date.today().isoformat()
    sh = new_sheet(doc, dict(
        sheet_title='CORNER STAKE TAPE DISTANCES', sheet_sub='EIFS face, corner to corner',
        sheet_no='X-2', sheet_of=sheet_of, date=today,
        scale=scale_name(TAPE_RATIO),
        drawn=DRAWN_BY, file='cmu2/gen_stakes.py',
        source='Stakes: CORNER_STAKES in cmu2/design.py. Generated from it.',
        revisions=[('A', today, 'First issue')]),
        notes=[('STAKES', [f'{sid}: {desc[sid]}' for sid in ids]),
               ('NOTES', ['Bold = adjacent corners (perimeter).',
                          'Each corner is the exact intersection of two extended '
                          f'EIFS faces ({d.INSUL_T:g}" insulation + {d.EIFS_T:g}" '
                          f'EIFS coats = {env:g}" outside the block face).',
                          'Blue dashed: the extended faces, from the wall to the '
                          'stake. Plan north up (sheet axes).',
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
    k = 72 / TAPE_RATIO                              # page pt per real inch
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


SET_NAME = 'cmu2_set_ansic.pdf'
PART_NAME = 'cmu2_{}_ansic.pdf'       # gen_sheets.PARTS
REFERENCE_NAME = PART_NAME.format('reference')      # the X sheets, gen_sheets.SUPPLEMENTS


def link_words(page, patterns, url, underline=False):
    """PDF links over the words that match any of the patterns, one per line of
    text; nothing is drawn but a blue underline if asked.  Returns the number of matches."""
    words, text, at = page.get_text('words', sort=False), '', []
    for w in words:
        at.append((len(text), w))
        text += w[4].replace('\xad', '-').replace('\xa0', ' ') + ' '
    n = 0
    for pat in patterns:
        for hit in re.finditer(pat, text):
            n += 1
            lines = {}
            for i, w in at:
                if i < hit.end() and i + len(w[4]) > hit.start():
                    lines[w[5:7]] = lines.get(w[5:7], fitz.Rect(w[:4])) | fitz.Rect(w[:4])
            for r in lines.values():
                page.insert_link({'kind': fitz.LINK_URI, 'from': r, 'uri': url})
                if underline:
                    page.draw_line(r.bl - (0, 1.5), r.br - (0, 1.5), color=(0.05, 0.25, 0.7), width=0.7)
    return n


def write_set(m, path):
    """All ANSI C drawing sheets as pages of one PDF, in sheet order
    (gen_sheets.SHEETS): cover, site plan, structural (S), architectural (A: plans,
    elevations, section, baths, shower, schedule), plumbing (P), mechanical (M) and
    electrical (E).  The reference sheets X are a PDF of their own (write_reference)."""
    import gen_build
    import gen_coves
    import gen_elev
    import gen_flash
    import gen_general
    import gen_hpwh
    import gen_laundry
    import gen_section
    import gen_sheets as gs
    import gen_shower
    import gen_site
    import gen_struct as st
    import gen_trees
    import gen_under
    nos = [no for no, _title in gs.SHEETS]
    n = len(nos)
    of = lambda no: f'{nos.index(no) + 1} OF {n}'
    part = lambda f, k: lambda m, doc, sheet_of: f(m, doc, sheet_of, k)
    doc = fitz.open()
    for no, w in (
            ('G-001', gs.write_cover), ('G-002', gen_general.write_owner),
            ('G-003', gen_general.write_energy), ('G-004', gen_general.write_checks), ('C-101', gen_site.write_site_plan),
            ('C-102', gen_trees.write_trees),
            ('S-001', st.write_struct_notes), ('S-101', write_foundation_sheet),
            ('S-102', st.write_slab_steel), ('S-201', write_roof_framing_sheet),
            ('S-301', part(st.write_wall_steel, 1)), ('S-302', part(st.write_wall_steel, 2)),
            ('S-501', part(st.write_details, 1)), ('S-502', part(st.write_details, 2)),
            ('A-101', write_rooms_sheet), ('A-102', write_course2_sheet), ('A-103', write_roof_sheet),
            ('A-104', gs.write_doors), ('A-105', gen_coves.write_coves), ('A-106', gen_build.write_framing), ('A-201', gen_elev.write_ansic),
            ('A-301', gen_section.write_wall_section), ('A-302', gen_elev.write_ext_details), ('A-303', gen_flash.write_flashing), ('A-401', gs.write_grab_bars),
            ('A-402', gen_laundry.write_laundry), ('A-403', gen_coves.write_stud_bays), ('A-404', gen_build.write_kitchen),
            ('A-501', gs.write_shower), ('A-601', gs.write_schedule), ('A-602', gen_general.write_finishes),
            ('A-603', gen_build.write_fixtures),
            ('P-101', gs.write_plumbing), ('P-102', gs.write_dwv), ('P-103', gen_shower.write_shower_piping),
            ('P-104', gen_under.write_under_slab),
            ('M-101', gs.write_erv), ('M-102', gs.write_minisplit), ('M-103', gen_hpwh.write_hpwh),
            ('E-101', gs.write_electrical), ('E-102', gs.write_lighting), ('E-103', gs.write_alarms_data)):
        if no == 'A-201':                             # two sheets, A-201 and A-202
            w(m, doc, lambda i: of(nos[nos.index('A-201') + i]))
            continue
        assert len(doc) == nos.index(no), (no, len(doc))
        sh = w(m, doc, of(no))
        if isinstance(sh, dict):                      # strip notes that did not fit were placed
            assert not sh['overflow'], (no, sh['overflow'])
    return _save_sheets(doc, path, gs.SHEETS)


def write_reference(m, path):
    """The reference sheets (gen_sheets.SUPPLEMENTS) as pages of one PDF, outside the set and its
    n OF N numbering: X-1 (furnished plan), X-2 (stake tape distances), X-3 (notch screen wall),
    X-4 (A-101 with the clearance circles), and the projects put off: X-5 (roof water pipe),
    X-6 (heat pump water heater), X-7 (LED strips), X-8 (panel seal, window motors, closet doors).  X-9: the septic layout proposed to its designer;
    X-10: its alternate with the tank at the office wall, the house moved."""
    import gen_hpwh
    import gen_later
    import gen_notch
    import gen_septic
    import gen_sheets as gs
    import gen_site
    doc = fitz.open()
    write_furnished_sheet(m, doc, 'Reference')
    write_tape_sheet(m, doc, 'Reference')
    ns = gen_notch.write_notch_screen(m, doc, 'Reference')
    assert not ns['overflow'], ns['overflow']
    write_clearance_sheet(m, doc, 'Reference')
    for w in (gen_site.write_later_drain, lambda *a: gen_hpwh.write_hpwh(*a, later=True),
              lambda *a: gs.write_lighting(*a, later=True), gen_later.write_later_small, gen_septic.write_septic,
              gen_septic.write_wall_tank):
        sh = w(m, doc, 'Reference')
        assert not sh['overflow'], sh['overflow']
    doc.set_metadata({'title': 'CMU2 ADU, reference sheets'})
    return _save_sheets(doc, path, gs.SUPPLEMENTS)


def _save_sheets(doc, path, sheets):
    """Save doc, a page per (number, title) of sheets, in that order."""
    assert len(doc) == len(sheets), (len(doc), len(sheets))
    for pg, (no, _title) in zip(doc, sheets):
        assert no in pg.get_text().replace('\xad', '-'), (no, pg.number)
    return save(doc, path)


def write_parts(path):
    """The set at path cut into the PDFs the City takes separately (gen_sheets.PARTS), next
    to it: the same pages, not drawn again."""
    import gen_sheets as gs
    nos = [no for no, _title in gs.SHEETS]
    assert sorted(k for _n, ks in gs.PARTS for k in ks) == sorted({no[0] for no in nos})
    out = []
    for name, letters in gs.PARTS:
        doc = fitz.open(path)
        doc.select([i for i, no in enumerate(nos) if no[0] in letters])
        doc.set_metadata({'title': f'CMU2 ADU, {name} plans'})
        out.append(os.path.join(os.path.dirname(path), PART_NAME.format(name)))
        doc.save(out[-1], garbage=4, deflate=True)
        doc.close()
    return out


def write_blank(m):
    """gen_cmu2.py --all hook: the blank sheet format."""
    p = write_template(os.path.join(HERE, 'out', 'cmu2_sheet_template_ansic.pdf'))
    assert min_font_pt(p) >= MIN_PT - 1e-3, (p, min_font_pt(p))


def write(m):
    """gen_cmu2.py hook: the ANSI C sheet set, its parts, and the reference sheets."""
    out = os.path.join(HERE, 'out')
    p = write_set(m, os.path.join(out, SET_NAME))
    for q in (p, write_reference(m, os.path.join(out, REFERENCE_NAME))):
        assert min_font_pt(q) >= MIN_PT - 1e-3, (q, min_font_pt(q))
    write_parts(p)
