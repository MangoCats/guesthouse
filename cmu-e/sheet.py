"""The drawing sheets: ANSI C (22 x 17 in) landscape, a bold border and a title strip.

The format also prints on 11x17 (reduced to 64.7%).  Rules it keeps:
  * every piece of text is at least MIN_PT (8 pt) when printed on 11x17, so
    MIN_PT * U = 12.36 pt on the ANSI C page; min_font_pt() checks a finished PDF;
  * it reads in black and white: color is only an accent;
  * the paper stays white.

Page: border with a 1" binding margin on the left; a 4.50" title strip on the right;
the drawing area is exactly 16.000" x 16.000".

A drawing goes on a sheet through a View: plan inches in, page points out, at a scale
that a printed triangular scale has.  Every text is recorded (Pen.rec), so
overlaps() can find words that run into each other or off the sheet.
"""
import functools
import math
import os
import re
import subprocess

import fitz

import links

HERE = os.path.dirname(os.path.abspath(__file__))
BRAND = os.path.join(HERE, 'brand')

PAGE_W, PAGE_H = 22 * 72.0, 17 * 72.0    # ANSI C, landscape
PRINT_W, PRINT_H = 17 * 72.0, 11 * 72.0  # 11x17 (tabloid), landscape
U = 17 / 11                               # ANSI C pt per 11x17 printed pt
MIN_PT = 8.0                              # smallest text, printed on 11x17: the normal text
STATUS_PT = MIN_PT + 1                    # the status line of each sheet ("First pass ..."), bold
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
    'ar': ('arial.ttf', 'helv'),          # words on the drawings
    'arb': ('arialbd.ttf', 'hebo'),
}

DRAWN_BY = 'Claude Opus 5.6'     # DRAWN credit on every sheet

SET_FILE = 'cmue_set_ansic.pdf'     # the FILE box of every permit sheet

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


DEFAULTS = dict(
    company='MangoCats',
    project=['ADU, CMU-E', '11910 Hood Landing Rd.'],
    sheet_title='SHEET TITLE', sheet_sub='', sheet_no='X-000', sheet_of='',
    scale='AS NOTED', date='', drawn=DRAWN_BY, checked='', version='', file='',
    status='First pass, not for construction.', revisions=[], notes_title='NOTES',
)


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
        path, font = _font(name)
        if path:
            page.insert_font(fontname=name, fontfile=path)
        out[name] = (name if path else base, font)
    return out


@functools.lru_cache(maxsize=None)
def _font(name):
    """(file or None, the font) of one of the sheet fonts."""
    ff, base = _FONTS[name]
    path = os.path.join(os.environ.get('WINDIR', r'C:\Windows'), 'Fonts', ff)
    return (path, fitz.Font(fontfile=path)) if os.path.exists(path) else (None, fitz.Font(base))


@functools.lru_cache(maxsize=None)
def _unit_width(name, s):
    return _font(name)[1].text_length(s, fontsize=1)


class Pen:
    """Text and lines on a page; sizes and line widths are given in 11x17
    print points and drawn at u page points each (u = U on the ANSI C
    page, 1 on the title strip, which is placed at U)."""
    def __init__(self, page, u=1.0):
        self.page = page
        self.u = u
        self.f = _fonts(page)
        self.rec = []                     # (Rect, text) of every text written, page points

    def width(self, s, font, size):
        return size * _unit_width(font, s)

    def text(self, p, s, size, font='tb', color=BLACK, align='left', **kw):
        assert size >= MIN_PT, (s, size)
        size *= self.u
        w = self.width(s, font, size)
        x = p[0] - (w / 2 if align == 'center' else w if align == 'right' else 0)
        self.page.insert_text((x, p[1]), s, fontname=self.f[font][0],
                              fontsize=size, color=color, **kw)
        self.rec.append((fitz.Rect(x, p[1] - 0.74 * size, x + w, p[1] + 0.05 * size), s))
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

    def wrap(self, s, width, font='tb', size=MIN_PT):
        """s in lines that fit width."""
        out, line = [], ''
        for word in s.split():
            t = (line + ' ' + word).strip()
            if line and self.width(t, font, size) > width:
                out.append(line)
                line = word
            else:
                line = t
        return out + [line]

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
    Pen(page, U).rect(FRAME, 1.6)                         # bold border
    sdoc = fitz.open()
    spage = sdoc.new_page(width=STRIP_W / U, height=STRIP.height / U)
    overflow = _strip(Pen(spage), f, notes)
    page.show_pdf_page(STRIP, sdoc, 0)
    return dict(page=page, draw=fitz.Rect(DRAW), pen=Pen(page, U), overflow=overflow)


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
    k, hs = cells[-1][1].rfind('_') + 1, [27, 27, 27]
    if pen.width(cells[-1][1], 'tb', MIN_PT) > sw / 2 - 7:  # a file name too long for one line
        cells[-1], hs[2] = ('file', cells[-1][1][:k] + '\n' + cells[-1][1][k:]), 37
    r = box_up(sum(hs))                                    # fields
    xm = x0 + sw / 2
    for i, (k, v) in enumerate(cells):
        cr = fitz.Rect(x0 if i % 2 == 0 else xm, r.y0 + sum(hs[:i // 2]),
                       xm if i % 2 == 0 else x1, r.y0 + sum(hs[:i // 2 + 1]))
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
    if f['status']:                                        # foot of the notes: bold, centered, one size over the normal text
        lines, lead = pen.wrap(f['status'], sw - 10, 'tbb', STATUS_PT), 1.22 * STATUS_PT
        assert len(lines) <= 2, f['status']
        for i, s in enumerate(lines):
            pen.text((x0 + sw / 2, yb - 13 + lead * (i + .5 - len(lines) / 2) + .36 * STATUS_PT), s, STATUS_PT, 'tbb', align='center')
        notes_r.y1 = yb - 26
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


def table_block(pen, x, y, head, cols, rows, size=MIN_PT, width=None, spacing=1.5, pages=None, mark=None):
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
            q = (xx + pad, yy + lead - (lead - sz) / 2 - 1.5 * u)
            pen.text(q, str(c), size, 'tbb' if j == 0 else 'tb')
            if pages and pages.get((j - 1, i)):
                mark(q, pen.width(str(c), 'tb', sz), sz, pages[j - 1, i])
            xx += ws[i]
        yy += lead
        pen.line((x, yy), (x + W, yy), 0.8 if j == 0 else 0.4)
    pen.line((x, top), (x + W, top), 0.8)
    xx = x
    for w in [0] + ws:
        xx += w
        pen.line((xx, top), (xx, yy), 0.4)
    return W, yy - y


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
    doc.save(path, garbage=4, deflate=True)
    return path


def min_font_pt(path_or_doc):
    """Smallest text size over every page, in points as printed on 11x17
    landscape (each page reduced / enlarged to fit)."""
    doc = fitz.open(path_or_doc) if isinstance(path_or_doc, str) else path_or_doc
    sizes = [s['size'] * min(PRINT_W / pg.rect.width, PRINT_H / pg.rect.height)
             for pg in doc for b in pg.get_text('dict')['blocks']
             for ln in b.get('lines', ()) for s in ln['spans'] if s['text'].strip()]
    return min(sizes) if sizes else None


# ---------------------------------------------------------------- lengths in words

def _frac(n, d):
    while n and n % 2 == 0:
        n, d = n // 2, d // 2
    return f'{n}/{d}'


def fin(v, den=16):
    """Inches: 41.75 -> 41-3/4\"."""
    t = round(abs(v) * den)
    w, r = divmod(t, den)
    s = (f'{w}-{_frac(r, den)}' if w and r else _frac(r, den) if r else f'{w}') + '"'
    return '-' + s if v < 0 and t else s


def fi(v, den=16):
    """Feet and inches: 163.125 -> 13'-7 1/8\"."""
    t = round(abs(v) * den)
    ft, r = divmod(t, 12 * den)
    w, r = divmod(r, den)
    s = f"{ft}'-{w}" + (f' {_frac(r, den)}' if r else '') + '"'
    return '-' + s if v < 0 and t else s


# ---------------------------------------------------------------- drawings

GREEN, RED, BLUE, GREY = '#0b5d3b', '#a01818', '#1f4fa3', '#777777'
ORANGE, PURPLE, BROWN, TEAL = '#c25a00', '#7a2fa0', '#8a5a14', '#006b80'
MAGENTA, INDIGO, STEEL = '#b0206a', '#3f51b5', '#c62828'
BLOCK_F, CONC_F, FOAM_F, EIFS_F = '#dcdcdc', '#e9cf92', '#f7cbd2', '#9a9a9a'
WOOD_F, PLY_F, SOIL_F, INS_F, METAL_F = '#f0dfbd', '#e8c98f', '#efe6d2', '#fbeaf0', '#8d9aa5'
LINK = (0.05, 0.25, 0.7)              # the underline of words that open a page
DASH, DOT, DASHDOT, FINE = '[5 3] 0', '[1.5 2] 0', '[8 2.5 2 2.5] 0', '[3 2] 0'


def _c(col):
    return None if col is None else rgb(col) if isinstance(col, str) else col


def quad(x, y, w, size, ang=0.0):
    """The box round a text whose baseline starts at (x, y), page points, y down."""
    c, s = math.cos(math.radians(ang)), math.sin(math.radians(ang))
    return [(x + a * c + b * s, y - a * s + b * c)
            for a, b in ((0, -0.74 * size), (w, -0.74 * size), (w, 0.06 * size), (0, 0.06 * size))]


class View:
    """A drawing at 1:ratio.  The point (x0, y0), inches, falls on the page point (ox, oy); x runs right,
    y runs up.  Line widths are page points; text sizes are points as printed on 11x17."""

    def __init__(self, sh, ox, oy, ratio, x0=0.0, y0=0.0, site=False):
        scale_name(ratio, site)
        self.sh, self.pen, self.page = sh, sh.pen, sh.page
        self.o, self.p0, self.k, self.ratio = (ox, oy), (x0, y0), 72.0 / ratio, ratio
        self.shape = self.page.new_shape()
        self.halos, self.words = [], []
        sh.views.append(self)

    # -- coordinates
    def __call__(self, p):
        return (self.o[0] + (p[0] - self.p0[0]) * self.k, self.o[1] - (p[1] - self.p0[1]) * self.k)

    # -- shapes
    def _end(self, color, w, dash, fill, op, close=False, cap=0):
        self.shape.finish(color=_c(color), width=w if color else 0, dashes=dash, fill=_c(fill), closePath=close,
                          fill_opacity=op, stroke_opacity=1, lineCap=cap, lineJoin=1 if cap else 0)

    def line(self, *pts, c='#000000', w=0.6, dash=None):
        pts = pts[0] if len(pts) == 1 else pts
        q = [self(p) for p in pts]
        self.shape.draw_polyline(q)
        self._end(c, w, dash, None, 1)

    def poly(self, pts, c='#000000', w=0.6, fill=None, dash=None, op=1.0):
        q = [self(p) for p in pts]
        self.shape.draw_polyline(q + q[:1])
        self._end(c, w, dash, fill, op, True)

    def rect(self, x, y, w_, h_, c='#000000', w=0.6, fill=None, dash=None, op=1.0):
        self.poly([(x, y), (x + w_, y), (x + w_, y + h_), (x, y + h_)], c, w, fill, dash, op)

    def box(self, x0, y0, x1, y1, **k):
        self.rect(min(x0, x1), min(y0, y1), abs(x1 - x0), abs(y1 - y0), **k)

    def circle(self, p, r, c='#000000', w=0.6, fill=None, dash=None, op=1.0):
        self.shape.draw_circle(self(p), max(r * self.k, 0.2))
        self._end(c, w, dash, fill, op, True)

    def dot(self, p, r=2.2, c='#000000', fill='#000000', w=0.6):
        """A mark of r page points, whatever the scale."""
        self.circle(p, r / self.k, c, w, fill)

    def arc(self, p, r, a0, a1, c='#000000', w=0.6, dash=None, n=None):
        n = n or max(6, int(abs(a1 - a0) / 5))
        self.line([(p[0] + r * math.cos(math.radians(a0 + (a1 - a0) * i / n)),
                    p[1] + r * math.sin(math.radians(a0 + (a1 - a0) * i / n))) for i in range(n + 1)], c=c, w=w, dash=dash)

    def ellipse(self, p, rx, ry, rot=0.0, c='#000000', w=0.6, fill=None, n=40, a0=0, a1=360):
        cr, sr = math.cos(math.radians(rot)), math.sin(math.radians(rot))
        pts = []
        for i in range(n + 1):
            t = math.radians(a0 + (a1 - a0) * i / n)
            u, v = rx * math.cos(t), ry * math.sin(t)
            pts.append((p[0] + u * cr - v * sr, p[1] + u * sr + v * cr))
        (self.poly if abs(a1 - a0) >= 360 else self.line)(pts, c=c, w=w, **({'fill': fill} if abs(a1 - a0) >= 360 else {}))

    def hatch(self, pts, gap=4.0, ang=45.0, c='#999999', w=0.35):
        """Parallel lines `gap` page points apart inside a convex or simple polygon."""
        t = math.radians(ang)
        d_, n_ = (math.cos(t), math.sin(t)), (-math.sin(t), math.cos(t))
        g = gap / self.k
        s = [p[0] * n_[0] + p[1] * n_[1] for p in pts]
        v = math.floor(min(s) / g) * g + g / 2
        while v < max(s):
            xs = []
            for a, b in zip(pts, list(pts[1:]) + [pts[0]]):
                sa, sb = a[0] * n_[0] + a[1] * n_[1] - v, b[0] * n_[0] + b[1] * n_[1] - v
                if (sa < 0) != (sb < 0):
                    f = sa / (sa - sb)
                    q = (a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f)
                    xs.append(q[0] * d_[0] + q[1] * d_[1])
            xs.sort()
            for a, b in zip(xs[::2], xs[1::2]):
                self.shape.draw_line(self((a * d_[0] + v * n_[0], a * d_[1] + v * n_[1])), self((b * d_[0] + v * n_[0], b * d_[1] + v * n_[1])))
            v += g
        self._end(c, w, None, None, 1)

    # -- words
    def width(self, s, size=MIN_PT, bold=False):
        return self.pen.width(s, 'arb' if bold else 'ar', size * U)

    def text(self, p, s, size=MIN_PT, c='#000000', bold=False, align='center', ang=0.0, d=(0, 0), halo=True, lead=1.15):
        """s at p (inches) moved by d (page points, y up); lines split at \\n, the block centered on p in height."""
        assert size >= MIN_PT, (s, size)
        x, y = self(p)
        self.text_at((x + d[0], y - d[1]), s, size, c, bold, align, ang, halo, lead)

    def text_at(self, q, s, size=MIN_PT, c='#000000', bold=False, align='center', ang=0.0, halo=True, lead=1.15):
        sz, font, lines = size * U, 'arb' if bold else 'ar', str(s).split('\n')
        ca, sa = math.cos(math.radians(ang)), math.sin(math.radians(ang))
        n = len(lines)
        for i, ln in enumerate(lines):
            if not ln:
                continue
            w = self.pen.width(ln, font, sz)
            u = {'center': -w / 2, 'left': 0.0, 'right': -w}[align]
            v = (i - (n - 1) / 2) * sz * lead + 0.36 * sz              # down the page, across the reading direction
            x, y = q[0] + u * ca + v * sa, q[1] - u * sa + v * ca
            if halo:
                a = [(x + p_ * ca + r_ * sa, y - p_ * sa + r_ * ca) for p_, r_ in ((-1, -0.80 * sz), (w + 1, -0.80 * sz), (w + 1, 0.14 * sz), (-1, 0.14 * sz))]
                self.halos.append(a)
            self.words.append(((x, y), ln, font, sz, _c(c), ang))
            self.pen.rec.append((quad(x, y, w, sz, ang), ln))

    def dim(self, a, b, off=0.0, s=None, size=MIN_PT, at=0.5, c=GREEN, ext=True, above=True, d=(0, 0), w=0.5, bold=True, tick=True, den=16):
        """A dimension from a to b (inches), its line `off` inches to the left of a -> b."""
        L = math.dist(a, b)
        ux, uy = (b[0] - a[0]) / L, (b[1] - a[1]) / L
        nx, ny = -uy, ux
        p, q = (a[0] + nx * off, a[1] + ny * off), (b[0] + nx * off, b[1] + ny * off)
        if ext and off:
            g = math.copysign(3 / self.k, off)
            for e, f in ((a, p), (b, q)):
                self.line((e[0] + nx * g, e[1] + ny * g), (f[0] + nx * g, f[1] + ny * g), c=c, w=0.3)
        self.line(p, q, c=c, w=w)
        if tick:
            t = 3.2 / self.k
            for e in (p, q):
                self.line((e[0] - (ux + nx) * t / 1.4, e[1] - (uy + ny) * t / 1.4), (e[0] + (ux + nx) * t / 1.4, e[1] + (uy + ny) * t / 1.4), c=c, w=1.0)
        s = fi(L, den) if s is None else s
        if not s:
            return
        ang = math.degrees(math.atan2(uy, ux))
        if ang > 90.01 or ang <= -89.99:
            ang += 180 if ang < 0 else -180
        up = (0.62 * size * U) * (1 if above else -1)
        m = (p[0] + (q[0] - p[0]) * at, p[1] + (q[1] - p[1]) * at)
        t = math.radians(ang)
        self.text(m, s, size, c, bold, 'center', ang, (d[0] - math.sin(t) * up, d[1] + math.cos(t) * up))

    def lead(self, p, q, s, c='#333333', size=MIN_PT, align=None, bold=False, dot=True, elbow=6.0, w=0.45):
        """Words at q (inches) with a line to p; align: which end of the words the line meets."""
        P, Q = self(p), self(q)
        align = align or ('left' if Q[0] >= P[0] else 'right')
        e = elbow if align == 'left' else -elbow
        self.shape.draw_polyline([P, (Q[0] - e, Q[1]) if abs(Q[0] - P[0]) > elbow else Q, Q])
        self._end(c, w, None, None, 1)
        if dot:
            self.shape.draw_circle(P, 1.6)
            self._end(c, 0.3, None, c, 1, True)
        self.text_at((Q[0] + (3 if align == 'left' else -3), Q[1]), s, size, c, bold, align)

    def tag(self, p, s, c=BLUE, r=9.0, size=MIN_PT, d=(0, 0), fill='#ffffff'):
        """A number in a circle of r page points."""
        x, y = self(p)
        q = (x + d[0], y - d[1])
        s = str(s)
        r = max(r, self.width(s, size) / 2 + 2.5)
        self.shape.draw_circle(q, r)
        self._end(c, 0.7, None, fill, 1, True)
        self.text_at(q, s, size, c, halo=False)
        if c == BROWN and s.isdigit() and int(s) in links.BY_NO:                   # brown numbers are those of A-603
            self.sh.areas.append((fitz.Rect(q[0] - r, q[1] - r, q[0] + r, q[1] + r), links.BY_NO[int(s)]))

    def link(self, x0, y0, x1, y1, url):
        """A click on this box (inches) opens the page; nothing is drawn."""
        if url:
            a, b = self((x0, y0)), self((x1, y1))
            self.sh.areas.append((fitz.Rect(min(a[0], b[0]), min(a[1], b[1]), max(a[0], b[0]), max(a[1], b[1])), url))

    def arrow(self, a, b, c='#000000', w=0.9, head=7.0):
        A, B = self(a), self(b)
        L = math.dist(A, B) or 1
        ux, uy = (B[0] - A[0]) / L, (B[1] - A[1]) / L
        self.shape.draw_line(A, (B[0] - ux * head * 0.8, B[1] - uy * head * 0.8))
        self._end(c, w, None, None, 1)
        h = head * 0.32
        self.shape.draw_polyline([(B[0] - ux * head - uy * h, B[1] - uy * head + ux * h), B, (B[0] - ux * head + uy * h, B[1] - uy * head - ux * h),
                                  (B[0] - ux * head - uy * h, B[1] - uy * head + ux * h)])
        self._end(c, 0.3, None, c, 1, True)

    def done(self):
        for h in self.halos:
            self.shape.draw_polyline(h + h[:1])
            self.shape.finish(color=None, width=0, fill=(1, 1, 1), fill_opacity=0.82, closePath=True)
        self.shape.commit()
        for (x, y), ln, font, sz, col, ang in self.words:
            kw = {'morph': (fitz.Point(x, y), fitz.Matrix(ang))} if ang else {}
            self.page.insert_text((x, y), ln, fontname=self.pen.f[font][0], fontsize=sz, color=col, **kw)


class Sheet:
    """One sheet of the set; draw on it through views, notes and tables, then done()."""

    def __init__(self, doc, no, title, sub='', scale='None', notes=(), sheet_of='', date='', file=''):
        f = dict(sheet_no=no, sheet_title=title, sheet_sub=sub, scale=scale, sheet_of=sheet_of, date=date, file=file,
                 revisions=[('A', date, 'First issue')])
        if no.startswith('S-'):
            f['status'] = 'First pass for the EOR: S-001.'
        if no.startswith('X-'):
            f['status'] = 'Reference, not part of the permit set.'
        r = new_sheet(doc, f, notes)
        assert not r['overflow'], (no, 'strip notes too long', r['overflow'])
        self.no, self.title, self.page, self.pen, self.views = no, title, r['page'], r['pen'], []
        self.box = fitz.Rect(DRAW.x0 + 12, DRAW.y0 + 12, DRAW.x1 - 12, DRAW.y1 - 12)
        self.links, self.areas = list(links.WORDS), []

    def view(self, ox, oy, ratio, x0=0.0, y0=0.0, site=False):
        """ox, oy: page points from the drawing area's top left."""
        return View(self, DRAW.x0 + ox, DRAW.y0 + oy, ratio, x0, y0, site)

    def head(self, x, y, s, sub=None, no=None):
        """A drawing's title, x and y in points from the drawing area's top left."""
        p = (DRAW.x0 + x, DRAW.y0 + y)
        s = f'{no}  {s}' if no else s
        w = self.pen.text(p, s, 10, 'tbb')
        if sub:
            self.pen.text((p[0], p[1] + 14), sub, MIN_PT)
        return w

    def notes(self, x, y, w, h, sections, cols=1):
        """Paragraphs in a box, points from the drawing area's top left; all must fit.  Returns the y reached."""
        out = {}
        r = fitz.Rect(DRAW.x0 + x, DRAW.y0 + y, DRAW.x0 + x + w, DRAW.y0 + y + h)
        rest = notes_block(self.pen, r, sections, cols=cols, out=out)
        assert not rest, (self.no, 'notes too long for their box', rest)
        return out['y'] - DRAW.y0

    def table(self, x, y, head, cols, rows, widths=None, width=None, pages=None):
        """A ruled table; widths (points) wrap the cells; pages: {(row, column): url}.  Returns (width, height)."""
        pages = pages or {}
        pen, u = self.pen, U
        sz, pad = MIN_PT * u, 4 * u
        rows = [[str(c) for c in r] for r in rows]
        assert all(len(r) == len(cols) for r in rows), (self.no, head, [r for r in rows if len(r) != len(cols)])
        X, Y = DRAW.x0 + x, DRAW.y0 + y
        if widths is None:
            return table_block(pen, X, Y, head, cols, rows, width=width, pages=pages, mark=self.mark)

        def wrap(s, w, font):
            out = []
            for part in s.split('\n'):
                line = ''
                for word in part.split(' '):
                    t = (line + ' ' + word).strip()
                    if line and pen.width(t, font, sz) > w:
                        out.append(line)
                        line = word
                    else:
                        line = t
                out.append(line)
            for ln in out:
                assert pen.width(ln, font, sz) <= w + 1, (self.no, head, 'word wider than its column', ln)
            return out
        widths = list(widths)
        need = [max(pen.width(t, 'tbb' if j == 0 else 'tb', sz) for j, r in enumerate([cols] + rows) for t in r[i].split() or ['']) + 2 * pad + .5
                for i in range(len(cols))]                          # no column narrower than its longest word: the others give the room
        for i, n in enumerate(need):
            while widths[i] < n:
                k = max(range(len(cols)), key=lambda q: widths[q] - need[q])
                g = min(n - widths[i], widths[k] - need[k])
                assert g > .01, (self.no, head, 'table too narrow by', n - widths[i])
                widths[i], widths[k] = widths[i] + g, widths[k] - g
        yy = Y
        if head:
            yy += sz + 2 * u
            pen.text((X, yy), head, MIN_PT + 1, 'tbb')
            yy += 4 * u
        top, W, lead = yy, sum(widths), sz * 1.2
        pen.line((X, yy), (X + W, yy), 0.8)
        for j, r in enumerate([cols] + rows):
            font = 'tbb' if j == 0 else 'tb'
            cells = [wrap(c, w - 2 * pad, font) for c, w in zip(r, widths)]
            h = max(len(c) for c in cells) * lead + 3.2 * u
            xx = X
            for k, (c, w) in enumerate(zip(cells, widths)):
                for i, ln in enumerate(c):
                    q = (xx + pad, yy + 1.2 * u + lead * (i + 0.80))
                    pen.text(q, ln, MIN_PT, font)
                    if ln and pages.get((j - 1, k)):
                        self.mark(q, pen.width(ln, font, sz), sz, pages[j - 1, k])
                xx += w
            yy += h
            pen.line((X, yy), (X + W, yy), 0.8 if j == 0 else 0.4)
        xx = X
        for w in [0] + list(widths):
            xx += w
            pen.line((xx, top), (xx, yy), 0.4)
        assert yy <= DRAW.y1 and X + W <= DRAW.x1 + 1, (self.no, head, 'table off the sheet', yy - DRAW.y0, X + W - DRAW.x0)
        return W, yy - Y

    def north(self, x, y, ang=0.0, s='PLAN N'):
        """An arrow up the page (or turned clockwise by ang degrees)."""
        p, t = (DRAW.x0 + x, DRAW.y0 + y), math.radians(ang)
        r = lambda a, b: (p[0] + a * math.cos(t) + b * math.sin(t), p[1] + a * math.sin(t) - b * math.cos(t))
        self.page.draw_line(r(0, -16), r(0, 10), color=BLACK, width=1.4)
        self.page.draw_polyline([r(-8, 2), r(0, 24), r(8, 2)], color=BLACK, fill=BLACK, width=0.5, closePath=True)
        q = r(0, 34) if ang else (p[0] + 14, p[1] + 4)
        self.pen.text((q[0], q[1] + (4 if ang else 0)), s, 8, 'tbb', align='center' if ang else 'left')

    def bar(self, x, y, ratio, feet=10):
        scale_bar(self.pen, DRAW.x0 + x, DRAW.y0 + y, 72 / ratio, feet)

    def link(self, pattern, url):
        """Words on this sheet that match open the page, besides the names in links.py."""
        self.links.append((re.compile(pattern), url))

    def mark(self, p, w, sz, url):
        """A link over w points of words whose baseline starts at p, underlined blue."""
        self.areas.append((fitz.Rect(p[0], p[1] - .8 * sz, p[0] + w, p[1] + .2 * sz), url))
        self.page.draw_line((p[0], p[1] + .13 * sz), (p[0] + w, p[1] + .13 * sz), color=LINK, width=.6)

    def done(self):
        for v in self.views:
            v.done()
        taken = [r for r, _ in self.areas]
        for r, url in sorted(self.areas, key=lambda a: -a[0].get_area()):              # the smaller one lies on top
            if not (r & self.page.rect).is_empty:
                self.page.insert_link({'kind': fitz.LINK_URI, 'from': r, 'uri': url})
        words, text, at = self.page.get_text('words', sort=False), '', []
        for w in words:
            at.append((len(text), w))
            text += w[4].replace('\xad', '-').replace('\xa0', ' ') + ' '
        for pat, url in self.links:
            for hit in pat.finditer(text):
                lines = {}
                for i, w in at:
                    a, b = max(hit.start(), i), min(hit.end(), i + len(w[4]))
                    if a < b:                                                          # the part of the word that matches
                        t = w[4].replace('\xad', '-')
                        x = [w[0] + (w[2] - w[0]) * self.pen.width(t[:c - i], 'tb', 10) / self.pen.width(t, 'tb', 10) for c in (a, b)]
                        r = fitz.Rect(x[0], w[1], x[1], w[3])
                        lines[w[5:7]] = lines.get(w[5:7], r) | r
                for r in lines.values():
                    if any(t.contains(r.tl + (1, 3)) and t.contains(r.br - (1, 3)) and t.height < 2 * r.height for t in taken):
                        continue                                                       # its cell is a link already
                    self.page.insert_link({'kind': fitz.LINK_URI, 'from': r, 'uri': url})
                    self.page.draw_line(r.bl - (0, 1.6), r.br - (0, 1.6), color=LINK, width=.6)
        return self


def _as_quad(r):
    return [(r.x0, r.y0), (r.x1, r.y0), (r.x1, r.y1), (r.x0, r.y1)] if isinstance(r, fitz.Rect) else r


def _apart(p, q, slack):
    """True if two convex quads are apart (separating axis), after giving each `slack` points."""
    for ring in (p, q):
        for (ax, ay), (bx, by) in zip(ring, ring[1:] + ring[:1]):
            L = math.hypot(bx - ax, by - ay)
            if L < 1e-9:
                continue
            nx, ny = (ay - by) / L, (bx - ax) / L
            a, b = [x * nx + y * ny for x, y in p], [x * nx + y * ny for x, y in q]
            if max(a) - slack <= min(b) or max(b) - slack <= min(a):
                return True
    return False


def overlaps(sh, slack=1.0):
    """Words on the sheet that run into other words, or leave the drawing area: [(what, a, b)]."""
    rec = [(_as_quad(r), s) for r, s in sh.pen.rec]
    out = [('off the sheet', s, '') for q, s in rec
           if min(x for x, _ in q) < DRAW.x0 + 1 or max(x for x, _ in q) > DRAW.x1 - 1
           or min(y for _, y in q) < DRAW.y0 + 1 or max(y for _, y in q) > DRAW.y1 - 1]
    bb = [(min(x for x, _ in q), min(y for _, y in q), max(x for x, _ in q), max(y for _, y in q)) for q, _ in rec]
    for i in range(len(rec)):
        for j in range(i + 1, len(rec)):
            a, b = bb[i], bb[j]
            if a[2] - slack <= b[0] or b[2] - slack <= a[0] or a[3] - slack <= b[1] or b[3] - slack <= a[1]:
                continue
            if not _apart(rec[i][0], rec[j][0], slack):
                out.append(('overlap', rec[i][1], rec[j][1]))
    return out
