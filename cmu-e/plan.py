"""The floor plan as the sheets draw it: walls, openings, stud walls, doors, fixtures.  Every plan sheet starts from here."""
import math

import design as d
import links
import model as m
import pieces
from solids import rrect
from sheet import *                                                   # noqa: F401,F403  colors, View, fi, fin

LIGHT = '#b5b5b5'


def skin(v, c='#000000', faint=False):
    """The foam and the finish round the block, cut at the openings."""
    if faint:
        v.poly(m.SKIN, c=LIGHT, w=0.4)
        return
    v.poly(m.SKIN, c=c, w=0.5, fill=EIFS_F)
    v.poly(m.FOAM, c=None, fill=FOAM_F)


def block(v, fill=BLOCK_F, w=0.9, c='#000000'):
    v.poly(m.OUT, c=c, w=w, fill=fill)
    v.poly(m.INNER, c=c, w=w, fill='#ffffff')


def openings(v, c='#000000', marks=False, swing=True, w=0.6):
    for o in d.OPENINGS:
        wl = m.W[o['wall']]
        q = lambda s, t: wl.at(s, t)
        s, e, T = o['s'], o['e'], d.WALL_T
        if o['kind'] == 'round':
            v.poly([q(s, 0), q(e, 0), q(e, T), q(s, T)], c=c, w=0.4, dash=FINE)
            continue
        v.poly([q(s, -d.SKIN - .1), q(e, -d.SKIN - .1), q(e, T + .1), q(s, T + .1)], c=None, fill='#ffffff')
        for x in (s, e):
            v.line(q(x, -d.SKIN), q(x, T), c=c, w=0.9)
        if o['kind'] == 'door':
            v.line(q(s, T), q(e, T), c=c, w=0.3)
            if swing:                                                 # 42" leaf, opens out, hinge at its E end
                h, r = q(e - 1, 0), 42.0
                tip = (h[0], h[1] + r)
                v.line(h, tip, c=c, w=1.3)
                v.arc(h, r, 90, 180, c=c, w=0.4)
        else:
            v.line(q(s, 0), q(e, 0), c=c, w=0.4)
            v.line(q(s, T), q(e, T), c=c, w=0.4)
            v.poly([q(s, d.FRAME_AT[0]), q(e, d.FRAME_AT[0]), q(e, d.FRAME_AT[1]), q(s, d.FRAME_AT[1])], c=c, w=w, fill='#e3eef6')
    if marks:
        for o in d.OPENINGS:
            wl = m.W[o['wall']]
            v.tag(wl.at(o['s'] + o['w'] / 2, -marks if marks is not True else -24), o['mark'], r=11)


def studs(v, fill=WOOD_F, c='#000000', w=0.6, faint=False):
    for p in d.PARTITIONS:
        for b in m.solids(p):
            v.box(*b, c=LIGHT if faint else c, w=0.4 if faint else w, fill='#f6f6f6' if faint else fill)


def doors(v, c='#000000', marks=False, faint=False):
    c = LIGHT if faint else c
    for o in d.DOORS:
        if o['hinge'] in ('E', 'W'):
            q = m.leaf(o)
            v.line(q['h'], q['tip'], c=c, w=0.5 if faint else 1.3)
            a0, a1 = q['a0'], q['a1']
            v.arc(q['h'], q['r'], a0, a1, c=c, w=0.35)
        elif o['hinge'] == 'barn':
            x = o['c'] + o['t'] / 2 + d.BARN['off']
            y1 = o['at'] + o['ro']
            v.box(x, y1, x + 1.4, y1 + 38, c=c, w=0.6, fill='#ffffff')
            v.line((x + .7, o['at'] - 1), (x + .7, y1), c=c, w=0.4, dash=FINE)
    if marks:
        for o in d.DOORS:
            p = (o['mid'], o['c']) if o['ew'] else (o['c'], o['mid'])
            v.tag(p, o['mark'], r=11)


def _wc(v, b, face, c, w):
    x0, y0, x1, y1 = b
    cx, s = (x0 + x1) / 2, 1 if face == 'N' else -1
    back = y0 if face == 'N' else y1
    v.box(cx - 8.5, back, cx + 8.5, back + s * 8.5, c=c, w=w, fill='#ffffff')
    v.ellipse((cx, back + s * 18.5), 7.2, 10.6, c=c, w=w, fill='#ffffff')
    v.ellipse((cx, back + s * 18.0), 5.0, 7.6, c=c, w=w * .6)


def fixture(v, f, c='#000000', w=0.6, fill='#ffffff'):
    x0, y0, x1, y1 = b = f['box']
    k, cx, cy = f['kind'], (x0 + x1) / 2, (y0 + y1) / 2
    box = lambda *q, **kw: v.box(*q, c=c, w=kw.pop('w', w), **kw)
    v.link(*b, links.of(f))
    if k == 'ref':
        box(x0, y0, x1 - 4, y1, fill=fill)
        box(x1 - 4, y0, x1, y1, fill=fill)
    elif k in ('counter', 'table', 'desk'):
        box(*b, fill=fill)
        if k == 'table':
            box(x0 + 1.5, y0 + 1.5, x1 - 1.5, y1 - 1.5, w=.3)
    elif k == 'ice':
        box(*b, dash=FINE)
    elif k == 'ksink':
        box(*b, fill=fill)
        box(x0 + 3.5, y0 + 1.5, x0 + 21.5, y0 + 19.5)
        v.circle((x0 + 12.5, y0 + 10.5), 1.8, c=c, w=.4)
    elif k == 'range':
        box(*b, fill=fill)
        for i, j, r in ((.28, .28, 3.2), (.28, .72, 4), (.7, .28, 4), (.7, .72, 3.2)):
            v.circle((x0 + 24 * i, y0 + 24 * j), r, c=c, w=.4)
    elif k == 'shelves':
        box(*b, fill=fill)
        v.line((x0, y0), (x1, y1), c=c, w=.25)
        v.line((x0, y1), (x1, y0), c=c, w=.25)
    elif k == 'wh':
        v.circle((cx, cy), (x1 - x0) / 2, c=c, w=w, fill=fill)
        v.circle((cx, cy), 12.6, c=c, w=.3)
    elif k in ('washer', 'dryer'):
        box(*b, fill=fill)
        v.circle((cx, cy), 9.5, c=c, w=.4)
    elif k == 'hbsink':
        box(*b, fill=fill)
        v.ellipse((x0 + 10, cy), 5.5, 11, c=c, w=.4)
    elif k == 'mbsink':
        box(*b, fill=fill)
        v.ellipse((cx, cy - 1), 8, 5, c=c, w=.4)
    elif k == 'wc':
        _wc(v, b, f['face'], c, w)
    elif k == 'shower':
        s = d.SHOWER
        v.line((x0, s['edge']), (x1, s['edge']), c=c, w=.7, dash=DASH)
        box(x0, s['trench'][0], x1, s['trench'][1], fill='#d9d9d9', w=.4)
    elif k == 'round':
        v.circle((cx, cy), (x1 - x0) / 2, c=c, w=w, fill=fill)
    elif k == 'bed':
        box(*b, fill=fill)
        for a in (x0 + 5, cx + 4):
            box(a, y1 - 20, a + 34, y1 - 5, w=.4)
        v.line((x0, y1 - 28), (x1, y1 - 28), c=c, w=.4)
    elif k == 'daybed':
        box(*b, fill=fill)
        box(x0 + 4, y0 + 8, x1 - 4, y1, w=.4)
    elif k == 'sofa':
        s, q = d.SOFA['seat']
        v.poly(rrect(x0, y0, x1, y1, 2.5), c=c, w=w, fill=fill)
        v.poly(rrect(x1 - q, cy - s / 2, x1, cy + s / 2, 1.5), c=c, w=.4)
        for i in range(1, d.SOFA['cushions']):
            v.line((x1 - q, cy - s / 2 + s * i / d.SOFA['cushions']), (x1, cy - s / 2 + s * i / d.SOFA['cushions']), c=c, w=.4)
    elif k == 'linen':                                                # four shelves, and the deep one over the wall behind them
        box(*b, fill=fill)
        v.line((x0, y0), (x1, y1), c=c, w=.25)
        v.line((x0, y1), (x1, y0), c=c, w=.25)
        box(d.X_SIDE + d.H6, y0, x0, y1, w=.5, dash=DASH)
    elif k == 'ottoman':
        v.poly(rrect(x0, y0, x1, y1, 3.0), c=c, w=w, fill=fill)
    elif k == 'armchair':
        s, q = d.ARMCHAIR['seat']
        v.poly(rrect(x0, y0, x1, y1, 4.0), c=c, w=w, fill=fill)
        v.poly(rrect(cx - s / 2 + 1, y0 + 1, cx + s / 2 - 1, y0 + q, 3.0), c=c, w=.4)
        v.line((cx - s / 2, y0 + q + 3), (cx + s / 2, y0 + q + 3), c=c, w=.4)
    elif k == 'deskchair':
        box(*b, fill=fill)
        box(x0 + 4, y0 + 3, x1 - 4, y1 - 6, w=.4)


def closet(v, c='#000000', w=.5):
    """The shelf and the rod along the closet's back wall, with their brackets."""
    y = d.Y0 + d.CLOSET['deep']
    v.box(d.X_BE, d.Y0, d.X1, y, c=c, w=w, fill='#ffffff')
    v.line((d.X_BE, d.Y0 + d.CLOSET['rod'][0]), (d.X1, d.Y0 + d.CLOSET['rod'][0]), c=c, w=w, dash=DASHDOT)
    for x in m.CLOSET_BRACKETS:
        v.line((x, d.Y0), (x, y), c=c, w=w)


def chairs(v, c='#777777', w=.5):
    """The chairs of the round table, as they stand; draw them before the table."""
    for one in pieces.chair_plans():
        for q in one:
            v.poly(q, c=c, w=w, fill='#ffffff')


OWNER = {'DESK', 'DESK CHAIR', 'BED', 'DAYBED', 'SOFA', 'ARMCHAIR', 'OTTOMAN', 'ROUND TABLE'}


def fixtures(v, c='#000000', w=0.6, furniture=False, skip=(), later=False):
    """furniture: the owner's too; later: what may come after move-in, only on the reference sheets."""
    for f in d.FIXTURES:
        if f['id'] in skip or (f['id'] in OWNER and not furniture) or (f.get('later') and not later):
            continue
        fixture(v, f, LIGHT if c == 'faint' else c, .4 if c == 'faint' else w)


def names(v, c='#000000', skip=(), size=8.5, bold=True, areas=False):
    for r in d.ROOMS:
        if r['at'] and r['name'] not in skip:
            s = {'WATER HEATER': 'WH', 'MASTER BATH': 'MASTER\nBATH'}.get(r['name'], r['name'])
            if areas and r['box'] and r['name'] != 'WATER HEATER':
                s += f"\n{m.ROOM_SF[r['name']]:.0f} SF"
            v.text(r['at'], s, size, c, bold)


def porch(v, c='#000000', w=0.6, fill='#efefef', slab=True):
    P = d.PORCH
    if slab:
        v.box(P['x0'], P['y0'] + d.SKIN, P['x1'], P['y1'], c=c, w=w, fill=fill)
    for x, y in P['posts']:
        v.box(x - 2.75, y - 2.75, x + 2.75, y + 2.75, c=c, w=w, fill='#ffffff')


def roof_edge(v, c='#555555', w=0.7, dash=DASHDOT):
    v.poly(m.ROOF_RING, c=c, w=w, dash=dash)
    P = d.PORCH
    v.line((m.NOOK_E, P['y1']), (P['x1'], P['y1']), (P['x1'], m.ROOF_N), c=c, w=w, dash=dash)


def base(v, faint=True, fix=True, furniture=False, blk=True):
    """A light background plan for the trades' sheets."""
    c = LIGHT if faint else '#000000'
    v.poly(m.SKIN, c=c, w=.4, fill='#fafafa' if blk else None)
    block(v, fill='#ececec' if faint else BLOCK_F, c='#8a8a8a' if faint else c, w=.6)
    openings(v, c='#8a8a8a' if faint else c)
    studs(v, faint=faint)
    doors(v, faint=faint)
    if fix:
        fixtures(v, 'faint' if faint else c, furniture=furniture)


def rooms_faint(v, skip=()):
    names(v, c='#777777', size=8, skip=skip)
