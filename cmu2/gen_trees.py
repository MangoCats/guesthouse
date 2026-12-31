"""C-102: the trees near the ADU, on the boundary survey with the building and
the septic areas of C-101 (gen_site.py).

Each tree stands where the owner's tapes put it (notes/trees.md).  The tapes
run from the structure's corner stakes (X-2) to the OUTSIDE of the trunk; the
trunk's middle is its radius farther on.  They were worked out once, with the
building where it stood on 2026-12-28, and the result is kept in the parcel's
own frame, so a tree stays put if the building is moved in the design.  T6 was
taped on 2026-12-31, from the same stakes.
"""
import math

import fitz

import design as d
import gen_cmu2
import gen_sheets as gs
import gen_site as si
import titleblock as tb
from titleblock import BLACK, U

BROWN, LEAF = (0.45, 0.28, 0.1), (0, 0.4, 0.1)

# at: middle of the trunk, ft (along the S line from the parcel's SW corner, inside the S line).  dbh in inches.
# tapes: corner stake -> outside of the trunk, ft (owner, 2026-12-28; T6 2026-12-31).  New trees go at the end: gen_options
# and gen_septic take T1 to T3 by their place in the list
TREES = [
    dict(id='T1', name='Cedar', dbh=79 / math.pi, at=(17.756, 43.859), tapes={'ST1': 29 + 1 / 12, 'ST9': 20 + 1 / 12}),
    dict(id='T2', name='Red maple', dbh=46 / math.pi, at=(80.458, 40.831), tapes={'ST2': 12 + 3.5 / 12, 'ST3': 30 + 2.5 / 12}),
    dict(id='T3', name='Cedar, small', dbh=5.0, at=(80.689, 19.859), tapes={'ST2': 25 + 2 / 12, 'ST3': 14 + 8 / 12}),
    dict(id='T6', name='Chinese tallow', dbh=45 / math.pi, at=(60.868, 62.813), tapes={'ST1': 16 + 7 / 12, 'ST2': 21 + 8 / 12}),
]
OAK = dict(id='T4', name='Oak, dead', dbh=36.0, at=(24.0, 0.0))     # on the S line, good to 2'; dbh estimated
CEDAR_CHECK = ('D2', 17 + 8 / 12)       # a third tape to T1, from the septic stake (ST2 on C-101): a check, not used for its place
HOLD = {'T6': 7.0}               # the roots that hold the tree up: no digging nearer than this to the bark, ft (notes/trees.md)
ROOT_FT = 1.0                   # radius of the root circle, ft per inch of dbh: a rule of thumb


def plan_pt(P, at):
    """Plan feet of a point given along the S line and inside it."""
    fr = si.septic_frame(P)
    return tuple(fr['o'][i] + at[0] * fr['uS'][i] + at[1] * fr['nS'][i] for i in (0, 1))


def tree_facts(m, P=None):
    """Per placed tree: its middle (plan ft), trunk radius r, and the distances from the OUTSIDE of its trunk
    to the property lines, the nearest EIFS and the septic areas, ft."""
    P = P or si.Placement(m)
    zf = si.zone_facts(m, P)
    bldg = [(a / 12, b / 12) for a, b in P.ring()]
    slabs = [[(a / 12, b / 12) for a, b in q['pts']] for q in gen_cmu2.door_slabs(m)]
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    near = lambda q, z: min(si._seg_dist(q, z[k], z[(k + 1) % len(z)]) for k in range(len(z)))
    line = lambda q, *ln: abs(si._dist_line(pg(q), *ln)) / si.SURVEY_PT_FT
    out = {}
    for t in TREES:
        q, r = plan_pt(P, t['at']), t['dbh'] / 24
        out[t['id']] = dict(q=q, r=r, name=t['name'], dbh=t['dbh'], tapes=t['tapes'], root=ROOT_FT * t['dbh'],
                      to_s=line(q, si.LINE_TOP, si.LINE_BOT) - r, to_w=line(q, si.BOT_LEFT, si.LINE_BOT) - r,
                      to_bldg=near(q, bldg) - r, to_septic=min(near(q, zf['zone']), near(q, zf['exp'])) - r,
                      hold=HOLD.get(t['id']), to_dig=min(near(q, z) for z in [bldg] + slabs) - r)
    return out


def write_trees(m, doc, sheet_of):
    """Append C-102 to doc; returns the sheet dict."""
    import gen_stakes
    P = si.Placement(m)
    f, zf, gut = tree_facts(m, P), si.zone_facts(m, P), gen_cmu2.gutter(m)
    chk = CEDAR_CHECK[1] - (math.dist(f['T1']['q'], zf['stakes'][CEDAR_CHECK[0]]) - f['T1']['r'])
    st = gen_stakes.stakes(m, -P.env)
    sh = tb.new_sheet(doc, gs.fields(
        'C-102', sheet_of, 'TREE PLAN', 'Trees, building, property lines, septic areas', scale='1"=10\'', file='cmu2/gen_trees.py'), notes=[
        ('STATUS', ['FIRST TAPES, two for each tree, by the owner: good to about 3". The survey locates the trees for the permit.',
                    'Distances run to the outside of the trunk, at the building from the EIFS face.',
                    f'A third tape to T1, {tape_text(CEDAR_CHECK[1])} from the septic stake ST2 of C-101, is {chk * 12:.0f}" longer than drawn: '
                    'T1 stands that much farther from the septic area, or the building is turned a little (C-101).']),
        ('TREES THAT STAY', ['No protected tree is removed. T1 and T6 stay; T2 and T3 are taken to stay.',
                             'Fence them off before any digging. No parking, stored material, washout or change of grade inside the fence.']),
        ('ROOTS', ['Dashed circles: 1\' of radius for each inch of trunk, a rule of thumb, not a survey of the roots. Both T1\'s and T2\'s reach '
                   'under the building, T6\'s under the entry slab. Cut roots there clean, by hand. An arborist to look at both before the footings are dug.',
                   'Route the trenches for water, data and power outside the circles, or dig by hand inside them.']),
        ('T3 AND THE LATER DRAIN PIPE', ['T3 stands just N of the strip kept clear for the pipe. Dig by hand past it.']),
        ('NOT PLACED YET', ['Crepe myrtle, 16" trunk, forked at 42".']),
    ])
    page, pen, dr = sh['page'], sh['pen'], sh['draw']
    pg = lambda q: P((q[0] * 12, q[1] * 12))
    src, g = fitz.open(si.SURVEY), 8 * U
    fs = 3.0                                                    # 1" = 30' -> 10'
    clip = fitz.Rect(600, 336, 838, 572)                        # W and E as before, N to take in T6's circle
    v = si.View(page, clip, fs, (dr.x0 + g, dr.y0 + g + 16 * U))
    assert v.rect.y1 < dr.y1 - 20 * U, (v.rect, dr)
    v.base(src, fade=0.75)
    pen.text((v.rect.x0, v.rect.y0 - 5 * U), 'TREES', 11, 'tbb')
    pen.text((v.rect.x0 + pen.width('TREES', 'tbb', 11 * U) + 8 * U, v.rect.y0 - 5 * U), '1" = 10\' on ANSI C', 9)
    # root circles first, under everything
    for k, t in f.items():
        (cx, cy), r, n = pg(t['q']), t['root'] * si.SURVEY_PT_FT, 120
        ring = [(cx + r * math.sin(2 * math.pi * i / n), cy + r * math.cos(2 * math.pi * i / n)) for i in range(n + 1)]   # from its foot
        v.poly(si._clip_poly(ring[:-1], clip), color=None, fill=(0.9, 0.96, 0.88), w=0)
        arc = [p for p in ring if clip.contains(fitz.Point(p))]           # one run: only the page's foot cuts a circle
        page.draw_polyline([v(p) for p in arc], color=LEAF, width=0.6, dashes='[4 3] 0')
    for a_, b_ in ((si.LINE_TOP, si.LINE_BOT), (si.BOT_LEFT, si.LINE_BOT)):
        s = si._clip_seg(a_, b_, clip)
        page.draw_line(v(s[0]), v(s[1]), color=BLACK, width=1.4)
    si._zone_draw(pen, v, P, zf, label=False)
    ring = [P(p) for p in P.ring()]
    v.poly(ring, color=si.BLUE, w=1.4, fill=(0.93, 0.93, 0.93), fill_opacity=0.6)
    for q in gen_cmu2.door_slabs(m):
        v.poly([P(p) for p in q['pts']], color=si.SLAB_C, w=0.7, fill=si.SLAB_FILL)
    si._strip_draw(v, P, gut)
    c = v(si._centroid(ring))
    for i, s in enumerate(('PROPOSED ADU', 'C-101')):
        pen.text((c[0], c[1] + i * 11 * U), s, 9 if i else 10, 'tb' if i else 'tbb', color=si.BLUE, align='center')
    for s_, area, dy in (('INSTALL ZONE', 'zone', 0), ('EXPANSION', 'exp', -8)):
        q = v(si._centroid([pg(p) for p in zf[area]]))
        pen.text((q[0], q[1] + dy * U), s_, 8, 'tbb', color=si.BLUE, align='center')
    pen.text((v.rect.x0 + 4 * U, v.rect.y0 + 14 * U), 'RESIDENCE', 8)
    q = v(P(gut['pipe'][-1]))
    pen.text((q[0] + 13 * U, q[1] - 2 * U), 'later drain', 8, color=si.TEAL)
    pen.text((q[0] + 13 * U, q[1] + 7 * U), 'pipe (C-101)', 8, color=si.TEAL)
    # the roots that hold a tree up
    for k, t in f.items():
        if t['hold']:
            page.draw_circle(v(pg(t['q'])), (t['hold'] + t['r']) * si.SURVEY_PT_FT * fs, color=si.RED, width=1.3)
    # the tapes
    for k, t in f.items():
        for sid, L in t['tapes'].items():
            a, b = v(P(st[sid])), v(pg(t['q']))
            ux, uy = si._unit(a, b)
            r = t['r'] * si.SURVEY_PT_FT * fs
            b = (b[0] - ux * r, b[1] - uy * r)
            page.draw_line(a, b, color=BROWN, width=0.6)
            si._text_along(pen, si._mid(a, b, AT.get((k, sid), 0.5)), a, b, tape_text(L), 8, BROWN, 'tbb', off=-10.5 if k == 'T2' else 2.5, bg=True)
    # the corner stakes used
    for sid in sorted({s for t in f.values() for s in t['tapes']}):
        q = v(P(st[sid]))
        page.draw_circle(q, 6 * U, color=BLACK, fill=(1, 1, 1), width=0.9)
        pen.text((q[0], q[1] + 3 * U), sid[2:], 8, 'tbb', align='center')
    # trunks to scale
    for k, t in f.items():
        q, r = v(pg(t['q'])), t['r'] * si.SURVEY_PT_FT * fs
        page.draw_circle(q, max(r, 3 * U), color=BROWN, fill=(0.72, 0.55, 0.35), width=1.2)
        dx, dy, al = LABEL[k]
        pen.text((q[0] + dx * U, q[1] + dy * U), k, 10, 'tbb', color=LEAF, align=al)
        pen.text((q[0] + dx * U, q[1] + (dy + 9.5) * U), f'{t["name"]}, {t["dbh"]:.0f}"', 8, color=LEAF, align=al)
    o = v(pg(plan_pt(P, OAK['at'])))
    r = OAK['dbh'] / 24 * si.SURVEY_PT_FT * fs
    page.draw_circle(o, r, color=BROWN, fill=(1, 1, 1), width=1.0, dashes='[2 2] 0')
    for s in (-1, 1):
        page.draw_line((o[0] - r * 0.7, o[1] - s * r * 0.7), (o[0] + r * 0.7, o[1] + s * r * 0.7), color=BROWN, width=1.0)
    pen.text((o[0] + r + 4 * U, o[1] - 1 * U), 'T4', 10, 'tbb', color=LEAF)
    pen.text((o[0] + r + 4 * U, o[1] + 8.5 * U), 'dead oak', 8, color=LEAF)
    o = v(pg(si.palm_arc(zf['stakes'])[0]))
    for i in range(8):
        a = math.radians(45 * i + 10)
        page.draw_line(o, (o[0] + 5 * U * math.cos(a), o[1] + 5 * U * math.sin(a)), color=LEAF, width=0.9)
    pen.text((o[0] + 8 * U, o[1] + 3 * U), 'T5', 10, 'tbb', color=LEAF)
    page.draw_rect(v.rect, color=BLACK, width=0.5)
    si._survey_north(page, pen, (v.rect.x1 - 30 * U, v.rect.y1 - 60 * U))
    tb.scale_bar(pen, v.rect.x0 + 10 * U, v.rect.y1 + 14 * U, si.SURVEY_PT_FT * fs / 12, 20)

    # ---- the tables under the view, the legend beside it
    x, y, w = v.rect.x0, v.rect.y1 + 44 * U, v.rect.width * 0.62
    n = lambda t, k: si._fi(t[k])
    rows = [(k, t['name'], f'{t["dbh"]:.0f}"', n(t, 'to_s'), n(t, 'to_w'), n(t, 'to_bldg'), n(t, 'to_septic')) for k, t in f.items()]
    rows[3:3] = [('T4', OAK['name'], 'est. 36"', 'on it', '', '', ''), ('T5', 'Palm', '', '', '', '', 'in it')]
    _w, h = tb.table_block(pen, x, y, 'TREES: OUTSIDE OF THE TRUNK TO', ['', 'TREE', 'DBH', 'S LINE', 'W LINE', 'ADU', 'SEPTIC'], rows, width=w)
    x += _w + 24 * U
    _w, h = tb.table_block(pen, x, y, 'TAPES, FROM CORNER STAKES', ['TREE', 'STAKE', 'TAPE', 'STAKE', 'TAPE'],
                           [(k, *(c for s, L in t['tapes'].items() for c in (s[2:], tape_text(L)))) for k, t in f.items()], width=dr.x1 - g - x)
    x, y = v.rect.x1 + 14 * U, v.rect.y0 + 8 * U
    pen.text((x, y), 'LEGEND', 9, 'tbb')
    for i, (kind, lab) in enumerate((('stake', 'corner stake of the building, EIFS faces'), ('trunk', 'trunk, to scale (T3 larger)'), ('dead', 'dead oak, good to 2\': down before digging'),
                                     ('root', 'root circle'), ('hold', 'T6: roots that hold it up, no digging'), ('tape', 'tape'), ('zone', 'septic install zone; expansion area dotted (C-101)'))):
        yy = y + (i + 1) * 14 * U
        c = (x + 14 * U, yy - 3 * U)
        if kind == 'stake':
            page.draw_circle(c, 5.5 * U, color=BLACK, width=0.9)
            pen.text((c[0], c[1] + 3 * U), '3', 8, 'tbb', align='center')
        elif kind in ('trunk', 'dead'):
            page.draw_circle(c, 4 * U, color=BROWN, fill=(0.72, 0.55, 0.35) if kind == 'trunk' else (1, 1, 1), width=1.1,
                             dashes='[2 2] 0' if kind == 'dead' else None)
        else:
            col, dash, wd = dict(root=(LEAF, '[4 3] 0', 0.8), hold=(si.RED, None, 1.3), tape=(BROWN, None, 0.7), zone=(si.BLUE, '[5 2] 0', 1.0))[kind]
            page.draw_line((x, c[1]), (x + 28 * U, c[1]), color=col, width=wd, dashes=dash)
        pen.text((x + 36 * U, yy), lab, 8)
    t = f['T6']
    left = tb.notes_block(pen, fitz.Rect(x, yy + 26 * U, dr.x1 - g, v.rect.y1), [
        ('T6: NO DIGGING IN THE RED CIRCLE', [
            f'{t["hold"]:.0f}\' from the bark, all round: the roots there hold the tree up. No trench, footing, post hole, change of grade, or machine.',
            'An estimate from the trunk\'s size, about 6 trunk diameters. Nobody has looked at the roots.',
            f'The entry slab is {si._fi(t["to_dig"])} from the bark. With 2\' to work in, the digging comes to {si._fi(t["to_dig"] - 2)}.',
            'Between the red and the green circle: only on the house\'s side, by hand, roots cut clean.'])])
    assert not left, left
    src.close()
    return sh


LABEL = {'T6': (-8, -50, 'center'), 'T1': (0, 19, 'center'), 'T2': (-9, -12, 'right'), 'T3': (-8, -9, 'right')}
AT = {('T2', 'ST3'): 0.36, ('T3', 'ST2'): 0.74}      # where along its tape a figure stands, from the stake: those two tapes cross


def tape_text(L):
    """A tape in ft as feet and inches to the half inch."""
    n = round(L * 24)
    return f"{n // 24}'-{n % 24 // 2}{' 1/2' if n % 2 else ''}\""
