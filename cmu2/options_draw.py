"""Drawings of the layout options (gen_options.py): out/cmu2_layout_options.pdf, 11x17, and a PNG of each page."""
import math
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Arc, Circle, Polygon, Rectangle

import gen_options as g
from cmu2_model import fmt_fi
import gen_trees as gt

WALL, PART, GLASS, GREEN, BLUE, RED, SOFT = '#8b8b8b', '#c9c4b8', '#1f6fb5', '#2e7d32', '#20348c', '#b3261e', '#666'
DIM, ROOM = '#a04a00', '#0b5d3b'          # clearances; clear room dimensions, A-101's green
plt.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
FAINT = dict(fc='#fff', ec='#999', lw=0.8)


def poly(ax, p, **k):
    ax.add_patch(Polygon(p, closed=True, **k))


def inches(v):
    """Feet and whole inches, rounded down: a clearance is never shown larger than it is."""
    v = int(math.floor(v + 0.06))
    return f"{v // 12}'-{v % 12}\""


def height(v):
    """A height to the nearest inch."""
    return inches(round(v))


def spans(o):
    """o['span'] as wall to wall lines, finish face to finish face, doorways counted as wall (A-101): [(p, q, where the figure stands)]."""
    ring, out = g.grow(o['out'], -g.WT), []
    path = g.Path(ring)
    inside = lambda q: path.contains_point(q) and all(g.si._seg_dist(q, a, b) > t / 2 for pts, t in o['walls'] for a, b in zip(pts, pts[1:]))
    for x, y, deg, at in o['span']:
        assert inside((x, y)), (o['key'], x, y, 'stands in a wall')
        ends = []
        for s in (-1, 1):
            u = (s * math.cos(math.radians(deg)), s * math.sin(math.radians(deg)))
            k = next(k / 2 for k in range(2000) if not inside((x + u[0] * k / 2, y + u[1] * k / 2)))
            a, b = k - .5, k
            while b - a > .002:
                m = (a + b) / 2
                a, b = (m, b) if inside((x + u[0] * m, y + u[1] * m)) else (a, m)
            ends.append((x + u[0] * b, y + u[1] * b))
        out.append((*ends, at))
    return out


def turn(c, w, h, deg):
    r = math.radians(deg)
    u, v = (math.cos(r), math.sin(r)), (-math.sin(r), math.cos(r))
    return [(c[0] + i * w / 2 * u[0] + j * h / 2 * v[0], c[1] + i * w / 2 * u[1] + j * h / 2 * v[1]) for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))]


def band(a, b, t):
    u = g.si._unit(a, b)
    m = (-u[1] * t / 2, u[0] * t / 2)
    return [(a[0] + m[0], a[1] + m[1]), (b[0] + m[0], b[1] + m[1]), (b[0] - m[0], b[1] - m[1]), (a[0] - m[0], a[1] - m[1])]


def arrow(ax, p, deg, L, text, col, size=9, off=8):
    r = math.radians(deg)
    q = (p[0] + L * math.cos(r), p[1] + L * math.sin(r))
    ax.annotate('', q, p, arrowprops=dict(arrowstyle='-|>', color=col, lw=1.8))
    ax.text(q[0] + off * math.cos(r), q[1] + off * math.sin(r), text, color=col, size=size, weight='bold', ha='center', va='center')


def wc(ax, x, y, deg):
    r = math.radians(deg)
    at = lambda s: (x + s * math.cos(r), y + s * math.sin(r))
    poly(ax, turn(at(5), 8, 18, deg), zorder=6, **FAINT)
    from matplotlib.patches import Ellipse
    ax.add_patch(Ellipse(at(19.5), 21, 14, angle=deg, zorder=6, **FAINT))


def plan(ax, o, f):
    """The furnished plan of one option in its own axes, inches."""
    out = o['out']
    poly(ax, o.get('roof') or g.grow(out, g.SKIN + 12), fc='none', ec='#999', ls=(0, (6, 4)), lw=0.8)
    poly(ax, o['porch'], fc='#ececea', ec='#999', lw=0.8)
    if 'wing' in o:
        poly(ax, o['wing'], fc=WALL, ec='#444', lw=1)
        ax.add_patch(Rectangle((o['post'][0] - 3, o['post'][1] - 3), 6, 6, fc='#444'))
        ax.plot([o['wing'][3][0], o['post'][0] + 3], [o['wing'][3][1] - 4] * 2, color='#777', lw=0.8, ls=(0, (6, 3)))
        ax.text((o['wing'][0][0] + o['post'][0]) / 2, o['post'][1] - 12, 'PORCH ROOF, 4 ft', size=8, ha='center', color=SOFT)
    else:
        q = o['porch']
        ax.text((q[0][0] + q[1][0]) / 2, q[2][1] - 12, 'LOW PORCH ROOF, 4 ft 6 in.' if 'low' in o else 'ROOF RUNS 4 ft 6 in. PAST THE WALL', size=8, ha='center', color=SOFT)
    if 'ridge' in o:
        c, _z, k = g.E_ROUND
        ax.add_patch(Rectangle((c - k, g.D_L - g.WT), 2 * k, g.WT, fc='#dcecfa', ec=GLASS, lw=1.2, ls='--', zorder=5))
        ax.text(c, g.D_L - 15, 'round window, high', size=7, color=GLASS, ha='center', zorder=9)
        ax.add_patch(Rectangle((o['post'][0] - 3, o['post'][1] - 3), 6, 6, fc='#444'))
        for y0, y1 in ((o['ridge'][0][1] - 14, o['ridge'][0][1]), (o['ridge'][1][1], o['ridge'][1][1] + 14)):
            ax.plot([o['ridge'][0][0]] * 2, [y0, y1], color=RED, lw=1.4)
        ax.text(o['ridge'][0][0] + 5, o['ridge'][0][1] - 9, 'ridge', size=8, color=RED, va='center')
    poly(ax, g.grow(out, g.SKIN), fc='#e7d3d3', ec='#a77', lw=0.6)
    poly(ax, out, fc=WALL, ec='#444', lw=1)
    poly(ax, g.grow(out, -g.WT), fc='#fff', ec='#444', lw=0.8)
    for pts, t in o['walls']:
        for a, b in zip(pts, pts[1:]):
            poly(ax, band(a, b, t), fc=PART, ec=PART, lw=0.4, zorder=3)
    for a, b, lab in o['win']:
        u = g.si._unit(a, b)
        c = g.out_normal = (u[1], -u[0])
        ctr = (sum(p[0] for p in out) / len(out), sum(p[1] for p in out) / len(out))
        if (a[0] - ctr[0]) * c[0] + (a[1] - ctr[1]) * c[1] < 0:
            c = (-c[0], -c[1])
        q = lambda p, k: (p[0] - c[0] * k, p[1] - c[1] * k)
        poly(ax, [q(a, -2), q(b, -2), q(b, g.WT), q(a, g.WT)], fc='#dcecfa', ec=GLASS, lw=1.0, zorder=4)
        ax.plot(*zip(q(a, 3), q(b, 3)), color=GLASS, lw=2, zorder=4)
        m = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
        if lab == 'W1':
            poly(ax, [q(a, -14), q(b, -14), q(b, g.WT + 2), q(a, g.WT + 2)], fc='none', ec=RED, lw=1.6, zorder=5)
            ax.text(m[0], m[1] + 20, 'W1 counter', size=9, weight='bold', color=RED, ha='center')
        if lab == 'VIEW':
            arrow(ax, q(m, -12), math.degrees(math.atan2(c[1], c[0])), 42, 'VIEW', GREEN, 9, 16)
    for a, b, h, e in o['ext']:
        poly(ax, [a, b, h, (a[0], h[1])], fc='#fff', ec='#444', lw=0.8, zorder=4)
        ax.plot(*zip(h, e), color='#333', lw=1.4, zorder=5)
        ax.add_patch(Arc(h, 84, 84, theta1=180, theta2=270, color=SOFT, lw=0.7, ls='--', zorder=5))
        ax.text((a[0] + b[0]) / 2, a[1] + 7, 'ENTRY', size=8, ha='center')
    for p, w, deg, side, end in o['doors']:
        r = math.radians(deg)
        u = (math.cos(r), math.sin(r))
        b = (p[0] + w * u[0], p[1] + w * u[1])
        poly(ax, band(p, b, g.T6 + 1), fc='#fff', ec='none', zorder=4)
        n = (-u[1], u[0]) if side in 'LS' else (u[1], -u[0])
        if side == 'S':
            poly(ax, band(*[(q[0] + n[0] * 5, q[1] + n[1] * 5) for q in (p, b)], 1.6), fc='#fff', ec='#333', lw=0.7, ls='--', zorder=5)
        if side in 'LR':
            h = b if end else p
            ax.plot([h[0], h[0] + 36 * n[0]], [h[1], h[1] + 36 * n[1]], color='#333', lw=1.2, zorder=5)
            a0 = math.degrees(math.atan2(n[1], n[0]))
            a1 = deg + (180 if end else 0)
            dlt = (a1 - a0 + 180) % 360 - 180
            ax.add_patch(Arc(h, 72, 72, theta1=min(a0, a0 + dlt), theta2=max(a0, a0 + dlt), color=SOFT, lw=0.6, ls='--', zorder=5))
    for p, w, deg in o.get('gap', ()):
        r = math.radians(deg)
        poly(ax, band(p, (p[0] + w * math.cos(r), p[1] + w * math.sin(r)), g.T4 + 1), fc='#fff', ec='#bbb', lw=0.4, zorder=4)
    for lab, x, y, w, h in o['fix']:
        ax.add_patch(Rectangle((x, y), w, h, zorder=5, **FAINT))
        ax.text(x + w / 2, y + h / 2, lab, size=6.5, ha='center', va='center', zorder=6, color=SOFT, rotation=90 if h > 1.4 * w and lab not in ('BED',) else 0)
    for lab, x, y, w, h, deg in o['rot']:
        poly(ax, turn((x, y), w, h, deg), zorder=5, **FAINT)
        ax.text(x, y, lab, size=6.5, ha='center', va='center', zorder=6, color=SOFT, rotation=deg if deg > -90 else 90)
    for x, y in o['tbl']:
        ax.add_patch(Circle((x, y), 22, zorder=5, **FAINT))
    for q in o['wc']:
        wc(ax, *q)
    for x, y, w, h in o['lav']:
        ax.add_patch(Rectangle((x, y), w, h, zorder=6, **FAINT))
    if 'wh' in o:
        ax.add_patch(Circle(o['wh'], 10.5, zorder=6, **FAINT))
        ax.text(*o['wh'], 'WH', size=6.5, ha='center', va='center', zorder=7, color=SOFT)
    for name, (x, y) in o['rooms'].items():
        small = f['rooms'][name] < 60
        vert = name in ('CLOSET', 'HALL') and o['key'] == 'B'
        ax.text(x, y, name + (' ' if vert or name == 'WH' else '\n') + ('' if name == 'WH' else f"{f['rooms'][name]:.0f} SF"), size=7 if small else 9, weight='bold', ha='center', va='center', zorder=8,
                color=BLUE, rotation=90 if vert else 0, bbox=dict(fc='#fff', ec='none', alpha=0.75, pad=0.6))
    for a, b, at in spans(o):
        u = g.si._unit(a, b)
        ax.plot(*zip(a, b), color=ROOM, lw=0.8, zorder=7)
        t = (u[0] * .7071 - u[1] * .7071, u[0] * .7071 + u[1] * .7071)
        for q in (a, b):
            ax.plot([q[0] - 3 * t[0], q[0] + 3 * t[0]], [q[1] - 3 * t[1], q[1] + 3 * t[1]], color=ROOM, lw=1.2, zorder=7)
        deg = (math.degrees(math.atan2(u[1], u[0])) + 90) % 180 - 90
        ax.text(a[0] + at * (b[0] - a[0]), a[1] + at * (b[1] - a[1]), fmt_fi(math.dist(a, b)), size=7.5, weight='bold', color=ROOM, ha='center', va='center',
                rotation=90 if deg == -90 else deg, zorder=11, bbox=dict(fc='#fff', ec='none', alpha=0.9, pad=0.3))
    if 'circle' in o:
        ax.add_patch(Circle(o['circle'], 30, fc='none', ec='#8a2be2', lw=1.1, ls=(0, (5, 3)), zorder=9))
        ax.text(o['circle'][0], o['circle'][1] - 24, "5'-0\" circle", size=6.5, color='#8a2be2', ha='center', zorder=9, bbox=dict(fc='#fff', ec='none', alpha=0.8, pad=0.3))
    for a, b in o.get('dims', ()):
        ax.annotate('', a, b, arrowprops=dict(arrowstyle='<->', color=DIM, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=7), zorder=9)
        ax.text((a[0] + b[0]) / 2, (a[1] + b[1]) / 2, inches(math.dist(a, b)), size=7, color=DIM, ha='center', va='center', zorder=10,
                rotation=90 if abs(a[0] - b[0]) < 1 else 0, bbox=dict(fc='#fff', ec='none', alpha=0.9, pad=0.4))
    xs, ys = [p[0] for p in out], [p[1] for p in out]
    ft = lambda v: g.si._fi(v / 12)
    X0, Y0 = min(xs), min(ys)
    ax.annotate('', (X0, Y0 - 28), (out[1][0], Y0 - 28), arrowprops=dict(arrowstyle='<->', color=SOFT, lw=0.8))
    ax.text((X0 + out[1][0]) / 2, Y0 - 38, ft(out[1][0] - X0), size=8.5, ha='center', color=SOFT)
    ax.annotate('', (X0 - 28, Y0), (X0 - 28, max(ys)), arrowprops=dict(arrowstyle='<->', color=SOFT, lw=0.8))
    ax.text(X0 - 38, max(ys) / 2, ft(max(ys) - Y0), size=8.5, va='center', rotation=90, color=SOFT)
    arrow(ax, (max(xs) + 46, max(ys) - 6), 90 - o['true_n'], 34, 'true N', '#222', 8, 14)
    ax.set_xlim(X0 - 50, max(max(xs), 330) + 90)
    ax.set_ylim(Y0 - 45, max(ys) + 72)
    ax.set_aspect('equal')
    ax.axis('off')


def site(ax, f, name, now=None):
    """The option on the lot, ft; up = square to the S line, into the parcel."""
    for t, c, al in zip(gt.TREES, (GREEN, RED, GREEN, GREEN), (0.12,) * 4):
        ax.add_patch(Circle(t['at'], t['dbh'], fc=c, ec='none', alpha=al))
        ax.add_patch(Circle(t['at'], t['dbh'], fc='none', ec=c, ls='--', lw=1))
        ax.add_patch(Circle(t['at'], max(t['dbh'] / 24, .5), fc='#6d4c30'))
    for (x, y), s in (((8.5, 52), 'big cedar\n25 ft circle'), ((82.5, 45.2), 'red maple\n15 ft'), ((82.5, 25.7), 'small cedar'), ((35, 70), 'tallow\n14 ft; no digging\nin the red ring')):
        ax.text(x, y, s, size=7, color=RED if 'maple' in s else GREEN, ha='center')
    for t in gt.TREES:
        if t['id'] in gt.HOLD:
            ax.add_patch(Circle(t['at'], gt.HOLD[t['id']] + t['dbh'] / 24, fc='none', ec=RED, lw=1.2))
    poly(ax, [g.RES, (100, 43.2), (100, 60), (90, 60)], fc='#eee', ec='#222', lw=1)
    ax.text(93.5, 50, 'residence', size=6.5, ha='center')
    ax.plot([0, 100], [0, 0], color='#000', lw=2)
    ax.plot([0, 60 * g.UW[0] / g.UW[1]], [0, 60], color='#000', lw=2)
    ax.text(74, -2.6, 'S property line', size=7)
    for k, r in f['tr'].items():
        res = k.startswith('R')
        poly(ax, r, fc='#fff' if res else '#ffe39b', ec='#7a5a10', lw=1, ls='--' if res else '-', zorder=4)
        ax.text((r[0][0] + r[1][0]) / 2, r[0][1] + 1.4, ('50% reserve' if res else 'trench ' + k[1]), size=6.5, ha='center', va='center', zorder=5)
    poly(ax, f['tank'], fc='#bdbdbd', ec='#000', lw=1, zorder=4)
    c = [sum(p[i] for p in f['tank']) / 4 for i in (0, 1)]
    ax.text(*c, 'tank', size=6.5, ha='center', va='center', zorder=5, rotation=90 if f['tank'][2][1] - f['tank'][0][1] > 6 else 0)
    ax.add_patch(Circle(g.PALM, g.PALM_R, fc='#fff', ec=GREEN, lw=1, zorder=4))
    ax.text(*g.PALM, 'palm', size=6, ha='center', va='center', color=GREEN, zorder=5)
    if now is not None:
        poly(ax, now, fc='none', ec='#555', ls=':', lw=1.2, zorder=6)
    for p in f['porches']:
        poly(ax, p, fc='#ddd', ec='#888', lw=0.6, zorder=3)
    poly(ax, f['ring'], fc='#c6cee9', ec=BLUE, lw=1.6, zorder=3, alpha=0.9)
    m = [sum(p[i] for p in f['ring']) / len(f['ring']) for i in (0, 1)]
    ax.text(m[0], m[1], name, size=10, weight='bold', color=BLUE, ha='center', va='center', zorder=7)
    for p, v in f['marks']:
        arrow(ax, p, v[1], v[2], v[0], v[3], 7.5, 2.6)
    ax.set_xlim(-3, 100)
    ax.set_ylim(-5, 79)
    ax.set_aspect('equal')
    ax.axis('off')


def marks(o):
    """W1's outlook and the view, site frame."""
    dirn = lambda a, b: math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))
    a, b, _ = o['win'][0]
    w = ((a[0] + b[0]) / 2, a[1] + 60)
    w1 = o['site'](w)
    out = [(w1, ('W1', dirn(w1, o['site']((w[0], w[1] + 12))), 5, RED))]
    a, b, _ = next(q for q in o['win'] if q[2] == 'VIEW')
    m = o['site'](((a[0] + b[0]) / 2, (a[1] + b[1]) / 2))
    return out + [((m[0] + 1, m[1]), ('view', 0, 6, GREEN))]


def table(ax, rows, widths, size=9, high=1.42):
    ax.axis('off')
    t = ax.table(cellText=rows[1:], colLabels=rows[0], colWidths=widths, loc='upper center', cellLoc='center')
    t.auto_set_font_size(False)
    t.set_fontsize(size)
    t.scale(1, high)
    for (r, c), cell in t.get_celld().items():
        cell.set_edgecolor('#bbb')
        if r == 0:
            cell.set_text_props(weight='bold')
            cell.set_facecolor('#eef1fa')
        if c == 0:
            cell.set_text_props(ha='left', weight='bold')
            cell.PAD = 0.03


def hours(h):
    return 'none' if h < 0.05 else 'under 1 hour' if h < 1 else 'about 1 hour' if h < 1.5 else f'about {h:.0f} hours'


def compare():
    """Rows of the comparison, now and the options, from the model."""
    base, F = g.check_base(), {o['key']: g.facts(o) for o in g.OPTIONS}
    n = g.NOW_ROOMS
    col = lambda o: (lambda f, r: [
        f"{f['eifs']:.0f} SF", f"{f['roof']:.0f} SF", f"{f['per']:.0f} ft", f"{f['corners']}", f"{f['roots']['T1'][1]:.1f}%  ({f['roots']['T1'][0]:.0f} SF)",
        f"{f['roots']['T2'][1]:.1f}%  ({f['roots']['T2'][0]:.0f} SF)", f"{f['roots']['T6'][1]:.1f}%  ({f['roots']['T6'][0]:.0f} SF)", 'fits, L3 shorter' if 'short' in o else 'fits', 'fits', f"{r['KITCHEN + LIVING']:.0f} SF", f"{r['OFFICE']:.0f} SF",
        f"{r['BEDROOM']:.0f} / {r['CLOSET']:.0f} SF", f"{r['MASTER BATH']:.0f} / {r['HALF BATH']:.0f} SF"])(F[o['key']], F[o['key']]['rooms'])
    head = ['Floor area, to the EIFS', 'Under the roof', 'Outside wall', 'Corners', "Big cedar's circle dug", "Red maple's circle dug", "Tallow's circle dug", '4 trenches and tank',
            '2 reserve trenches (50%)', 'Kitchen + living', 'Office', 'Bedroom / closet', 'Master / half bath']
    now = ['931 SF', '1144 SF', '145 ft', '13', f"{base['T1'][1]:.1f}%  ({base['T1'][0]:.0f} SF)", f"{base['T2'][1]:.1f}%  ({base['T2'][0]:.0f} SF)", f"{base['T6'][1]:.1f}%  ({base['T6'][0]:.0f} SF)", 'fits (X-9)', 'if moved 6" N',
           f"{n['KITCHEN + LIVING']:.0f} SF", f"{n['OFFICE']:.0f} SF", f"{n['BEDROOM']:.0f} / {n['CLOSET']:.0f} SF", f"{n['MASTER BATH']:.0f} / {n['HALF BATH']:.0f} SF"]
    assert g.now_reserve(0.0) < g.SET - 0.4 and g.now_reserve(0.5) >= g.SET - 0.005, (g.now_reserve(0.0), g.now_reserve(0.5))
    extra = [('W1 wall faces', '11° W of N', 'same', '41° W of N', '41° W of N', '41° W of N', '41° W of N'), ('Sun on W1, June afternoon', *(hours(g.sun(o)[0]) for o in (None, *g.OPTIONS))), ('Living view faces', 'NE, along the lot', 'same', 'same', 'same', 'same', 'same'),
             ('Between office and living', 'laundry', 'laundry', 'laundry, bath, hall', 'laundry, half bath', 'laundry', 'laundry'),
             ('Roof', *['shed, 2:12'] * 5, 'gable, 4:12'), ('Living ceiling', *['slopes, up to 13 ft'] * 5, 'vaulted, 8 to 10 ft 5 in.'), ('High windows, N wall', 'three, one round', *['can stay'] * 4, 'one round')]
    cols = [col(o) for o in g.OPTIONS]
    rows = [['', 'NOW', *(f"{o['key']}  {SHORT[o['key']]}" for o in g.OPTIONS)]] + [[h, w, *c] for h, w, *c in zip(head, now, *cols)]
    return F, rows + [list(e) for e in extra]


SHORT = dict(A='FIVE WALLS', B='LONG BAR', C='COMPACT BOX', D='PANTRY BUMP', E="D, GABLE ROOF")

NOTES = dict(
    A=['Same outline angles as now: W1 keeps its north light,', 'the living room and bedroom keep windows and view.',
       'Bedroom, closet and the living room wall do not move.', '', 'Gone: the notch with its beam, slab and door; the water', 'heater and NE bumps; the diagonal outside wall S.', '',
       'Office: reached only through the laundry, as now.', 'It loses its outside door (code does not ask for one).', '',
       'West wall moves about 2 ft 9 in. E, off the cedar.', 'The house stands 6 in. N of its stakes.', '',
       'Watch: two corners are still not square. The tank must', 'be the small 900 gal one (7 ft x 4 ft 6 in.). The rinse', 'station needs a new place on an outside wall.'],
    B=['A band of rooms (laundry, half bath, hall, master bath)', 'stands between the living room and the quiet rooms.', '',
       'Office: at the far SW corner, through the laundry.', 'The closet separates it from the bedroom.', 'No outside door (code does not ask for one).', '',
       'Least roots of all: the house stands outside', "the big cedar's circle, all but its working room.", '',
       'Two straight bearing walls; no rafter over about 17 ft.', '', 'Watch: W1 LOSES ITS NORTH EXPOSURE. It turns 30 degrees',
       'to the W and gets about 4 hours of June afternoon sun,', 'even with the wing wall and the porch roof.',
       "The NE corner stands about 4 ft 6 in. N of the residence's", 'SW corner, which you ruled out on 12-28.', 'The hall takes 18 SF; the master bath is 4 SF smaller.'],
    C=['The simplest to build: four square corners, one straight', 'bearing wall, rafters of about 16 ft and 15 ft.', '',
       'Both baths, laundry and water heater in one block', 'beside the kitchen: the shortest pipes.', '',
       'Office: at the SW corner, behind the laundry. It shares', 'no wall with the living room or the bedroom.', 'No outside door (code does not ask for one).', '',
       'Bedroom: door from the living room, as now; bed looks E.', '', 'Watch: W1 LOSES ITS NORTH EXPOSURE, as in B: about', '4 hours of June afternoon sun.',
       'The closet is 3 SF smaller. The tank must be the small', "900 gal one, and just enters the cedar's circle."],
    D=['Built from your comments on C:', '', 'Kitchen: 24 in. counter left of the range again, 3 ft 6 in.', 'clear in front, open to the N end. No dead corner.', '',
       'Food: 18 in. deep shelves, 4 ft on the S wall and 2 ft 1 in.', 'in the pantry nook, all reached from the front.', '',
       'Daybed back in the SE corner; no passage along the window.', 'One 6 ft window, centered on the sofa, takes the screen.', '',
       'Kitchen to office: 4 ft 1 in. through the laundry, as now.', 'Water heater out of the way, behind the pantry nook.', '',
       'Linen shelves back in the half bath, 18 in. deep, 3 ft 5 in.', 'long. 3 ft or more in front of every toilet and sink.', '',
       'The bump shades W1: about 1 hour of June afternoon sun', '(C about 4, now none).', '',
       'Watch: W1 still faces 41 degrees W of N. The sofa sits 10 in.', 'closer to the window than now. The office loses its outside',
       'door. Trench 3 is one chamber pair shorter: 257 SF of', 'credit, 250 needed. Tank 7 ft x 4 ft 6 in.'],
    E=["D's floor plan, unchanged: same walls, rooms, place on the", 'lot, roots, septic layout and W1 shade.', '',
       'Roof: factory trusses, 4 in 12, wall to wall E-W. The ridge', 'runs N-S: gable ends S and N, gutters W and E.', '',
       'Kitchen and living room: vaulted trusses. The ceiling rises', 'from 8 ft at the W and E walls to 10 ft 5 in. at the ridge.', 'The other rooms have flat 8 ft ceilings.', '',
       'One high round window, 24 in., in the front door wall, E of', 'the porch: 6 ft 8 in. to 8 ft 8 in. from the floor.', '',
       'That wall is block up to the roof: a level beam would cross', 'the window, so its beam follows the slope. The S gable is', 'framed and needs bracing for wind.', '',
       'W slope runs on over the bump. W1 and the entry get their', 'own low porch roof: 4 ft 6 in., one post, 8 ft 3 in. at the edge.', '',
       'No inside wall carries the roof. Lost against D: about 2 ft 7 in.', 'of ceiling height, the three square high windows, and the light', 'coves at 8 to 9 ft on the W and E walls.'])

# How the rooms work, not how big they are: now from sheet X-1, C and D from their plans here
USE = [['', 'NOW', 'C', 'D and E'],
       ['Counter left of the range', '24 in.; about 2 ft 10 in. to the W1 table', 'none: 3 ft of dead corner', '24 in.; 3 ft 6 in. to the W1 table'],
       ['Food shelves in the kitchen, 18 in. deep', '5 ft 0 in.', 'none', '6 ft 1 in.'],
       ['Kitchen to office, through the laundry', '4 ft 1 in.', '6 ft 7 in.', '4 ft 1 in.'],
       ['Water heater', 'own alcove', 'in the laundry', 'own closet, behind the nook'],
       ['Daybed', 'in the SE corner', '3 ft 9 in. passage beside it', 'in the SE corner'],
       ['Window for the screen', '6 ft, centered on the sofa', 'two of 5 ft 4 in., neither centered', '6 ft, centered on the sofa'],
       ['Sofa front to that window', '9 ft 8 in.', '8 ft 11 in.', '8 ft 10 in.'],
       ['Linen shelves in the half bath', '5 ft 6 in. x 14 in.', 'none', '3 ft 5 in. x 18 in.'],
       ['In front of the half bath toilet / sink', '3 ft 5 in. / 3 ft 5 in.', '2 ft 6 in. / 3 ft 11 in.', '4 ft 5 in. / 3 ft 0 in.'],
       ['In front of the master toilet / sink', '3 ft or more', '2 ft 6 in. / 3 ft 9 in.', '4 ft 6 in. / 5 ft 9 in.'],
       ['5 ft circle in the shower', 'yes', 'with the floor beside it', 'with the floor beside it'],
       ["Wall at the bed's head", '12 ft 11 in.', '13 ft 3 in., with the bath door in it', '12 ft 11 in.']]


def roofs():
    """D's shed roof and E's gable: roof plans above, sections below, inches."""
    fig = plt.figure(figsize=(17, 11))
    fig.text(0.03, 0.955, 'ROOFS OF D AND E: the same floor plan under each', size=17, weight='bold')
    fig.text(0.03, 0.02, 'Blue: gutters. Dashed: outside walls. Heights from the floor, to the nearest inch. None of this framing is sized yet.', size=10, color=SOFT)
    W, L, B, H = g.D_W, g.D_L, g.D_B, g.E_BEAR
    sl, up = g.d.ROOF_SLOPE, 9.25 + 1.5
    for i, o in enumerate((g.D, g.E)):
        ax = fig.add_axes([0.03 + 0.48 * i, 0.44, 0.46, 0.47])
        if 'low' in o:
            poly(ax, o['low'], fc='#dde6da', ec='#333', lw=1.2)
        poly(ax, o['roof'], fc='#eef1f4', ec='#333', lw=1.4)
        if 'low' in o:
            ax.text(146, L + 32, 'low porch roof, 2:12', size=8, ha='center', va='center')
            ax.plot(*zip(*o['ridge']), color=RED, lw=2)
            ax.text(g.E_RIDGE + 5, 60, 'RIDGE', size=9, color=RED, rotation=90, va='center')
            for x, dg in ((118, 180), (234, 0)):
                arrow(ax, (x + (30 if dg else -30), 180), dg, 60, 'down 4:12', '#333', 9, 34)
        else:
            arrow(ax, (176, 250), 270, 110, 'down 2:12', '#333', 9, 16)
        poly(ax, o['out'], fc='none', ec='#888', lw=0.9, ls='--')
        for a, b in ([((-14, -14), (W + 14, -14))] if i == 0 else [((-14, -14), (-14, L + B + 14)), ((W + 14, -14), (W + 14, L + 14)), ((B, L + 54), (214, L + 54))]):
            ax.plot(*zip(a, b), color=GLASS, lw=4, solid_capstyle='butt')
        ax.set_title(f"{o['key']}: {'one shed roof, 2:12' if i == 0 else 'gable-end roof, 4:12, ridge N-S'}", size=11, weight='bold', loc='left')
        ax.set_xlim(-40, W + 40)
        ax.set_ylim(-40, L + B + 30)
        ax.set_aspect('equal')
        ax.axis('off')
    # sections
    ht = lambda ax, x, z, t, ha='left': (ax.plot([x - 6, x + 6], [z, z], color=DIM, lw=1), ax.text(x + (9 if ha == 'left' else -9), z, t, size=8.5, color=DIM, ha=ha, va='center'))
    ax = fig.add_axes([0.02, 0.05, 0.32, 0.36])
    z = lambda y: H + sl * y
    poly(ax, [(-14, z(-14)), (L + B + 14, z(L + B + 14)), (L + B + 14, z(L + B + 14) + up), (-14, z(-14) + up)], fc='#c9d2da', ec='#333')
    for y0, y1 in ((0, g.WT), (L + B - g.WT, L + B)):
        poly(ax, [(y0, 0), (y1, 0), (y1, z(y1)), (y0, z(y0))], fc=WALL, ec='#333')
    poly(ax, [(L - g.WT, 80), (L, 80), (L, z(L)), (L - g.WT, z(L - g.WT))], fc=WALL, ec='#333')
    t = o['walls'][0][0][0][1]
    poly(ax, [(t - 3.25, 0), (t + 3.25, 0), (t + 3.25, z(t)), (t - 3.25, z(t))], fc=PART, ec='#333')
    ht(ax, -26, H, height(H), 'right')
    ht(ax, L + B + 26, z(L + B), height(z(L + B)))
    ax.text(t, -14, 'bearing wall', size=8, ha='center')
    ax.text(100, 50, 'bedroom, baths', size=9, ha='center', color=BLUE)
    ax.text(272, 60, 'kitchen + living\nceiling rises to ' + height(z(L)), size=9, ha='center', color=BLUE)
    ax.text(392, 50, 'bump', size=9, ha='center', color=BLUE)
    ax.set_title('D: section S to N, through the bump', size=11, weight='bold', loc='left')
    top_d = z(L + B + 14) + up
    ht(ax, L + B + 26, top_d, 'top ' + height(top_d))
    ax2 = fig.add_axes([0.35, 0.05, 0.31, 0.36])
    q, R, h = g.E_PITCH, g.E_RIDGE, H + g.E_HEEL
    tz = lambda x: h + q * min(x, W - x)
    lo = lambda x: g.e_ceiling(x)
    poly(ax2, [(-14, tz(-14)), (R, tz(R)), (W + 14, tz(W + 14)), (W + 14, tz(W + 14) + 3), (R, tz(R) + 3), (-14, tz(-14) + 3)], fc='#c9d2da', ec='#333')
    ax2.plot([g.WT, R, W - g.WT], [lo(g.WT), lo(R), lo(W - g.WT)], color='#555', lw=1.8)
    for f in (.3, .7):
        x = W * f
        ax2.plot([x, x], [lo(x), tz(x)], color='#888', lw=1)
        ax2.plot([x, R], [lo(x), tz(R)], color='#888', lw=1)
    ax2.plot([R, R], [lo(R), tz(R)], color='#888', lw=1)
    for x0 in (0, W - g.WT):
        poly(ax2, [(x0, 0), (x0 + g.WT, 0), (x0 + g.WT, H), (x0, H)], fc=WALL, ec='#333')
    ax2.add_patch(Circle(g.E_ROUND[:2], g.E_ROUND[2], fc='#dcecfa', ec=GLASS, lw=1.6))
    ax2.text(g.E_ROUND[0] + 17, g.E_ROUND[1] - 3, 'round\nwindow', size=7.5, color=GLASS, va='center')
    ht(ax2, -26, H, height(H), 'right')
    ht(ax2, R + 14, tz(R) + 3, 'top ' + height(tz(R) + 3))
    ax2.text(R - 40, 45, 'kitchen + living\nceiling rises to ' + height(lo(R)), size=9, ha='center', color=BLUE)
    ax2.set_title('E: section W to E, looking N', size=11, weight='bold', loc='left')
    # E from the N: E is on the left
    ax3 = fig.add_axes([0.67, 0.05, 0.31, 0.36])
    X = lambda x: W - x
    poly(ax3, [(X(x), z) for x, z in ((0, 0), (W, 0), (W, tz(W)), (R, tz(R)), (0, tz(0)))], fc='#efe9dc', ec='#333')
    poly(ax3, [(X(x), z) for x, z in ((-14, tz(-14)), (R, tz(R)), (W + 14, tz(W + 14)), (W + 14, tz(W + 14) + 7), (R, tz(R) + 7), (-14, tz(-14) + 7))], fc='#c9d2da', ec='#333')
    ax3.add_patch(Circle((X(g.E_ROUND[0]), g.E_ROUND[1]), g.E_ROUND[2], fc='#dcecfa', ec=GLASS, lw=1.6))
    poly(ax3, [(X(152), 0), (X(200), 0), (X(200), 80), (X(152), 80)], fc='#b9826a', ec='#333')
    poly(ax3, [(X(72), 40), (X(136), 40), (X(136), 80), (X(72), 80)], fc='#dcecfa', ec=GLASS, lw=1.4)
    poly(ax3, [(X(70), 38), (X(138), 38), (X(138), 41.75), (X(70), 41.75)], fc='#777', ec='#333')
    p0 = g.E_PORCH[0]
    poly(ax3, [(X(B), p0 - 9), (X(214), p0 - 9), (X(214), p0 + 9), (X(B), p0 + 9)], fc='#c9d2da', ec='#333')
    poly(ax3, [(X(207), 0), (X(213), 0), (X(213), p0 - 9), (X(207), p0 - 9)], fc='#8a7a60', ec='#333')
    poly(ax3, [(X(x), z) for x, z in ((0, 0), (B, 0), (B, tz(B)), (0, tz(0)))], fc='#e4dccb', ec='#333')
    poly(ax3, [(X(x), z) for x, z in ((-14, tz(-14)), (B + 14, tz(B + 14)), (B + 14, tz(B + 14) + 7), (-14, tz(-14) + 7))], fc='#c9d2da', ec='#333')
    for x, z, t in ((176, 24, 'D1'), (104, 60, 'W1'), (32, 45, 'bump')):
        ax3.text(X(x), z, t, size=8.5, ha='center', color=BLUE)
    ax3.set_title('E: from the N, the front door side', size=11, weight='bold', loc='left')
    for a, w in ((ax, L + B), (ax2, W), (ax3, W)):
        a.plot([-40, w + 40], [0, 0], color='#333', lw=1.5)
        a.set_xlim(*((-62, 502) if a is ax else (-106, 458)))             # one scale for the three
        a.set_ylim(-24, 186)
        a.set_aspect('equal')
        a.axis('off')
    return fig


def main():
    F, rows = compare()
    os.makedirs(g.OUT, exist_ok=True)
    figs = []
    fig = plt.figure(figsize=(17, 11))
    fig.text(0.03, 0.965, 'CMU2 LAYOUT OPTIONS: on the lot', size=17, weight='bold')
    fig.text(0.03, 0.944, "Up = into the parcel, square to the S line. Dotted = the house as staked. Dug = house and porch with 2 ft round them. A study: not in the drawing set.", size=9.5, color=SOFT)
    now = dict(tr={k: v for k, v in F['A']['tr'].items() if k[0] == 'L'}, tank=g.rect(35.45, 9.83, 8, 5.5), ring=g.NOW, porches=g.NOW_SLABS,
               marks=[((56.5, 49.5), ('W1', 60, 4, RED)), ((68.6, 34), ('view', 0, 6, GREEN))])
    for i, (nm, f, o) in enumerate([('NOW', now, None)] + [(o['key'], F[o['key']], o) for o in g.OPTIONS]):
        if o:
            f.update(porches=[f['porch']], marks=marks(o))
        ax = fig.add_axes([0.02 + 0.325 * (i % 3), 0.54 - 0.42 * (i // 3), 0.30, 0.36])
        site(ax, f, nm, None if o is None else g.NOW)
        ax.set_title('Now' if o is None else f"{o['key']}. {o['name'].capitalize()}", size=12, weight='bold', loc='left')
    fig.text(0.03, 0.095, 'Septic: 200 gpd in fine sand, four trenches of 18 ft 2 in. (274 SF of credit, 250 needed); in D and E trench 3 is 14 ft (257 SF). Wet-season water at 42 in. as you asked me to assume. Nobody has evaluated the soil yet.\n'
             'The bush you want to keep is not taped, so it is not here: it may stand in trench 4. Roof water must leave 15 ft clear of the reserve trenches when they are built.', size=9.5, color=SOFT, va='top', linespacing=1.5)
    figs.append(fig)
    fig = plt.figure(figsize=(17, 11))
    fig.text(0.03, 0.955, 'CMU2 LAYOUT OPTIONS: sizes, and how the rooms work', size=17, weight='bold')
    table(fig.add_axes([0.03, 0.42, 0.94, 0.51]), rows, [0.17, 0.138, 0.138, 0.138, 0.138, 0.139, 0.139], 9)
    table(fig.add_axes([0.03, 0.04, 0.94, 0.35]), USE, [0.25, 0.25, 0.25, 0.25], 9.5)
    fig.text(0.03, 0.02, 'Sun on W1: geometry only, middle of the counter; trees are not counted. High round and strip windows are not drawn in the options; they can stay in A to D.', size=9, color=SOFT)
    figs.append(fig)
    for o in g.OPTIONS:
        f = F[o['key']]
        fig = plt.figure(figsize=(17, 11))
        fig.text(0.03, 0.955, f"OPTION {o['key']}: {o['name']}", size=18, weight='bold')
        fig.text(0.03, 0.932, o['sub'][0].upper() + o['sub'][1:], size=11, color=SOFT)
        plan(fig.add_axes([0.02, 0.03, 0.66, 0.89]), o, f)
        fig.text(0.03, 0.02, 'Green: clear room sizes, wall to wall, as on A-101.' + (' Brown: clearances, rounded down to the inch.' if 'dims' in o else ''), size=9, color=SOFT)
        fig.text(0.70, 0.90, '\n'.join(NOTES[o['key']]), size=10.5, va='top', linespacing=1.35)
        ax = fig.add_axes([0.69, 0.02, 0.29, 0.42])
        k = [q['key'] for q in g.OPTIONS].index(o['key']) + 2
        table(ax, [['', 'NOW', 'OPTION ' + o['key']]] + [[r[0], r[1], r[k]] for r in rows[1:]], [0.42, 0.29, 0.29], 8.2, 1.36)
        figs.append(fig)
    figs.append(roofs())
    with PdfPages(os.path.join(g.OUT, 'cmu2_layout_options.pdf')) as pdf:
        for i, fig in enumerate(figs):
            pdf.savefig(fig)
            fig.savefig(os.path.join(g.OUT, f'cmu2_layout_options_{"0 use A B C D E roofs".split()[i]}.png'), dpi=90)
            plt.close(fig)
    for r in rows:
        print(' | '.join(r))
