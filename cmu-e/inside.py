"""A-401 to A-404, A-501, A-601 to A-603: inside elevations, shower, schedules."""
import math

import design as d
import links
import model as m
import plan
import services as sv
from book import sheet
from details import SEAL, T, WET, bond, course
from sheet import *                                                   # noqa: F401,F403

C = d.CEILING
VIOLET = PURPLE


def device(v, h, z, s, kind='out', d_=None):
    d_ = d_ or (0, 2.2 * v.k + 7)
    if kind == 'out':
        v.box(h - 1.4, z - 2.2, h + 1.4, z + 2.2, c=VIOLET, w=.9, fill='#ffffff')
    elif kind == 'sw':
        v.box(h - 1.4, z - 2.2, h + 1.4, z + 2.2, c='#a07000', w=.9, fill='#fff1a8')
    v.text((h, z), s, 8, VIOLET if kind == 'out' else '#7a5600', d=d_)


def frame(v, a, b, name, z1=None, floor=True, fill=None):
    """The outline of a wall between a and b on the paper, its name under it."""
    a, b = min(a, b), max(a, b)
    v.box(a, 0, b, z1 or C, w=1.2, fill=fill)
    v.text(((a + b) / 2, -8), name, 8.5, bold=True)


def toilet_front(v, h, z0=0):
    v.link(h - 8.5, 0, h + 8.5, 32.8, links.URL['TOILET'])
    v.box(h - 8.5, 15.5, h + 8.5, 32.8, w=.7, fill='#ffffff')
    v.poly([(h - 5, 0), (h + 5, 0), (h + 7, 12), (h + 7.4, 17), (h - 7.4, 17), (h - 7, 12)], w=.7, fill='#ffffff')
    v.box(h - 7.6, 17, h + 7.6, 18, w=.6, fill='#ffffff')


def bar(v, a, b, z, s=None):
    """A grab bar on X-8."""
    v.line((a, z), (b, z), c=RED, w=2.2, dash=DASH)
    if s:
        v.text(((a + b) / 2, z), s, 8, RED, d=(0, 10 + 5 * s.count('\n')))


def linen(v, span):
    """The half bath's shelves; span(deep): from, to on the paper's x, of an 18" one or of the deep one."""
    q = d.LINEN
    for z in (*q['z'], q['deep']):
        a, b = span(z == q['deep'])
        v.box(a, z - q['t'], b, z, w=.6, fill=WOOD_F)


def tiles(v, a, b, z1=84.0, mark=None):
    a, b = min(a, b), max(a, b)
    v.box(a, 0, b, z1, w=.6, fill='#eef4f7')
    for i in range(1, 7):
        v.line((a, z1 * i / 7), (b, z1 * i / 7), c='#9fb4bf', w=.35)
    x = a + 24
    while x < b - 1:
        v.line((x, 0), (x, z1), c='#9fb4bf', w=.35)
        x += 24


# ================================================================ A-401
@sheet('A-401', 'BATH ELEVATIONS', 'Blocking, tile', '1/2" = 1\'-0"', index='Bath elevations: fixtures, blocking, shower tile', notes=[
    ('BLOCKING', ['A provision (G-003). Solid 2x10 between the studs, flat, flush with their face, middle at 34" AFF: the brown bands. In the shower also a band at 60" to 70".',
                  'Each end nailed to its stud so that the band takes 250 lb at any point, in any direction. Photographs, a tape in the picture, before the walls close.']),
    ('BLOCK WALL S, IN THE SHOWER', ['A provision too: the cells at 11\'-0" and 14\'-4" E of K1, on both sides of the window, are grouted over their whole height (S-302).']),
    ('TOILETS', [f"{d.TOILET['name']}, 18\" x 29-1/2\" x {fin(d.TOILET['h'], 8)}, rim 17\", 12\" rough-in. Each stands with its middle 1'-6\" from the finished side wall: P-SIDE in the master bath, P-BED in the half bath; 15\" is the least (FBC-P 405.3.1)."]),
    ('MIRRORS', ['None in the contract: the owner hangs framed ones.'])])
def a401(sh):
    bath_walls(sh)
    hb, x0, x1 = d.X_LAU + d.H6, d.X_SIDE + d.H6, d.X_BW
    yS, yN, a, w1 = d.Y0, d.Y_WET - d.H6, d.Y_WET + d.H6, m.PART['P-NIC']['box'][2]
    sh.notes(30, 795, 530, 335, [
        ('SHOWER WALLS', ['TILE: 12 x 24 rectified ceramic or porcelain, laid flat, stacked, 1/8" joints, seven whole courses above the shower\'s edge; the lowest is cut to the slope of the floor. Metal trim on the top edge, sealed.',
                          'STUD WALLS: cement backer board (HardieBacker 500 or equal), not plywood, up to the ceiling. BLOCK WALL S: no board, about 1/4" of mortar to level it.',
                          'MEMBRANE on all three, up to the top of the tile, over the floor\'s liner (A-501), and round the window into its opening.', 'SOFT JOINT: silicone in the grout color where block meets board, and in every inside corner.',
                          'ABOVE THE TILE: a thin skim coat, then bath paint, Ghiaccio (A-602).'])])
    sh.notes(600, 795, 530, 335, [
        ('WINDOW IN THE SHOWER (WM)', ['Fiberglass frame, obscure safety glass (R308.4.5). Its sill is one piece of honed marble like the other inside sills, sealed, sloped 1/4" to the shower, over the membrane (A-303). Sides and head tiled. Crank handle: stainless.']),
        ('SINKS', [f"Half bath: {d.HB_SINK['name']}, wall hung, white, on 2x10 blocking. Master bath: {d.MB_SINK['name']}, vitreous china, bolted to 2x10 blocking. Faucets: {d.FAUCET}."]),
        ('LINEN SHELVES, BY THE OWNER', [f"3/4\" plywood on cleats between P-WET and P-OFF: four 18\" deep in front of P-NIC, and over them, 6'-8 3/4\" up, one {fin(hb - x0, 4)} deep that rests on P-NIC and runs back to P-SIDE. It closes the top of the office's niche: seal its edges and its joint on P-NIC with acoustic sealant."]),
        ('THE ROOM', [f"Master bath {fi(x1 - x0)} x {fi(yN - yS)}, half bath {fi(x1 - w1)} x {fi(d.Y_OFF - d.H6 - a)}, its shelves in that, and the sink alcove {fi(x1 - hb)} wide. In front of both toilets and sinks 36\" and more stay clear."])])
    sh.bar(940, 1135, 24, 5)


def bath_walls(sh, bars=False):
    """The walls of both baths, seen square on; bars: with the grab bars of X-8."""
    y1, y2, L = 372, 748, d.LOW_CEILING
    bar_ = bar if bars else lambda *a: None
    s, hb = d.FIX['SHOWER']['box'], d.X_LAU + d.H6
    x0, x1 = d.X_SIDE + d.H6, d.X_BW
    yS, yN = d.Y0, d.Y_WET - d.H6
    mb, hbc = sv._mb[0], sv._hb[0]                                    # the toilets' middles
    # 1 N wall of the master bath, looking N
    v = sh.view(30, y1, 24, x0, 0)
    v.box(x0, 29.4, x1, 38.6, c=None, fill='#ead9b8')
    frame(v, x0, x1, 'MASTER BATH, N WALL')
    toilet_front(v, mb)
    bar_(v, mb - 12, mb + 24, 35)
    if bars:
        v.text((113, 43.6), 'bar, 36"', 8, RED)
    v.box(138, 27.5, 160, 33.25, w=.8, fill='#ffffff')
    v.link(138, 0, 160, 33.25, links.URL['MB_SINK'])
    v.link(146, 33.25, 152, 40, links.URL['FAUCET'])
    v.poly([(146, 0), (152, 0), (151, 27.5), (147, 27.5)], w=.7, fill='#ffffff')
    v.line((149, 33.3), (149, 39), (147, 39), w=1.6)
    v.box(137, 79, 161, 82, w=.8, fill='#fff1a8')
    v.link(137, 79, 161, 82, links.URL['LIGHT_BAR'])
    v.text((149, 86.5), 'M1', 8, '#7a5600')
    device(v, 134, 44, '10', d_=(-9, 8))
    device(v, 106, 18, '11')
    grille(v, 'EG-2', lambda x: x)
    v.text((sv.PORT_E - 5, sv.RA_Z), 'EG-2, exhaust (M-101)', 8, TEAL, align='right')
    v.dim((x1 - 8, 0), (x1 - 8, 33.25), 0, 'rim 33-1/4"')
    v.dim((x0, 58), (mb, 58), 0, '1\'-6"')
    v.dim((mb, 58), (149, 58), 0)
    v.done()
    # 2 W wall, looking W: S at left
    v = sh.view(305, y1, 24, yS, 0)
    tw, te = d.SHOWER['tile_w'], d.SHOWER['tile_e']
    tiles(v, yS, tw)
    v.box(tw, 29.4, yN, 38.6, c=None, fill='#ead9b8')
    frame(v, yS, yN, 'MASTER BATH, W WALL')
    bar_(v, yN - 54, yN - 12, 34, 'bar, 42"')
    bar_(v, yS + 3, yS + 36, 32)
    if bars:
        v.text((yS + 19.5, 32), 'bar, 33"', 8, RED, d=(0, -10))
    vy, vz = d.SHOWER['valve']
    v.circle((vy, vz), 3, w=1)
    v.text((vy - 5, vz - 7), 'valve', 8)
    hy = d.SHOWER['hand'][0]
    v.line((hy, 42), (hy, 70), w=1.8)
    v.box(hy - 1.6, 64, hy + 1.6, 68, w=.8, fill='#dddddd')
    v.text((hy, 74), 'hand shower', 8)
    v.box(27.6 - 8, 83.2, 27.6 + 8, 84.4, w=.8, fill='#cccccc')
    v.link(27.6 - 8, 82, 27.6 + 8, 86, links.URL['SHOWER_HEAD'])
    v.line((27.6, 84.4), (27.6, C), w=1.6)
    v.dim((vy + 8, 0), (vy + 8, vz), 0)
    v.lead((27.6, 97), (44, 99.3), 'rain head, straight\ndown from the ceiling', align='left')
    v.dim((yS, 89), (tw, 89), 0, 'tile 4\'-0", two whole tiles')
    v.dim((yS + 34, 0), (yS + 34, 84), 0, "7 courses, 7'-0\"", at=.8)
    v.text((tw + 19, 70), 'plywood,\nclear', 8, BROWN)
    v.done()
    # 3 S wall, looking S: E at left
    v = sh.view(590, y1, 24, -x1, 0)
    tiles(v, -x1, -x0)
    frame(v, -x1, -x0, 'MASTER BATH, S WALL (BLOCK)')
    o = m.OPEN['WM']
    a, b = -o['a'][0], -o['b'][0]                                     # E jamb, W jamb
    v.box(a, 40, b, 80, w=1.0, fill='#e3eef6')
    v.line((b, 78), (a, 60), (b, 42), w=.4, dash=FINE)
    v.text(((a + b) / 2, 60), 'WM', 8.5, BLUE, True)
    v.box(a - 1, 38.8, b + 1, 40, w=.8, fill='#9aa0a6')
    v.dim((b + 31, 0), (b + 31, 40), 0, "sill 3'-4\"", at=.3)
    v.dim((a, 84), (b, 84), 0)
    bar_(v, -132, -108, 34, 'bar, 24"')
    if bars:
        v.line((-172.5, 38), (-172.5, 56), c=RED, w=2.4, dash=DASH)
        v.text((-175.5, 47), 'bar, 18"', 8, RED, ang=90)
    v.text((-118, 91), 'bath paint, Ghiaccio', 8)
    v.done()
    # 4 E wall, looking E: N at left
    v = sh.view(870, y1, 24, -yN, 0)
    tiles(v, -te, -yS)
    v.dim((-te, 89), (-yS, 89), 0, 'tile to the door opening')
    v.box(-yN, 29.4, -86, 38.6, c=None, fill='#ead9b8')
    frame(v, -yN, -yS, 'MASTER BATH, E WALL')
    v.box(-86, 0, -49, 81, w=1.0, fill='#f4f4f4')
    v.text((-67.5, 45), 'D6', 9, RED, True)
    v.text((-67.5, 38), 'barn door on the\nfar side', 8)
    device(v, -90, 48, '$gh', 'sw', (3, 14))
    bar_(v, -40, -16, 34, 'bar, 24"')
    v.done()
    # half bath
    v = sh.view(30, y2, 24, -x1, 0)
    v.box(-x1, 29.4, -hb, 38.6, c=None, fill='#ead9b8')
    frame(v, -x1, -x0, 'HALF BATH, S WALL', L)
    toilet_front(v, -hbc)
    bar_(v, -hbc - 12, -hbc + 24, 35, 'bar, 36"')
    w0, w1 = m.PART['P-NIC']['box'][0], m.PART['P-NIC']['box'][2]
    v.box(-w1, 0, -w0, d.NIC_H, w=.7, fill='#fbf5e8')
    v.text((-(w0 + w1) / 2, 40), 'P-NIC, cut', 8, BROWN, ang=90)
    linen(v, lambda deep: (-hb, -x0 if deep else -w1))
    v.text((-(w1 + hb) / 2, 39), 'LINEN\n18"', 8, BROWN)
    device(v, -134, 18, '9')
    v.dim((-hbc, 62), (-hb, 62), 0)
    v.dim((-x1, 62), (-hbc, 62), 0, '1\'-6"')
    v.dim((-hb, 86), (-x0, 86), 0, fin(hb - x0, 4))
    v.done()
    v = sh.view(305, y2, 24, d.Y_WET + d.H6, 0)
    a = d.Y_WET + d.H6
    frame(v, a, d.Y_MID - d.H6, 'HALF BATH, W WALLS', L)
    v.box(147.5, 28.9, 177.4, 34, w=.9, fill='#ffffff')
    v.link(147.5, 22, 177.4, 34, links.URL['HB_SINK'])
    v.link(159.5, 34, 165.5, 41, links.URL['FAUCET'])
    v.box(147.5, 22, 177.4, 31, c=BROWN, w=.6, dash=FINE)
    v.line((162.5, 34), (162.5, 40), (161, 40), w=1.6)
    v.line((162.5, 28.9), (162.5, 21), (160, 21), w=1.4)
    v.box(150.5, 79, 174.5, 82, w=.8, fill='#fff1a8')
    v.link(150.5, 79, 174.5, 82, links.URL['LIGHT_BAR'])
    v.text((162.5, 86.5), 'H1', 8, '#7a5600')
    device(v, 180, 44, '8')
    v.line((d.Y_OFF - d.H6, 0), (d.Y_OFF - d.H6, L), w=.9)
    linen(v, lambda deep: (a, d.Y_OFF - d.H6))
    v.text((119, 70), 'LINEN shelves', 8, BROWN)
    v.dim((136, d.LINEN['z'][2]), (136, d.LINEN['z'][3]), 0, '16"')
    v.dim((170, 0), (170, 28.9), 0, 'rim 34"')
    v.done()
    v = sh.view(590, y2, 24, d.X_LAU + d.H6, 0)
    frame(v, hb, x1, 'HALF BATH, N WALL', L)
    v.box(143.5, 0, 182, 82.5, w=1.0, fill='#f4f4f4')
    v.text((162.7, 45), 'D4', 9, RED, True)
    device(v, 138, 48, '$f', 'sw')
    v.done()
    v = sh.view(790, y2, 24, -(d.Y_MID - d.H6), 0)
    v.box(-(a + 60), 29.4, -a, 38.6, c=None, fill='#ead9b8')
    frame(v, -(d.Y_MID - d.H6), -a, 'HALF BATH, E WALL', L)
    v.dim((-(a + 66), 0), (-(a + 66), L), 0, at=.7)
    v.link(-(a + 30), 0, -(a + 1), 32.8, links.URL['TOILET'])
    v.box(-(a + 8.5 + 1), 15.5, -(a + 1), 32.8, w=.7, fill='#ffffff')
    v.poly([(-(a + 30), 17), (-(a + 9), 17), (-(a + 9), 0), (-(a + 22), 0), (-(a + 27), 12)], w=.7, fill='#ffffff')
    bar_(v, -(a + 54), -(a + 12), 34, 'bar, 42"')
    v.done()
    sh.head(30, 30, 'MASTER BATH')
    sh.head(30, 434, 'HALF BATH', 'Its ceiling is dropped: 7\'-7", the fresh air unit over it (M-101)')


# ================================================================ A-402
def grille(v, i, h):
    """Grille i of the ERV in its wall, seen square on; h: plan position along the wall -> paper."""
    wall, z = sv.GRILLE_WALL[i]
    x, y = next(g[1:3] for g in sv.GRILLES if g[0] == i)
    s, (w, t) = (y if wall[-1] in 'EW' else x), sv.GRILLE
    a, b = sorted((h(s - w / 2), h(s + w / 2)))
    v.box(a, z - t / 2, b, z + t / 2, c=TEAL, w=1.1, fill='#d9eef2')


def grille_t3(v, h):
    """The dryer's air grille over the door D3, seen square on; h: plan x -> paper."""
    t = sv.T3
    a, b = h(t['x'] - t['w'] / 2), h(t['x'] + t['w'] / 2)
    v.box(a, t['z'] - t['h'] / 2, b, t['z'] + t['h'] / 2, c=TEAL, w=1.1, fill='#d9eef2')
    v.text((h(t['x']), t['z']), 'T-3', 8, TEAL)


@sheet('A-402', 'LAUNDRY', 'Washer, dryer, dryer duct', 'AS NOTED', index='Laundry: washer, dryer, dryer duct, makeup air, clearances', notes=[
    ('MACHINES (BY THE OWNER)', [f"Models may vary. Drawn: large units, to keep room. Washer {d.WASHER['name']}, 217 lb, 120 V. Dryer {d.DRYER['name']}, 240 V, 30 A. Each on a {d.PEDESTAL['name']} pedestal, 13-5/8\" high."]),
    ('DRYER DUCT', ['4" rigid smooth metal, straight from the port to the hood, about 15". No screws into the airway, no screen.', 'One hole 4-1/2" through an open block cell, 13\'-8" N of K1 and 31" AFF. Port position estimated: MEASURE THE DELIVERED DRYER BEFORE CORING.']),
    ('MAKEUP AIR (M1502.6.1)', [f'Grille T-3 in P-MID over the door D3, above its header, its middle {fi(sv.T3["z"])} up: one on each face of the wall, the bay open between them, 48 sq in free at least each; and the 1" gap under D3. Block neither.']),
    ('THE WAY TO THE OFFICE', ['It goes through this room, 43" between the machines. D2 and D3 stand opposite each other.'])])
def a402(sh):
    x0, x1, y0, y1 = d.X0, d.X_LAU - d.H6, d.Y_OFF + d.H6, d.Y_MID - d.H6
    v = sh.view(60, 330, 16, 0, y0)
    v.box(0, y0 - 6.5, T, y1 + 6.5, w=.7, fill=BLOCK_F)
    for p in ('P-MID', 'P-OFF', 'P-LAU'):
        for b in m.solids(m.PART[p]):
            q = (max(b[0], 0), max(b[1], y0 - 6.5), min(b[2], x1 + 6.5), min(b[3], y1 + 6.5))
            if q[2] > q[0] and q[3] > q[1]:
                v.box(*q, w=.7, fill=WOOD_F)
    D, Wa = d.FIX['DRYER']['box'], d.FIX['WASHER']['box']
    for b, n, s in ((D, 'DRYER\n29" x 31-1/2"', 1), (Wa, 'WASHER\n29" x 31-1/8"', -1)):
        v.box(*b, w=1.0, fill='#ffffff')
        v.text(((b[0] + b[2]) / 2, (b[1] + b[3]) / 2), n, 8, bold=True)
    v.box(T - 13, 162, D[0], 166, w=.8, fill='#dfe6ea')
    v.box(-5, 160, -2, 168, w=.8, fill='#c9d1d6')
    v.arc((D[2], D[1]), 24, 0, 60, w=.4, dash=FINE)
    v.arc((Wa[0], Wa[3]), 24, 180, 240, w=.4, dash=FINE)
    v.dim((x0, y0 - 14), (D[0], y0 - 14), 0, '5"')
    v.dim((D[0], y0 - 14), (D[2], y0 - 14), 0)
    v.dim((D[2], y0 - 14), (Wa[0], y0 - 14), 0)
    v.dim((Wa[0], y0 - 14), (Wa[2], y0 - 14), 0)
    v.dim((Wa[2], y0 - 14), (x1, y0 - 14), 0, '4"')
    v.dim((66, y0), (66, y1), 0, "3'-0\"")
    v.dim((x0, y1 + 14), (x1, y1 + 14), 0)
    v.box(122.4, 156, 127, 164, c=BLUE, w=1, fill='#dfe9f7')
    v.text((103, 177), 'washer box', 8, BLUE)
    v.line((112, 176), (123, 165), c=BLUE, w=.4)
    v.text((53, y1 + 3), 'D3', 8.5, RED, True)
    v.text((66.7, y0 - 3), 'D2', 8.5, RED, True)
    t3 = sv.T3
    a, b = t3['x'] - t3['w'] / 2, t3['x'] + t3['w'] / 2
    v.box(a, y1 - 1, b, y1 + 7.5, c=TEAL, w=1.0, dash=FINE)            # over the door
    v.text((t3['x'], y1 + 3.2), 'T-3', 8, TEAL)
    device(v, 24, y1 + 1, '6', d_=(12, 4))
    device(v, x1 + 1, 172, '7', d_=(12, 4))
    v.done()
    sh.head(30, 50, 'PLAN', '3/4" = 1\'-0"', no='1')
    v = sh.view(60, 940, 16, 0, 0)
    v.box(0, 0, T, d.BLOCK_H, w=.7, fill=BLOCK_F)
    bond(v, d.BLOCK_H)
    v.box(x1, 0, x1 + 6.5, C, w=.7, fill=WOOD_F)
    v.line((x0, C), (x1, C), w=1.2)
    v.line((0, 0), (x1 + 6.5, 0), w=1.4)
    v.box(47.5, 1, 86, 82.5, w=.9, fill='#f4f4f4')
    v.text((66.7, 30), 'D3\ninto the kitchen,\n1" gap', 8, RED)
    P = d.PEDESTAL['h']
    for b, h, n in ((D, d.DRYER['h'], 'DRYER'), (Wa, d.WASHER['h'], 'WASHER')):
        v.box(b[0], 0, b[2], P, w=.8, fill='#ffffff')
        v.link(b[0], 0, b[2], P + h, links.URL[n])
        v.box(b[0], P, b[2], P + h, w=.9, fill='#ffffff')
        v.text(((b[0] + b[2]) / 2, P + 26), n, 8.5, bold=True)
        v.text(((b[0] + b[2]) / 2, P / 2), 'pedestal', 8)
    v.box(-2, 29, D[0], 33, w=.8, fill='#dfe6ea')
    v.box(-5, 27, -2, 35, w=.8, fill='#c9d1d6')
    grille_t3(v, lambda x: x)
    device(v, 24, next(q[4] for q in sv.OUTLETS if q[0] == 6), '6')
    v.dim((30, 0), (30, P + d.DRYER['h']), 0, "4'-6 1/2\"", at=.42)
    v.dim((52, 0), (52, C), 0, at=.8)
    v.dim((114, P + 40.75), (114, C), 0)
    v.box(x1, 43, x1 + 3.6, 53, c=BLUE, w=1, fill='#dfe9f7')
    v.lead((x1 + 2, 48), (x1 - 5, 64), 'washer box, 43" to 53" AFF', c=BLUE, align='right')
    v.done()
    sh.head(30, 430, 'LOOKING N', '3/4" = 1\'-0"', no='2')
    v = sh.view(790, 420, 12, 0, 16)
    course(v, 8, 6)
    v.box(-1.5, 8, 0, 56, w=.5, fill=FOAM_F)
    v.box(-2, 8, -1.5, 56, w=.5, fill=EIFS_F)
    v.box(-2, 28.8, T, 33.2, w=.5, fill='#ffffff')
    v.box(-4, 29, 12.6, 33, w=1, fill='#dfe6ea')
    v.poly([(-6, 27), (-2, 27), (-2, 35.5), (-4, 35.5), (-6, 31)], w=.9, fill='#c9d1d6')
    v.box(12.6, 13.6, 34, 54.5, w=1, fill='#ffffff')
    v.link(12.6, 13.6, 34, 54.5, links.URL['DRYER'])
    v.text((23, 34), 'dryer', 8.5, bold=True)
    v.dim((T, 24), (12.6, 24), 0, '5"')
    v.dim((40, 16), (40, 31), 0, 'to the floor 31"', d=(0, 0))
    v.lead((-3, 31), (-9, 44), 'hood with flap,\nno screen', align='right')
    v.lead((4, 28.9), (4, 3), 'sleeve sealed: A-303, detail 5', align='left')
    v.done()
    sh.head(690, 50, 'DRYER DUCT, LOOKING N', '1" = 1\'-0"', no='3')
    _, th = sh.table(690, 560, 'CLEARANCES', ['CLEARANCE', 'MINIMUM', 'AS DRAWN'], [
        ['Dryer, behind', '5"', '5"'], ['Dryer, sides (N, S)', '1"', f"{fin(y1 - D[3])}, {fin(D[1] - y0)}"], ['Dryer, in front', '21"', fin(Wa[0] - D[2])], ['Over the dryer', '18" if a shelf', f"{fin(C - P - d.DRYER['h'])} to the ceiling"],
        ['Washer, behind', '4"', '4"'], ['Washer, sides', '1"', f"{fin(Wa[1] - y0)}, {fin(y1 - Wa[3])}"], ['Dryer outlet to the dryer\'s side', '24" at most', 'over it, 5\'-2" up'], ['Washer outlet', '60" at most', 'behind it'],
        ['Washer drain, AFF', '37-5/8"', '43" to 53" box'], ['Hood to a window or door that opens', '36" (M1502.3)', "7'-0\" and more"], ['Makeup air, high', '48 sq in', 'T-3, 14" x 8"'], ['Makeup air, low', '24 sq in', 'gap under D3, 36 sq in']],
             widths=[190, 110, 140])
    sh.notes(690, 560 + th + 26, 440, 540 - th, [('ORDER OF WORK', ['Sleeve as the block is laid, plugged. Plywood by the owner after the rough inspection. Machines on move-in; the dryer\'s duct is connected and its airflow felt at the hood with the owner present.']),
                                  ('WATER', ['Washer box with arrestors, quarter-turn valves, 2" standpipe (P-101, P-102). The condensate of two heat pumps drips into it from above, with an air gap (M-102). No floor drain.'])])


# ================================================================ A-403
def studs_elev(v, p, h, a, b, z1):
    """Studs of wall p between a and b seen square on; h: along the wall -> paper."""
    from arch import stud_list
    v.box(h(a), 0, h(b), 1.5, w=.6, fill=WOOD_F)
    for s in stud_list(m.PART[p]):
        if a - .1 <= s <= b + .1:
            v.box(h(s - .75), 1.5, h(s + .75), z1(s) - 3, w=.5, fill='#f6ecd6')
    n = 24
    q = [(h(a + (b - a) * i / n), z1(a + (b - a) * i / n)) for i in range(n + 1)]
    v.poly(q + [(x, z - 3) for x, z in reversed(q)], w=.6, fill=WOOD_F)
    if p == d.NICHE['wall'] and b > d.NICHE['at']:
        y0, y1 = d.NICHE['at'], d.NICHE['at'] + d.NICHE['ro']
        v.box(h(y0), 0, h(y1), d.NIC_H, w=.9, fill='#ffffff')
        v.box(h(y0 - 1.5), d.NIC_H, h(y1 + 1.5), d.NIC_H + 1.5, w=.6, fill=WOOD_F)
    for mk in m.PART[p]['doors']:
        o = m.DOOR[mk]
        if a <= o['at'] and o['at'] + o['ro'] <= b:
            v.box(h(o['at']), 0, h(o['at'] + o['ro']), 82.5, w=.9, fill='#ffffff')
            v.box(h(o['at'] - 1.5), 82.5, h(o['at'] + o['ro'] + 1.5), 88, w=.6, fill=WOOD_F)
            v.text((h(o['mid']), 44), mk, 9, RED, True)


@sheet('A-403', 'WALLS WITH EVERY TRADE', 'Stud bays of the five busy stud walls', '3/8" = 1\'-0"', index='Walls with every trade: stud bays of the five busy stud walls', notes=[
    ('WHAT THIS IS FOR', ['Five stud walls carry water, drains, vents, refrigerant, wires, data and the electrical panel at once. Agree the order of work here before drilling.']),
    ('RULES', ['Studs 2x6; in P-BED 2x4. Holes at most 60% of the stud, 5/8" from its edges; steel plates where a pipe or wire is within 1-1/4" of a face (R602.6, P2603.2.1).', 'No wall carries the roof: but do not cut a stud through.', 'Boxes and stubs allow for the owner\'s 1/2" plywood (G-004).']),
    ('ORDER', ['1. Drains and vents. 2. Water. 3. Panel, wires. 4. Data. 5. Blocking. 6. Pressure test, inspection, photographs. 7. Wool. 8. Plywood.']),
    ('COLORS', ['Green: drains and vents. Blue: cold. Red: hot. Blue dashes: condensate of the heat pumps. Orange: refrigerant lines; orange dashes: hot-water return. Violet: electrical. Teal: air, data.'])])
def a403(sh):
    ceil = lambda s: d.BEAM_TOP + .5
    vt = lambda x: d.vault(x) - .5
    v = sh.view(40, 374, 32, 0, 0)
    studs_elev(v, 'P-MID', lambda x: x, d.X0, d.X1, vt)
    v.line((d.X0, C), (d.X1, C), c='#888888', w=.7, dash=DASHDOT)
    v.text((300, 110), 'blocks at the flat ceiling line', 8, '#555555')
    P = sv.PANEL
    v.box(P['x'] - P['w'] / 2, P['z'][0], P['x'] + P['w'] / 2, P['z'][1], c=VIOLET, w=1.3, fill='#f3e9fb')
    v.text((P['x'], 50), 'PANEL', 8, VIOLET, True, ang=90)
    v.line((P['x'], 0), (P['x'], P['z'][0]), c=VIOLET, w=2)
    for i in (-4, 0, 4):
        v.line((P['x'] + i, P['z'][1]), (P['x'] + i, vt(P['x']) + 4), c=VIOLET, w=.7)
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if w.startswith('P-MID'):
            device(v, x, z, str(no), d_=(-9, 12) if no == 14 else (9, 12) if no == 25 else None)
    for x, y, w, s in sv.SWITCHES:
        if w.startswith('P-MID'):
            device(v, x, 48, '$' + s, 'sw', (0, -13) if s in ('f', 'b') else (0, 12))
    grille_t3(v, lambda x: x)
    v.line((d.X_LAU + d.H6, d.LOW_CEILING + .5), (d.X_BW, d.LOW_CEILING + .5), c='#888888', w=.7, dash=DASHDOT)
    grille(v, 'SR-3', lambda x: x)
    v.text((sv.SR_X - 5, sv.PORT_Z + 2), 'SR-3', 8, TEAL, align='right')
    h = sv.HEADS[1]
    a, _, b, _ = sv.head_box(h)
    v.box(a, h['z'] - 6, b, h['z'] + 6, c=TEAL, w=1.1, dash=DASH)
    v.text((h['at'] + 4, h['z'] + 1.5), 'HP-2', 8, TEAL, True)
    v.line((h['drain'][0][0], sv.drain_z(h, 0)), (d.X_LAU, sv.drain_z(h, 2)), c=BLUE, w=1.6, dash=DASH)
    v.lead((140, 88.7), (150, 70), 'condensate', c=BLUE)
    v.line((h['line'][1][0], sv.LINE_Z), (d.X1 - 5, sv.LINE_Z), (d.X1, 76), c=ORANGE, w=2.4)
    v.text((290, sv.LINE_Z - 7), 'line set HP-2, out through wall E', 8, ORANGE)
    v.dim((d.X0, 0), (P['x'] - P['w'] / 2, 0), -9, above=False)
    v.done()
    sh.head(30, 34, 'P-MID, SEEN FROM THE S (LAUNDRY, HALF BATH, BEDROOM)', 'boxes of both faces; kitchen and living room behind', no='1')
    # P-SIDE from the office (looking E: N at left)
    a, b = d.Y0, d.Y_OFF - d.H6
    v = sh.view(843 + b * 2.25, 374, 32, 0, 0)
    h = lambda y: -y
    studs_elev(v, 'P-SIDE', h, a, b, ceil)
    q, n = sv.HOB, d.NICHE
    v.line((h(b), sv.LINE_Z), (h(a + 7), sv.LINE_Z), (h(a), 76), c=ORANGE, w=2.4)
    v.text((h(60), sv.LINE_Z + 6), 'line set HP-3, out through wall S', 8, ORANGE)
    for z in n['shelves']:
        v.box(h(n['at'] + n['ro']), z - n['t'], h(n['at']), z, c=BROWN, w=.9, fill=WOOD_F)
    v.text((h(n['at'] + 11), 64.5), 'NICHE', 8, BROWN, True)
    v.box(h(q['y']) - 6, q['z'] - 6, h(q['y']) + 6, q['z'] + 6, c=TEAL, w=1.2, fill='#d9eef2')
    v.text((h(q['y']), q['z']), 'PB', 8, TEAL, True)
    v.line((h(q['y']), 0), (h(q['y']), q['z'] - 6), c=TEAL, w=2, dash=DASH)
    v.line((h(q['y']), q['z'] + 6), (h(q['y']), 76), (h(b), 76), c=TEAL, w=1.2, dash=DASH)
    v.dim((h(n['at'] + n['ro']), 0), (h(n['at']), 0), -9, above=False)
    v.dim((h(n['at'] - 5), 0), (h(n['at'] - 5), d.NIC_H), 0, at=.35)
    vy, vz = d.SHOWER['valve']
    for x, c in ((vy - 2, BLUE), (vy + 2, RED)):
        v.line((h(x), vz), (h(x), 112), c=c, w=1.6)
    v.circle((h(vy), vz), 3, w=1, fill='#ffffff')
    v.text((h(vy), vz - 9), 'shower valve\n(far side)', 8)
    grille(v, 'SR-1', h)
    v.text((h(sv.SR_Y['office']), sv.PORT_Z + 9), 'SR-1', 8, TEAL)
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if w in ('P-SIDE W', 'P-NIC W'):
            device(v, h(y), z, str(no), d_=(0, 12) if no == 5 else (0, -12) if no == 2 else (-11, 0))
    for i, x, y, z, t in sv.DATA:
        if i in ('J1', 'J2'):
            device(v, h(y), z, i, d_=(0, 12) if i == 'J2' else (12, 0))
    v.done()
    sh.head(833, 34, 'P-SIDE, FROM THE OFFICE', 'N at the left; at the niche: its back wall P-NIC', no='5')
    # P-WET from the master bath
    a, b = d.X_SIDE + d.H6, d.X_BW
    v = sh.view(40 - (a - 7) * 2.25 + 16, 712, 32, 0, 0)
    studs_elev(v, 'P-WET', lambda x: x, a, b, ceil)
    v.box(a, 29.4, b, 38.6, c=BROWN, w=.7, dash=FINE)
    v.line((142, -6), (142, 112), c=GREEN, w=3)
    v.text((142, 118), 'V1 2"', 8, GREEN, True)
    v.line((149, 19), (142, 17.8), c=GREEN, w=2.4)
    v.dot((149, 19), 3, GREEN, '#ffffff')
    for x, h_, c in ((145.5, 21, RED), (152.5, 21, BLUE)):
        v.line((x, h_), (x, 112), c=c, w=1.6)
        v.dot((x, h_), 2.4, c, c)
    for x in (sv._mb[0] - 6, sv._hb[0] + 6):
        v.line((x, 8), (x, 112), c=BLUE, w=1.6)
        v.dot((x, 8), 2.4, BLUE, BLUE)
    v.text((sv._mb[0] - 5.6, 60), 'MB toilet', 8, BLUE, ang=90, d=(-9, 0))
    v.text((sv._hb[0] + 7, 62), 'HB toilet (far side)', 8, BLUE, ang=90, d=(9, 0))
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if w.startswith('P-WET'):
            device(v, x, z, str(no), d_=(-10, 6) if no == 10 else (0, 12))
    h = sv.HEADS[0]
    v.line((b, sv.drain_z(h, 3)), (138, sv.drain_z(h, 4)), (138, 24), c=BLUE, w=1.6, dash=DASH)
    v.dot((138, 24), 2.4, BLUE, '#ffffff')
    v.text((138, 62), 'condensate HP-1', 8, BLUE, ang=90, d=(-6, 0))
    v.line((a, 112), (b, 112), c='#bbbbbb', w=.4, dash=FINE)
    grille(v, 'EG-2', lambda x: x)
    v.text((sv.PORT_E, sv.RA_Z + 7), 'EG-2', 8, TEAL)
    v.done()
    sh.head(30, 424, 'P-WET, FROM THE MASTER BATH', 'both toilets, the sink, vent V1', no='2')
    # P-LAU from the laundry (looking E: N at left)
    v = sh.view(400, 712, 32, -d.Y_MID, 0)
    h = lambda y: -y
    a, b = d.Y_OFF - d.H6, d.Y_MID - d.H6
    studs_elev(v, 'P-LAU', h, a, b, ceil)
    v.box(h(164), 43, h(154), 53, c=BLUE, w=1.2, fill='#dfe9f7')
    v.text((h(159), 57), 'washer box', 8, BLUE)
    v.line((h(157), 43), (h(157), -6), c=GREEN, w=3)
    v.line((h(157), 60), (h(157), 60.1), w=.1)
    v.line((h(153), 14), (h(153), 112), c=GREEN, w=2.4)
    v.line((h(157), 14), (h(153), 14), c=GREEN, w=2.4)
    v.line((h(162.5), 18.5), (h(153), 18), c=GREEN, w=2.0)
    v.text((h(153), 118), 'V3 2"', 8, GREEN, True)
    for y, c in ((sv.LAU_DROP[1] - .75, RED), (sv.LAU_DROP[1] + .75, BLUE)):
        v.line((h(y), 21), (h(y), 112), c=c, w=1.6)
        v.dot((h(y), 21), 2.4, c, c)
    for q, y in ((sv.HEADS[1], b), (sv.HEADS[2], a)):
        v.line((h(y), sv.drain_z(q, 2)), (h(sv.BOX_Y), sv.drain_z(q, 3)), c=BLUE, w=1.6, dash=DASH)
    v.line((h(sv.BOX_Y), 88), (h(sv.BOX_Y), 53), c=BLUE, w=1.6, dash=DASH)
    device(v, h(172), 48, '7', d_=(-12, 2))
    device(v, h(180), 44, '8', d_=(0, -13))
    v.done()
    sh.head(390, 424, 'P-LAU, FROM LAUNDRY', 'N at the left', no='3')
    # P-BED from the bedroom, looking W: S at left
    v = sh.view(640, 712, 32, 0, 0)
    studs_elev(v, 'P-BED', lambda y: y, d.Y0, d.Y_MID - d.H6, ceil)
    y = sv.SERVICE[1][1]
    v.line((y, -6), (y, 112), c=BLUE, w=2)
    v.line((y, 24), (d.Y0, 24), c=BLUE, w=1.6)
    v.box(y - 6, 16, y + 6, 32, c=BLUE, w=1, dash=DASH)
    v.text((31, 40), 'main shutoff,\ncloset side', 8, BLUE)
    v.text((y, 70), 'water service', 8, BLUE, ang=90, d=(-7, 0))
    v.box(88, 80, 126, 90, c=BROWN, w=.8, dash=DASH)
    v.text((107, 76), 'blocking for the track', 8, BROWN)
    h = sv.HEADS[0]
    v.line((d.Y_CLO, sv.drain_z(h, 2)), (d.Y_WET, sv.drain_z(h, 3)), c=BLUE, w=1.6, dash=DASH)
    v.text((66, 96), 'condensate HP-1', 8, BLUE)
    grille(v, 'SR-2', lambda y: y)
    v.text((sv.SR_Y['bedroom'] + 5, sv.PORT_Z), 'SR-2', 8, TEAL, align='left')
    device(v, 92, 48, '$gh', 'sw')
    device(v, 137, 18, '12')
    v.done()
    sh.head(630, 424, 'P-BED, FROM THE BEDROOM', 'S at the left', no='4')
    sh.table(30, 760, 'IN P-WET AND P-LAU, FROM THE FLOOR UP', ['WHAT', 'WALL', 'HEIGHT', 'SIZE', 'SHEET'], [
        ['Toilet stops, two', 'P-WET', '8" AFF', '3/8" PEX', 'P-101'], ['Sink drains', 'P-WET, P-LAU', '18" to 19" AFF', '1-1/2" arm into a 2" riser', 'P-102'], ['Sink stops, hot and cold', 'P-WET, P-LAU', '21" AFF', '3/8" PEX', 'P-101'],
        ['Washer box and standpipe', 'P-LAU', '43" to 53" AFF; trap 12"', '2"', 'P-101, P-102'], ['Vents V1, V3', 'P-WET, P-LAU', 'up into the attic', '2"', 'P-102'], ['Condensate, heat pumps', 'P-MID, P-OFF, P-LAU; P-BED, P-WET', '7\'-6" falling to 7\'-3"', '3/4"', 'M-102'], ['Outlets', 'both', 'A-401, A-402', '-', 'E-101']], widths=[160, 90, 130, 140, 80])
    sh.notes(660, 755, 470, 376, [
        ('P-MID', [f"The panel stands in the living room face, its middle {fi(P['x'])} E of the W face of wall W, 30\" wide and 36\" deep working space clear in front of it (NEC 110.26). The feeder comes up under it through the slab. Branch circuits leave it upward.",
                   'Over the header of D5 the line set of HP-2 runs E in this wall and out: 2-1/2" holes in the middle of the studs, steel plates on both faces. The same in P-OFF and P-SIDE for HP-3.']),
        ('WET WALLS', ['P-WET serves both baths back to back. Every fitting under the floor is within 4 ft of it. Water comes down from the attic into P-WET and P-LAU, inside the insulation line until it enters the wall (P-101).']),
        ('P-SIDE, P-NIC', [f'P-SIDE opens into the niche, {fin(d.X_NIC - d.X_SIDE, 4)} deep to the face of P-NIC. Shelves, by the owner: 3/4" plywood, 9" deep, on pins, 11" apart as drawn. Data enters under the lowest: the pull box PB. Cables leave P-NIC under its plate, through a bay of P-OFF, up.']),
        ('P-BED', ['The water service comes up at its S end, in the closet: the main shutoff and the stop of the hose bibb BIB-1 behind a screwed 12" x 16" panel, closet side. N of D6 only blocking: the barn door slides over it.'])])


# ================================================================ A-404
def strip(v, a, b, top):
    """The pine strip from a to b, and the wall over it in the ceiling's color; top: the ceiling's line from a to b."""
    z0, z1 = d.STRIP['z'], d.SPRING_WHITE
    v.poly([(a, z1), *top, (b, z1)], w=.6, fill='#ffffff')
    v.box(a, z0, b, z1, w=.8, fill=WOOD_F)


def cut_off(v, x, z1, q=None):
    """A break line at x, from the floor to z1, its zigzag at q: the wall runs on."""
    q = q or z1 / 2
    v.line((x, 0), (x, z1), c='#ffffff', w=3.2)
    v.line((x, -5), (x, q - 4), (x - 3, q - 1.5), (x + 3, q + 1.5), (x, q + 4), (x, z1 + 5), w=.6)


def wall_e(v, screen=False):
    """The kitchen's and living room's wall E, seen square on: N at the left; screen: with the projection screen of X-7."""
    a, b = d.Y_MID + d.H6, d.Y1
    f = lambda y: -y
    v.box(f(b), 0, f(a), C, w=1.2, fill='#fbf3f0')
    strip(v, f(b), f(a), [(f(b), C), (f(a), C)])
    o = m.OPEN['WV']
    w0, w1 = o['mid'][1] - o['w'] / 2, o['mid'][1] + o['w'] / 2
    v.box(f(w1), o['sill'], f(w0), o['head'], w=1.2, fill='#e3eef6')
    v.text((-276, 54), 'WV', 9, BLUE, True)
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if w == 'E' and a < y < b:
            device(v, f(y), z, str(no), d_=(0, -11) if no == 36 else None)
    v.dim((f(a) - 8, 0), (f(a) - 8, 84), 0, "7'-0\"", at=.6)
    if screen:
        (_, s0, _, s1), (zl, zc, zt) = m.SCREEN_BOX, m.SCREEN_Z
        v.box(f(s1), zl, f(s0), zc, c=ORANGE, w=1.1, dash=DASH)
        v.box(f(s1), zc, f(s0), zt, c=ORANGE, w=1.1, fill='#f7e3d0')
        v.link(f(s1), zc, f(s0), zt, links.URL['SCREEN'])
        v.text((-276, 20.5), 'the screen, lowered', 8, ORANGE)
        v.dim((f(s1), -5), (f(s0), -5), 0, fin(d.SCREEN['w'], 8), above=False)
        v.dim((f(a) - 18, 0), (f(a) - 18, zl), 0, fin(zl, 4), at=.5)
    else:
        v.dim((f(w1), -5), (f(w0), -5), 0, fin(o['w']), above=False)
        v.dim((f(a) - 18, 0), (f(a) - 18, o['sill']), 0, fin(o['sill']), at=.5)


@sheet('A-404', 'KITCHEN, LIVING ROOM', 'Four walls, heights, the pine strip', '3/8" = 1\'-0"', index='Kitchen and living room elevations: fixtures, outlets, pine strip, heights', notes=[
    ('HOW TO READ IT', ['Numbers in circles: the fixtures of A-101 and A-603. Violet: outlets, their number and height (E-101). Yellow: lights, switches (E-102).', 'Green: heights above the finished floor.']),
    ('WALLS BEHIND', ['W, N, E: limewash on bare block; over the pine strip in the color of the ceiling (A-602). The sink and the tables bring their own steel backsplash; seal the sink\'s to the block. S: the owner\'s plywood.']),
    ('WORK SPACE', [f'24" of steel table on the N side of the range, 45" of sink and 30" of counter on its S side; all of it reached from one aisle: {fi(m.aisle("CTR", "SHELVES"), 1)} wide in front of the counter, {fi(m.aisle("REF", "SHELVES"), 1)} at the refrigerator, {fi(m.aisle("TBL", "TABLE"), 8)} at its N end, between the tables (7) and (8).'])])
def a404(sh):
    wire = lambda k: [6 + (d.SHELVING['h'][k] - 8) * i / 4 for i in range(5)]
    h = lambda y: y
    y0, y1 = d.Y_MID + d.H6, d.Y_WH - 2.25
    v = sh.view(40 - y0 * 2.25 + 20, 350, 32, 0, 0)
    v.box(y0, 0, y1, C, w=1.2, fill='#fbf3f0')
    for z in range(8, 88, 8):
        v.line((y0, z), (y1, z), c='#e3cfc8', w=.3)
    strip(v, y0, y1, [(y0, C), (y1, C)])
    o = m.OPEN['WK']
    v.box(264, 48, 304, 80, w=1.2, fill='#e3eef6')
    v.text((284, 64), 'WK', 9, BLUE, True)
    F = lambda k: (d.FIX[k]['box'][1], d.FIX[k]['box'][3])
    a, b = F('REF')
    v.link(a, 0, b, d.REF['h'], links.URL['REF'])
    v.box(a, 0, b, d.REF['h'], w=1, fill='#ffffff')
    v.line((a, 25), (b, 25), w=.5)
    v.tag(((a + b) / 2, 54), 1, c=BROWN)
    a, b = F('CTR')
    v.box(a, 34.5, b, 36, w=1, fill='#cfcfcf')
    v.box(a, 0, a + 1, 34.5, w=.8, fill=WOOD_F)
    v.box(b - 1, 0, b, 34.5, w=.8, fill=WOOD_F)
    v.text((a + 11.5, 8), 'open bay', 8, '#555555')
    v.tag((a + 7, 41), 5, c=BROWN)
    a, b = F('SINK')
    v.link(a, 0, b, 43, links.URL['KSINK'])
    v.link(a + 7, 43, a + 14, 51, links.URL['KFAUCET'])
    v.box(a, 36, b, 37, w=.9, fill='#ffffff')
    v.box(a, 37, b, 43, w=.7, fill='#ffffff')
    v.box(a + 1.5, 23, a + 19.5, 36, w=.8, fill='#ffffff')
    for x in (a + 2, b - 2):
        v.line((x, 0), (x, 23 if x < a + 5 else 36), w=1.6)
    v.line((a + 10.5, 43), (a + 10.5, 50), (a + 10.5, 46), w=1.6)
    v.tag((a + 32, 30), 6, c=BROWN)
    a, b = F('RANGE')
    v.link(a, 0, b, d.RANGE['h'], links.URL['RANGE'])
    v.box(a, 0, b, d.RANGE['h'], w=1, fill='#ffffff')
    v.box(a + 3, 9, b - 3, 24, w=.6)
    v.tag(((a + b) / 2, 30), 2, c=BROWN)
    v.box(a, 65, b, 71, w=1, fill='#dddddd')
    v.poly([(a, 71), (b, 71), (b - 7, 75), (a + 7, 75)], w=.8, fill='#eeeeee')
    hv = next(q['at'] for q in sv.HOLES if q['id'] == 'HV')
    (z2, z3), (_, t) = d.HOOD_BOX['z'], d.HOOD_BOX['shelf']
    v.box(m.HOOD_Y[0], z2, m.HOOD_Y[1], z3, w=.9, fill='#eeeeee')
    v.box(m.HOOD_Y[0], z3 + t, m.HOOD_Y[1], d.STRIP['z'], w=.7, fill=WOOD_F)
    v.box(m.HOOD_Y[0], z3, m.HOOD_Y[1], z3 + t, w=.9, fill=BROWN)
    v.circle((hv, 76), 3.2, c=ORANGE, w=1)
    v.tag(((a + b) / 2 - 6, 60), 3, c=BROWN)
    v.lead((326, 81.5), (262, 117), 'duct cover to HV, 12" pine shelf on it, pine up to the strip', align='left')
    v.tag((250, 117), 4, c=BROWN)
    v.text((222, 89.6), '1x12 pine strip', 8, halo=False)
    a, b = F('TBL')
    v.link(a, 0, b, 34, links.URL['TBL24'])
    v.box(a, 32.5, b, 34, w=1, fill='#ffffff')
    for x in (a + 1.5, b - 1.5):
        v.line((x, 0), (x, 32.5), w=1.6)
    v.tag((a + 12, 24), 7, c=BROWN)
    a, b = F('PANTRY')
    v.link(a, 0, b, d.SHELVING['h']['PANTRY'], links.URL['SHELVES'])
    for z in wire('PANTRY'):
        v.box(a, z - 1, b, z, w=.7, fill='#dddddd')
    v.tag((a + 9, 52), 9, c=BROWN)
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if w == 'W' and y0 < y < y1:
            device(v, y, z, str(no))
    v.dim((y0 + 2, 0), (y0 + 2, C), 0, at=.9)
    v.dim((262, 0), (262, 36), 0, "3'-0\"", d=(-1, 0), at=.35)
    v.dim((300, 0), (300, 48), 0, "4'-0\"", at=.2)
    v.dim((322, 35.9), (322, 65), 0, '29"', at=.4)
    x = y0
    for k in ('REF', 'CTR', 'SINK', 'RANGE', 'TBL', 'PANTRY'):
        a, b = F(k)
        v.dim((a, -5), (b, -5), 0, fin(b - a), above=False)
    v.done()
    sh.head(30, 28, 'W WALL', 'S at the left; at the N end the loose shelves, from their side')
    # N wall
    v = sh.view(560 - 56 * 2.25, 350, 32, 0, 0)
    x0, x1 = d.XN, 300
    v.poly([(x0, 0), (x1, 0), (x1, d.vault(x1)), (d.RIDGE_X, d.vault(d.RIDGE_X)), (x0, d.vault(x0))], w=1.2, fill='#fbf3f0')
    strip(v, x0, x1, [(x0, d.vault(x0)), (d.RIDGE_X, d.vault(d.RIDGE_X)), (x1, d.vault(x1))])
    v.text((96, 104), 'over the strip: the ceiling\'s color', 8, '#7a5a50')
    v.text((116, 89.6), '1x12 pine strip', 8, halo=False)
    for k in ('W1', 'W2'):
        o = m.OPEN[k]
        a, b = o['a'][0], o['b'][0]
        v.box(a, 40, b, 80, w=1.2, fill='#e3eef6')
        v.line(((a + b) / 2, 40), ((a + b) / 2, 80), w=1)
        v.text((a + 18, 60), k, 9, BLUE, True)
        if k in d.BRACKETS:
            v.box(a - 1, 38.8, b + 1, 40, w=.8, fill='#9aa0a6')
    o = m.OPEN['D1']
    v.box(o['a'][0], 0, o['b'][0], 82.5, w=1.2, fill='#ccd6e4')
    v.text((o['mid'][0], 50), 'D1', 9, BLUE, True)
    o = m.OPEN['RW1']
    v.circle((d.RIDGE_X, (o['sill'] + o['head']) / 2), 12, w=1.2, fill='#e3eef6')
    v.text((d.RIDGE_X, (o['sill'] + o['head']) / 2), 'RW1', 8, BLUE, True)
    v.dim((201, 0), (201, o['sill']), 0, at=.88)
    a, _, b, _ = d.FIX['TABLE']['box']
    v.link(a, 0, b, 34, links.URL['TBL60'])
    v.box(a, 32.5, b, 34, w=1, fill='#ffffff')
    for x in (a + 1.5, b - 1.5):
        v.line((x, 0), (x, 32.5), w=1.6)
    v.tag((116, 24), 8, c=BROWN)
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if w == 'N' and x < x1:
            device(v, x, z, str(no), d_=(0, -11) if no == 22 else None)
    for x, y, w, s in sv.SWITCHES:
        if w == 'N':
            device(v, x, 48, '$' + s, 'sw', (0, 12))
    v.dim((94, 0), (94, 34), 0, "2'-10\"", at=.45)
    v.dim((132, 0), (132, 40), 0, "3'-4\"", at=.25)
    v.dim((68, 0), (68, 80), 0, "6'-8\"", at=.5)
    v.dim((284, 0), (284, 84), 0, "7'-0\"", at=.5)
    v.dim((296, 0), (296, d.vault(296)), 0, at=.3)
    cut_off(v, x1, d.vault(x1))
    v.done()
    sh.head(548, 28, 'N WALL', 'W at the left; E end cut off')
    # S wall
    v = sh.view(40 + 256 * 2.25 + 10, 758, 32, 0, 0)
    f = lambda x: -x
    v.poly([(f(d.X0), 0), (f(256), 0), (f(256), d.vault(256)), (f(d.RIDGE_X), d.vault(d.RIDGE_X)), (f(d.X0), C)], w=1.2, fill='#fbf5e8')
    h = sv.HEADS[1]
    a, _, b, _ = sv.head_box(h)
    v.box(f(b), h['z'] - 6, f(a), h['z'] + 6, c=TEAL, w=1.1, fill='#d9eef2')
    v.link(f(b), h['z'] - 6, f(a), h['z'] + 6, links.BY_NO[21])
    v.tag((f(h['at']), h['z']), 21, c=BROWN)
    for mk in ('D3', 'D4', 'D5'):
        o = m.DOOR[mk]
        v.box(f(o['at']), 0, f(o['at'] + o['ro']), 82.5, w=1.1, fill='#ccd6e4')
        v.text((f(o['mid']), 50), mk, 9, RED, True)
    a, _, b, _ = d.FIX['SHELVES']['box']
    v.link(f(a), 0, f(b), d.SHELVING['h']['SHELVES'], links.URL['SHELVES'])
    for z in wire('SHELVES'):
        v.box(f(a), z - 1, f(b), z, w=.7, fill='#dddddd')
    v.tag((f((a + b) / 2), 56), 9, c=BROWN)
    v.dim((f(a), 2), (f(b), 2), 0, '4\'-0"')
    v.box(f(P0 := sv.PANEL['x'] - sv.PANEL['w'] / 2), sv.PANEL['z'][0], f(P0 + sv.PANEL['w']), sv.PANEL['z'][1], c=VIOLET, w=1.1, fill='#f3e9fb')
    v.text((f(sv.PANEL['x']), 50), 'PANEL', 8, VIOLET, True, ang=90)
    a, b = d.FIX['REF']['box'][0], d.FIX['REF']['box'][2]
    v.box(f(a), 0, f(b), d.REF['h'], w=.8, dash=DASH)
    v.link(f(a), 0, f(b), d.REF['h'], links.URL['REF'])
    v.tag((f((a + b) / 2), 40), 1, c=BROWN)
    grille_t3(v, f)
    grille(v, 'SR-3', f)
    v.text((f(sv.SR_X - 5), sv.PORT_Z), 'SR-3', 8, TEAL, align='left')
    for no, x, y, w, z, c, k in sv.OUTLETS:
        if w == 'P-MID N' and x < 256:
            device(v, f(x), z, str(no))
    for x, y, w, s in sv.SWITCHES:
        if w == 'P-MID N':
            device(v, f(x), 48, '$' + s, 'sw', (0, 12))
    cut_off(v, f(256), d.vault(256), 80)
    v.done()
    sh.head(30, 412, 'S WALL (P-MID)', 'E at the left, where the wall runs on; the refrigerator in front, dashed')
    # E wall
    v = sh.view(60 + d.Y1 * 2.25, 1085, 32, 0, 0)
    wall_e(v)
    v.done()
    sh.head(30, 800, 'E WALL', 'N at the left; the view window')
    sh.notes(478, 800, 205, 325, [
        ('PINE STRIP', [f'1x12 (3/4" x 11-1/4"), its lower edge 7\'-0" up, 4" over the window heads, level all round on walls W, N and E and in the nook: {m.STRIP_FT:.0f} ft. By the owner (G-004), finished on all faces before it goes up.',
                         'On felt or foam tape, so that the block behind can dry; two rows of 3/16" concrete screws 24" apart, 1" into the block: the upper one into the beam. Joints on a slant. Paint first, then the strip: it covers the line between the two colors.'])])
    ys = [('Refrigerator', 'REF', 1), ('Counter, 30"', 'CTR', 5), ('Kitchen sink', 'SINK', 6), ('Range', 'RANGE', 2), ('Work table, 24"', 'TBL', 7), ('Loose shelves', 'PANTRY', 9)]
    sh.table(700, 440, "ALONG THE W WALL, FROM THE S WALL'S PLYWOOD", ['NO.', 'ITEM', 'FROM', 'TO'], [[n, t, fi(F(k)[0] - y0), fi(F(k)[1] - y0)] for t, k, n in ys], width=400,
             pages={(i, 1): links.BY_NO.get(q[2]) for i, q in enumerate(ys)})
    sh.notes(700, 610, 430, 520, [
        ('RANGE HOOD (3)', [f'Open: 6" duct, 400 cfm at most, 24" wide at most. Bottom 5\'-5", 29" over the cooktop: pick one whose maker allows that. The contractor runs its duct N to the sleeve HV in the block (M-101).',
                             f'BY THE OWNER (4; G-004): a cover over the duct, painted as the wall, {fin(m.HOOD_Y[1] - m.HOOD_Y[0])} long from the hood\'s left side, 7" high, 8" deep, a panel under it that opens; on it a pine shelf 12" deep and 3/4" thick, top 6\'-8 3/4", 44" over the cooktop, on a cleat on the wall and the cover\'s frame; over that a pine board on the wall, up to the strip.']),
        ('COUNTER (5)', [f'Top 3\'-0", material open, on two end panels screwed to the block; between them an OPEN BAY, {fin(d.CTR["w"] - 2)} wide and {fin(d.CTR["z"][0])} high, a provision (G-003). No door, no shelf. Its outlet (19), the capped stop and the capped drain connection (P-101) stay in reach from the front.']),
        ('TABLE UNDER W1 (8)', ['24" deep and 34" high, 6" under the window\'s sill: food passes over it to the counter outside.']),
        ('STORAGE', ['Shelves (9), two loose units of chrome wire, each 48" wide and 18" deep, five shelves: one 6\'-2" high across the nook, 2" N of the work table (7), 1" in front of the heater panel, its open side to the S; one 7\'-2" high on wall P-MID, between the switches beside D3 and the door D4. Table and shelves roll or lift aside: the way to the shelves\' W end and to the heater. Everything on them stands in the first 18".'])])
    sh.bar(100, 1130, 32, 10)


# ================================================================ A-501
@sheet('A-501', 'CURBLESS SHOWER', 'Polished concrete floor, liner, trench drain', 'AS NOTED', index='Curbless shower: polished concrete floor, liner, trench drain', notes=[
    ('SHOWER FLOOR', ['Polished, sealed concrete (no tile): a topping of 2" at least over a PVC liner in the recess of the slab. It falls 5/16" per ft from the edge line to the trench (FBC-P 421: 1/4" to 1/2"). The strip S of the trench falls back N to the grate.',
                      'The bath floor outside the edge falls 1/8" per ft toward it, one pour with the house slab: no step anywhere from the bedroom to the shower.']),
    ('LINER (FBC-P 421)', ['40 mil PVC on the pre-slope to the weep holes; up the walls 3", up the edge step to 1/4" under the floor. 24 h flood test before the topping.', 'Curbless: no threshold to rise 2" above; the bath floor sloping to the shower stands in for it (AHJ to accept).']),
    ('OPEN SHOWER', ['No glass panel, no screen, no curb. The rain head sprays straight down in the middle of the W part. The barn door opening lies outside the edge line.']),
    ('VALVE', ['Pressure balance or thermostatic (FBC-P 412). Pipes: P-103.'])])
def a501(sh):
    s, S = d.FIX['SHOWER']['box'], d.SHOWER
    v = sh.view(110, 508, 16, d.X_SIDE - 6, 0)
    for b in ((d.X_SIDE - 3.25, d.Y0, d.X_SIDE + 3.25, d.Y_WET - 3.25), (d.X_SIDE - 3.25, d.Y_WET - 3.25, d.X_BE, d.Y_WET + 3.25), (d.X_BW, d.Y0, d.X_BE, 49), (d.X_BW, 86, d.X_BE, d.Y_WET - 3.25)):
        v.box(*b, w=.7, fill=WOOD_F)
    v.box(d.X_SIDE - 3.25, 0, d.X_BE, T, w=.7, fill=BLOCK_F)
    v.box(m.OPEN['WM']['b'][0], 0, m.OPEN['WM']['a'][0], T, w=.7, fill='#e3eef6')
    v.box(s[0], s[1], s[2], S['edge'], w=.4, fill='#f3f8fa')
    v.line((s[0], S['edge']), (s[2], S['edge']), w=1.2, dash=DASH)
    for q in ((s[0], s[1], s[0] + .5, S['tile_w']), (s[0], s[1], s[2], s[1] + .5), (s[2] - .5, s[1], s[2], S['tile_e'])):
        v.box(*q, c=TEAL, w=.9, fill='#eef4f7')
    v.lead((s[0] + .4, 52), (84, 66), 'two tiles,\n4\'-0"', c=TEAL, align='right')
    v.lead((s[2] - .3, 48.8), (200, 58), 'wall tile to the\ndoor opening', c=TEAL)
    v.box(s[0], S['trench'][0], s[2], S['trench'][1], w=.9, fill='#c9ced2')
    v.circle((S['outlet_x'], 23.5), 1.6, c=GREEN, w=1.6)
    for y, t in ((36, '5/16" per ft'), (15, None)):
        v.arrow((112, 45) if y == 36 else (112, 9.5), (112, 27) if y == 36 else (112, 20.5), c=BLUE)
    v.text((114, 41), '5/16" per ft', 8, BLUE, align='left')
    v.arrow((172, 86), (172, 52), c=BLUE)
    v.text((168, 70), '1/8"\nper ft', 8, BLUE)
    v.circle(S['circle'], 30, c=PURPLE, w=.8, dash=DOT)
    v.text((S['circle'][0], 66), "5'-0\" circle", 8, PURPLE)
    hx, hy, _ = S['head']
    v.box(hx - 8, hy - 8, hx + 8, hy + 8, w=.9, dash=DASH)
    v.dot((s[0], S['valve'][0]), 3, '#000000', '#ffffff')
    v.dot((s[0], S['hand'][0]), 3, '#000000', '#ffffff')
    for k in ('MB WC', 'MB SINK'):
        plan.fixture(v, d.FIX[k], c='#888888')
    v.dim((s[0], -2), (s[2], -2), -6, above=False)
    v.dim((d.X_SIDE - 5, s[1]), (d.X_SIDE - 5, S['edge']), 5, "3'-4\"")
    v.dim((d.X_SIDE - 5, S['edge']), (d.X_SIDE - 5, d.Y_WET - 3.25), 5)
    v.dim((s[0], 33), (S['outlet_x'], 33), 0, at=.72)
    v.dim((s[0], 84), (sv._mb[0], 84), 0, '1\'-6"')
    v.lead((d.X_BED, 67), (200, 70), 'D6: opening\noutside the edge')
    v.lead((S['outlet_x'], 23.5), (200, 32), 'trench 3", outlet 2",\ngrate wall to wall')
    v.lead((180, S['edge']), (200, 48), 'edge line: sawcut,\nsealant')
    v.lead((148, 4), (200, 8), 'window WM over it')
    v.lead((hx + 5, hy + 6), (200, 20), 'rain head, 16" x 16"')
    v.done()
    sh.head(30, 34, 'MASTER BATH: SHOWER PLAN', '3/4" = 1\'-0"', no='1')
    # 2 section, looking E... cut N-S through the outlet, 1-1/2"
    z = lambda y: (-(S['edge'] - y) * 5 / 16 / 12 if y >= 25 else -(S['edge'] - 25) * 5 / 16 / 12 + max(0, 22 - y) / 12 * 5 / 16)
    v = sh.view(60, 830, 8, 0, 0)
    g = z(25)
    v.poly([(0, -22), (T + 8.4, -22), (T + 8.4, -9.6), (27.4, -9.6), (30, -7.1), (S['edge'] + 4, -6.3), (S['edge'] + 6.3, -4), (66, -4), (66, 0), (S['edge'], 0), (S['edge'], -2.3), (25.4, -3.1), (25.4, -5.6), (21.6, -5.6), (21.6, -3.1), (T, -2.8), (T, 0), (0, 0)], w=.9, fill=CONC_F)
    v.box(0, 0, T, 14, w=.8, fill=BLOCK_F)
    v.poly([(T + .5, z(8)), (21.9, z(22)), (21.9, -3.0), (T + .5, -2.7)], w=.7, fill='#e8ddc4')
    v.poly([(25.1, z(25)), (S['edge'] - .1, 0), (S['edge'] - .1, -2.2), (25.1, -3.0)], w=.7, fill='#e8ddc4')
    v.poly([(22, z(22)), (25, z(25)), (25, -5), (22, -5)], w=1, fill='#ffffff')
    v.box(22.2, g - .35, 24.8, g, w=.8, fill='#8d9aa5')
    v.box(22.5, -13, 24.5, -5, w=1.0, fill='#ffffff')
    v.arc((26.2, -13), 2.7, 180, 360, w=5.5, c=GREEN)
    v.line((28.9, -13), (28.9, -10.3), (66, -11.05), w=5.5, c=GREEN)
    v.line((T + .35, 3), (T + .35, -2.75), (21.8, -3.1), c=WET, w=2)
    v.line((25.2, -3.1), (S['edge'] - .05, -2.3), (S['edge'] - .05, -.25), c=WET, w=2)
    v.box(T, z(8), T + .45, 14, w=.6, fill='#eef4f7')
    v.line((S['edge'], 0), (S['edge'], -.9), c=SEAL, w=2)
    v.dim((25, 5), (S['edge'], 5), 0, '22-5/8", falls 5/16" per ft')
    v.dim((T, 5), (22, 5), 0, '14-3/8"')
    v.text((57, 1.6), 'bath floor', 8)
    v.text((4, 9), 'WALL S', 8, ang=90)
    L = v.lead
    L((36, -1.5), (70, 9), 'polished topping, 2" at least')
    L((40, -2.6), (70, 5), 'PVC liner on the pre-sloped recess', c=WET)
    L((S['edge'], -.5), (70, 1), 'edge line: flush, sawcut and sealant', c=SEAL)
    L((60, -3), (70, -3), '4" slab, 4" thick round the recess too')
    v.dim((38, -2.65), (38, -6.8), 0, '4"', d=(9, 0))
    v.dim((57, 0), (57, -4), 0, '4"', d=(9, 0))
    L((60, -10.9), (70, -9.5), '2" trap arm, 1/4" per ft, to the main (P-102)', c=GREEN)
    L((26.2, -15.7), (40, -16), '2" P-trap; keeps its water by a barrier-type trap seal (ASSE 1072)', c=GREEN)
    L((23.5, g - .2), (34, -20), 'trench 3", clamping flange, weeps; grate ' + fin(-g, 16) + ' under the edge line')
    L((10, -14), (28, -24), 'thickened edge: the trench stands 6" clear of it')
    v.done()
    sh.head(30, 596, 'SECTION N-S THROUGH THE OUTLET, LOOKING W', '1-1/2" = 1\'-0"', no='2')
    sh.table(745, 40, 'LEVELS, FROM THE EDGE LINE', ['AT', 'FALL'], [['Barn door D6, N jamb', '+' + fin((86 - S['edge']) / 96, 16)], ['Edge line', '0'], ['Grate, whole length', '-' + fin(-g, 16)], ['Wall S', '-' + fin(-z(T), 16)], ['Slab recess at the edge line', '-' + fin(S['recess'][0])], ['Slab recess at the trench', '-' + fin(S['recess'][1])]], width=385)
    sh.notes(745, 215, 385, 400, [
        ('DRAIN', ['Stainless trench, tile-in or slot grate, wall to wall, set level; 2" outlet 41" from the W wall, 6" clear of the thickened edge (S-501). The trap is under the slab: box out 12" x 14", closed after the test and new termite treatment.',
                   'Seldom used, a trap dries out: the barrier-type trap seal under the grate holds the air back. It needs no water line.']),
        ('WALLS', ['Backer board, membrane, tile: A-401. The membrane laps 2" over the liner.']),
        ('TOPPING', ['3/8" stone mix, fiber, integral color to match the stained slab (A-602), screeded from the trench\'s edge to the edge line, troweled hard like the slab. Its face is polished with the house floor, no sand showing; penetrating sealer. Slip test wet: DCOF 0.42 or more.'])])
    sh.notes(60, 1050, 1060, 70, [('ORDER OF WORK', ['1. Trap, arm, pressure test. 2. Slab with the recess. 3. Trench body, pre-slope, liner, flood test. 4. Membrane on the walls. 5. Topping. 6. Tile. 7. Edge sawcut and sealant after the last polish.'])])


# ================================================================ A-601
def unit(o):
    w, h = o['w'], o['h']
    if o['mark'] == 'D1':
        return '44" x 82-1/2"', '43-1/2" x 82"'
    if o['kind'] == 'round':
        return '24" dia.', '23-1/2" dia.'
    if o['mark'] in ('W1', 'W2'):
        return '72-3/8" x 40"', '71-7/8" x 39-1/2"'
    dw = .375
    return f'{fin(w + dw)} x {fin(h)}', f'{fin(w + dw - .5)} x {fin(h - .5)}'


@sheet('A-601', 'WINDOW + DOOR SCHEDULE', 'Impact-rated units', 'AS NOTED', index='Window and door schedule', notes=[
    ('PRODUCT BASIS', [f'{", ".join(d.FIBERGLASS)}: {d.WINDOW_BASIS}.', f'THE SLIDERS W1, W2: {d.SLIDER_BASIS}. RW1: {d.RW1_BASIS}.', 'Or equal. At most U-0.65, average SHGC 0.25 (G-002).',
                       'Each with a current Florida Product Approval for its size, design pressure and DIRECT-TO-MASONRY installation: see them BEFORE ORDERING, above all for the post between the two casements of WB.',
                       'Entry door: fiberglass, prehung, impact rated, opens out.']),
    ('DESIGN PRESSURE (DP)', ['The EOR fills in the DP column (ASCE 7-22, components and cladding); not by an mph label.']),
    ('INSTALLATION', ['Unit = opening - 1/2" each way (1/4" shim and sealant). Measure the openings before ordering.', f'Flangeless (block-frame) units, {fin(d.FRAME_AT[0])} in from the outside face of the block: nearer, their screws are too close to its edge (A-303). W1 too, on its granite (A-302). Anchors through the frame into grouted cells or poured piers, by the approval\'s schedule.',
                      f'Flashing, sill pan, seals, water test: A-303. The EIFS forms a {fin(d.SKIN + d.FRAME_AT[0])} reveal. No anchor passes through the foam. No wood bucks.'])])
def a601(sh):
    rows = []
    typ = {'WO': 'Casement', 'WK': 'Awning', 'W1': 'Double slider, pass-through', 'W2': 'Double slider', 'D1': '42" slab, opens OUT', 'RW1': 'Fixed, round', 'WV': 'Fixed, one lite', 'WB': 'Twin casement, ESCAPE', 'WM': 'Casement, obscure'}
    lin = {'W1': 'Poured lintel', 'W2': 'Poured lintel', 'D1': 'Poured lintel', 'RW1': 'Poured panel'}
    for o in d.OPENINGS:
        op, un = unit(o)
        rows.append([o['mark'], f"{o['room']}, wall {o['wall']}", typ[o['mark']], op, un, f"{fin(o['sill'])} / {fin(o['head'])}", lin.get(o['mark'], 'Beam of block'), 'EOR'])
    sh.table(24, 24, 'WINDOWS AND OUTSIDE DOOR', ['MARK', 'LOCATION', 'TYPE', 'OPENING W x H', 'UNIT', 'SILL / HEAD', 'OVER IT', 'DP'], rows, widths=[54, 236, 196, 150, 160, 120, 124, 60])
    v = sh.view(40, 505, 48, 0, 0)
    x = 0
    for o in d.OPENINGS:
        w, z0, z1 = o['w'], o['sill'], o['head']
        if o['kind'] == 'round':
            v.circle((x + 12, (z0 + z1) / 2), 12, w=1.1, fill='#e3eef6')
            v.text((x + 12, (z0 + z1) / 2), 'F', 9)
            v.dim((x + 32, 0), (x + 32, z0), 0)
        else:
            v.box(x, z0, x + w, z1, w=1.1, fill='#ffffff')
            if o['kind'] == 'door':
                v.box(x + 1, .5, x + w - 1, 80.5, w=.8, fill='#ccd6e4')
                for z in (8, 30, 54):
                    v.box(x + 9, z, x + w - 9, z + 18, w=.4)
            else:
                n = 2 if o['kind'] in ('slider', 'twin casement') else 1
                for j in range(n):
                    p, q = x + w * j / n, x + w * (j + 1) / n
                    v.box(p + 1.6, z0 + 1.6, q - 1.6, z1 - 1.6, w=.6, fill='#e3eef6')
                    c = ((p + q) / 2, (z0 + z1) / 2)
                    if 'casement' in o['kind']:
                        a, b = (q - 1.6, p + 1.6) if j == 0 else (p + 1.6, q - 1.6)
                        v.line((a, z1 - 1.6), (b, c[1]), (a, z0 + 1.6), w=.4, dash=FINE)
                    elif o['kind'] == 'awning':
                        v.line((p + 1.6, z0 + 1.6), (c[0], z1 - 1.6), (q - 1.6, z0 + 1.6), w=.4, dash=FINE)
                    elif o['kind'] == 'slider':
                        k = 6 if j == 0 else -6
                        v.arrow((c[0] - k, c[1]), (c[0] + k, c[1]), w=.7, head=5)
                    else:
                        v.text(c, 'F', 9)
        v.dim((x, -4), (x + w, -4), 0, fin(w), above=False)
        v.text((x + w / 2, -22), o['mark'], 9, BLUE, True)
        x += w + 23
    v.line((-10, 0), (x - 9, 0), w=1.2)
    v.text((x + 4, 0), 'FF', 8)
    v.text((x + 4, 80), "6'-8\"", 8, GREEN)
    v.line((-10, 80), (x - 9, 80), c=GREEN, w=.4, dash=FINE)
    v.done()
    sh.head(24, 268, 'UNITS, SEEN FROM OUTSIDE', '1/4" = 1\'-0"; openings in the block; dashed lines meet at the hinge side; F: fixed')
    sh.notes(24, 585, 1100, 540, [
        ('REMARKS', [f"{o['mark']}: {o['note']}." for o in d.OPENINGS if o['mark'] != 'D1']),
        ('SAFETY GLASS', ['W1, W2: a sash within 24" of the door D1 (R308.4.2). WM: in the shower wall (R308.4.5). WV and WB: sill 24" AFF, over 18", but the impact glass is laminated safety glass anyway.']),
        ('ENTRY DOOR D1', [f"Basis: {d.DOOR_BASIS}, no glass, or equal. Opens OUT onto the porch, hinges at the E jamb (toward W2), lever and deadbolt at the W. Order the OUTSWING unit: an approval and its pressures for the inswing one do not count. This approval is for strength only, by the 2023 code: ask for its renewal and a water rating. LW (limited water) is not enough: the porch roof reaches out less than it is high (R609.3). Frame at most 43-1/2\" wide, shims at most 1/4\", screwed straight into the poured jambs, its outside edge even with the block. Lock and deadbolt from the approval's list only. Hinges stainless, with pins that do not come out. A stop holds the leaf at 90 degrees, clear of the porch post. Outswing threshold, 1/2\" at most over the floor. Paint: A-602."]),
        ('SIZES', ['OPENING: between blocks, 3/8" more than the 8" module; W1, D1, W2: between block or pour as formed. All windows but RW1 have their heads at 6\'-8". In walls W, E and S the beam of block is one course deeper over each window, 24" in all (S-302): it is the lintel. RW1: a 24" circle, sill 9\'-6", head 11\'-6", over the entry, its middle under the ridge, 12" W of the middle of D1.',
                   'All frames white, from three makers: lay their color samples side by side before ordering.']),
        ('APPROVALS SEEN', ['Fiberglass, straight into masonry, for wind zone 3, up to 50 psf: FL48480, casement, to 35-1/2" x 73-1/2" (WO, WM, each half of WB); FL48481, awning, to 59-1/2" x 35-1/2" (WK); FL48472, fixed, to 120" x 60" (WV). FL42309, the post between the halves of WB, was written for the 2020 code: ask for its renewal. Sliders: FL16092.7, vinyl, to 74" x 63" (W1, W2); no fiberglass slider with a Florida approval for impact was found, one that has it is welcome.']),
        ('ESCAPE (R310)', ['The bedroom has the window WB: sill 24" (44" at most), 5.7 SF clear at least, 20" wide and 24" high at least. The office is not a bedroom and needs none; its casement WO opens wide enough all the same.']),
        ('INSECT SCREENS', ['In the contract. WO, WK, WB, WM: inside, in the frame. W2, a slider: outside, in its frame\'s own track; ask the maker before ordering. W1, the pass-through: none.']),
        ('INSIDE SILLS', [f"Honed marble, {fin(d.SILLS['t'])} thick, cut from stock pieces {fin(d.SILLS['stock'][0])} x {fin(d.SILLS['stock'][1])}: on {', '.join(d.SILLS['at'])}, {fin(m.sill_size('WO')[1], 8)} deep, 1\" past the block, the cut edge at the window, the front edge eased; on WM one piece that slopes 1/4\" to the shower. Sealed; no acid cleaner on it, ever. W1 has none: its granite runs through (A-302). How they are set: A-303, detail 1. No window has wood or gypsum round it: sides and head get a thin smooth mortar coat and limewash, WM tile."])], cols=2)


# ================================================================ A-602
@sheet('A-602', 'FINISH SCHEDULE', 'Room by room; paints; the polished floor', 'AS NOTED', index='Finish schedule: rooms, paints, floor joints and polish', notes=[
    ('ELSEWHERE', ['Shower tile: A-401. Shower floor: A-501. EIFS: A-301. Roof metal, soffits: A-103. Inside plywood, pine strip, hood cover, shelves, and the clear finish on all wood but the doors: by the owner, G-004.', 'Order of work: paint, then plywood, then the pine strip (A-404), doors, trim, sinks, toilets and covers.']),
    ('BASEBOARD', ['NONE, in any room.']),
    ('CEILING: GYPSUM, LEVEL 4', ['Every ceiling, flat or vaulted (GA-214). No texture. SIDE LIGHT CHECK in the vault: hold a bright work light beside P-MID at the height of its foot, mark every ridge and screw that shows, fill, sand, look again; only then the primer and the paint.']),
    ('PAINT SAMPLES', ['Owner\'s OK on each. Colors on a few loose blocks before the walls go up; coats and brushwork 3 x 4 ft high in the nook behind the water heater.'])])
def a602(sh):
    F, L_, P_, G = 'Polished, stained', f"Limewash, {d.LIMEWASH['name']}", 'Plywood, clear', 'Flat ceiling paint, ' + d.WHITE['name']
    rows = [['Kitchen', F, L_ + '; wall W sealed; ' + d.WHITE['name'] + ' over the pine strip', P_, G], ['Living', F, L_ + '; ' + d.WHITE['name'] + ' over the pine strip', P_, G], ['Bedroom', F, L_, P_, G], ['Closet', F, L_, P_, G], ['Office', F, L_, P_, G], ['Laundry', F, L_, P_, G], ['Half bath', F, '-', P_, G],
            ['Master bath', F, '-', P_, 'Bath paint, ' + d.WHITE['name']], ['Shower', F + ' (A-501)', 'Tile; above it bath paint, ' + d.WHITE['name'], 'Tile; above it bath paint, ' + d.WHITE['name'], 'Bath paint, ' + d.WHITE['name']], ['Water heater', F, 'Bare; paint samples', 'Panel: plywood, clear', 'Gypsum, no paint']]
    sh.table(24, 24, 'FINISHES', ['ROOM', 'FLOOR', 'BLOCK WALLS, BEAMS', 'STUD WALLS', 'CEILING'], rows, widths=[110, 190, 340, 250, 220])
    v = sh.view(60, 790, 96, 0, 0)
    v.poly(m.OUT, w=.8, fill='#ececec')
    v.poly(m.INNER, w=.6, fill='#ffffff')
    plan.studs(v, faint=True)
    J = [('SJ1', (d.X0, d.Y_MID), (d.X1, d.Y_MID)), ('SJ2', (d.X_BED, d.Y0), (d.X_BED, d.Y_MID)), ('SJ3', (d.RIDGE_X + 10, d.Y_MID), (d.RIDGE_X + 10, d.Y1)), ('SJ4', (d.X_SIDE, d.Y0), (d.X_SIDE, d.Y_MID)), ('SJ5', (d.XN + .1, d.Y1), (d.X0, d.Y1)), ('SJ6', (d.XN, d.Y_MID), (d.XN, d.Y1))]
    for n, a, b in J:
        v.line(a, b, c=MAGENTA, w=1.4, dash=DASH if n in ('SJ1', 'SJ2', 'SJ4') else None)
        t = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
        v.text((t[0] + (60 if n == 'SJ1' else 0), t[1]), n, 8, MAGENTA, True)
    v.done()
    sh.head(24, 390, 'FLOOR JOINTS', '1/8" = 1\'-0"; dashed: under a stud wall')
    sh.notes(350, 380, 390, 750, [
        ('JOINTS', ['Sawn 1" deep, 1/8" wide, early-entry saw the day of the pour. Straight, block to block. SJ5 and SJ6 start at the inside corner K4. Sill screws 1" off a joint. Shower joint: A-501. EOR confirms. Fill late, before the last polish: semi-rigid polyurea, color to match, shaved flush.']),
        ('POUR AND CURE', ['This slab is the finished floor, and ITS TROWELED FACE STAYS: nothing is ground off to hide a mistake. One mix, one supplier, one day; water/cement 0.50 at most; no calcium chloride, no water added on the site or sprinkled on the face. Hard steel trowel, the same number of passes everywhere, by hand along the walls; no burn marks. Flat to 3/16" under a 10 ft straightedge, level to 1/4" across the house, checked the next day. Before the pour the finisher shows a floor polished this way.',
                           'Wet cure 7 days under white, non-staining covers. No curing compound, no bare plastic: both leave marks.']),
        ('POLISH IN THE CREAM: NO SAND SHOWS', ['After 28 days. First pads 100-grit resin or finer, no metal; densify once the roof is on, before the stud walls. Stain, last polish and stain guard after paint. SATIN, about 400 grit, by hand along the block. Fine sand may show on a tenth of the floor at most. Wet DCOF 0.42 or more.',
                                                'STAIN: a translucent warm limestone wash, water based (e.g. SureCrete Eco-Stain Safari Tan, diluted 1:1 or 1:2) or equal. A troweled face drinks little: sample 3 x 3 ft in the closet first, after the first pads.']),
        ('PROTECT', ['From the pour to the last day: breathable floor board, joints taped to each other, never to the floor. No steel, wet wood, pipe oil, pencil or paint marks on it. The contractor repairs stains and chips.'])])
    sh.notes(770, 380, 360, 750, [
        ('LIMEWASH', [f"{d.LIMEWASH['brand']}. BLOCK, poured piers and beams: color {d.LIMEWASH['name'].upper()} ({d.LIMEWASH['sku']}). NO skim coat, filler, primer or sealer under it.",
                      f"Walls W, N and E of the kitchen and living room from the pine strip up (7'-11 1/4\"): color {d.WHITE['name'].upper()}.",
                      'The block stays in view: clean, unchipped units, concave joints, no smears. By brush: 2 thin coats, a third if needed, 24 hours apart, bare block misted first. Kitchen wall W: 2 coats of its matte sealer on top. 55 to 90 F. Each wall in one go.']),
        ('CEILINGS', [f"Primer and 2 coats of flat acrylic ceiling paint, tinted to the dry color card {d.WHITE['name'].upper()}: on all gypsum but in the master bath, and on the hatches. Where it meets the limewash of that name the two must look alike: samples side by side."]),
        ('WINDOW SIDES, HEADS', ['A mortar coat 1/8" to 1/4" thick, troweled smooth, edges eased with a trowel, limewashed with the wall. No gypsum, no wood against the block. Sills: marble, A-601.']),
        ('MASTER BATH', [f"No limewash. 2 coats of acrylic bath paint, matte, {d.BATH_PAINT} or equal, {d.WHITE['name']}, on the ceiling (mold-resistant gypsum) and in the shower above the tile, over the paint maker's primer."]),
        ('DOORS, INSIDE AND OUTSIDE', [f"D1 to D5 with frames, slab of D6: all faces, all edges. Satin, washable, matched to the dry color card {d.DOOR_COLOR['name'].upper()}. Not limewash. Scuff, 1 coat bonding primer, 2 coats {d.DOOR_COLOR['paint']}, or equal. The maker of D1 OKs the dark color."]),
        ('OUTSIDE', [f"EIFS finish: color of {d.EIFS_COLOR['brand']} {d.EIFS_COLOR['name']} ({d.EIFS_COLOR['sku']}), a pale green-grey, light reflectance over 50. Soffits, porch beam and posts: 2 coats of exterior acrylic in the same color.",
                      f'Porch slab: {d.PORCH_FINISH["float"]}; stain as the floor inside, {d.PORCH_FINISH["stain"]}, then a silane/siloxane water repellent (A-302).'])])


# ================================================================ A-603
def fixture_rows():
    f = lambda *v: ' x '.join(fin(x, 8) for x in v)
    return [
        [1, 'Refrigerator', 'Kitchen', d.REF['name'], f(d.REF['w'], d.REF['d'], d.REF['h']), 'Floor', 'Owner', 'Move-in', 'A-404, P-101, E-101'],
        [2, 'Range, 24" induction', 'Kitchen', d.RANGE['name'].split(',')[0], f(d.RANGE['w'], d.RANGE['d'], d.RANGE['h']), 'Floor', 'Owner', 'Move-in', 'A-404, E-101'],
        [3, 'Range hood', 'Kitchen', 'Open: 6" duct, 400 cfm at most', '24" wide at most', "Bottom 5'-5\"", 'Owner', 'Rough-in', 'A-404, M-101, E-101'],
        [4, 'Hood cover, pine shelf', 'Kitchen', 'A box over the hood\'s duct, painted; a pine shelf on it', f(m.HOOD_Y[1] - m.HOOD_Y[0], d.HOOD_BOX['d'], d.HOOD_BOX['z'][1] - d.HOOD_BOX['z'][0]) + f"; shelf {fin(d.HOOD_BOX['shelf'][0])} deep", f"Shelf top {fi(sum((d.HOOD_BOX['z'][1], d.HOOD_BOX['shelf'][1])))}", 'Owner', 'Finish', 'A-404'],
        [5, 'Counter', 'Kitchen', 'Material open', '30" x 28"', "Top 3'-0\"", 'Contractor', 'Finish', 'A-404'],
        [6, 'Kitchen sink, faucet', 'Kitchen', d.KSINK['name'] + '; faucet ' + d.KFAUCET, f(45, 24, 43), "Rim 3'-1\"", 'Owner', 'Finish', 'A-404, P-101, P-102'],
        [7, 'Work table, 24"', 'Kitchen', d.TBL24, f(24, 24, 34), 'Floor; not fixed', 'Owner', 'Move-in', 'A-404'],
        [8, 'Work table, 60"', 'Kitchen', d.TBL60, f(60, 24, 34), 'Floor; not fixed', 'Owner', 'Move-in', 'A-404'],
        [9, 'Wire shelving, two', 'Kitchen, nook', d.SHELVING['name'], f(18, 48) + '; ' + ' and '.join(fin(h) for h in sorted(d.SHELVING['h'].values())) + ' high', 'Floor; loose', 'Owner', 'Move-in', 'A-404'],
        [10, 'Window counter; six inside sills', 'W1; all windows but RW1', 'Granite counter; marble sills, 3/4"; honed, stones open', f(*m.counter()[:2], d.GRANITE['t']) + f"; sills {fin(m.sill_size('WO')[1], 8)} deep", "Top 3'-4\"", 'Contractor', 'Before W1; sills: finish', 'A-302, A-601'],
        [11, 'Water heater', 'Nook', 'Electric, 50 gal', '21" dia. x 59"', f"In a pan on a {fin(d.WH['stand'])} stand", 'Owner', 'Rough-in', 'M-103, P-101, E-101'],
        [12, 'Dryer, pedestal', 'Laundry', 'LG DLEX9900B, WDP8B; may vary', f(29, 31.5, 54.5), 'Floor', 'Owner', 'Move-in; model before the vent hole', 'A-402, E-101'],
        [13, 'Washer, pedestal', 'Laundry', 'LG WM9901HBA, WDP8B; may vary', f(29, 31.125, 54.375), 'Floor', 'Owner', 'Move-in', 'A-402, P-101, P-102'],
        [14, 'Half bath sink, faucet', 'Half bath', 'Swiss Madison SM-WS325; Homewerks waterfall faucet, one hole, matte black, 1.2 gpm', f(29.9375, 17.75, 5.125), "Rim 2'-10\"", 'Contractor', 'Finish', 'A-401, P-101, P-102'],
        [15, 'Toilets, with seats', 'Both baths', d.TOILET['name'], f(18, 29.5, 32.8), "Rim 1'-5\"; 12\" rough-in", 'Contractor', 'Finish', 'A-401, P-102'],
        [16, 'Master bath sink, faucet', 'Master bath', 'Miuara 22 x 15 pedestal; the same faucet', f(22, 15, 33.25), "Rim 2'-9 1/4\"", 'Contractor', 'Finish', 'A-401, P-101, P-102'],
        [17, 'Linen shelves', 'Half bath', '3/4" plywood on cleats: four 18" deep, one deep one over them', '41-1/2" x 18"; top one 27-3/4"', 'A-401', 'Owner', 'Finish', 'A-401'],
        [18, 'Shower: valve, hand shower, rain head', 'Master bath', 'Valve open, with slide bar; ' + d.SHOWER_HEAD, 'Head 16" x 16"', 'A-401', 'Contractor', 'Rough-in', 'A-401, A-501, P-103'],
        [19, 'Shower trench drain', 'Master bath', 'Open: tile-in or slot grate', '3" wide, wall to wall', 'Floor', 'Contractor', 'Before the slab', 'A-501, P-104'],
        [20, 'Hose bibbs, two', 'Walls W, S', 'Open: vacuum breakers', '-', f'{fi(24 + d.FF_GRADE)} above grade', 'Contractor', 'Finish', 'P-103'],
        [21, 'Heat pump heads, three', 'Office, bedroom, living', 'Mitsubishi MSZ-FX06NL (two), MSZ-JX12WL', f(*(d.HEAD['FX'][k] for k in 'wdh')) + f"; JX {fin(d.HEAD['JX']['w'])} wide", '7\'-4" AFF, stud walls', 'Contractor', 'Rough-in', 'M-102'],
        [22, 'Outdoor units, three', 'Walls S (two), E', 'Mitsubishi MUZ-FX06NLHZ (two), MUZ-JX12WL', f(d.ODU['w'], d.ODU['d']) + '; heights: M-102', 'On 3" pads', 'Contractor', 'Rough-in', 'M-102, E-101'],
        [23, 'ERV (fresh air unit)', 'Half bath, over the ceiling', d.ERV['name'], f(28.625, 20.5, 10), "Bottom 7'-9\"; hatch", 'Owner', 'Rough-in', 'M-101'],
        [24, 'Network niche', 'Office', '3/4" plywood on pins, 5 shelves', fin(d.NICHE['ro'], 4) + ' x 9"', "6'-8\" high", 'Owner', 'Finish', 'A-403, E-103'],
        [25, 'Shelf and rod', 'Closet', '3/4" pine on a cleat, 1-1/4" steel rod, three brackets', f"{fi(d.X1 - d.X_BE)} x {fin(d.CLOSET['deep'])}", f"Top {fi(d.CLOSET['z'])}", 'Owner', 'Finish', 'A-104']]


@sheet('A-603', 'FIXTURE SCHEDULE', 'Fixtures and appliances, numbered as on A-101', index='Fixture and appliance schedule', notes=[
    ('LINKS', ['Blue underline: in the PDF a click opens the maker\'s or a shop\'s page. So do the fixtures and their numbers on the plans and the elevations.']),
    ('HOW TO READ IT', ['The models are examples that fit the plans. Equivalents are welcome; the owner approves each one first (G-001). "Open": no model chosen: the contractor proposes one.', 'Sizes: width x depth x height.']),
    ('WHO DOES WHAT', ['BY: who buys it and has it on the site in time. The contractor installs and connects all of it but the owner\'s own work (4, 17, 24, 25), the loose tables and shelving and what only plugs in.', 'The owner\'s other purchases: G-004.']),
    ('NOT IN THIS TABLE', ['Washer box P-101. Lights and switches E-102. Outlets E-101. Alarms, data E-103. Doors A-104, A-601. Ducts, grilles, hoods M-101. Pan, pump, expansion tank, water alarm M-103. Pine strip A-404.']),
    ('THE KITCHEN SINK (6)', [f"Chosen for its {d.KSINK['gauge']} GAUGE STEEL and its HIGH RIM, {fi(d.KSINK['rim'])}. CKitchen sells the same model.",
                              f"Lower cost alternative: {d.KSINK_LOW['name']}. Not an equal: THINNER STEEL, {d.KSINK_LOW['gauge']} gauge, and a LOWER RIM, {fi(d.KSINK_LOW['rim'])}. Bowl, drainboard and faucet holes are the same; it fits the same place."])])
def a603(sh):
    _, h = sh.table(16, 20, 'FIXTURES AND APPLIANCES', ['NO.', 'ITEM', 'WHERE', 'EXAMPLE, OR EQUAL', 'SIZE', 'HEIGHT', 'BY', 'ON SITE BY', 'SHEETS'], fixture_rows(), widths=[38, 150, 104, 250, 168, 116, 88, 92, 112],
                    pages={(i, 1): links.BY_NO.get(r[0]) for i, r in enumerate(fixture_rows())})
    y = 20 + h + 16
    sh.notes(16, y, 1110, 1128 - y, [
        ('BEFORE ORDERING', ['Send the data sheet of every item, named or open, before the rough-in: size, power, pipe and duct connections. Check it against the sheets named in the last column. A different size can move a box, a pipe or a sleeve, and some of these are in the block.']),
        ('AT INSTALLATION', ['Follow the maker\'s instructions; leave them and the warranty papers with the owner. Range: anti-tip bracket. Washer: arrestors, new hoses. Toilets, sinks: sealed to the wall or floor. Run every item with the owner before the final payment.'])], cols=2)
