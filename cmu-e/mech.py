"""M-101 to M-103: fresh air and exhaust, heat pumps, water heater."""
import design as d
import links
import model as m
import plan
import services as sv
from arch import quarter
from book import sheet
from details import T, bond, eave, eifs, insul
from plumbing import KEEP, key
from sheet import *                                                   # noqa: F401,F403

Q4 = '1/4" = 1\'-0"'
AIR = {'OA': GREEN, 'EA': BROWN, 'SA': BLUE, 'RA': RED}


def erv(v, c='#000000'):
    v.box(*sv.ERV_BOX, c=c, w=1.1, fill='#eef3f6')
    b = sv.ERV_BOX
    v.text(((b[0] + b[2]) / 2, (b[1] + b[3]) / 2), 'ERV', 8, bold=True)


def duct(v, k, pts, w, fill='#ffffff'):
    v.line(pts, c=AIR[k], w=w + 1.6)
    v.line(pts, c=fill, w=w)


# ================================================================ M-101
@sheet('M-101', 'FRESH AIR, EXHAUST', 'ERV, ducts, grilles, hood and dryer vents', Q4, index='Fresh air: ERV, ducts, grilles, range hood and dryer vents', notes=[
    ('LEGEND', ['Green OA: outdoor air in. Brown EA: exhaust out. Blue SA: supply to the rooms. Red RA: air from the baths. White inside: in the attic. Grey inside: over the half bath\'s dropped ceiling. SR: supply grille, EG: exhaust grille. T-3: makeup air for the dryer, over the door D3 (A-402).']),
    ('AIRFLOW', ['Always on: 40 cfm in, 40 out, balanced (FBC-R M1507.4; M1507.3 asks 24 cfm, 32 if the office counts as a bedroom). BOOST: up to 100 cfm for 20 minutes, a timer at each bath (E-102).', 'Dampers behind the five grilles, SR-2\'s wide open: a throttled one hisses. Set and TESTED at start-up: the energy code route needs it (G-002).']),
    ('BEFORE THE DUCTS ARE ORDERED', ["IN WRITING: THE ENERGY RATER ACCEPTS R-8 on the ducts in the attic (if not: R-13), and THE ERV'S MAKER the short straight ducts at its ports."]),
    ('SOFFIT CAPS', [f"Fresh air: bird screen, no flap. Exhaust: flap. {fi(sv.CAPS[1]['at'][0] - sv.CAPS[0]['at'][0], 1)} apart (10'-0\" at least, M1506); 3'-0\" and more from windows that open.", f"The soffit's vent strip stays closed {fi(sv.EAVE_SHUT)} to each side of both, so that the attic does not draw the exhaust in. The City confirms an exhaust through a soffit before the permit."]), KEEP])
def m101(sh):
    v = quarter(sh)
    plan.base(v)
    for x0, x1 in ((-d.OH, -d.SKIN), (d.W + d.SKIN, d.W + d.OH)):
        v.box(x0, sv.EAVE_Y - sv.EAVE_SHUT, x1, sv.EAVE_Y + sv.EAVE_SHUT, c='#999999', w=.6, fill='#eeeeee')
    v.text((-8, sv.EAVE_Y + 48), 'soffit vent closed', 8, '#555555', ang=90)
    v.text((d.W + 8, sv.EAVE_Y + 48), 'soffit vent closed', 8, '#555555', ang=90)
    h = d.ERV_HATCH
    v.box(h['x'], h['y'], h['x'] + h['w'], h['y'] + h['h'], w=.8, dash=DASH)
    for k, size, pts, z in sv.LOW_DUCTS:
        duct(v, k, pts, 6 if size == '6"' else 4, '#dddddd')
    for q, c in ((sv.RA_BOX, RED), (sv.SA_BOX, BLUE), *((q, BLUE) for q in sv.LINED_ENDS)):
        v.box(*q, c=c, w=1.1, fill='#dddddd')
    for k, size, pts in sv.DUCTS:
        duct(v, k, pts, 6 if size == '6"' else 4)
    erv(v)
    for k, x, y in sv.UP:
        v.circle((x, y), 3.4, c=AIR[k], w=1.1, fill='#ffffff')
        v.dot((x, y), 1.6, AIR[k], AIR[k])
    for c in sv.CAPS:
        k = c['id']
        v.circle(c['at'], 4, c=AIR[k], w=1.4, fill='#ffffff')
        v.text(c['at'], k, 8, AIR[k], True, d=(-16 if k == 'EA' else 16, 0))
    for i, x, y, t, a, b in sv.GRILLES:
        c = BLUE if i[0] == 'S' else RED
        if i in sv.GRILLE_WALL:
            r, (dx, dy) = sv.GRILLE[0] / 2, {'N': (0, 2.4), 'S': (0, -2.4), 'E': (2.4, 0), 'W': (-2.4, 0)}[sv.GRILLE_WALL[i][0][-1]]
            p, q = (x - (r if dy else 0), y - (r if dx else 0)), (x + (r if dy else dx), y + (r if dx else dy))
            v.box(min(p[0], q[0]), min(p[1], q[1]), max(p[0], q[0]), max(p[1], q[1]), c=c, w=1.1, fill=c)
        else:
            v.box(x - 4, y - 4, x + 4, y + 4, c=c, w=1.1, fill='#ffffff')
            v.line((x - 4, y - 4), (x + 4, y + 4), c=c, w=.5)
            v.line((x - 4, y + 4), (x + 4, y - 4), c=c, w=.5)
            v.lead((x + 4, y + 2), (200, 124), f'{i}, {a} cfm', c=c)
            continue
        v.text((x, y), f'{i}, {a} cfm', 8, c, True, d={'EG-2': (0, -14), 'SR-2': (36, 0), 'SR-1': (-36, 0), 'SR-3': (0, 14)}[i])
    h = sv.T3
    v.box(h['x'] - h['w'] / 2, d.Y_MID - 3.6, h['x'] + h['w'] / 2, d.Y_MID + 3.6, c=TEAL, w=1, fill='#d9eef2')
    v.text((h['x'], d.Y_MID), 'T-3', 8, TEAL, d=(0, 13))
    for i, s, side in (('HV', 'range hood', -1), ('DV', 'dryer', -1)):
        h = next(q for q in sv.HOLES if q['id'] == i)
        v.line((14, 318 if i == 'HV' else h['at']), (14, h['at']), (-4, h['at']), c=ORANGE, w=3)
        v.text((-16, h['at'] - (0 if i == 'HV' else 8)), f'{i}\n{s}', 8, ORANGE, True, d=(-22, 0))
    plan.rooms_faint(v, skip=('BEDROOM', 'CLOSET', 'MASTER BATH', 'OFFICE', 'HALF BATH', 'LAUNDRY'))
    v.text((46, 30), 'OFFICE', 8, '#777777', True)
    v.text((284, 60), 'BEDROOM', 8, '#777777', True)
    v.text((150, 56), 'MASTER BATH', 8, '#777777', True)
    v.done()
    face = lambda i: 'wall' if i in sv.GRILLE_WALL else 'ceiling'
    h = sh.table(712, 24, 'AIR, CFM', ['GRILLE', 'ROOM', 'IN THE', 'DUCT', 'ALWAYS', 'BOOST'], [[i, t.capitalize(), f'{face(i)}, {fi(sv.GRILLE_WALL[i][1], 1)}' if i in sv.GRILLE_WALL else 'ceiling', '4"', str(a), str(b)] for i, x, y, t, a, b in sv.GRILLES] + [['OA, EA', 'outside', 'soffits', '6"', '40', '100']], widths=[64, 90, 86, 52, 73, 61])[1]
    y = 24 + h + 22
    half_bath(sh, 712, y)
    from_below(sh, 196, 24)
    y += 206
    eave_duct(sh, 712, y)
    y += 202
    sh.notes(712, y, 418, 1142 - y, [
        ('ERV', [f"{d.ERV['name']}, {fin(d.ERV['w'], 8)} x {fin(d.ERV['d'])} x {fin(d.ERV['h'])}, {fin(d.ERV['over'], 8)} over its ports, 51 lb. By the owner, set by the contractor: level, on four chains from two flat 2x4 rails that run from wall to wall, NOT from the trusses. Its cord and display side faces W: then every port is right as it comes, no damper to move. The filter door faces down; the whole unit comes out through the hatch. Hard-wired with the connector in its package, a switch beside it."]),
        ('SUPPLY: LEVEL, THROUGH THE WALLS', [f"A box S of the ERV. From its sides one straight pipe runs W to the office, one E to the bedroom, {fi(sv.PORT_Z, 4)} AFF: over the dropped ceiling's joists, under the top plates. From the ERV to the grille: office {fi(sv.supply_run('SR-1')[0], 1)}, bedroom {fi(sv.supply_run('SR-2')[0], 1)}, with one turn, in the box. Living room {fi(sv.supply_run('SR-3')[0], 1)}: off the W pipe, N along P-LAU. Inside the house: no insulation. Blades turned up: the air runs along the ceiling."]),
        ('KEEP IT QUIET', [f"A short pipe carries the fan's sound, and voices. So both boxes and the last {fin(sv.LINED)} of the pipes to office and bedroom, 6\" x 6\" there, are lined with 1\" foam duct liner (ASTM C1534), NO GLASS FIBER, and the two leave the box {fin(sv.SR_Y['office'] - sv.SR_Y['bedroom'])} apart, not face to face. A 6\" piece of flexible pipe at each port. A gasket round the hatch lid.", 'BOOST is loudest: the owner sets it at start-up, 60 to 100 cfm. The baths meet M1507.4 without it: 20 cfm each, all day.']),
        ('DUCTS IN THE ATTIC: OA, EA ONLY', [f'Straight W and E in the {sv.strip()[1] - sv.strip()[0]:.0f}" between P-MID and truss 8, one bend each. Smooth metal, joints in mastic, R-8 with a sealed vapor jacket, on 1x4s every 4 ft, from the truss\'s lower chord to a cleat on P-MID. Wool strips at both sides, the 5-1/2" layer over the top. The last {sv.FLAT_FROM / 12:.0f} ft, under the low roof: a flat piece, {fin(sv.FLAT[0])} x {fin(sv.FLAT[1], 4)}, in 1" foam board, joints taped, wool on top where it fits.'])], cols=1)
    sh.north(600, 140)
    sh.notes(100, 820, 575, 322, [
        ('OA, EA, RA IN THE HALF BATH', ['Over the dropped ceiling. OA and EA run straight N, then up; they keep their jacket here too, and their risers are sealed to the flat ceiling. RA: a box 10" x 10" with EG-1 as its floor. From its S side, low between two joists, the pipe to EG-2 passes under the bedroom\'s supply, straight through P-WET.']),
        ('STRAIGHT DUCT AT THE PORTS', ['18" at OA and EA, from the ERV\'s case to the bend; boxes at SA and RA. The maker asks for 2 to 3 ft; the half bath has no more room. At 100 cfm the air in a 6" duct moves only 510 ft per minute.']),
        ('RANGE HOOD VENT', ['6" smooth steel, N along wall W in a cover (A-404), out through HV, 6\'-4" AFF: flapped cap. 400 cfm at most: no makeup air system needed (M1503.6).']),
        ('DRYER VENT', ['4" straight out through DV, 31" AFF: A-402.']),
        ('AIR UNDER THE DOORS', ['D4 of the half bath 3/4", D2 of the office 3/4", D3 of the laundry 1". The barn door D6 is open at its edges.']),
        ('ORDER OF WORK', ['After the trusses: P-MID\'s wool and board in the attic, then OA and EA, then the gypsum. Flat ceiling first, sealed, then the ERV and its ducts, tested, then the dropped ceiling. Grille boxes sealed to the gypsum: G-002.'])], cols=2)
    sh.bar(100, 1135, 48)


def from_below(sh, x, y):
    """The ERV as it hangs, seen from the half bath's floor: W at the top, N at the left."""
    b, h, c = sv.ERV_BOX, d.ERV_HATCH, (d.ERV['over'] - d.ERV['w']) / 2
    at = lambda px, py: (b[3] - py, b[2] - px)
    e = sh.view(x + 92, y + 142, 16)
    L, W_ = d.ERV['w'], d.ERV['d']
    e.box(*at(h['x'], h['y']), *at(h['x'] + h['w'], h['y'] + h['h']), w=.8, dash=DASH)
    e.box(0, 0, L, W_, w=1.2, fill='#eef3f6')
    out, in_ = at(sv.PORT_W, 0)[1], at(sv.PORT_E, 0)[1]
    for v in (out, in_):
        for s, t in ((0, -1), (L, 1)):
            e.box(s, v - 3.6, s + t * 1.1, v + 3.6, w=.7, fill='#ffffff')
            e.box(s + t * 1.1, v - 2.875, s + t * c, v + 2.875, w=.7, fill='#ffffff')
    m_ = (L / 2, W_ / 2)
    e.poly([(m_[0] - 6.5, m_[1]), (m_[0], m_[1] + 5), (m_[0] + 6.5, m_[1]), (m_[0], m_[1] - 5)], w=.5, fill='#ffffff')
    for k, q, s in (('OA', 'SA', 1), ('RA', 'EA', -1)):               # each stream: in on the E side, through the core, out on the W side at the other end
        f = lambda a, v, s=s: (m_[0] - s * a, v)
        e.line(f(L / 2 + c + 3, in_), f(9.5, in_), f(7.5, in_ + .8), m_, c=AIR[k], w=2.2)
        e.line(m_, f(-7.5, out - .8), f(-9.5, out), f(-L / 2 - c, out), c=AIR[q], w=2.2)
        e.arrow(f(-L / 2 - c, out), f(-L / 2 - c - 4, out), c=AIR[q], w=2.2, head=8)
        e.arrow(f(L / 2 + c + 1, in_), f(L / 2 + c - 2.5, in_), c=AIR[k], w=2.2, head=8)
    for px, py in sv.CHAINS:
        p = at(px, py)
        end, s, t = (0, -1, 1 if p[1] < 0 else -1) if p[0] < 0 else (L, 1, 1 if p[1] < 0 else -1)
        e.line((end, p[1] + 3.6 * t), (end, p[1]), (p[0] + .8 * s, p[1]), w=1.6)
        e.dot(p, 2.2, '#000000', '#ffffff', 1.0)
    e.text((L / 2, W_ + 1.75), 'W: cord, display', 8, halo=False)
    e.text((L / 2, -1.6), 'E: hinges of its door', 8, halo=False)
    lo, hi = at(0, h['y'] + h['h'])[0] - 3.4, at(0, h['y'])[0] + 3.4
    e.text((lo, out), 'EA, out', 8, BROWN, True, 'right')
    e.text((lo, in_), 'OA, in', 8, GREEN, True, 'right')
    e.text((hi, out), 'SA, to the rooms', 8, BLUE, True, 'left')
    e.text((hi, in_), 'RA, from the baths', 8, RED, True, 'left')
    e.text((lo, m_[1]), 'N', 8, bold=True, align='right')
    e.text((hi, m_[1]), 'S', 8, bold=True, align='left')
    e.lead(at(*sv.CHAINS[0]), (37, 24.4), 'a chain at each corner,\n66 lb or more')
    e.lead(at(h['x'] + h['w'], h['y'] + 2), (37, -3.4), 'the hatch')
    e.done()
    sh.head(x, y, 'THE ERV FROM BELOW', '3/4" = 1\'-0"; the maker\'s standard setting, display "OA L"')


def half_bath(sh, x, y):
    """Section N-S over the half bath, looking W: N at the right."""
    e = sh.view(x + 30, y + 182, 24, 92, 76)
    lo, hi = d.Y_WET, d.Y_MID
    z, g, w = d.CEILING, d.GYP, d.WOOL
    for a, top in ((lo, z), (hi, d.vault(155))):
        e.box(a - d.H6, 76, a + d.H6, min(top, 128), w=.8, fill='#fbf5e8')
    e.box(92, z, hi - d.H6, z + g, w=.6, fill='#f4f4f4')
    (s, n), zu_, dz = sv.strip(), z + g + w[0], m.DUCT_Z
    over = dz + sv.JACKET + w[1]                                      # the upper layer climbs over the duct beside P-MID
    e.box(92, z + g, n, zu_, c='#e4a9c2', w=.4, fill=INS_F)
    e.poly([(92, zu_), (n, zu_), (n, over), (s + 2, over), (s - 5, zu_ + w[1]), (92, zu_ + w[1])], c='#e4a9c2', w=.4, fill=INS_F)
    for t in (t for t in d.TRUSSES if 93 < t < hi):
        e.box(t - .75, z + g, t + .75, zu_, w=.6, fill=WOOD_F)
    e.box(lo + d.H6, d.LOW_CEILING, hi - d.H6, d.LOW_CEILING + g, w=.6, fill='#f4f4f4')
    h = d.ERV_HATCH
    e.box(h['y'], d.LOW_CEILING - .6, h['y'] + h['h'], d.LOW_CEILING + g + .2, w=1, fill='#ffffff')
    b, zu, mid, r, k, u = sv.ERV_BOX, sv.ERV_Z, sv.PORT_Z, sv.RISER_Y, sv.RA_BOX, sv.SR_Y['bedroom']
    top = d.LOW_CEILING + g
    for p, q in ((lo + d.H6, h['y']), (h['y'] + h['h'], hi - d.H6)):
        e.box(p, top, q, top + d.LOW_FRAME, w=.6, fill=WOOD_F)
    for _, a in sv.RAILS:
        e.box(a - 1.75, z - 1.5, a + 1.75, z, w=.6, fill=WOOD_F)
    e.poly([(b[3], mid - 3), (r + 1, mid - 3), (r + 3, mid - 1), (r + 3, dz + 2), (r - 3, dz + 2), (r - 3, mid + 3), (b[3], mid + 3)], c=GREEN, w=1.1, fill='#ffffff')
    oa = r - .3                                                       # cut a foot or two E of its riser
    e.circle((oa, dz), n - oa, w=.7, fill='#f6e39a')
    e.circle((oa, dz), 3, c=GREEN, w=1.3, fill='#ffffff')
    e.box(sv.SA_BOX[1], top, sv.SA_BOX[3], sv.BOX_TOP, c=BLUE, w=.9, fill='#e9f0fb')
    e.box(lo - d.H6, sv.RA_Z - 2, k[1], sv.RA_Z + 2, c=RED, w=1.1, fill='#ffffff')
    e.box(k[3], mid - 3, b[1], mid + 3, c=RED, w=1.1, fill='#ffffff')
    e.box(k[1], top, k[3], sv.BOX_TOP, c=RED, w=1.1, fill='#ffffff')
    eg = next(q[2] for q in sv.GRILLES if q[0] == 'EG-1')
    e.box(eg - 4, d.LOW_CEILING - .6, eg + 4, top, c=RED, w=1, fill=RED)
    e.box(lo - d.H6 - .8, sv.RA_Z - 3, lo - d.H6, sv.RA_Z + 3, c=RED, w=1, fill=RED)
    e.circle((u, mid), 2, c=BLUE, w=1.3, fill='#ffffff')
    e.box(b[1], zu, b[3], zu + d.ERV['h'], w=1.2, fill='#eef3f6')
    e.text(((b[1] + b[3]) / 2, mid), 'ERV', 8.5, bold=True, halo=False)
    for _, a in sv.RAILS:                                             # its chains, from the plates at its lower corners up to the rails
        e.line((a, zu + 1.5), (a, z - 1.5), w=1.3, dash=DASH)
    e.text((152, 82), f'HALF BATH, {fi(d.LOW_CEILING)}', 8, '#555555')
    e.text((134, zu_ + w[1] / 2), 'attic: two layers of wool', 8, '#a04070')
    e.text((h['y'] + h['h'] / 2, 87.6), f'hatch {fin(h["w"])} x {fin(h["h"])}', 8)
    e.text((lo, 123.5), 'P-WET', 8)
    e.text((hi, 84), 'P-MID', 8, ang=90)
    e.lead((oa + 1, dz + 1), (193, 119), 'OA on its way E,\nin R-8', c=GREEN)
    e.lead((n - 3, over - 2), (193, 127), 'R-23 over it')
    e.lead((168, z + g + 2), (193, 103), 'truss 8')
    e.lead((lo - d.H6 - .5, sv.RA_Z), (91, 84), 'EG-2', c=RED, align='right')
    e.lead((eg, 90.6), (110, 82), 'EG-1', c=RED, align='right')
    e.lead((u, mid + 1), (114, 121), 'to the bedroom; behind it\nthe box of the supply', c=BLUE)
    e.done()
    sh.head(x, y, 'OVER THE HALF BATH, LOOKING W', '1/2" = 1\'-0"; N at the right; EA, beside OA, is not shown')


def eave_duct(sh, x, y):
    """A duct's way out over the tie beam."""
    e = sh.view(x + 86, y + 196, 16, 0, 92)
    eifs(e, 92, 102)
    bond(e, 96, 1)
    e.box(0, 92, T, 95.6, w=.1, fill='#e2e2e2')
    e.box(1.3, 92, T - 1.3, 96, w=.1, fill=CONC_F)
    x1, f1 = 40, sv.FLAT_FROM
    zs = eave(e, x1)
    pl, (w_, h_) = d.BEAM_TOP + d.PLATE, sv.FLAT
    a, b, f0, zc = pl + 1, pl + 1 + h_, f1 - 14, m.DUCT_Z
    board, air = '#f6e39a', lambda q: d.deck_under(q) - 1.6
    insul(e, [(4, b + 1), (4, air(4)), (3 * (b + 6.5 - air(0)), b + 6.5), (f0, b + 6.5), (f1, air(f1)), (x1, air(x1)), (x1, zc), (f0, b)])
    e.poly([(-4.6, pl), (f0, pl), (f1, zc - 5), (x1, zc - 5), (x1, zc + 5), (f1, zc + 5), (f0, b + 1), (-4, b + 1), (-11.6, b - 1.2), (-11.6, zs), (-4.6, zs)], w=.7, fill=board)
    e.poly([(-5.6, a), (f0, a), (f1, zc - 3), (x1, zc - 3), (x1, zc + 3), (f1, zc + 3), (f0, b), (-5, b), (-10.6, b - 1.9), (-10.6, zs - .4), (-5.6, zs - .4)], c=BROWN, w=1.2, fill='#ffffff')
    e.box(-11.8, zs - 1.3, -4.4, zs - .4, c=BROWN, w=1, fill=BROWN)
    e.arrow((18, pl + 5), (2, pl + 2.6), c=BROWN)
    e.arrow((-8.1, pl), (-8.1, zs + .6), c=BROWN)
    e.lead((-8, zs - .9), (-15, 96), 'cap, flap', c=BROWN, align='right')
    e.lead((22, b + 4), (44, 127), 'wool on top')
    e.lead((38, zc), (44, 120.5), '6" round, in R-8 and\nits vapor jacket')
    e.lead((f0 - 4, b + .5), (44, 113), 'foam board 1", taped')
    e.lead((10, a + 1), (44, 106), f'flat piece {fin(w_)} x {fin(h_, 4)},\nfalls out 1/4" per ft')
    e.lead((3, pl - .7), (44, 97), 'no block between the\ntrusses here (S-001)')
    e.done()
    sh.head(x, y, 'OUT THROUGH THE EAVE: EA AT W, OA AT E', f'3/4" = 1\'-0"; the middle of both is {fi(sv.EAVE_Y)} N of K1')


def size(line):
    q = d.HEAD[line]
    return f"{fin(q['w'], 4)} x {fin(q['d'], 4)} x {fin(q['h'], 4)}"


# ================================================================ M-102
@sheet('M-102', 'HEAT PUMPS', 'Three systems, one outdoor unit each', Q4, index='Heat pumps: heads, line sets, outdoor units, condensate', notes=[
    ('SYSTEMS', ['Three single-zone heat pumps, one outdoor unit (ODU) each: 6,000 BTU/h office, 6,000 bedroom, 12,000 kitchen and living. Manual J by room and Manual S confirm them BEFORE ORDERING.',
                 'Every head hangs on a STUD WALL over a door or an opening: clear floor under it, no bolt or hole in the tie beam.']),
    ('ENERGY CODE (G-002)', ['Each at least 16.5 SEER2 and 8.2 HSPF2, no electric heat strips.']),
    ('LINE SETS', [f'1/4" and 3/8" copper, 16 to 25 ft each: a shorter one can be heard in a quiet room, a longer one needs refrigerant added. Out through walls E and S at {fi(76)} AFF, each 3" sleeve in an open cell, a whole course under the tie beam, falling to the outside. Covers outside painted to match. HP-2 and HP-3: inside the stud walls P-MID, P-OFF and P-SIDE, 7\'-7" up, one piece each, NO JOINT in a wall, foam on both pipes.']),
    ('POWER', ['E-101. ODU-1, ODU-3: 240 V. ODU-2: 115 V, a 20 A circuit of its own. A disconnect within sight of each; the outlet 32 within 25 ft of all three, along the wall (NEC 210.63).']), KEEP])
def m102(sh):
    v = quarter(sh)
    plan.base(v)
    for h in sv.HEADS:
        b, o = sv.head_box(h), sv.ODU_BOX[h['odu']]
        for q in (b, o):
            v.link(*q, links.URL['HEAD_12' if h['room'] == 'LIVING' else 'HEAD_6'])
        v.box(*b, c=TEAL, w=1.2, fill='#d9eef2')
        v.box(*o, c=TEAL, w=1.2, fill='#d9eef2')
        hole = next(q for q in sv.HOLES if q['id'] == 'LS-' + h['id'][-1])
        (vx, vy), S_ = sv.valve(h['odu']), hole['wall'] == 'S'
        out = [(hole['at'], -5), (vx, -5)] if S_ else [(d.W + 5, hole['at']), (d.W + 5, vy)]
        v.line(*h['drain'], c=BLUE, w=1.3, dash=DASH)
        v.dot(h['drain'][-1], 2.6, BLUE, '#ffffff')
        v.line(*h['line'], *out, (vx, vy), c=ORANGE, w=1.4)
        v.lead(out[0], (out[0][0] + {'LS-1': 18, 'LS-2': 16, 'LS-3': 20}[hole['id']], out[0][1] + {'LS-1': -14, 'LS-2': -18, 'LS-3': -14}[hole['id']]), hole['id'], c=ORANGE)
        v.text((h['at'], (b[1] + b[3]) / 2), h['id'], 8.5, TEAL, True, halo=False)
        v.text(((o[0] + o[2]) / 2, (o[1] + o[3]) / 2), h['odu'], 8, TEAL, True, ang=0 if S_ else 90, halo=False)
        v.arrow((h['at'] - 12, h['y'] + h['out'] * 13), (h['at'] - 12, h['y'] + h['out'] * 38), c=TEAL)
    v.lead((sv.LS1_X + 1, 14), (286, -36), 'HP-1: in a painted cover\nunder the closet\'s ceiling', c=ORANGE, align='left')
    for n, p in (('T1', (246 + 14, d.Y_MID + 6)), ('T2', (240, d.Y_MID - 7)), ('T3', (36, 132))):
        v.box(p[0] - 5, p[1] - 4, p[0] + 5, p[1] + 4, w=.8, fill='#fff1a8')
        v.text(p, n, 8, halo=False)
    plan.rooms_faint(v, skip=())
    v.done()
    rows, rows2 = [], []
    for h in sv.HEADS:
        a, b, c, line = d.SPLITS[h['room']]
        rows.append([h['id'], h['room'].capitalize() if h['room'] != 'LIVING' else 'Kitchen, living', a, fi(h['z'] - sv.head(h)['h'] / 2, 4), f"{b}; {h['odu']}: {c}, {dict(FX=240, JX=115)[line]} V"])
        rows2.append([h['id'], f"{h['wall']}, over {h['over']}", f"LS-{h['id'][-1]}, {sv.line_length(h) / 12:.0f} ft", h['to']])
    hh = sh.table(712, 24, 'UNITS: MITSUBISHI, OR EQUAL (G-001)', ['HEAD', 'ROOM', 'BTU/H', 'BOTTOM', 'MODEL INSIDE; OUTSIDE'], rows, widths=[48, 76, 58, 66, 170])[1]
    y = 24 + hh + 12
    hh = sh.table(712, y, 'PLACES', ['HEAD', 'HANGS ON', 'LINE SET', 'CONDENSATE TO'], rows2, widths=[40, 158, 66, 154])[1]
    y += hh + 20
    # HP-2, its lines in the wall and ODU-2, looking S: E at the left
    e = sh.view(752, y + 236, 48, -(d.W + 26), -14)
    F_ = lambda x: -x
    h, hole = sv.HEADS[1], next(q for q in sv.HOLES if q['id'] == 'LS-2')
    x0, _, x1, _ = sv.head_box(h)
    H, O = sv.head(h), d.ODU['h'][sv.LINE['ODU-2']]
    lo, hi = h['z'] - H['h'] / 2, h['z'] + H['h'] / 2
    D5, vx = m.DOOR['D5'], sv.ODU_BOX['ODU-2']
    e.poly([(F_(d.X1), 0), (F_(182), 0), (F_(182), d.vault(182)), (F_(d.X1), d.CEILING)], w=.8, fill='#fbf5e8')
    e.box(F_(D5['at'] + D5['ro']), 0, F_(D5['at']), d.DOOR_RO_H, w=.8, fill='#ccd6e4')
    e.text((F_(D5['mid']), 40), 'D5', 9, RED, True, halo=False)
    e.box(F_(x1), lo, F_(x0), hi, c=TEAL, w=1.2, fill='#d9eef2')
    e.text((F_(h['at']), h['z']), h['id'], 8.5, TEAL, True, halo=False)
    e.box(F_(d.W), 0, F_(d.X1), d.BLOCK_H, w=.8, fill=BLOCK_F)
    e.box(F_(d.W), d.BLOCK_H, F_(d.X1), d.BEAM_TOP, w=.8, fill='#c9c9c9')
    G = -d.FF_GRADE
    e.box(F_(d.W + 2), G + 6, F_(d.W), 102, w=.5, fill=EIFS_F)
    e.box(F_(d.W), -14, F_(d.W - 16), 0, w=.1, fill=CONC_F)
    e.box(F_(d.W), -4, F_(182), 0, w=.7, fill=CONC_F)
    e.line((F_(d.W + 24), G), (F_(d.W + 2), G), w=1)
    e.box(F_(vx[2] + 1.5), G, F_(vx[0] - 1.5), G + 3, w=.8, fill='#cccccc')
    e.box(F_(vx[2]), G + 3, F_(vx[0]), G + 3 + O, c=TEAL, w=1.2, fill='#d9eef2')
    zl = sv.LINE_Z
    e.line((F_(h['line'][0][0]), lo + H['hole'][0]), (F_(h['line'][0][0] + 5), zl), (F_(d.X1 - 6), zl), (F_(d.X1), hole['z'] + .3), (F_(d.W + 5), hole['z'] - .2), (F_(d.W + 5), 0), (F_(vx[0] + 3), 0), c=ORANGE, w=2, dash=DASH)
    e.line((F_(h['drain'][0][0]), sv.drain_z(h, 0)), (F_(182), sv.drain_z(h, 0) - .3), c=BLUE, w=1.6, dash=DASH)
    e.lead((F_(284), zl), (F_(276), 78), 'line set in the wall,\nover the panel', c=ORANGE)
    e.lead((F_(d.X1 + 3), hole['z']), (F_(336), 50), 'sleeve, in an open\ncell, a course under\nthe tie beam', c=ORANGE)
    e.lead((F_(184), sv.drain_z(h, 0) - .2), (F_(176), 70), 'condensate,\nin the wall', c=BLUE)
    e.lead((F_(vx[0] + 2), 8), (F_(330), 20), 'ODU-2 on a 3" pad, strapped (wind)')
    e.dim((F_(188), 0), (F_(188), lo), 0, at=.5)
    e.done()
    sh.head(712, y, 'HP-2 AND ITS OUTDOOR UNIT, LOOKING S', '1/4" = 1\'-0"; wall E cut')
    y += 260
    sh.notes(712, y, 418, 1125 - y, [
        ('CONTROLLERS T1, T2, T3', ['One wireless, programmable controller for each, on a bracket 4\'-0" AFF, out of the sun and of the head\'s air (G-002).']),
        ('LOADS FOR MANUAL J', ['Two people sleep here; up to 6 share a meal in the late afternoon. The open bay in the kitchen (G-003): allow 2,500 BTU/h. Induction range, hood 400 cfm, vented dryer. ERV 40 cfm, 100 on boost. 7,000 cu ft in the whole house, with the vault.'.replace('7,000', f'{round(m.VOLUME, -2):,.0f}')]),
        ('SIZE', [f"W x D x H; larger ones may not fit. HP-1, HP-3: {size('FX')}, {fin(d.HEAD['FX']['over'])} clear over them. HP-2: {size('JX')}, {fin(d.HEAD['JX']['over'], 16)} clear. Outdoor units {fin(d.ODU['w'])} x {fin(d.ODU['d'])} x {fin(d.ODU['h']['FX'])}; ODU-2 only {fin(d.ODU['h']['JX'])} high. Round an ODU: 24\" in front, {fin(d.ODU['side'])} at its valves, 4\" behind and at the other end; drawn {fin(d.ODU['gap'])} off the finish."]),
        ('OUTDOOR UNITS', [f'AT LEAST 10 FT FROM THE DRYER HOOD DV, whose lint clogs a coil: so ODU-1 and ODU-3 stand at wall S. None in front of a window or a disconnect. ODU-2 ends 4" S of the view window, its top {fin(24 - (-d.FF_GRADE + d.ODU["pad"] + O))} under the sill.']),
        ('SMALL ROOMS', ['Their models must run down to about 1,700 BTU/h: a stronger one leaves the air damp.']),
        ('FASTEN', ['Before the plywood: 2x12 blocking, flat, between the studs behind each head, its middle 7\'-10" AFF. Inside the wall, lines and pipe pass over the headers; steel plates where a screw could reach them. Line sets: 2-1/2" holes in mid-stud, a plate on both faces.'])])
    sh.notes(100, 866, 550, 250, [
        ('WHERE THE AIR GOES', ['HP-1 blows N along the free side of the bed, not at the pillows. HP-2 hangs in the middle of the 28 ft room and swings its air both ways, to the kitchen and to the view. HP-3 hangs over the office door and blows S, toward the desk; its filter is reached from the free floor in front of the door. It stands near wall P-SIDE: set its installation position to "right" in the controller.', 'Laundry, baths: no head. Their air follows the exhaust (M-101).']),
        ('CONDENSATE', ['By gravity, no pump: 3/4" PVC in the stud walls, 1/4" per ft (HP-1: 1/8"), over the door headers. HP-2, HP-3: into the washer\'s standpipe, open end 1-1/2" over its rim. HP-1: into a wye on the tailpiece of the master bath sink, above its trap. Never straight into a drain or a vent (FBC-P 314.2.1.1).',
                        'At each head: a tee with a cap to flush the pipe, and a water switch that stops the unit if it backs up.'])])
    sh.north(560, 90)
    sh.bar(100, 1135, 48)


# ================================================================ M-103
@sheet('M-103', 'WATER HEATER', 'The nook behind wall P-WH', 'AS NOTED', index='Water heater: nook, panel, pan, pump', notes=[
    ('WATER HEATER', ['Plain electric, SUPPLIED BY THE OWNER, set by the contractor: 240 V, 30 A. Drawn as a usual 50 gal tank, 21" x 59": get its data sheet before the rough-in.']),
    ('ACCESS (M1305.1)', ['The panel is screwed on, never glued or caulked. The shelves (9) stand loose 1" in front of it, and the work table (7) is loose too: move them aside, and 30" x 30" of level floor are clear in front of the opening. The heater comes out through it. Fix neither to the wall or floor.']),
    ('PAN', [f'Metal or plastic, 24" across at least, on a level frame of treated 2x4s on edge, {fin(d.WH["stand"])} high: so its 1" drain falls to PAN, 3" over the floor and {fin(3 + d.FF_GRADE)} above grade. The pipe of the relief valve ends over the ground outside, through TP: 6" to 24" above grade, no thread at its end, never reduced (P2804.6.1).']),
    ('THE ROOM', ['Unfinished: bare block, no paint; the owner tests paint and limewash there. Lamp with a pull chain.']), KEEP])
def m103(sh):
    S = 16
    v = sh.view(80, 436, S, 0, 340)
    v.poly([(0, 340), (T, 340), (T, d.L + d.NOOK - T), (d.XN, d.L + d.NOOK - T), (d.XN, d.Y1), (72, d.Y1), (72, d.L), (d.NOOK, d.L), (d.NOOK, d.L + d.NOOK), (0, d.L + d.NOOK)], w=.8, fill=BLOCK_F)
    y = d.Y_WH
    v.box(d.X0, y - 2.25, 23, y + 2.25, w=.7, fill=WOOD_F)
    v.box(53.4, y - 2.25, d.XN, y + 2.25, w=.7, fill=WOOD_F)
    v.box(20, y - 2.9, 55.4, y - 2.35, w=1, fill=PLY_F)
    v.circle((42, 401), 10.5, w=1.2, fill='#ffffff')
    v.circle((42, 401), 12.8, w=.7, dash=DASH)
    v.text((42, 401), 'WH', 9, bold=True)
    b, t = d.FIX['PANTRY']['box'], d.FIX['TBL']['box']
    v.box(*b, w=.9)
    v.text((21, (b[1] + b[3]) / 2), 'shelves (9)\n48" x 18", loose', 8, align='center', d=(14, 0))
    v.box(t[0], 340, t[2], t[3], w=.9)
    v.text((20, 346), 'work table (7), loose', 8)
    v.box(25.9, d.Y_WH - 2.4 - 30, 55.9, d.Y_WH - 2.4, c=PURPLE, w=.9, dash=DOT)
    v.text((45.5, 349), '30" x 30" clear\nonce both are\nmoved', 8, PURPLE)
    v.dim((40, t[3]), (40, b[1]), 0, '2"', d=(12, 0))
    v.line((32, 408), (T - 12, 412), c=TEAL, w=1.6)
    v.line((33, 396), (T - 12, 396), c=ORANGE, w=1.6)
    v.text((-6, 412), 'PAN', 8, TEAL, True, d=(-14, 0))
    v.text((-6, 396), 'TP', 8, ORANGE, True, d=(-14, 0))
    v.text((-6, 404), 'BIB-2', 8, BLUE, True, d=(-18, 0))
    v.line((36, 408), (20, 404), (T - 12, 404), c=BLUE, w=1.2)
    v.dim((23, y + 6), (53.4, y + 6), 0, '30-3/8" opening')
    v.dim((60, y + 2.25), (60, d.L + d.NOOK - T), 8)
    v.done()
    sh.head(30, 34, 'PLAN', '3/4" = 1\'-0"', no='1')
    # looking N at the panel, and with it off
    for ox, off, t, n in ((60, False, 'WALL P-WH FROM THE KITCHEN', '2'), (400, True, 'THE SAME, PANEL OFF', '3')):
        v = sh.view(ox, 1000, S, d.X0, 0)
        v.box(d.X0, 0, d.XN, d.CEILING, w=1.1)
        if not off:
            v.box(20, 1, 55.4, 80, w=1.1, fill=PLY_F)
            for z in (6, 28, 52, 75):
                for x in (22, 53.4):
                    v.dot((x, z), 1.6)
            v.text((37.7, 60), 'panel: one sheet\n1/2" plywood,\nabout 30 lb,\ntwo pulls', 8, halo=False)
            for x in (30, 45):
                v.box(x - 2, 40, x + 2, 41, w=.8, fill='#777777')
            b = d.FIX['PANTRY']['box']
            for z in (6, 24, 42, 60, 72):
                v.box(b[0], z, b[2], z + 1, w=.5, c='#888888', dash=DASH)
            v.text((14, 66), 'shelves,\ndashed', 8, '#666666')
            ax, az = d.WH['alarm']
            v.box(ax - 2, az - 1.6, ax + 2, az + 1.6, c=MAGENTA, w=1.2, fill='#ffffff')
            v.lead((ax, az + 1.6), (23, 92), 'water alarm', c=MAGENTA)
        else:
            q = d.WH['stand']                                         # the frame under the pan; behind the studs its drain
            v.line((29.2, q + .9), (d.X0, next(k['z'] for k in sv.HOLES if k['id'] == 'PAN')), c=TEAL, w=2.4)
            for a, b in ((d.X0, 9.1), (20, 21.5), (21.5, 23), (53.4, 54.9), (54.9, d.XN)):
                v.box(a, 1.5 if a < 53 else 0, b, d.CEILING - 1.5, w=.6, fill=WOOD_F)
            v.box(d.X0, d.CEILING - 1.5, d.XN, d.CEILING, w=.6, fill=WOOD_F)
            v.box(21.5, 78, 54.9, 81.5, w=.6, fill=WOOD_F)
            v.box(d.X0, 0, 23, 1.5, w=.6, fill=WOOD_F)
            v.box(30.5, 0, 52, q, w=.7, fill=WOOD_F)
            v.box(31.5, q + .3, 52.5, q + .3 + d.WH['h'], w=1.1, fill='#ffffff')
            v.box(29.2, q, 54.8 - 1.5, q + 2.6, w=.9, fill='#dddddd')
            v.text((42, 34), 'WH, 50 gal', 8.5, bold=True)
            for x, c in ((36, HOT_), (47, BLUE)):
                v.line((x, q + .3 + d.WH['h']), (x, d.CEILING), c=c, w=1.8)
            v.line((40.5, d.CEILING), (40.5, 70), (36, 70), c=ORANGE, w=1.4, dash=DASH)
            v.circle((40.5, 84), 2.6, w=1, fill='#ffffff')
            v.lead((40.5, 84), (64, 88), 'pump, check valve, its\ncontrol; plug: 30')
            v.lead((47, 70), (64, 74), 'stop, union, expansion\ntank on the cold', c=BLUE)
            v.lead((36, 66.5), (64, 60), 'stop, union on the hot', c=RED)
            v.lead((50, q + 1.3), (64, 12), f'pan on a frame of treated 2x4s,\n{fin(q)} high: its drain falls W to PAN', c=TEAL)
            v.lead((50, 20), (64, 26), "covers face the panel")
            ax, az = d.WH['alarm']
            v.line((ax, az), (17.6, az - 4), (17.6, q + 4), (31, q + 1.2), c=MAGENTA, w=1.1, dash=DASH)
            v.dot((31, q + 1.2), 2.4, MAGENTA, MAGENTA)
            v.text((15.2, 50), 'cable of the water alarm', 8, MAGENTA, ang=90)
            v.dim((d.X0 + 3.6, 0), (d.X0 + 3.6, 78), 0, "6'-6\"")
        v.done()
        sh.head(ox - 30, 485, t, '3/4" = 1\'-0"', no=n)
    sh.notes(420, 60, 700, 380, [
        ('WALL P-WH', ['2x4 studs, plywood on the kitchen side. The panel covers an opening 30-3/8" wide and 6\'-6" high, with no plate on the floor: slab and polish run through level. Screws 12" apart into the studs.']),
        ('WATER LINES', ['Hot, return and cold come over the ceiling from the S and down behind the panel. The heater\'s cold also feeds the hose bibb BIB-2. Heat traps on both nipples. Hot and return: 1" foam, cold 1/2" (P-101).']),
        ('ELECTRICAL', ['No switch at the heater: its breaker, 5-7 in the panel on P-MID, has a lock-off device that stays on it (NEC 422.31(B), 110.25). On wall W the cable box WHB, 5\'-0" AFF, from it flexible conduit to the heater; outlet 30, 4\'-0" AFF, for the pump. Both in open cells, wired from the attic (E-101).']),
        ('WATER ALARM', [f'Battery type, by the contractor. Its sensor lies in the pan, on a cable; the box with the siren hangs outside, on the W end of wall P-WH, {fi(d.WH["alarm"][1])} AFF: the battery can be changed with the panel on. Test it with a cup of water.']),
        ('RECIRCULATION PUMP', ['Bronze or stainless, ECM, with a built-in thermostat that stops it when hot water comes back; started only by the buttons BT1, BT2 (E-103).'])])


HOT_ = RED
