"""CMU wall model: chain-walk geometry + block-course layout.

All units are INCHES.  Plan axes: +x = plan east (right on the sheet),
+y = plan north (up on the sheet).  Origin is whatever design.START says
(by default the SW exterior block corner).

The exterior block face is walked CLOCKWISE as a chain of Line / Arc /
Corner elements (same idea as the F-series chain in floorplan/geometry.py):
each element starts where the previous one ended, tangency is automatic, and
up to two Line lengths may be left as SOLVE so the chain closes.  The
building interior is on the RIGHT of the walk direction, so a right turn is a
convex (outside) corner and a left turn is a concave (inside) corner.

Block layout rules (nominal 8" module, 8x8x16 and 8x8x8 units; actual
7-5/8" x 7-5/8" x 15-5/8" / 7-5/8" bodies with 3/8" joints, see _bodies):
  * Every straight CMU run is split into "pieces" by openings.
  * A piece is laid from its anchor end: a corner if it has one, else a jamb,
    else a CIP end (override with Line.anchor).
  * At a 90-degree block corner the run that ENDS at the corner is "through"
    in course 1 and the run that STARTS there is through in course 2. That
    gives the running-bond stagger automatically.
  * Pieces anchored at a jamb or CIP end start with a full block in course 1
    and a half block in course 2.
  * Where a piece meets cast-in-place concrete (an arc, or a Line with
    mat='CIP'), the CMU stops at the last whole 8" module and the remainder
    is poured with the CIP ("CIP fill").  Where a piece ends at a jamb or a
    corner, any remainder that is not a full or half block is a CUT block.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

SOLVE = None          # use as a Line length to have the closure solver find it
MOD = 8.0             # nominal block module (in)
FULL = 2 * MOD        # nominal 16" stretcher
JOINT = 0.375         # mortar joint; a unit's body is its module less one joint
TOL = 0.05            # in; tolerance for "on module"


# --------------------------------------------------------------------------
# Design element types (used by design.py)
# --------------------------------------------------------------------------
@dataclass
class Line:
    id: str
    length: float | None
    name: str = ''
    mat: str = 'CMU'              # 'CMU' or 'CIP'
    anchor: str | None = None     # force block layout from 'start' / 'end'
    note: str = ''
    change: str = ''              # non-empty => changed from the PDF


@dataclass
class Arc:
    id: str
    r: float                      # EXTERIOR-face radius
    sweep: float                  # degrees
    turn: str                     # 'R' (convex) or 'L' (concave)
    name: str = ''
    note: str = ''
    change: str = ''


@dataclass
class Corner:
    id: str
    turn: str                     # 'R' (convex) or 'L' (concave)
    angle: float = 90.0
    name: str = ''
    flip: bool = False            # reverse which run is through in course 1


@dataclass
class Opening:
    id: str
    run: str                      # Line id
    ref: str                      # 'start' | 'end' | 'center'
    offset: float                 # start/end: run end -> nearest jamb;
                                  # center: run middle -> opening center
    width: float                  # rough / masonry opening, nominal
    kind: str = 'window'          # window | door | round | penetration
    sill: float | None = None     # AFF
    head: float | None = None     # AFF
    label: str = ''
    note: str = ''
    change: str = ''
    # doors only.  hand is read standing OUTSIDE facing the wall (the usual
    # prehung-door convention): 'RH' = hinges on your right.  swing 'in' |
    # 'out'.  '' = unspecified (drawn LH inswing).  leaf = slab width.
    hand: str = ''
    swing: str = ''
    leaf: float | None = None
    # cast-in-place jamb pours INSIDE the masonry opening, at the (start-side,
    # end-side) jambs in run order.  width is the masonry (block-to-block)
    # opening the courses are laid to; the frame rough opening is
    # width - cast[0] - cast[1].
    cast: tuple = (0.0, 0.0)
    # poured-concrete piers OUTSIDE the masonry opening, (start-side,
    # end-side) widths in run order: block replaced by a CIP pier from the
    # floor to the head, continuous with that side's jamb pour.  The block
    # courses stop at the pier; lintels bear on its top.
    pier: tuple = (0.0, 0.0)
    # penetrations only: block course (1 = bottom) the round hole is centred
    # in; None = the top course, under the tie beam.  z: its centre AFF where that is in the beam
    course: int | None = None
    z: float | None = None
    # high window: RO height; the model sets head = top of the block under
    # the tie beam at this opening (the tie beam is its lintel) and
    # sill = head - high.  Above the plan cut: does not split the courses.
    high: float | None = None

    @property
    def ro(self) -> float:
        return self.width - self.cast[0] - self.cast[1]

    def hinge_end(self) -> str:
        """'start' | 'end': which jamb (in clockwise run order) gets the
        hinges.  Facing the wall from outside, your right hand points back
        toward the run's start (interior is right of the clockwise walk)."""
        return 'start' if self.hand == 'RH' else 'end'


@dataclass
class Partition:
    id: str
    pts: list                     # centerline polyline [(x, y), ...]
    t: float                      # thickness (in)
    doors: list = field(default_factory=list)   # [(s0, s1)] along polyline
    status: str = ''              # '' | 'changed' | 'removed' | 'question'
    note: str = ''
    panel: tuple = ()            # (s0, s1): framed opening closed by a removable panel on side R
    panel_h: float = 0.0         # its header's underside, AFF


@dataclass
class WallItem:
    """Something positioned along a wall run (equipment, counter, fixture)."""
    id: str
    run: str
    ref: str                      # 'start' | 'end'
    offset: float                 # along exterior face, from ref end
    length: float
    n0: float                     # inward distance from exterior face
    n1: float                     # (negative = outside the building)
    label: str = ''               # '\n' breaks lines (drawn smaller)
    note: str = ''
    change: str = ''
    lbl_at: tuple | None = None   # label (along from the item centre, inward)


@dataclass
class Room:
    name: str
    x: float
    y: float
    axis: float = 0.0             # heading (deg) of the room's 'width' axis,
                                  # for room dimensions; 0 = plan east
    dims: str = 'wd'              # room dimensions drawn: w = along axis,
                                  # d = across it ('' = none)
    d_at: float | None = None     # d line placed at this coordinate along
                                  # the room axis (plan x for axis 0)
                                  # instead of beside / through the label
    w_at: float | None = None     # w line likewise, at this coordinate
                                  # across the axis (plan y for axis 0)
    rot: bool = False             # label runs along the room axis


# --------------------------------------------------------------------------
# Small vector helpers
# --------------------------------------------------------------------------
def hvec(h):
    a = math.radians(h)
    return (math.cos(a), math.sin(a))


def add(p, q, k=1.0):
    return (p[0] + k * q[0], p[1] + k * q[1])


def right(u):
    """Right-hand normal of direction u = inward normal for the CW walk."""
    return (u[1], -u[0])


def rot(p, c, deg):
    a = math.radians(deg)
    dx, dy = p[0] - c[0], p[1] - c[1]
    return (c[0] + dx * math.cos(a) - dy * math.sin(a),
            c[1] + dx * math.sin(a) + dy * math.cos(a))


def fmt_in(x, denom=16):
    """Compact inches: 7 5/8" (block, footing, rough-opening sizes)."""
    n = round(x * denom)
    w, f = divmod(n, denom)
    if not f:
        return f'{w}"'
    g = math.gcd(f, denom)
    return (f'{w} ' if w else '') + f'{f // g}/{denom // g}"'


def fmt_fi(inches, denom=16):
    """Format inches as ft-in with fractions, e.g. 3'-10 1/16"."""
    v = round(abs(inches) * denom) / denom
    neg = inches < 0 and v > 0
    ft = int(v // 12)
    rem = v - ft * 12
    whole = int(rem)
    frac = round((rem - whole) * denom)
    if frac == denom:
        whole, frac = whole + 1, 0
    if whole == 12:
        ft, whole = ft + 1, 0
    s = f"{ft}'-{whole}"
    if frac:
        g = math.gcd(frac, denom)
        s += f" {frac // g}/{denom // g}"
    s += '"'
    return ('-' if neg else '') + s


# --------------------------------------------------------------------------
# Computed geometry
# --------------------------------------------------------------------------
@dataclass
class Unit:
    s0: float                     # module slot (nominal, joint included)
    s1: float
    kind: str                     # 'full' | 'half' | 'cut'
    b0: float = None              # the block itself (actual), slot less a joint
    b1: float = None

    @property
    def length(self):
        return self.s1 - self.s0

    @property
    def body(self):
        return (self.s0 if self.b0 is None else self.b0,
                self.s1 if self.b1 is None else self.b1)


@dataclass
class Piece:
    s0: float
    s1: float
    k0: str                       # 'corner' | 'jamb' | 'cip'
    k1: str
    units: list
    cip: list                     # [(s0, s1)] CIP fill along this piece
    spread: float = 0.0           # corner-to-corner: total head-joint change


class Model:
    def __init__(self, design):
        self.d = design
        self.t = design.WALL_T
        # interior finish face of the block / CIP walls (skim coat)
        self.t_in = self.t + getattr(design, 'INT_SKIM', 0.0)
        self.chain = design.CHAIN
        self.by_id = {e.id: e for e in self.chain}
        self.lines = [e for e in self.chain if isinstance(e, Line)]
        self.openings = list(design.OPENINGS)
        self.items = list(getattr(design, 'WALL_ITEMS', []))
        self.warnings = []
        self._check()
        self.lengths = self._solve()
        self.geo = self._walk(self.lengths)
        self._neighbors()
        self.op_s = {o.id: self._opening_span(o) for o in self.openings}
        # frame rough opening along the run (inside any jamb pours)
        self.ro_s = {o.id: (s0 + o.cast[0], s1 - o.cast[1])
                     for o in self.openings for s0, s1 in [self.op_s[o.id]]}
        # poured concrete at each opening, along the run: pier + jamb pour
        self.cip_s = {o.id: [(a, b) for a, b in
                             ((s0 - o.pier[0], s0 + o.cast[0]),
                              (s1 - o.cast[1], s1 + o.pier[1])) if b - a > TOL]
                      for o in self.openings for s0, s1 in [self.op_s[o.id]]}
        if hasattr(design, 'ROOF_SLOPE'):
            self.openings = [self._place_high(o) if o.high else o
                             for o in self.openings]
        self.layout = {c: {ln.id: self._layout_run(ln, c)
                           for ln in self.lines if ln.mat == 'CMU'}
                       for c in (1, 2)}
        # upper courses: above the lintels the bond runs on uninterrupted,
        # split only by the square high windows (in their courses)
        self.layout_high = {c: {ln.id: self._layout_run(ln, c, self._splits_high)
                                for ln in self.lines if ln.mat == 'CMU'}
                            for c in (1, 2)}
        self._course_cache = {}
        self._check_high()
        self.lintels = self._lintels()
        # actual masonry openings (block jambs carry no joint into the
        # opening: nominal + 3/8"); poured jambs / piers keep the formed size
        self.mo_s = {o.id: self._mo_span(o) for o in self.openings}
        self.ro_s = {o.id: (a + o.cast[0], b - o.cast[1])
                     for o in self.openings for a, b in [self.mo_s[o.id]]}

    # ----- vertical: roof plane, tie beam, block tops --------------------
    def tie_top(self, p) -> float:
        """Top of the CIP tie beam (= roof bearing plane) at plan point p:
        S_WALL_CMU + S_WALL_TIE at the S wall's exterior block face, rising
        ROOF_SLOPE toward plan north (+y)."""
        d = self.d
        y_s = self.geo['S']['p0'][1]
        beam = getattr(d, 'S_WALL_TIE', d.TIE_MIN)
        return d.S_WALL_CMU + beam + d.ROOF_SLOPE * (p[1] - y_s)

    def cmu_top(self, lid, s, drops=True) -> float:
        """Top of the block at s along run lid: the highest whole course
        that leaves >= TIE_MIN of tie beam over the whole 8" module cell
        containing s (cells counted from the run start), so the block steps
        at module joints; lower where design.BEAM_DROPS says so (unless not drops)."""
        L = self.geo[lid]['L']
        i = min(int(math.floor(s / MOD + 1e-9)), max(int(math.ceil(L / MOD)) - 1, 0))
        a, b = max(i * MOD, 0.0), min((i + 1) * MOD, L)
        lim = min(self.tie_top(self.pt(lid, a)), self.tie_top(self.pt(lid, b)))
        z = math.floor((lim - self.d.TIE_MIN) / MOD + 1e-9) * MOD
        for s0, s1, z1 in (getattr(self.d, 'BEAM_DROPS', {}).get(lid, ()) if drops else ()):
            if s0 <= i * MOD < s1:
                z = min(z, z1)
        return z

    @staticmethod
    def _splits_low(o):
        return o.kind not in ('penetration', 'round') and not o.high

    @staticmethod
    def _splits_high(o):
        return bool(o.high) and o.kind not in ('penetration', 'round')

    def course_pieces(self, lid, z0):
        """Block layout of the course whose bottom is at z0 on run lid
        (courses from FF; odd courses follow bond 1, even bond 2), split
        only by the openings (incl. their lintel course) that the course
        passes through; below a sill and above a lintel the bond runs on."""
        c = 1 if int(round(z0 / MOD)) % 2 == 0 else 2
        ids = []
        for o in self.openings:
            if o.run != lid or o.kind in ('penetration', 'round') or o.head is None:
                continue
            top = o.head + (self.d.LINTEL_H if self.has_lintel(o) else 0)
            if (o.sill or 0.0) - TOL <= z0 < top - TOL:
                ids.append(o.id)
        key = (lid, c, tuple(sorted(ids)))
        if key not in self._course_cache:
            ln = self.by_id[lid]
            self._course_cache[key] = self._layout_run(
                ln, c, lambda o: o.id in ids)
        return self._course_cache[key]

    def _check_high(self):
        """Square high windows must sit on the block module: no cut block
        at their jambs in either bond."""
        for o in self.openings:
            if not self._splits_high(o):
                continue
            j0, j1 = self.op_s[o.id]
            for c in (1, 2):
                for pc in self.layout_high[c][o.run]:
                    if not (abs(pc.s1 - j0) < TOL or abs(pc.s0 - j1) < TOL):
                        continue
                    if any(u.kind == 'cut' for u in pc.units) or pc.cip:
                        self.warnings.append(
                            f'{o.id}: jamb off the 8" block module on {o.run} '
                            f'(course {c})')

    def _place_high(self, o):
        j0, j1 = self.op_s[o.id]
        cells = [j0 + 0.01] + [k * MOD + 0.01 for k in range(int(j0 // MOD) + 1,
                                                              int(math.ceil(j1 / MOD)))]
        head = min(self.cmu_top(o.run, s) for s in cells)
        return replace(o, head=head, sill=head - o.high)

    def tie_clearance(self, lid, s0, s1, top):
        """min over [s0, s1] of (tie_top - TIE_MIN) - top: room left under
        a TIE_MIN-deep tie beam above something whose top is at `top`."""
        return min(self.tie_top(self.pt(lid, s)) - self.d.TIE_MIN - top
                   for s in (s0, s1))

    # ----- lintels ----------------------------------------------------
    def beam_lintel(self, o) -> bool:
        """Head formed by the CIP tie beam dropping to it (design.TIE_LINTEL)."""
        return (o.id in getattr(self.d, 'TIE_LINTEL', ()) and o.head is not None
                and not o.high)

    def has_lintel(self, o) -> bool:
        """Precast lintel over o."""
        return (o.kind in ('window', 'door') and o.head is not None
                and not o.high and not self.beam_lintel(o)
                and self.by_id[o.run].mat == 'CMU'
                and hasattr(self.d, 'LINTEL_NOTCH'))

    def notch(self, o) -> float:
        """Lintel underside recess over opening o (0 = flush / no lintel)."""
        if not self.has_lintel(o):
            return 0.0
        kinds = getattr(self.d, 'LINTEL_NOTCH_KINDS', ('window', 'door'))
        return self.d.LINTEL_NOTCH if o.kind in kinds else 0.0

    def frame_head(self, o):
        """Frame (rough-opening) head AFF: lintel bearing + underside notch."""
        if o.head is None:
            return None
        return o.head + self.notch(o)

    def _lintels(self):
        """Precast lintels; also sets self.beam_lintels (heads formed by the
        tie beam).  Both share one L# sequence in run order."""
        self.beam_lintels = []
        if not hasattr(self.d, 'LINTEL_NOTCH'):
            return []
        B = self.d.LINTEL_BEARING
        out = []
        n = 0
        for ln in self.lines:
            ops = sorted((self.op_s[o.id], o) for o in self.openings
                         if o.run == ln.id and (self.has_lintel(o)
                                                 or self.beam_lintel(o)))
            groups = []
            for (j0, j1), o in ops:
                if groups and j0 - groups[-1][-1][0][1] < 2 * B - TOL:
                    groups[-1].append(((j0, j1), o))
                else:
                    groups.append([((j0, j1), o)])
            L = self.geo[ln.id]['L']
            (k0, *_), (k1, *_) = self.ends[ln.id]
            for g in groups:
                j0, j1 = g[0][0][0], g[-1][0][1]
                n += 1
                beam = [o for _, o in g if self.beam_lintel(o)]
                if beam:
                    if len(beam) < len(g):
                        self.warnings.append(
                            f'{"+".join(o.id for _, o in g)}: tie-beam head and '
                            'precast lintel closer than two bearings')
                    head = max(o.head for o in beam)
                    dep = [self.tie_top(self.pt(ln.id, s)) - head for s in (j0, j1)]
                    bl = dict(id=f'L{n}', run=ln.id, over=[o.id for o in beam],
                              s0=j0, s1=j1, bottom=head, depth=(min(dep), max(dep)),
                              short=max(0.0, self.d.TIE_MIN - min(dep)))
                    # 1/64" tolerance: well under the 1/16" the drawings resolve
                    if bl['short'] > 1 / 64:
                        self.warnings.append(
                            f'{bl["id"]} ({"+".join(bl["over"])}): tie beam over the '
                            f'head is {min(dep):.2f}" deep at its shallow jamb, '
                            f'{bl["short"]:.2f}" under the {self.d.TIE_MIN:g}" minimum')
                    self.beam_lintels.append(bl)
                    continue
                heads = {o.head for _, o in g}
                if len(heads) > 1:
                    self.warnings.append(
                        f'lintel over {"+".join(o.id for _, o in g)}: heads '
                        f'differ {sorted(heads)}; one lintel needs one head')
                s0, s1 = j0 - B, j1 + B
                notes = []
                if len(g) > 1:
                    notes.append('one lintel: pier between openings < '
                                 f'{2 * B:g}"')
                for end, s, lim, k in (('start', s0, 0.0, k0), ('end', s1, L, k1)):
                    past = (lim - s) if end == 'start' else (s - lim)
                    if past > TOL:
                        what = 'CIP curve' if k in ('tan', 'cip') else 'corner'
                        notes.append(f'{end} bearing runs {past:g}" onto the {what}')
                out.append(dict(
                    id=f'L{n}', run=ln.id,
                    over=[o.id for _, o in g], s0=s0, s1=s1, length=s1 - s0,
                    bearing=(j0 - s0, s1 - j1),
                    # notch spans the full block (masonry) opening between
                    # equal bearings; a jamb pour fills up into it
                    notches=[self.op_s[o.id] for _, o in g if self.notch(o) > 0],
                    spans=[sp for sp, _ in g],
                    notch=max(self.notch(o) for _, o in g),
                    bottom=max(heads),
                    frame_head=max(heads) + max(self.notch(o) for _, o in g),
                    tie_clear=(self.tie_clearance(ln.id, s0, s1,
                                                  max(heads) + self.d.LINTEL_H)
                               if hasattr(self.d, 'ROOF_SLOPE') else None),
                    notes=notes))
        return out

    # ----- chain walk -------------------------------------------------
    def _check(self):
        ids = [e.id for e in self.chain]
        dup = {i for i in ids if ids.count(i) > 1}
        if dup:
            raise ValueError(f'duplicate chain ids: {sorted(dup)}')
        turn = 0.0
        for e in self.chain:
            if isinstance(e, Arc):
                turn += -e.sweep if e.turn == 'R' else e.sweep
            elif isinstance(e, Corner):
                turn += -e.angle if e.turn == 'R' else e.angle
        if abs(turn + 360) > 1e-6:
            raise ValueError(f'chain turns total {turn:.4f} deg; a closed '
                             f'clockwise outline must total -360')
        for o in self.openings:
            if not isinstance(self.by_id.get(o.run), Line):
                raise ValueError(f'opening {o.id}: run {o.run!r} is not a Line')

    def _walk(self, lengths):
        s = self.d.START
        p, h = (s['x'], s['y']), s['heading']
        geo = {}
        for e in self.chain:
            if isinstance(e, Line):
                u = hvec(h)
                L = lengths[e.id]
                p1 = add(p, u, L)
                geo[e.id] = dict(p0=p, p1=p1, h=h, u=u, n=right(u), L=L)
                p = p1
            elif isinstance(e, Arc):
                u = hvec(h)
                nr = right(u)
                sgn = 1 if e.turn == 'R' else -1
                c = add(p, nr, sgn * e.r)
                p1 = rot(p, c, -sgn * e.sweep)
                rin = e.r - self.t if e.turn == 'R' else e.r + self.t
                geo[e.id] = dict(p0=p, p1=p1, c=c, h0=h,
                                 h1=h - sgn * e.sweep, r=e.r, rin=rin)
                h -= sgn * e.sweep
                p = p1
            else:
                sgn = 1 if e.turn == 'R' else -1
                geo[e.id] = dict(p=p, h0=h, h1=h - sgn * e.angle)
                h -= sgn * e.angle
        geo['_end'] = p
        return geo

    def _solve(self):
        lengths = {ln.id: (ln.length or 0.0) for ln in self.lines}
        free = [ln for ln in self.lines if ln.length is SOLVE]
        if not free:
            return lengths
        if len(free) != 2:
            raise ValueError('exactly 0 or 2 Line lengths may be SOLVE')
        g = self._walk(lengths)
        s = self.d.START
        gap = (s['x'] - g['_end'][0], s['y'] - g['_end'][1])
        u1, u2 = g[free[0].id]['u'], g[free[1].id]['u']
        det = u1[0] * u2[1] - u1[1] * u2[0]
        if abs(det) < 1e-9:
            raise ValueError('the two SOLVE lines are parallel')
        L1 = (gap[0] * u2[1] - gap[1] * u2[0]) / det
        L2 = (u1[0] * gap[1] - u1[1] * gap[0]) / det
        lengths[free[0].id], lengths[free[1].id] = L1, L2
        for ln, L in ((free[0], L1), (free[1], L2)):
            if L <= 0:
                raise ValueError(f'solved length of {ln.id} is {L:.3f} (<= 0)')
        return lengths

    def closure_error(self):
        s = self.d.START
        e = self.geo['_end']
        return math.hypot(e[0] - s['x'], e[1] - s['y'])

    def _neighbors(self):
        """For each Line, what is at its start and end: a corner or a tangent arc."""
        n = len(self.chain)
        self.ends = {}
        self.end_flip = {}
        for i, e in enumerate(self.chain):
            if not isinstance(e, Line):
                continue
            prev, nxt = self.chain[i - 1], self.chain[(i + 1) % n]
            self.ends[e.id] = (self._end_kind(prev), self._end_kind(nxt))
            self.end_flip[e.id] = tuple(isinstance(c, Corner) and c.flip
                                        for c in (prev, nxt))

    @staticmethod
    def _end_kind(e):
        if isinstance(e, Corner):
            return ('corner', e.turn, e.angle)
        if isinstance(e, Arc):
            return ('tan', None, 0.0)
        # two Lines in a row: a straight continuation (e.g. a CMU/CIP split)
        return ('cip' if e.mat == 'CIP' else 'join', None, 0.0)

    # ----- coordinates along a line -----------------------------------
    def face_s(self, lid, n):
        """Start/end s of the face at inward offset n along Line lid."""
        g = self.geo[lid]
        (k0, t0, a0), (k1, t1, a1) = self.ends[lid]
        s0 = s1 = 0.0
        if k0 == 'corner':
            s0 = n * math.tan(math.radians(a0) / 2) * (1 if t0 == 'R' else -1)
        if k1 == 'corner':
            s1 = -n * math.tan(math.radians(a1) / 2) * (1 if t1 == 'R' else -1)
        return s0, g['L'] + s1

    def pt(self, lid, s, n=0.0):
        g = self.geo[lid]
        return add(add(g['p0'], g['u'], s), g['n'], n)

    def _opening_span(self, o):
        L = self.geo[o.run]['L']
        if o.ref == 'start':
            return (o.offset, o.offset + o.width)
        if o.ref == 'end':
            return (L - o.offset - o.width, L - o.offset)
        if o.ref == 'center':
            c = L / 2 + o.offset
            return (c - o.width / 2, c + o.width / 2)
        raise ValueError(f'opening {o.id}: bad ref {o.ref!r}')

    def pen_z(self, o):
        """Centre height (AFF) of a penetration: mid-height of its course, or its own z."""
        if o.z is not None:
            return o.z
        if o.course is not None:
            return (o.course - 0.5) * 8.0
        s0, s1 = self.op_s[o.id]
        return self.cmu_top(o.run, (s0 + s1) / 2) - 4.0

    def item_span(self, it):
        L = self.geo[it.run]['L']
        if it.ref == 'start':
            return (it.offset, it.offset + it.length)
        return (L - it.offset - it.length, L - it.offset)

    # ----- block layout -----------------------------------------------
    def _through(self, end, course, flip=False):
        # run ENDING at a corner is through in course 1; STARTING run in
        # course 2 -- reversed at a Corner(flip=True)
        return ((end == 'end') == (course == 1)) != bool(flip)

    def _layout_run(self, ln, course, splits=None):
        t = MOD                    # slot grid: a corner block's module is 8"
        L = self.geo[ln.id]['L']
        (k0, t0, a0), (k1, t1, a1) = self.ends[ln.id]
        # body extent of this course
        kinds = []
        lim = []
        for end, (k, tr, ang) in (('start', (k0, t0, a0)), ('end', (k1, t1, a1))):
            if k == 'corner':
                if abs(ang - 90) > 1e-6:
                    self.warnings.append(f'{ln.id}: {ang} deg corner; block '
                                         f'layout assumes 90 deg corners')
                base = 0.0 if tr == 'R' else (-t if end == 'start' else t)
                if end == 'end':
                    base += L
                through = self._through(
                    end, course, self.end_flip[ln.id][0 if end == 'start' else 1])
                if not through:
                    base += t if end == 'start' else -t
                lim.append(base)
                kinds.append('corner')
            elif k in ('tan', 'cip'):
                lim.append(0.0 if end == 'start' else L)
                kinds.append('cip')
            else:                                   # 'join' to another CMU line
                lim.append(0.0 if end == 'start' else L)
                kinds.append('jamb')
        splits = splits or self._splits_low
        spans = sorted(((self.op_s[o.id][0] - o.pier[0],
                         self.op_s[o.id][1] + o.pier[1]), o) for o in self.openings
                       if o.run == ln.id and splits(o))
        bounds = [(lim[0], kinds[0])]
        for (j0, j1), o in spans:
            if j0 < -TOL or j1 > L + TOL:
                self.warnings.append(f'{o.id}: opening runs past the ends of {ln.id}')
            bounds.append((j0, 'jamb'))
            bounds.append((j1, 'jamb'))
        bounds.append((lim[1], kinds[1]))
        pieces = []
        for i in range(0, len(bounds), 2):
            (s0, ka), (s1, kb) = bounds[i], bounds[i + 1]
            if s1 - s0 < TOL:
                continue
            pieces.append(self._layout_piece(ln, s0, s1, ka, kb, course,
                                             split=len(bounds) > 2))
        return pieces

    def _bond_joints(self, ln, course):
        """Block ends of the course laid unbroken by any opening: the running
        bond that jamb-anchored pieces continue."""
        cache = self.__dict__.setdefault('_bond_cache', {})
        key = (ln.id, course)
        if key not in cache:
            cache[key] = [e for pc in self._layout_run(ln, course, lambda o: False)
                          for u in pc.units for e in (u.s0, u.s1)]
        return cache[key]

    def _layout_piece(self, ln, s0, s1, ka, kb, course, split=False):
        rank = {'corner': 0, 'jamb': 1, 'cip': 2}
        if ln.anchor and ka != 'corner' and kb != 'corner':
            from_start = ln.anchor == 'start'
        else:
            from_start = rank[ka] <= rank[kb]
        anchor_kind = ka if from_start else kb
        far_kind = kb if from_start else ka
        length = s1 - s0
        # corner-to-corner run set off the 8" module by up to one joint (Dec 20:
        # S - 3/8", NT + 3/8"): lay the nominal module count, then let the
        # corner faces take the difference so every head joint is 3/8"
        dev = 0.0
        if ka == 'corner' and kb == 'corner' and not split:
            nom = round(length / MOD) * MOD
            if TOL < abs(length - nom) <= JOINT + TOL:
                dev = length - nom
                length = nom
        if far_kind == 'cip':
            cmu = math.floor((length + TOL) / MOD) * MOD
        else:
            cmu = length
        half_first = anchor_kind != 'corner' and course == 2
        if split:
            # a piece cut off by an opening carries the wall's running bond
            # through the opening band: its first block (from the anchor)
            # ends where this course, laid unbroken, has its next joint
            a = s0 if from_start else s1
            ref = self._bond_joints(ln, course)
            ahead = [abs(j - a) for j in ref
                     if (j - a > TOL if from_start else a - j > TOL)]
            if ahead:
                d = min(ahead)
                if abs(d - FULL) < TOL:
                    half_first = False
                elif abs(d - MOD) < TOL:
                    half_first = True
        sizes = []
        rem = cmu
        first = True
        while rem > TOL:
            want = MOD if (first and half_first) else FULL
            u = min(want, rem)
            sizes.append(u)
            rem -= u
            first = False
        units = []
        pos = 0.0
        n0 = s0 if from_start else s1 - length       # nominal start
        for u in sizes:
            kind = ('full' if abs(u - FULL) < TOL else
                    'half' if abs(u - MOD) < TOL else 'cut')
            if from_start:
                units.append(Unit(n0 + pos, n0 + pos + u, kind))
            else:
                units.append(Unit(s1 - pos - u, s1 - pos, kind))
            pos += u
        cip = []
        if cmu < length - TOL:
            cip = [(s0 + cmu, s1)] if from_start else [(s0, s1 - cmu)]
        spread = self._bodies(ln, units, s0, s1, ka, kb, from_start, dev=dev)
        if dev:                     # slots onto the real run: joint centres
            us = sorted(units, key=lambda u: u.s0)
            for a, b in zip(us, us[1:]):
                a.s1 = b.s0 = (a.b1 + b.b0) / 2
            us[0].s0, us[-1].s1 = s0, s1
        return Piece(s0, s1, ka, kb, units, cip, spread)

    def _corner_turn(self, ln, end):
        return self.ends[ln.id][0 if end == 'start' else 1][1]

    def _bodies(self, ln, units, s0, s1, ka, kb, from_start, dev=0.0):
        """Actual block extents (b0, b1) in each slot: the modular convention,
        joints centred on the 8" grid, so a block-jambed masonry opening is
        nominal + 3/8" and a block pier nominal - 3/8".  A corner face is
        exact: a convex corner's block flush with the exterior face; at a
        concave corner the through block flush with the other wall's inside
        face, the stopping block one joint short of it.  That +/-3/16" is
        spread over the piece's head joints toward a jamb or the other
        corner; toward a pour the blocks just shift and the pour takes it.
        Returns the total head-joint change: +3/8" convex-convex, -3/8"
        concave-concave, else 0; dev (a corner run off the module, its slots
        laid nominal from s0 or s1) moves the far corner face by dev, so
        S - 3/8" and NT + 3/8" come out 0."""
        J = JOINT
        if not units:
            return 0.0
        for u in units:
            u.b0, u.b1 = u.s0 + J / 2, u.s1 - J / 2
        us = sorted(units, key=lambda u: u.s0)
        d0 = d1 = 0.0
        if ka == 'corner':
            d0 = (J / 2) if self._corner_turn(ln, 'start') == 'L' else -J / 2
        if kb == 'corner':
            d1 = (-J / 2) if self._corner_turn(ln, 'end') == 'L' else J / 2
        if from_start:
            d1 += dev
        else:
            d0 -= dev
        n = len(us)
        if 'cip' in (ka, kb):                      # the pour takes the shift
            n = 1
        if n == 1:
            k = d0 if ka == 'corner' else d1
            for u in us[1:]:
                u.b0, u.b1 = u.b0 + k, u.b1 + k
            us[0].b0, us[0].b1 = us[0].b0 + k, us[0].b1 + k
            if ka == 'corner' and kb == 'corner':
                us[0].b1 += d1 - d0
        else:
            for i, u in enumerate(us):
                k = d0 + (d1 - d0) * i / (n - 1)
                u.b0, u.b1 = u.b0 + k, u.b1 + k
        return (d1 - d0) if (ka == 'corner' and kb == 'corner') else 0.0

    def _mo_span(self, o):
        """Actual masonry opening (s0, s1): the faces of the jamb blocks
        (bond 1, or the high-window layout), or the nominal face where the
        jamb is poured."""
        j0, j1 = self.op_s[o.id]
        if o.kind in ('penetration', 'round'):
            return (j0, j1)
        a, b = j0 - MOD, j1 + MOD
        for c in (1, 2):                    # the narrower of the two bonds
            for pc in (self.layout_high if o.high else self.layout)[c].get(o.run, []):
                if not pc.units:
                    continue
                if abs(pc.s1 - j0) < TOL:
                    a = max(a, max(u.body[1] for u in pc.units))
                if abs(pc.s0 - j1) < TOL:
                    b = min(b, min(u.body[0] for u in pc.units))
        if o.pier[0] > TOL or o.cast[0] > TOL or a < j0 - MOD + TOL:
            a = j0
        if o.pier[1] > TOL or o.cast[1] > TOL or b > j1 + MOD - TOL:
            b = j1
        return (a, b)

    # ----- summaries --------------------------------------------------
    def run_stats(self, lid, course):
        pcs = self.layout[course].get(lid, [])
        c = {'full': 0, 'half': 0, 'cut': 0}
        cut_len = []
        for p in pcs:
            for u in p.units:
                c[u.kind] += 1
                if u.kind == 'cut':
                    cut_len.append(u.length)
        cip = sum(b - a for p in pcs for a, b in p.cip)
        return c, cut_len, cip

    def outline_area(self, n):
        """Exact plan area (sq in) inside the outline offset n inward from
        the exterior block face (n < 0 = outside, e.g. -2 = stucco face).
        Chord polygon + circular segments for the arcs."""
        pts = []
        seg = 0.0
        for e in self.chain:
            if isinstance(e, Line):
                s0, s1 = self.face_s(e.id, n)
                pts += [self.pt(e.id, s0, n), self.pt(e.id, s1, n)]
            elif isinstance(e, Arc):
                g = self.geo[e.id]
                rn = e.r - n if e.turn == 'R' else e.r + n
                if rn <= 0:
                    raise ValueError(f'{e.id}: offset {n} collapses the arc')
                for p in (g['p0'], g['p1']):
                    k = rn / e.r
                    pts.append((g['c'][0] + (p[0] - g['c'][0]) * k,
                                g['c'][1] + (p[1] - g['c'][1]) * k))
                th = math.radians(e.sweep)
                # convex arcs bulge outward (add), concave ones cut in (subtract)
                seg += (1 if e.turn == 'R' else -1) * rn * rn / 2 * (th - math.sin(th))
        a = 0.0
        for (x0, y0), (x1, y1) in zip(pts, pts[1:] + pts[:1]):
            a += x0 * y1 - x1 * y0
        return abs(a) / 2 + seg

    def face_line(self, ref, n=0.0):
        """(point, direction) of a wall face line at inward offset n.

        ref = a Line id (its face, extended both ways), or 'ARC@h': the line
        tangent to arc ARC where the walk heading is h degrees (e.g. 'A1@0'
        is the tangent across the top of a bulb walked clockwise).
        """
        if '@' in ref:
            aid, h = ref.split('@')
            e, g, u = self.by_id[aid], self.geo[aid], hvec(float(h))
            if e.turn == 'R':
                return add(g['c'], right(u), -(e.r - n)), u
            return add(g['c'], right(u), e.r + n), u
        return self.pt(ref, 0.0, n), self.geo[ref]['u']

    def wall_intersection(self, ref_a, ref_b, n=0.0):
        """Intersection of two extended wall face lines at inward offset n."""
        (p, u), (q, v) = self.face_line(ref_a, n), self.face_line(ref_b, n)
        det = u[0] * v[1] - u[1] * v[0]
        if abs(det) < 1e-9:
            raise ValueError(f'{ref_a} and {ref_b} are parallel')
        t = ((q[0] - p[0]) * v[1] - (q[1] - p[1]) * v[0]) / det
        return add(p, u, t)

    def key_points(self):
        """Exterior-face key points for stake-out: corners, tangent points, arc centers."""
        pts = []
        n = len(self.chain)
        for i, e in enumerate(self.chain):
            g = self.geo[e.id]
            prev = self.chain[i - 1]
            if isinstance(e, Corner):
                pts.append((e.id, e.name or ('outside corner' if e.turn == 'R'
                                             else 'inside corner'), g['p'], None))
            elif isinstance(e, Arc):
                if not isinstance(prev, Arc):
                    pts.append((f'T:{prev.id}/{e.id}', 'tangent point', g['p0'], None))
                else:
                    pts.append((f'T:{prev.id}/{e.id}', 'arc-arc tangent', g['p0'], None))
                pts.append((f'C:{e.id}', f'arc center, R={fmt_fi(e.r)} ext.',
                            g['c'], e.r))
                nxt = self.chain[(i + 1) % n]
                if isinstance(nxt, Line):
                    pts.append((f'T:{e.id}/{nxt.id}', 'tangent point', g['p1'], None))
            elif isinstance(e, Line) and isinstance(prev, Line):
                pts.append((f'J:{prev.id}/{e.id}', 'line joint', g['p0'], None))
        return pts
