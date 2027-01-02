"""Daily water balance of shallow ground water in sand. Many parameter sets run side by side (numpy, one column each).

Three stores, all in inches of water:
  D  the room left between the water table and the ground: what it would take to fill the soil to the top.
     Depth z follows from D through the soil's retention curve, so the same inch of rain lifts high water more.
  M  dryness of the root zone: rain fills this first
  U  water on its way down: reaches the water table over a few days
Water leaves by evaporation (fading with depth) and by drainage to lower ground (faster when high, zero at a base level).
"""
import numpy as np

# name: (low, high, log scale?)   the range searched
PARAMS = {
    'pore': (0.12, 0.35, 0),      # drainable pore space of the sand
    'fringe': (3.0, 16.0, 0),     # inches above the water table that stay nearly full
    'shape': (0.5, 4.0, 1),       # how quickly the sand above that drains (Brooks-Corey lambda)
    'pore2': (0.05, 0.25, 0),     # the same as 'pore', in the finer layer below
    'layer': (45.0, 110.0, 0),    # depth of the finer layer
    'catch': (0.02, 0.25, 0),     # rain per day that wets leaves and never arrives
    'root': (0.4, 6.0, 1),        # the most the root zone can dry out
    'lag': (0.3, 5.0, 1),         # days for the water to come down
    'crop': (0.55, 1.15, 0),      # evaporation of this ground cover against the reference
    'reach': (20.0, 120.0, 1),    # depth at which roots and capillary rise give half of it
    'drain36': (0.002, 0.25, 1),  # drainage with the water at 36", inches of water per day
    'base': (38.0, 200.0, 1),     # depth at which drainage stops
    'power': (1.0, 4.0, 0),       # how strongly drainage grows with height
    'damp': (0.03, 0.5, 1),       # smallest share of 'pore' that takes water, just above the water table (hollows count too)
    'brim': (0.0, 16.0, 0),       # above this depth water also leaves sideways, fast, through the topsoil and hollows
    'gauge': (0.85, 1.2, 0),      # rain here against rain at the gauge
}
NAMES = list(PARAMS)
LO, HI, LOG = (np.array([PARAMS[n][i] for n in NAMES], float) for i in range(3))
LOG = LOG > 0
BRIM_RATE = 0.5                   # share of the water above 'brim' that leaves in a day
ZMAX, NU = 400.0, 400


def to_params(u):
    """Unit cube (n, len(NAMES)) to physical values."""
    lo, hi = (np.where(LOG, np.log(np.maximum(v, 1e-9)), v) for v in (LO, HI))
    x = lo + np.clip(u, 0, 1) * (hi - lo)
    return np.where(LOG, np.exp(x), x)


def _room(h, hb, lam, damp):
    """Integral of (1 - saturation) from the water table up to h, per unit of pore space."""
    lam = np.where(np.abs(lam - 1) < 1e-3, 1.001, lam)
    r = np.maximum(h, hb) / hb
    return np.where(h > 0, damp * h + (1 - damp) * np.where(h > hb, h - hb - hb / (1 - lam) * (r ** (1 - lam) - 1), 0), 0)


def storage(z, p):
    """Room D (inches of water) above a water table z inches down. p: dict of columns."""
    below = np.maximum(z - p['layer'], 0)
    a, b = (p['fringe'], p['shape'], p['damp']), (2 * p['fringe'], p['shape'], p['damp'])
    return p['pore'] * (_room(z, *a) - _room(below, *a)) + p['pore2'] * _room(below, *b)


class Soil:
    """Lookup table z(D) for every column, even in sqrt(D)."""

    def __init__(self, p):
        zg = np.concatenate([np.linspace(0, 20, 81), np.linspace(20.5, 150, 260), np.linspace(152, ZMAX, 125)])
        d = storage(zg[:, None], p)
        self.dmax = d[-1]
        self.n = d.shape[1]
        u = np.linspace(0, 1, NU) ** 2
        self.t = np.stack([np.interp(u * self.dmax[i], d[:, i], zg) for i in range(self.n)]).astype('f4').ravel()
        self.off = np.arange(self.n) * NU
        self.k = ((NU - 1) / np.sqrt(self.dmax)).astype('f4')

    def depth(self, d):
        x = np.sqrt(np.clip(d, 0, self.dmax)) * self.k
        i = np.minimum(x.astype(np.int64), NU - 2)
        j = self.off + i
        a = self.t[j]
        return a + (self.t[j + 1] - a) * (x - i)


def simulate(x, rain, pet, z0=36.0, balance=False):
    """Depth to water at the end of each day, shape (days, sets). x: physical parameters (sets, len(NAMES))."""
    p = {n: x[:, i].astype('f4') for i, n in enumerate(NAMES)}
    soil = Soil({n: x[:, i] for i, n in enumerate(NAMES)})
    cols = {n: x[:, i] for i, n in enumerate(NAMES)}
    D, brim = (storage(np.full(len(x), float(z0)) if v is None else v, cols).astype('f4') for v in (None, cols['brim']))
    M, U = np.zeros_like(D), np.zeros_like(D)
    out = np.empty((len(rain), len(x)), 'f4')
    z = soil.depth(D)
    pass_ = 1 - np.exp(-1 / p['lag'])
    hs = np.maximum(p['base'] - 36, 5)
    tot = {k: np.zeros(len(x)) for k in ('rain', 'evap', 'drain', 'runoff')}
    s0 = -(D + M) + U
    for k in range(len(rain)):
        r = rain[k] * p['gauge']
        wet = np.minimum(np.minimum(r, p['catch']), pet[k])
        want = pet[k] * p['crop'] - np.minimum(wet, pet[k] * p['crop'])
        net = r - wet
        share = 1 / (1 + (z / p['reach']) ** 3)
        # the root zone can only be dry above the water
        cap = p['root'] * np.minimum(z / 30, 1)
        give = np.maximum(M - cap, 0)
        M = M - give
        fill = np.minimum(net, M)
        M = M - fill
        U = U + net - fill
        down = U * pass_
        U = U - down
        es = want * (1 - share) * np.maximum(1 - M / np.maximum(cap, 0.05), 0)
        es = np.minimum(es, np.maximum(cap - M, 0))
        M = M + es
        eg = want * share
        g = np.minimum(p['drain36'] * (np.maximum(p['base'] - z, 0) / hs) ** p['power'], 2.0)
        D = D + give + eg + g - down
        side = np.maximum(brim - np.maximum(D, 0), 0) * BRIM_RATE
        D = D + side
        over = np.maximum(-D, 0)
        D = np.maximum(D, 0)
        z = soil.depth(D)
        out[k] = z
        if balance:
            for n, v in (('rain', r), ('evap', wet + es + eg), ('drain', g + side), ('runoff', over)):
                tot[n] += v
    if balance:
        tot['stored'] = (-(D + M) + U) - s0
        return out, tot
    return out


def rise_per_inch(z, x):
    """Inches the water rises for one inch that reaches it, starting z inches down."""
    p = {n: x[:, i] for i, n in enumerate(NAMES)}
    d = storage(np.full(len(x), float(z)), p)
    lo, hi = np.zeros(len(x)), np.full(len(x), float(z))
    for _ in range(40):
        mid = (lo + hi) / 2
        up = storage(mid, p) > d - 0.25         # a quarter inch, so the surface is not in the way
        lo, hi = np.where(up, lo, mid), np.where(up, mid, hi)
    return (z - (lo + hi) / 2) / 0.25
