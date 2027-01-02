"""Ground water at the drainfield, 1871 to now. Needs cache/wells.npz (python wells.py).

1 draw parameter sets: soil and evaporation as at the test wells, drainage free
2 keep 1200 that agree with the owner's bore hole readings (sequential Monte Carlo)
3 run those over the whole rain record; weigh again by what the soil map says, for each of the two soils
"""
import datetime as dt
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import data
from model import HI, LO, NAMES, rise_per_inch, simulate, to_params

SETS, MOVES = 1500, 5             # per worker
KEEP, WORKERS = 480, 12           # sets kept for each view of the soil
EVAP = (36.0, 4.0)                # inches a year that leave by evaporation, measured on Florida pine flatwoods: 27 to 42
START = data.day('2024-10-01')
I0 = data.day('1871-10-01')
WIDEN = float(os.environ.get('GW_WIDEN', 4))   # set by check.py: wide enough that forecasts for the test wells come out honest
LIMIT = 36.0                      # inches below today's ground: what the trenches need (X-4)
MAPS = {'readings only': None, 'Albany': (21, 5.5), 'Sapelo': (12, 3.6)}   # wet-season high by the soil map, inches: typical, spread
FREE = ('drain36', 'base', 'power')


def prior():
    """Mean and spread in the unit cube. Soil and evaporation lean on the test wells; drainage is open (spread 0 = flat)."""
    w = np.load(data.CACHE / 'wells.npz')
    pool = np.vstack([w[f'{k}|u'] for k in data.WELLS])
    mean, sd = pool.mean(axis=0), np.maximum(pool.std(axis=0), 0.3)
    sd[[NAMES.index(k) for k in FREE]] = np.inf
    for k, m, d in (('layer', 56, 5), ('gauge', 1, 0.05), ('crop', 0.75, 0.1)):   # soil map: 50" to 63"; near gauge 2 miles away; EVAP
        i = NAMES.index(k)
        mean[i], sd[i] = (m - LO[i]) / (HI[i] - LO[i]), d / (HI[i] - LO[i])
    return mean, sd


def at_readings(z, first, readings=None):
    """Model level at the hour of each reading, between the two midnights."""
    out = []
    for t, _ in readings or data.READINGS:
        t = dt.datetime.fromisoformat(t)
        k, f = data.day(t.date()) - first, (t.hour + t.minute / 60) / 24
        out.append(z[k - 1] * (1 - f) + z[k] * f)
    return np.array(out)


def misfit(m, readings=None):
    """Chi-square: 1.5" shared by all readings (where grade is), 1.2" each (tape, photo, model), both times WIDEN."""
    d = m - np.array([v for _, v in readings or data.READINGS])[:, None]
    c = np.linalg.inv(1.2 ** 2 * np.eye(len(d)) + 1.5 ** 2)
    return np.einsum('ij,ik,kj->j', d, c, d) / WIDEN ** 2


def _fit(job):
    """Sequential Monte Carlo: start from the prior, bring the readings in by steps, resample and move at each step.
    Returns the sets, their misfit, and the log evidence (used to weigh one worker's answer against another's)."""
    seed, rain, pet, start, readings = job
    rng = np.random.default_rng(seed)
    mean, sd = prior()
    n = len(NAMES)

    def chi(u):
        return misfit(at_readings(simulate(to_params(u), rain, pet), start, readings), readings)

    def lp(u):
        return np.where(((u < 0) | (u > 1)).any(axis=1), -np.inf, -0.5 * (((u - mean) / sd) ** 2).sum(axis=1))

    u = rng.random((SETS, n))
    for i in np.where(np.isfinite(sd))[0]:
        v = mean[i] + sd[i] * rng.normal(0, 1, 60 * SETS)
        u[:, i] = v[(v > 0) & (v < 1)][:SETS]
    c, t, logz, scale = chi(u), 0.0, 0.0, 0.5
    while t < 1:
        lo, hi = t, 1.0
        for _ in range(30):                     # the largest step that keeps half the sets effective
            mid = (lo + hi) / 2
            w = np.exp(-0.5 * (mid - t) * (c - c.min()))
            lo, hi = (mid, hi) if w.sum() ** 2 / (w ** 2).sum() > SETS / 2 else (lo, mid)
        new = 1.0 if hi > 0.999 else lo
        w = np.exp(-0.5 * (new - t) * (c - c.min()))
        logz += np.log(w.mean()) - 0.5 * (new - t) * c.min()
        t = new
        i = rng.choice(SETS, SETS, p=w / w.sum())
        u, c = u[i], c[i]
        for _ in range(MOVES if t < 1 else 3 * MOVES):
            p, q = (rng.integers(0, SETS, SETS) for _ in range(2))
            keep = rng.random(u.shape) < rng.choice([0.3, 0.6, 1.0], (SETS, 1))     # move only some of the values
            v = u + np.where(keep, scale * (u[p] - u[q]) + rng.normal(0, 0.01, u.shape), 0)
            cv = chi(v.clip(0, 1))
            ok = np.log(rng.random(SETS)) < lp(v) - lp(u) - 0.5 * t * (cv - c)
            u, c = np.where(ok[:, None], v, u), np.where(ok, cv, c)
            scale = float(np.clip(scale * np.exp(ok.mean() - 0.25), 0.05, 1.5))
    return u, c, logz


def _normal(job):
    """Per set: wet-season high of the normal year and yearly evaporation, both 2010 to 2026."""
    u, rain, pet = job
    a, b = data.day('2008-01-01'), data.day('2010-01-01')
    z, t = simulate(to_params(u), rain[a:], pet[a:], balance=True)
    h = np.median([held(z[data.day(f'{y}-01-01') - a:data.day(f'{y + 1}-01-01') - a]) for y in range(2010, 2027)], axis=0)
    return h, t['evap'] / (len(z) / 365.25)


def _long(job):
    x, rain, pet = job
    return simulate(x, rain, pet)


def years(z, y0, y1):
    return [(y, z[data.day(f'{y}-01-01'):data.day(f'{y + 1}-01-01')]) for y in range(y0, y1 + 1)]


def held(z, n=30):
    """Shallowest level that the water reaches and holds n days running, per set: the meaning of a wet-season high."""
    worst = np.lib.stride_tricks.sliding_window_view(z, n, axis=0).max(axis=-1)
    return worst.min(axis=0)


def high30(z):
    """Shallowest 30-day mean in the block, per set."""
    c = np.cumsum(np.vstack([np.zeros(z.shape[1]), z]), axis=0, dtype='f8')
    return ((c[30:] - c[:-30]) / 30).min(axis=0)


def run():
    """{view: dict(x, zs: levels since START by the near gauge, z: levels since 1871, NaN before I0)}"""
    near, pet = data.site_weather(True)
    far, _ = data.site_weather(False)
    out, rng = {}, np.random.default_rng(1)
    with ProcessPoolExecutor(WORKERS) as ex:
        r = list(ex.map(_fit, [(s, near[START:], pet[START:], START, data.READINGS) for s in range(WORKERS)]))
        lz = np.array([v for _, _, v in r])
        u, c = np.vstack([v for v, _, _ in r]), np.concatenate([v for _, v, _ in r])
        h, ev = (np.concatenate(v) for v in zip(*ex.map(_normal, [(v, far, pet) for v, _, _ in r])))
        print('log evidence by worker', np.round(lz, 1).tolist())
        base = np.repeat(np.exp(lz - lz.max()), SETS) * np.exp(-0.5 * ((ev - EVAP[0]) / EVAP[1]) ** 2)
        for k, m in MAPS.items():
            w = base * (1 if m is None else np.exp(-0.5 * ((h - m[0]) / m[1]) ** 2))
            w = w / w.sum()
            pick = rng.choice(len(u), KEEP, p=w)
            x = to_params(u[pick])
            print(f'{k}: effective sets {1 / (w ** 2).sum():.0f}, different {len(set(pick))}, log weight {np.log((base * (1 if m is None else np.exp(-0.5 * ((h - m[0]) / m[1]) ** 2))).sum() / base.sum()):.1f}, '
                  f'misfit {np.round(np.percentile(c[pick], (10, 50, 90)), 1).tolist()}, evaporation {np.round(np.percentile(ev[pick], (10, 50, 90)), 1).tolist()}')
            z = np.hstack(list(ex.map(_long, [(v, far[I0:], pet[I0:]) for v in np.array_split(x, WORKERS)])))
            out[k] = dict(x=x, zs=simulate(x, near[START:], pet[START:]), z=np.vstack([np.full((I0, KEEP), np.nan, 'f4'), z]))
    return out


if __name__ == '__main__':
    out = run()
    np.savez(data.CACHE / 'run.npz', **{f'{k}|{n}': v for k, d in out.items() for n, v in d.items()})
    q = (10, 50, 90)
    print('readings', [v for _, v in data.READINGS])
    for k, d in out.items():
        H = np.array([held(b) for _, b in years(d['z'], 1991, 2026)])
        above = np.array([(b < LIMIT).mean(axis=0) for _, b in years(d['z'], 1991, 2026)])
        print(k, '\n  model   ', np.round(np.median(at_readings(d['zs'], START), axis=1), 1).tolist())
        print('  wet-season high, normal year', np.round(np.percentile(np.median(H, axis=0), q), 1), 'halves', [np.round(np.median(np.median(H[:, i::2], axis=0)), 1) for i in (0, 1)],
              f'| share of days above {LIMIT:.0f}"', np.round(np.percentile(above.mean(axis=0), q), 2), '| years with 30 days above', np.round(np.percentile((H < LIMIT).mean(axis=0), q), 2))
        for z in (12, 24, 36, 48):
            print('  ', z, 'rise per inch', np.round(np.percentile(rise_per_inch(z, d['x']), q), 1), end='')
        print('\n  ', {n: np.round(np.percentile(d['x'][:, i], q), 3).tolist() for i, n in enumerate(NAMES)})
