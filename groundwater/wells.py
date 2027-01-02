"""Tune the model on the first part of each test well's record, then check it on the years it has not seen."""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import data
from model import NAMES, simulate, to_params

WARM = 500                        # days run before the first comparison
ROUNDS, SETS, KEEP = 7, 1500, 150


def spans(name):
    """(first day, end of tuning, end), tuning at most 8 years."""
    ok = np.where(~np.isnan(data.well(name)))[0]
    a, b = ok[0], ok[-1] + 1
    return a, min(a + 2922, a + int((b - a) * 0.6)), b


def rmse(sim, obs):
    m = ~np.isnan(obs)
    return np.sqrt(np.mean((sim[m] - obs[m, None]) ** 2, axis=0))


def tune(name):
    """Search by rounds: keep the best sets, sample round them, repeat."""
    obs, (rain, pet) = data.well(name), data.well_weather(name)
    a, m, b = spans(name)
    rng = np.random.default_rng(1)
    u, best_u, best_e = rng.random((SETS, len(NAMES))), None, None
    for r in range(ROUNDS):
        e = rmse(simulate(to_params(u), rain[a - WARM:m], pet[a - WARM:m])[WARM:], obs[a:m])
        bu, be = (u, e) if best_u is None else (np.vstack([best_u, u]), np.concatenate([best_e, e]))
        i = np.argsort(be)[:KEEP]
        best_u, best_e = bu[i], be[i]
        if r < ROUNDS - 1:
            # differential moves plus a little noise: follows the shape of the good region
            base, p, q = (best_u[rng.integers(0, KEEP, SETS)] for _ in range(3))
            u = np.abs(base + 0.7 * (p - q) + rng.normal(0, 0.03, base.shape))
            u = np.where(u > 1, 2 - u, u).clip(0, 1)
    x = to_params(best_u)
    z = simulate(x, rain[a - WARM:b], pet[a - WARM:b])[WARM:]
    return name, best_u, best_e, np.median(z, axis=1)


def score(sim, obs):
    m = ~np.isnan(obs)
    s, o = sim[m], obs[m]
    return dict(n=int(m.sum()), rmse=float(np.sqrt(np.mean((s - o) ** 2))), bias=float(np.mean(s - o)), r2=float(1 - np.sum((s - o) ** 2) / np.sum((o - o.mean()) ** 2)),
                above35=(float(np.mean(s < 35)), float(np.mean(o < 35))), p5=(float(np.percentile(s, 5)), float(np.percentile(o, 5))))


def run():
    with ProcessPoolExecutor(3) as ex:
        return {n: (u, e, z) for n, u, e, z in ex.map(tune, data.WELLS)}


if __name__ == '__main__':
    out = run()
    np.savez_compressed(data.CACHE / 'wells.npz', **{f'{n}|{k}': v for n, t in out.items() for k, v in zip('uez', t)})
    for n, (u, e, z) in out.items():
        a, m, b = spans(n)
        o = data.well(n)
        for lab, i, j in (('tuned  ', a, m), ('unseen ', m, b)):
            s = score(z[i - a:j - a], o[i:j])
            print(n, lab, data.date(i), data.date(j), {k: np.round(v, 2).tolist() for k, v in s.items()})
        print('   ', {k: (round(float(v), 3), round(float(l), 3), round(float(h), 3)) for k, v, l, h in zip(NAMES, *np.percentile(to_params(u), (50, 5, 95), axis=0))})
