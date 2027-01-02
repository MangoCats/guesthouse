"""Can 11 days of readings tell what a site does over the years? Ask it where the answer is known: the test wells.

From each well take windows like the owner's (nine readings in 11 days, water 30" to 45" down, up 4" or more in between),
fit the model to those alone, and compare its forecast for the whole record with what the well did.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import data
import run
from model import simulate, to_params

DAYS = (0, 1, 4, 5, 6, 7, 8, 9, 11)
PER_WELL = 6


def windows(name):
    z = data.well(name)
    ok = [k for k in np.where(~np.isnan(z))[0] if k > np.where(~np.isnan(z))[0][0] + 30
          and not np.isnan(z[k:k + 12]).any() and 38 <= z[k] <= 46 and 30 <= z[[k + d for d in DAYS[3:]]].min() <= 38 and z[k] - z[k + 7] >= 4]
    picks = []
    for k in np.random.default_rng(3).permutation(ok):
        if all(abs(k - q) > 120 for q in picks):
            picks.append(int(k))
    return sorted(picks[:PER_WELL])


def case(job):
    name, k = job
    z, (rain, pet) = data.well(name), data.well_weather(name)
    rd = [(f'{data.date(k + d)} 23:59', float(z[k + d])) for d in DAYS]
    s = k - 800
    u, c, _ = run._fit((k, rain[s:k + 13], pet[s:k + 13], s, rd))
    ok = np.where(~np.isnan(z))[0]
    a, b = ok[0], min(ok[-1] + 1, ok[0] + 15 * 365)
    sim, t = simulate(to_params(u), rain[a - 500:b], pet[a - 500:b], balance=True)
    ev = t['evap'] / (len(sim) / 365.25)
    w = np.exp(-0.5 * ((ev - run.EVAP[0]) / run.EVAP[1]) ** 2)
    i = np.random.default_rng(0).choice(len(u), 400, p=w / w.sum())
    sim = sim[500:, i]
    m = ~np.isnan(z[a:b])
    f = lambda v: [float(np.mean(v < run.LIMIT)), float(np.median(v)), float(np.percentile(v, 10))]
    return name, str(data.date(k)), float(np.median(c[i])), f(z[a:b][m]), np.percentile([f(sim[m, j]) for j in range(400)], (10, 50, 90), axis=0)


if __name__ == '__main__':
    jobs = [(n, k) for n in data.WELLS for k in windows(n)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(case, jobs))
    np.savez(data.CACHE / 'check.npz', name=[r[0] for r in res], date=[r[1] for r in res], misfit=[r[2] for r in res], real=[r[3] for r in res], said=[r[4] for r in res])
    print('well, window, misfit | share of days above 35" | median depth | depth of the wettest tenth   (real; forecast 10%, 50%, 90%)')
    for n, d, c, real, said in res:
        print(f'{n:15s} {d} {c:5.1f} |', ' | '.join(f'{real[i]:.2f}; ' + ' '.join(f'{v:.2f}' for v in said[:, i]) for i in range(3)))
    real, said = np.array([r[3] for r in res]), np.array([r[4] for r in res])
    print(f'WIDEN {run.WIDEN}: real value inside the 80% range, of {len(res)}:', ((real >= said[:, 0]) & (real <= said[:, 2])).sum(axis=0).tolist(),
          '| mean error of the middle forecast', np.round((said[:, 1] - real).mean(axis=0), 2).tolist(), '| typical size', np.round(np.abs(said[:, 1] - real).mean(axis=0), 2).tolist())
