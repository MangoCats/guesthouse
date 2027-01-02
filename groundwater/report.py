"""Charts and report from cache/wells.npz, check.npz and run.npz. Writes out/."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import data
import run
from wells import score, spans

OUT = data.HERE / 'out'
INK, GREY, RULE, BLUE, ORANGE, AQUA = '#191919', '#666666', '#e4e4e4', '#257de0', '#f47230', '#00b894'
VIEW = {'readings only': ('Your readings alone', BLUE), 'Albany': ('Readings + Albany soil map (21")', ORANGE)}
Y0, Y1 = 1991, 2026
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 11, 'text.color': INK, 'axes.labelcolor': GREY, 'xtick.color': GREY, 'ytick.color': GREY, 'axes.edgecolor': RULE,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': RULE, 'axes.axisbelow': True,
                     'axes.titlelocation': 'left', 'axes.titlesize': 13, 'axes.titleweight': 'bold', 'legend.frameon': False, 'savefig.dpi': 130, 'savefig.bbox': 'tight'})


def pct(v, axis=1):
    return np.percentile(v, (10, 50, 90), axis=axis)


def limit(ax):
    ax.axhline(run.LIMIT, color=INK, lw=1.2, ls=(0, (5, 3)), label=f'{run.LIMIT:.0f}": the trenches need the water below this')


def owner_rule(rain, k0, k1, z0, fall=0.25):
    """The two rules asked about: 5" up per inch of rain, 1/4" down per day."""
    z = [z0]
    for k in range(k0, k1):
        z.append(max(0, z[-1] + fall - 5 * rain[k]))
    return np.array(z)


def chart_recent(d, rain):
    a, b = data.day('2026-10-01'), data.day('2027-01-02')
    t = [data.date(k) for k in range(a, b)]
    f, (r, ax) = plt.subplots(2, 1, figsize=(10.5, 6.6), sharex=True, height_ratios=(1, 3.4))
    r.bar(t, rain[a:b], color=AQUA, width=0.9)
    r.set_ylabel('rain, in/day')
    r.set_title('This autumn: the model against your bore hole')
    for k, (name, c) in VIEW.items():
        q = pct(d[f'{k}|zs'][a - run.START:b - run.START])
        ax.fill_between(t, q[0], q[2], color=c, alpha=0.15, lw=0)
        ax.plot(t, q[1], color=c, lw=2, label=name)
    ax.plot([data.dt.datetime.fromisoformat(v) for v, _ in data.READINGS], [v for _, v in data.READINGS], 'o', ms=7, color=INK, mec='white', mew=1.2, label='Your readings')
    ax.set(ylabel='inches below the ground', ylim=(85, 0))
    limit(ax)
    ax.legend(loc='lower left', ncols=2, fontsize=10)
    f.savefig(OUT / 'recent.png')
    plt.close(f)


def chart_years(H, yrs):
    f, ax = plt.subplots(figsize=(10.5, 5))
    for k, (name, c) in VIEW.items():
        q = pct(H[k])
        ax.fill_between(yrs, q[0], q[2], color=c, alpha=0.15, lw=0)
        ax.plot(yrs, q[1], color=c, lw=1.6, label=name)
    ax.set(ylabel='inches below the ground', ylim=(105, 0), xlim=(yrs[0], yrs[-1]))
    ax.set_title("Each year's wet-season high: the level held 30 days running, 1872 to 2026")
    limit(ax)
    ax.legend(loc='lower left', ncols=2, fontsize=10)
    f.savefig(OUT / 'years.png')
    plt.close(f)


def chart_months(M):
    f, ax = plt.subplots(figsize=(10.5, 4.4))
    for i, (k, (name, c)) in enumerate(VIEW.items()):
        q = pct(M[k]) * 100
        x = np.arange(12) + (i - 0.5) * 0.38
        ax.bar(x, q[1], 0.34, color=c, label=name)
        ax.vlines(x, q[0], q[2], color=INK, lw=1)
    ax.set_xticks(range(12), 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split())
    ax.set(ylabel='% of days', ylim=(0, 100))
    ax.set_title(f'How often the water stands above {run.LIMIT:.0f}", by month, {Y0} to {Y1}')
    ax.legend(loc='upper left', ncols=2, fontsize=10)
    f.savefig(OUT / 'months.png')
    plt.close(f)


def chart_wells(w):
    f, axs = plt.subplots(3, 1, figsize=(10.5, 9.5))
    for ax, n in zip(axs, data.WELLS):
        a, m, b = spans(n)
        e = min(b, a + 15 * 365)
        t = [data.date(k) for k in range(a, e)]
        ax.plot(t, data.well(n)[a:e], color=INK, lw=1.1, label='measured')
        ax.plot(t, w[f'{n}|z'][:e - a], color=BLUE, lw=1.1, label='model')
        ax.axvline(data.date(m), color=GREY, lw=1)
        ax.annotate('never shown to the model  →', (data.date(m), 0.03), xycoords=('data', 'axes fraction'), xytext=(5, 0), textcoords='offset points', fontsize=9.5, color=GREY)
        ax.invert_yaxis()
        ax.set_ylabel('inches below ground')
        ax.set_title(f"{n} ({data.WELLS[n]['about']})", fontsize=11.5)
    axs[0].legend(loc='lower left', ncols=2, fontsize=10)
    f.tight_layout()
    f.savefig(OUT / 'wells.png')
    plt.close(f)


def dry_fall(z, rain, lo, hi, months):
    """Median fall per day at lo..hi inches down, after three days without rain."""
    k = np.arange(data.day(f'{Y0}-01-01'), data.day(f'{Y1 + 1}-01-01') - 3)
    mon = np.array([data.date(i).month for i in k])
    k = k[np.isin(mon, months) & (rain[k] + rain[k - 1] + rain[k - 2] + rain[k - 3] < 0.05)]
    a, b = z[k - 1], z[k]
    return pct(np.ma.masked_where((a < lo) | (a > hi), b - a).compressed(), axis=0)


def main():
    OUT.mkdir(exist_ok=True)
    d, w, c = np.load(data.CACHE / 'run.npz'), np.load(data.CACHE / 'wells.npz'), np.load(data.CACHE / 'check.npz')
    d = {k: d[k] for k in d.files}
    near, far = data.site_weather(True)[0], data.site_weather(False)[0]
    yrs = list(range(1872, Y1 + 1))
    views = list(run.MAPS)
    H = {k: np.array([run.held(b) for _, b in run.years(d[f'{k}|z'], 1872, Y1)]) for k in views}
    A = {k: np.array([run.high30(b) for _, b in run.years(d[f'{k}|z'], Y0, Y1)]) for k in views}
    W = {k: np.array([run.held(b, 14) for _, b in run.years(d[f'{k}|z'], Y0, Y1)]) for k in views}
    a, b = data.day(f'{Y0}-01-01'), data.day(f'{Y1 + 1}-01-01') - 3
    mon = np.array([data.date(k).month for k in range(a, b)])
    M = {k: np.array([(d[f'{k}|z'][a:b][mon == m] < run.LIMIT).mean(axis=0) for m in range(1, 13)]) for k in views}
    chart_recent(d, near)
    chart_years(H, yrs)
    chart_months(M)
    chart_wells(w)
    i0 = yrs.index(Y0)

    def rng(v, n=0, unit=''):
        q = np.percentile(v, (10, 50, 90))
        return f'{q[1]:.{n}f}{unit} ({q[0]:.{n}f} to {q[2]:.{n}f})'

    def row(label, fn, **k):
        return f'| {label} | ' + ' | '.join(rng(fn(v), **k) for v in views) + ' |'

    def zz(v):
        return d[f'{v}|z'][a:b]

    L = ['# Ground water at the drainfield: simulation, 1871 to now', '',
         f'Made by `python groundwater/gen_groundwater.py`. Depths are inches below today\'s ground. "{run.LIMIT:.0f}"" is what the trenches need as drawn on X-4. Middle value first, then the range that holds 80% of the answers.', '',
         f'## Results, {Y0} to {Y1}', '',
         '| | Your readings alone | Readings + Albany soil map (21") | Readings + Sapelo soil map (12") |', '|---|---|---|---|',
         row('**Wet-season high of a normal year: held 30 days running**', lambda v: np.median(H[v][i0:], axis=0), unit='"'),
         row('Held 14 days running', lambda v: np.median(W[v], axis=0), unit='"'),
         row('Average of the wettest 30 days', lambda v: np.median(A[v], axis=0), unit='"'),
         row('Held 30 days in the wettest year of ten', lambda v: np.percentile(H[v][i0:], 10, axis=0), unit='"'),
         f'| **Chance that the wet-season high is above {run.LIMIT:.0f}"** | ' + ' | '.join(f'**{(np.median(H[v][i0:], axis=0) < run.LIMIT).mean() * 100:.0f}%**' for v in views) + ' |',
         '| The same, if 14 days count | ' + ' | '.join(f'{(np.median(W[v], axis=0) < run.LIMIT).mean() * 100:.0f}%' for v in views) + ' |',
         row(f'Days a year above {run.LIMIT:.0f}"', lambda v: (zz(v) < run.LIMIT).mean(axis=0) * 365),
         row('Days a year within 6" of the surface', lambda v: (zz(v) < 6).mean(axis=0) * 365),
         '| Typical gap between model and readings | ' + ' | '.join(f"{np.median(np.abs(run.at_readings(d[f'{v}|zs'], run.START) - np.array([q for _, q in data.READINGS])[:, None])):.0f}\"" for v in views) + ' |', '',
         f'The Sapelo column rests on few parameter sets ({len(np.unique(d["Sapelo|x"][:, 0]))} different ones): almost nothing that is that wet agrees with the readings.', '',
         '"Wet-season high" as the State uses it: the highest saturated level in most years, lasting several weeks; soil tables leave out what lasts under 30 days. Rule and sources: [RULES.md](../RULES.md).', '',
         '![this autumn](recent.png)', '', '![every year](years.png)', '', '![months](months.png)', '',
         '## The two rules, as this model sees them', '', '| | 12" down | 24" down | 36" down | 48" down |', '|---|---|---|---|---|']
    x = d['readings only|x']
    L.append('| Rise per inch of rain that reaches the water | ' + ' | '.join(rng(run.rise_per_inch(q, x), 1, '"') for q in (12, 24, 36, 48)) + ' |')
    L += ['', '| Fall per day without rain | 20" to 28" down | 32" to 40" down |', '|---|---|---|']
    for lab, ms in (('December and January', (12, 1)), ('May to July', (5, 6, 7))):
        z = np.hstack([d[f'{v}|z'] for v in VIEW])
        L.append(f'| {lab} | ' + ' | '.join((lambda q: f'{q[1]:.2f}" ({q[0]:.2f} to {q[2]:.2f})')(dry_fall(z, far, lo, hi, ms)) for lo, hi in ((20, 28), (32, 40))) + ' |')
    L += ['', '## How far to trust it', '', '**Against real wells.** Tuned on the first years of each, then run on without looking:', '', '| Well | Days not seen | Typical error | Lean | Days above 35": model, real |', '|---|---|---|---|---|']
    for n in data.WELLS:
        p, m, e = spans(n)
        s = score(w[f'{n}|z'][m - p:], data.well(n)[m:e])
        L.append(f"| {n} | {s['n']:,} | {s['rmse']:.0f}\" | {abs(s['bias']):.0f}\" too {'wet' if s['bias'] < 0 else 'dry'} | {s['above35'][0]:.0%}, {s['above35'][1]:.0%} |")
    real, said = c['real'], c['said']
    hit = ((real >= said[:, 0]) & (real <= said[:, 2])).sum(axis=0)
    L += ['', '![wells](wells.png)', '',
          f'**Eleven days of readings, tried where the answer is known.** {len(real)} windows like the owner\'s were cut from those wells and the model was fitted to nine readings each. '
          f'The real share of days above 35" lay inside the forecast range {hit[0]} times of {len(real)}; the middle forecast was off by {np.abs(said[:, 1] - real)[:, 0].mean() * 100:.0f} percentage points on average. '
          f'The error allowance (`WIDEN` in run.py) was set so that this comes out near 80%. The three wells also shaped the starting ranges, so this test is a little kind to the model.', '',
          '## What is not in it', '',
          '- The septic water itself: it raises the water under the trenches above what is shown here.', '- The roof, the raised ground and any trees taken down.', '- The ground is taken as level with the bore hole; nobody has measured it yet.',
          '- Summer storms at the site itself: before October 2018 the rain is from gauges 7 to 24 miles away.', '- The official wet-season level: the soil evaluator reads that from marks in the soil, not from a simulation.', '']
    (OUT / 'groundwater_report.md').write_text('\n'.join(L), encoding='utf8')
    print('\n'.join(L))
    k0, k1 = data.day('2026-12-22'), data.day('2027-01-02')
    print('owner rule from 43" on 12-22:', owner_rule(near, k0, k1, 43.0)[-1].round(1))


if __name__ == '__main__':
    main()
