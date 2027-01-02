"""Weather and well records: download once, load as daily arrays.

Sources: NOAA GHCN-Daily (rain, temperature) and USGS NWIS (test wells). Downloads go to groundwater/cache/ (git ignored).
Units: inches, degrees F. Day k of every array is EPOCH + k days.
"""
import csv
import datetime as dt
import functools
import gzip
import math
import pathlib
import urllib.request

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
CACHE = HERE / 'cache'
EPOCH = dt.date(1871, 1, 1)
NOAA = 'https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/{}.csv.gz'
USGS = 'https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites={}&startDT=1940-01-01&endDT=2026-12-31&siteStatus=all'

DOWNTOWN, NAS, AIRPORT, BEACH, FRUIT_COVE = 'USW00093852', 'USW00093837', 'USW00013889', 'USC00084366', 'US1FLSJ0030'

# Test wells: shallow, in sand, years of daily levels. Ground elevation in ft, same datum as the levels.
WELLS = {
    'Osceola forest': dict(site='302243082360202', col='72020_00001', alt=120.14, lat=30.38, rain=['USC00084731'], morning=True, about='Osceola National Forest, 60 mi W of the site'),
    'Barberville': dict(site='291353081160401', col='72020_00001', alt=34.10, lat=29.23, rain=['USW00012834'], about='pine flatwoods, Volusia County'),
    'Mascotte': dict(site='283204081544902', col='72020_00001', alt=103.51, lat=28.53, rain=['USC00081641'], about='Lake County'),
    # Left out: Vineland (USGS 282210081352601, 1969-2012). A tree farm; from 1972 on its level jumps about daily, as if watered.
}

# Owner's bore hole, local time and inches from the ground to the water (photos; about +/- 1").
READINGS = [
    ('2026-12-21 14:45', 42.0), ('2026-12-22 08:25', 43.0), ('2026-12-25 10:16', 38.0), ('2026-12-26 11:28', 36.5), ('2026-12-27 10:02', 36.0),
    ('2026-12-28 12:37', 35.0), ('2026-12-29 15:37', 35.0), ('2026-12-30 17:53', 35.25), ('2027-01-01 17:29', 35.5),
]


def day(d):
    return ((dt.date.fromisoformat(d) if isinstance(d, str) else d) - EPOCH).days


def date(k):
    return EPOCH + dt.timedelta(int(k))


NDAYS = day(READINGS[-1][0][:10]) + 2         # the runs end the day after the last reading


def _get(url, name, refresh=False):
    p = CACHE / name
    if refresh or not p.exists():
        CACHE.mkdir(exist_ok=True)
        with urllib.request.urlopen(url, timeout=120) as r:
            p.write_bytes(r.read())
    return p


def station(sid, refresh=False):
    """{'PRCP': in, 'TMAX': F, 'TMIN': F}, NaN where missing or flagged bad. Parsed once, then kept as .npz."""
    raw, npz = _get(NOAA.format(sid), f'{sid}.csv.gz', refresh), CACHE / f'{sid}.npz'
    if npz.exists() and npz.stat().st_mtime > raw.stat().st_mtime:
        a = np.load(npz)
        if len(a['PRCP']) == NDAYS:
            return dict(a)
    out = {e: np.full(NDAYS, np.nan) for e in ('PRCP', 'TMAX', 'TMIN')}
    with gzip.open(raw, 'rt') as f:
        for x in csv.reader(f):
            if x[2] in out and not x[5].strip():
                k = (dt.date(int(x[1][:4]), int(x[1][4:6]), int(x[1][6:])) - EPOCH).days
                if 0 <= k < NDAYS:
                    out[x[2]][k] = int(x[3]) / 254 if x[2] == 'PRCP' else int(x[3]) * 0.18 + 32
    np.savez_compressed(npz, **out)
    return out


def first(*arrays):
    """The first array's value where it has one, else the next one's."""
    out = arrays[0].copy()
    for a in arrays[1:]:
        gap = np.isnan(out)
        out[gap] = a[gap]
    return out


@functools.cache
def doy_():
    return np.array([date(k).timetuple().tm_yday for k in range(NDAYS)])


def climate_fill(a):
    """Fill what is still missing with the day of the year's mean."""
    doy = doy_()
    mean = np.array([np.nanmean(a[np.abs(doy - d) <= 7]) if (np.abs(doy - d) <= 7).any() else np.nan for d in range(1, 367)])
    return np.where(np.isnan(a), mean[doy - 1], a)


def pet(tmax, tmin, lat):
    """Reference evapotranspiration, in/day, from temperature alone (Hargreaves and Samani 1985)."""
    doy = doy_()
    phi, b = math.radians(lat), 2 * np.pi * doy / 365.25
    dec = 0.409 * np.sin(b - 1.39)
    ws = np.arccos(-np.tan(phi) * np.tan(dec))
    ra = 37.586 * (1 + 0.033 * np.cos(b)) * (ws * np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.sin(ws))
    tx, tn = (tmax - 32) / 1.8, (tmin - 32) / 1.8
    return np.maximum(0, 0.0023 * 0.408 * ra * ((tx + tn) / 2 + 17.8) * np.sqrt(np.maximum(tx - tn, 0))) / 25.4


def near_ratio(near, far):
    both = ~np.isnan(near) & ~np.isnan(far)
    return near[both].sum() / far[both].sum()


def site_weather(near=True):
    """Rain and PET at the site. near: the volunteer gauge 2 miles away where it reported, else the long records.

    That gauge is read at 7 AM and dated with the day of reading, so its rain belongs to the day before."""
    s = {k: station(k) for k in (DOWNTOWN, NAS, AIRPORT, BEACH)}
    f = np.full(NDAYS, np.nan)
    f[:-1] = station(FRUIT_COVE)['PRCP'][1:]
    # NAS and the airport are brought to the near gauge's total over the days both reported; downtown ended too early for that
    rain = first(*(s[k]['PRCP'] * (near_ratio(f, s[k]['PRCP']) if k in (NAS, AIRPORT) else 1) for k in (NAS, AIRPORT, DOWNTOWN, BEACH)))
    if near:
        rain = first(f, rain)
    t = [climate_fill(first(*(s[k][e] for k in (NAS, AIRPORT, DOWNTOWN)))) for e in ('TMAX', 'TMIN')]
    return np.nan_to_num(rain), pet(*t, 30.15)


def well(name, refresh=False):
    """Depth to water in inches, NaN where missing."""
    w = WELLS[name]
    out = np.full(NDAYS, np.nan)
    rows = [l.rstrip('\n').split('\t') for l in open(_get(USGS.format(w['site']), f"g{w['site']}.rdb", refresh), encoding='utf8') if l[0] != '#']
    c = next(i for i, h in enumerate(rows[0]) if h.endswith(w['col']))
    for r in rows[2:]:
        try:
            out[day(r[2])] = (w['alt'] - float(r[c])) * 12
        except ValueError:
            pass
    return out


def well_weather(name):
    w = WELLS[name]
    s = [station(k) for k in w['rain']]
    rain = np.nan_to_num(first(*(x['PRCP'] for x in s)))
    if w.get('morning'):          # read in the morning: the rain belongs to the day before
        rain = np.append(rain[1:], 0)
    return rain, pet(*(climate_fill(first(*(x[e] for x in s))) for e in ('TMAX', 'TMIN')), w['lat'])
