"""python -m pytest groundwater/test_groundwater.py -q   (no network, no cache needed)"""
import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import data  # noqa: E402
import run  # noqa: E402
from model import NAMES, Soil, rise_per_inch, simulate, storage, to_params  # noqa: E402


@pytest.fixture(scope='module')
def sets():
    return to_params(np.random.default_rng(0).random((200, len(NAMES))))


def cols(x):
    return {n: x[:, i] for i, n in enumerate(NAMES)}


def test_depth_and_storage_are_inverse(sets):
    soil = Soil(cols(sets))
    for z in (2, 10, 21, 35, 42, 60, 120):
        assert np.abs(soil.depth(storage(np.full(200, float(z)), cols(sets)).astype('f4')) - z).max() < 0.5


def test_storage_grows_with_depth(sets):
    d = np.array([storage(np.full(200, float(z)), cols(sets)) for z in range(0, 200, 2)])
    assert (np.diff(d, axis=0) > 0).all() and np.allclose(d[0], 0)


def test_rise_is_larger_near_the_surface(sets):
    assert (rise_per_inch(12, sets) >= rise_per_inch(36, sets) - 0.01).all()


def test_water_balance_closes(sets):
    rng = np.random.default_rng(1)
    rain, pet = np.where(rng.random(1500) < 0.3, rng.exponential(0.5, 1500), 0), np.full(1500, 0.15)
    z, t = simulate(sets, rain, pet, balance=True)
    assert np.isfinite(z).all() and (z >= 0).all()
    gap = t['rain'] - t['evap'] - t['drain'] - t['runoff'] - t['stored']
    assert np.abs(gap).max() < 0.02 * t['rain'].min()


def test_dry_weather_lowers_and_a_flood_stops_at_the_ground(sets):
    dry = simulate(sets, np.zeros(60), np.full(60, 0.1), z0=30)
    assert (dry[-1] > 30).all()
    assert simulate(sets, np.full(60, 6.0), np.full(60, 0.1)).min() >= 0


def test_potential_evaporation_is_sensible():
    e = data.pet(np.full(data.NDAYS, 80.0), np.full(data.NDAYS, 60.0), 30.15)
    june, dec = e[data.day('2026-06-15')], e[data.day('2026-12-15')]
    assert 0.15 < june < 0.25 and 0.06 < dec < 0.13


def test_readings_are_read_between_midnights():
    k = data.day(data.READINGS[0][0][:10])
    z = np.arange(40.0)[:, None] + k - 5
    got = run.at_readings(z, k - 5)
    assert got[0, 0] == pytest.approx(k - 1 + (14 + 45 / 60) / 24)
    assert run.misfit(np.array([[v] for _, v in data.READINGS])) == pytest.approx(0)


def test_wettest_30_days():
    z = np.full((365, 1), 50.0)
    z[100:130] = 20
    assert run.high30(z)[0] == pytest.approx(20)


def test_held_needs_the_days_in_a_row():
    z = np.full((365, 1), 50.0)
    z[100:130] = 20
    z[115] = 30
    assert run.held(z)[0] == pytest.approx(30) and run.held(z, 14)[0] == pytest.approx(20)
