"""Hide fake planets in fake starlight and check that the pipeline finds them."""

import os
import sys

import batman
import lightkurve as lk
import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import transit_tools as tt  # noqa: E402

SMALL = dict(period=6.2679, t0=1.504, rp=0.01663, a=13.1, inc=87.3, noise=1.4e-4)
BIG = dict(period=0.9415, t0=0.4, rp=0.097, a=3.5, inc=85.0, noise=5e-4)


def fake_star(period, t0, rp, a, inc, noise, days=27.0, seed=0, second_depth=None):
    rng = np.random.default_rng(seed)
    t = np.arange(0, days, 2 / 1440)
    t = t[(t < 13.2) | (t > 14.4)]  # TESS pauses mid-sector to send data home
    p = batman.TransitParams()
    p.t0, p.per, p.rp, p.a, p.inc, p.ecc, p.w = t0, period, rp, a, inc, 0.0, 90.0
    p.u, p.limb_dark = [0.28, 0.27], "quadratic"
    clean = batman.TransitModel(p, t).light_curve(p)
    mid = 1 - clean.min()
    if second_depth is not None:
        odd = np.round((t - t0) / period).astype(int) % 2 == 1
        clean = np.where(odd, 1 - (1 - clean) * second_depth, clean)
    drift = 1 + 1e-3 * np.sin(2 * np.pi * t / 9) + 5e-4 * np.sin(2 * np.pi * t / 4.1)
    return lk.LightCurve(time=t, flux=clean * drift + rng.normal(0, noise, len(t))), mid


def arrays(lc):
    return np.asarray(lc.time.value, float), np.asarray(lc.flux.value, float)


def test_small_planet_depth_is_unbiased():
    got = []
    for seed in range(8):
        lc, true = fake_star(**SMALL, seed=seed)
        flat = tt.flatten_around_transit(tt.drop_flares(lc), 6.2679, 1.504, 2.96 / 24)
        got.append(tt.measure_depth(*arrays(flat), 6.2679, 1.504, 2.96 / 24)[0])
    assert np.mean(got) == pytest.approx(true, rel=0.04)


def test_plain_flatten_is_biased():
    """The reason transits are hidden from the drift fit."""
    lc, true = fake_star(**SMALL)
    t, f = arrays(lc.flatten(window_length=401))
    x = np.abs(tt.days_from_transit(t, 6.2679, 1.504))
    old = np.median(f[x > 0.05]) - np.median(f[x < 0.008])
    assert old < 0.7 * true


def test_blind_search_finds_a_hot_jupiter():
    lc, true = fake_star(**BIG)
    (period, t0, duration), flat, _ = tt.find_period(tt.drop_flares(lc))
    assert period == pytest.approx(0.9415, rel=1e-3)
    assert tt.measure_depth(*arrays(flat), period, t0, duration)[0] == pytest.approx(true, rel=0.05)


def test_odd_even_flags_a_fake_and_passes_a_planet():
    planet, _ = fake_star(**BIG)
    binary, _ = fake_star(**BIG, second_depth=0.8)
    sigma = []
    for lc in (planet, binary):
        flat = tt.flatten_around_transit(lc, 0.9415, 0.4, 0.09)
        sigma.append(tt.odd_even_check(*arrays(flat), 0.9415, 0.4, 0.09)[2])
    assert sigma[0] < 3 < sigma[1]


def test_radius_formula():
    assert tt.planet_radius(1e-4, 0.0, 1.0)[0] == pytest.approx(1.092)
