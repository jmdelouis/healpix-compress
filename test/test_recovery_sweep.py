"""The field, the design and the tables of the recovery sweep.

Run with:  python -m pytest -q test_recovery_sweep.py

No Sentinel-2 data is needed: the field is analytic and the tables are
checked on rows written by hand.
"""

import math

import numpy as np
import pandas as pd
import pytest

import paper_config as cfg         # noqa: E402
import recovery_sweep as rs        # noqa: E402
import support_controls as sup     # noqa: E402

K_MIN = 2.0 * math.pi / cfg.TILE_SIDE_M
K_MAX = math.pi / cfg.DELTA_EQ


def _points(n, seed=0, half=3000.0):
    rng = np.random.default_rng(seed)
    return rng.uniform(-half, half, n), rng.uniform(-half, half, n)


@pytest.mark.parametrize("beta", [1.4, 1.9, 2.4])
def test_wave_sums_are_the_published_field_bit_for_bit(beta):
    """Shared cosines, several amplitude rows: each row is synthetic_field."""
    x, y = _points(5000, seed=3)
    sigma = sup.psf_sigma_from_fwhm(11.9)
    kx, ky, phase, amps = rs.amplitudes(23, beta, sigma, K_MIN, K_MAX)
    # a chunk that does not divide the number of points
    got = rs.wave_sums(x, y, kx, ky, phase, amps, chunk=777)
    kw = dict(beta=beta, k_min=K_MIN, k_max=K_MAX, seed=23)
    assert np.array_equal(got[0], sup.synthetic_field(x, y, **kw))
    assert np.array_equal(got[1], sup.synthetic_field(x, y, psf_sigma_m=sigma, **kw))


def test_the_slopes_of_one_seed_share_their_waves():
    """The slope and the response scale amplitudes only, so one evaluation
    of the cosines serves every slope of a realisation."""
    sigma = sup.psf_sigma_from_fwhm(12.5)
    a = rs.amplitudes(101, 1.4, sigma, K_MIN, K_MAX)
    b = rs.amplitudes(101, 2.4, sigma, K_MIN, K_MAX)
    for u, v in zip(a[:3], b[:3]):
        assert np.array_equal(u, v)
    assert not np.array_equal(a[3], b[3])
    x, y = _points(2000, seed=5)
    both = rs.wave_sums(x, y, a[0], a[1], a[2], np.concatenate([a[3], b[3]]))
    assert np.array_equal(both[2], sup.synthetic_field(
        x, y, beta=2.4, k_min=K_MIN, k_max=K_MAX, seed=101))
    # the response removes power, and more of it from a flatter spectrum
    assert both[1].std() < both[0].std() and both[3].std() < both[2].std()
    assert both[1].std() / both[0].std() < both[3].std() / both[2].std()


def test_cell_average_is_the_mean_over_the_children():
    healpix_geo = pytest.importorskip("healpix_geo")
    parent = int(healpix_geo.nested.lonlat_to_healpix(
        np.array([2.35]), np.array([48.85]), cfg.LEVEL - 3, ellipsoid="WGS84")[0])
    cell_ids = parent * 64 + np.arange(64, dtype=np.int64)
    lon0, lat0 = 2.35, 48.85
    k = 6_371_000.0 * math.cos(math.radians(lat0))

    def to_xy(lon, lat):
        dlon = (np.asarray(lon) - lon0 + 180.0) % 360.0 - 180.0
        return np.deg2rad(dlon) * k, np.deg2rad(np.asarray(lat) - lat0) * 6_371_000.0

    sigma = sup.psf_sigma_from_fwhm(11.9)
    kx, ky, phase, amps = rs.amplitudes(23, 1.9, sigma, K_MIN, K_MAX)
    got = rs.cell_average_sums(cell_ids, to_xy, kx, ky, phase, amps, children=16,
                               block=10)
    kids = (cell_ids[:, None] * 16 + np.arange(16, dtype=np.int64)[None, :]).ravel()
    lon, lat = healpix_geo.nested.healpix_to_lonlat(kids, cfg.LEVEL + 2,
                                                    ellipsoid="WGS84")
    x, y = to_xy(np.asarray(lon, dtype=np.float64), np.asarray(lat, dtype=np.float64))
    kw = dict(beta=1.9, k_min=K_MIN, k_max=K_MAX, seed=23)
    want = sup.synthetic_field(x, y, **kw).reshape(-1, 16).mean(axis=1)
    assert np.array_equal(got[0], want)
    want = sup.synthetic_field(x, y, psf_sigma_m=sigma, **kw).reshape(-1, 16).mean(axis=1)
    assert np.array_equal(got[1], want)
    # one child: the field at the cell centre
    centre = rs.cell_average_sums(cell_ids, to_xy, kx, ky, phase, amps, children=1)
    lon, lat = healpix_geo.nested.healpix_to_lonlat(cell_ids, cfg.LEVEL,
                                                    ellipsoid="WGS84")
    x, y = to_xy(np.asarray(lon, dtype=np.float64), np.asarray(lat, dtype=np.float64))
    assert np.array_equal(centre[0], sup.synthetic_field(x, y, **kw))


def test_noise_levels_of_one_seed_share_their_draw():
    """A noise level is a multiple of the same standard normal sample, so
    two noise levels of a realisation are paired."""
    a = np.random.default_rng(24).normal(0.0, 0.01, 1000)
    b = np.random.default_rng(24).normal(0.0, 0.02, 1000)
    assert np.allclose(b, 2.0 * a, rtol=1e-14, atol=0.0)


def test_design_is_a_star_around_the_published_point():
    cases = rs.design()
    assert len(cases) == len(set(cases))
    first = rs.SEEDS[0]
    assert first == rs.PUBLISHED["seed"] and rs.PUBLISHED["lam"] in rs.LAMBDAS
    for noise in (0.0, 1.0):
        assert (first, 0.0, noise) in cases
        for seed in rs.SEEDS:
            assert (seed, 0.0, noise) in cases
        for off in rs.SLOPE_OFFSETS:
            assert (first, off, noise) in cases
    for noise in rs.NOISE_SCALES:
        assert (first, 0.0, noise) in cases
    # nothing but the star: another seed moves neither the slope nor the noise
    for seed, off, noise in cases:
        if seed != first:
            assert off == 0.0 and noise in (0.0, 1.0)
        if off != 0.0:
            assert noise in (0.0, 1.0)
    n = 2 * len(rs.SEEDS) + 2 * (len(rs.SLOPE_OFFSETS) - 1) + (len(rs.NOISE_SCALES) - 2)
    assert len(cases) == n
    assert rs.stage_of(first, 0.0, 1.0) == ["seeds", "slope", "noise"]
    assert rs.stage_of(rs.SEEDS[1], 0.0, 0.0) == ["seeds"]
    assert rs.stage_of(first, 0.5, 1.0) == ["slope"]
    assert rs.stage_of(first, 0.0, 2.0) == ["noise"]


def _rows():
    """Two regions, two seeds, one damping, at one noise: known recoveries."""
    rec = {("region__urban__a", 23): 0.20, ("region__urban__a", 101): 0.10,
           ("region__water__b", 23): 0.05, ("region__water__b", 101): -0.25}
    rows = []
    for (scene, seed), r in rec.items():
        blur = 0.01
        base = dict(scene=scene, seed=seed, slope_offset=0.0, noise_scale=1.0,
                    blur_error=blur, observed_std=0.05, children=16)
        rows.append(dict(base, kernel="psf", lam=1e-3, e_latent=(1 - r) * blur,
                         e_observed=0.004, seconds=1.0))
        rows.append(dict(base, kernel="clough_tocher", lam=np.nan,
                         e_latent=1.05 * blur, e_observed=0.003, seconds=1.0))
    return rs.with_recovery(pd.DataFrame(rows))


def test_recovery_and_its_digest():
    df = _rows()
    g = rs.select(df, "psf", 1e-3, 23, 0.0, 1.0)
    d = rs.digest(g)
    assert d["n"] == 2 and d["positive"] == 2
    assert d["median"] == pytest.approx(0.125)
    assert d["by_class"] == {"urban": pytest.approx(0.20), "water": pytest.approx(0.05)}
    # Clough--Tocher keeps the blur: its recovery cannot be positive here
    assert (rs.select(df, "clough_tocher").recovery < 0).all()


def test_across_seeds_counts_signs_and_spread():
    a = rs.across_seeds(_rows(), 1e-3, 1.0)
    assert a["seeds"] == [23, 101]
    assert a["per_seed"][23]["positive"] == 2 and a["per_seed"][101]["positive"] == 1
    assert a["positive_range"] == [1, 2]
    assert a["median_range"] == [pytest.approx(-0.075), pytest.approx(0.125)]
    assert a["regions_positive_on_every_seed"] == 1
    assert a["regions_positive_on_no_seed"] == 0
    assert a["regions_of_mixed_sign"] == 1
    assert a["spread_over_seeds"]["max"] == pytest.approx(0.30)
    assert a["spread_over_seeds"]["region_of_max"] == "region__water__b"
    assert a["class_median_range"]["water"] == [pytest.approx(-0.25),
                                               pytest.approx(0.05)]


def test_against_clough_tocher_is_paired():
    d = rs.against_clough_tocher(_rows(), 1e-3, 1.0)
    assert d["pairs"] == 4 and d["regions"] == 2
    # the PSF-aware tile is closer whenever (1 - r) < 1.05, here on the four
    # pairs but one (r = -0.25 gives 1.25), which also takes the median of
    # its region above one
    assert d["psf_closer"] == 3
    assert d["regions_psf_closer"] == 1


def test_plan_keeps_the_arms_to_the_subset():
    """Every region gets the seeds at the published damping; the slope, the
    noise and the other dampings go to the regions that carry the arms."""
    plain, armed = rs.plan(False), rs.plan(True)
    assert [c[:3] for c in plain] == [(s, 0.0, n) for s in rs.SEEDS for n in (0.0, 1.0)]
    assert all(c[3] == (rs.PUBLISHED["lam"],) for c in plain)
    assert [c[:3] for c in armed] == rs.design()
    first = rs.SEEDS[0]
    for seed, off, noise, lams in armed:
        centre = seed == first and off == 0.0
        assert lams == (tuple(rs.LAMBDAS) if centre else (rs.PUBLISHED["lam"],))
    # the plain cases are the armed ones, with their published damping
    assert {c[:3] for c in plain} <= {c[:3] for c in armed}


def test_sensitivity_scenes_are_the_first_of_each_class():
    scenes = ["region__water__b", "region__water__a", "region__water__c",
              "region__urban__x", "region__forest__f"]
    assert rs.sensitivity_scenes(scenes, per_class=2) == [
        "region__forest__f", "region__urban__x", "region__water__a",
        "region__water__b"]
