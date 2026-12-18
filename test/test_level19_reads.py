"""The two reads at level 19 and the rules of the six-chain comparison.

Run with:  python -m pytest -q test_level19_reads.py

The geometry alone decides a read, so no Sentinel-2 data is needed: a
level-20 tile and a north-aligned 10 m lattice laid over its centre, as in
test_common_mask.py.
"""

import math

import numpy as np
import pandas as pd
import pytest

healpix_geo = pytest.importorskip("healpix_geo")

import common_reference            # noqa: E402
import level19_reads as lr         # noqa: E402
import paper_config as cfg         # noqa: E402


def _geometry(lon_c=2.35, lat_c=20.0):
    parent_level = cfg.LEVEL - int(round(math.log2(cfg.TILE_SIDE)))
    parent = int(healpix_geo.nested.lonlat_to_healpix(
        np.array([lon_c]), np.array([lat_c]), parent_level, ellipsoid="WGS84")[0])
    cell_ids = parent * cfg.N_CHILDREN + np.arange(cfg.N_CHILDREN, dtype=np.int64)
    lon, lat = healpix_geo.nested.healpix_to_lonlat(
        cell_ids.astype(np.uint64), cfg.LEVEL, ellipsoid="WGS84")
    lon = (np.asarray(lon) + 180.0) % 360.0 - 180.0
    lon0, lat0 = float(np.mean(lon)), float(np.mean(lat))
    n, step = cfg.UTM_SIDE_PX, cfg.NATIVE_PIXEL_M
    off = (np.arange(n) - (n - 1) / 2.0) * step
    dlat = np.degrees(off / 6_371_000.0)
    dlon = np.degrees(off / (6_371_000.0 * math.cos(math.radians(lat0))))
    utm_lon, utm_lat = np.meshgrid(lon0 + dlon, lat0 - dlat)
    return cell_ids, utm_lon, utm_lat, (lon0, lat0)


@pytest.fixture(scope="module")
def geo():
    return _geometry()


@pytest.fixture(scope="module")
def reads(geo):
    cell_ids, utm_lon, utm_lat, _ = geo
    return lr.Reads(cell_ids, utm_lon, utm_lat)


def _centres(ids, level):
    lon, lat = healpix_geo.nested.healpix_to_lonlat(
        np.asarray(ids).astype(np.uint64), level, ellipsoid="WGS84")
    return (np.asarray(lon) + 180.0) % 360.0 - 180.0, np.asarray(lat)


def _rms(a, mask):
    return float(np.sqrt(np.mean(np.square(np.asarray(a, dtype=np.float64)[mask]))))


def test_level20_operator_is_the_published_one(geo, reads):
    cell_ids, utm_lon, utm_lat, _ = geo
    cr = common_reference.CommonReference(cell_ids, utm_lon, utm_lat,
                                          mode="bilinear")
    idx, w, _, _ = common_reference.lattice_bilinear(
        cell_ids, cfg.LEVEL, utm_lon, utm_lat, cr._safe_index)
    assert np.array_equal(idx.reshape(cr._bil_idx.shape), cr._bil_idx)
    assert np.array_equal(w.reshape(cr._bil_w.shape), cr._bil_w)
    rng = np.random.default_rng(0)
    cells = rng.normal(size=cfg.N_CHILDREN)
    for r in lr.READS:
        published = common_reference.CommonReference(
            cell_ids, utm_lon, utm_lat, mode=r).predict(cells)
        assert np.array_equal(reads.read(cfg.LEVEL, r, cells), published)


def test_one_mask_for_the_six_chains(reads):
    assert 0.2 < reads.mask_fraction < 1.0
    # no pixel of the mask is read outside the lattice of centres
    assert reads.clamped == {cfg.LEVEL: 0, lr.LEVEL19: 0}
    for level in (cfg.LEVEL, lr.LEVEL19):
        assert 0.45 < reads.offset_q99[level] < 0.55


def test_level19_weights_interpolate(reads):
    w, idx = reads.bil19_w[reads.mask], reads.bil19_idx[reads.mask]
    assert w.min() >= 0.0
    assert np.allclose(w.sum(axis=-1), 1.0, rtol=0, atol=1e-12)
    assert idx.min() >= 0 and idx.max() < lr.N19
    ones = np.ones(lr.N19)
    for r in lr.READS:
        got = reads.read(lr.LEVEL19, r, ones)[reads.mask]
        assert np.allclose(got, 1.0, rtol=0, atol=1e-12)


def test_level19_nearest_is_the_parent_cell(reads):
    rng = np.random.default_rng(1)
    cells20 = rng.normal(size=cfg.N_CHILDREN)
    aggregate = cells20.reshape(-1, 4).mean(axis=1)
    published = reads.near20.read_at_level(cells20, lr.COARSE_DELTA)
    assert np.array_equal(reads.read(lr.LEVEL19, "nearest", aggregate), published)


def test_level19_bilinear_reads_a_plane(geo, reads):
    """A plane sampled at the level-19 centres is read back on the pixels."""
    _, utm_lon, utm_lat, (lon0, lat0) = geo
    k = math.cos(math.radians(lat0))

    def plane(lon, lat):                       # metres east and north, scaled
        return 0.3 + 2e-4 * (lon - lon0) * k * 111_195.0 \
            - 1e-4 * (lat - lat0) * 111_195.0

    lon19, lat19 = _centres(reads.ids19, lr.LEVEL19)
    cells = plane(lon19, lat19)
    truth = plane(utm_lon, utm_lat)
    span = float(np.ptp(truth[reads.mask]))
    err_b = _rms(reads.read(lr.LEVEL19, "bilinear", cells) - truth, reads.mask)
    err_n = _rms(reads.read(lr.LEVEL19, "nearest", cells) - truth, reads.mask)
    assert err_b < 1e-5 * span                 # exact up to the local frame
    assert err_n > 100 * err_b                 # the nearest read jitters


def test_wrong_size_is_refused(reads):
    with pytest.raises(ValueError):
        reads.read(lr.LEVEL19, "bilinear", np.zeros(cfg.N_CHILDREN))
    with pytest.raises(ValueError):
        reads.read(lr.LEVEL19, "cubic", np.zeros(lr.N19))
    with pytest.raises(ValueError):
        reads.read(cfg.LEVEL - 2, "nearest", np.zeros(lr.N19 // 4))


# --- the rules of the comparison ---------------------------------------------
def _curve(scene, codec, k, floor, sizes=(1e4, 3e4, 1e5, 3e5, 1e6)):
    """err^2 = floor^2 + (k / bytes)^2: a coding error on top of a floor."""
    return pd.DataFrame(dict(
        scene=scene, codec=codec, total_bytes=np.asarray(sizes),
        err=[math.hypot(floor, k / b) for b in sizes]))


def test_a_chain_reaches_a_target_only_above_its_floor():
    codecs = ["a"]
    low = _curve("s", "a", k=300.0, floor=2e-3)      # floor below the target
    high = _curve("s", "a", k=300.0, floor=2e-2)     # floor above it
    assert lr.reached(low, ["s"], 1e-2, codecs) == ["s"]
    assert lr.reached(high, ["s"], 1e-2, codecs) == []
    d, per = lr.size_ratio(high, low, ["s"], 1e-2, codecs)
    assert (d["reached_a"], d["reached_b"], d["both"], d["n"]) == (0, 1, 0, 0)
    assert per == {}


def test_size_and_error_ratios_on_known_curves():
    codecs = ["a", "b"]
    scenes = ["s1", "s2", "s3", "s4", "s5"]
    # without a floor err = k / bytes, a straight line in log-log: the size at
    # a target is k / target and the error at a budget k / budget, exactly
    a = pd.concat([_curve(s, "a", k=600.0, floor=0.0) for s in scenes]
                  + [_curve(s, "b", k=900.0, floor=0.0) for s in scenes])
    b = pd.concat([_curve(s, "a", k=400.0, floor=0.0) for s in scenes])
    d, per = lr.size_ratio(a, b, scenes, 1e-2, codecs)
    assert d["n"] == 5 and d["reached_a"] == 5 and d["reached_b"] == 5
    assert d["median"] == pytest.approx(1.5, rel=1e-9)
    assert set(per) == set(scenes)
    budget = 2e5 / cfg.SHARED_RAW
    e, _ = lr.error_ratio(a, b, scenes, budget, codecs)
    assert e["n"] == 5 and e["median"] == pytest.approx(1.5, rel=1e-9)


def test_chains_are_the_three_carriers_under_the_two_reads():
    assert len(lr.CHAINS) == 6
    assert {c.split("/")[0] for c in lr.CHAINS} == set(lr.CARRIERS)
    assert {c.split("/")[1] for c in lr.CHAINS} == set(lr.READS)
    for a, b in lr.PAIRS:
        assert a in lr.CHAINS and b in lr.CHAINS
        assert a.startswith("l19_") and b.startswith("l20/")
