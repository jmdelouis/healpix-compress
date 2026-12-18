"""A common reference is common only on a common mask.

Until the review of 18 December 2026 the comparison against the observation
scored the HEALPix tile on the eroded intersection of the two footprints and
the native crop on its whole square: the native sweep carried a column
`rmse_common` that was a copy of its within-representation error, and the
analysis read the common column on the HEALPix side only. These tests pin the
three places where that could come back.

    pytest test/test_common_mask.py
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import common_reference  # noqa: E402
import paper_config as cfg  # noqa: E402
import paper_stats as st  # noqa: E402
import update_paper_numbers as upn  # noqa: E402

healpix_geo = pytest.importorskip("healpix_geo")
zorder = pytest.importorskip("hcc.compression.zorder")


@pytest.fixture(scope="module")
def cr():
    """A level-20 tile and a north-aligned 10 m lattice laid over its centre.

    No Sentinel-2 data is needed: the geometry alone decides the mask. The
    lattice is the size of a native crop, so the tile covers only part of it,
    as in the paper (73 to 81 % after erosion).
    """
    parent_level = cfg.LEVEL - int(round(math.log2(cfg.TILE_SIDE)))
    parent = int(healpix_geo.nested.lonlat_to_healpix(
        np.array([2.35]), np.array([20.0]), parent_level,
        ellipsoid="WGS84")[0])
    cell_ids = parent * cfg.N_CHILDREN + np.arange(cfg.N_CHILDREN, dtype=np.int64)
    lon, lat = healpix_geo.nested.healpix_to_lonlat(
        cell_ids.astype(np.uint64), cfg.LEVEL, ellipsoid="WGS84")
    lon0, lat0 = float(np.mean(lon)), float(np.mean(lat))
    n, step = cfg.UTM_SIDE_PX, cfg.NATIVE_PIXEL_M
    off = (np.arange(n) - (n - 1) / 2.0) * step
    dlat = np.degrees(off / 6_371_000.0)
    dlon = np.degrees(off / (6_371_000.0 * math.cos(math.radians(lat0))))
    utm_lon, utm_lat = np.meshgrid(lon0 + dlon, lat0 - dlat)
    return common_reference.CommonReference(cell_ids, utm_lon, utm_lat,
                                            mode="nearest")


def _rms(a):
    return float(np.sqrt(np.mean(np.square(np.asarray(a, dtype=np.float64)))))


def test_mask_is_partial_and_identified(cr):
    assert 0.2 < cr.mask_fraction < 1.0
    assert cr.mask_pixels == int(cr.mask.sum())
    assert len(cr.mask_id) == 12


def test_error_outside_the_mask_scores_zero_on_both_grids(cr):
    rng = np.random.default_rng(0)

    # native branch: the reconstruction differs from the observation only
    # outside the mask
    obs = rng.normal(size=cr.shape).astype(np.float32)
    recon = obs + np.where(cr.mask, 0.0, 0.3).astype(np.float32)
    assert _rms(recon - obs) > 0.1                       # a real error ...
    utm = cr.score("utm", recon, obs)
    assert utm["rmse_common"] == 0.0                     # ... none of it common

    # HEALPix branch: the decoded tile differs from the stored one only in
    # cells that no pixel of the mask reads
    cells = rng.normal(size=cfg.N_CHILDREN).astype(np.float32)
    read = np.zeros(cfg.N_CHILDREN, dtype=bool)
    read[cr._safe_index[cr.mask]] = True
    assert (~read).any()
    decoded = cells + np.where(read, 0.0, 0.3).astype(np.float32)
    assert _rms(decoded - cells) > 0.01
    hpx = cr.score("hpx", zorder.expand_tile(decoded), cr.predict(cells))
    assert hpx["rmse_common"] == 0.0

    # and the two branches say they were scored on the same mask
    for k in ("common_mask_fraction", "common_mask_pixels", "common_mask_id"):
        assert utm[k] == hpx[k]


def test_error_inside_the_mask_is_charged_on_both_grids(cr):
    rng = np.random.default_rng(1)
    obs = rng.normal(size=cr.shape).astype(np.float32)
    recon = obs + np.where(cr.mask, 0.25, 0.0).astype(np.float32)
    assert cr.score("utm", recon, obs)["rmse_common"] == pytest.approx(0.25, rel=1e-5)

    cells = rng.normal(size=cfg.N_CHILDREN).astype(np.float32)
    decoded = (cells + 0.25).astype(np.float32)
    hpx = cr.score("hpx", zorder.expand_tile(decoded), cr.predict(cells))
    assert hpx["rmse_common"] == pytest.approx(0.25, rel=1e-5)


def _sweep(scene, rmse, rmse_common, fraction, mask_id=None):
    n = len(rmse)
    d = pd.DataFrame(dict(scene=scene, codec="jpeg2000_lossy",
                          total_bytes=np.geomspace(4e5, 4e3, n),
                          rmse=rmse, rmse_common=rmse_common,
                          common_mask_fraction=fraction))
    if mask_id is not None:
        d["common_mask_id"] = mask_id
    return d


def test_a_native_sweep_without_the_mask_is_refused():
    e = np.geomspace(1e-4, 3e-2, 8)
    hpx = _sweep("a", e, 1.3 * e, 0.78)
    # the published state: the common column is a copy, with no mask beside it
    with pytest.raises(SystemExit, match="not scored on the common mask"):
        upn.check_common_mask(hpx, _sweep("a", e, e, np.nan))
    # scored, but on another mask
    with pytest.raises(SystemExit, match="different masks"):
        upn.check_common_mask(hpx, _sweep("a", e, 1.01 * e, 0.80))
    with pytest.raises(SystemExit, match="different mask identifiers"):
        upn.check_common_mask(_sweep("a", e, 1.3 * e, 0.78, "aaaaaaaaaaaa"),
                              _sweep("a", e, 1.01 * e, 0.78, "bbbbbbbbbbbb"))
    assert upn.check_common_mask(hpx, _sweep("a", e, 1.01 * e, 0.78)) == 1


def test_rows_scored_without_a_common_reference_carry_no_common_error():
    row = dict(rmse=1e-3, **common_reference.NO_COMMON)
    assert np.isnan(row["rmse_common"])
    assert not common_reference.scored_on_mask(pd.DataFrame([row]))


def test_both_grids_are_read_in_the_same_error_column(monkeypatch):
    """Sizes, errors and bracketing checks: every native call gets the column."""
    e = np.geomspace(1e-4, 3e-2, 8)
    hpx = _sweep("a", e, 1.3 * e, 0.78)
    utm = _sweep("a", e, 2.0 * e, 0.78)
    seen = []

    def spy(name):
        real = getattr(st, name)

        def wrapped(df, *args, **kwargs):
            col = kwargs.get("rmse_col", args[4] if len(args) > 4 else "rmse")
            seen.append((name, "utm" if df is utm else "hpx", col))
            return real(df, *args, **kwargs)
        monkeypatch.setattr(st, name, wrapped)

    for name in ("best_of_codecs_size", "best_of_codecs_rmse", "oracle_bracketed"):
        spy(name)
    rows, _ = upn._ratio_rows(hpx, utm, ["a"], "rmse_common", ["jpeg2000_lossy"])
    assert {g for _, g, _ in seen} == {"hpx", "utm"}
    assert {c for _, _, c in seen} == {"rmse_common"}

    # and the number that comes out is the one read on the common column:
    # the native curve sits at twice its within-representation error, so the
    # size it needs for a given target is that of half the target on `rmse`
    target = cfg.TARGET_RMSE[2]
    r = next(x for x in rows if x["kind"] == "rmse" and x["target"] == target)
    d = utm[utm.codec == "jpeg2000_lossy"]
    assert r["per_scene"]["a"][2] == pytest.approx(
        st.interp_size_at_rmse(d, target / 2.0, "rmse"), rel=1e-9)
