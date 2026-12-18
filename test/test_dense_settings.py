"""The densified sweep asks the paper's question on files, not on curves.

dense_settings.py encodes both grids on ladders fine enough for the files
themselves to sit at the target error (review of 18 December 2026, point 3).
These tests pin what makes its answer comparable with the published one: the
ladders are the same literals everywhere and span the published ones, the
JPEG 2000 call without the integer cast writes the published file where the
two coincide, and the comparison on encoded files takes, on each grid, the
smallest file within the target and nothing else.

    pytest test/test_dense_settings.py
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import codec_lib  # noqa: E402
import dense_settings as ds  # noqa: E402
import paper_config as cfg  # noqa: E402


def _published(codec, key):
    return [c[key] for c in codec_lib.CODEC_RUNS[codec][1] if key in c]


@pytest.mark.parametrize("codec", list(ds.DENSE))
def test_ladders_are_literals_spanning_the_published_range(codec):
    key, ladder = ds.DENSE[codec]
    assert ladder == sorted(set(ladder))
    # four significant digits: the same decimal literal on every machine
    assert all(float(f"{v:.4g}") == v for v in ladder)
    ratios = np.array(ladder[1:]) / np.array(ladder[:-1])
    assert ratios.max() < 1.06, "a step coarser than the nominal 4 to 5%"
    # the coarse end is the published one, so a region is censored (its
    # coarsest setting still within the target) in both sweeps or in neither
    assert ladder[-1] == max(_published(codec, key))


def test_geometric_keeps_both_ends():
    v = ds.geometric(2.0, 4000.0, 1.04)
    assert v[0] == 2.0 and v[-1] == 4000.0
    assert ds.geometric(0.1, 25.0, 1.04)[-1] == 25.0


def test_jpeg2000_without_the_integer_cast_writes_the_published_file():
    pytest.importorskip("PIL")
    rng = np.random.default_rng(3)
    y, x = np.mgrid[0:256, 0:256]
    tile = (0.2 + 0.05 * np.sin(x / 9.0) * np.cos(y / 13.0)
            + 0.01 * rng.standard_normal((256, 256))).astype(np.float32)
    try:
        a = codec_lib.encode_jpeg2000_lossy(tile, quality=8)
    except Exception as exc:                              # noqa: BLE001
        pytest.skip(f"no JPEG 2000 encoder in this Pillow: {exc}")
    b = ds.encode_jpeg2000_rate(tile, quality=8.0)
    assert a.payload == b.payload
    assert b.config == {"quality": 8.0}
    # a ratio the published adapter would have rounded down to 8 is its own setting
    c = ds.encode_jpeg2000_rate(tile, quality=8.5)
    d = codec_lib.encode_jpeg2000_lossy(tile, quality=9)
    assert d.total_bytes <= c.total_bytes <= a.total_bytes
    assert c.total_bytes != a.total_bytes
    with pytest.raises(ValueError):
        ds.encode_jpeg2000_rate(tile, quality=0.5)


def _sweep(scene, points, codec="jpeg2000_lossy"):
    return pd.DataFrame([dict(scene=scene, codec=codec,
                              config_json=json.dumps(dict(quality=q)),
                              total_bytes=b, err=e) for q, b, e in points])


def test_encoded_takes_the_smallest_file_within_the_target():
    target = 1e-2
    hpx = pd.concat([
        _sweep("a", [(10, 900, 0.004), (20, 500, 0.0099), (30, 300, 0.0101)]),
        # a second codec with a smaller file within the target wins
        _sweep("a", [(1, 450, 0.0098), (2, 200, 0.02)], codec="jpegxl_lossy"),
        _sweep("b", [(10, 800, 0.02)]),              # never within the target
    ], ignore_index=True)
    utm = pd.concat([
        _sweep("a", [(10, 700, 0.005), (20, 480, 0.0100), (30, 100, 0.011)]),
        _sweep("b", [(10, 600, 0.001)]),
    ], ignore_index=True)
    rec = ds._encoded(hpx, utm, ["a", "b"], target, cfg.COMPRESSOR_CODECS)
    assert list(rec) == ["a"], "a region one grid cannot encode within the target is left out"
    h, u = rec["a"]
    assert (h["bytes"], h["codec"], h["err"]) == (450.0, "jpegxl_lossy", 0.0098)
    assert (u["bytes"], u["codec"], u["err"]) == (480.0, "jpeg2000_lossy", 0.0100)
    s = ds._encoded_summary(rec, target)
    assert s["error_over_target_hpx"]["median"] == pytest.approx(0.98)
    assert s["error_over_target_utm"]["median"] == pytest.approx(1.0)
    assert s["error_mismatch"]["max"] == pytest.approx(0.02)
    assert s["codecs_hpx"] == {"jpegxl_lossy": 1}


def test_interpolated_needs_the_target_bracketed_on_both_grids():
    target = 1e-2
    hpx = pd.concat([
        _sweep("a", [(10, 900, 0.005), (20, 400, 0.02)]),
        _sweep("b", [(10, 900, 0.001), (20, 400, 0.002)]),   # coarsest still within
    ], ignore_index=True)
    utm = pd.concat([
        _sweep("a", [(10, 600, 0.005), (20, 300, 0.02)]),
        _sweep("b", [(10, 600, 0.005), (20, 300, 0.02)]),
    ], ignore_index=True)
    got = ds._interpolated(hpx, utm, ["a", "b"], target, cfg.COMPRESSOR_CODECS)
    assert list(got) == ["a"]
    h, u = got["a"]
    # log-log interpolation at the midpoint of the bracket, on both grids
    assert h == pytest.approx(np.sqrt(900 * 400))
    assert u == pytest.approx(np.sqrt(600 * 300))


def test_compare_gives_median_total_and_the_overhead_variant():
    h = [90.0, 110.0, 400.0, 95.0, 120.0]
    u = [100.0, 100.0, 200.0, 100.0, 100.0]
    c = ds._compare(h, u, n_boot=200)
    assert c["n"] == 5 and c["hpx_smaller"] == 2
    assert c["median"] == pytest.approx(1.1)
    assert c["total"] == pytest.approx(815.0 / 600.0)
    assert c["median_at_overhead"] == pytest.approx(1.1 / cfg.GAMMA_UTM)
    assert c["hpx_smaller_at_overhead"] == 4
    assert c["total_ci"][0] <= c["total"] <= c["total_ci"][1]
