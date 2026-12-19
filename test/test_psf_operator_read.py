"""psf_operator_read.py: the pieces that do not need the sweeps.

The comparison itself reuses level19_reads (tested in test_level19_reads.py)
and paper_stats; what is specific here is the share of the tile's coding
error that the forward operator passes on, the reading of the digest of
update_paper_numbers.py, and the refusal of a sweep in which the operator
fell back to another read.
"""

import json

import numpy as np
import pandas as pd
import pytest

import paper_config as cfg
import psf_operator_read as m


def _sweep(share, floor=1e-5):
    rows = []
    for scene in ("a", "b"):
        for codec in cfg.COMPRESSOR_CODECS:
            for e in (1e-6, 1e-4, 1e-3, 1e-2):
                rows.append(dict(scene=scene, codec=codec, rmse=e,
                                 rmse_common=float(np.hypot(floor, share * e))))
    return pd.DataFrame(rows)


def _floors(floor=1e-5, mode="psf"):
    return pd.DataFrame(dict(scene=["a", "b"], representation_floor_rmse=floor,
                             mode=mode, scale_m=10.6165, support_median=1.0,
                             utm_std_on_mask=0.04))


def test_transmission_recovers_the_share(monkeypatch):
    monkeypatch.setattr(m, "_read", lambda name: _floors())
    t = m.transmission({"psf/operator": _sweep(0.4)}, ["a", "b"])
    assert t["median"] == pytest.approx(0.4, rel=1e-9)
    assert t["lo"] == pytest.approx(0.4) and t["hi"] == pytest.approx(0.4)
    assert set(t["by_codec"]) == set(cfg.COMPRESSOR_CODECS)


def test_transmission_drops_the_settings_at_the_floor(monkeypatch):
    """A setting whose error is the uncoded floor says nothing about coding."""
    monkeypatch.setattr(m, "_read", lambda name: _floors())
    t = m.transmission({"psf/operator": _sweep(0.4)}, ["a", "b"])
    # 1e-6 gives hypot(1e-5, 4e-7), under three floors; the three others stay
    assert t["settings"] == 2 * len(cfg.COMPRESSOR_CODECS) * 3
    assert t["regions"] == 2


def test_transmission_keeps_to_the_scenes_asked(monkeypatch):
    monkeypatch.setattr(m, "_read", lambda name: _floors())
    t = m.transmission({"psf/operator": _sweep(0.7)}, ["a"])
    assert t["regions"] == 1 and t["median"] == pytest.approx(0.7)


def test_paper_protocol_reads_the_digest(tmp_path, monkeypatch):
    monkeypatch.setattr(cfg, "RESULTS_DIR", tmp_path)
    assert m.paper_protocol() == {}
    doc = dict(n_regions=40, gamma_utm=1.3, targets=[
        dict(kind="rmse", target=0.01, bracketed_fraction=0.8, p_holm=1e-4,
             test=dict(n=32, median=0.81, ci_lo=0.76, ci_hi=0.86),
             test_gamma1=dict(n=32, median=1.05, ci_lo=0.99, ci_hi=1.11)),
        dict(kind="budget", target=0.2, bracketed_fraction=0.6, p_holm=None,
             test=dict(n=24, median=14.4, ci_lo=float("nan"), ci_hi=float("nan")),
             test_gamma1=dict(n=24, median=48.8, ci_lo=40.0, ci_hi=55.0))])
    (tmp_path / "paper_numbers_common_psf_psf.json").write_text(json.dumps(doc))
    out = m.paper_protocol()
    assert out["gamma"] == 1.3 and out["n_regions"] == 40
    loose = out["rows"]["rmse 0.01"]
    assert loose["reported"] and loose["median"] == 0.81
    assert loose["median_gamma1"] == 1.05
    held = out["rows"]["budget 0.2"]
    assert not held["reported"]            # 60% bracketed, under the rule
    assert held["ci_lo"] is None           # not a number is written as null


def test_a_fallback_read_is_refused(monkeypatch):
    """The operator must be the one that built the tile, on every region."""
    sweep = _sweep(0.4).assign(config_json="{}", total_bytes=100,
                               common_mask_id="x", common_mask_pixels=10)
    files = {m.PUBLISHED_SWEEP: sweep,
             m.FLOORS["psf/operator"]: _floors(mode="bilinear")}
    monkeypatch.setattr(m, "_read", lambda name: files[name])
    monkeypatch.setattr(m.lr, "_agreement", lambda *a, **k: {})
    native = sweep[["scene", "common_mask_id", "common_mask_pixels"]]
    with pytest.raises(SystemExit, match="fell back"):
        m.check_sweep({"psf/operator": sweep, "native": native})


def test_another_mask_is_refused(monkeypatch):
    sweep = _sweep(0.4).assign(config_json="{}", total_bytes=100,
                               common_mask_id="x", common_mask_pixels=10)
    monkeypatch.setattr(m, "_read", lambda name: sweep)
    monkeypatch.setattr(m.lr, "_agreement", lambda *a, **k: {})
    native = sweep[["scene", "common_mask_id", "common_mask_pixels"]] \
        .assign(common_mask_id="y")
    with pytest.raises(SystemExit, match="same mask"):
        m.check_sweep({"psf/operator": sweep, "native": native})
