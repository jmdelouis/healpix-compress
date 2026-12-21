"""How far the 3.5% threshold of the PSF chain depends on codec selection
(review of 21 December 2026, version 5).

Table X (table_psf_operator_sizes) gives the PSF-aware level-20 tile, read
through its forward operator and scored against the Sentinel-2 observation,
as a ratio of summed bytes over native UTM. Each grid and each region takes
the codec that is smallest at the target. An archive may instead impose one
codec on both grids. This script recomputes the total at the loosest target
with each codec imposed on both grids, on the regions where every codec and
the free choice bracket the target on both grids, so that every row is read
on the same regions. It also measures how the threshold of the free choice
moves when one region or one land-cover class is left out of the regions of
Table X.

The overhead at which the two grids reach parity in total bytes is the
total minus one (the native side is the denominator).

Inputs are the sweep files update_paper_numbers.py reads for
--metric common --resampler psf --cr-mode psf; nothing is re-encoded.

Usage
-----
    python psf_codec_totals.py
Writes results/psf_codec_totals.json and results/psf_codec_totals.md.
"""

from __future__ import annotations

import json

import numpy as np

import paper_config as cfg
import paper_stats as st
from update_paper_numbers import load

TARGET = 1e-2
N_BOOT = 10000
SEED = 0


def _class(scene: str) -> str:
    return scene.split("__")[1]


def _total(h, u, rng):
    h, u = np.asarray(h, float), np.asarray(u, float)
    idx = rng.integers(0, len(h), size=(N_BOOT, len(h)))
    bs = h[idx].sum(axis=1) / u[idx].sum(axis=1)
    return dict(n=int(len(h)), total=float(h.sum() / u.sum()),
                total_ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                threshold=float(h.sum() / u.sum() - 1.0),
                total_over_gamma=float(h.sum() / u.sum() / cfg.GAMMA_UTM))


def main() -> int:
    hpx, utm, scenes, rmse_col = load("common", "psf", "psf")
    codecs = [c for c in cfg.COMPRESSOR_CODECS
              if c in set(hpx.codec) and c in set(utm.codec)]

    def sub(df, s, c):
        return df[(df.scene == s) & (df.codec == c)]

    # Free choice, as in Table X: smallest codec per grid and region, the
    # codec each side picks bracketing the target on both grids.
    free = {}
    for s in scenes:
        if not (st.oracle_bracketed(hpx, s, codecs, TARGET, "rmse", rmse_col)
                and st.oracle_bracketed(utm, s, codecs, TARGET, "rmse", rmse_col)):
            continue
        h = st.best_of_codecs_size(hpx, s, codecs, TARGET, rmse_col=rmse_col)
        u = st.best_of_codecs_size(utm, s, codecs, TARGET, rmse_col=rmse_col)
        if np.isfinite(h) and np.isfinite(u) and u > 0:
            free[s] = (h, u)
    # One codec on both grids: the pair enters if that codec brackets the
    # target on both grids, as in the fixed-codec table.
    fixed = {}
    for c in codecs:
        fixed[c] = {}
        for s in scenes:
            dh, du = sub(hpx, s, c), sub(utm, s, c)
            if not (st.bracketed_size_at_rmse(dh, TARGET, rmse_col)
                    and st.bracketed_size_at_rmse(du, TARGET, rmse_col)):
                continue
            h = st.interp_size_at_rmse(dh, TARGET, rmse_col)
            u = st.interp_size_at_rmse(du, TARGET, rmse_col)
            if np.isfinite(h) and np.isfinite(u) and u > 0:
                fixed[c][s] = (h, u)
    # Codecs that bracket the target on too few regions to be read on a
    # shared set are reported apart, on their own regions.
    min_n = int(np.ceil(cfg.MIN_BRACKETED * len(scenes)))
    shared_codecs = [c for c in codecs if len(fixed[c]) >= min_n]
    common = sorted(set(free).intersection(*(set(fixed[c]) for c in shared_codecs)))

    rng = np.random.default_rng(SEED)
    out = dict(target=TARGET, gamma_utm=cfg.GAMMA_UTM, n_regions=len(scenes),
               min_regions=min_n, codecs=codecs, shared_codecs=shared_codecs,
               common_regions=common)
    out["free_all"] = _total([free[s][0] for s in free], [free[s][1] for s in free], rng)
    out["free_common"] = _total([free[s][0] for s in common],
                                [free[s][1] for s in common], rng)
    out["fixed_common"] = {c: _total([fixed[c][s][0] for s in common],
                                     [fixed[c][s][1] for s in common], rng)
                           for c in shared_codecs}
    out["fixed_own"] = {c: _total([v[0] for v in fixed[c].values()],
                                  [v[1] for v in fixed[c].values()], rng)
                        for c in codecs if fixed[c]}

    # Stability of the free-choice threshold on the regions of Table X.
    keys = sorted(free)
    h = np.array([free[s][0] for s in keys])
    u = np.array([free[s][1] for s in keys])
    loo = [float((h.sum() - h[i]) / (u.sum() - u[i]) - 1.0) for i in range(len(keys))]
    classes = sorted({_class(s) for s in keys})
    lco = {}
    for k in classes:
        m = np.array([_class(s) != k for s in keys])
        lco[k] = float(h[m].sum() / u[m].sum() - 1.0)
    urban = np.array([_class(s) == "urban" for s in keys])
    out["stability"] = dict(
        n=len(keys), leave_one_out=[min(loo), max(loo)],
        leave_class_out=lco,
        leave_class_out_range=[min(lco.values()), max(lco.values())],
        urban_share_of_utm_bytes=float(u[urban].sum() / u.sum()))

    (cfg.RESULTS_DIR / "psf_codec_totals.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8")
    lines = [f"# PSF chain at RMSE {TARGET:g}: total bytes by codec choice", "",
             f"Shared regions: {len(common)} of {len(scenes)} "
             f"(codecs read on them: {', '.join(shared_codecs)})", "",
             "| codec | n | total | 95% CI | threshold | total / gamma |",
             "|---|---|---|---|---|---|"]

    def row(name, t):
        lo, hi = t["total_ci"]
        return (f"| {name} | {t['n']} | {t['total']:.3f} | {lo:.3f}-{hi:.3f} | "
                f"{100 * t['threshold']:.1f}% | {t['total_over_gamma']:.3f} |")
    lines.append(row("free choice (Table X regions)", out["free_all"]))
    lines.append(row("free choice (shared regions)", out["free_common"]))
    for c, t in out["fixed_common"].items():
        lines.append(row(f"{c} (shared regions)", t))
    for c, t in out["fixed_own"].items():
        if c not in shared_codecs:
            lines.append(row(f"{c} (own regions, below coverage)", t))
    s = out["stability"]
    lines += ["", f"Leave one region out ({s['n']} regions): threshold "
              f"{100 * s['leave_one_out'][0]:.2f}% to {100 * s['leave_one_out'][1]:.2f}%",
              "Leave one class out: " + ", ".join(
                  f"{k} {100 * v:.2f}%" for k, v in s["leave_class_out"].items()),
              f"Urban share of the native bytes: {100 * s['urban_share_of_utm_bytes']:.1f}%"]
    md = "\n".join(lines) + "\n"
    (cfg.RESULTS_DIR / "psf_codec_totals.md").write_text(md, encoding="utf-8")
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
