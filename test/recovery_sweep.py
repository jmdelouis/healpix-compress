"""The synthetic recovery control over realisations, slope, noise and damping.

Why
---
Appendix B of the paper measures each transfer against the field it answers
to, on a synthetic scene in which the latent field is known
(resampling_error.py): the Clough--Tocher tile against the observed field,
the PSF-aware tile against the latent one, and the share of the instrument
blur the second recovers. That measurement rests on one realisation of the
field per region (seed 23), on the spectral slope fitted to the region, on
the noise read off its imagery and on one damping of the PSF-aware solve,
1e-3, while the conversion chain of the large-scale trial runs at 0.1. The
review of 18 December 2026 (experiment C4) asks what one realisation is
worth and how the result moves with the slope, the noise and the damping.

What
----
The measurement of resampling_error.py, with its geometry, its noise
estimate, its estimand (the average of the field over the sixteen level-22
children of each cell) and its transfers, repeated over

    SEEDS          realisations of the field; each is given to both
                   transfers, at every noise level and damping, so every
                   comparison is paired;
    SLOPE_OFFSETS  the slope fitted to each region, lowered and raised;
    NOISE_SCALES   multiples of the noise measured on each region's imagery;
    LAMBDAS        the Tikhonov damping of the PSF-aware transfer.

The design is a star around the published point, not a full grid, and it
has two parts, because one PSF-aware solve takes one to two minutes:

    on every region      every seed at the fitted slope, without noise and
                         at the measured noise, at the published damping;
    on a subset          (SENSITIVITY_PER_CLASS regions of each class, the
                         first in alphabetical order) the two other slopes
                         and the two other noise levels on the published
                         seed, and every damping at the fitted slope.

The published point (seed 23, fitted slope, noise 0 and 1, damping 1e-3) is
part of it on every region, and its rows are compared with
resampling_error.csv and resampling_error_noise0.csv.

The plane waves of a realisation do not depend on the slope or on the
response, which only scale their amplitudes, so the field of one seed is
evaluated once for every slope, blurred or not. The sums are accumulated in
the order of support_controls.synthetic_field and are equal to it bit for
bit (test_recovery_sweep.py).

Usage
-----
    python recovery_sweep.py --jobs 6            # measure (resumable), analyse
                                                 # (6 to 10 GB per worker)
    python recovery_sweep.py --analyse-only
    python recovery_sweep.py --regions region__urban__paris --seeds 23

Outputs, under results/:
    recovery_sweep_parts/<scene>.csv   one part per region
    recovery_sweep.csv                 every measurement
    recovery_sweep_summary.json/.md    the tables
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np
import pandas as pd

import paper_config as cfg
import build_tiles
import region_sites
import resampling_error as rerr
import support_controls as sup

SEEDS = (23, 101, 202)                # 23 is the published realisation
SLOPE_OFFSETS = (-0.5, 0.0, 0.5)      # added to each region's fitted slope
NOISE_SCALES = (0.0, 0.5, 1.0, 2.0)   # multiples of the measured noise
LAMBDAS = (1e-3, 1e-2, 1e-1)
PUBLISHED = dict(seed=23, slope_offset=0.0, lam=1e-3)
SENSITIVITY_PER_CLASS = 2             # regions that carry the slope, noise
                                      # and damping arms, per class
CHILDREN = 16
HALO_PX = 32

PARTS_DIR = cfg.RESULTS_DIR / "recovery_sweep_parts"
SWEEP_CSV = cfg.RESULTS_DIR / "recovery_sweep.csv"
SUMMARY_JSON = cfg.RESULTS_DIR / "recovery_sweep_summary.json"
SUMMARY_MD = cfg.RESULTS_DIR / "recovery_sweep_summary.md"


# --- the design --------------------------------------------------------------
def design(seeds=SEEDS, offsets=SLOPE_OFFSETS, noises=NOISE_SCALES):
    """(seed, slope offset, noise scale) of every measured case, in order."""
    first = seeds[0]
    cases = [(s, 0.0, n) for s in seeds for n in (0.0, 1.0)]
    cases += [(first, o, n) for o in offsets if o != 0.0 for n in (0.0, 1.0)]
    cases += [(first, 0.0, n) for n in noises if n not in (0.0, 1.0)]
    return cases


def sensitivity_scenes(scenes, per_class=SENSITIVITY_PER_CLASS):
    """The regions that carry the three arms: the first of each class."""
    out, seen = [], {}
    for s in sorted(scenes):
        cls = s.split("__")[1]
        if seen.get(cls, 0) < per_class:
            seen[cls] = seen.get(cls, 0) + 1
            out.append(s)
    return out


def plan(arms, seeds=SEEDS, lambdas=LAMBDAS, offsets=SLOPE_OFFSETS,
         noises=NOISE_SCALES):
    """The cases of one region, each with the dampings it is solved at.

    Without the arms: every seed at the fitted slope, noise 0 and 1, at the
    published damping (or at the only one asked for). With them: the full
    star of design(), and every damping on the published seed at the fitted
    slope.
    """
    first = seeds[0]
    one = tuple(l for l in lambdas if np.isclose(l, PUBLISHED["lam"])) or tuple(lambdas[:1])
    if not arms:
        return [(s, 0.0, n, one) for s in seeds for n in (0.0, 1.0)]
    return [(s, o, n, tuple(lambdas) if (s == first and o == 0.0) else one)
            for s, o, n in design(seeds, offsets, noises)]


def stage_of(seed, offset, noise, first=SEEDS[0]):
    """Which arms of the star a case belongs to (the centre belongs to all)."""
    out = []
    if offset == 0.0 and noise in (0.0, 1.0):
        out.append("seeds")
    if seed == first and noise in (0.0, 1.0):
        out.append("slope")
    if seed == first and offset == 0.0:
        out.append("noise")
    return out


# --- the field ---------------------------------------------------------------
def wave_sums(px, py, kx, ky, phase, amps, chunk=1 << 18):
    """sum_i amps[j, i] cos(kx_i x + ky_i y + phase_i), for every row j.

    The accumulation of support_controls.synthetic_field, mode by mode and
    in the same order, so each row equals that function's output bit for
    bit; the cosines, which are the whole cost, are shared by the rows.
    """
    x = np.asarray(px, dtype=np.float64).ravel()
    y = np.asarray(py, dtype=np.float64).ravel()
    amps = np.atleast_2d(np.asarray(amps, dtype=np.float64))
    out = np.zeros((amps.shape[0], x.size), dtype=np.float64)
    for a in range(0, x.size, chunk):
        xs, ys = x[a:a + chunk], y[a:a + chunk]
        buf, tmp = np.empty_like(xs), np.empty_like(xs)
        acc = out[:, a:a + chunk]
        for i in range(kx.size):
            np.multiply(xs, kx[i], out=buf)
            np.multiply(ys, ky[i], out=tmp)
            buf += tmp
            buf += phase[i]
            np.cos(buf, out=buf)
            for j in range(amps.shape[0]):
                np.multiply(buf, amps[j, i], out=tmp)
                acc[j] += tmp
    return out


def cell_average_sums(cell_ids, to_xy, kx, ky, phase, amps, children=CHILDREN,
                      block=1 << 14):
    """The same sums, averaged over the children of each cell.

    `to_xy(lon, lat)` gives the positions in the frame of the field. With
    one child the field is sampled at the cell centre.
    """
    import healpix_geo
    cell_ids = np.asarray(cell_ids, dtype=np.int64)
    amps = np.atleast_2d(np.asarray(amps, dtype=np.float64))
    depth = int(round(math.log(children, 4))) if children > 1 else 0
    n = 4 ** depth
    out = np.empty((amps.shape[0], cell_ids.size), dtype=np.float64)
    for a in range(0, cell_ids.size, block):
        ids = cell_ids[a:a + block]
        kids = (ids[:, None] * n + np.arange(n, dtype=np.int64)[None, :]).ravel()
        lon, lat = healpix_geo.nested.healpix_to_lonlat(
            kids, cfg.LEVEL + depth, ellipsoid="WGS84")
        x, y = to_xy(np.asarray(lon, dtype=np.float64),
                     np.asarray(lat, dtype=np.float64))
        v = wave_sums(x, y, kx, ky, phase, amps)
        out[:, a:a + block] = v.reshape(amps.shape[0], -1, n).mean(axis=2)
    return out


def amplitudes(seed, beta, sigma, k_min, k_max):
    """Wave vectors and phases of a seed, and the amplitudes of one slope,
    latent (row 0) and seen through a Gaussian response (row 1)."""
    kw = dict(k_min=k_min, k_max=k_max, seed=seed)
    k, theta, phase, a_latent = sup.synthetic_modes(beta=beta, **kw)
    _, _, _, a_observed = sup.synthetic_modes(beta=beta, psf_sigma_m=sigma, **kw)
    return k * np.cos(theta), k * np.sin(theta), phase, np.stack([a_latent, a_observed])


# --- one region --------------------------------------------------------------
def rmse(a, b):
    d = np.asarray(a, dtype=np.float64) - np.asarray(b, dtype=np.float64)
    return float(np.sqrt(np.mean(d ** 2)))


def part_path(scene):
    return PARTS_DIR / f"{scene}.csv"


def run_region(scene, cases, lambdas=LAMBDAS, spectrum=None, children=CHILDREN,
               force=False, log=None):
    """Every case of one region. Returns the rows; writes the part.

    A case is (seed, slope offset, noise scale) or, from plan(), the same
    with the dampings it is solved at; `lambdas` serves the cases without.
    """
    if part_path(scene).exists() and not force:
        return None
    say = log or (lambda *_: None)
    t0 = time.time()
    store = cfg.REGION_DIR / f"{scene}_data.zarr"
    w = build_tiles.tile_subwindow(scene, store, halo_px=HALO_PX)
    cand, to_crs = w["cand"], w["to_crs"]
    sub_lon, sub_lat = w["sub_lon"], w["sub_lat"]
    cell_ids = np.asarray(cand["cell_ids"], dtype=np.int64)
    crop = np.asarray(build_tiles.load_tile(scene)[2], dtype=np.float64)
    sx, sy = to_crs.transform(sub_lon, sub_lat)
    x0, y0 = float(np.mean(cand["cx"])), float(np.mean(cand["cy"]))
    src_x, src_y = np.asarray(sx) - x0, np.asarray(sy) - y0

    def to_xy(lon, lat):
        x, y = to_crs.transform(lon, lat)
        return np.asarray(x) - x0, np.asarray(y) - y0

    beta0, fwhm = rerr.scene_parameters(scene, spectrum)
    sigma = sup.psf_sigma_from_fwhm(fwhm)
    k_min = 2.0 * math.pi / cfg.TILE_SIDE_M
    k_max = math.pi / cfg.DELTA_EQ
    crop_std = float(np.std(crop[np.isfinite(crop)]))
    noise_unit = rerr.estimate_noise(crop)

    # The operators depend on the geometry and on the response width alone,
    # so one of each serves every case. The PSF-aware one is built with the
    # width that blurred the field (resampling_error.transfer_cells).
    ops = {"clough_tocher": build_tiles.make_resampler(
               "clough_tocher", sub_lon, sub_lat, cell_ids, verbose=False),
           "psf": build_tiles.make_resampler(
               "psf", sub_lon, sub_lat, cell_ids, verbose=False,
               sigma_m=2.0 * sigma)}
    say(f"{scene}: geometry and operators {time.time() - t0:.0f} s")

    def transfer(kernel, obs, lam=None):
        res = (ops[kernel].resample(obs, lam=lam) if kernel == "psf"
               else ops[kernel].resample(obs))
        return build_tiles.complete_block(
            np.asarray(res.cell_ids, dtype=np.int64).ravel(),
            np.asarray(res.cell_data, dtype=np.float64).ravel(), cell_ids)

    rows = []
    for seed in dict.fromkeys(c[0] for c in cases):
        mine = [c for c in cases if c[0] == seed]
        offsets = list(dict.fromkeys(c[1] for c in mine))
        t1 = time.time()
        sets = [amplitudes(seed, beta0 + o, sigma, k_min, k_max) for o in offsets]
        kx, ky, phase = sets[0][:3]
        amps = np.concatenate([s[3] for s in sets])          # latent, observed, ...
        cells = cell_average_sums(cell_ids, to_xy, kx, ky, phase, amps, children)
        clean = wave_sums(src_x, src_y, kx, ky, phase, amps[1::2])
        say(f"{scene}: seed {seed}, {len(offsets)} slope(s), field "
            f"{time.time() - t1:.0f} s")
        for j, off in enumerate(offsets):
            obs_clean = clean[j]
            gain = crop_std / (float(np.std(obs_clean)) or 1.0)
            obs_clean = obs_clean * gain
            latent = cells[2 * j] * gain
            observed = cells[2 * j + 1] * gain
            blur = rmse(observed, latent)
            base = dict(scene=scene, seed=int(seed), slope_offset=float(off),
                        beta=float(beta0 + off), beta_fitted=float(beta0),
                        psf_fwhm_m=float(fwhm), children=int(children),
                        gain=gain, blur_error=blur,
                        latent_std=float(np.std(latent)),
                        observed_std=float(np.std(observed)),
                        noise_measured=noise_unit,
                        noise_measured_frac_of_std=noise_unit
                        / (float(np.std(obs_clean)) or 1.0))
            for case in [c for c in mine if c[1] == off]:
                noise = case[2]
                lams = case[3] if len(case) > 3 else lambdas
                noise_std = noise_unit * float(noise)
                rng = np.random.default_rng(seed + 1)
                obs = obs_clean + (rng.normal(0.0, noise_std, obs_clean.shape)
                                   if noise_std > 0 else 0.0)
                obs = np.asarray(obs, dtype=np.float64)
                runs = [("clough_tocher", None)] + [("psf", lam) for lam in lams]
                for kernel, lam in runs:
                    t2 = time.time()
                    val, n_filled = transfer(kernel, obs, lam)
                    rows.append(dict(
                        base, noise_scale=float(noise), noise_std=noise_std,
                        kernel=kernel, lam=(np.nan if lam is None else float(lam)),
                        e_observed=rmse(val, observed), e_latent=rmse(val, latent),
                        cells_filled=int(n_filled),
                        seconds=round(time.time() - t2, 2)))
        say(f"{scene}: seed {seed} done {time.time() - t1:.0f} s")

    PARTS_DIR.mkdir(parents=True, exist_ok=True)
    tmp = part_path(scene).with_suffix(".tmp")
    pd.DataFrame(rows).to_csv(tmp, index=False)
    os.replace(tmp, part_path(scene))
    return rows


def _worker(args):
    scene, cases, lambdas, force, verbose = args
    t0 = time.time()
    try:
        import torch
        torch.set_num_threads(1)
    except Exception:                                     # noqa: BLE001
        pass
    spec_path = cfg.RESULTS_DIR / "support_controls_spectrum.csv"
    spectrum = pd.read_csv(spec_path) if spec_path.exists() else None
    log = (lambda m: print("    " + m, flush=True)) if verbose else None
    try:
        rows = run_region(scene, cases, lambdas, spectrum, force=force, log=log)
        return scene, (None if rows is None else len(rows)), None, time.time() - t0
    except Exception as exc:                              # noqa: BLE001
        return scene, 0, f"{type(exc).__name__}: {exc}", time.time() - t0


def scenes_available():
    scenes = [s for s in region_sites.load_sites()["scene"]
              if (cfg.REGION_DIR / f"{s}_data.zarr").exists()
              and build_tiles.tile_path(s).exists()]
    drop = set(cfg.window_mismatched_scenes())
    return [s for s in scenes if s not in drop]


def measure(scenes, cases, lambdas, jobs, force, verbose):
    """`cases` is one list for every region, or a dict of lists by region."""
    todo = [(s, cases[s] if isinstance(cases, dict) else cases, lambdas, force,
             verbose) for s in scenes]
    failures = []

    def report(i, scene, n, err, dt):
        state = f"FAILED {err}" if err else ("cached" if n is None else f"{n} rows")
        print(f"[{i:>2}/{len(todo)}] {scene}: {state} ({dt:.0f} s)", flush=True)
        if err:
            failures.append((scene, err))

    if jobs > 1:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(jobs) as pool:
            for i, res in enumerate(pool.imap_unordered(_worker, todo), 1):
                report(i, *res)
    else:
        for i, item in enumerate(todo, 1):
            report(i, *_worker(item))
    return failures


def assemble():
    parts = sorted(PARTS_DIR.glob("region__*.csv"))
    if not parts:
        raise SystemExit(f"no part under {PARTS_DIR}; run the measurement first")
    df = pd.concat([pd.read_csv(p, float_precision="round_trip") for p in parts],
                   ignore_index=True)
    df.to_csv(SWEEP_CSV, index=False)
    print(f"{len(df)} rows from {len(parts)} region(s) -> {SWEEP_CSV.name}")
    return df


# --- analysis ----------------------------------------------------------------
def with_recovery(df):
    """Add the recovery fraction of the companion study, per row.

    1 - e / blur with e the error against the latent field: the share of
    the instrument blur a reconstruction removes. It is formed per region
    and realisation (resampling_error.latex_table) and is defined for both
    transfers; Clough--Tocher, which keeps the blur and carries the noise,
    cannot have a positive one.
    """
    df = df.copy()
    df["recovery"] = 1.0 - df.e_latent / df.blur_error
    df["cls"] = df.scene.str.split("__").str[1]
    return df


def _same(a, b):
    return bool(np.isclose(float(a), float(b), rtol=1e-12, atol=0.0))


def select(df, kernel="psf", lam=None, seed=None, offset=None, noise=None):
    m = df.kernel == kernel
    if lam is not None:
        m &= np.isclose(df.lam, lam, rtol=1e-9)
    if seed is not None:
        m &= df.seed == seed
    if offset is not None:
        m &= np.isclose(df.slope_offset, offset)
    if noise is not None:
        m &= np.isclose(df.noise_scale, noise)
    return df[m]


def digest(g):
    """Recovery over the regions of one case."""
    r = g.set_index("scene").recovery
    return dict(n=int(r.size), positive=int((r > 0).sum()),
                median=float(r.median()), lo=float(r.min()), hi=float(r.max()),
                by_class={c: float(v) for c, v in
                          g.groupby("cls").recovery.median().items()})


def check_published(df):
    """The published point of the design against the published files."""
    out = {}
    for noise, name in ((1.0, "resampling_error.csv"),
                        (0.0, "resampling_error_noise0.csv")):
        p = cfg.RESULTS_DIR / name
        if not p.exists():
            continue
        pub = pd.read_csv(p, float_precision="round_trip").dropna(subset=["e_resample"])
        e = {"file": name}
        for kernel, col in (("clough_tocher", "e_observed"), ("psf", "e_latent")):
            mine = select(df, kernel, PUBLISHED["lam"] if kernel == "psf" else None,
                          PUBLISHED["seed"], PUBLISHED["slope_offset"], noise)
            m = mine.merge(pub[pub.kernel == kernel], on="scene", suffixes=("", "_pub"))
            rel = lambda a, b: float((m[a] / m[b] - 1).abs().max())   # noqa: E731
            e[kernel] = dict(regions=int(len(m)), regions_published=int(
                                 (pub.kernel == kernel).sum()),
                             error_max_relative_difference=rel(col, "e_resample"),
                             blur_max_relative_difference=rel("blur_error",
                                                              "blur_error_pub"),
                             slope_identical=bool((m.beta == m.beta_pub).all()),
                             width_identical=bool(
                                 (m.psf_fwhm_m == m.psf_fwhm_m_pub).all()))
        out[f"noise_{noise:g}"] = e
    return out


def across_seeds(df, lam, noise):
    """What one realisation is worth: the same measurement on every seed."""
    g = select(df, "psf", lam, None, 0.0, noise)
    seeds = sorted(g.seed.unique())
    per = {int(s): digest(g[g.seed == s]) for s in seeds}
    wide = g.pivot(index="scene", columns="seed", values="recovery")
    spread = wide.max(axis=1) - wide.min(axis=1)
    sign = (wide > 0).sum(axis=1)
    classes = sorted(g.cls.unique())
    return dict(
        seeds=[int(s) for s in seeds], per_seed=per,
        positive_range=[min(d["positive"] for d in per.values()),
                        max(d["positive"] for d in per.values())],
        median_range=[min(d["median"] for d in per.values()),
                      max(d["median"] for d in per.values())],
        class_median_range={c: [min(d["by_class"][c] for d in per.values()),
                                max(d["by_class"][c] for d in per.values())]
                            for c in classes},
        spread_over_seeds=dict(median=float(spread.median()),
                               max=float(spread.max()),
                               region_of_max=str(spread.idxmax())),
        regions_positive_on_every_seed=int((sign == len(seeds)).sum()),
        regions_positive_on_no_seed=int((sign == 0).sum()),
        regions_of_mixed_sign=int(((sign > 0) & (sign < len(seeds))).sum()),
        median_of_region_medians=float(wide.median(axis=1).median()),
        regions_positive_in_median=int((wide.median(axis=1) > 0).sum()))


def against_clough_tocher(df, lam, noise, seed=None, offset=0.0):
    """Which tile is closer to the latent field, paired by region and seed."""
    p = select(df, "psf", lam, seed, offset, noise)
    c = select(df, "clough_tocher", None, seed, offset, noise)
    m = p.merge(c, on=["scene", "seed", "slope_offset", "noise_scale"],
                suffixes=("", "_ct"))
    q = m.e_latent / m.e_latent_ct
    per_region = q.groupby(m.scene).median()
    return dict(pairs=int(len(m)), psf_closer=int((q < 1).sum()),
                median_ratio=float(q.median()),
                regions=int(per_region.size),
                regions_psf_closer=int((per_region < 1).sum()))


def analyse():
    df = with_recovery(pd.read_csv(SWEEP_CSV, float_precision="round_trip"))
    seeds = sorted(int(s) for s in df.seed.unique())
    lams = sorted(float(x) for x in df.lam.dropna().unique())
    first = PUBLISHED["seed"]
    s = dict(regions=int(df.scene.nunique()), seeds=seeds, lambdas=lams,
             slope_offsets=sorted(float(x) for x in df.slope_offset.unique()),
             noise_scales=sorted(float(x) for x in df.noise_scale.unique()),
             children=sorted(int(x) for x in df.children.unique()),
             rows=int(len(df)), published=check_published(df))
    # the regions that carry the slope, noise and damping arms
    pub_lam = PUBLISHED["lam"]
    other = df[(df.kernel == "psf") & ~np.isclose(df.lam, pub_lam, rtol=1e-9)]
    arms = sorted(other.scene.unique()) if len(other) else sorted(df.scene.unique())
    sub = df[df.scene.isin(arms)]
    s["sensitivity_regions"] = arms

    s["seeds_table"] = {f"noise_{n:g}": {f"lam_{pub_lam:g}": across_seeds(df, pub_lam, n)}
                        for n in (0.0, 1.0)}
    s["slope_table"] = {
        f"noise_{n:g}": {f"lam_{pub_lam:g}": {
            f"{o:+g}": digest(select(sub, "psf", pub_lam, first, o, n))
            for o in s["slope_offsets"]}} for n in (0.0, 1.0)}
    s["noise_table"] = {
        f"lam_{l:g}": {f"{n:g}": digest(select(sub, "psf", l, first, 0.0, n))
                       for n in s["noise_scales"]} for l in lams}

    # the damping that recovers most, per region, on the published seed
    best = {}
    for n in s["noise_scales"]:
        g = select(sub, "psf", None, first, 0.0, n)
        wide = g.pivot(index="scene", columns="lam", values="recovery")
        arg = wide.idxmax(axis=1)
        best[f"{n:g}"] = dict(
            counts={f"{l:g}": int(np.isclose(arg, l).sum()) for l in lams},
            best_positive=int((wide.max(axis=1) > 0).sum()),
            best_median=float(wide.max(axis=1).median()))
    s["best_damping"] = best

    ct = select(df, "clough_tocher", None, None, 0.0, None)
    s["clough_tocher"] = {
        f"noise_{n:g}": {
            "e_observed_median_by_seed": {
                int(k): float(v) for k, v in
                ct[np.isclose(ct.noise_scale, n)].groupby("seed").e_observed.median().items()},
            "e_latent_median_by_seed": {
                int(k): float(v) for k, v in
                ct[np.isclose(ct.noise_scale, n)].groupby("seed").e_latent.median().items()},
            "e_observed_frac_of_std_by_class_range": {
                c: [float(v.min()), float(v.max())] for c, v in
                (ct[np.isclose(ct.noise_scale, n)]
                 .assign(f=lambda d: d.e_observed / d.observed_std)
                 .groupby(["cls", "seed"]).f.median().groupby("cls"))}}
        for n in (0.0, 1.0)}
    s["psf_against_clough_tocher"] = {
        f"noise_{n:g}": {f"lam_{l:g}": against_clough_tocher(df, l, n) for l in lams}
        for n in (0.0, 1.0)}
    s["blur"] = dict(median_by_seed={
        int(k): float(v) for k, v in
        select(df, "clough_tocher", None, None, 0.0, 1.0).groupby("seed")
        .blur_error.median().items()})
    s["noise_measured_frac_of_std"] = dict(
        median=float(select(df, "clough_tocher", None, first, 0.0, 1.0)
                     .noise_measured_frac_of_std.median()))
    s["seconds"] = dict(
        psf_median={f"{l:g}": float(select(df, "psf", l).seconds.median()) for l in lams},
        clough_tocher_median=float(select(df, "clough_tocher").seconds.median()))
    SUMMARY_JSON.write_text(json.dumps(s, indent=1), encoding="utf-8")
    SUMMARY_MD.write_text(markdown(s), encoding="utf-8")
    print(markdown(s))
    return s


def _pc(v, signed=True):
    return f"{100 * v:+.1f} %" if signed else f"{100 * v:.1f} %"


def markdown(s):
    L = ["# The synthetic recovery control over seeds, slope, noise and damping", "",
         f"{s['regions']} regions, {len(s['seeds'])} realisations (seeds "
         f"{', '.join(map(str, s['seeds']))}), slope offsets "
         f"{', '.join(f'{o:+g}' for o in s['slope_offsets'])}, noise scales "
         f"{', '.join(f'{n:g}' for n in s['noise_scales'])}, dampings "
         f"{', '.join(f'{l:g}' for l in s['lambdas'])}; {s['rows']} rows. The "
         f"realisations are measured on every region at the published damping; "
         f"the slope, the noise and the damping on {len(s['sensitivity_regions'])} "
         "regions: " + ", ".join(x.split("__", 1)[1] for x in s["sensitivity_regions"])
         + ".", "",
         "Recovery is 1 - e/blur, with e the error of the PSF-aware tile against "
         "the latent field and blur the error of the observed field against it, "
         "per region and realisation.", "", "## The published point, measured again",
         ""]
    for k, e in s["published"].items():
        for kernel in ("clough_tocher", "psf"):
            d = e.get(kernel)
            if d:
                L.append(f"- {e['file']}, {kernel}: {d['regions']} of "
                         f"{d['regions_published']} regions, error within "
                         f"{d['error_max_relative_difference']:.1e}, blur within "
                         f"{d['blur_max_relative_difference']:.1e}, slope identical "
                         f"{d['slope_identical']}, width identical {d['width_identical']}")
    for nk, title in (("noise_0", "without noise"), ("noise_1", "at the measured noise")):
        L += ["", f"## Realisations, {title}", "",
              "| damping | regions recovering, per seed | range | median recovery, "
              "per seed | positive on every seed | on none | mixed | spread over "
              "seeds (median, max) |", "|---|---|---|---|---|---|---|---|"]
        for lk, a in s["seeds_table"][nk].items():
            per = a["per_seed"]
            L.append(
                f"| {lk[4:]} | " + ", ".join(str(per[k]["positive"]) for k in per)
                + f" | {a['positive_range'][0]} to {a['positive_range'][1]} | "
                + ", ".join(_pc(per[k]["median"]) for k in per)
                + f" | {a['regions_positive_on_every_seed']} | "
                  f"{a['regions_positive_on_no_seed']} | {a['regions_of_mixed_sign']} | "
                  f"{100 * a['spread_over_seeds']['median']:.1f}, "
                  f"{100 * a['spread_over_seeds']['max']:.1f} points |")
        L += ["", "| damping | class | median recovery, range over seeds |",
              "|---|---|---|"]
        for lk, a in s["seeds_table"][nk].items():
            for c, (lo, hi) in a["class_median_range"].items():
                L.append(f"| {lk[4:]} | {c} | {_pc(lo)} to {_pc(hi)} |")
    for nk, title in (("noise_0", "without noise"), ("noise_1", "at the measured noise")):
        L += ["", f"## Slope, {title} (seed {s['seeds'][0]})", "",
              "| damping | slope offset | regions recovering | median recovery | "
              "by class |", "|---|---|---|---|---|"]
        for lk, a in s["slope_table"][nk].items():
            for o, d in a.items():
                L.append(f"| {lk[4:]} | {o} | {d['positive']} of {d['n']} | "
                         f"{_pc(d['median'])} | "
                         + ", ".join(f"{c} {_pc(v)}" for c, v in d["by_class"].items())
                         + " |")
    L += ["", f"## Noise (seed {s['seeds'][0]}, fitted slope)", "",
          "| damping | noise scale | regions recovering | median recovery | by class |",
          "|---|---|---|---|---|"]
    for lk, a in s["noise_table"].items():
        for n, d in a.items():
            L.append(f"| {lk[4:]} | {n} | {d['positive']} of {d['n']} | "
                     f"{_pc(d['median'])} | "
                     + ", ".join(f"{c} {_pc(v)}" for c, v in d["by_class"].items())
                     + " |")
    L += ["", "## The damping that recovers most, per region", "",
          "| noise scale | " + " | ".join(f"best at {l:g}" for l in s["lambdas"])
          + " | regions recovering at their best damping | median |",
          "|---|" + "---|" * (len(s["lambdas"]) + 2)]
    for n, b in s["best_damping"].items():
        L.append(f"| {n} | " + " | ".join(str(b["counts"][f"{l:g}"]) for l in s["lambdas"])
                 + f" | {b['best_positive']} | {_pc(b['best_median'])} |")
    L += ["", "## Against the latent field, PSF-aware tile over Clough--Tocher", "",
          "| noise | damping | pairs | PSF closer | median error ratio | regions "
          "where PSF is closer in median |", "|---|---|---|---|---|---|"]
    for nk, a in s["psf_against_clough_tocher"].items():
        for lk, d in a.items():
            L.append(f"| {nk[6:]} | {lk[4:]} | {d['pairs']} | {d['psf_closer']} | "
                     f"{d['median_ratio']:.3f} | {d['regions_psf_closer']} of "
                     f"{d['regions']} |")
    ct = s["clough_tocher"]
    L += ["", "## Clough--Tocher against the observed field", ""]
    for nk, d in ct.items():
        L.append(f"- {nk}: median error by seed "
                 + ", ".join(f"{v:.3e}" for v in d["e_observed_median_by_seed"].values())
                 + "; share of the field's standard deviation, class medians over "
                   "seeds: "
                 + ", ".join(f"{c} {100 * lo:.1f} to {100 * hi:.1f} %"
                             for c, (lo, hi) in
                             d["e_observed_frac_of_std_by_class_range"].items()))
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", nargs="*", default=None)
    ap.add_argument("--seeds", nargs="*", type=int, default=list(SEEDS))
    ap.add_argument("--lambdas", nargs="*", type=float, default=list(LAMBDAS))
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--full-star", action="store_true",
                    help="the three arms on every region asked for")
    ap.add_argument("--no-analyse", action="store_true")
    ap.add_argument("--analyse-only", action="store_true")
    args = ap.parse_args(argv)

    if not args.analyse_only:
        scenes = args.regions or scenes_available()
        armed = set(scenes if args.full_star
                    else sensitivity_scenes(scenes_available()))
        cases = {s: plan(s in armed, tuple(args.seeds), tuple(args.lambdas))
                 for s in scenes}
        # the long regions first, so that the pool does not end on them
        scenes = sorted(scenes, key=lambda s: (s not in armed, s))
        solves = sum(len(c[3]) for s in scenes for c in cases[s])
        print(f"{len(scenes)} region(s), {sum(s in armed for s in scenes)} with "
              f"the slope, noise and damping arms, {solves} PSF-aware solve(s), "
              f"{args.jobs} job(s)", flush=True)
        failures = measure(scenes, cases, tuple(args.lambdas), args.jobs,
                           args.force, args.verbose)
        if failures:
            print(f"{len(failures)} region(s) failed:")
            for sc, why in failures:
                print(f"  {sc}: {why}")
            return 2
    assemble()
    if args.no_analyse:
        return 0
    analyse()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
