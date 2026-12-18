"""Densified encoder settings around the loosest target, on both grids.

Why
---
Every ratio the paper gives at a target error is read on a curve interpolated
between two encoded settings. At the loosest target, RMSE 1e-2, the published
ladders bracket the target with two files whose sizes differ by a factor 1.7
(JPEG 2000) or 1.3 to 1.4 (JPEG XL). The comparison on the encoded files
alone (update_paper_numbers.measured_only) is then not at matched error
either: each grid takes its smallest file within the target and the two files
sit at different errors. The interpolated ratio and the encoded one disagree
at this target, which is where the size comparison changes sides, and neither
settles it (review of 18 December 2026, point 3).

This script settles it by encoding. Both grids are swept on ladders fine
enough for the files themselves to sit within a few percent of the target,
and the paper's own estimator is then asked the same question on them.

What is densified
-----------------
JPEG 2000 and JPEG XL, which the oracle picks on 29 to 31 of the 32 regions
at this target, and SZ3, whose error bound is continuous. ZFP (its accuracy
moves by powers of two) and the wavelet codec (integer bit depths) keep their
published settings: their ladders cannot be refined without changing the
codec. The ladders are geometric, with the extremes of the published ones, so
the censoring of a region does not depend on which sweep is read.

Every encode is scored three ways at once: against the grid's own input
(within-representation), and against the native observation on the common
mask with the nearest and with the interpolating read (common_reference.py).
The published settings of the three codecs are encoded again through the
published adapters and compared row for row with the published sweeps, so
that the dense points are known to come from the same encoders.

Usage
-----
    python dense_settings.py --jobs 8            # encode (resumable), then analyse
    python dense_settings.py --analyse-only      # tables from the stored sweep
    python dense_settings.py --regions region__urban__paris --no-analyse

Outputs, all under results/:
    dense_parts/dense__<scene>.csv   one part per region (resume)
    dense_settings.csv               the dense sweep, both grids
    dense_settings_masks.csv         the common mask of every region
    dense_settings_regions.csv       per region: file, error and codec retained
    dense_settings_summary.json/.md  the comparison, published against dense
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import os
import time

import numpy as np
import pandas as pd

import codec_lib
import paper_config as cfg
import paper_stats as st

DENSE_DIR = cfg.RESULTS_DIR / "dense_parts"
DENSE_CSV = cfg.RESULTS_DIR / "dense_settings.csv"
MASKS_CSV = cfg.RESULTS_DIR / "dense_settings_masks.csv"
REGIONS_CSV = cfg.RESULTS_DIR / "dense_settings_regions.csv"
SUMMARY_JSON = cfg.RESULTS_DIR / "dense_settings_summary.json"
SUMMARY_MD = cfg.RESULTS_DIR / "dense_settings_summary.md"

READERS = ("nearest", "bilinear")
TARGETS = (3e-3, 1e-2)          # the target in question and the one before it


def geometric(lo, hi, step, sig=4):
    """lo to hi by a constant factor, rounded to `sig` significant digits.

    Rounded so that the ladder is the same list of decimal literals on every
    machine: a value that differs in its last bit is a different setting for
    an encoder (codec_lib.ERROR_BOUND_LADDER).
    """
    n = int(math.floor(math.log(hi / lo) / math.log(step) + 1e-9))
    vals = {float(f"{lo * step ** k:.{sig}g}") for k in range(n + 1)}
    vals.add(float(hi))
    return sorted(vals)


# (parameter, ladder). The extremes are those of the published sweeps.
DENSE = {
    "jpeg2000_lossy": ("quality", geometric(2.0, 4000.0, 1.04)),
    "jpegxl_lossy": ("distance", geometric(0.1, 25.0, 1.04)),
    "sz3": ("abs_error", geometric(3e-3, 1.0, 1.05)),
}


def encode_jpeg2000_rate(tile, *, quality):
    """codec_lib.encode_jpeg2000_lossy without its cast to an integer ratio.

    The published adapter rounds the compression ratio down to an integer,
    which is a 12% step at a ratio of 8. The encoder itself takes any ratio.
    Same 16-bit mapping, same call, same accounting; at an integer ratio the
    two write the same file (`self_check`).
    """
    from PIL import Image
    rate = float(quality)
    if not rate >= 1.0:
        raise ValueError(f"compression ratio {rate} below 1")
    u16, t_min, span = codec_lib._to_u16(tile)
    buf = io.BytesIO()
    t0 = time.perf_counter()
    Image.fromarray(u16).save(buf, format="jpeg2000", quality_mode="rates",
                              quality_layers=[rate])
    t1 = time.perf_counter()
    total_bytes = buf.tell()
    payload = buf.getvalue()
    buf.seek(0)
    dec_u16 = np.array(Image.open(buf), dtype=np.uint16)
    t2 = time.perf_counter()
    return codec_lib.CodecRunResult(
        "jpeg2000_lossy", dict(quality=rate), total_bytes, t1 - t0, t2 - t1,
        codec_lib._from_u16(dec_u16, t_min, span), payload=payload,
        uncharged_bytes=8, external_metadata=("u16_min", "u16_span"))


ENCODERS = {
    "jpeg2000_lossy": encode_jpeg2000_rate,
    "jpegxl_lossy": codec_lib.encode_jpegxl_lossy,
    "sz3": codec_lib.encode_sz3,
}


# --- encoding ----------------------------------------------------------------
def part_path(scene):
    return DENSE_DIR / f"dense__{scene}.csv"


def _row(scene, grid, run, tile, utm_tile, readers, anchor):
    r = dict(scene=scene, grid=grid, codec=run.codec,
             config_json=json.dumps(run.config), anchor=int(anchor),
             total_bytes=int(run.total_bytes),
             rmse=codec_lib.rmse(tile, run.reconstruction))
    for name, cr in readers.items():
        r[f"rmse_common_{name}"] = cr.score(grid, run.reconstruction,
                                            utm_tile)["rmse_common"]
    return r


def run_region(scene, force=False):
    """Encode one region on both grids; returns (scene, rows written, skips)."""
    import common_reference
    import run_codec_bench as rcb

    path = part_path(scene)
    if path.exists() and not force:
        return scene, 0, []
    _, _, hpx_tile, utm_tile, _, npz = rcb._tile_arrays(scene)
    readers = {m: common_reference.build_for_tile(npz, mode=m) for m in READERS}
    rows, skips = [], []
    for grid, tile in (("hpx", hpx_tile), ("utm", utm_tile)):
        # The published settings, through the published adapters.
        for run in codec_lib.iter_runs(tile, list(DENSE), on_error="raise"):
            rows.append(_row(scene, grid, run, tile, utm_tile, readers, True))
        for codec, (key, ladder) in DENSE.items():
            for v in ladder:
                try:
                    run = codec_lib.match_shape(tile, ENCODERS[codec](tile, **{key: v}))
                except Exception as exc:                  # noqa: BLE001
                    skips.append(dict(scene=scene, grid=grid, codec=codec,
                                      setting=v, error=f"{type(exc).__name__}: {exc}"))
                    continue
                rows.append(_row(scene, grid, run, tile, utm_tile, readers, False))
    df = pd.DataFrame(rows)
    for name, cr in readers.items():
        df[f"mask_id_{name}"] = cr.mask_id
    cr = readers["nearest"]
    df["mask_fraction"], df["mask_pixels"] = cr.mask_fraction, cr.mask_pixels
    tmp = path.with_suffix(".tmp")
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)
    return scene, len(df), skips


def _worker(args):
    scene, force = args
    t0 = time.time()
    try:
        scene, n, skips = run_region(scene, force)
        return scene, n, skips, None, time.time() - t0
    except Exception as exc:                              # noqa: BLE001
        return scene, 0, [], f"{type(exc).__name__}: {exc}", time.time() - t0


def published_scenes():
    utm = pd.read_csv(cfg.RESULTS_DIR / "utm_codec_bench.csv", usecols=["scene"])
    return sorted(s for s in utm.scene.unique() if s.startswith("region__"))


def encode(scenes, jobs, force):
    DENSE_DIR.mkdir(parents=True, exist_ok=True)
    todo = [(s, force) for s in scenes]
    failures, skipped = [], []
    if jobs > 1:
        import multiprocessing as mp
        with mp.Pool(jobs) as pool:
            results = pool.imap_unordered(_worker, todo)
            for i, (scene, n, skips, err, dt) in enumerate(results, 1):
                skipped += skips
                state = f"FAILED {err}" if err else (f"{n} rows" if n else "cached")
                print(f"[{i:>2}/{len(todo)}] {scene}: {state} ({dt:.0f} s)", flush=True)
                if err:
                    failures.append((scene, err))
    else:
        for i, item in enumerate(todo, 1):
            scene, n, skips, err, dt = _worker(item)
            skipped += skips
            state = f"FAILED {err}" if err else (f"{n} rows" if n else "cached")
            print(f"[{i:>2}/{len(todo)}] {scene}: {state} ({dt:.0f} s)", flush=True)
            if err:
                failures.append((scene, err))
    if skipped:
        (cfg.RESULTS_DIR / "dense_settings.skips.json").write_text(
            json.dumps(skipped, indent=2), encoding="utf-8")
        print(f"{len(skipped)} setting(s) skipped, see dense_settings.skips.json")
    return failures


def assemble():
    parts = sorted(DENSE_DIR.glob("dense__*.csv"))
    if not parts:
        raise SystemExit(f"no part under {DENSE_DIR}; run the encoding first")
    # A mask identifier is twelve hexadecimal digits: read as text, or one made
    # of digits and an 'e' becomes a number.
    ids = {f"mask_id_{m}": str for m in READERS}
    df = pd.concat([pd.read_csv(p, float_precision="round_trip", dtype=ids)
                    for p in parts], ignore_index=True)
    mask_cols = ["mask_fraction", "mask_pixels"] + [f"mask_id_{m}" for m in READERS]
    masks = df[["scene"] + mask_cols].drop_duplicates()
    if masks.scene.duplicated().any():
        raise SystemExit("a region carries more than one common mask")
    masks.to_csv(MASKS_CSV, index=False)
    df.drop(columns=mask_cols).to_csv(DENSE_CSV, index=False)
    print(f"{len(df)} rows from {len(parts)} region(s) -> {DENSE_CSV.name}, "
          f"{MASKS_CSV.name}")
    return df


# --- analysis ----------------------------------------------------------------
# metric -> (error column of the dense sweep, published HEALPix sweep, its column)
METRICS = {
    "self": ("rmse", "hpx_codec_bench.csv", "rmse"),
    "common_nearest": ("rmse_common_nearest", "hpx_codec_bench.csv", "rmse_common"),
    "common_bilinear": ("rmse_common_bilinear", "hpx_codec_bench__bilinear.csv",
                        "rmse_common"),
}
KEYS = ["scene", "codec", "config_json", "total_bytes"]


def _published(metric):
    col_dense, hpx_file, col = METRICS[metric]
    hp = pd.read_csv(cfg.RESULTS_DIR / hpx_file, float_precision="round_trip")
    up = pd.read_csv(cfg.RESULTS_DIR / "utm_codec_bench.csv",
                     float_precision="round_trip")
    return (hp[KEYS + [col]].rename(columns={col: "err"}),
            up[KEYS + [col]].rename(columns={col: "err"}))


def check_anchors(dense):
    """The published settings, encoded again, against the published sweeps."""
    out = {}
    a = dense[dense.anchor == 1]
    for metric, (col_dense, _, _) in METRICS.items():
        hp, up = _published(metric)
        for grid, pub in (("hpx", hp), ("utm", up)):
            m = a[a.grid == grid].merge(pub, on=["scene", "codec", "config_json"],
                                        how="left", suffixes=("", "_pub"))
            if m.err.isna().any():
                raise SystemExit(f"{int(m.err.isna().sum())} anchor row(s) of the "
                                 f"{grid} grid have no published counterpart")
            rel = (m[col_dense] / m.err - 1).abs()
            out[f"{metric}/{grid}"] = dict(
                rows=int(len(m)),
                bytes_identical=int((m.total_bytes == m.total_bytes_pub).sum()),
                error_max_relative_difference=float(rel.max()))
    return out


def check_masks(masks):
    """Both grids are scored on the published mask of each region."""
    utm = pd.read_csv(cfg.RESULTS_DIR / "utm_codec_bench.csv",
                      usecols=["scene", "common_mask_id"],
                      dtype={"common_mask_id": str}).drop_duplicates()
    m = masks.merge(utm, on="scene", how="left")
    same = (m.mask_id_nearest == m.common_mask_id) & (m.mask_id_bilinear == m.common_mask_id)
    if not same.all():
        raise SystemExit("the dense sweep was not scored on the published common "
                         "mask on: " + ", ".join(m.scene[~same]))
    return int(len(m))


def _compare(h, u, n_boot=10000, seed=0):
    """Median and ratio of sums of h/u, with tests, at no overhead and at gamma."""
    h, u = np.asarray(h, dtype=float), np.asarray(u, dtype=float)
    t1 = st.paired_ratio_test(list(h / u))
    tg = st.paired_ratio_test(list(h / (cfg.GAMMA_UTM * u)))
    idx = np.random.default_rng(seed).integers(0, len(h), size=(n_boot, len(h)))
    bs = h[idx].sum(axis=1) / u[idx].sum(axis=1)
    return dict(
        n=int(len(h)), median=t1["median"], median_ci=[t1["ci_lo"], t1["ci_hi"]],
        total=float(h.sum() / u.sum()),
        total_ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
        hpx_smaller=int((h < u).sum()), p=t1["p"], p_sign=t1["p_sign"],
        median_at_overhead=tg["median"],
        hpx_smaller_at_overhead=int((h < cfg.GAMMA_UTM * u).sum()),
        p_at_overhead=tg["p"], p_sign_at_overhead=tg["p_sign"])


def _interpolated(hpx, utm, scenes, target, codecs):
    """Per region: the paper's interpolated sizes, and whether both bracket."""
    out = {}
    for s in scenes:
        if not (st.oracle_bracketed(hpx, s, codecs, target, "rmse", "err")
                and st.oracle_bracketed(utm, s, codecs, target, "rmse", "err")):
            continue
        h = st.best_of_codecs_size(hpx, s, codecs, target, rmse_col="err")
        u = st.best_of_codecs_size(utm, s, codecs, target, rmse_col="err")
        if np.isfinite(h) and np.isfinite(u) and u > 0:
            out[s] = (h, u)
    return out


def _encoded(hpx, utm, scenes, target, codecs):
    """Per region: the smallest encoded file within the target, on each grid."""
    out = {}
    for s in scenes:
        best = []
        for df in (hpx, utm):
            d = df[(df.scene == s) & df.codec.isin(codecs) & (df.err <= target)]
            if d.empty:
                break
            i = d.total_bytes.idxmin()
            best.append(dict(bytes=float(d.total_bytes[i]), err=float(d.err[i]),
                             codec=str(d.codec[i]), setting=str(d.config_json[i])))
        if len(best) == 2:
            out[s] = best
    return out


def _counts(names):
    c = pd.Series(list(names)).value_counts()
    return {str(k): int(v) for k, v in c.items()}


def _encoded_summary(rec, target):
    h = [v[0]["bytes"] for v in rec.values()]
    u = [v[1]["bytes"] for v in rec.values()]
    eh = np.array([v[0]["err"] for v in rec.values()]) / target
    eu = np.array([v[1]["err"] for v in rec.values()]) / target
    out = _compare(h, u)
    out.update(
        error_over_target_hpx=dict(median=float(np.median(eh)), min=float(eh.min())),
        error_over_target_utm=dict(median=float(np.median(eu)), min=float(eu.min())),
        # how unequal the two errors of a pair are: this is what the
        # comparison on encoded files alone cannot remove
        error_mismatch=dict(median=float(np.median(np.abs(eh / eu - 1))),
                            max=float(np.max(np.abs(eh / eu - 1)))),
        codecs_hpx=_counts(v[0]["codec"] for v in rec.values()),
        codecs_utm=_counts(v[1]["codec"] for v in rec.values()))
    return out


def analyse():
    dense = pd.read_csv(DENSE_CSV, float_precision="round_trip")
    masks = pd.read_csv(MASKS_CSV, dtype={f"mask_id_{m}": str for m in READERS})
    codecs = cfg.COMPRESSOR_CODECS
    summary = dict(
        ladders={c: dict(parameter=k, settings=len(v), first=v[0], last=v[-1],
                         step=round(v[1] / v[0], 3)) for c, (k, v) in DENSE.items()},
        rows=int(len(dense)), regions=int(dense.scene.nunique()),
        regions_on_published_mask=check_masks(masks),
        anchors=check_anchors(dense), comparison={})
    bad = {k: v for k, v in summary["anchors"].items()
           if v["bytes_identical"] != v["rows"]}
    if bad:
        raise SystemExit("the published settings are not reproduced byte for "
                         f"byte: {bad}")
    scenes = sorted(dense.scene.unique())
    per_region = []
    for metric, (col_dense, _, _) in METRICS.items():
        hp, up = _published(metric)
        hp, up = hp[hp.scene.isin(scenes)], up[up.scene.isin(scenes)]
        new = dense[dense.anchor == 0].rename(columns={col_dense: "err"})
        hd = pd.concat([hp, new[new.grid == "hpx"][KEYS + ["err"]]], ignore_index=True)
        ud = pd.concat([up, new[new.grid == "utm"][KEYS + ["err"]]], ignore_index=True)
        for target in TARGETS:
            ip = _interpolated(hp, up, scenes, target, codecs)
            idn = _interpolated(hd, ud, scenes, target, codecs)
            keep = [s for s in scenes if s in ip and s in idn]
            if len(keep) < cfg.MIN_SCENES or len(ip) < cfg.MIN_BRACKETED * len(scenes):
                continue
            st.USE_PARETO = True
            try:
                ipar = _interpolated(hd, ud, keep, target, codecs)
            finally:
                st.USE_PARETO = False
            ep = _encoded(hp, up, keep, target, codecs)
            ed = _encoded(hd, ud, keep, target, codecs)
            res = dict(
                regions_published=int(len(ip)), regions_dense=int(len(idn)),
                regions=int(len(keep)),
                published=dict(
                    interpolated=_compare([ip[s][0] for s in keep], [ip[s][1] for s in keep]),
                    encoded=_encoded_summary(ep, target)),
                dense=dict(
                    interpolated=_compare([idn[s][0] for s in keep], [idn[s][1] for s in keep]),
                    interpolated_lower_envelope=_compare(
                        [ipar[s][0] for s in ipar], [ipar[s][1] for s in ipar]),
                    encoded=_encoded_summary(ed, target)))
            summary["comparison"].setdefault(metric, {})[f"{target:g}"] = res
            for s in keep:
                if s not in ed:
                    continue
                hh, uu = ed[s]
                per_region.append(dict(
                    metric=metric, target=target, scene=s,
                    hpx_bytes=int(hh["bytes"]), hpx_error=hh["err"],
                    hpx_codec=hh["codec"], hpx_setting=hh["setting"],
                    utm_bytes=int(uu["bytes"]), utm_error=uu["err"],
                    utm_codec=uu["codec"], utm_setting=uu["setting"],
                    ratio=hh["bytes"] / uu["bytes"],
                    ratio_interpolated_published=ip[s][0] / ip[s][1],
                    ratio_interpolated_dense=idn[s][0] / idn[s][1]))
    pd.DataFrame(per_region).to_csv(REGIONS_CSV, index=False)
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    SUMMARY_MD.write_text(markdown(summary), encoding="utf-8")
    print(markdown(summary))
    return summary


def markdown(summary):
    names = {"self": "Within representation",
             "common_nearest": "Against the observation, nearest read",
             "common_bilinear": "Against the observation, interpolating read"}
    L = ["# Densified settings around the loosest target", "",
         f"{summary['rows']} encodes on {summary['regions']} regions, both grids. "
         "Ladders: " + "; ".join(
             f"{c} {v['settings']} values of `{v['parameter']}` from {v['first']:g} "
             f"to {v['last']:g} (factor {v['step']})"
             for c, v in summary["ladders"].items()) + ".", "",
         "Published settings encoded again: "
         + "; ".join(f"{k} {v['bytes_identical']} of {v['rows']} files identical, "
                     f"error within {v['error_max_relative_difference']:.1e}"
                     for k, v in summary["anchors"].items()) + ".", "",
         "Ratio HEALPix / native UTM in bytes with no overhead, at the target. "
         "\"Interpolated\" is the estimator of the paper; \"encoded\" takes on "
         "each grid the smallest file within the target. In brackets, 95% "
         f"intervals by paired resampling. gamma = {cfg.GAMMA_UTM:g}.", ""]
    for metric, by_target in summary["comparison"].items():
        for target, r in by_target.items():
            L += [f"## {names[metric]}, RMSE {target}", "",
                  f"{r['regions']} regions (published sweep brackets "
                  f"{r['regions_published']}, dense sweep {r['regions_dense']}).", "",
                  "| Sweep | Estimator | Median | Total bytes | HEALPix smaller | "
                  "p Wilcoxon | p sign | Median at gamma | Smaller at gamma | "
                  "p at gamma | Error / target, tile | crop | pair mismatch |",
                  "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
            for sweep, est, key in (
                    ("published", "interpolated", ("published", "interpolated")),
                    ("published", "encoded", ("published", "encoded")),
                    ("dense", "interpolated", ("dense", "interpolated")),
                    ("dense", "lower envelope", ("dense", "interpolated_lower_envelope")),
                    ("dense", "encoded", ("dense", "encoded"))):
                c = r[key[0]][key[1]]
                err = ("| | | |" if "error_over_target_hpx" not in c else
                       f"| {c['error_over_target_hpx']['median']:.3f} "
                       f"| {c['error_over_target_utm']['median']:.3f} "
                       f"| {100*c['error_mismatch']['median']:.1f}% "
                       f"(max {100*c['error_mismatch']['max']:.1f}%) |")
                L.append(
                    f"| {sweep} | {est} | {c['median']:.3f} "
                    f"({c['median_ci'][0]:.3f}-{c['median_ci'][1]:.3f}) "
                    f"| {c['total']:.3f} ({c['total_ci'][0]:.3f}-{c['total_ci'][1]:.3f}) "
                    f"| {c['hpx_smaller']} of {c['n']} | {c['p']:.2g} | {c['p_sign']:.2g} "
                    f"| {c['median_at_overhead']:.3f} "
                    f"| {c['hpx_smaller_at_overhead']} of {c['n']} "
                    f"| {c['p_at_overhead']:.2g} " + err)
            d = r["dense"]["encoded"]
            L += ["", f"Codecs retained on the dense sweep: tile {d['codecs_hpx']}, "
                      f"crop {d['codecs_utm']}.", ""]
    return "\n".join(L) + "\n"


def self_check(scene):
    """The dense JPEG 2000 call writes the published file at an integer ratio."""
    import run_codec_bench as rcb
    _, _, hpx_tile, utm_tile, _, _ = rcb._tile_arrays(scene)
    for grid, tile in (("hpx", hpx_tile), ("utm", utm_tile)):
        for q in (8, 20, 100, 700):
            a = codec_lib.encode_jpeg2000_lossy(tile, quality=q)
            b = encode_jpeg2000_rate(tile, quality=float(q))
            if a.payload != b.payload:
                raise SystemExit(f"{scene} {grid}: ratio {q} gives another file "
                                 f"({a.total_bytes} against {b.total_bytes} bytes)")
    print(f"self-check on {scene}: the dense JPEG 2000 call writes the published "
          f"file at integer ratios, on both grids")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", nargs="*", default=None)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--no-analyse", action="store_true")
    ap.add_argument("--analyse-only", action="store_true")
    args = ap.parse_args(argv)

    if not args.analyse_only:
        scenes = published_scenes()
        if args.regions:
            scenes = [s for s in scenes if s in set(args.regions)]
        if not scenes:
            raise SystemExit("no region selected")
        print("ladders: " + ", ".join(f"{c} {len(v)} x {k}" for c, (k, v) in DENSE.items()))
        self_check(scenes[0])
        failures = encode(scenes, args.jobs, args.force)
        if failures:
            for scene, err in failures:
                print(f"  {scene}: {err}")
            return 1
        assemble()
    if not args.no_analyse:
        analyse()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
