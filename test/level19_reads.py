"""Level 19 and level 20 under both reads, on one mask (six chains).

Why
---
The paper compares the level-19 carrier with the level-20 tile against the
native observation under one read only, the nearest containing cell, and
says so: the interpolating read, which removes two thirds of the squared
error of the level-20 floor, had not been run at level 19, because its
operator was built on the level-20 lattice (level19_rd.py,
common_reference.py). A coarser level is then charged twice, once for what
it discards and once for a read that jitters over a cell twice as wide, and
the comparison cannot tell which of the two decides it (review of
18 December 2026, experiment C2).

This script runs the missing half. Three carriers of every region,

    l20             the stored level-20 tile,
    l19_direct      the same transfer evaluated at the level-19 centres,
    l19_aggregate   the mean of the four level-20 children of each cell,

are each read on the native pixels in two ways, by the containing cell and
by the bilinear combination of the four bracketing centres of the carrier's
own lattice (common_reference.lattice_bilinear, the operator of the level-20
read built one level up), and scored against the same observation on the
same pixels: the eroded intersection mask of the published sweeps, on which
the native crop is scored as well. The script checks that no pixel of that
mask falls outside the lattice of centres at either level, so that the six
chains and the native crop share one mask.

For each chain it gives the error without coding (the floor), the number of
regions on which the oracle's codec brackets a target error, the size at
that target, and the error at a byte budget, under the rules of the paper
(paper_stats: oracle-best codec, log-log interpolation, a pair enters a
ratio only when both sides bracket).

Nothing published is replaced. The level-20 rows are the published sweep
encoded again, and the level-19 rows under the nearest read the published
level-19 sweep; both are compared row for row with the published files, and
the level-19 digest of level19_rd.json is recomputed from the new rows.

Usage
-----
    python level19_reads.py --jobs 8             # encode (resumable), analyse
    python level19_reads.py --analyse-only       # tables from the stored sweep
    python level19_reads.py --regions region__urban__paris --no-analyse

Outputs, all under results/:
    level19_reads_parts/              one sweep and one floor part per region
    level19_reads_sweeps.csv          every encoded point, three carriers
    level19_reads_floors.csv          per region: mask, floors, read geometry
    level19_reads_regions.csv         per region and chain: size, error
    level19_reads_summary.json/.md    the comparison
"""

from __future__ import annotations

import argparse
import json
import os
import time

import numpy as np
import pandas as pd

import paper_config as cfg
import paper_stats as st
import codec_lib
import common_reference

COARSE_DELTA = 1
LEVEL19 = cfg.LEVEL - COARSE_DELTA
N19 = cfg.N_CHILDREN // (4 ** COARSE_DELTA)

CARRIERS = ("l20", "l19_direct", "l19_aggregate")
LEVEL_OF = {"l20": cfg.LEVEL, "l19_direct": LEVEL19, "l19_aggregate": LEVEL19}
READS = ("nearest", "bilinear")
CHAINS = tuple(f"{c}/{r}" for c in CARRIERS for r in READS)
TARGETS = (3e-3, 1e-2)
BUDGETS = (0.02, 0.05, 0.10)          # shares of the raw level-20 tile

PARTS_DIR = cfg.RESULTS_DIR / "level19_reads_parts"
SWEEPS_CSV = cfg.RESULTS_DIR / "level19_reads_sweeps.csv"
FLOORS_CSV = cfg.RESULTS_DIR / "level19_reads_floors.csv"
REGIONS_CSV = cfg.RESULTS_DIR / "level19_reads_regions.csv"
SUMMARY_JSON = cfg.RESULTS_DIR / "level19_reads_summary.json"
SUMMARY_MD = cfg.RESULTS_DIR / "level19_reads_summary.md"


# --- the reads ---------------------------------------------------------------
class Reads:
    """The two reads of a level-20 tile and of its level-19 block.

    Built from the geometry alone: the parent cell of the tile and the
    positions of the native pixels. The level-20 reads are the published
    ones (common_reference.CommonReference); the level-19 reads are the
    same two operators on the block one level up, whose cell containing a
    pixel is the parent of the level-20 cell containing it.
    """

    def __init__(self, cell_ids, utm_lon, utm_lat):
        kw = dict(cell_ids=cell_ids, utm_lon=utm_lon, utm_lat=utm_lat)
        self.near20 = common_reference.CommonReference(mode="nearest", **kw)
        self.bil20 = common_reference.CommonReference(mode="bilinear", **kw)
        if self.near20.mask_id != self.bil20.mask_id:
            raise RuntimeError("the two level-20 reads do not share their mask")
        cr = self.near20
        self.shape, self.mask = cr.shape, cr.mask
        self.mask_id, self.mask_pixels = cr.mask_id, cr.mask_pixels
        self.mask_fraction = cr.mask_fraction

        self.ids19 = cr.parent * N19 + np.arange(N19, dtype=np.int64)
        self.idx19 = np.clip(cr._safe_index // (4 ** COARSE_DELTA), 0, N19 - 1)
        idx, w, off, clamped = common_reference.lattice_bilinear(
            self.ids19, LEVEL19, utm_lon, utm_lat, self.idx19)
        self.bil19_idx = idx.reshape(self.shape + (4,))
        self.bil19_w = w.reshape(self.shape + (4,))
        m = np.asarray(self.mask).ravel()
        self.offset_q99 = {cfg.LEVEL: self.bil20.offset_q99,
                           LEVEL19: common_reference.lattice_offset_q99(off, m)}
        # A pixel outside the lattice of centres is read by clamped weights,
        # which is an extrapolation and not the read under test. The mask is
        # common to the six chains only if there is none at either level.
        self.clamped = {cfg.LEVEL: int(self.bil20.bilinear_clamped),
                        LEVEL19: int(clamped[m].sum())}

    @classmethod
    def for_tile(cls, npz):
        parent = int(npz["parent_id"])
        ids = parent * cfg.N_CHILDREN + np.arange(cfg.N_CHILDREN, dtype=np.int64)
        return cls(ids, npz["utm_lon"], npz["utm_lat"])

    def read(self, level, read, flat):
        """A carrier, as NESTED cell values, read on the native pixels."""
        v = np.asarray(flat, dtype=np.float64).ravel()
        if read not in READS:
            raise ValueError(f"unknown read {read!r}")
        if level == cfg.LEVEL:
            return (self.near20 if read == "nearest" else self.bil20).predict(v)
        if level != LEVEL19:
            raise ValueError(f"no read at level {level}")
        if v.size != N19:
            raise ValueError(f"expected {N19} cells, got {v.size}")
        if read == "nearest":
            return v[self.idx19]
        return np.einsum("...k,...k->...", v[self.bil19_idx], self.bil19_w)

    def rmse(self, level, read, flat, observed):
        return self.near20.rmse_on_mask(self.read(level, read, flat), observed)


# --- encoding ----------------------------------------------------------------
def part_path(scene):
    return PARTS_DIR / f"sweeps__{scene}.csv"


def floor_path(scene):
    return PARTS_DIR / f"floors__{scene}.json"


def flattened(raster):
    from hcc.compression.zorder import flatten_tile
    return np.asarray(flatten_tile(np.asarray(raster, dtype=np.float32)),
                      dtype=np.float32).ravel()


def expanded(flat):
    from hcc.compression.zorder import expand_tile
    return np.asarray(expand_tile(np.asarray(flat, dtype=np.float32)),
                      dtype=np.float32)


def run_region(scene, force=False, codecs=None):
    """Build the three carriers of one region, sweep and score them."""
    import run_codec_bench as rcb
    import level19_rd

    codecs = list(codecs or cfg.COMPRESSOR_CODECS)
    if part_path(scene).exists() and floor_path(scene).exists() and not force:
        return scene, 0
    _, cell_data, hpx_tile, utm_tile, _, npz = rcb._tile_arrays(scene)
    obs = np.asarray(utm_tile, dtype=np.float64)
    reads = Reads.for_tile(npz)

    direct = scene not in set(cfg.window_mismatched_scenes())
    cars19, ref = level19_rd.carriers_for(scene, direct=direct)
    flat = {"l20": np.asarray(cell_data, dtype=np.float64).ravel(),
            "l19_aggregate": cars19["aggregate"]}
    raster = {"l20": hpx_tile, "l19_aggregate": expanded(cars19["aggregate"])}
    if direct:
        flat["l19_direct"] = cars19["direct"]
        raster["l19_direct"] = expanded(cars19["direct"])

    floors = dict(scene=scene, mask_id=reads.mask_id,
                  mask_pixels=reads.mask_pixels,
                  mask_fraction=reads.mask_fraction,
                  clamped_l20=reads.clamped[cfg.LEVEL],
                  clamped_l19=reads.clamped[LEVEL19],
                  offset_q99_l20=reads.offset_q99[cfg.LEVEL],
                  offset_q99_l19=reads.offset_q99[LEVEL19],
                  direct=bool(direct), n_missing_direct=int(ref["n_missing"]),
                  tile_std=float(flat["l20"].std()))
    for name, values in flat.items():
        for r in READS:
            floors[f"floor/{name}/{r}"] = reads.rmse(LEVEL_OF[name], r, values, obs)

    rows = []
    for name, tile in raster.items():
        level = LEVEL_OF[name]
        for run in codec_lib.iter_runs(tile, codecs=codecs, on_error="raise"):
            if run.codec not in codecs:
                continue
            rec = flattened(run.reconstruction)
            row = dict(scene=scene, carrier=name, level=level, codec=run.codec,
                       config_json=json.dumps(run.config),
                       total_bytes=int(run.total_bytes),
                       raw_bytes=int(tile.nbytes),
                       rmse=codec_lib.rmse(tile, run.reconstruction))
            for r in READS:
                row[f"rmse_common_{r}"] = reads.rmse(level, r, rec, obs)
            rows.append(row)

    PARTS_DIR.mkdir(parents=True, exist_ok=True)
    tmp = part_path(scene).with_suffix(".tmp")
    pd.DataFrame(rows).to_csv(tmp, index=False)
    os.replace(tmp, part_path(scene))
    tmp = floor_path(scene).with_suffix(".tmp")
    tmp.write_text(json.dumps(floors, indent=1), encoding="utf-8")
    os.replace(tmp, floor_path(scene))
    return scene, len(rows)


def _worker(args):
    scene, force = args
    t0 = time.time()
    try:
        scene, n = run_region(scene, force)
        return scene, n, None, time.time() - t0
    except Exception as exc:                              # noqa: BLE001
        return scene, 0, f"{type(exc).__name__}: {exc}", time.time() - t0


def published_scenes():
    utm = pd.read_csv(cfg.RESULTS_DIR / "utm_codec_bench.csv", usecols=["scene"])
    return sorted(s for s in utm.scene.unique() if s.startswith("region__"))


def encode(scenes, jobs, force):
    PARTS_DIR.mkdir(parents=True, exist_ok=True)
    todo = [(s, force) for s in scenes]
    failures = []

    def report(i, scene, n, err, dt):
        state = f"FAILED {err}" if err else (f"{n} rows" if n else "cached")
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
    parts = sorted(PARTS_DIR.glob("sweeps__*.csv"))
    if not parts:
        raise SystemExit(f"no part under {PARTS_DIR}; run the encoding first")
    sweeps = pd.concat([pd.read_csv(p, float_precision="round_trip")
                        for p in parts], ignore_index=True)
    floors = pd.DataFrame([json.loads(p.read_text(encoding="utf-8"))
                           for p in sorted(PARTS_DIR.glob("floors__*.json"))])
    if set(floors.scene) != set(sweeps.scene):
        raise SystemExit("the sweep parts and the floor parts cover different regions")
    floors = floors.sort_values("scene").reset_index(drop=True)
    sweeps.to_csv(SWEEPS_CSV, index=False)
    floors.to_csv(FLOORS_CSV, index=False)
    print(f"{len(sweeps)} rows from {len(parts)} region(s) -> {SWEEPS_CSV.name}, "
          f"{FLOORS_CSV.name}")
    return sweeps, floors


# --- checks against the published files --------------------------------------
def _norm(config_json):
    return json.dumps(json.loads(config_json), sort_keys=True)


def _agreement(mine, pub, cols):
    """Rows of `mine` against `pub`, matched on region, codec and setting."""
    a = mine.assign(key=mine.config_json.map(_norm))
    b = pub.assign(key=pub.config_json.map(_norm))
    m = a.merge(b, on=["scene", "codec", "key"], how="left", suffixes=("", "_pub"))
    out = dict(rows=int(len(m)),
               unmatched=int(m.total_bytes_pub.isna().sum()),
               bytes_identical=int((m.total_bytes == m.total_bytes_pub).sum()),
               bytes_max_relative_difference=float(
                   (m.total_bytes / m.total_bytes_pub - 1).abs().max()))
    for mine_col, pub_col in cols.items():
        rel = (m[mine_col] / m[pub_col] - 1).abs()
        out[f"{mine_col}_max_relative_difference"] = float(rel.max())
    return out


def check_anchors(sweeps):
    """The published sweeps, encoded again here, against the published files."""
    rd = lambda name: pd.read_csv(cfg.RESULTS_DIR / name,          # noqa: E731
                                  float_precision="round_trip")
    codecs = list(cfg.COMPRESSOR_CODECS)
    out = {}
    l20 = sweeps[sweeps.carrier == "l20"]
    hp = rd("hpx_codec_bench.csv")
    hp = hp[hp.codec.isin(codecs)][["scene", "codec", "config_json", "total_bytes",
                                    "rmse", "rmse_common"]]
    out["l20/nearest"] = _agreement(
        l20, hp.rename(columns={"rmse": "rmse_pub", "rmse_common": "common_pub"}),
        {"rmse": "rmse_pub", "rmse_common_nearest": "common_pub"})
    hb = rd("hpx_codec_bench__bilinear.csv")
    hb = hb[hb.codec.isin(codecs)][["scene", "codec", "config_json", "total_bytes",
                                    "rmse_common"]]
    out["l20/bilinear"] = _agreement(
        l20, hb.rename(columns={"rmse_common": "common_pub"}),
        {"rmse_common_bilinear": "common_pub"})
    l19 = rd("level19_rd_sweeps.csv")
    l19 = l19[l19.codec.isin(codecs)]
    for mine, theirs in (("l19_direct", "direct"), ("l19_aggregate", "aggregate")):
        pub = l19[l19.carrier == theirs][["scene", "codec", "config_json",
                                          "total_bytes", "rmse", "rmse_common"]]
        out[f"{mine}/nearest"] = _agreement(
            sweeps[sweeps.carrier == mine],
            pub.rename(columns={"rmse": "rmse_pub", "rmse_common": "common_pub"}),
            {"rmse": "rmse_pub", "rmse_common_nearest": "common_pub"})
    return out


def check_floors(floors):
    """The floors without coding, against the published ones."""
    out = {}
    p = cfg.RESULTS_DIR / "level19_direct.csv"
    if p.exists():
        pub = pd.read_csv(p, float_precision="round_trip").set_index("scene")
        f = floors.set_index("scene")
        for mine, theirs in (("floor/l20/nearest", "floor20"),
                             ("floor/l19_direct/nearest", "floor19_direct"),
                             ("floor/l19_aggregate/nearest", "floor19_agg")):
            both = f.index.intersection(pub.index)
            rel = (f.loc[both, mine] / pub.loc[both, theirs] - 1).abs().dropna()
            out[mine] = dict(regions=int(rel.size),
                             max_relative_difference=float(rel.max()))
    return out


def check_masks(floors):
    """One mask for the six chains and the native crop."""
    utm = pd.read_csv(cfg.RESULTS_DIR / "utm_codec_bench.csv",
                      usecols=["scene", "common_mask_id"],
                      dtype={"common_mask_id": str}).drop_duplicates()
    m = floors.merge(utm, on="scene", how="left")
    same = m.mask_id.astype(str) == m.common_mask_id
    if not same.all():
        raise SystemExit("not scored on the published common mask on: "
                         + ", ".join(m.scene[~same]))
    return dict(regions_on_published_mask=int(same.sum()),
                pixels_outside_lattice_l20=int(floors.clamped_l20.sum()),
                pixels_outside_lattice_l19=int(floors.clamped_l19.sum()),
                offset_q99_l20_max=float(floors.offset_q99_l20.max()),
                offset_q99_l19_max=float(floors.offset_q99_l19.max()),
                mask_fraction_min=float(floors.mask_fraction.min()),
                mask_fraction_max=float(floors.mask_fraction.max()))


# --- analysis ----------------------------------------------------------------
def chain_frame(sweeps, chain):
    carrier, read = chain.split("/")
    d = sweeps[sweeps.carrier == carrier]
    return d.assign(err=d[f"rmse_common_{read}"])


def native_frame():
    """The native crop, scored against its own observation on the mask."""
    utm = pd.read_csv(cfg.RESULTS_DIR / "utm_codec_bench.csv",
                      float_precision="round_trip")
    if not common_reference.scored_on_mask(
            utm[utm.codec.isin(cfg.COMPRESSOR_CODECS)]):
        raise SystemExit("utm_codec_bench.csv was not scored on the common mask")
    return utm.assign(err=utm.rmse_common)


def _stats(ratios):
    t = st.paired_ratio_test(list(ratios))
    return {k: (None if isinstance(t[k], float) and not np.isfinite(t[k]) else t[k])
            for k in ("n", "median", "lo", "hi", "ci_lo", "ci_hi", "p", "p_sign",
                      "n_above_one")}


def reached(frame, scenes, target, codecs):
    """Regions on which the oracle's codec brackets the target on this chain."""
    return [s for s in scenes
            if st.oracle_bracketed(frame, s, codecs, target, "rmse", "err")]


def size_ratio(a, b, scenes, target, codecs):
    """Size of chain a over chain b at a target, where both bracket it."""
    ra, rb = set(reached(a, scenes, target, codecs)), set(reached(b, scenes, target, codecs))
    r = {}
    for s in sorted(ra & rb):
        x = st.best_of_codecs_size(a, s, codecs, target, rmse_col="err")
        y = st.best_of_codecs_size(b, s, codecs, target, rmse_col="err")
        if np.isfinite(x) and np.isfinite(y) and y > 0:
            r[s] = x / y
    return dict(reached_a=len(ra), reached_b=len(rb), both=len(ra & rb),
                **_stats(r.values())), r


def error_ratio(a, b, scenes, fraction, codecs):
    """Error of chain a over chain b at a byte budget, where both bracket it."""
    budget = fraction * cfg.SHARED_RAW
    r = {}
    for s in scenes:
        if not (st.oracle_bracketed(a, s, codecs, budget, "budget", "err")
                and st.oracle_bracketed(b, s, codecs, budget, "budget", "err")):
            continue
        x = st.best_of_codecs_rmse(a, s, codecs, budget, rmse_col="err")
        y = st.best_of_codecs_rmse(b, s, codecs, budget, rmse_col="err")
        if np.isfinite(x) and np.isfinite(y) and y > 0:
            r[s] = x / y
    return _stats(r.values()), r


# level-19 chain -> the level-20 chains it is compared with
PAIRS = [(f"{c}/{r}", f"l20/{q}")
         for c in ("l19_aggregate", "l19_direct")
         for r, q in (("nearest", "nearest"), ("bilinear", "bilinear"),
                      ("bilinear", "nearest"))]


def floor_digest(floors, scenes):
    f = floors[floors.scene.isin(scenes)].set_index("scene")
    out = {"n": int(len(f)), "median": {}, "over_l20_same_read": {},
           "bilinear_over_nearest": {}, "squared_error_removed_by_bilinear": {}}
    for chain in CHAINS:
        out["median"][chain] = float(f[f"floor/{chain}"].median())
    for c in ("l19_direct", "l19_aggregate"):
        for r in READS:
            out["over_l20_same_read"][f"{c}/{r}"] = _stats(
                f[f"floor/{c}/{r}"] / f[f"floor/l20/{r}"])
        out["over_l20_same_read"][f"{c}/bilinear over l20/nearest"] = _stats(
            f[f"floor/{c}/bilinear"] / f["floor/l20/nearest"])
    for c in CARRIERS:
        q = f[f"floor/{c}/bilinear"] / f[f"floor/{c}/nearest"]
        out["bilinear_over_nearest"][c] = _stats(q)
        out["squared_error_removed_by_bilinear"][c] = float(1 - (q ** 2).median())
    d, a = f["floor/l19_direct/bilinear"], f["floor/l19_aggregate/bilinear"]
    out["direct_over_aggregate"] = {
        r: _stats(f[f"floor/l19_direct/{r}"] / f[f"floor/l19_aggregate/{r}"])
        for r in READS}
    out["direct_below_aggregate_bilinear"] = int((d < a).sum())
    return out


def comparison(sweeps, native, scenes, codecs):
    frames = {c: chain_frame(sweeps, c) for c in CHAINS}
    out, per_region = {"n": len(scenes), "targets": {}, "budgets": {}}, []
    for t in TARGETS:
        e = {"reached": {"native": len(reached(native, scenes, t, codecs))},
             "over_native": {}, "over_l20": {}}
        for c in CHAINS:
            e["reached"][c] = len(reached(frames[c], scenes, t, codecs))
            e["over_native"][c], r = size_ratio(frames[c], native, scenes, t, codecs)
            for s in scenes:
                per_region.append(dict(
                    scene=s, chain=c, kind="size_at_rmse", at=t,
                    value=st.best_of_codecs_size(frames[c], s, codecs, t,
                                                 rmse_col="err"),
                    bracketed=bool(st.oracle_bracketed(frames[c], s, codecs, t,
                                                       "rmse", "err")),
                    over_native=r.get(s, np.nan)))
        for a, b in PAIRS:
            e["over_l20"][f"{a} over {b}"], _ = size_ratio(
                frames[a], frames[b], scenes, t, codecs)
        out["targets"][f"{t:g}"] = e
    for f in BUDGETS:
        e = {"over_native": {}, "over_l20": {}}
        for c in CHAINS:
            e["over_native"][c], r = error_ratio(frames[c], native, scenes, f, codecs)
            for s in scenes:
                per_region.append(dict(
                    scene=s, chain=c, kind="rmse_at_budget", at=f,
                    value=st.best_of_codecs_rmse(frames[c], s, codecs,
                                                 f * cfg.SHARED_RAW, rmse_col="err"),
                    bracketed=bool(st.oracle_bracketed(
                        frames[c], s, codecs, f * cfg.SHARED_RAW, "budget", "err")),
                    over_native=r.get(s, np.nan)))
        for a, b in PAIRS:
            e["over_l20"][f"{a} over {b}"], _ = error_ratio(
                frames[a], frames[b], scenes, f, codecs)
        out["budgets"][f"{f:g}"] = e
    return out, pd.DataFrame(per_region)


def published_digest(sweeps, codecs):
    """The common-reference block of level19_rd.json, from the new rows.

    Same regions, same rules, same read: the numbers the paper prints for
    level 19 against level 20 under the nearest read must come out of this
    sweep as they came out of the published one.
    """
    p = cfg.RESULTS_DIR / "level19_rd.json"
    if not p.exists():
        return {}
    pub = json.loads(p.read_text(encoding="utf-8")).get("common_reference", {})
    out = {}
    l20 = chain_frame(sweeps, "l20/nearest")
    for mine, theirs in (("l19_aggregate", "aggregate"), ("l19_direct", "direct")):
        ref = pub.get("carriers", {}).get(theirs)
        if ref is None:
            continue
        a = chain_frame(sweeps, f"{mine}/nearest")
        scenes = sorted(set(a.scene) & set(l20.scene))
        e = {"regions": len(scenes), "regions_published": ref["n_regions"]}
        s, _ = size_ratio(a, l20, scenes, 1e-2, codecs)
        r = ref["rmse"]["0.01"]
        e["rmse_0.01"] = dict(
            reached_l19=[s["reached_a"], r["reached_l19"]],
            reached_l20=[s["reached_b"], r["reached_l20"]],
            n=[s["n"], r["l19_over_l20_size"]["n"]],
            median=[s["median"], r["l19_over_l20_size"]["median"]])
        for f in BUDGETS:
            b, _ = error_ratio(a, l20, scenes, f, codecs)
            r = ref["budget"][f"{f:g}"]
            e[f"budget_{f:g}"] = dict(n=[b["n"], r["n"]],
                                      median=[b["median"], r["median"]])
        out[mine] = e
    return out


def analyse():
    sweeps = pd.read_csv(SWEEPS_CSV, float_precision="round_trip")
    floors = pd.read_csv(FLOORS_CSV, float_precision="round_trip",
                         dtype={"mask_id": str})
    codecs = list(cfg.COMPRESSOR_CODECS)
    native = native_frame()
    every = sorted(floors.scene)
    common = sorted(floors.scene[floors.direct])
    summary = dict(
        level19=LEVEL19, level20=cfg.LEVEL, chains=list(CHAINS),
        targets=list(TARGETS), budgets=list(BUDGETS), codecs=codecs,
        regions=dict(all=len(every), three_carriers=len(common),
                     without_direct=sorted(set(every) - set(common))),
        mask=check_masks(floors), anchors=check_anchors(sweeps),
        floors_published=check_floors(floors),
        published_digest=published_digest(sweeps, codecs),
        floors=floor_digest(floors, common))
    summary["comparison"], per_region = comparison(sweeps, native, common, codecs)
    if common != every:
        # the carriers that need no window, on every region
        two = sweeps[sweeps.carrier != "l19_direct"]
        summary["comparison_all_regions"], _ = comparison_subset(
            two, native, every, codecs)
        summary["floors_all_regions"] = floor_digest_subset(floors, every)
    per_region.to_csv(REGIONS_CSV, index=False)
    SUMMARY_JSON.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    SUMMARY_MD.write_text(markdown(summary), encoding="utf-8")
    print(markdown(summary))
    return summary


def comparison_subset(sweeps, native, scenes, codecs):
    """`comparison` restricted to the chains present in `sweeps`."""
    global CHAINS, PAIRS
    keep_c, keep_p = CHAINS, PAIRS
    have = set(sweeps.carrier.unique())
    CHAINS = tuple(c for c in keep_c if c.split("/")[0] in have)
    PAIRS = [p for p in keep_p if p[0].split("/")[0] in have]
    try:
        return comparison(sweeps, native, scenes, codecs)
    finally:
        CHAINS, PAIRS = keep_c, keep_p


def floor_digest_subset(floors, scenes):
    """Level 20 and the aggregate, which exist on every region."""
    f = floors[floors.scene.isin(scenes)].set_index("scene")
    out = {"n": int(len(f)), "median": {}, "over_l20_same_read": {},
           "bilinear_over_nearest": {}, "squared_error_removed_by_bilinear": {}}
    for c in ("l20", "l19_aggregate"):
        for r in READS:
            out["median"][f"{c}/{r}"] = float(f[f"floor/{c}/{r}"].median())
        q = f[f"floor/{c}/bilinear"] / f[f"floor/{c}/nearest"]
        out["bilinear_over_nearest"][c] = _stats(q)
        out["squared_error_removed_by_bilinear"][c] = float(1 - (q ** 2).median())
    for r in READS:
        out["over_l20_same_read"][f"l19_aggregate/{r}"] = _stats(
            f[f"floor/l19_aggregate/{r}"] / f[f"floor/l20/{r}"])
    out["over_l20_same_read"]["l19_aggregate/bilinear over l20/nearest"] = _stats(
        f["floor/l19_aggregate/bilinear"] / f["floor/l20/nearest"])
    return out


def _f(v, fmt=".3f"):
    return "--" if v is None or (isinstance(v, float) and not np.isfinite(v)) \
        else format(v, fmt)


def _p(v):
    if v is None or not np.isfinite(v):
        return "--"
    return "<1e-4" if v < 1e-4 else f"{v:.3g}"


def markdown(s):
    L = [f"# Level {s['level19']} and level {s['level20']} under both reads", ""]
    m = s["mask"]
    L += [f"{s['regions']['all']} regions, {s['regions']['three_carriers']} with "
          f"the three carriers (the direct level-{s['level19']} carrier is rebuilt "
          f"from the native window; without it: "
          f"{', '.join(s['regions']['without_direct']) or 'none'}).", "",
          f"Mask: {m['regions_on_published_mask']} regions on the published "
          f"common mask ({100*m['mask_fraction_min']:.1f} to "
          f"{100*m['mask_fraction_max']:.1f} % of the crop); pixels of the mask "
          f"outside the lattice of centres: {m['pixels_outside_lattice_l20']} at "
          f"level {s['level20']}, {m['pixels_outside_lattice_l19']} at level "
          f"{s['level19']}.", "", "## Published rows encoded again", "",
          "| sweep | rows | unmatched | files identical | largest relative "
          "difference of an error |", "|---|---|---|---|---|"]
    for k, a in s["anchors"].items():
        worst = max(v for kk, v in a.items()
                    if kk.endswith("max_relative_difference") and not kk.startswith("bytes"))
        L.append(f"| {k} | {a['rows']} | {a['unmatched']} | {a['bytes_identical']} "
                 f"| {worst:.1e} |")
    if s.get("floors_published"):
        L += ["", "Floors against level19_direct.csv: " + "; ".join(
            f"{k} on {v['regions']} regions within {v['max_relative_difference']:.1e}"
            for k, v in s["floors_published"].items()) + "."]
    if s.get("published_digest"):
        L += ["", "Published digest (level19_rd.json), [here, published]:", ""]
        for c, e in s["published_digest"].items():
            L.append(f"- {c}: " + "; ".join(
                f"{k} " + ", ".join(f"{kk} {vv}" for kk, vv in v.items())
                for k, v in e.items() if isinstance(v, dict)))
    fl = s["floors"]
    L += ["", f"## Error without coding ({fl['n']} regions)", "",
          "| chain | median floor | over level 20, same read | range |",
          "|---|---|---|---|"]
    for c in s["chains"]:
        o = fl["over_l20_same_read"].get(c)
        L.append(f"| {c} | {fl['median'][c]:.5f} | "
                 f"{_f(o['median']) if o else '1'} | "
                 f"{_f(o['lo'])+' to '+_f(o['hi']) if o else ''} |")
    L += ["", "| carrier | bilinear over nearest | squared error removed |",
          "|---|---|---|"]
    for c, o in fl["bilinear_over_nearest"].items():
        L.append(f"| {c} | {_f(o['median'])} ({_f(o['lo'])} to {_f(o['hi'])}) | "
                 f"{100*fl['squared_error_removed_by_bilinear'][c]:.0f} % |")
    for c in ("l19_direct", "l19_aggregate"):
        o = fl["over_l20_same_read"][f"{c}/bilinear over l20/nearest"]
        L.append(f"\n{c} read bilinearly over level 20 read by the nearest cell: "
                 f"{_f(o['median'])} ({_f(o['lo'])} to {_f(o['hi'])}), above one on "
                 f"{o['n_above_one']} of {o['n']}.")
    blocks = [("three carriers", s["comparison"])]
    if "comparison_all_regions" in s:
        blocks.append(("every region, without the direct carrier",
                       s["comparison_all_regions"]))
    for label, comp in blocks:
        n = comp["n"]
        for t, e in comp["targets"].items():
            L += ["", f"## Target RMSE {t} ({label}, {n} regions)", "",
                  f"Native crop reaches it on {e['reached']['native']}.", "",
                  "| chain | reached | both with native | size over native | "
                  "interval | p |", "|---|---|---|---|---|---|"]
            for c, o in e["over_native"].items():
                L.append(f"| {c} | {e['reached'][c]} | {o['n']} | {_f(o['median'])} "
                         f"| {_f(o['ci_lo'])} to {_f(o['ci_hi'])} | {_p(o['p'])} |")
            L += ["", "| level 19 over level 20 | reached | both | size ratio | "
                  "range | p |", "|---|---|---|---|---|---|"]
            for k, o in e["over_l20"].items():
                L.append(f"| {k} | {o['reached_a']} / {o['reached_b']} | {o['n']} | "
                         f"{_f(o['median'])} | {_f(o['lo'])} to {_f(o['hi'])} | "
                         f"{_p(o['p'])} |")
        for f, e in comp["budgets"].items():
            L += ["", f"## Budget {100*float(f):g} % of the raw tile ({label}, "
                  f"{n} regions)", "",
                  "| chain | n | error over native | range |", "|---|---|---|---|"]
            for c, o in e["over_native"].items():
                L.append(f"| {c} | {o['n']} | {_f(o['median'])} | "
                         f"{_f(o['lo'])} to {_f(o['hi'])} |")
            L += ["", "| level 19 over level 20 | n | error ratio | range | p |",
                  "|---|---|---|---|---|"]
            for k, o in e["over_l20"].items():
                L.append(f"| {k} | {o['n']} | {_f(o['median'])} | "
                         f"{_f(o['lo'])} to {_f(o['hi'])} | {_p(o['p'])} |")
    return "\n".join(L) + "\n"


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
        scenes = args.regions or published_scenes()
        excluded = sorted(set(cfg.window_mismatched_scenes()) & set(scenes))
        if excluded:
            print(f"direct carrier skipped for {excluded} (window is not the "
                  f"product the tile was built from; window_radiometry.py)")
        print(f"{len(scenes)} region(s), {len(CARRIERS)} carriers, "
              f"{len(READS)} reads, {args.jobs} job(s)")
        failures = encode(scenes, args.jobs, args.force)
        if failures:
            print(f"{len(failures)} region(s) failed:")
            for s, why in failures:
                print(f"  {s}: {why}")
            return 2
    assemble()
    if args.no_analyse:
        return 0
    analyse()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
