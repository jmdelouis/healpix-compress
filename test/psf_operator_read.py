"""The PSF-aware tile read through its own forward operator, on 40 regions.

Why
---
The paper prices the PSF-aware transfer (Section V-L) and did not score its
tile against the observation. The sweep that did, in September 2026, read
the decoded tile with a Gaussian half as wide as the transfer's
(common_reference.py passed a standard deviation where healpix-resample
expects twice it); it was withdrawn in November, the reader was corrected,
and the measurement was redone on four regions without coding
(psf_matched_floor.py). The review of 18 December 2026 (experiment C3) asks
for the missing half: the 40 regions, with coding, against the
Clough--Tocher tile read bilinearly and the native crop, at a byte budget.

The sweep itself is the existing pipeline, run again with the corrected
reader, and it replaces the withdrawn files of the same names:

    python run_codec_bench.py --grid hpx --resampler psf \
        --common-reference --cr-mode psf --force
    python update_paper_numbers.py --metric common --resampler psf --cr-mode psf
    python reader_rescore.py

This script reads the stored sweeps and puts four chains side by side, each
scored against the same observation on the same eroded intersection mask:

    psf/operator   the PSF-aware tile, decoded, read through the forward
                   operator it was built with (a 12.5 m FWHM Gaussian);
    ct/bilinear    the Clough--Tocher tile read bilinearly;
    ct/nearest     the Clough--Tocher tile read by the containing cell;
    native         the native crop.

What it measures is fidelity to the product: the operator returns the
pixels the tile was fitted to, so a small error says the tile kept what was
observed, not that it restored the scene (Appendix B measures that, on a
synthetic field).

Usage
-----
    python psf_operator_read.py

Writes results/psf_operator_read.json, .md and psf_operator_read_regions.csv.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

import paper_config as cfg
import paper_stats as st
import common_reference
import level19_reads as lr

CHAINS = {"psf/operator": "hpx_codec_bench__psf__psf.csv",
          "ct/bilinear": "hpx_codec_bench__bilinear.csv",
          "ct/nearest": "hpx_codec_bench.csv"}
# the published sweep of the same tiles, scored against the tile alone
PUBLISHED_SWEEP = "hpx_codec_bench__psf.csv"
FLOORS = {"psf/operator": "common_reference_floor__psf__psf.csv",
          "ct/bilinear": "common_reference_floor__bilinear.csv",
          "ct/nearest": "common_reference_floor.csv"}
# chain a, chain b: a over b, where both bracket the target or the budget
PAIRS = (("psf/operator", "native"), ("psf/operator", "ct/bilinear"),
         ("ct/bilinear", "native"))
OUT_JSON = cfg.RESULTS_DIR / "psf_operator_read.json"
OUT_MD = cfg.RESULTS_DIR / "psf_operator_read.md"
OUT_REGIONS = cfg.RESULTS_DIR / "psf_operator_read_regions.csv"


def _read(name):
    p = cfg.RESULTS_DIR / name
    if not p.exists():
        raise SystemExit(f"{p} is missing; see the docstring for the sweep")
    return pd.read_csv(p, float_precision="round_trip",
                       dtype={"common_mask_id": str})


def frames():
    out = {}
    for chain, name in CHAINS.items():
        d = _read(name)
        if not common_reference.scored_on_mask(
                d[d.codec.isin(cfg.COMPRESSOR_CODECS)]):
            raise SystemExit(f"{name} was not scored on the common mask")
        out[chain] = d.assign(err=d.rmse_common)
    out["native"] = lr.native_frame()
    return out


def check_sweep(fr):
    """Is the operator sweep the published PSF sweep, read differently?

    Same tiles, same settings: the files and the errors against the tile
    must be those of hpx_codec_bench__psf.csv, and the mask that of the
    native side.
    """
    codecs = list(cfg.COMPRESSOR_CODECS)
    new = fr["psf/operator"]
    new = new[new.codec.isin(codecs)]
    pub = _read(PUBLISHED_SWEEP)
    pub = pub[pub.codec.isin(codecs)][["scene", "codec", "config_json",
                                       "total_bytes", "rmse"]]
    out = dict(published_sweep=lr._agreement(
        new, pub.rename(columns={"rmse": "rmse_pub"}), {"rmse": "rmse_pub"}))
    utm = fr["native"][["scene", "common_mask_id", "common_mask_pixels"]] \
        .drop_duplicates()
    m = new[["scene", "common_mask_id", "common_mask_pixels"]].drop_duplicates() \
        .merge(utm, on="scene", suffixes=("", "_utm"))
    same = (m.common_mask_id.astype(str) == m.common_mask_id_utm.astype(str)) \
        & (m.common_mask_pixels == m.common_mask_pixels_utm)
    if not same.all():
        raise SystemExit("the operator sweep and the native sweep were not "
                         "scored on the same mask: " + ", ".join(m.scene[~same]))
    out["regions_on_the_native_mask"] = int(same.sum())
    fl = _read(FLOORS["psf/operator"])
    modes = sorted(set(fl["mode"].astype(str)))
    if modes != ["psf"]:
        raise SystemExit(f"{FLOORS['psf/operator']}: the operator fell back "
                         f"to another read on some regions ({modes})")
    out["operator"] = dict(
        regions=int(len(fl)), modes=modes,
        scale_m=sorted(set(round(float(v), 4) for v in fl.scale_m)),
        fwhm_m=float(np.sqrt(2.0 * np.log(2.0)) * fl.scale_m.median()),
        constant_field_min=float(fl.support_median.min()),
        constant_field_max=float(fl.support_median.max()))
    p = cfg.RESULTS_DIR / "psf_matched_floor.json"
    if p.exists():
        rows = [r for r in json.loads(p.read_text(encoding="utf-8"))["rows"]
                if r.get("variant") == "deposit_lam1e-3"]
        f = fl.set_index("scene").representation_floor_rmse
        rel = [abs(f[r["scene"]] / r["psf_fwhm12.5_matched"] - 1) for r in rows
               if r["scene"] in f.index]
        out["four_regions_of_november"] = dict(
            regions=len(rel), max_relative_difference=float(max(rel)))
    return out


def floors(scenes):
    f = pd.DataFrame({c: _read(n).set_index("scene").representation_floor_rmse
                      for c, n in FLOORS.items()}).loc[scenes]
    std = _read(FLOORS["psf/operator"]).set_index("scene").utm_std_on_mask.loc[scenes]
    out = {"n": int(len(f)), "chains": {}}
    for c in FLOORS:
        out["chains"][c] = dict(median=float(f[c].median()), lo=float(f[c].min()),
                                hi=float(f[c].max()),
                                share_of_std_median=float((f[c] / std).median()))
    for other in ("ct/bilinear", "ct/nearest"):
        out[f"psf/operator over {other}"] = lr._stats(f["psf/operator"] / f[other])
    return out, f


def transmission(fr, scenes):
    """How much of the tile's coding error reaches the native pixels.

    The sweep stores both errors of every setting: against the tile (rmse)
    and, through the operator, against the observation (rmse_common). The
    part of the second that coding added is taken in quadrature above the
    uncoded floor, on the settings that sit at least three floors up, and
    divided by the first. Below one, the operator averages the coding error
    of neighbouring cells, and the tile may be coded more coarsely than its
    own error suggests.
    """
    d = fr["psf/operator"]
    d = d[d.codec.isin(cfg.COMPRESSOR_CODECS) & d.scene.isin(scenes)]
    floor = d.scene.map(_read(FLOORS["psf/operator"]).set_index("scene")
                        .representation_floor_rmse)
    d = d.assign(floor=floor)
    d = d[(d.rmse > 0) & (d.rmse_common >= 3.0 * d.floor)]
    share = np.sqrt(d.rmse_common ** 2 - d.floor ** 2) / d.rmse
    per_region = share.groupby(d.scene).median()
    fine = share[d.rmse <= 1e-3].groupby(d.scene[d.rmse <= 1e-3]).median()
    return dict(settings=int(len(d)), regions=int(per_region.size),
                median=float(per_region.median()), lo=float(per_region.min()),
                hi=float(per_region.max()),
                median_below_1e3=float(fine.median()),
                regions_below_1e3=int(fine.size),
                by_codec={c: float(share[d.codec == c].median())
                          for c in cfg.COMPRESSOR_CODECS})


def comparison(fr, scenes):
    codecs = list(cfg.COMPRESSOR_CODECS)
    need = cfg.MIN_BRACKETED * len(scenes)
    out, per_region = {"targets": {}, "budgets": {}}, []
    for t in cfg.TARGET_RMSE:
        e = {"reached": {c: len(lr.reached(fr[c], scenes, t, codecs)) for c in fr}}
        for a, b in PAIRS:
            d, r = lr.size_ratio(fr[a], fr[b], scenes, t, codecs)
            d["reportable"] = bool(d["n"] >= need)
            e[f"{a} over {b}"] = d
            if (a, b) == PAIRS[0]:
                for s in scenes:
                    per_region.append(dict(scene=s, kind="size_at_rmse", at=t,
                                           psf_operator_over_native=r.get(s, np.nan)))
        out["targets"][f"{t:g}"] = e
    for frac in sorted(cfg.BUDGETS):
        e = {}
        for a, b in PAIRS:
            d, r = lr.error_ratio(fr[a], fr[b], scenes, frac, codecs)
            d["reportable"] = bool(d["n"] >= need)
            e[f"{a} over {b}"] = d
            if (a, b) == PAIRS[0]:
                for s in scenes:
                    per_region.append(dict(scene=s, kind="rmse_at_budget", at=frac,
                                           psf_operator_over_native=r.get(s, np.nan)))
        out["budgets"][f"{frac:g}"] = e
    return out, pd.DataFrame(per_region)


def paper_protocol():
    """The rows of update_paper_numbers.py for this chain: the ratio to the
    native side under the illustrative overhead and with none, Holm-adjusted
    over the targets the chain admits."""
    p = cfg.RESULTS_DIR / "paper_numbers_common_psf_psf.json"
    if not p.exists():
        return {}
    doc = json.loads(p.read_text(encoding="utf-8"))
    out = {"n_regions": int(doc["n_regions"]), "gamma": float(doc["gamma_utm"]),
           "rows": {}}
    for t in doc["targets"]:
        test, g1 = t.get("test") or {}, t.get("test_gamma1") or {}
        fin = lambda v: (None if v is None or not np.isfinite(v) else float(v))  # noqa: E731
        out["rows"][f"{t['kind']} {float(t['target']):g}"] = dict(
            n=int(test.get("n") or 0), bracketed=float(t["bracketed_fraction"]),
            reported=bool(float(t["bracketed_fraction"]) >= cfg.MIN_BRACKETED
                          and (test.get("n") or 0) >= cfg.MIN_SCENES),
            median=fin(test.get("median")), ci_lo=fin(test.get("ci_lo")),
            ci_hi=fin(test.get("ci_hi")), p_holm=fin(t.get("p_holm")),
            median_gamma1=fin(g1.get("median")), ci_lo_gamma1=fin(g1.get("ci_lo")),
            ci_hi_gamma1=fin(g1.get("ci_hi")))
    return out


def markdown(s):
    f, p = lr._f, lr._p
    L = ["# The PSF-aware tile read through its own forward operator", "",
         f"{s['n']} regions. Every chain is scored against the observation on "
         "the eroded intersection mask of the published sweeps.", "",
         "## Is it the published PSF sweep, read differently?", ""]
    a = s["checks"]["published_sweep"]
    L += [f"- rows {a['rows']}, unmatched {a['unmatched']}, files of the same "
          f"size {a['bytes_identical']}, error against the tile within "
          f"{a['rmse_max_relative_difference']:.1e}",
          f"- regions on the mask of the native side: "
          f"{s['checks']['regions_on_the_native_mask']}"]
    o = s["checks"]["operator"]
    L.append(f"- operator: {o['regions']} regions, mode {o['modes']}, FWHM "
             f"{o['fwhm_m']:.2f} m, constant field read as "
             f"{o['constant_field_min']:.4f} to {o['constant_field_max']:.4f}")
    if "four_regions_of_november" in s["checks"]:
        n = s["checks"]["four_regions_of_november"]
        L.append(f"- floors of the {n['regions']} regions of psf_matched_floor.json "
                 f"reproduced within {n['max_relative_difference']:.1e}")
    L += ["", "## Error without coding", "",
          "| chain | median | range | share of the scene's std |", "|---|---|---|---|"]
    for c, d in s["floors"]["chains"].items():
        L.append(f"| {c} | {d['median']:.3e} | {d['lo']:.2e} to {d['hi']:.2e} | "
                 f"{100 * d['share_of_std_median']:.2f} % |")
    for k in ("psf/operator over ct/bilinear", "psf/operator over ct/nearest"):
        d = s["floors"][k]
        L.append(f"\n{k}: median {d['median']:.4f} ({d['lo']:.4f} to {d['hi']:.4f}).")
    tr = s["transmission"]
    L += ["", "## Coding error passed on by the operator", "",
          f"Over {tr['settings']} settings of {tr['regions']} regions, the error "
          f"coding adds on the native pixels is {tr['median']:.2f} of the tile's "
          f"own coding error in median ({tr['lo']:.2f} to {tr['hi']:.2f} per "
          f"region); {tr['median_below_1e3']:.2f} on the settings whose tile "
          "error is at most 1e-3. By codec: "
          + ", ".join(f"{c} {v:.2f}" for c, v in tr["by_codec"].items()) + "."]
    for t, e in s["comparison"]["targets"].items():
        L += ["", f"## Target RMSE {t}", "",
              "reached: " + ", ".join(f"{c} {n}" for c, n in e["reached"].items()), "",
              "| size ratio | both | median | interval | range | p | reportable |",
              "|---|---|---|---|---|---|---|"]
        for k, d in e.items():
            if k == "reached":
                continue
            L.append(f"| {k} | {d['n']} | {f(d['median'])} | {f(d['ci_lo'])} to "
                     f"{f(d['ci_hi'])} | {f(d['lo'])} to {f(d['hi'])} | {p(d['p'])} | "
                     f"{'yes' if d['reportable'] else 'no'} |")
    for b, e in s["comparison"]["budgets"].items():
        L += ["", f"## Budget {100 * float(b):g} % of the raw tile", "",
              "| error ratio | n | median | interval | range | p | reportable |",
              "|---|---|---|---|---|---|---|"]
        for k, d in e.items():
            L.append(f"| {k} | {d['n']} | {f(d['median'])} | {f(d['ci_lo'])} to "
                     f"{f(d['ci_hi'])} | {f(d['lo'])} to {f(d['hi'])} | {p(d['p'])} | "
                     f"{'yes' if d['reportable'] else 'no'} |")
    pp = s.get("paper_protocol") or {}
    if pp:
        L += ["", f"## Under the rules of the paper (update_paper_numbers.py, "
              f"overhead {pp['gamma']:g})", "",
              "| target | n | bracketed | reported | median | p Holm | with no "
              "overhead | interval |", "|---|---|---|---|---|---|---|---|"]
        for k, d in pp["rows"].items():
            L.append(f"| {k} | {d['n']} | {100 * d['bracketed']:.0f} % | "
                     f"{'yes' if d['reported'] else 'no'} | {f(d['median'])} | "
                     f"{p(d['p_holm']) if d['p_holm'] is not None else '--'} | "
                     f"{f(d['median_gamma1'])} | {f(d['ci_lo_gamma1'])} to "
                     f"{f(d['ci_hi_gamma1'])} |")
    return "\n".join(L) + "\n"


def main() -> int:
    fr = frames()
    scenes = sorted(set.intersection(*(set(d.scene) for d in fr.values())))
    fl, _ = floors(scenes)
    s = dict(n=len(scenes), chains=list(fr), codecs=list(cfg.COMPRESSOR_CODECS),
             min_bracketed=cfg.MIN_BRACKETED, checks=check_sweep(fr), floors=fl)
    s["transmission"] = transmission(fr, scenes)
    s["comparison"], per_region = comparison(fr, scenes)
    s["paper_protocol"] = paper_protocol()
    per_region.to_csv(OUT_REGIONS, index=False)
    OUT_JSON.write_text(json.dumps(s, indent=1), encoding="utf-8")
    OUT_MD.write_text(markdown(s), encoding="utf-8")
    print(markdown(s))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
