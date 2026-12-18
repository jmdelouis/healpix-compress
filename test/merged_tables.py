"""Three merged tables for the body of the paper (revision 5, phase 5).

The reviews asked for fewer, denser tables. Three groups of three said the
same thing from adjacent angles and are merged here, each from the digests
its source scripts already write, so that a re-run of any source script and
of this one keeps the merged table in step:

    table_synthesis.tex   the verdict per RMSE target in one place:
                          overhead-free ratio (= gamma_star), IQR, the
                          recovered fraction f(e), the win fractions at three
                          overheads, the inconclusive band, and the ratio,
                          corrected p-value and verdict at the illustrative
                          overhead. Replaces the headline, gamma-continuous
                          and constant-RMSE tables.
                          Sources: gamma_analysis.analyse("self"),
                          results/paper_numbers_self.json.

    table_floors.tex      every transfer-and-read floor against the native
                          observation: by class for the main chain, by reader
                          for the Clough--Tocher tiles, and the two level-19
                          carriers (the PSF-aware tiles are not scored
                          against the observation since revision 7).
                          Replaces the representation-floor, reader-floor and
                          level-19-direct tables.
                          Sources: results/common_reference_floor.csv,
                          results/reader_floor.csv, results/level19_direct.json.

    table_transfer.tex    what the transfer costs: the three carriers against
                          the native crop at gamma = 1, their cost relative to
                          Clough--Tocher, the lossless size and compressed
                          fraction by transfer, and the accuracy and spectral
                          columns of the kernel ablation.
                          Replaces the transfer-cost, compactability and
                          kernel-ablation tables.
                          Sources: results/transfer_cost_digest.json,
                          results/compactability.csv, results/kernel_ablation.csv.

Usage
-----
    python merged_tables.py            # writes the three tables
    python merged_tables.py --only synthesis
"""

from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd

import paper_config as cfg

# Block (c) of the transfer table (accuracy by kernel) moved to the data
# deposit on 2026-11-22; True prints it again.
KEEP_BLOCK_C = False

RMSE_LABEL = {1e-4: r"$10^{-4}$", 3e-4: r"$3\times10^{-4}$", 1e-3: r"$10^{-3}$",
              3e-3: r"$3\times10^{-3}$", 1e-2: r"$10^{-2}$"}


def _label(t):
    return RMSE_LABEL.get(float(t), f"${float(t):g}$")


def _p(v):
    if v is None or not np.isfinite(v):
        return "--"
    if v < 1e-4:
        return r"$<10^{-4}$"
    return f"{v:.3f}"


def _caption(title, label):
    return "\n".join(cfg.tex_caption(title, label))


# --- 1. synthesis ------------------------------------------------------------
def aggregate_ratio_gamma1(metric="self"):
    """Summed HEALPix bytes over summed UTM bytes at each RMSE target, gamma=1.

    An archive pays the sum of its files, not the median of per-region
    ratios, and the regions that weigh most (urban, agriculture) are also the
    least favourable to HEALPix at intermediate targets (review M2 of
    2026-11-22). Same population as the paired test of each target (the keys
    of its ``ratios``), same oracle codec and interpolation as
    update_paper_numbers._ratio_rows, no overhead on either side.
    """
    import update_paper_numbers as up
    import paper_stats as st
    hpx, utm, scenes, rmse_col = up.load(metric)
    codecs = [c for c in cfg.COMPRESSOR_CODECS
              if c in set(hpx.codec) or c in set(utm.codec)]
    doc = json.loads((cfg.RESULTS_DIR / f"paper_numbers_{metric}.json").read_text())
    out = {}
    for t in doc["targets"]:
        if t["kind"] != "rmse" or not t.get("ratios"):
            continue
        target = float(t["target"])
        h = [st.best_of_codecs_size(hpx, s_, codecs, target, rmse_col=rmse_col)
             for s_ in t["ratios"]]
        u = [st.best_of_codecs_size(utm, s_, codecs, target, gamma=1.0,
                                    rmse_col=rmse_col)
             for s_ in t["ratios"]]
        ok = [(a, b) for a, b in zip(h, u) if np.isfinite(a) and np.isfinite(b)]
        if ok:
            out[round(target, 12)] = (sum(a for a, _ in ok) / sum(b for _, b in ok),
                                      len(ok))
    return out


def lossless_ratio_gamma1(metric="self"):
    """HEALPix over UTM bytes at each grid's smallest lossless point, gamma=1.

    Sentinel-2 is archived without loss, and the lossless ratio is not the raw
    2.58: the native values sit on the integer lattice of the product and the
    interpolated tile's do not (review M3 of 2026-11-22). "Lossless" is
    lossless after the 16-bit requantisation the image codecs receive
    (Appendix B-C), on both grids alike.
    """
    import update_paper_numbers as up
    hpx, utm, scenes, _ = up.load(metric)

    def best(df):
        d = df[df.codec.astype(str).str.contains("lossless")]
        return d.groupby("scene").total_bytes.min()

    bh, bu = best(hpx), best(utm)
    r = (bh / bu).dropna()
    if not len(r):
        return {}
    return {"n": int(len(r)), "median": float(r.median()), "lo": float(r.min()),
            "hi": float(r.max()),
            "total": float(bh[r.index].sum() / bu[r.index].sum()),
            "win_at_1": float((r < 1).mean()), "win_at_1.3": float((r < 1.3).mean()),
            "win_at_2": float((r < 2).mean())}


def table_synthesis():
    import gamma_analysis as ga
    df, gamma_utm, _ = ga.analyse("self")
    df = df[df.reported].sort_values("target")
    doc = json.loads((cfg.RESULTS_DIR / "paper_numbers_self.json").read_text())
    at_g = {}
    for t in doc["targets"]:
        # the JSON keeps every target; gamma_analysis says which are reported
        if t["kind"] == "rmse" and t.get("test", {}).get("n"):
            at_g[round(float(t["target"]), 12)] = t
    # The grid-only ratio, for the same targets: HEALPix against a native
    # raster given the transfer's own smoothing (Section V-G). Review R1 of
    # v6 asked for it here, beside the verdict, so that a reader cannot take
    # "HPX" at the loosest target without the condition that produces it.
    smoothed = {}
    sp = cfg.RESULTS_DIR / "support_controls_smoothed.csv"
    if sp.exists():
        sm = pd.read_csv(sp)
        if {"shift_x", "shift_y"} <= set(sm.columns):
            sm = sm[np.isclose(sm.shift_x, 0.5) & np.isclose(sm.shift_y, 0.5)]
        sm = sm[sm.hpx_both_bracketed]
        smoothed = {round(float(t), 12): g.ratio_hpx_smoothed.median()
                    for t, g in sm.groupby("target")}
    agg = aggregate_ratio_gamma1()

    rows = []
    ll = lossless_ratio_gamma1()
    if ll:
        rows.append(
            f"lossless (16 bit) & {ll['n']} & {ll['median']:.2f} & {ll['total']:.2f} & -- & -- & "
            f"{100*ll['win_at_1']:.0f} & {100*ll['win_at_1.3']:.0f} & "
            f"{100*ll['win_at_2']:.0f} & -- & {ll['median']/gamma_utm:.2f} & -- & UTM \\\\")
    for _, r in df.iterrows():
        t = at_g.get(round(float(r.target), 12))
        if t is None:
            continue
        sm_v = smoothed.get(round(float(r.target), 12))
        sm_txt = "--" if sm_v is None or not np.isfinite(sm_v) else f"{sm_v:.2f}"
        test, ph = t["test"], t.get("p_holm", np.nan)
        if ph is not None and np.isfinite(ph) and ph >= 0.05:
            verdict = "inconcl."
        else:
            verdict = "HPX" if test["median"] < 1 else "UTM"
        a = agg.get(round(float(r.target), 12))
        agg_txt = "--" if a is None else f"{a[0]:.2f}"
        inc = ("--" if not np.isfinite(r.inconclusive_lo)
               else f"${r.inconclusive_lo:.2f}$--${r.inconclusive_hi:.2f}$")
        rows.append(
            f"{_label(r.target)} & {int(r.n)} & {r.gamma_star_median:.2f} & "
            f"{agg_txt} & "
            f"{r.recovered_fraction:.2f} & {sm_txt} & "
            f"{100*r['win_at_1']:.0f} & {100*r['win_at_1.3']:.0f} & "
            f"{100*r['win_at_2']:.0f} & {inc} & "
            f"{test['median']:.2f} & {_p(ph)} & {verdict} \\\\")
    if not rows:
        return ""
    return (
        "\\begin{table*}[t]\n\\centering\n"
        + _caption("The verdict per RMSE target: overhead-free ratio, critical "
                   "overhead and the illustrative operating point",
                   "tab:synthesis")
        + "\n\\footnotesize\n\\setlength{\\tabcolsep}{3pt}\n"
        "\\begin{tabular}{@{}lrrrrrrrrlrrl@{}}\n\\toprule\n"
        " & & \\multicolumn{4}{c}{$\\gamma=1$} & "
        "\\multicolumn{3}{c}{HPX smaller (\\% of $n$)} & & "
        f"\\multicolumn{{3}}{{c}}{{$\\gamma_{{\\mathrm{{tile}}}}={gamma_utm:g}$}} \\\\\n"
        "\\cmidrule(lr){3-6}\\cmidrule(lr){7-9}\\cmidrule(lr){11-13}\n"
        "Target RMSE & $n$ & $\\gamma_\\star$ & Total & $f(e)$ &  "
        "HPX/sm. & "
        "$\\gamma{=}1$ & $\\gamma{=}1.3$ & $\\gamma{=}2$ & Inconclusive $\\gamma$ & "
        "Ratio & $p_{\\mathrm{Holm}}$ & Verdict \\\\\n\\midrule\n"
        + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n"
        + "\n".join(cfg.tex_note(
            "$^{*}$The verdict is within-representation: each grid is scored "
            "against its own uncompressed raster, so the transfer's smoothing "
            "is charged to neither side. \\emph{HPX/sm.} is the same carrier "
            "against a native raster subjected to the half-pixel "
            "Clough--Tocher fixed-phase smoothing control of "
            "Section~\\ref{sec:support_controls}, a sensitivity control "
            "and not a phase-matched experiment: it stays "
            "above one at every target, so the grid alone never crosses "
            "parity. Section~\\ref{sec:common_reference} charges the transfer "
            "and the read to the carrier instead. \\emph{Total} is the summed "
            "compressed size of the HEALPix tiles over that of the native "
            "squares, on the same $n$ regions: the ratio an archive of these "
            "regions pays, where $\\gamma_\\star$ is the median of the "
            "per-region ratios."))
        + "\n\\end{table*}\n")


def _audit_admitted(df):
    """Drop the regions the window audit marks MISMATCH.

    The kernel ablation rebuilds every carrier from the window on disk; a
    window that is no longer the one the stored tile came from (Lake Geneva,
    Appendix B-E) cannot be compared with that tile, so block (c) is reported
    on the regions the audit admits, as the prose says. Revision 8: the
    re-run of the ablation covered all 40 regions, and the filter that had
    been implicit in a failed transfer step is now explicit.
    """
    p = cfg.RESULTS_DIR / "window_radiometry.csv"
    if not p.exists() or "scene" not in df:
        return df
    w = pd.read_csv(p)
    if "status" not in w:
        return df
    bad = set(w[w.status.astype(str).str.upper() == "MISMATCH"].scene)
    return df[~df.scene.isin(bad)]


# --- 2. floors ---------------------------------------------------------------
def _sci(x):
    return f"{x:.2e}".replace("e-0", "e-")


def table_floors():
    rows = []
    fl = pd.read_csv(cfg.RESULTS_DIR / "common_reference_floor.csv")
    fl = fl[fl["mode"] == "nearest"] if "mode" in fl else fl
    fl = fl.dropna(subset=["representation_floor_rmse"])
    std_col = "utm_std_on_mask" if "utm_std_on_mask" in fl else "utm_std"
    for cls, g in fl.groupby("scene_class"):
        pct = 100 * np.median(g.representation_floor_rmse / g[std_col])
        rows.append(f"level 20 & C--T & nearest & {cls} & {len(g)} & "
                    f"{_sci(g.representation_floor_rmse.median())} & {pct:.1f} & "
                    f"[{_sci(g.representation_floor_rmse.min())}, "
                    f"{_sci(g.representation_floor_rmse.max())}] & \\\\")
    pct = 100 * np.median(fl.representation_floor_rmse / fl[std_col])
    rows.append(f"level 20 & C--T & nearest & all & {len(fl)} & "
                f"{_sci(fl.representation_floor_rmse.median())} & {pct:.1f} & "
                f"[{_sci(fl.representation_floor_rmse.min())}, "
                f"{_sci(fl.representation_floor_rmse.max())}] & \\\\")
    rows.append("\\midrule")
    rf = pd.read_csv(cfg.RESULTS_DIR / "reader_floor.csv")
    rf = rf[rf.error.isna()] if "error" in rf else rf
    # Revision 7: the PSF-transferred tiles are no longer scored against the
    # observation. Their estimand is the latent field, so a floor against the
    # observation ranks nothing; only the Clough--Tocher reads are tabulated.
    names = {"clough_tocher": "C--T", "psf": "PSF"}
    order = [("clough_tocher", "nearest"), ("clough_tocher", "bilinear")]
    for k, rd in order:
        g = rf[(rf.kernel == k) & (rf.reader == rd)]
        if not len(g):
            continue
        if k == "clough_tocher" and rd == "nearest":
            continue            # the class block above already holds this row
        med = float(g.floor.median())
        note = f"{100*g.support_fraction.median():.1f}\\% of cells read"
        if rd != "nearest":
            # paired per-region ratio to the nearest read of the same tiles,
            # as reader_floor.py reports it (median ratio, then 1 - r^2)
            near = rf[(rf.kernel == k) & (rf.reader == "nearest")].set_index("scene").floor
            ratio = (g.set_index("scene").floor / near).dropna()
            if len(ratio):
                note += f"; MSE $-{100*(1 - float(ratio.median()) ** 2):.0f}\\%$ vs nearest"
        rows.append(f"level 20 & {names[k]} & {rd} & all & {len(g)} & {_sci(med)} & "
                    f"{100*g.floor_frac_of_std.median():.1f} & -- & {note} \\\\")
    rows.append("\\midrule")
    d19 = json.loads((cfg.RESULTS_DIR / "level19_direct.json").read_text())
    rows.append(f"level 19, direct & C--T & nearest & all & {d19['n']} & "
                f"{_sci(d19['floor19_direct'])} & -- & -- & "
                f"${d19['ratio_direct']:.2f}\\times$ level 20; lower on {d19['direct_better_on']} \\\\")
    rows.append(f"level 19, aggregate & C--T & nearest & all & {d19['n']} & "
                f"{_sci(d19['floor19_agg'])} & -- & -- & "
                f"${d19['ratio_agg']:.2f}\\times$ level 20; lower on "
                f"{d19['n'] - d19['direct_better_on']} \\\\")
    return (
        "\\begin{table*}[t]\n\\centering\n"
        + _caption("Transfer-and-read floors against the native observation",
                   "tab:floors")
        + "\n\\footnotesize\n\\setlength{\\tabcolsep}{4pt}\n"
        "\\begin{tabular}{@{}llllrrrll@{}}\n\\toprule\n"
        "Carrier & Transfer & Read & Class & $n$ & Floor (RMSE) & \\% of std & "
        "Range & Cells read, and against the nearest read \\\\\n\\midrule\n"
        + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n\\end{table*}\n")


# --- 3. transfer -------------------------------------------------------------
def table_transfer():
    tc = json.loads((cfg.RESULTS_DIR / "transfer_cost_digest.json").read_text())
    # One population for the whole block: the regions bracketed on all four
    # sweeps (superres_cost.py), so the three carriers are compared on the
    # same regions. The digest stores X/UTM at gamma_tile; gamma = 1 is that
    # times gamma_tile.
    rows = []
    for t in cfg.TARGET_RMSE:
        b = tc.get(f"{t:g}")
        if not b:
            continue
        g = cfg.GAMMA_UTM
        rows.append(f"{_label(t)} & {b['n']} & {g*b['clough_tocher_over_utm']:.2f} & "
                    f"{g*b['psf_over_utm']:.2f} & {g*b['linear_over_utm']:.2f} & "
                    f"{b['psf_over_base']:.2f} & {b['linear_over_base']:.2f} & "
                    f"{b['deconv_over_control']:.2f} \\\\")
    part_a = (
        "\\begin{tabular}{@{}lrrrrrrr@{}}\n\\toprule\n"
        " & & \\multicolumn{3}{c}{HPX/UTM at $\\gamma=1$} & "
        "\\multicolumn{3}{c}{Relative to C--T} \\\\\n"
        "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\n"
        "Target RMSE & $n$ & C--T & PSF & IDW & PSF & IDW & PSF/IDW \\\\\n"
        "\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}")

    comp = pd.read_csv(cfg.RESULTS_DIR / "compactability.csv")
    names = {"clough_tocher": "C--T", "psf": "PSF", "linear": "IDW",
             "native UTM": "native UTM"}
    crow = []
    for _, r in comp.iterrows():
        vals = " & ".join(f"{r[f't{t:g}']:.3f}" if np.isfinite(r[f"t{t:g}"]) else "--"
                          for t in cfg.TARGET_RMSE)
        crow.append(f"{names.get(r.transfer, r.transfer)} & "
                    f"{r.lossless_bytes/1e6:.2f} & {vals} \\\\")
    heads = " & ".join(_label(t) for t in cfg.TARGET_RMSE)
    part_b = (
        "\\begin{tabular}{@{}lrrrrrr@{}}\n\\toprule\n"
        " & Lossless & \\multicolumn{5}{c}{Fraction of own lossless size at target RMSE} \\\\\n"
        "\\cmidrule(lr){3-7}\n"
        f"Transfer & (MB) & {heads} \\\\\n\\midrule\n"
        + "\n".join(crow) + "\n\\bottomrule\n\\end{tabular}")

    ka = pd.read_csv(cfg.RESULTS_DIR / "kernel_ablation.csv")
    ka = _audit_admitted(ka)
    from kernel_ablation import paired          # same pairing as the source table
    kname = {"clough_tocher": "C--T", "psf": "PSF", "linear": "IDW",
             "nearest": "nearest", "bicubic": "bicubic"}
    fp = paired(ka, "floor").set_index("kernel")
    sizes = {}
    for t in cfg.TARGET_RMSE[:3]:
        col = f"size_at_{t:g}"
        if col in ka:
            sizes[t] = paired(ka, col).set_index("kernel")
    krow = []
    for k in ("clough_tocher", "psf", "linear", "nearest", "bicubic"):
        g = ka[ka.kernel == k]
        if not len(g):
            continue
        tf = (f"{100*g.transfer_frac_of_std.median():.2f}"
              if np.isfinite(g.transfer_frac_of_std.median()) else "--")
        ovr = (f"{100*g.cells_outside_source_range.median():.2f}"
               if "cells_outside_source_range" in g else "--")
        rel = f"{fp.loc[k, 'median']:.2f}" if k in fp.index else "--"
        cells = "".join(f" & {sizes[t].loc[k, 'median']:.2f}"
                        if t in sizes and k in sizes[t].index else " & --"
                        for t in cfg.TARGET_RMSE[:3])
        label = kname[k]
        if k == "bicubic":
            # Revision 8: the radial KNN variant of the Keys kernel fails to
            # reproduce a constant on ~1.6% of the cells (diag_bicubic.py), so
            # its transfer error measures an operator defect, not bicubic
            # interpolation. The row stays, marked, so the omission is explicit.
            label = "bicubic$^{\\dagger}$"
            tf = f"({tf})"
        if k == "psf":
            # Revision 8: the PSF-aware transfer estimates the latent field;
            # its distance to the observation-resolution field prices content
            # the observation does not hold and is not a ranking entry.
            label = "PSF$^{\\ddagger}$"
        krow.append(f"{label} & {len(g)} & {tf} & {ovr} & "
                    f"{100*g.floor_frac_of_std.median():.1f} & {rel} & "
                    f"{g.logpsd_rms.median():.2f} & {g.logpsd_top_octave.median():.2f}"
                    + cells + " \\\\")
    heads3 = " & ".join(_label(t) for t in cfg.TARGET_RMSE[:3])
    part_c = (
        "\\begin{tabular}{@{}lrrrrrrrrrr@{}}\n\\toprule\n"
        " & & Transfer & Over & Floor & Floor & & Top & "
        "\\multicolumn{3}{c}{Size / C--T at target RMSE} \\\\\n"
        "\\cmidrule(lr){9-11}\n"
        f"Kernel & $n$ & (\\% std) & (\\%) & (\\% std) & rel.\\ C--T & log-PSD & oct. & {heads3} \\\\\n"
        "\\midrule\n" + "\n".join(krow) + "\n\\bottomrule\n\\end{tabular}\n"
        "\\par\\smallskip\n{\\footnotesize "
        "$^{\\dagger}$Not a valid measurement of bicubic interpolation: the "
        "radial nearest-neighbour variant of the Keys kernel used here does not "
        "reproduce a constant field on about $1.6\\%$ of the cells, and those "
        "cells carry almost all of its transfer error (Section~\\ref{sec:transfer_cost}). "
        "$^{\\ddagger}$Not a ranking entry: the PSF-aware transfer estimates the "
        "latent field, and its distance to the observation-resolution field "
        "prices the content it restores (Appendix~\\ref{app:error_budget}).\\par}")

    # 2026-11-22: block (c), the kernel comparison, left the manuscript for the
    # data deposit (kernel_ablation.csv); the paper keeps blocks (a) and (b).
    # Set KEEP_BLOCK_C to print it again.
    caption = ("What the transfer costs: (a) storage, (b) compactability, "
               "(c) accuracy" if KEEP_BLOCK_C else
               "What the transfer costs: (a) storage, (b) compactability")
    block_c = ("\n\\vspace{4pt}\n\n\\emph{(c) Accuracy, by kernel.}\\\\[2pt]\n" + part_c
               if KEEP_BLOCK_C else "")
    return (
        "\\begin{table*}[t]\n\\centering\n"
        + _caption(caption, "tab:transfer")
        + "\n\\footnotesize\n\\setlength{\\tabcolsep}{4pt}\n"
        + "\\emph{(a) Storage.}\\\\[2pt]\n" + part_a
        + "\n\\vspace{4pt}\n\n\\emph{(b) Compactability.}\\\\[2pt]\n" + part_b
        + block_c
        + "\n\\end{table*}\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", choices=["synthesis", "floors", "transfer"], default=None)
    args = ap.parse_args(argv)
    todo = {"synthesis": table_synthesis, "floors": table_floors,
            "transfer": table_transfer}
    if args.only:
        todo = {args.only: todo[args.only]}
    cfg.TEX_TABLES.mkdir(parents=True, exist_ok=True)
    for name, fn in todo.items():
        tex = fn()
        if not tex:
            print(f"  {name}: nothing to write")
            continue
        out = cfg.TEX_TABLES / f"table_{name}.tex"
        out.write_text(tex, encoding="utf-8")
        print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
