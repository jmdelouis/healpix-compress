"""The common-reference verdict under two readers (revision 3, item 3.2).

Section V-H scores both grids against the same Sentinel-2 observation, which
requires reading the decoded HEALPix tile on the native pixels. The paper's
sweep did that with the nearest-cell read; `reader_floor.py` then measured
that an interpolating read removes two thirds of that read's floor, so the
sweep was re-scored through it (`run_codec_bench.py --common-reference
--cr-mode bilinear`, which writes reader-suffixed files beside the published
ones). This puts the two summaries side by side, target by target, from the
two `paper_numbers_common*.json` files `update_paper_numbers.py` wrote, and
emits the one table the paper needs.

Nothing is recomputed: the medians, censoring and Holm-adjusted p-values are
the ones each summary already carries, so the table cannot disagree with the
per-reader tables it condenses.

Usage
-----
    python reader_rescore.py
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

import paper_config as cfg

READERS = (("nearest", "paper_numbers_common.json"),
           ("bilinear", "paper_numbers_common_bilinear.json"))
# The operational chain (revision 6, run 2.1): the PSF-aware carrier read
# through the forward operator it was built for, scored against the same
# observation. Optional: the block is written only when the sweep exists.
PSF_CHAIN = ("psf_psf", "paper_numbers_common_psf_psf.json",
             "common_reference_floor__psf__psf.csv")
MIN_BRACKETED = getattr(cfg, "MIN_BRACKETED", 0.75)
# The PSF-chain sweep of September 2026 was scored with a mis-scaled read and
# withdrawn on 2026-11-22; it was run again with the corrected reader on
# 2026-12-19 (review of 18 December 2026, experiment C3). Its rows are written
# to reader_rescore.csv and to the summary. The table of the paper keeps the
# two readers of the Clough--Tocher tile: the text quotes the chain from
# psf_operator_read.json, which also sets it against that tile.
PSF_BLOCK_IN_TABLE = False
# Operator scale of a 12.5 m FWHM response in the convention of
# healpix-resample (FWHM / sqrt(2 ln 2)); the withdrawn sweep carried half.
PSF_SCALE_M = 12.5 / float(np.sqrt(2.0 * np.log(2.0)))


def load(name):
    p = cfg.RESULTS_DIR / name
    if not p.exists():
        raise SystemExit(f"{p} is missing; run update_paper_numbers.py "
                         f"--metric common{' --cr-mode bilinear' if 'bilinear' in name else ''}")
    return json.loads(p.read_text(encoding="utf-8"))


def rows(doc, reader):
    out = []
    for t in doc["targets"]:
        r = list(t["ratios"].values())
        test, g1 = t.get("test") or {}, t.get("test_gamma1") or {}
        out.append(dict(reader=reader, kind=t["kind"], target=float(t["target"]),
                        n=len(r), median=float(np.median(r)) if r else np.nan,
                        p_holm=t.get("p_holm"), bracketed=float(t["bracketed_fraction"]),
                        reported=float(t["bracketed_fraction"]) >= MIN_BRACKETED,
                        intrinsic=g1.get("median", np.nan), ci_lo=test.get("ci_lo"),
                        ci_hi=test.get("ci_hi")))
    return out


def _p(x):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "---"
    return "$<10^{-4}$" if x < 1e-4 else f"${x:.2g}$"


def _fmt_target(kind, t):
    rmse = {1e-4: r"$10^{-4}$", 3e-4: r"$3\times10^{-4}$", 1e-3: r"$10^{-3}$",
            3e-3: r"$3\times10^{-3}$", 1e-2: r"$10^{-2}$"}
    return (f"RMSE {rmse.get(round(float(t), 12), f'${t:g}$')}" if kind == "rmse"
            else f"budget ${100*t:g}\\%$")


def latex_table(df, floors):
    keep = df[df.reported].copy()
    targets = sorted(set(zip(keep.kind, keep.target)),
                     key=lambda kt: (kt[0] != "rmse", -kt[1] if kt[0] == "rmse" else kt[1]))
    note = ("Median per-region ratio of the HEALPix side to the operational "
            "UTM side ($\\gamma=1.30$) at each target the sweep "
            f"brackets for at least {100*MIN_BRACKETED:.0f}\\% of the regions "
            "under that read, with the Holm-adjusted paired signed-rank $p$; "
            "the last column is the same ratio at $\\gamma=1$ under the "
            "interpolating read, which for an RMSE target is the critical "
            "overhead $\\gamma_\\star$ and for a budget row is taken on the "
            "regions bracketed at $\\gamma=1.30$. \\emph{nearest} is the read the paper's "
            "sweep used; \\emph{bilinear} interpolates within the carrier "
            "lattice (Section~\\ref{sec:operator}). The UTM side is identical "
            "under both, since it depends on the intersection mask alone. The "
            "floor row is the uncompressed carrier's RMSE against the "
            "observation.")
    lines = ["\\begin{table}[t]", "\\centering",
             # The two median columns are at the illustrative overhead and the
             # last column at gamma=1; a reader who meets the table before the
             # prose has no other way to know which.
             *cfg.tex_caption("The common-reference verdict under the two "
                              f"reads, at $\\gamma"
                              f"={cfg.GAMMA_UTM}$",
                              "tab:common_two_readers"),
             # Eight columns, two of them $p$-values, do not fit a column at
             # the body font; one step below \\footnotesize and two thirds of
             # the default padding do.
             "\\scriptsize", "\\setlength{\\tabcolsep}{4pt}",
             "\\begin{tabular}{@{}lrrlrrlr@{}}", "\\toprule",
             " & \\multicolumn{3}{c}{nearest} & \\multicolumn{3}{c}{bilinear} & \\\\",
             "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
             # The column holds budget rows as well as RMSE rows, and only
             # for an RMSE row is the ratio at gamma = 1 the critical
             # overhead; the header names the quantity, and the prose says
             # when it coincides with gamma_star.
             "Target & $n$ & median & $p^{\\mathrm{Holm}}$ & $n$ & median & "
             "$p^{\\mathrm{Holm}}$ & ratio \\\\",
             " & & \\multicolumn{2}{c}{} & & \\multicolumn{2}{c}{} & "
             "at $\\gamma{=}1$ \\\\", "\\midrule"]
    for kind, t in targets:
        cells = [_fmt_target(kind, t)]
        for reader in ("nearest", "bilinear"):
            g = df[(df.reader == reader) & (df.kind == kind) & (df.target == t)]
            if len(g) and bool(g.reported.iloc[0]):
                g = g.iloc[0]
                med = f"{g['median']:.2f}" if g["median"] < 10 else f"{g['median']:.1f}"
                cells += [str(int(g.n)), med, _p(g.p_holm)]
            else:
                cells += ["---", "censored", "---"]
        gb = df[(df.reader == "bilinear") & (df.kind == kind) & (df.target == t)]
        if len(gb) and bool(gb.reported.iloc[0]):
            v = float(gb.intrinsic.iloc[0])
            gs = f"{v:.2f}" if v < 10 else f"{v:.1f}"
        else:
            gs = "---"
        cells.append(gs)
        lines.append(" & ".join(cells) + " \\\\")
    lines += ["\\midrule",
              f"floor (median) & \\multicolumn{{3}}{{l}}{{{floors['nearest']:.1e}}} & "
              f"\\multicolumn{{3}}{{l}}{{{floors['bilinear']:.1e}}} & \\\\",
              "\\bottomrule", "\\end{tabular}"]
    if (df.reader == PSF_CHAIN[0]).any():
        # second block: the PSF carrier read through its matched operator
        lines += ["\\vspace{4pt}", "\\begin{tabular}{@{}lrrlr@{}}", "\\toprule",
                  "\\multicolumn{5}{l}{PSF carrier, read through its matched "
                  "operator (psf)} \\\\", "\\midrule",
                  "Target & $n$ & median & $p^{\\mathrm{Holm}}$ & ratio at "
                  "$\\gamma{=}1$ \\\\", "\\midrule"]
        for kind, t in targets:
            g = df[(df.reader == PSF_CHAIN[0]) & (df.kind == kind) & (df.target == t)]
            if len(g) and bool(g.reported.iloc[0]):
                g = g.iloc[0]
                med = f"{g['median']:.2f}" if g["median"] < 10 else f"{g['median']:.1f}"
                v = float(g.intrinsic)
                gs = f"{v:.2f}" if v < 10 else f"{v:.1f}"
                lines.append(f"{_fmt_target(kind, t)} & {int(g.n)} & {med} & "
                             f"{_p(g.p_holm)} & {gs} \\\\")
            else:
                lines.append(f"{_fmt_target(kind, t)} & --- & censored & --- & --- \\\\")
        lines += ["\\midrule",
                  f"floor (median) & \\multicolumn{{4}}{{l}}{{{floors.get('psf_psf', np.nan):.1e}}} \\\\",
                  "\\bottomrule", "\\end{tabular}"]
        note += (" The second block is the operational chain: the PSF-aware "
                 "carrier of Section~\\ref{sec:transfer_cost}, read through "
                 "the forward operator it was built for and scored against "
                 "the same observation on the same pixels; the UTM side is "
                 "unchanged.")
    lines += [*cfg.tex_note(note), "\\end{table}"]
    return "\n".join(lines) + "\n"


def summarize(df, floors):
    out = ["# The common-reference verdict under two readers", "",
           f"- floors: nearest {floors['nearest']:.3e}, bilinear {floors['bilinear']:.3e}",
           f"- a target is reported when bracketed on both grids for >= "
           f"{100*MIN_BRACKETED:.0f}% of regions", "",
           "| target | nearest n | nearest median | p_Holm | bilinear n | bilinear median | p_Holm | gamma* (bilinear) |",
           "|---|---|---|---|---|---|---|---|"]
    piv = {(r.reader, r.kind, r.target): r for r in df.itertuples()}
    for kind, t in sorted(set(zip(df.kind, df.target))):
        a, b = piv.get(("nearest", kind, t)), piv.get(("bilinear", kind, t))
        def cell(r):
            if r is None:
                return "--- | --- | ---"
            tag = "" if r.reported else " (censored)"
            return f"{r.n} | {r.median:.3f}{tag} | {r.p_holm if r.p_holm is not None else float('nan'):.2g}"
        gs = f"{b.intrinsic:.2f}" if b is not None and b.reported else "---"
        out.append(f"| {kind} {t:g} | {cell(a)} | {cell(b)} | {gs} |")
    out.append("")
    if (df.reader == PSF_CHAIN[0]).any():
        out += [f"## PSF-aware tile read through its own forward operator "
                f"(floor {floors.get(PSF_CHAIN[0], float('nan')):.3e})", "",
                "| target | n | median | p_Holm | ratio at gamma = 1 |",
                "|---|---|---|---|---|"]
        for kind, t in sorted(set(zip(df.kind, df.target))):
            r = piv.get((PSF_CHAIN[0], kind, t))
            if r is not None:
                tag = "" if r.reported else " (censored)"
                ph = r.p_holm if r.p_holm is not None else float("nan")
                out.append(f"| {kind} {t:g} | {r.n} | {r.median:.3f}{tag} | "
                           f"{ph:.2g} | {r.intrinsic:.3f} |")
        out.append("")
    b2 = piv.get(("bilinear", "budget", 0.02)); a2 = piv.get(("nearest", "budget", 0.02))
    r1 = piv.get(("bilinear", "rmse", 0.01))
    if a2 and b2:
        out.append(f"- at the 2% budget the interpolating read moves the ratio from "
                   f"{a2.median:.2f} to {b2.median:.2f}; native UTM still leads "
                   f"(p_Holm {b2.p_holm:.1e})")
    if r1 and r1.reported:
        out.append(f"- at RMSE 0.01 the two grids reach parity under the "
                   f"interpolating read: {r1.median:.3f}, p_Holm {r1.p_holm:.2f}, "
                   f"n={r1.n}; intrinsic ratio {r1.intrinsic:.2f}, so gamma* = "
                   f"{r1.intrinsic:.2f} sits at the illustrative 1.30")
    return "\n".join(out)


def psf_size_table(doc) -> str:
    """Size of the PSF-aware tile read through its forward operator against
    native UTM at equal error on the native pixels, at every RMSE target:
    median and ratio of sums (total) with their bootstrap intervals, and the
    total under the illustrative overhead (review of 21 December 2026)."""
    rmse = {1e-4: r"$10^{-4}$", 3e-4: r"$3\times10^{-4}$", 1e-3: r"$10^{-3}$",
            3e-3: r"$3\times10^{-3}$", 1e-2: r"$10^{-2}$"}
    g = cfg.GAMMA_UTM
    lines = ["\\begin{table}[t]", "\\centering",
             *cfg.tex_caption("PSF-aware tile read through its operator, "
                              "size over the native crop", "tab:psf_operator_sizes"),
             "\\scriptsize", "\\setlength{\\tabcolsep}{4pt}",
             "\\begin{tabular}{@{}lrrrcr@{}}", "\\toprule",
             f"Target & $n$ & median & total & $95\\%$ CI of total & total$/{g:.2f}$ \\\\",
             "\\midrule"]
    for r in sorted(doc["weighting"], key=lambda r: r["target"]):
        lo, hi = r["total_ci"]
        lines.append(f"{rmse.get(round(float(r['target']), 12), r['target'])} & {r['n']} & "
                     f"{r['median']:.2f} & {r['total']:.2f} & {lo:.2f}--{hi:.2f} & "
                     f"{r['total'] / g:.2f} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    note = ("HEALPix bytes over native UTM bytes, with no overhead unless "
            "stated, on the regions that bracket each target. \\emph{median}: "
            "median per-region ratio; \\emph{total}: ratio of the summed "
            "sizes, with a $95\\%$ percentile bootstrap over regions; the last "
            f"column divides it by the illustrative overhead $\\gamma={g:.2f}$. "
            "The score is taken on the pixels the transfer was fitted to.")
    lines += [*cfg.tex_note(note),
              "\\end{table}"]
    return "\n".join(lines) + "\n"


def main() -> int:
    docs = {r: load(f) for r, f in READERS}
    floors = {}
    for r, tag in (("nearest", ""), ("bilinear", "__bilinear")):
        p = cfg.RESULTS_DIR / f"common_reference_floor{tag}.csv"
        floors[r] = float(pd.read_csv(p).representation_floor_rmse.median()) if p.exists() else np.nan
    name, doc_file, floor_file = PSF_CHAIN
    # The sweep of September 2026 was scored with a "psf" read whose kernel
    # was half as wide as the transfer's (common_reference.py passed the
    # standard deviation where healpix-resample expects twice it). A floor
    # file that still carries that scale is the withdrawn sweep and is refused.
    if (cfg.RESULTS_DIR / doc_file).exists():
        docs[name] = json.loads((cfg.RESULTS_DIR / doc_file).read_text(encoding="utf-8"))
        p = cfg.RESULTS_DIR / floor_file
        if p.exists():
            fl = pd.read_csv(p)
            modes = sorted(set(fl.get("mode", pd.Series(dtype=str)).astype(str)))
            if any("fallback" in m for m in modes):
                raise SystemExit(f"{p}: the psf operator fell back to the nearest "
                                 f"read on some regions ({modes}); the block would "
                                 "not be the operational chain. Fix the environment "
                                 "and rerun run_codec_bench.py --resampler psf "
                                 "--common-reference --cr-mode psf --force")
            scale = fl.scale_m.astype(float)
            if not np.allclose(scale, PSF_SCALE_M, rtol=1e-3):
                raise SystemExit(
                    f"{p}: operator scale {scale.min():.2f} to {scale.max():.2f} m, "
                    f"expected {PSF_SCALE_M:.2f} m: this is the withdrawn sweep, "
                    "scored with a kernel half as wide as the transfer's. Rerun "
                    "run_codec_bench.py --grid hpx --resampler psf "
                    "--common-reference --cr-mode psf --force")
            floors[name] = float(fl.representation_floor_rmse.median())
        else:
            raise SystemExit(f"{p} is missing: the PSF chain has a summary "
                             "and no floors; rerun the sweep")
        print(f"PSF chain found: {doc_file}")
    else:
        print(f"PSF chain absent ({doc_file}); table written with the two "
              "C--T readers only")
    df = pd.DataFrame([x for r, d in docs.items() for x in rows(d, r)])
    df.to_csv(cfg.RESULTS_DIR / "reader_rescore.csv", index=False)
    md = summarize(df, floors)
    (cfg.RESULTS_DIR / "reader_rescore.md").write_text(md, encoding="utf-8")
    cfg.TEX_TABLES.mkdir(parents=True, exist_ok=True)
    out = cfg.TEX_TABLES / "table_common_two_readers.tex"
    in_table = df if PSF_BLOCK_IN_TABLE else df[df.reader != PSF_CHAIN[0]]
    out.write_text(latex_table(in_table, floors), encoding="utf-8")
    if PSF_CHAIN[0] in docs and "weighting" in docs[PSF_CHAIN[0]]:
        out2 = cfg.TEX_TABLES / "table_psf_operator_sizes.tex"
        out2.write_text(psf_size_table(docs[PSF_CHAIN[0]]), encoding="utf-8")
        print(f"wrote {out2}")
    print(md)
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
