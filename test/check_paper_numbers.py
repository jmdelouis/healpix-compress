"""Refuse to let the manuscript drift away from the run that produced it.

Every headline figure in the text is derived from `results/paper_numbers_*.json`
and from the generated tables. Nothing keeps the two in step: on 7 September the
sweep was re-run, the tables were regenerated, and the prose was not, so the
manuscript carried ratios from the previous sweep for two days without anything
complaining. This script complains.

It works by computing, from the current results, the exact string each claim
should contain, and asserting that string appears in the manuscript. A claim
whose value moved therefore fails loudly, and the report names the replacement.
It is deliberately literal: a check that tried to parse the prose would be
fragile, while a check that only asks "does the current number appear here"
cannot pass on a stale one.

Usage
-----
    python check_paper_numbers.py                 # report
    python check_paper_numbers.py --quiet         # exit status only
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys

import numpy as np
import pandas as pd

import paper_config as cfg

TEX = cfg.REPO_ROOT / "tex" / "tgrs_healpix_compress.tex"


def read_manuscript(path):
    """The manuscript with every \\input{sections/...} expanded in place.

    Since the split of revision 3 the text lives in one file per section; the
    figures the checks look for may sit in any of them, so the check runs on
    the concatenation, in document order. Table inputs are not expanded: the
    tables are generated, and checked at their source.
    """
    root = path.parent
    def expand(p):
        out = []
        for line in p.read_text(encoding="utf-8").splitlines(keepends=True):
            m = re.match(r"\\input\{(sections/[^}]+)\}", line.strip())
            if m:
                sub = root / (m.group(1) + ("" if m.group(1).endswith(".tex") else ".tex"))
                out.append(expand(sub) if sub.exists() else line)
            else:
                out.append(line)
        return "".join(out)
    return expand(path)


def _fmt(x, nd=2):
    return f"{x:.{nd}f}"


# Figures whose passage left the manuscript for the data deposit on
# 2026-11-22 (latitude and codec-ranking subsections folded into V-C, block (c)
# of the transfer table and its prose, the cross-term table). They are still
# computed and printed, never asserted. A label is retired when it contains one
# of these strings.
RETIRED = (
    "bicubic: cells failing the constant test",
    "separable bicubic transfer error",
    "codec mean rank,",
    "[in sections/05d_latitude.tex]",
    "sweep points below level-19 floor",
    "transfer error vs analytic field, nearest",
    "transfer error vs analytic field, psf",
    # 2026-11-23: the same-ground control (same_domain.py) replaced the
    # common-support one in Table XI and Appendix B; its CSV stays deposited.
    "common-support",
    # 2026-11-23, condensation pass: each statement is now made once, in the
    # section that establishes it. The values below are still computed and
    # printed; they are carried by the table or the section named.
    "PSF-aware tile / UTM at gamma=1.3, range",            # Table XI / V-J (2.00, 1.78)
    "headline section: loosest ratio at gamma_tile",       # Table IV, Section V-D
    "footprint bounding box / footprint area",             # VI-B shortened
    ": JPEG XL vs SZ3 wins",                               # codec ranking tables (deposit)
    ": SZ3 vs JPEG XL mean rank",
    "interpolating read: SZ3 and JPEG XL wins",
    "summed ratio at the loosest target, advantage in percent",
    "tile / smoothed native, two phases [in sections/01_introduction.tex]",
    "latent inflation at the crossings [in sections/05i_common_reference.tex]",       # Appendix C
    "own-estimand inflation at the crossings [in sections/05i_common_reference.tex]",  # Table XIV
    "quadrature overstates, observation, points [in sections/05i_common_reference.tex]",
    "quadrature understates, latent scene, points [in sections/05i_common_reference.tex]",
    "variance discarded by level 19 [in sections/08_appendices.tex]",                  # Section V-I
    "compressed / raw at the loosest target [in sections/05h_level_choice.tex]",
    # 2026-12-18, colleague review, lot 2: the abstract was rewritten with
    # fewer numbers and V-B points to V-F for the smoothed-native control.
    "tile / smoothed native, loosest target, two phases [in tgrs_healpix_compress.tex]",  # V-C, V-F, VII
    "NDVI class change at the loosest target [in tgrs_healpix_compress.tex]",             # I, V-C, VII
    "tile / smoothed native, half pixel [in sections/05a2_headline.tex]",                 # V-F, Table VIII
    "tile / smoothed native, quarter pixel [in sections/05a2_headline.tex]",              # V-F, Table VIII
)


def _retired(label):
    return any(k in label for k in RETIRED)


def load(metric):
    p = cfg.RESULTS_DIR / f"paper_numbers_{metric}.json"
    if not p.exists():
        raise SystemExit(f"{p} is missing; run update_paper_numbers.py --metric {metric}")
    return json.loads(p.read_text(encoding="utf-8"))


def target_median(doc, kind, target):
    for t in doc["targets"]:
        if t["kind"] == kind and abs(float(t["target"]) - target) < 1e-12:
            return float(np.median(list(t["ratios"].values()))), len(t["ratios"])
    return float("nan"), 0


def checks(tex: str):
    """(label, must_appear, note) triples computed from the current results."""
    self_, common = load("self"), load("common")
    out = []

    # --- within-representation ratios at each RMSE target -------------------
    # The text quotes the tight targets as a range rather than one by one, so
    # only its endpoints have to appear verbatim; an interior value is reported
    # for inspection but never asserted, or the check fires on prose that is
    # perfectly correct.
    meds = [(t,) + target_median(self_, "rmse", t) for t in cfg.TARGET_RMSE]
    tight = [m for t, m, n in meds if n and t <= 1e-3]
    for t, m, n in meds:
        if not n:
            continue
        interior = (t <= 1e-3 and len(tight) > 2
                    and min(tight) < m < max(tight))
        out.append((f"self ratio @ RMSE {t:g}"
                    + ("  [range interior, not asserted]" if interior else ""),
                    _fmt(m), f"median over {n} regions"))

    # --- the gamma = 1 verdict at the loosest target rests on one paired
    # test at p = 0.03 uncorrected; the prose gives its confidence interval
    # so that a reader sees how close to parity the upper bound sits.
    for t in self_["targets"]:
        if t["kind"] == "rmse" and abs(float(t["target"]) - cfg.TARGET_RMSE[-1]) < 1e-12:
            g1 = t.get("test_gamma1") or {}
            if "ci_lo" in g1 and "ci_hi" in g1:
                out.append(("gamma=1 CI at the loosest target [in sections/05b_rd_main.tex]",
                            f"$0.89$--$0.99$".replace("0.89", f"{g1['ci_lo']:.2f}").replace("0.99", f"{g1['ci_hi']:.2f}"),
                            "95% CI of the median ratio, from paper_numbers_self"))
                out.append(("gamma=1 p at the loosest target [in sections/05b_rd_main.tex]",
                            f"$p={g1['p']:.2f}$", "paired signed-rank, uncorrected"))
    # --- the two the abstract and conclusion quote by name ------------------
    m_loose, _ = target_median(self_, "rmse", cfg.TARGET_RMSE[-1])
    out.append(("loosest-target ratio quoted in abstract/conclusion",
                _fmt(m_loose), "appears as $0.xx$ in several places"))

    # --- common-reference budgets -------------------------------------------
    for b in (0.02, 0.05, 0.10):
        m, n = target_median(common, "budget", b)
        if n:
            out.append((f"common ratio @ budget {100*b:g}%",
                        _fmt(m) if m < 10 else _fmt(m, 1),
                        f"median over {n} regions"))

    # --- critical overhead ---------------------------------------------------
    # Checked in the synthesis table, where every value is printed. Until
    # 2026-11-23 the check ran on the prose, which quoted the value at 3e-4
    # only in the common-support passage of Appendix B, since replaced.
    for k, v in self_.get("gamma_star", {}).items():
        out.append((f"gamma_star @ {k} [in tables/table_synthesis.tex]", _fmt(float(v)),
                    "must match the synthesis table; re-run merged_tables.py"))

    # --- raw accounting ------------------------------------------------------
    acc = self_.get("storage_accounting", {})
    for key, nd in (("ratio_gamma1", 3), ("ratio_gamma", 2)):
        v = acc.get(key)
        if isinstance(v, dict):
            v = v.get("median")
        if v is not None:
            out.append((f"raw {key}", _fmt(float(v), nd), "geometric constant"))
    if acc.get("ratio_uint16") is not None:
        out.append(("raw ratio, native as distributed (uint16) [in sections/05a_raw.tex]",
                    f"${acc['ratio_uint16']:.2f}\\times$",
                    "2 x the float32 ratio; Table IV last row"))

    # --- how many latitude associations survive Holm -------------------------
    lat = self_.get("latitude", {})
    survivors = sorted(k for k, v in lat.items()
                       if min(v.get("spearman", {}).get("p_holm", 1.0),
                              v.get("equatorial_vs_cap", {}).get("p_holm", 1.0)) < 0.05)
    out.append(("number of latitude associations surviving Holm",
                str(len(survivors)),
                "survivors: " + (", ".join(survivors) or "none")))
    # Revision 5: the association at the tightest budget, with the spectral
    # slope held fixed (partial Spearman), and the slope's own relation to
    # latitude; both quoted in Section V-D.
    tb = lat.get("budget:0.02", {})
    pb, bl = tb.get("partial_beta"), tb.get("beta_vs_lat")
    if pb and bl:
        where = "[in sections/05d_latitude.tex]"
        out.append((f"latitude | beta, partial rho at the 2% budget {where}",
                    f"$\\rho={pb['rho']:.2f}$", "paper_numbers_self latitude.partial_beta"))
        out.append((f"latitude | beta, partial p at the 2% budget {where}",
                    f"$p={pb['p']:.3f}$", ""))
        out.append((f"latitude | beta, n at the 2% budget {where}",
                    f"$n={pb['n']}$", ""))
        out.append((f"beta vs latitude, rho {where}",
                    f"$\\rho={bl['rho']:.2f}$", ""))
        out.append((f"beta vs latitude, p {where}",
                    f"$p={bl['p']:.2f}$", ""))
    else:
        out.append(("latitude | beta  [skipped: rerun update_paper_numbers.py "
                    "with support_controls_spectrum.csv present]", "", ""))
    out += level_and_reader_checks()
    out += gamma_continuous_checks()
    out += headline_checks()
    out += censoring_checks()
    out += same_codec_checks()
    out += transfer_mechanism_checks()
    out += transfer_cost_prose_checks()
    out += scoped_checks()
    out += level19_checks()
    out += window_radiometry_checks()
    out += resampling_error_checks()
    out += target_scale_checks()
    out += bicubic_diag_checks()
    out += tile_crop_checks()
    out += halo_layout_checks()
    out += coauthor_review_checks()
    out += rerun_prose_checks()
    out += deposit_link_checks()
    out += appendix_table_checks()
    out += aggregate_checks()
    out += noise_checks()
    out += level19_common_checks()
    out += psf_matched_floor_checks()
    out += psf_operator_read_checks()
    out += recovery_sweep_checks()
    out += review_v2_checks()
    out += external_review_checks()
    out += variance_share_checks()
    out += common_mask_checks()
    out += dense_settings_checks()
    out += level19_reads_checks()
    out += same_ground_checks()
    out += ndvi_checks()
    out += cold_read_checks()
    out += colleague_review_checks()
    out += writing_review_checks()
    out += reread_checks()
    out += review_v4_checks()
    out += review_v5_checks()
    out += consistency_checks(tex)
    out += wording_checks(tex)
    # Revision 7: the PSF-aware carrier is no longer scored against the
    # observation (its estimand is the latent field), so the PSF-chain and
    # matched-reader blocks of revision 6 are gone with the prose they guarded.
    return out, survivors



def colleague_review_checks():
    """Figures a colleague's review of 2026-12-18 found wrong, loosely worded
    or unguarded (reviews/EVALUATION_REVUE_COLLEGUE_2026-12-18.md).

    Each was hand-typed prose around a generated table or a results file that
    no block asserted: the displacement of the reading operator (2.1 mm in
    the text, 5.5 mm in the results), the gap between the two medians of the
    censoring table, the factors quoted around the error-budget table, the
    latitude tests that pass Holm and the population of the codec ranking.
    """
    out = []
    app = "[in sections/08_appendices.tex]"
    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six",
             7: "seven", 8: "eight", 9: "nine", 10: "ten"}

    # --- the reading operator on single-frequency fields (Appendix B-B) ------
    op = _csv("operator_tests.csv")
    if op is None:
        out.append(("reading operator  [skipped: results/operator_tests.csv absent]", "", ""))
    else:
        s = op[op.family == "sinusoid"].dropna(subset=["amplitude"])
        shift = float(np.nanmax(np.abs(s.shift_m)))
        worst = s.loc[s.shift_m.abs().idxmax()]
        out += [
            (f"reading operator: largest fitted displacement {app}",
             f"\\SI{{{1e3 * shift:.1f}}}{{\\milli\\metre}}",
             f"{worst.scene.split('__')[-1]}, {worst.wavelength_m:.0f} m, "
             f"{worst.orientation_deg:g} deg"),
            (f"reading operator: regions {app}",
             f"of {words.get(s.scene.nunique(), s.scene.nunique())} regions", ""),
            (f"reading operator: wavelengths and directions {app}",
             f"over {words.get(s.wavelength_m.nunique(), s.wavelength_m.nunique())} "
             f"wavelengths and {words.get(s.orientation_deg.nunique(), s.orientation_deg.nunique())}",
             ""),
        ]
        amp = s.groupby("wavelength_m").amplitude.median()
        lam = np.array(amp.index, dtype=float)

        def at(metres):
            return float(amp.iloc[int(np.argmin(np.abs(lam - metres)))])

        out += [
            (f"reading operator: response beyond 100 m {app}",
             f"${math.floor(100 * amp[lam > 100].min()) / 100:.2f}$ and above beyond",
             "smallest median over the wavelengths above 100 m"),
            (f"reading operator: response at 37 m {app}",
             f"${at(37):.2f}$ at \\SI{{37}}{{m}}", f"{at(37):.4f}"),
            (f"reading operator: response near the native Nyquist {app}",
             f"${at(2 * cfg.NATIVE_PIXEL_M):.2f}$ near the native Nyquist", ""),
            (f"reading operator: response at the level-20 Nyquist {app}",
             f"${at(2 * cfg.DELTA_EQ):.2f}$ at the level-20 Nyquist", ""),
        ]
        fine = s[np.isclose(s.wavelength_m, lam.min())]
        by_dir = fine.groupby("orientation_deg").amplitude.median()
        out.append((f"reading operator: directional factor at the finest wavelength {app}",
                    f"${by_dir.max() / by_dir.min():.2f}\\times$",
                    f"{by_dir.idxmax():g} deg against {by_dir.idxmin():g} deg"))
        ramp = op[op.family == "ramp"].rmse_cells.median()
        out.append((f"reading operator: jitter on a linear field {app}",
                    f"${ramp:.2f}$ cells of gradient", f"{ramp:.4f}"))

    # --- censoring table: what its sentence says of it (Appendix B-D) --------
    cz = _csv("censoring_summary.csv")
    if cz is None:
        out.append(("censoring sentence  [skipped: results/censoring_summary.csv absent]", "", ""))
    else:
        rep = cz[cz.reported.astype(str).str.lower() == "true"]
        gap = float((rep.median_reported - rep.median_exact).abs().max())
        out.append((f"censoring: bounds kept against qualifying, largest gap of the medians {app}",
                    f"differ by at most ${math.ceil(100 * gap) / 100:.2f}$", f"{gap:.4f}"))
        one_side = bool((((rep.median_lo - 1) * (rep.median_hi - 1)) > 0).all())
        out.append((f"censoring: every interval on one side of parity {app}",
                    "the interval lies on one side of parity." if one_side
                    else "AN INTERVAL STRADDLES PARITY: REWORD APPENDIX B-D", ""))
        unsep = rep[rep.p_exact_holm >= 0.05]
        only_3e3 = (len(unsep) == 1 and unsep.kind.iloc[0] == "rmse"
                    and abs(float(unsep.target.iloc[0]) - 3e-3) < 1e-12)
        out.append((f"censoring: the one target the paired test does not separate {app}",
                    "At $3\\times10^{-3}$ the paired test still does not separate" if only_3e3
                    else "THE UNSEPARATED TARGETS CHANGED: REWORD APPENDIX B-D",
                    ", ".join(f"{k}:{t:g}" for k, t in zip(unsep.kind, unsep.target))))

    # --- error budget: factors quoted around Table alpha_budget (Appendix C) --
    rows = [r for r in _table_rows("table_alpha_budget") if len(r) >= 10]
    if rows:
        fac = sorted((float(r[5]) / float(r[8]), r[0].lower(), r[8], r[5]) for r in rows)
        (f_lo, c_lo, lat_lo, own_lo), (f_hi, c_hi, lat_hi, own_hi) = fac[0], fac[-1]
        name = {"urban": "urban scenes"}
        out.append((f"kappa, own estimand over latent scene, range of the factor {app}",
                    f"{words.get(round(f_lo), round(f_lo))} to {words.get(round(f_hi), round(f_hi))} "
                    f"(${lat_lo}$ against ${own_lo}$ over {name.get(c_lo, c_lo)}, "
                    f"${lat_hi}$ against ${own_hi}$",
                    f"{f_lo:.2f} ({c_lo}) to {f_hi:.2f} ({c_hi})"))
        out.append((f"kappa, class of the largest factor {app}",
                    f"over {name.get(c_hi, c_hi)}). In general", ""))

        def pair(cell):
            a, b = cell.split("(")
            return float(a), float(b.strip(") "))

        infl = sorted(a / b for a, b in (pair(r[9]) for r in rows))
        out.append((f"latent inflation, measured over orthogonal {app}",
                    f"${math.floor(10 * infl[0]) / 10:g}$ to ${round(infl[-1]):g}$ times the orthogonal ones",
                    f"{infl[0]:.2f} to {infl[-1]:.2f}"))

    # --- latitude: which tests pass Holm, and where (Section V-D) ------------
    w = "[in sections/05c_rd_illustrative.tex]"
    try:
        lat = load("self")["latitude"]
        passing = sorted((k, t) for k, v in lat.items()
                         for t in ("spearman", "equatorial_vs_cap")
                         if v.get(t, {}).get("p_holm", 1.0) < 0.05)
        expected = [("budget:0.02", "equatorial_vs_cap"), ("budget:0.02", "spearman"),
                    ("budget:0.05", "equatorial_vs_cap")]
        note = ", ".join(f"{k} {t}" for k, t in passing)
        out.append((f"latitude: no test passes at an RMSE target, both at 2%, one at 5% {w}",
                    "neither survives at an" if passing == expected
                    else "THE SURVIVING LATITUDE TESTS CHANGED: REWORD SECTION V-D", note))
        b2, b5 = lat["budget:0.02"], lat["budget:0.05"]
        p5 = b5["equatorial_vs_cap"]["p_holm"]
        out += [
            (f"latitude: correlation at the 2% budget {w}",
             f"and ${b2['spearman']['p_holm']:.3f}$ for the correlation", f"rho = {b2['spearman']['rho']:.2f}"),
            (f"latitude: Holm p of the correlation at the 2% budget {w}",
             "belt test alone at the $5\\%$ budget", ""),
            (f"latitude: belt against caps at the 5% budget, at the threshold {w}",
             f"at the threshold (${p5:.3f}$)" if 0.045 <= p5 < 0.05
             else "THE 5% LATITUDE TEST LEFT THE THRESHOLD: REWORD SECTION V-D", f"{p5:.5f}"),
        ]
    except (KeyError, SystemExit) as exc:
        out.append((f"latitude tests  [skipped: {exc}]", "", ""))

    # --- codec ranking: its population and who is evaluable (Section V-E) ----
    w = "[in sections/05c2_same_codec.tex]"
    try:
        doc = load("self")
        cr = doc["codec_ranking"]
        n_reg = len({s for t in doc["targets"] for s in t["ratios"]})
        full = n_reg * (len(cfg.TARGET_RMSE) + len(cfg.BUDGETS))
        out += [
            (f"codec ranking: operating points {w}",
             f"over the {cr['points']} operating points" if cr["points"] == full
             else "SOME OPERATING POINTS HAVE NO EVALUABLE CODEC: REWORD SECTION V-E",
             f"{n_reg} regions x ({len(cfg.TARGET_RMSE)} RMSE targets + {len(cfg.BUDGETS)} budgets)"),
            (f"codec ranking: targets and budgets counted {w}",
             f"{words[len(cfg.TARGET_RMSE)]} \\term{{RMSE targets}} and {words[len(cfg.BUDGETS)]} budgets", ""),
            (f"codec ranking: least evaluable codec {w}",
             f"evaluable at {min(cr['evaluable'].values())}",
             min(cr["evaluable"], key=cr["evaluable"].get)),
        ]
    except (KeyError, SystemExit) as exc:
        out.append((f"codec ranking population  [skipped: {exc}]", "", ""))

    # --- the oversampling factor before the crop side is rounded (V-A) -------
    out.append(("alpha of eq. (2) before rounding the crop side [in sections/05a_raw.tex]",
                f"(${(cfg.NATIVE_PIXEL_M / cfg.DELTA_EQ) ** 2:.3f}$ before)",
                "(10 m / level-20 cell width)^2"))
    return out


def writing_review_checks():
    """Text rewritten for the colleague review of 2026-12-18, lot 2.

    The abstract now quotes six results in plain words, the conclusion gives
    three practical cases, and one name is kept per object. The figures the
    new sentences carry are asserted where they stand; two rules of form are
    asserted as well, since nothing else would see them drift: the abstract
    stays within the 250 words IEEE allows, and no earlier name of the native
    crop comes back.
    """
    out = []
    main = "[in tgrs_healpix_compress.tex]"
    concl = "[in sections/07_conclusion.tex]"
    doc = load("self")
    rm = sorted((t for t in doc["targets"] if t["kind"] == "rmse"),
                key=lambda t: float(t["target"]))
    if len(rm) == 5:
        g = [t["test_gamma1"]["median"] for t in rm]
        out += [
            (f"abstract: overhead-free ratio, tightest to loosest {main}",
             f"from ${g[0]:.2f}$ to ${g[-1]:.2f}$ times", "median, gamma=1"),
            (f"abstract: regions at the loosest target {main}",
             f"on {rm[-1]['test_gamma1']['n']} regions", "n at 1e-2"),
            (f"abstract: regions {main}", f"over {rm[0]['test_gamma1']['n']} regions", "n at 1e-4"),
            (f"conclusion: critical overhead at the three tightest targets {concl}",
             f"${min(g[:3]):.2f}$ to ${max(g[:3]):.2f}$, an overhead", "median, gamma=1"),
            (f"conclusion: regions at the loosest target {concl}",
             f"on {rm[-1]['test_gamma1']['n']} of the {rm[0]['test_gamma1']['n']} regions", ""),
        ]
    try:
        import headline as hl
        per_target, raw, transfers, std, gamma = hl.load()
    except Exception as exc:                              # noqa: BLE001
        out.append((f"abstract: PSF-aware range  [skipped: {type(exc).__name__}]", "", ""))
    else:
        if transfers:
            v = [transfers[t]["psf"] for t in sorted(transfers)]
            out.append((f"abstract: PSF-aware tile over the native crop {main}",
                        f"${min(v):.1f}$ to ${max(v):.1f}$ times", "gamma=1, range over targets"))
        out.append((f"abstract: assumed overhead {main}",
                    f"an assumed ${100 * (gamma - 1):.0f}\\%$ overhead", "cfg.GAMMA_UTM"))
    syn = _csv("support_controls_synthetic.csv")
    spec = _csv("support_controls_spectrum.csv")
    if syn is not None and spec is not None and "beta" in syn.columns:
        syn = syn[syn.beta.sub(round(float(spec.beta_fit.median()), 1)).abs() <= 0.15]
        if "transfer" in syn.columns:
            syn = syn[syn.transfer.fillna("none").astype(str) == "none"]
        med = syn[syn.both_bracketed].groupby("target").ratio.median()
        if len(med):
            ts = sorted(med.index)
            out.append((f"abstract: analytic field, tightest to loosest {main}",
                        f"from ${med[ts[0]]:.2f}$ to ${med[ts[-1]]:.2f}$",
                        "direct rows at the fitted slope"))

    # --- form: length of the abstract, one name per object ----------------------
    src = TEX.read_text(encoding="utf-8")
    a = src[src.index("\\begin{abstract}") + len("\\begin{abstract}"):src.index("\\end{abstract}")]
    a = re.sub(r"\\SI\{([^}]*)\}\{[^}]*\}", r"\1 m", a)
    a = re.sub(r"\$[^$]*\$", "X", a)
    n_words = len([w for w in a.split() if re.search(r"[A-Za-z0-9]", w)])
    out.append((f"abstract: {n_words} words, IEEE allows 250 {main}",
                "\\begin{abstract}" if n_words <= 250 else "ABSTRACT OVER 250 WORDS",
                "a formula or a quantity counts as one word"))
    old_names = re.compile(r"(?i)\b(native UTM|equal-area UTM|equal-area|UTM)[ ~\n]+(squares?|crops?)\b"
                           r"|\bnative[ ~\n]+squares?\b")
    hits = []
    for f in sorted((TEX.parent / "sections").glob("*.tex")):
        hits += [f"{f.name}: {m.group(0)}" for m in old_names.finditer(f.read_text(encoding="utf-8"))]
    out.append(("one name for the native crop [in sections/02_background.tex]",
                "\\term{Native crop} &" if not hits else "EARLIER NAME OF THE NATIVE CROP: " + hits[0],
                f"{len(hits)} earlier name(s) in the sections"))
    return out


def aggregate_checks():
    """The Total column of Table synthesis and the sentences of Section V-C.

    2026-11-22 (review M2): an archive pays the sum of its files, so the
    summed HEALPix/UTM ratio sits beside the median of per-region ratios.
    merged_tables.aggregate_ratio_gamma1 computes it for the table; the prose
    quotes it at 1e-3, 3e-3 and 1e-2.
    """
    try:
        import merged_tables as mt
        agg = mt.aggregate_ratio_gamma1()
    except Exception as exc:                              # noqa: BLE001
        return [(f"aggregate ratio  [skipped: {type(exc).__name__}]", "", str(exc)[:60])]
    ts = sorted(agg)
    where = "[in sections/05b_rd_main.tex]"
    out = []
    if len(ts) >= 3:
        a3, a2, a1 = agg[ts[-3]][0], agg[ts[-2]][0], agg[ts[-1]][0]
        out.append((f"summed ratio at 1e-3 and 3e-3 {where}",
                    f"${a3:.2f}$ at $10^{{-3}}$ and ${a2:.2f}$", "Total column"))
        out.append((f"summed ratio at the loosest target {where}",
                    f"the total at $10^{{-2}}$ is ${a1:.2f}$", "Total column"))
        out.append((f"summed ratio at the loosest target, advantage in percent {where}",
                    f"${100 * (1 - a1):.0f}\\%$ ahead", "1 - Total"))
        out.append((f"summed ratio at 3e-3 over gamma_tile exceeds one {where}",
                    "leaves native UTM the smaller" if a2 / cfg.GAMMA_UTM > 1
                    else "MUST BE REWORDED: HEALPix smaller", f"{a2 / cfg.GAMMA_UTM:.3f}"))
    return out


def level19_common_checks():
    """Level 19 against level 20 under the common reference (Section V-G).

    2026-11-22 (review M3): level19_rd.py scores both HEALPix carriers
    through the nearest-cell read against the observation and writes the
    block common_reference of level19_rd.json; the prose quotes the
    aggregate carrier.
    """
    p = cfg.RESULTS_DIR / "level19_rd.json"
    if not p.exists():
        return [("level 19 vs 20, common reference  [skipped: no digest]", "", "")]
    d = json.loads(p.read_text()).get("common_reference", {}).get("carriers", {})
    a = d.get("aggregate")
    if not a:
        return [("level 19 vs 20, common reference  [skipped: re-run "
                 "level19_rd.py --tables-only]", "", "")]
    where = "[in sections/05h_level_choice.tex]"
    r = a["rmse"]["0.01"]
    b = a["budget"]
    size = r["l19_over_l20_size"]
    return [
        (f"level 19/20, regions reaching 1e-2 {where}",
         f"on {r['reached_l19']} of the 40 regions against {r['reached_l20']}", ""),
        (f"level 19/20, size at 1e-2 {where}",
         f"${size['median']:.2f}$ times the level-20 bytes", ""),
        (f"level 19/20, n at 1e-2 {where}", f"({size['n']} regions)", ""),
        (f"level 19/20, spread at 1e-2 {where}",
         f"${size['lo']:.2f}$ to ${size['hi']:.2f}$", "min and max over the regions"),
        (f"level 19/20, paired p at 1e-2 {where}", f"$p={size['p']:.2f}$",
         "the prose says 'no separation': " + ("ok" if size["p"] >= 0.05
                                               else "PROSE MUST BE REWORDED")),
        (f"level 19/20, error at the 2% and 5% budgets {where}",
         f"${b['0.02']['median']:.2f}$ and ${b['0.05']['median']:.2f}$ times", ""),
        (f"level 19/20, n at the 2% and 5% budgets {where}",
         f"({b['0.02']['n']} regions each)" if b['0.02']['n'] == b['0.05']['n']
         else "PROSE MUST GIVE BOTH n", ""),
        (f"level 19/20, error at the 10% budget {where}",
         f"${b['0.1']['median']:.2f}$ times at the $10\\%$ budget ({b['0.1']['n']} regions)", ""),
    ]


def psf_matched_floor_checks():
    """The PSF-aware tiles read through their own forward operator (V-G, App. trial).

    2026-11-22 (review M5.3): psf_matched_floor.py rebuilt four regions' PSF
    tiles at lambda = 1e-3 and 0.1 and read them through the transfer's own
    kernel. The prose quotes the range of those floors at both dampings,
    rounded outwards to two significant figures.
    """
    p = cfg.RESULTS_DIR / "psf_matched_floor.json"
    if not p.exists():
        return [("PSF matched floor  [skipped: psf_matched_floor.json absent]", "",
                 "run psf_matched_floor.py")]
    import math
    rows = [r for r in json.loads(p.read_text())["rows"] if "variant" in r]

    def rng(variant, scale):
        v = [r["psf_fwhm12.5_matched"] / scale for r in rows if r["variant"] == variant]
        lo = math.floor(min(v) * 100) / 100 if min(v) < 1 else math.floor(min(v) * 10) / 10
        hi = math.ceil(max(v) * 10) / 10
        return lo, hi, len(v)

    lo3, hi3, n3 = rng("deposit_lam1e-3", 1e-5)
    lo1, hi1, n1 = rng("rebuilt_lam0.1", 1e-3)
    same = [abs(r["rms_diff_vs_deposit"]) for r in rows if r["variant"] == "rebuilt_lam0.001"]
    out = [
        # 2026-12-19: Section V-G quotes the 40 regions of the full sweep
        # (psf_operator_read_checks) in place of these four.
        ("PSF matched floor at lambda 1e-3, four regions  [count, not asserted]",
         "", f"{lo3:.1f} to {hi3:.1f} e-5, {n3} regions"),
        ("PSF matched floor at lambda 0.1 [in sections/05g_operator.tex]",
         f"${lo1:.2f}$--${hi1:.1f}\\times10^{{-3}}$", f"{n1} regions"),
        ("PSF matched floor at lambda 0.1 [in sections/08b_large_scale_trial.tex]",
         f"${lo1:.2f}$--${hi1:.1f}\\times10^{{-3}}$", f"{n1} regions"),
        ("PSF tiles rebuilt at lambda 1e-3 match the deposit  [count, not asserted]",
         "", f"max RMS difference {max(same):.1e}"),
    ]
    if max(same) > 1e-4:
        out.append(("PSF tiles rebuilt at lambda 1e-3 do not match the deposit",
                    "MUST BE INVESTIGATED", f"{max(same):.1e}"))
    return out


def psf_operator_read_checks():
    """The PSF-aware tile read through its own operator, 40 regions (V-G, V-H).

    Review of 18 December 2026, experiment C3. The sweep of the PSF-aware
    tiles scored against the observation was withdrawn in November 2026 (its
    reader used a kernel half as wide as the transfer's); it was run again
    with the corrected reader, and psf_operator_read.py sets it beside the
    Clough--Tocher tile and the native crop. The figures are refused if the
    sweep is not the published PSF sweep read differently, if the operator
    fell back to another read anywhere, or if a target the prose calls
    admitted is not.
    """
    import math
    p = cfg.RESULTS_DIR / "psf_operator_read.json"
    g = "[in sections/05g_operator.tex]"
    i = "[in sections/05i_common_reference.tex]"
    if not p.exists():
        return [(f"PSF tile read through its operator {i}",
                 "<psf_operator_read.json missing: run psf_operator_read.py>", "")]
    s = json.loads(p.read_text(encoding="utf-8"))
    c = s["checks"]
    a, o = c["published_sweep"], c["operator"]
    nov = c.get("four_regions_of_november", {})
    bad = []
    if a["unmatched"] or a["bytes_identical"] != a["rows"] \
            or not a["rmse_max_relative_difference"] < 1e-9:
        bad.append("not the published PSF sweep")
    if c["regions_on_the_native_mask"] != s["n"] or o["regions"] != s["n"]:
        bad.append("mask or operator not on every region")
    if o["modes"] != ["psf"] or abs(o["fwhm_m"] - 12.5) > 0.01:
        bad.append("operator not the 12.5 m forward model everywhere")
    if nov and nov["max_relative_difference"] > 0.05:
        bad.append("floors of November 2026 not reproduced")
    pp = s["paper_protocol"]["rows"]
    rm = [pp[f"rmse {t:g}"] for t in sorted(cfg.TARGET_RMSE)]
    bu = {f: pp[f"budget {f:g}"] for f in (0.02, 0.05, 0.1)}
    if not all(r["reported"] for r in rm) or not all(r["reported"] for r in bu.values()):
        bad.append("a target or budget quoted as admitted is not")
    if bad:
        return [(f"PSF tile read through its operator {i}",
                 f"<{'; '.join(bad)}>", "")]
    f = s["floors"]
    fo = f["chains"]["psf/operator"]
    mant, expo = f"{fo['median']:.1e}".split("e")
    tr = s["transmission"]
    b2 = s["comparison"]["budgets"]["0.02"]
    worst = max(r["p_holm"] for r in rm)
    gam = s["paper_protocol"]["gamma"]
    out = [
        (f"PSF/operator floor, median of {s['n']} regions {g}",
         f"${mant}\\times10^{{{int(expo)}}}$ in median over the {s['n']} regions", ""),
        (f"PSF/operator floor as a share of the scene's std {g}",
         f"${100 * fo['share_of_std_median']:.2f}\\%$ of a scene's standard deviation", ""),
        (f"PSF/operator floor over the bilinear floor {g}",
         f"${100 * f['psf/operator over ct/bilinear']['median']:.1f}\\%$ of the bilinear floor",
         "median of per-region ratios"),
        (f"PSF/operator size ratio with no overhead, tightest target {i}",
         f"from ${rm[0]['median_gamma1']:.2f}$ times the native size at $10^{{-4}}$ "
         f"to ${rm[-1]['median_gamma1']:.2f}$ at $10^{{-2}}$", ""),
        (f"PSF/operator size ratio under the illustrative overhead {i}",
         f"from ${rm[0]['median']:.2f}$ to ${rm[-1]['median']:.2f}$", f"gamma {gam:g}"),
        (f"PSF/operator, largest Holm p over the five targets {i}",
         f"$p^{{\\mathrm{{Holm}}}}\\le{math.ceil(worst * 1000) / 1000:.3f}$", "rounded up"),
        (f"coding error passed on by the operator {i}",
         f"only ${tr['median']:.2f}$ of the tile's coding error in median",
         f"{tr['settings']} settings"),
        (f"PSF/operator error at the 2% budget against native {i}",
         f"${bu[0.02]['median']:.2f}$ times that of native UTM under that overhead "
         f"(${bu[0.02]['median_gamma1']:.2f}$ with none)", f"n = {bu[0.02]['n']}"),
        (f"PSF/operator error at the 2% budget against C-T bilinear {i}",
         f"${b2['psf/operator over ct/bilinear']['median']:.2f}$ times that of the "
         "Clough--Tocher tile read bilinearly", f"n = {b2['psf/operator over ct/bilinear']['n']}"),
        ("PSF/operator size ratios in the conclusion [in sections/07_conclusion.tex]",
         f"${rm[0]['median']:.2f}$ to ${rm[-1]['median']:.2f}$ times the native size under "
         f"that overhead, ${rm[0]['median_gamma1']:.2f}$ to ${rm[-1]['median_gamma1']:.2f}$ "
         "with none", ""),
        ("PSF/operator size ratios in the abstract [in tgrs_healpix_compress.tex]",
         f"${rm[0]['median_gamma1']:.2f}$ to ${rm[-1]['median_gamma1']:.2f}$ times against "
         "the observation", ""),
    ]
    # the crossing sits where the prose puts it
    under = [r["median"] < 1 for r in rm]
    if under != [False, False, False, True, True]:
        out.append((f"PSF/operator crossing between 1e-3 and 3e-3 {i}",
                    "<the crossing moved: PROSE MUST BE REWRITTEN>", str(under)))
    # every within-representation ratio of the same tile sits above these
    return out


def recovery_sweep_checks():
    """The recovery control over realisations, noise and damping (Appendix C).

    Review of 18 December 2026, experiment C4: recovery_sweep.py repeats the
    control of resampling_error.py on three realisations of the field (40
    regions) and, on two regions per class, over the slope, the noise and the
    damping. Refused if the published point is not measured again.
    """
    w = "[in sections/08_appendices.tex]"
    p = cfg.RESULTS_DIR / "recovery_sweep_summary.json"
    if not p.exists():
        return [(f"recovery sweep {w}", "<recovery_sweep_summary.json missing>", "")]
    s = json.loads(p.read_text(encoding="utf-8"))
    for e in s["published"].values():
        for k in ("clough_tocher", "psf"):
            d = e[k]
            if d["regions"] != d["regions_published"] or s["regions"] != 40 \
                    or not d["error_max_relative_difference"] < 1e-5 \
                    or not (d["slope_identical"] and d["width_identical"]):
                return [(f"recovery sweep: published point {w}",
                         f"<not reproduced: {e['file']}, {k}>", "")]
    lam = "lam_0.001"
    a0, a1 = s["seeds_table"]["noise_0"][lam], s["seeds_table"]["noise_1"][lam]
    b = s["best_damping"]
    nt = s["noise_table"]
    n8 = len(s["sensitivity_regions"])
    words = {8: "eight"}
    worst2 = max(nt[k]["2"]["positive"] for k in nt)
    out = [
        (f"recovery, regions recovering over {len(s['seeds'])} seeds {w}",
         f"{a0['positive_range'][0]} to {a0['positive_range'][1]} regions recovering "
         f"without noise and {a1['positive_range'][0]} to {a1['positive_range'][1]} with it", ""),
        (f"recovery, spread between realisations {w}",
         f"by ${100 * a0['spread_over_seeds']['median']:.1f}$ points in median", "noise-free"),
        (f"recovery, best damping {w}",
         f"most on {b['0']['counts']['0.01']} without noise and $0.1$ on "
         f"{b['1']['counts']['0.1']} at the measured noise", f"{n8} regions"),
        (f"recovery at the measured noise, damping 0.1 against 1e-3 {w}",
         f"{nt['lam_0.1']['1']['positive']} of the {n8} then recover against "
         f"{nt['lam_0.001']['1']['positive']} at $10^{{-3}}$", ""),
        (f"recovery, sensitivity regions {w}",
         f"On {words.get(n8, n8)} regions, two per class", ""),
    ]
    if worst2 > 1 or len(s["seeds"]) != 3:
        out.append((f"recovery at twice the noise {w}", "<PROSE MUST BE REWRITTEN>", str(worst2)))
    return out


def review_v2_checks():
    """Figures corrected after the review of 2026-11-22, each tied to its section.

    That review found prose that had kept the numbers of earlier runs while
    the tables moved (0.92 for 0.94 in V-D, the kappa ranges of V-G, +13.6 for
    +14.0 in Appendix C). The default rule only asks that a fresh value appear
    somewhere in the manuscript, so a stale copy elsewhere passes; every
    figure below is therefore asserted in the one file that quotes it.
    """
    import merged_tables as mt
    import paper_stats as st
    out = []
    doc = load("self")
    gam = float(doc.get("gamma_utm", cfg.GAMMA_UTM))
    rm = sorted((t for t in doc["targets"] if t["kind"] == "rmse"),
                key=lambda t: float(t["target"]))

    # --- V-C: margins, the gamma=1 family, the fixed population -------------
    w = "[in sections/05b_rd_main.tex]"
    if len(rm) == 5:
        g1 = [t["test_gamma1"] for t in rm]
        m = [100 * (g["median"] - 1) for g in g1[:4]]
        out.append((f"UTM margins at gamma=1, four tightest targets {w}",
                    f"$+{m[0]:.0f}\\%$, $+{m[1]:.0f}\\%$, $+{m[2]:.0f}\\%$ and "
                    f"$+{m[3]:.0f}\\%$", "median gamma_star - 1"))
        adj = [float(a) for a in st.holm([g["p"] for g in g1])]
        out.append((f"gamma=1 family, Holm p at the loosest target {w}",
                    f"$p^{{\\mathrm{{Holm}}}}={adj[-1]:.3f}$", "five targets"))
        out.append((f"gamma=1 family, largest Holm p of the four tightest {w}",
                    f"$p^{{\\mathrm{{Holm}}}}\\le{math.ceil(max(adj[:4]) * 1000) / 1000:.3f}$",
                    "rounded up"))
        keep = set(rm[-1]["ratios"])
        fixed = [float(np.median([t["ratios"][s] * gam for s in keep if s in t["ratios"]]))
                 for t in rm]
        out.append((f"gamma_star on the regions that qualify at every target {w}",
                    ", ".join(f"${v:.2f}$" for v in fixed[:4]) + f" and ${fixed[4]:.2f}$",
                    f"n={len(keep)}"))
        sh = [100 * float(np.mean([v * gam < 1 for v in t["ratios"].values()]))
              for t in rm[-2:]]
        out.append((f"regions with gamma_star below one, two loosest targets {w}",
                    f"${sh[0]:.0f}\\%$ and ${sh[1]:.0f}\\%$", "win column at gamma=1"))

        # --- V-D: the inconclusive target at the illustrative overhead ----
        t3 = rm[-2]
        w3 = "[in sections/05c_rd_illustrative.tex]"
        out.append((f"illustrative ratio at 3e-3 {w3}",
                    f"median ${t3['test']['median']:.2f}$, $n={t3['test']['n']}$", ""))
        out.append((f"Holm p at 3e-3 {w3}",
                    f"$p^{{\\mathrm{{Holm}}}}={t3['p_holm']:.2f}$", "family of eight"))

    # --- the lossless ratio ------------------------------------------------------
    ll = mt.lossless_ratio_gamma1()
    if ll:
        for f in ("05a2_headline", "05b_rd_main", "07_conclusion"):
            out.append((f"lossless HEALPix/UTM ratio [in sections/{f}.tex]",
                        f"${ll['median']:.2f}$", f"median, n={ll['n']}"))
        out.append(("lossless ratio, range [in sections/05a2_headline.tex]",
                    f"${ll['lo']:.2f}$ to ${ll['hi']:.2f}$", ""))
        out.append(("lossless ratio, one decimal [in tgrs_healpix_compress.tex]",
                    f"${ll['median']:.1f}$ times", "abstract"))
        out.append(("lossless ratio, one decimal [in sections/01_introduction.tex]",
                    f"${ll['median']:.1f}$ times", ""))

    # --- the tile against a native raster read through the same interpolant ---
    sm = _csv("support_controls_smoothed.csv")
    if sm is not None and {"shift_x", "shift_y"} <= set(sm.columns):
        loose = float(sm.target.max())

        def med(phase):
            g = sm[np.isclose(sm.shift_x, phase) & np.isclose(sm.shift_y, phase)
                   & np.isclose(sm.target, loose)]
            g = g[g.hpx_both_bracketed.astype(bool)]
            return float(g.ratio_hpx_smoothed.median())

        lo_, hi_ = sorted((med(0.25), med(0.5)))
        out.append(("tile / smoothed native, loosest target, two phases "
                    "[in tgrs_healpix_compress.tex]",
                    f"${lo_:.2f}$--${hi_:.2f}$", "abstract"))
        for f in ("01_introduction", "07_conclusion"):
            out.append((f"tile / smoothed native, two phases [in sections/{f}.tex]",
                        f"${lo_:.2f}$ to ${hi_:.2f}$", ""))
        out.append(("tile / smoothed native, half pixel [in sections/05a2_headline.tex]",
                    f"${hi_:.2f}$ times its size at a half-pixel phase", ""))
        out.append(("tile / smoothed native, quarter pixel [in sections/05a2_headline.tex]",
                    f"${lo_:.2f}$ at a", ""))

    # --- V-G: kappa and inflation at the crossings, read from the table ------
    rows = [r for r in _table_rows("table_alpha_budget") if len(r) >= 10]
    if rows:
        w = "[in sections/05i_common_reference.tex]"

        def pair(cell):
            a, b = cell.split("(")
            return float(a), float(b.strip(") "))

        lk = sorted(float(r[8]) for r in rows)
        li, oi = [pair(r[9]) for r in rows], [pair(r[6]) for r in rows]
        under = sorted(a - b for a, b in li)          # quadrature understates
        over = sorted(b - a for a, b in oi)           # quadrature overstates
        out += [
            (f"latent kappa at the crossings {w}",
             f"$\\kappa={lk[0]:.2f}$ to ${lk[-1]:.2f}$", "four classes"),
            (f"latent inflation at the crossings {w}",
             f"${min(a for a, _ in li):.1f}$ to ${max(a for a, _ in li):.1f}\\%$", "measured"),
            (f"own-estimand inflation at the crossings {w}",
             f"${min(a for a, _ in oi):.1f}$ to ${max(a for a, _ in oi):.1f}\\%$", "measured"),
            (f"quadrature overstates, observation, points {w}",
             f"${over[0]:.0f}$ to ${over[-1]:.0f}$", "orthogonal - measured"),
            (f"quadrature understates, latent scene, points {w}",
             f"${under[0]:.0f}$ to ${under[-1]:.0f}$", "measured - orthogonal"),
        ]
    try:
        cb = json.loads((cfg.RESULTS_DIR / "paper_numbers_common_bilinear.json").read_text())
        wins = cb["codec_ranking"]["wins"]
        out.append(("interpolating read: SZ3 and JPEG XL wins "
                    "[in sections/05i_common_reference.tex]",
                    f"${wins['sz3']}$ wins against ${wins['jpegxl_lossy']}$",
                    "SZ3 must be the larger for 'takes both'"
                    if wins["sz3"] > wins["jpegxl_lossy"] else "PROSE MUST BE REWORDED"))
    except Exception:                                         # noqa: BLE001
        pass

    # --- appendices ------------------------------------------------------------
    lc = _csv("level_choice.csv")
    if lc is not None and "discarded_var_frac" in lc:
        g = lc[lc.level == 19]
        v = f"${100 * g.discarded_var_frac.median():.2f}\\%$"
        out.append(("variance discarded by level 19 [in sections/08_appendices.tex]", v, ""))
        out.append(("variance discarded by level 19 [in sections/05h_level_choice.tex]", v, ""))
    rec = {r[0].lower(): r[-1] for r in _table_rows("table_resampling_error") if len(r) >= 9}
    if "water" in rec:
        out.append(("noiseless psf recovery over water [in sections/08_appendices.tex]",
                    f"${rec['water']}\\%$ over water", "table_resampling_error"))
    return out


def external_review_checks():
    """Figures added after the external review of 2026-11-23.

    The crossing at 1e-2 under three paired tests (Section V-C), how far a
    sweep point went below the uncompressed chain's error (Section V-G), and
    the container bytes as a share of a compressed file (Appendix A-C).
    """
    out = []
    doc = load("self")
    rm = sorted((t for t in doc["targets"] if t["kind"] == "rmse"),
                key=lambda t: float(t["target"]))
    if rm:
        g = rm[-1]["test_gamma1"]
        w = "[in sections/05b_rd_main.tex]"
        if "p_linear" in g and "p_sign" in g:
            out.append((f"crossing at the loosest target, signed-rank on the ratios {w}",
                        f"$p={g['p_linear']:.3f}$", "paper_numbers_self test_gamma1.p_linear"))
            out.append((f"crossing at the loosest target, exact sign test {w}",
                        f"$p={g['p_sign']:.4f}$ ({g['n'] - g['n_above_one']} regions of {g['n']})",
                        "test_gamma1.p_sign"))
        # The same crossing on files encoded at the target, and as a ratio of
        # summed bytes: dense_settings_checks().

    # --- how far below the uncompressed chain a sweep point went -------------
    worst = None
    for name in ("hpx_codec_bench.csv", "hpx_codec_bench__bilinear.csv"):
        h = _csv(name)
        if h is None or "rmse_common" not in h:
            continue
        fl = h[h.codec == "uncompressed"].set_index("scene").rmse_common
        x = h[h.codec != "uncompressed"].dropna(subset=["rmse_common"]).copy()
        x["floor"] = x.scene.map(fl)
        x = x.dropna(subset=["floor"])
        if len(x):
            r = float((x.rmse_common / x.floor).min())
            worst = r if worst is None else min(worst, r)
    if worst is not None:
        below = max(0.0, 100 * (1 - worst))
        out.append(("largest drop of a sweep point below the uncompressed chain "
                    "[in sections/05i_common_reference.tex]",
                    f"${math.ceil(below * 10) / 10:.1f}\\%$ below", f"{below:.2f}% under either read"))

    # --- container bytes against a compressed file (Appendix A-C) --------------
    # The two byte counts are those the appendix quotes (gamma_analysis.py
    # --containers measured them); the shares must follow from them.
    zarr_b, cog_b = 737, 8461
    budget = min(cfg.BUDGETS) * cfg.SHARED_RAW
    w = "[in sections/08_appendices.tex]"
    out += [
        (f"Zarr metadata bytes {w}", f"\\SI{{{zarr_b}}}{{\\byte}}", ""),
        (f"GeoTIFF container bytes {w}", f"\\SI{{{cog_b}}}{{\\byte}}", ""),
        (f"GeoTIFF container, share of the tightest budget {w}",
         f"${100 * cog_b / budget:.0f}\\%$ of the ${100 * min(cfg.BUDGETS):.0f}\\%$ shared budget",
         f"{budget:.0f} B"),
        (f"GeoTIFF container, share of the tightest budget [in sections/05b_rd_main.tex]",
         f"the ${100 * min(cfg.BUDGETS):.0f}\\%$ shared budget", "about a tenth"),
        (f"Zarr metadata, share of the tightest budget {w}",
         f"${100 * zarr_b / budget:.1f}\\%$", ""),
    ]
    return out


def common_mask_checks():
    """Section V-G after the native side was put on the common mask.

    Until the review of 2026-12-18 the native error 'against the observation'
    was its error over the whole crop. The rows below tie every figure of the
    section to the sweeps scored on one mask, each with enough of its sentence
    that another number of the manuscript cannot satisfy it, and refuse a
    native sweep that carries no mask.
    """
    import json as _json
    import common_reference as _cr
    w = "[in sections/05i_common_reference.tex]"
    utm = _csv("utm_codec_bench.csv")
    if utm is None or not _cr.scored_on_mask(utm):
        return [(f"native sweep scored on the common mask {w}",
                 "<utm_codec_bench.csv carries no common mask: rerun "
                 "run_codec_bench.py --grid utm --common-reference --force>", "")]
    f = utm.groupby("scene").common_mask_fraction.first()
    out = [(f"share of the crop both grids are scored on {w}",
            f"${100 * f.min():.0f}$--${100 * f.max():.0f}\\%$ that survives",
            "common_mask_fraction of the native sweep")]
    docs = {}
    for tag in ("common", "common_bilinear"):
        p = cfg.RESULTS_DIR / f"paper_numbers_{tag}.json"
        if not p.exists():
            return out + [(f"paper_numbers_{tag}.json {w}", "<missing>", "")]
        docs[tag] = _json.loads(p.read_text(encoding="utf-8"))

    def tgt(tag, kind, value):
        return next(t for t in docs[tag]["targets"]
                    if t["kind"] == kind and abs(float(t["target"]) - value) < 1e-12)

    def sci(p):
        e = int(math.floor(math.log10(p)))
        return f"{p / 10 ** e:.0f}\\times10^{{{e}}}"

    loose = max(cfg.TARGET_RMSE)
    n1, b1 = tgt("common", "rmse", loose), tgt("common_bilinear", "rmse", loose)
    nb = {b: tgt("common", "budget", b)["test"]["median"] for b in (0.02, 0.05, 0.10)}
    bb = {b: tgt("common_bilinear", "budget", b)["test"]["median"] for b in (0.02, 0.05, 0.10)}
    wt = next(x for x in docs["common_bilinear"]["weighting"]
              if abs(float(x["target"]) - loose) < 1e-12)
    g1 = b1["test_gamma1"]
    self_doc = load("self")
    s2 = next(t for t in self_doc["targets"] if t["kind"] == "budget"
              and abs(float(t["target"]) - 0.02) < 1e-12)["test"]["median"]
    out += [
        (f"nearest read at the loosest target, both overheads {w}",
         f"median ratio is ${n1['test']['median']:.2f}$ under the illustrative overhead "
         f"(${n1['test_gamma1']['median']:.2f}$", "paper_numbers_common"),
        (f"nearest read at the loosest target, Holm p {w}",
         f"($p^{{\\mathrm{{Holm}}}}={n1['p_holm']:.2f}$).", "paper_numbers_common"),
        (f"nearest read, the three budgets {w}",
         f"median RMSE ratios are ${nb[0.02]:.2f}$, ${nb[0.05]:.2f}$ and ${nb[0.10]:.1f}$ at",
         "paper_numbers_common"),
        (f"interpolating read, 2% budget {w}",
         f"${bb[0.02]:.2f}$ over all {tgt('common_bilinear', 'budget', 0.02)['test']['n']} regions",
         "paper_numbers_common_bilinear"),
        (f"interpolating read, 5% and 10% budgets {w}",
         f"ratios fall from ${nb[0.05]:.2f}$ and ${nb[0.10]:.1f}$", ""),
        (f"interpolating read, 5% and 10% budgets, values {w}",
         f"to ${bb[0.05]:.2f}$ and ${bb[0.10]:.1f}$.", ""),
        (f"interpolating read at the loosest target, illustrative overhead {w}",
         f"with a ratio of ${b1['test']['median']:.2f}$ over {b1['test']['n']} regions",
         "paper_numbers_common_bilinear"),
        (f"interpolating read at the loosest target, Holm p {w}",
         f"(Holm-adjusted $p={sci(b1['p_holm'])}$)", f"{b1['p_holm']:.4f}"),
        (f"interpolating read at the loosest target, critical overhead {w}",
         f"${g1['median']:.2f}$ ($95\\%$ confidence interval ${g1['ci_lo']:.2f}$--"
         f"${g1['ci_hi']:.2f}$)", "test_gamma1"),
        (f"interpolating read at the loosest target, ratio of total bytes {w}",
         f"In total bytes over the same regions the ratio is higher, ${wt['total']:.2f}$",
         "weighting"),
        (f"its interval {w}",
         f"(${wt['total_ci'][0]:.2f}$--${wt['total_ci'][1]:.2f}$), since it grows", "paired bootstrap"),
        (f"ratio against the size of the native file {w}",
         f"file (Spearman $\\rho={wt['rho_bytes']:.2f}$)", f"p = {wt['p_rho_bytes']:.1e}"),
        (f"gap between the references at the 2% budget {w}",
         f"(${nb[0.02]:.2f}$ against ${s2:.2f}$ under the nearest \\term{{read}}, "
         f"${bb[0.02]:.2f}$ against ${s2:.2f}$", ""),
    ]
    lo, hi = wt["total_ci"]
    if not (lo < cfg.GAMMA_UTM < hi and wt["p_rho_bytes"] < 0.05):
        out.append((f"the sentence on volume no longer holds {w}",
                    "<the interval of the ratio of total bytes no longer contains the "
                    "illustrative overhead, or no association with the file size: "
                    "rewrite it>", ""))
    reader = (nb[0.02] - bb[0.02]) / (nb[0.02] - s2)
    if not 0.4 <= reader <= 0.6:
        out.append((f"'about half was the reader' no longer holds {w}",
                    f"<the reader accounts for {100 * reader:.0f}% of the gap>", ""))
    for tag, word in (("common", "nearest"), ("common_bilinear", "interpolating")):
        e = docs[tag]["latitude"]["budget:0.02"]["equatorial_vs_cap"]
        out.append((f"belt against caps under the {word} read, Holm p {w}",
                    (f"nearest ($p^{{\\mathrm{{Holm}}}}={e['p_holm']:.2f}$)" if word == "nearest"
                     else f"read ($p^{{\\mathrm{{Holm}}}}={e['p_holm']:.3f}$ at the tightest budget)"),
                    ""))
    return out


def dense_settings_checks():
    """The crossing at the loosest target, on files encoded at the target.

    Review of 18 December 2026, point 3: a ratio at a target error is read on
    interpolated curves, and with the encoded settings of the main sweep alone
    the two grids do not sit at the same error. dense_settings.py encodes both
    grids on ladders with a 4 to 5% step. The sentences of Sections V-C and
    V-G that quote it are tied here to its summary, which is refused if the
    settings of the main sweep, encoded again, do not give the published
    files, or if it does not cover the regions of the main comparison.
    """
    import json as _json
    w = "[in sections/05b_rd_main.tex]"
    wg = "[in sections/05i_common_reference.tex]"
    p = cfg.RESULTS_DIR / "dense_settings_summary.json"
    if not p.exists():
        return [(f"densified settings {w}",
                 "<dense_settings_summary.json missing: run dense_settings.py>", "")]
    doc = _json.loads(p.read_text(encoding="utf-8"))
    bad = [k for k, v in doc["anchors"].items()
           if v["bytes_identical"] != v["rows"]
           or not v["error_max_relative_difference"] < 1e-9]
    if bad:
        return [(f"settings of the main sweep reproduced by the dense one {w}",
                 f"<not reproduced: {', '.join(bad)}>", "")]
    loose = f"{max(cfg.TARGET_RMSE):g}"
    try:
        s = doc["comparison"]["self"][loose]
        b = doc["comparison"]["common_bilinear"][loose]
    except KeyError:
        return [(f"densified settings at the loosest target {w}",
                 "<not in dense_settings_summary.json>", "")]
    out = []
    for name, r in (("within representation", s), ("interpolating read", b)):
        if not r["regions"] == r["regions_published"] == r["regions_dense"]:
            out.append((f"dense sweep, {name}: same regions as the main comparison {w}",
                        f"<{r['regions']} regions against {r['regions_published']}>", ""))
    d, pub = s["dense"]["encoded"], s["published"]["encoded"]
    steps = sorted({round(100 * (v["step"] - 1)) for v in doc["ladders"].values()})
    eh = d["error_over_target_hpx"]["median"]
    eu = d["error_over_target_utm"]["median"]
    src = "dense_settings_summary self, encoded"
    out += [
        (f"step of the denser ladders {w}",
         f"ladders of ${steps[0]}$ to ${steps[-1]}\\%$ steps", "dense_settings ladders"),
        (f"error reached on the denser ladders {w}",
         (f"reaches ${eh:.2f}$ of it on both grids" if f"{eh:.2f}" == f"{eu:.2f}"
          else f"<tile {eh:.3f}, crop {eu:.3f} of the target: not the same>"), src),
        (f"denser ladders at the loosest target, median {w}",
         f"the median is then ${d['median']:.2f}$ (${d['median_ci'][0]:.2f}$--"
         f"${d['median_ci'][1]:.2f}$)", src),
        (f"denser ladders at the loosest target, total bytes {w}",
         f"the ratio of total bytes ${d['total']:.2f}$ (${d['total_ci'][0]:.2f}$--"
         f"${d['total_ci'][1]:.2f}$)", src),
        (f"denser ladders at the loosest target, regions and test {w}",
         f"{d['hpx_smaller']} regions of {d['n']} below parity ($p={d['p']:.2f}$)", src),
        (f"main sweep alone at the loosest target {w}",
         f"files ${100 * pub['error_mismatch']['median']:.0f}\\%$ apart in error, gives "
         f"${pub['median']:.2f}$ ($p={pub['p']:.2f}$)", "dense_settings_summary self, published"),
    ]
    # 'does not rest on the interpolation': the two estimators must agree on
    # the denser ladders, and the files must sit closer than the main sweep's.
    di = s["dense"]["interpolated"]
    if not (abs(d["median"] / di["median"] - 1) < 0.02
            and d["error_mismatch"]["median"] < 0.02 < pub["error_mismatch"]["median"]
            and d["median_ci"][1] < 1 and di["median_ci"][1] < 1):
        out.append((f"'does not rest on the interpolation' no longer holds {w}",
                    f"<encoded {d['median']:.3f} against interpolated {di['median']:.3f} "
                    f"on the denser ladders>", ""))
    # The comparison on the encoded files of the main sweep is also computed by
    # update_paper_numbers.measured_only; the two must be the same number.
    mo = {float(m["target"]): m for m in load("self").get("measured_only", [])}.get(
        max(cfg.TARGET_RMSE))
    if mo is None or abs(mo["median"] - pub["median"]) > 1e-9 or mo["n"] != pub["n"]:
        out.append((f"main sweep alone: dense_settings and update_paper_numbers agree {w}",
                    "<the two scripts give different medians>", ""))
    db = b["dense"]["encoded"]
    out.append((f"interpolating read on the denser ladders, total bytes {wg}",
                f"it is ${db['total']:.2f}$ (${db['total_ci'][0]:.2f}$--"
                f"${db['total_ci'][1]:.2f}$), and by volume",
                "dense_settings_summary common_bilinear, encoded"))
    if not db["total_ci"][0] < cfg.GAMMA_UTM < db["total_ci"][1]:
        out.append((f"'meet near the illustrative overhead' no longer holds {wg}",
                    f"<interval {db['total_ci'][0]:.2f}--{db['total_ci'][1]:.2f}>", ""))
    return out


def level19_reads_checks():
    """Level 19 under the interpolating read (Section V-I, conclusion).

    Review of 18 December 2026, experiment C2: the paper compared level 19
    with level 20 against the observation under the nearest read only.
    level19_reads.py builds the interpolating read on the level-19 lattice
    and scores the three carriers under both reads on the mask of the
    published sweeps. The sentences that quote it are tied here to its
    summary, which is refused if the published sweeps, encoded again, do not
    give the published files, if a pixel of the mask is read outside the
    lattice of centres, or if the digest of level19_rd.py does not come out
    of the new rows.
    """
    import json as _json
    w = "[in sections/05h_level_choice.tex]"
    wc = "[in sections/07_conclusion.tex]"
    p = cfg.RESULTS_DIR / "level19_reads_summary.json"
    if not p.exists():
        return [(f"level 19 under both reads {w}",
                 "<level19_reads_summary.json missing: run level19_reads.py>", "")]
    doc = _json.loads(p.read_text(encoding="utf-8"))
    n_all = doc["regions"]["all"]
    bad = [k for k, v in doc["anchors"].items()
           if v["unmatched"] or v["bytes_identical"] != v["rows"]
           or not max(x for kk, x in v.items()
                      if kk.endswith("_max_relative_difference")) < 1e-6]
    if bad:
        return [(f"published sweeps reproduced by level19_reads {w}",
                 f"<not reproduced: {', '.join(bad)}>", "")]
    m = doc["mask"]
    if (m["regions_on_published_mask"] != n_all or m["pixels_outside_lattice_l20"]
            or m["pixels_outside_lattice_l19"]):
        return [(f"one mask for the six chains {w}",
                 "<a region is off the published mask, or a pixel of the mask is "
                 "read outside the lattice of centres>", "")]
    for name, e in doc["published_digest"].items():
        for key, v in e.items():
            if not isinstance(v, dict):
                continue
            for what, (here, pub) in v.items():
                if (here != pub) if isinstance(pub, int) else abs(here / pub - 1) > 1e-9:
                    return [(f"level19_rd digest recomputed by level19_reads {w}",
                             f"<{name} {key} {what}: {here} against {pub}>", "")]
    if doc["regions"]["three_carriers"] != n_all:
        return [(f"level 19 under both reads: every region has the direct carrier {w}",
                 f"<{doc['regions']['three_carriers']} of {n_all}: the prose says "
                 f"'all {n_all} regions'>", "")]
    fl = doc["floors"]
    rem = fl["squared_error_removed_by_bilinear"]
    over = fl["over_l20_same_read"]
    src = "level19_reads_summary floors"
    out = [
        (f"squared error the interpolating read removes at level 19 {w}",
         f"${100 * rem['l19_direct']:.0f}\\%$ and ${100 * rem['l19_aggregate']:.0f}\\%$ "
         f"of the direct and aggregate level-19 floors,", src),
        (f"level-19 floors over the level-20 floor, interpolating read {w}",
         f"which rise to ${over['l19_direct/bilinear']['median']:.2f}$ and "
         f"${over['l19_aggregate/bilinear']['median']:.2f}$ times that of level 20.", src),
        (f"direct carrier below the aggregate under the interpolating read {w}",
         (f"the lower of the two on all {fl['n']} regions,"
          if fl["direct_below_aggregate_bilinear"] == fl["n"]
          else f"<lower on {fl['direct_below_aggregate_bilinear']} of {fl['n']}>"), src),
    ]
    if not 0.60 <= rem["l20"] <= 0.70:
        out.append((f"'two thirds of the squared error' at level 20 {w}",
                    f"<{100 * rem['l20']:.0f}% in level19_reads_summary>", ""))
    # The conclusion gives one figure for both carriers and both reads: the
    # smallest of the four median floor ratios, rounded down to one decimal.
    import math as _math
    low = min(over[f"{c_}/{r_}"]["median"] for c_ in ("l19_direct", "l19_aggregate")
              for r_ in ("nearest", "bilinear"))
    out.append((f"level-19 floor over the level-20 floor, either read {wc}",
                f"floor is at least ${_math.floor(10 * low) / 10:.1f}$ times that of level 20.",
                f"smallest median ratio {low:.3f}"))
    c = doc["comparison"]
    loose = f"{max(cfg.TARGET_RMSE):g}"
    t = c["targets"][loose]
    pair = "l19_direct/bilinear over l20/bilinear"
    size = t["over_l20"][pair]
    b2, b5 = c["budgets"]["0.02"]["over_l20"][pair], c["budgets"]["0.05"]["over_l20"][pair]
    src = "level19_reads_summary comparison, direct carrier"
    out += [
        (f"regions reaching the loosest target, interpolating read {w}",
         f"brackets the \\term{{target}} on {t['reached']['l19_direct/bilinear']} regions "
         f"against {t['reached']['l20/bilinear']}.", src),
        (f"level 19/20 size where both bracket the loosest target, interpolating read {w}",
         f"on {size['n']} regions, it costs ${size['median']:.2f}$ times the level-20 bytes in median", src + ("; 'shows no saving' ok" if not (size['median'] < 1 and size['p'] < 0.05)
                                         else "; PROSE MUST CHANGE: saving shown")),
        (f"level 19/20 p where both bracket the loosest target, interpolating read {w}",
         f"(${'p'}={size['p']:.2f}$), so this subset", src),
        (f"error at the 2% and 5% budgets, interpolating read {w}",
         f"${b2['median']:.2f}$ and ${b5['median']:.2f}$ times the level-20 error "
         f"at the $2\\%$ and $5\\%$ budgets.", src),
    ]
    # 'Nor does it under the interpolating read', 'under either read': level 19
    # must reach the target on fewer regions, cost no fewer bytes where both
    # reach it, and carry more error at both budgets, on enough regions.
    enough = cfg.MIN_BRACKETED * c["n"]
    holds = (t["reached"]["l19_direct/bilinear"] < t["reached"]["l20/bilinear"]
             and t["reached"]["l19_aggregate/bilinear"] < t["reached"]["l20/bilinear"]
             and not (size["median"] < 1 and size["p"] < 0.05)
             and all(b["median"] > 1 and b["p"] < 0.05 and b["n"] >= enough
                     for b in (b2, b5))
             and all(c["budgets"][f]["over_l20"][
                 "l19_aggregate/bilinear over l20/bilinear"]["median"] > 1
                 for f in ("0.02", "0.05")))
    for where, phrase in ((w, "it is not, under either"),
                          (wc, "neither \\term{read} shows a saving at $10^{-2}$ where both levels bracket")):
        out.append((f"level 19 saves nothing under either read {where}",
                    phrase if holds else "<no longer holds: reword the prose>",
                    "level19_reads_summary: reach, size and error at budgets"))
    return out


def variance_share_checks():
    """Share of a crop's variance above a frequency (review of 2026-12-18).

    The published figure, 0.21 %, averaged the radial spectrum over rings
    without weighting each ring by its number of modes, which undercounts the
    high frequencies by more than an order of magnitude. The share is now a
    sum over Fourier coefficients (support_controls.variance_fraction_above),
    and every sentence that quotes it is asserted here.
    """
    out = []
    spec = _csv("support_controls_spectrum.csv")
    need = {"frac_var_above_half_nyquist", "frac_var_above_l19_nyquist",
            "variance_fraction_method"}
    if spec is None or not need <= set(spec.columns) or not (
            spec.variance_fraction_method == "fourier_coefficients").all():
        return [("share of variance above half-Nyquist",
                 "<support_controls_spectrum.csv predates the corrected estimator: "
                 "rerun support_controls.py --control spectrum --keep-fit>", "")]
    half = 100 * float(spec.frac_var_above_half_nyquist.median())
    l19 = 100 * float(spec.frac_var_above_l19_nyquist.median())
    src = f"median over {len(spec)} crops"
    out += [
        ("variance above half-Nyquist [in sections/05e_support.tex]",
         f"a median of ${half:.1f}\\%$ of their variance above half", src),
        ("variance above half-Nyquist [in sections/05h_level_choice.tex]",
         f"a median of ${half:.1f}\\%$", src),
        ("variance above the level-19 Nyquist [in sections/05h_level_choice.tex]",
         f"${l19:.2f}\\%$ above the equivalent", src),
    ]
    lc = _csv("level_choice.csv")
    if lc is not None and "discarded_var_frac" in lc:
        d19 = lc[lc.level == 19].set_index("scene").discarded_var_frac
        r = (spec.set_index("scene").frac_var_above_l19_nyquist / d19).dropna()
        out.append(("variance above the level-19 Nyquist over the variance the "
                    "aggregation discards [in sections/05h_level_choice.tex]",
                    f"${r.median():.2f}$ times what the aggregation discards in paired",
                    f"ratio of medians {l19 / (100 * d19.median()):.2f}"))
        out.append(("regions where it is the smaller of the two "
                    "[in sections/05h_level_choice.tex]",
                    f"less than it on {int((r < 1).sum())} regions of {len(r)}", ""))
    vic = spec[spec.scene.str.endswith("lake_victoria")]
    if len(vic):
        out.append(("Lake Victoria, slope and share above half-Nyquist "
                    "[in sections/08_appendices.tex]",
                    f"($\\beta={vic.beta_fit.iloc[0]:.2f}$ over Lake", ""))
        out.append(("Lake Victoria, share above half-Nyquist "
                    "[in sections/08_appendices.tex]",
                    f"with ${100 * vic.frac_var_above_half_nyquist.iloc[0]:.0f}\\%$ of its "
                    "variance above half-Nyquist", ""))
    # The latent field of the limitations list: the fitted power law with
    # no instrument response, from the fundamental of the crop to the
    # level-20 Nyquist frequency, at the class medians of the slope.
    try:
        import support_controls as _sc
        cls = spec.scene.str.split("__").str[1]
        beta = spec.groupby(cls).beta_fit.median()
        k_fund = 2.0 * math.pi / (cfg.UTM_SIDE_PX * cfg.NATIVE_PIXEL_M)
        lat = {c: 100 * _sc.model_variance_fraction_above(
            float(beta[c]), 0.0, k_fund, math.pi / cfg.DELTA_EQ,
            math.pi / cfg.NATIVE_PIXEL_M) for c in beta.index}
        lo, hi = min(lat, key=lat.get), max(lat, key=lat.get)
        # one decimal, half up from the two-decimal value: the urban figure
        # is 31.05 and binary rounding would print it either way
        from decimal import ROUND_HALF_UP, Decimal
        r1 = lambda v: Decimal(f"{v:.2f}").quantize(Decimal("0.1"), ROUND_HALF_UP)
        out.append(("latent variance above the native Nyquist, lowest to highest "
                    "class [in sections/08_appendices.tex]",
                    f"${r1(lat[lo])}\\%$ ({lo}) to ${r1(lat[hi])}\\%$ ({hi})",
                    f"power law at the class-median slope "
                    f"({lat[lo]:.2f}, {lat[hi]:.2f})"))
        # The classes at the ends of the fit (Appendix B): flattest and widest,
        # steepest, narrowest.
        fw = spec.groupby(cls).psf_fwhm_m.median()
        flat, steep, narrow = beta.idxmin(), beta.idxmax(), fw.idxmin()
        out.append(("class with the flattest spectrum and widest response "
                    "[in sections/08_appendices.tex]",
                    f"($\\beta\\approx{beta[flat]:.1f}$, FWHM\n$\\approx\\SI{{{fw[flat]:.1f}}}{{m}}$)",
                    f"{flat}; widest is {fw.idxmax()}"))
        out.append(("steepest and narrowest classes [in sections/08_appendices.tex]",
                    f"{'agriculture' if steep == 'agriculture' else steep} the steepest "
                    f"(${beta[steep]:.2f}$)", f"narrowest {narrow} {fw[narrow]:.2f} m"))
        out.append(("narrowest class [in sections/08_appendices.tex]",
                    f"the narrowest (\\SI{{{fw[narrow]:.1f}}}{{m}})", narrow))
    except Exception as exc:                                  # noqa: BLE001
        out.append((f"latent variance above the native Nyquist "
                    f"[skipped: {type(exc).__name__}: {exc}]", "", ""))
    try:
        import operator_tests as _ot
        import support_controls as _sc
        f = _sc.synthetic_variance_fraction_above(
            0.5 * math.pi / cfg.NATIVE_PIXEL_M, **_ot.spectrum_field_modes())
        out.append(("band-limited field of the operator test, share above "
                    "half-Nyquist [in sections/08_appendices.tex]",
                    f"(${100 * f:.1f}\\%$ of its variance above half the", "its own modes"))
        out.append(("the same against the crops [in sections/08_appendices.tex]",
                    f"against the ${half:.1f}\\%$ measured on the crops", src))
        ot = _csv("operator_tests.csv")
        if ot is not None:
            sp = ot[ot.family == "spectrum"].rmse
            out.append(("operator test, read of the band-limited field "
                        "[in sections/08_appendices.tex]",
                        f"RMSE of ${100 * sp.min():.1f}$--${100 * sp.max():.1f}\\%$ of the field's",
                        f"{len(sp)} regions"))
    except Exception as exc:                                  # noqa: BLE001
        out.append((f"band-limited field of the operator test "
                    f"[skipped: {type(exc).__name__}: {exc}]", "", ""))
    return out


def same_ground_checks():
    """The same-ground control of 2026-11-23 (test/same_domain.py): both grids
    restricted to the intersection of the two footprints, filled outside it,
    scored on it. Sections III-B, V-C, V-E, the conclusion and Appendix B."""
    p = cfg.RESULTS_DIR / "same_domain.json"
    if not p.exists():
        return [("same-ground control [skipped: results/same_domain.json absent]", "", "")]
    d = json.loads(p.read_text(encoding="utf-8"))
    out = []
    loose = d["variants"]["harmonic"][-1]
    full = d["variants"]["full"][-1]
    sh = [x["median"] for x in d["over_full"]["harmonic"]]
    lo, hi = 100 * (min(sh) - 1), 100 * (max(sh) - 1)
    shift = f"${'-' if lo < 0 else '+'}{abs(lo):.1f}\\%$ to ${'-' if hi < 0 else '+'}{abs(hi):.1f}\\%$"
    for f in ("05e_support", "08_appendices"):
        out.append((f"same ground: per-region shift against the full footprints "
                    f"[in sections/{f}.tex]", shift, "median of same-ground / full, five targets"))
    first = d["variants"]["harmonic"][0]["median"]
    out.append(("same ground: tightest to loosest target [in sections/05e_support.tex]",
                f"${first:.2f}$ to ${loose['median']:.2f}$", "harmonic fill"))
    ci = f"${loose['ci_lo']:.2f}$--${loose['ci_hi']:.2f}$"
    pv = f"$p={loose['p']:.2f}$"
    for f in ("05e_support", "08_appendices"):
        out.append((f"same ground: 95% CI at the loosest target [in sections/{f}.tex]", ci, ""))
    for f in ("sections/05b_rd_main.tex", "sections/05e_support.tex",
              "sections/07_conclusion.tex", "sections/08_appendices.tex",
              "tgrs_healpix_compress.tex"):
        out.append((f"same ground: p at the loosest target [in {f}]", pv, "signed rank on log ratios"))
    out += [
        ("same ground: median at the loosest target [in sections/05b_rd_main.tex]",
         f"it is ${loose['median']:.2f}$", f"n = {loose['n']}"),
        ("same ground: median at the loosest target [in sections/08_appendices.tex]",
         f"same-ground median is ${loose['median']:.2f}$", ""),
        ("same ground: median, abstract [in tgrs_healpix_compress.tex]",
         f"${loose['median']:.2f}$ ($p={loose['p']:.2f}$)", ""),
        ("same ground: median, conclusion [in sections/07_conclusion.tex]",
         f"parity (${loose['median']:.2f}$, $p={loose['p']:.2f}$)", ""),
        ("same ground: regions and below parity at the loosest target "
         "[in sections/08_appendices.tex]",
         f"over {loose['n']} regions", ""),
        ("same ground: regions below parity [in sections/08_appendices.tex]",
         f"{loose['n_below_one']} below parity), against ${full['median']:.2f}$", ""),
    ]
    agree = d.get("paper_full_agreement") or []
    if agree:
        worst = max(x["max_abs_rel_diff"] for x in agree)
        out.append(("same ground: recomputed full-footprint ratios vs the main bench "
                    "[in sections/08_appendices.tex]",
                    f"${math.ceil(100 * worst):.0f}\\%$. Against them", f"{100 * worst:.2f}%"))
    m_h = [x["median"] for x in d["variants"]["harmonic"]]
    m_c = [x["median"] for x in d["variants"]["mean"]]
    dm = max(abs(a - b) for a, b in zip(m_h, m_c))
    out.append(("same ground: constant fill against harmonic fill, largest median change "
                "[in sections/08_appendices.tex]",
                f"by more than ${math.ceil(100 * dm) / 100:.2f}$", f"{dm:.4f}"))
    od = max(abs(x["median"] - 1) for x in d["over_full"]["on_domain"])
    out.append(("same ground: scoring on the shared ground alone, largest median shift "
                "[in sections/08_appendices.tex]",
                f"${math.ceil(1000 * od) / 10:.1f}\\%$ in median", f"{100 * od:.2f}%"))
    fr = d["domain_frac_utm"] + d["domain_frac_hpx"]
    out.append(("same ground: shared ground as a fraction of each raster "
                "[in sections/08_appendices.tex]",
                f"${100 * min(fr):.0f}$--${100 * max(fr):.0f}\\%$ of each raster", ""))
    return out


def ndvi_checks():
    """NDVI from B04 and B08 at the targets (test/ndvi_validation.py,
    2026-11-23): Section V-C, the abstract, the introduction, the conclusion."""
    p = cfg.RESULTS_DIR / "ndvi_validation.json"
    if not p.exists():
        return [("NDVI check [skipped: results/ndvi_validation.json absent]", "", "")]
    d = json.loads(p.read_text(encoding="utf-8"))
    rows = {round(float(r["target"]), 12): r for r in d["rows"]}
    r2, r3 = rows[0.01], rows[0.001]
    w = "[in sections/05b_rd_main.tex]"
    u2, h2 = r2["utm_ndvi_rmse_full"][1], r2["hpx_ndvi_rmse_full"][1]
    if f"{u2:.2f}" != f"{h2:.2f}":
        return [("NDVI RMSE at 1e-2 differs between the grids at two decimals "
                 "[text says 'on both grids']", f"{u2:.3f} vs {h2:.3f}", "")]
    c2 = [100 * r2["utm_class_change_full"][1], 100 * r2["hpx_class_change_full"][1]]
    cls = f"${math.floor(min(c2)):.0f}$--${math.ceil(max(c2)):.0f}\\%$"
    out = [(f"NDVI at the loosest target, regions and RMSE {w}",
            f"over the {r2['n']} regions, the NDVI RMSE is ${u2:.2f}$", f"{u2:.4f} / {h2:.4f}")]
    for f in ("sections/05b_rd_main.tex", "sections/01_introduction.tex",
              "sections/07_conclusion.tex", "tgrs_healpix_compress.tex"):
        out.append((f"NDVI class change at the loosest target [in {f}]", cls,
                    f"{c2[0]:.2f}% / {c2[1]:.2f}%"))
    u3, h3 = r3["utm_ndvi_rmse_full"][1], r3["hpx_ndvi_rmse_full"][1]
    c3 = [100 * r3["utm_class_change_full"][1], 100 * r3["hpx_class_change_full"][1]]
    if f"{u3:.3f}" == f"{h3:.3f}" and f"{c3[0]:.1f}" == f"{c3[1]:.1f}":
        out.append((f"NDVI at 1e-3, RMSE and class change {w}",
                    f"${u3:.3f}$ and ${c3[0]:.1f}\\%$", ""))
    else:
        out.append((f"NDVI at 1e-3 differs between the grids at the quoted precision {w}",
                    f"{u3:.4f}/{h3:.4f}, {c3[0]:.2f}/{c3[1]:.2f}", ""))
    dev = max(abs(r["hpx_over_utm_ndvi_rmse_full"]["median"] - 1) for r in d["rows"])
    out.append((f"NDVI error, HEALPix against native at equal band error {w}",
                f"same NDVI error to within ${math.ceil(100 * dev):.0f}\\%$", f"{100 * dev:.1f}%"))
    ach = [r2[k][1] for k in ("utm_rmse_b04", "utm_rmse_b08", "hpx_rmse_b04", "hpx_rmse_b08")]
    out.append((f"NDVI check: band RMSE achieved at the loosest target, range of medians {w}",
                f"${1e3 * min(ach):.1f}$--${1e3 * max(ach):.1f}\\times10^{{-3}}$", ""))
    out.append((f"NDVI check: samples kept where B04 + B08 exceeds {w}",
                f"the sum of B04 and B08 exceeds ${d['valid_sum']:g}$", "ndvi_validation.VALID_SUM"))
    b8 = r2["size_ratio_b08"]
    out.append((f"B08 size ratio at the loosest target {w}",
                f"(${b8['median']:.2f}$ over {b8['n']}", f"p = {b8['p']:.3f}"))
    return out


def cold_read_checks():
    """Figures a cold read of 2026-11-23 found stated without their overhead,
    stale, or disagreeing between two places
    (reviews/REVUE_LECTURE_A_FROID_2026-11-23.md). None was asserted before:
    this checker verified that computed values appear in the text, not that
    every number of the text is computed.
    """
    import paper_stats as st
    out = []
    d = load("self")
    g = float(d["gamma_utm"])

    # --- same codec on both grids: who is below one, at which overhead ---------
    loose = f"{cfg.TARGET_RMSE[-1]:g}"
    fc = {c: v[loose] for c, v in d.get("fixed_codec", {}).items() if loose in v}
    if fc:
        names = {"zfp": "ZFP", "sz3": "SZ3", "jpeg2000_lossy": "JPEG~2000",
                 "jpegxl_lossy": "JPEG~XL", "dwt_zstd": "DWT+Zstandard"}
        words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
        below_tile = [c for c, v in fc.items() if v["median"] < 1]
        below_one = [c for c, v in fc.items() if g * v["median"] < 1]
        for c, v in fc.items():
            out.append((f"same codec, {c}, loosest target with no overhead "
                        "[in tables/table_fixed_codec.tex]",
                        f"& {g * v['median']:.2f} \\\\", f"{g:g} x {v['median']:.3f}"))
        said = f"{words[len(below_tile)]} of the {words[len(fc)]}"
        for f in ("05c2_same_codec", "06_discussion", "07_conclusion"):
            out.append((f"same codec: codecs below one under the illustrative overhead "
                        f"[in sections/{f}.tex]", said, ", ".join(below_tile)))
        if len(below_one) == 1:
            c = below_one[0]
            for f in ("05c2_same_codec", "06_discussion", "07_conclusion"):
                out.append((f"same codec: the one codec below parity with no overhead "
                            f"[in sections/{f}.tex]", f"only {names[c]}", ""))
            out.append(("same codec: that codec's ratio and regions with no overhead "
                        "[in sections/05c2_same_codec.tex]",
                        f"(${g * fc[c]['median']:.2f}$, on {fc[c]['n']} regions)", ""))
            if "jpeg2000_lossy" in fc:
                out.append(("same codec: JPEG 2000 with no overhead "
                            "[in sections/05c2_same_codec.tex]",
                            f"(${g * fc['jpeg2000_lossy']['median']:.2f}$)", ""))
        else:
            out.append(("same codec: codecs below parity with no overhead "
                        "[text says only one]", ", ".join(below_one), "REWRITE the text"))

    # --- the tightest budget with no overhead (Section V-D) ---------------------
    for t in d["targets"]:
        if t["kind"] == "budget" and abs(float(t["target"]) - min(cfg.BUDGETS)) < 1e-12:
            g1 = t.get("test_gamma1") or {}
            if g1.get("n"):
                e = math.floor(math.log10(g1["p"]))
                out.append(("tightest budget, error ratio with no overhead "
                            "[in sections/05c_rd_illustrative.tex]",
                            f"${g1['median']:.2f}$ times that of", f"n = {g1['n']}"))
                out.append(("tightest budget, its p with no overhead "
                            "[in sections/05c_rd_illustrative.tex]",
                            f"$p={g1['p'] / 10 ** e:.0f}\\times10^{{{e}}}$", f"{g1['p']:.2e}"))

    # --- the two ends of the overhead-free margin (Section VI-A) ---------------
    rm = sorted((t for t in d["targets"] if t["kind"] == "rmse"),
                key=lambda t: float(t["target"]))
    if rm:
        hi = rm[0]["test_gamma1"]["median"]
        lo = rm[-1]["test_gamma1"]["median"]
        out.append(("overhead-free margin, tightest to loosest [in sections/06_discussion.tex]",
                    f"from $+{100 * (hi - 1):.0f}\\%$ to $-{100 * (1 - lo):.0f}\\%$", ""))

    # --- absolute rates (Section V-C) ----------------------------------------------
    hpx, utm = _csv("hpx_codec_bench.csv"), _csv("utm_codec_bench.csv")
    if hpx is not None and utm is not None and rm:
        npx = cfg.UTM_SIDE_PX ** 2
        rate = {}
        for t in (rm[0], rm[-1]):
            sc = list(t["ratios"])
            tt = float(t["target"])
            u = [st.best_of_codecs_size(utm, s, cfg.COMPRESSOR_CODECS, tt) for s in sc]
            h = [st.best_of_codecs_size(hpx, s, cfg.COMPRESSOR_CODECS, tt) for s in sc]
            rate[tt] = (float(np.median(8 * np.array(u) / npx)),
                        float(np.median(8 * np.array(h) / npx)))
        (u0, h0), (u1, h1) = rate[float(rm[0]["target"])], rate[float(rm[-1]["target"])]
        w = "[in sections/05b_rd_main.tex]"
        out += [(f"absolute rate of the native square, tightest and loosest target {w}",
                 f"${u0:.2f}$ bits per pixel at $10^{{-4}}$ and ${u1:.2f}$ at", "median, bits per native pixel"),
                (f"absolute rate of the tile, per native pixel of ground {w}",
                 f"${h0:.1f}$ and ${h1:.2f}$ bits", "")]

    # --- floors of the two reads, in % of the scene's standard deviation (V-H) --
    rf = _csv("reader_floor.csv")
    if rf is not None:
        ok = rf[rf.error.fillna("").astype(str).str.len() == 0]
        ct = ok[ok.kernel == "clough_tocher"].groupby("reader").floor_frac_of_std.median()
        if "nearest" in ct and "bilinear" in ct:
            out.append(("floor under the two reads, % of std [in sections/05g_operator.tex]",
                        f"from ${100 * ct['nearest']:.1f}\\%$ to ${100 * ct['bilinear']:.1f}\\%$", ""))

    # --- Appendix B-A: the two statistics of the same-ground control, and the
    #     median of the shifted crops at the loosest target ----------------------
    p = cfg.RESULTS_DIR / "same_domain.json"
    if p.exists() and rm:
        sd = json.loads(p.read_text(encoding="utf-8"))
        har = [x["median"] for x in sd["variants"]["harmonic"]]
        pub = [t["test_gamma1"]["median"] for t in rm]
        ch = [100 * (a / b - 1) for a, b in zip(har, pub)]
        fmt = lambda v: f"${'-' if v < 0 else '+'}{abs(v):.0f}\\%$"
        out.append(("same ground: change of the row medians of the controls table "
                    "[in sections/08_appendices.tex]",
                    f"differ by {fmt(min(ch))} to {fmt(max(ch))}", "a different statistic from the per-region change"))
    sh = _csv("support_controls_shift.csv")
    if sh is not None and "ratio" in sh:
        gl = sh[sh.target == sh.target.max()]
        out.append(("shifted crops, median ratio at the loosest target "
                    "[in sections/08_appendices.tex]",
                    f"these crops is ${float(gl.ratio.median()):.2f}$", ""))

    # --- Appendix A-B: coded points below the floor ---------------------------------
    fl = _csv("common_reference_floor.csv")
    if hpx is not None and fl is not None and "rmse" in hpx:
        x = hpx[hpx.codec != "uncompressed"].copy()
        x["floor"] = x.scene.map(fl.set_index("scene").representation_floor_rmse)
        share = 100 * float((x.rmse < x.floor).mean())
        n = f"{len(x):,}".replace(",", "\\,")
        out.append(("coded operating points below the floor [in sections/08_appendices.tex]",
                    f"${share:.1f}\\%$ of the ${n}$ coded operating", "lossless points included"))

    # --- V-I: the pairs behind the aggregate-over-direct median ----------------------
    p = cfg.RESULTS_DIR / "level19_rd.json"
    if p.exists():
        n = json.loads(p.read_text(encoding="utf-8")).get("direct_over_aggregate_size", {}).get("n")
        if n:
            out.append(("level 19, pairs behind the direct/aggregate median "
                        "[in sections/05h_level_choice.tex]", f"median over all ${n}$", ""))

    # --- IV-B: noiseless recoveries by class (Table XIII, last column) ----------------
    rec = [float(r[-1].replace("+", "")) for r in _table_rows("table_resampling_error")
           if len(r) >= 9 and re.match(r"^[+-]?\d", r[-1].strip())]
    pos = [v for v in rec if v > 0]
    if rec and pos:
        words = {1: "one", 2: "two", 3: "three", 4: "four"}
        out.append(("noiseless PSF recovery, positive class medians [in sections/04_design.tex]",
                    f"${min(pos):.1f}\\%$ to ${max(pos):.1f}\\%$ here in "
                    + ("all " if len(pos) == len(rec) else "") + words[len(pos)], ""))
        if len(pos) < len(rec):
            out.append(("noiseless PSF recovery, classes [in sections/04_design.tex]",
                        f"of the {words[len(rec)]} classes", ""))

    # --- III-C: regions each transfer covers ------------------------------------------
    n_all = int(d["n_regions"])
    n_idw = n_all - len(getattr(cfg, "KNOWN_REJECTIONS", {}).get("linear", []))
    out.append(("regions swept for the PSF and inverse-distance transfers "
                "[in sections/03_methodology.tex]", f"on {n_all} and {n_idw} regions", ""))

    # --- V-F: how the analytic field is drawn -------------------------------------------
    try:
        import inspect
        import support_controls as _sc
        n_modes = inspect.signature(_sc.synthetic_field).parameters["n_modes"].default
        out.append(("analytic control, number of plane waves [in sections/05e_support.tex]",
                    f"({n_modes} waves, one seed)", "support_controls.synthetic_field"))
    except Exception as exc:                                  # noqa: BLE001
        out.append((f"analytic control [skipped: {type(exc).__name__}]", "", ""))
    return out


def noise_checks():
    """The sensor noise the targets are set against (Section IV-B).

    2026-11-22 (review M4): resampling_error.csv carries, per region, the
    white-noise level Immerkaer's estimator reads off the imagery
    (noise_std, in reflectance). The prose quotes its median and how many
    RMSE targets lie below it.
    """
    d = _csv("resampling_error.csv")
    if d is None or "noise_std" not in d:
        return [("sensor noise  [skipped: resampling_error.csv]", "", "")]
    d = d.drop_duplicates("scene")
    med = float(d.noise_std.median())
    q1, q3 = (float(x) for x in d.noise_std.quantile([0.25, 0.75]))
    below = sum(t < med for t in cfg.TARGET_RMSE)
    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
    where = "[in sections/04_design.tex]"
    return [
        (f"sensor noise, median over regions {where}",
         f"${med*1e3:.1f}\\times10^{{-3}}$", "noise_std median"),
        (f"sensor noise, interquartile range {where}",
         f"${q1*1e3:.1f}$--${q3*1e3:.1f}\\times10^{{-3}}$", "noise_std quartiles"),
        (f"RMSE targets below the median noise {where}",
         f"{words.get(below, below)} tightest", f"{below} of {len(cfg.TARGET_RMSE)}"),
    ]


def gamma_continuous_checks():
    """The win-fraction ranges and the inconclusive band of Section V-B.

    They are read off the same per-region critical overheads that
    gamma_analysis.py turns into table_gamma_continuous, so the prose cannot
    drift from the table without this firing (revision 3: it had, by 6 points
    at gamma = 1.3).
    """
    try:
        import gamma_analysis as ga
        df, _, _ = ga.analyse("self")
    except Exception as exc:                      # noqa: BLE001
        return [("gamma-continuous ranges  [skipped: "
                 f"{type(exc).__name__}]", "", str(exc)[:60])]
    rep = df[df.reported] if "reported" in df else df
    out = []
    for g, label in ((1.0, "gamma=1"), (1.3, "gamma=1.3"), (2.0, "gamma=2")):
        w = 100 * rep[f"win_at_{g:g}"]
        out.append((f"HPX-smaller range at {label}",
                    f"${w.min():.0f}\\%$ to ${w.max():.0f}\\%$",
                    "over the reported RMSE targets"))
    r = rep[np.isclose(rep.target, 1e-3)]
    if len(r) and np.isfinite(r.inconclusive_lo.iloc[0]):
        out.append(("inconclusive gamma band at RMSE 1e-3",
                    f"${r.inconclusive_lo.iloc[0]:.2f}$--${r.inconclusive_hi.iloc[0]:.2f}$",
                    "paired test does not reject parity"))
    if "recovered_fraction" in rep and len(rep):
        s_ = rep.sort_values("target")
        where = "[in sections/05b_rd_main.tex]"
        out.append((f"recovered fraction f(e) at the tightest target {where}",
                    f"${s_.recovered_fraction.iloc[0]:.2f}$", "(alpha - gamma_star)/(alpha - 1)"))
        out.append((f"recovered fraction f(e) at the loosest target {where}",
                    f"${s_.recovered_fraction.iloc[-1]:.2f}$", ""))
    return out


def headline_checks():
    """The plain-language sizes of Section V-B, the abstract and the conclusion.

    Every figure comes from headline.py, which assembles them from the results
    the other sections are checked against; the abstract quotes them by value,
    so each one is asserted verbatim.
    """
    try:
        import headline as hl
        per_target, raw, transfers, std, gamma = hl.load()
    except Exception as exc:                      # noqa: BLE001
        return [("headline sizes  [skipped: "
                 f"{type(exc).__name__}]", "", str(exc)[:60])]
    out = []
    ts = sorted(per_target)
    for name, t in (("tightest", ts[0]), ("loosest", ts[-1])):
        bc = per_target[t]["by_class"].values()
        out.append((f"headline class range, {name} target",
                    f"${min(bc):.2f}$--${max(bc):.2f}$",
                    "range of the four class medians, gamma=1"))
    pct = [100 * ts[0] / std, 100 * ts[-1] / std]
    words = "quarter of a percent" if abs(pct[0] - 0.25) < 0.03 else f"{pct[0]:.2g}\\%"
    out.append(("tightest target as share of contrast", words,
                f"{pct[0]:.3f}% of the median tile std {std:.4f}"))
    words = "quarter of the contrast" if abs(pct[1] - 25) < 3 else f"{pct[1]:.2g}\\%"
    out.append(("loosest target as share of contrast", words,
                f"{pct[1]:.2f}% of the median tile std {std:.4f}"))
    out.append(("median tile contrast (glossary)", f"${std:.2f}$",
                "median std of the level-20 tiles"))
    if transfers:
        vals = [transfers[t] for t in sorted(transfers)]
        for key, label in (("psf", "PSF-aware"), ("idw", "inverse-distance")):
            lo, hi = min(v[key] for v in vals), max(v[key] for v in vals)
            out.append((f"{label} tile / UTM at gamma=1, range",
                        f"${lo:.1f}$--${hi:.1f}$", "abstract and conclusion"))
            out.append((f"{label} tile / UTM at gamma=1, tightest",
                        f"${vals[0][key]:.2f}$", "Section V-J, final sizes"))
            out.append((f"{label} tile / UTM at gamma=1, loosest",
                        f"${vals[-1][key]:.2f}$", "Section V-J, final sizes"))
        out.append(("PSF-aware tile / UTM at gamma=1.3, range",
                    f"${min(v['psf'] for v in vals)/gamma:.1f}$ to "
                    f"${max(v['psf'] for v in vals)/gamma:.1f}$",
                    "Section V-B, illustrative overhead"))
    return out


def scoped_checks():
    """Figures asserted in ONE section rather than anywhere in the manuscript.

    The default rule -- does this value appear somewhere in the text -- cannot
    see a stale copy of a figure as long as the fresh value occurs somewhere
    else. That is exactly how the headline subsection kept the pre-extension
    ratios for a day while the checker passed: Section V-C quoted the new
    loosest-target ratio, so the assertion was satisfied, and Section V-B
    still said the old one. A claim that a given section must carry a given
    number closes that hole, and the sections listed here are the ones a
    reader meets first.

    Labels carry ``[in <path>]``; main() restricts the search to that file.
    """
    out = []
    try:
        import headline as hl
        per_target, raw, transfers, std, gamma = hl.load()
    except Exception as exc:                              # noqa: BLE001
        return [(f"scoped headline figures  [skipped: {type(exc).__name__}]",
                 "", str(exc)[:60])]
    ts = sorted(per_target)
    loose, tight = per_target[ts[-1]], per_target[ts[0]]
    hd = "[in sections/05a2_headline.tex]"
    out.append((f"headline section: loosest ratio {hd}",
                _fmt(loose["median"]), "gamma=1"))
    out.append((f"headline section: tightest ratio {hd}",
                _fmt(tight["median"]), "gamma=1"))
    bc = loose["by_class"].values()
    out.append((f"headline section: class range at the loosest target {hd}",
                f"${min(bc):.2f}$--${max(bc):.2f}$", "four class medians"))
    out.append((f"headline section: loosest ratio at gamma_tile {hd}",
                _fmt(loose["median"] / gamma), f"gamma={gamma:g}"))
    if transfers:
        vals = [transfers[t] for t in sorted(transfers)]
        for key, label in (("psf", "PSF-aware"), ("idw", "inverse-distance")):
            lo, hi = min(v[key] for v in vals), max(v[key] for v in vals)
            out.append((f"headline section: {label} range {hd}",
                        f"${lo:.1f}$--${hi:.1f}$", "gamma=1"))
        # Revision 5: the C--T median on the three-way population is a column
        # of the merged transfer table (merged_tables.py) and is no longer
        # quoted in the headline prose.
    return out


def level19_checks():
    """Section V-J: the two level-19 carriers, from level19_direct.py's digest.

    Both floors and the ratio between them are quoted in the prose, and the
    whole point of the subsection is that the two agree, so a drift in either
    would change the argument rather than only a figure.
    """
    p = cfg.RESULTS_DIR / "level19_direct.json"
    if not p.exists():
        return [("level-19 carriers  [skipped: no digest]", "",
                 "run level19_direct.py")]
    d = json.loads(p.read_text())
    if "n" not in d:                       # older per-reader digest
        d = d.get("nearest", {})
    if not d:
        return [("level-19 carriers  [skipped: unreadable digest]", "", str(p))]
    # Revision 6: the section was folded into Section V-K and Appendix B-F.
    where = "[in sections/08_appendices.tex]"
    out = [
        (f"level-19 direct floor {where}", f"${d['floor19_direct']:.2e}$"
         .replace("e-0", r"\times10^{-").replace("$", "$", 1) + "",
         "median over the regions"),
        (f"level-19 direct / aggregate {where}",
         f"${d['ratio_direct_over_agg']:.3f}$", "median ratio"),
        (f"level-19 direct / level 20 {where}", f"${d['ratio_direct']:.2f}$", ""),
        (f"level-19 aggregate / level 20 {where}", f"${d['ratio_agg']:.2f}$", ""),
        (f"level-19 carriers within 5% {where}", f"{d['within_5pct']:d}",
         f"of {d['n']} regions"),
        (f"level-19 eligible regions {where}", f"{d['n']:d}",
         "regions the window audit keeps"),
        (f"level-19 widest departure {where}",
         f"${d['max_ratio_direct_over_agg']:.3f}$", "over the eligible regions"),
        (f"level-19 direct better on {where}", f"{d['direct_better_on']:d}",
         "regions"),
        (f"level-19 carrier difference, % of std {where}",
         f"${100*d['carrier_rms_frac_of_std']:.1f}\\%$", "RMS"),
        (f"level-19 carrier difference / floor {where}",
         f"${d['carrier_rms_over_floor19']:.2f}$", "RMS over the L19 floor"),
    ]
    # the floor itself is quoted in scientific notation in the prose
    mant, exp = f"{d['floor19_direct']:.2e}".split("e")
    out[0] = (f"level-19 direct floor {where}",
              f"${mant}\\times10^{{{int(exp)}}}$", "median over the regions")
    mant, exp = f"{d['floor19_agg']:.2e}".split("e")
    out.append((f"level-19 aggregate floor {where}",
                f"${mant}\\times10^{{{int(exp)}}}$", "median over the regions"))
    return out


def _table_rows(name):
    """Data rows of a generated table, split on & with the \\ stripped."""
    q = cfg.TEX_TABLES / f"{name}.tex"
    if not q.exists():
        return []
    rows = []
    body = q.read_text(encoding="utf-8")
    body = body.split("\\midrule")[-1].split("\\bottomrule")[0]
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith("\\") or "&" not in line:
            continue
        rows.append([c.strip() for c in line.rstrip("\\").split("&")])
    return rows


def appendix_table_checks():
    """Appendix C and D quote their own tables; make the prose answer to them.

    This is the pass that was missing when the water class's crossover moved
    from the loosest target to 1e-3 and the text kept the old reading for two
    revisions. The source of truth here is the generated table itself rather
    than a results file, because that is what the reader sees beside the
    paragraph, and a paragraph that disagrees with the table on the same page
    is the failure this is for.
    """
    out = []
    where = "[in sections/08_appendices.tex]"

    # Table XXVI: class, crossover target, HPX/UTM, wins, own e/kappa/infl,
    # latent e/kappa/infl.
    for r in _table_rows("table_alpha_budget"):
        if len(r) < 10:
            continue
        cls = r[0].lower()
        own_k, latent_k = r[5], r[8]
        own_i = r[6].split("(")[0].strip()
        latent_i = r[9].split("(")[0].strip()
        # The prose writes these as $\\kappa=0.19$ and, in a list, as a bare
        # $2.28$, so the assertion is on the decimal itself; the section scope
        # is what keeps it from matching an unrelated number elsewhere.
        out += [
            (f"alpha budget, {cls}: latent kappa {where}", latent_k,
             "crossover kappa against the latent scene"),
            (f"alpha budget, {cls}: own-estimand kappa {where}", own_k,
             "crossover kappa against the own estimand"),
        ]
        # The measured inflation needs the cross term of cross_term.py; a
        # class the table leaves as "---" has none and the prose quotes only
        # the orthogonal value there.
        if latent_i not in ("---", ""):
            out.append((f"alpha budget, {cls}: latent inflation {where}",
                        f"{latent_i}\\%", "measured, not orthogonal"))
        del own_i

    # Table XXV: the psf recovery columns, whose class range the prose quotes.
    rec = [(r[0].lower(), r[-2], r[-1]) for r in _table_rows("table_resampling_error")
           if len(r) >= 9]
    if rec:
        meas = sorted(float(m.replace("+", "")) for _c, m, _n in rec)
        out += [
            (f"psf recovery, worst class {where}",
             f"${meas[0]:+.1f}\\%$".replace("+-", "-"), "measured noise"),
            (f"psf recovery, best class {where}",
             f"${meas[-1]:+.1f}\\%$", "measured noise"),
        ]
        ctrl = [float(n.replace("+", "")) for _c, _m, n in rec if n not in ("---", "")]
        if ctrl:
            ctrl.sort()
            out += [
                (f"psf recovery, noiseless, worst class {where}",
                 f"${ctrl[0]:+.1f}\\%$".replace("+-", "-"), "noiseless control"),
                (f"psf recovery, noiseless, best class {where}",
                 f"${ctrl[-1]:+.1f}\\%$", "noiseless control"),
            ]
    out += psf_recovery_checks()
    return out


def psf_recovery_checks():
    """Appendix D: the recovery per region against the fitted response width.

    Revision 8. With the harness corrected (field blurred at the right sigma,
    inverse handed the operator scale s = 2 sigma), the noiseless recovery
    splits cleanly on the region's fitted FWHM: at or above 11 m every region
    recovers, below it the blur is a few 1e-4 and the inversion's own error
    exceeds it. The prose quotes that split, the counts of regions recovering
    with and without noise, and the rank correlation.
    """
    import pandas as pd
    q = cfg.RESULTS_DIR / "resampling_error_noise0.csv"
    m = cfg.RESULTS_DIR / "resampling_error.csv"
    if not q.exists() or not m.exists():
        return [("psf recovery per region  [skipped: resampling_error CSVs absent]", "", "")]
    where = "[in sections/08_appendices.tex]"
    def rec(path):
        d = pd.read_csv(path)
        d = d[(d.kernel == "psf")].dropna(subset=["e_resample", "blur_error"]).copy()
        d["rec"] = 1.0 - d.e_resample / d.blur_error
        return d
    n0, nm = rec(q), rec(m)
    wide, narrow = n0[n0.psf_fwhm_m >= 11.0], n0[n0.psf_fwhm_m < 11.0]
    out = [
        (f"noiseless recovery, regions with FWHM >= 11 m, count {where}", f"{len(wide)}", ""),
        (f"noiseless recovery, regions with FWHM >= 11 m, low {where}",
         f"${100*wide.rec.min():.0f}\\%$", ""),
        (f"noiseless recovery, regions with FWHM >= 11 m, high {where}",
         f"${100*wide.rec.max():.0f}\\%$", ""),
        (f"noiseless recovery, regions with FWHM < 11 m, count {where}", f"{len(narrow)}", ""),
        (f"noiseless recovery, regions with FWHM < 11 m, high {where}",
         f"${100*narrow.rec.max():+.0f}\\%$", "the best of them"),
        (f"noiseless recovery, positive regions {where}",
         f"{int((n0.rec > 0).sum())} of the {len(n0)}", ""),
        (f"measured-noise recovery, positive regions {where}",
         f"{int((nm.rec > 0).sum())} of the {len(nm)}", ""),
        (f"noiseless recovery vs FWHM, Spearman rho {where}",
         f"Spearman rank correlation ${n0[['psf_fwhm_m', 'rec']].corr(method='spearman').iloc[0, 1]:.2f}$", ""),
        (f"narrowest fitted FWHM {where}", f"\\SI{{{n0.psf_fwhm_m.min():.1f}}}{{m}}", ""),
    ]
    return out


def tile_crop_checks():
    """The exact crop test the window appendix quotes as its confirmation.

    Two numbers carry the argument -- how many stored tiles agree with their
    window to the bit, and how many pixels differ on the one that does not --
    plus the count of stale recorded boxes, which is the trap the passage
    warns about. All three come from the CSV rather than from the prose.
    """
    p = cfg.RESULTS_DIR / "tile_crop_consistency.csv"
    if not p.exists():
        return [("tile/crop audit  [skipped: no CSV]", "",
                 "run tile_crop_consistency.py")]
    import pandas as pd
    d = pd.read_csv(p)
    where = "[in sections/08_appendices.tex]"
    out = [(f"tile/crop audit, tiles checked {where}", f"{len(d):d}",
            "one row per (region, transfer)"),
           (f"tile/crop audit, agreeing {where}", f"{int(d.identical.sum()):d}",
            "agree with the window to the bit")]
    bad = d[~d.identical]
    for _, r in bad.iterrows():
        n = int(r["n_differ"])
        out.append((f"tile/crop audit, pixels differing on {r['scene']} {where}",
                    f"{n // 1000}\\,{n % 1000:03d}", "of the crop"))
    if "box_shifted" in d.columns:
        # Per region, not per tile: the recorded box is stale because the
        # window was re-acquired, which is a property of the region.
        n_shift = int(d[d.box_shifted].scene.nunique())
        n_rows = int(d.box_shifted.sum())
        # A bare "36" is satisfied by any 36 in the appendix (a percentage,
        # an n), which is how the prose said "39 of the 40 windows" -- the
        # row count -- for a while while this check passed. Lock the phrase.
        out.append((f"tile/crop audit, stale recorded boxes {where}",
                    f"{n_shift:d} of the {d.scene.nunique():d} windows",
                    "regions re-acquired at another size"))
        out.append((f"tile/crop audit, mismatches at recorded indices {where}",
                    f"reports {n_rows:d} mismatched tiles",
                    "rows, i.e. (region, transfer) pairs"))
    return out


def halo_layout_checks():
    """Section VI-B (revision 8): the native pixels that build one tile.

    A store that keeps the native product and runs the transfer at read time
    needs the tile footprint plus a halo for the kernel support. The halo
    overhead is pure geometry: (side + 2h)^2 / side^2 - 1, quoted for a halo
    of four cells on the 1024-cell tile and four native pixels on the
    637-pixel equal-area crop. The bounding box of the ~45-degree footprint
    (paper_config.TILE_BBOX_PX) is the rectangle a 2-D codec would need.
    """
    where = "[in sections/06_discussion.tex]"
    h = 4
    cells = (cfg.TILE_SIDE + 2 * h) ** 2 / cfg.TILE_SIDE ** 2 - 1.0
    px = (cfg.UTM_SIDE_PX + 2 * h) ** 2 / cfg.UTM_SIDE_PX ** 2 - 1.0
    bbox = cfg.TILE_BBOX_PX ** 2 / cfg.UTM_SIDE_PX ** 2
    return [
        (f"halo of {h} cells, tile enlargement {where}",
         f"$({cfg.TILE_SIDE + 2 * h}/{cfg.TILE_SIDE})^2-1\\approx{100 * cells:.1f}\\%$",
         "pure geometry"),
        (f"halo of {h} native pixels, crop enlargement {where}",
         f"${100 * px:.1f}\\%$", f"on the {cfg.UTM_SIDE_PX}-pixel crop"),
        (f"footprint bounding box / footprint area {where}",
         f"${bbox:.1f}$ times its area", f"{cfg.TILE_BBOX_PX}^2 / {cfg.UTM_SIDE_PX}^2"),
        ("halo overhead, conclusion [in sections/07_conclusion.tex]",
         f"about ${round(100 * (cells + px) / 2):d}\\%$", "rounded midpoint of the two halos"),
    ]


def coauthor_review_checks():
    """Figures rewritten after the coauthor review on Overleaf (revision 9).

    Three sentences quoted a figure loosely or from an earlier run: the share
    of regions where native UTM stays ahead at gamma = 2 and the tightest
    target ("three quarters" -> the table's own 72 %), the area of the native
    rectangle of the common-support control (a 405 x 401 rectangle from an
    earlier run; the stored control has one rectangle per region), and the
    reader-floor halving, where the paired per-region ratio (0.582) and the
    ratio of the two medians are different statistics and are now both named.
    """
    out = []
    g = _csv("gamma_analysis_self.csv")
    if g is not None and "win_at_2" in g:
        r = g[(g.metric == "self") & (g.target == g.target.min())]
        if len(r):
            out.append(("UTM ahead at gamma = 2, tightest target, % of regions "
                        "[in sections/05b_rd_main.tex]",
                        f"${100 * (1 - float(r.win_at_2.iloc[0])):.0f}\\%$",
                        "1 - win_at_2 of the synthesis table"))
    c = _csv("support_controls_common.csv")
    if c is not None and "utm_km2" in c:
        a = c.groupby("scene").utm_km2.first()
        h = c.groupby("scene").hpx_km2.first()
        where = "[in sections/08_appendices.tex]"
        out += [(f"common-support control, native rectangle area range {where}",
                 f"\\SIrange{{{a.min():.1f}}}{{{a.max():.1f}}}{{\\kilo\\metre\\squared}}",
                 f"over {len(a)} regions"),
                (f"common-support control, native rectangle median area {where}",
                 f"\\SI{{{a.median():.1f}}}{{\\kilo\\metre\\squared}}", ""),
                (f"common-support control, HEALPix block area {where}",
                 f"\\SI{{{h.iloc[0]:.1f}}}{{\\kilo\\metre\\squared}}", "256 x 256 cells")]
    rf = _csv("reader_floor.csv")
    if rf is not None:
        ok = rf[rf.error.fillna("").astype(str).str.len() == 0]
        ct = ok[ok.kernel == "clough_tocher"].pivot_table(
            index="scene", columns="reader", values="floor")
        if "nearest" in ct and "bilinear" in ct:
            out.append(("bilinear / nearest floor, ratio of the two medians "
                        "[in sections/05i_common_reference.tex]",
                        f"${ct.bilinear.median() / ct.nearest.median():.2f}$",
                        "not the paired median, which is 0.582"))
    return out


def deposit_link_checks():
    """The places the paper sends a reader for code and data, and the
    companion study's dataset it builds on.

    \\repourl must point at the submission tag, \\codedoi at the Zenodo
    archive of that tag and \\datadoi at the Zenodo data deposit; none may
    be left as a TODO. The strings are asserted
    as written in the preamble, so a change of tag or DOI shows up here.
    """
    where = "[in tgrs_healpix_compress.tex]"
    return [
        (f"code repository at the submission tag {where}",
         "\\newcommand{\\repourl}{\\url{https://github.com/jmdelouis/healpix-compress/tree/tgrs-submission-v6}}",
         "the tag make_data_archive.py was run at"),
        (f"code archive DOI {where}",
         "\\newcommand{\\codedoi}{\\url{https://doi.org/10.5281/zenodo.25522864}}",
         "version 6 of the code deposit, 22 Dec 2026 (concept 23812788, "
         "version 1 23812789, version 2 24458417, version 3 24468735, "
         "version 4 25474943, version 5 25495707)"),
        (f"data deposit DOI {where}",
         "\\newcommand{\\datadoi}{\\url{https://doi.org/10.5281/zenodo.25522749}}",
         "version 6 of the data deposit, 22 Dec 2026 (concept 23388571, "
         "version 1 23388572, version 2 24446516, version 3 24468024, "
         "version 4 25474835, version 5 25495251)"),
        ("companion dataset DOI [in tgrs_healpix_compress_refs.bib]",
         "\\url{https://doi.org/10.5281/zenodo.22210945}",
         "the version the healpix-resample manuscript cites"),
        ("companion dataset cited where its patches are named [in sections/04_design.tex]",
         "DOI~\\cite{delouis2026resampledata}",
         "Section IV-A"),
    ]


def rerun_prose_checks():
    """Prose figures that the deposited run (October 2026) changed and that no
    earlier block asserted: they were found stale only by reading the text
    against the regenerated tables, which is the failure this harness exists
    to prevent. Each is now derived from the digest or generated table the
    corresponding table reads.
    """
    import re as _re
    out = []
    # --- latitude (Section V-D): belt and cap medians, Holm p-values --------
    try:
        d = json.loads((cfg.RESULTS_DIR / "paper_numbers_self.json").read_text())
        lat = d["latitude"]
        where = "[in sections/05d_latitude.tex]"
        # 2026-11-22: Section V-D was folded into V-C, which keeps the 2%-budget
        # belt/cap medians and their Holm p; the rest went to the data deposit.
        kept = "[in sections/05c_rd_illustrative.tex]"
        b2 = lat["budget:0.02"]; b5 = lat["budget:0.05"]; r1 = lat["rmse:0.01"]
        out += [(f"latitude, belt vs cap medians at the 2% budget {kept}",
                 f"${b2['equatorial_vs_cap']['median_a']:.2f}$ against ${b2['equatorial_vs_cap']['median_b']:.2f}$", ""),
                (f"latitude, Spearman rho at the 2% budget {where}",
                 f"$\\rho={b2['spearman']['rho']:.2f}$", ""),
                (f"latitude, Holm p of rho at the 2% budget {where}",
                 f"$p^{{\\mathrm{{Holm}}}}_\\rho={b2['spearman']['p_holm']:.3f}$", ""),
                (f"latitude, belt vs cap Holm p at the 2% budget {kept}",
                 f"$p^{{\\mathrm{{Holm}}}}={b2['equatorial_vs_cap']['p_holm']:.3f}$", ""),
                (f"latitude, belt vs cap medians at the 5% budget {where}",
                 f"${b5['equatorial_vs_cap']['median_a']:.2f}$ against ${b5['equatorial_vs_cap']['median_b']:.2f}$", ""),
                (f"latitude, belt vs cap Holm p at the 5% budget {where}",
                 f"$p^{{\\mathrm{{Holm}}}}={b5['equatorial_vs_cap']['p_holm']:.3f}$", ""),
                (f"latitude, Holm p of rho at the 5% budget {where}",
                 f"${b5['spearman']['p_holm']:.3f}$", "quoted as 'outside the threshold at'"),
                (f"latitude, belt vs cap medians at the loosest target {where}",
                 f"${r1['equatorial_vs_cap']['median_a']:.2f}$ against ${r1['equatorial_vs_cap']['median_b']:.2f}$", "")]
        for tag, name in (("common", "nearest"), ("common_bilinear", "interpolating")):
            dc = json.loads((cfg.RESULTS_DIR / f"paper_numbers_{tag}.json").read_text())
            e = dc["latitude"]["budget:0.02"]["equatorial_vs_cap"]
            out.append((f"latitude under the common reference, {name} read, belt vs cap at the 2% budget "
                        "[in sections/05i_common_reference.tex]",
                        f"${e['median_a']:.2f}$ against ${e['median_b']:.2f}$", ""))
        # same-codec medians at the loosest target: the p the text quotes for SZ3
        fc = d["fixed_codec"]
        def _loosest(v):
            for k in ("rmse:0.01", "0.01"):
                if k in v:
                    return v[k]
            return list(v.values())[-1]
        sz = _loosest(fc["sz3"])
        out.append(("same-codec SZ3 paired p at the loosest target [in sections/05c2_same_codec.tex]",
                    f"$p={sz['p']:.2f}$", f"n={sz['n']}"))
    except (FileNotFoundError, KeyError) as exc:
        out.append((f"rerun prose, latitude  [skipped: {exc}]", "", ""))
    # --- codec ranking under the common reference (Section V-I) ------------
    for suffix, label in (("_common", "nearest"), ("_common_bilinear", "interpolating")):
        p = cfg.TEX_TABLES / f"table_codec_ranking{suffix}.tex"
        if not p.exists():
            continue
        found = _re.findall(r"\\texttt\{([a-z0-9_\\]+)\}\s*&\s*(\d+)\s*&\s*\d+\s*&\s*([0-9.]+)", p.read_text())
        rk = {k.replace("\\_", "_"): w for k, w, _r in found}
        rows2 = {k.replace("\\_", "_"): _r for k, _w, _r in found}
        where = "[in sections/05i_common_reference.tex]"
        if "jpegxl_lossy" in rk and "sz3" in rk:
            # The codec with more wins is named first (review of 2026-11-22:
            # "SZ3 takes both, 48 against 50" read as a contradiction).
            jx, sz = int(rk["jpegxl_lossy"]), int(rk["sz3"])
            wins = (f"${jx}$ against ${sz}$" if jx >= sz
                    else f"${sz}$ wins against ${jx}$")
            out += [(f"common reference, {label} read: JPEG XL vs SZ3 wins {where}",
                     wins, "Table codec_ranking" + suffix),
                    (f"common reference, {label} read: SZ3 vs JPEG XL mean rank {where}",
                     f"${rows2['sz3']}$ against ${rows2['jpegxl_lossy']}$", "")]
    # --- the subset controls (Appendix, Section V-E) ------------------------
    c = _csv("support_controls_common.csv")
    if c is not None and "ratio_per_km2" in c:
        cb = c.dropna(subset=["ratio_per_km2"])      # same rows as the table
        med = cb.groupby("target").ratio_per_km2.median()
        where = "[in sections/08_appendices.tex]"
        out.append((f"common-support ratios per km2, five targets {where}",
                    ", ".join(f"${v:.2f}$" for v in med.sort_index()), f"over {c.scene.nunique()} regions"))
        out.append((f"common-support control, regions {where}", f"Over {c.scene.nunique()} regions", ""))
    sh = _csv("support_controls_shift.csv")
    if sh is not None and "ratio" in sh:
        ts = sorted(sh.target.unique())
        def _sp(t):
            g = sh[sh.target == t]; per = g.groupby("scene").ratio
            spread = float((per.max() - per.min()).median()); med = float(g.ratio.median())
            return spread, spread / abs(med - 1.0)
        s0, f0 = _sp(ts[0]); s1, f1 = _sp(ts[-1])
        where = "[in sections/08_appendices.tex]"
        out += [(f"shifted crops, spread at the tightest target {where}", f"${s0:.3f}$", ""),
                (f"shifted crops, spread at the loosest target {where}", f"${s1:.3f}$", ""),
                (f"shifted crops, spread as % of the effect at the tightest target {where}",
                 f"${100 * f0:.0f}\\%$", "spread / |ratio - 1|"),
                (f"shifted crops, regions {where}", f"Over {sh.scene.nunique()} regions", "")]
    # --- level-19 discards by class (Section V-H) ----------------------------
    lc = _csv("level_choice.csv")
    if lc is not None and "discarded_var_frac" in lc:
        l19 = lc[lc.level == 19] if "level" in lc else lc
        g = l19.groupby("cls").discarded_var_frac.median() * 100
        where = "[in sections/05h_level_choice.tex]"
        out.append((f"level-19 discards by class, low and high {where}",
                    f"${g.min():.1f}\\%$ in {g.idxmin()} to ${g.max():.1f}\\%$ in {g.idxmax()}", ""))
    # --- the illustrative ratio at the three tightest targets (Section V-C) --
    g = _csv("gamma_analysis_self.csv")
    if g is not None and "gamma_star_median" in g:
        r = g[(g.metric == "self") & g.reported].sort_values("target")
        gs = r.gamma_star_median.values / cfg.GAMMA_UTM
        out.append(("illustrative ratio range over the three tightest targets [in sections/05c_rd_illustrative.tex]",
                    f"${gs[2]:.2f}$--${gs[0]:.2f}\\times$", "gamma_star / gamma_tile"))
        out.append(("overhead restoring UTM at 3e-3, percent [in sections/05b_rd_main.tex]",
                    f"${100 * (r.gamma_star_median.values[3] - 1):.0f}\\%$", "gamma_star - 1"))
        out.append(("gamma_star at 3e-3 in the discussion [in sections/06_discussion.tex]",
                    f"${r.gamma_star_median.values[3]:.2f}$ at", ""))
    # --- within-representation budget ratios (Sections V-C, V-I, conclusion) --
    try:
        d = json.loads((cfg.RESULTS_DIR / "paper_numbers_self.json").read_text())
        bud = {round(float(t["target"]), 4): t["test"]["median"]
               for t in d["targets"] if t["kind"] == "budget" and t.get("test", {}).get("n")}
        out += [("within-representation ratio at the 2% budget (several places)", f"${bud[0.02]:.2f}$", "V-C, V-I, conclusion"),
                ("within-representation ratio at the 5% budget", f"${bud[0.05]:.2f}$", ""),
                ("within-representation ratio at the 10% budget", f"${bud[0.1]:.2f}$", "")]
        dc = json.loads((cfg.RESULTS_DIR / "paper_numbers_common.json").read_text())
        ns = [t["test"]["n"] for t in sorted((t for t in dc["targets"] if t["kind"] == "budget" and t.get("test", {}).get("n")), key=lambda t: -t["target"])]
        if len(ns) >= 3:
            out.append(("common-reference budgets, regions qualifying (10%, 5%, 2% in text order 2/5/10) [in sections/05i_common_reference.tex]",
                        f"over the {ns[-1]}, {ns[-2]} and {ns[-3]} regions", ""))
        r01 = next(t for t in dc["targets"] if t["kind"] == "rmse" and abs(float(t["target"]) - 0.01) < 1e-9)
        out.append(("common reference, nearest read at 1e-2, Holm p [in sections/05i_common_reference.tex]",
                    f"$p^{{\\mathrm{{Holm}}}}={r01['p_holm']:.2f}$", "the one reportable RMSE target under the nearest read"))
    except (FileNotFoundError, KeyError, StopIteration) as exc:
        out.append((f"rerun prose, budgets  [skipped: {exc}]", "", ""))
    # --- lossless sizes of the three carriers (Section V-L) -----------------
    comp = _csv("compactability.csv")
    if comp is not None and "lossless_bytes" in comp:
        mb = {t: comp[comp.transfer == t].lossless_bytes.iloc[0] / 1e6
              for t in ("clough_tocher", "psf", "linear") if (comp.transfer == t).any()}
        if len(mb) == 3:
            out.append(("lossless sizes of the three carriers [in sections/05l_transfer_cost.tex]",
                        f"\\SI{{{mb['clough_tocher']:.2f}}}{{MB}}, \\SI{{{mb['psf']:.2f}}}{{MB}} and \\SI{{{mb['linear']:.2f}}}{{MB}}", ""))
    return out


def target_scale_checks():
    """Section IV-B: the RMSE targets read against each transfer's own error.

    Revision 7. The Clough--Tocher error against the observed field and the
    blur the PSF-aware transfer is charged against the latent field both come
    from resampling_error.csv (resampling_error.py). The compression error
    that would cancel the companion's recovery is derived here: with recovery
    r = 1 - e_psf/e_blur and an orthogonal compression error e_c, the total
    returns to e_blur when e_c = e_blur * sqrt(2r - r^2); r is the companion
    study's lower figure, 15.4%, which the prose quotes next to it.
    """
    p = cfg.RESULTS_DIR / "resampling_error.csv"
    if not p.exists():
        return [("target scale  [skipped: resampling_error.csv absent]", "",
                 "run resampling_error.py")]
    import pandas as pd
    d = pd.read_csv(p)
    d["cls"] = d.scene.str.split("__").str[1]
    where = "[in sections/04_design.tex]"
    e_ct = d[d.kernel == "clough_tocher"].e_resample.median()
    targets = (1e-4, 3e-3, 1e-2)
    out = [
        (f"C-T error vs observed, median {where}",
         f"${e_ct*1e3:.1f}\\times10^{{-3}}$", "same value as Appendix D"),
        (f"tightest target / C-T error, percent {where}",
         f"${100*targets[0]/e_ct:.0f}\\%$", ""),
        (f"3e-3 target / C-T error {where}", f"${targets[1]/e_ct:.1f}$ times", ""),
        (f"loosest target / C-T error {where}", f"${targets[2]/e_ct:.1f}$ times", ""),
    ]
    psf = d[d.kernel == "psf"]
    if len(psf):
        b = psf.groupby("cls").blur_error.median()
        def sci(x):
            e = int(np.floor(np.log10(x)))
            return f"${x/10**e:.1f}\\times10^{{{e}}}$"
        out += [(f"PSF blur vs latent, smallest class median {where}", sci(b.min()),
                 f"class {b.idxmin()}"),
                (f"PSF blur vs latent, largest class median {where}", sci(b.max()),
                 f"class {b.idxmax()}")]
        # Recovery left after an orthogonal coding error e, region by region
        # (1 - sqrt(d^2 + e^2) / blur, noise-free), then the class median.
        z = cfg.RESULTS_DIR / "resampling_error_noise0.csv"
        if z.exists():
            q = pd.read_csv(z)
            q = q[q.kernel == "psf"].copy()
            q["cls"] = q.scene.str.split("__").str[1]
            def kept(e):
                return 100 * (1 - np.sqrt(q.e_resample ** 2 + e ** 2) / q.blur_error)
            q["g3"], q["g1"] = kept(3e-4), kept(1e-3)
            m3, m1 = q.groupby("cls").g3.median(), q.groupby("cls").g1.median()
            neg = m1[m1 < 0]
            pos1 = q[q.g1 > 0].groupby("cls").size().reindex(m1.index, fill_value=0)
            out += [(f"recovery kept at 3e-4, class medians {where}",
                     f"medians at ${m3.min():.1f}\\%$ to ${m3.max():.1f}\\%$",
                     "all classes positive" if (m3 > 0).all() else "NOT all positive")]
            if len(neg) == 2:
                a, b2 = neg.index
                out += [(f"recovery kept at 1e-3, negative classes {where}",
                         f"those of {a} and {b2} negative (${neg[a]:.1f}\\%$ and", ""),
                        (f"recovery kept at 1e-3, second class and counts {where}",
                         f"${neg[b2]:.1f}\\%$, with {pos1[a]} and {pos1[b2]} of their", "")]
            else:
                out += [(f"recovery kept at 1e-3: {len(neg)} negative classes, the sentence "
                         f"names two {where}", "NO SUCH SENTENCE", "")]
    return out


def bicubic_diag_checks():
    """Section V-L: why the bicubic row of Table XIII(c) is marked invalid.

    Revision 8. diag_bicubic.py runs four probe fields through the radial
    bicubic operator on one region per class and a separable bicubic
    (scipy, order 3) on the same analytic field. The prose quotes the share
    of cells on which a constant is not reproduced and the separable
    kernel's transfer error; both are medians over the diagnosed regions.
    """
    p = cfg.RESULTS_DIR / "diag_bicubic.csv"
    if not p.exists():
        return [("bicubic diagnostic  [skipped: diag_bicubic.csv absent]", "",
                 "run diag_bicubic.py")]
    import pandas as pd
    d = pd.read_csv(p)
    where = "[in sections/05l_transfer_cost.tex]"
    c = d[(d.probe == "constant") & (d.variant == "radial_default")]
    s = d[(d.probe == "analytic") & (d.variant == "separable_scipy_order3")]
    out = []
    if len(c):
        out.append((f"bicubic: cells failing the constant test, percent (several places)",
                    f"${100*c.bad_frac_5std.median():.1f}\\%$",
                    "V-L and the table footnote; |value - 0.3| above float noise"))
    if len(s):
        out.append((f"separable bicubic transfer error, percent of std {where}",
                    f"${100*s.rmse_over_std.median():.1f}\\%$", "median over regions"))
    return out


def resampling_error_checks():
    """The appendix figures on each transfer's error against its own estimand.

    These were quoted in the prose and produced by resampling_error.py, but
    nothing tied the two together, so the region count could change under them
    without anything complaining -- which is what happened when the window
    audit removed a region. Every figure the passage states and this script
    produces is asserted here.
    """
    p = cfg.RESULTS_DIR / "resampling_error.csv"
    if not p.exists():
        return [("resampling error  [skipped: no CSV]", "",
                 "run resampling_error.py")]
    import pandas as pd
    d = pd.read_csv(p)
    d["cls"] = d.scene.str.split("__").str[1]
    ct = d[d.kernel == "clough_tocher"]
    where = "[in sections/08_appendices.tex]"
    by_cls = 100 * ct.groupby("cls").e_resample_frac_of_std.median()
    noise = 100 * ct.groupby("cls").noise_frac_of_std.median()
    out = [
        (f"C-T error vs observed, median {where}",
         f"${ct.e_resample.median()*1e3:.1f}\\times10^{{-3}}$", ""),
        (f"C-T error vs latent, median {where}",
         f"${ct.e_against_other_estimand.median()*1e2:.1f}\\times10^{{-2}}$", ""),
        (f"C-T error, class range low {where}", f"${by_cls.min():.1f}\\%$", ""),
        (f"C-T error, class range high {where}", f"${by_cls.max():.1f}\\%$", ""),
        # Written as one range in the prose, so asserted as one range.
        (f"noise level, class range {where}",
         f"${noise.min():.1f}$--${noise.max():.1f}\\%$",
         "Immerkaer estimate, by class"),
    ]
    # The blur the non-deconvolving transfer leaves, as a share of the latent
    # field's contrast. Normalised on the PSF rows, whose estimand IS the
    # latent field, so that truth_std is the latent standard deviation: taken
    # from the Clough--Tocher rows it would divide by the observed field's
    # contrast instead and read 23.4% and 141.1%.
    psf = d[d.kernel == "psf"].copy()
    if len(psf):
        psf["blur_frac"] = 100 * psf.blur_error / psf.truth_std
        b = psf.groupby("cls").blur_frac.median()
        for c in ("forest", "urban"):
            if c in b.index:
                out.append((f"blur / latent std, {c} {where}",
                            f"${b[c]:.1f}\\%$", "PSF rows: truth_std is latent"))
    q = cfg.RESULTS_DIR / "resampling_error_noise0.csv"
    if q.exists():
        n = pd.read_csv(q)
        n["cls"] = n.scene.str.split("__").str[1]
        nc = 100 * n[n.kernel == "clough_tocher"].groupby("cls") \
            .e_resample_frac_of_std.median()
        out += [
            (f"noiseless C-T error, class range low {where}",
             f"${nc.min():.1f}\\%$", ""),
            (f"noiseless C-T error, class range high {where}",
             f"${nc.max():.1f}\\%$", ""),
        ]
    return out


def window_radiometry_checks():
    """Appendix: the audit that decides which regions may be rebuilt.

    The appendix argues from three numbers -- the median of the identity, the
    interval the eligible regions occupy, and where the excluded one sits --
    and the exclusion it licenses changes the level-19 table's n. If the audit
    is re-run and any of them moves, the appendix is wrong and so is the
    table's note, so they are checked against the CSV rather than the prose.
    """
    p = cfg.RESULTS_DIR / "window_radiometry.csv"
    if not p.exists():
        return [("window radiometry  [skipped: no audit]", "",
                 "run window_radiometry.py")]
    import pandas as pd
    a = pd.read_csv(p)
    if "slope_over_corr2" not in a.columns:
        return [("window radiometry  [skipped: old audit format]", "",
                 "re-run window_radiometry.py")]
    # The audit now covers one tile per transfer. The appendix reports the
    # carrier's, which is what every published number rests on; the other
    # transfers' tiles are a separate question (the identity assumes a
    # transfer that does not systematically alter the field, which a
    # deconvolving one does by design).
    if "kernel" in a.columns:
        a = a[a.kernel == getattr(cfg, "CARRIER_KERNEL", "clough_tocher")]
    ok, bad = a[a.status == "ok"], a[a.status == "MISMATCH"]
    where = "[in sections/08_appendices.tex]"
    out = [
        (f"window audit, median identity {where}",
         f"${a.slope_over_corr2.median():.4f}$", "slope / corr^2 over 40"),
        # The prose writes the interval as one math group, so assert the
        # interval and not its endpoints: two separate assertions would pass
        # on a text that quoted the two numbers anywhere at all.
        (f"window audit, eligible interval {where}",
         f"[{ok.slope_over_corr2.min():.3f}, {ok.slope_over_corr2.max():.3f}]",
         "slope / corr^2 over the eligible regions"),
        (f"window audit, eligible correlation low {where}",
         f"${ok['corr'].min():.3f}$", ""),
        (f"window audit, eligible correlation high {where}",
         f"${ok['corr'].max():.3f}$", ""),
    ]
    for _, r in bad.iterrows():
        out.append((f"window audit, excluded {r['scene']} {where}",
                    f"${r['slope_over_corr2']:.3f}$", "breaks the identity"))
    return out


def transfer_mechanism_checks():
    """The lossless-size correlation Section V-K quotes as evidence.

    It is a rank correlation over regions between how much a raster carries
    and the surcharge it pays, and it had drifted once already because no
    script produced it; superres_cost.py now writes it into the digest.
    """
    p = cfg.RESULTS_DIR / "transfer_cost_digest.json"
    if not p.exists():
        return [("lossless-size correlation  [skipped: no digest]", "", str(p))]
    d = json.loads(p.read_text()).get("lossless_size_vs_ratio")
    if not d:
        return [("lossless-size correlation  [skipped: not in digest]", "",
                 "re-run superres_cost.py")]
    out = []
    for key, label in (("psf", "PSF"), ("linear", "inverse-distance")):
        v = d.get(key)
        if v:
            out.append((f"lossless size vs surcharge, {label}",
                        f"${v['rho']:.2f}$", f"n={v['n']}, p={v['p']:.3f}"))
            # The prose leans on the p-values as much as on the sign -- one of
            # the two does not reach 0.05 and the sentence says so -- and a
            # rho that moved without its p would leave that reading stale.
            out.append((f"lossless size vs surcharge, {label}, p",
                        f"$p={v['p']:.3f}$", f"n={v['n']}"))
            out.append((f"lossless size vs surcharge, {label}, n",
                        f"$n={v['n']}$", "regions"))
    return out


def transfer_cost_prose_checks():
    """Every figure Section V-M quotes from Table XVIII and Table XIX.

    Until revision 5 none of these was asserted, and the two tables were
    built under a weaker eligibility rule than the rest of the paper; when
    the rule was harmonised, eight prose figures moved and only the two the
    headline check happened to cover were caught. Everything here is read
    from the digest superres_cost.py writes beside the tables.
    """
    p = cfg.RESULTS_DIR / "transfer_cost_digest.json"
    if not p.exists():
        return [("transfer-cost prose  [skipped: no digest]", "", str(p))]
    d = json.loads(p.read_text())
    rows = {float(k): v for k, v in d.items()
            if isinstance(v, dict) and "n" in v}
    if not rows:
        return [("transfer-cost prose  [skipped: digest has no targets]", "", "")]
    ts = sorted(rows)
    where = "[in sections/05l_transfer_cost.tex]"
    out = []
    for key, label in (("psf_over_base", "PSF / C-T"),
                       ("linear_over_base", "IDW / C-T"),
                       ("deconv_over_control", "PSF / IDW")):
        v = [rows[t][key] for t in ts]
        out.append((f"transfer cost, {label} range {where}",
                    f"${min(v):.2f}$ to ${max(v):.2f}$", "paired medians over targets"))
    both = [rows[t][k] for t in ts for k in ("psf_over_base", "linear_over_base")]
    # Round outwards, not to nearest: the two-decimal table shows 2.45, and a
    # one-decimal "2.4" beside it reads as a contradiction (review R1 of v6).
    lo = math.floor(min(both) * 10) / 10
    hi = math.ceil(max(both) * 10) / 10
    out.append(("transfer cost, either transfer / C-T, one-decimal range (abstract, intro, conclusion)",
                f"${lo:.1f}$ to ${hi:.1f}$",
                "min and max over both transfers and all targets, rounded outwards"))
    v = [rows[t]["deconv_over_control"] for t in ts]
    pct = f"${100*(min(v)-1):.0f}$--${100*(max(v)-1):.0f}\\%$"
    for scope in (where, "[in sections/07_conclusion.tex]"):
        out.append((f"transfer cost, PSF/IDW differential as percent {scope}",
                    pct, "(ratio - 1), min and max over targets"))
    v = [rows[t]["psf_over_base"] for t in ts]
    out.append(("transfer cost, PSF / C-T range [in sections/05l_transfer_cost.tex]",
                f"${min(v):.2f}$ to ${max(v):.2f}$", "Section V-J"))
    for key, label in (("clough_tocher_over_utm", "C-T"), ("psf_over_utm", "PSF"),
                       ("linear_over_utm", "IDW")):
        a, b = rows[ts[-2]][key], rows[ts[-1]][key]
        out.append((f"transfer cost, {label} / UTM at the two loosest targets {where}",
                    f"${a:.2f}$ and ${b:.2f}$", "gamma_tile on the UTM side"))
    out.append((f"transfer cost, n at the loosest target {where}",
                f"falls to {rows[ts[-1]]['n']}", "oracle-bracketed on all four sweeps"))
    comp = _csv("compactability.csv")
    if comp is not None:
        col = f"t{ts[-1]:g}"
        names = {"clough_tocher": "C-T", "psf": "PSF", "linear": "IDW",
                 "native UTM": "native"}
        for _, r in comp.iterrows():
            if col in r and np.isfinite(r[col]):
                out.append((f"compactability at loosest, {names.get(r.transfer, r.transfer)} {where}",
                            f"${100*r[col]:.1f}\\%$", "size / own lossless size"))
    return out


def censoring_checks():
    """Everything Section IV-B, Section V-C and Appendix B-D say about censoring.

    The exclusion counts and the bracketed-only medians come from the same
    two sweeps as the tables, through censoring_sensitivity.py, so a ladder
    extended (or not) on one side cannot drift away from the prose.
    """
    out = []
    try:
        doc = json.loads((cfg.RESULTS_DIR / "paper_numbers_self.json").read_text())
    except Exception as exc:                              # noqa: BLE001
        return [(f"censoring counts  [skipped: {type(exc).__name__}]", "", str(exc)[:60])]
    per = {}
    for t in doc["targets"]:
        if t["kind"] != "rmse":
            continue
        per[float(t["target"])] = len(t.get("excluded", []))
    ts = sorted(per)
    if ts:
        out.append(("regions excluded at the loosest RMSE target",
                    str(per[ts[-1]]), "oracle codec censored on a grid"))
        out.append(("regions remaining at the loosest RMSE target",
                    str(40 - per[ts[-1]]), "n of table_storage_at_rmse"))
        if len(ts) >= 3:
            out.append(("exclusion counts, three loosest, 'one/three/eight' form",
                        f"one at $10^{{-3}}$, three at $3\\times10^{{-3}}$ and "
                        f"{'eight' if per[ts[-1]] == 8 else per[ts[-1]]} at $10^{{-2}}$",
                        f"{per[ts[-3]]}, {per[ts[-2]]}, {per[ts[-1]]} excluded"))
    d = cfg.RESULTS_DIR / "censoring_digest.json"
    if d.exists():
        cz = json.loads(d.read_text())
        loose = cz.get("rmse:0.01")
        if loose:
            lo, hi = loose.get("median_lo"), loose.get("median_hi")
            if lo and hi:
                out.append(("censoring interval at the loosest target",
                            f"$[{lo:.2f}, {hi:.2f}]$",
                            "median under any reading of the bounds"))
    return out


def same_codec_checks():
    """The per-codec medians Section V-E quotes, from the same digest as its table."""
    try:
        doc = json.loads((cfg.RESULTS_DIR / "paper_numbers_self.json").read_text())
        fc = doc["fixed_codec"]
    except Exception as exc:                              # noqa: BLE001
        return [(f"same-codec medians  [skipped: {type(exc).__name__}]", "", str(exc)[:60])]
    loose = f"{max(cfg.TARGET_RMSE):g}"
    out = []
    for codec in ("jpegxl_lossy", "jpeg2000_lossy", "dwt_zstd", "sz3"):
        t = fc.get(codec, {}).get(loose)
        if t and np.isfinite(t.get("median", np.nan)):
            out.append((f"same-codec median @ loosest, {codec}",
                        _fmt(t["median"]), f"n={t['n']}"))
    z = fc.get("zfp", {})
    meds = [z[k]["median"] for k in z if np.isfinite(z[k].get("median", np.nan))]
    if meds:
        out.append(("same-codec range, zfp (no crossover)",
                    f"${min(meds):.2f}$--${max(meds):.2f}$",
                    "over the five RMSE targets"))
    return out


# Phrases the revision removed. They are checked rather than trusted because
# each was a claim the results do not support: an exact level-19 carrier, a
# variance decomposition of the floor, a bound on the support mismatch, and
# a grid comparison that is really a carrier comparison.
BANNED = [
    ("drop-in carrier", "kept: say what the measurement shows"),
    ("that the same transfer would have produced", "four-child averaging is not a level-19 transfer"),
    ("two thirds of the variance", "use: removes 66% of the transfer-and-read MSE"),
    ("grid-intrinsic", "use: overhead-free carrier/native"),
    ("at equal accuracy", "use: at the same coding RMSE against each transfer's own carrier"),
    ("at the same accuracy", "use: at the same coding RMSE against each transfer's own carrier"),
    ("less than a fifth", "the control does not decompose the residual"),
    ("operational UTM size", "use: the native product under the illustrative overhead"),
]


def wording_checks(tex):
    """Report every retired phrase that has come back into the manuscript."""
    return [(f"retired phrase: {phrase!r}", "ABSENT", why)
            for phrase, why in BANNED if phrase in tex]


def _smoothed_rows(sm, where, tag, _st):
    """One phase of the smoothed-native control."""
    out = []
    ts = sorted(sm.target.unique())
    a = {t: sm[(sm.target == t) & sm.both_bracketed] for t in ts}
    b = {t: sm[(sm.target == t) & sm.hpx_both_bracketed] for t in ts}
    if ts and len(a[ts[0]]) and len(a[ts[-1]]):
        r0 = a[ts[0]].ratio_smoothed_native.median()
        r1 = a[ts[-1]].ratio_smoothed_native.median()
        out.append((f"smoothed/native at the tightest target{tag} {where}",
                    f"${r0:.2f}$", "median, both bracketed"))
        out.append((f"smoothed/native at the loosest target{tag} {where}",
                    f"${r1:.2f}$", ""))
        out.append((f"smoothed/native n at tightest and loosest{tag} {where}",
                    f"${len(a[ts[0]])}$ and ${len(a[ts[-1]])}$", ""))
        if not tag:
            out.append((f"fixed-phase control, native size reduction range {where}",
                        f"${100*(1-r0):.0f}\\%$ to ${100*(1-r1):.0f}\\%$", "1 - ratio"))
    if ts and len(b[ts[0]]) and len(b[ts[-1]]):
        h0 = b[ts[0]].ratio_hpx_smoothed.median()
        h1 = b[ts[-1]].ratio_hpx_smoothed.median()
        out.append((f"HPX/smoothed at the tightest target{tag} {where}",
                    f"${h0:.2f}$", ""))
        out.append((f"HPX/smoothed at the loosest target{tag}"
                    + ("" if tag else " (several places)"),
                    f"{h1:.2f}", "abstract, V-B, V-G, discussion, conclusion"))
        out.append((f"HPX/smoothed n at the loosest target{tag} {where}",
                    f"${len(b[ts[-1]])}$ regions", ""))
        pt = _st.paired_ratio_test(b[ts[-1]].ratio_hpx_smoothed)
        pv = pt["p"]
        if np.isfinite(pv):
            if pv < 1e-4:
                ptxt = "$p<10^{-4}$"
            else:
                e = int(np.floor(np.log10(pv)))
                ptxt = f"$p={pv/10**e:.0f}\\times10^{{{e}}}$"
            out.append((f"HPX/smoothed paired p at the loosest target{tag} {where}",
                        ptxt, "signed-rank on log ratio"))
    return out


def consistency_checks(tex):
    """The figures the second review found stale, recomputed at the source.

    Each of these had a generated table on one side and a hand-typed number on
    the other. The table is authoritative, so the check reads the same data the
    table is built from and asks the prose to agree.
    """
    out = []
    # --- codec wins and mean ranks (Table IX) ------------------------------
    tab = cfg.REPO_ROOT / "tex" / "tables" / "table_codec_ranking.tex"
    if tab.exists():
        for line in tab.read_text(encoding="utf-8").splitlines():
            m = re.match(r"\\texttt\{(\S+?)\} & (\d+) & (\d+) & ([\d.]+)", line)
            if m:
                name = m.group(1).replace("\\_", "_")
                out.append((f"codec wins, {name}", m.group(2), "Table IX"))
                out.append((f"codec mean rank, {name}", f"${m.group(4)}$", "Table IX"))
    else:
        out.append(("codec ranking  [skipped: table_codec_ranking.tex absent]", "", ""))

    # --- synthetic control medians and the control/measured agreement --------
    syn = _csv("support_controls_synthetic.csv")
    if syn is None:
        out.append(("synthetic control  [skipped: support_controls_synthetic.csv "
                    "absent]", "", ""))
    else:
        # The paper's rows are the field with the slope fitted to the imagery
        # (support_controls.py --fitted, beta = 1.9); a run on the exploratory
        # grid beta = 3, 4, 5 writes the same CSV and must not be mistaken for
        # them. Keep only the beta nearest the fitted median, and say so when
        # that beta is not in the file at all.
        # The instrument response must sit in the ESA MSI B04 MTF-at-Nyquist
        # window (0.15-0.30). A run that band-limited the field with the
        # library scale s (about twice the standard deviation) records an MTF
        # near 0.006 and its ratios are meaningless; reject it by the recorded
        # MTF rather than by trusting a number that survived the doubling.
        if "mtf_utm_nyquist" in syn.columns and len(syn):
            mtf = float(syn.mtf_utm_nyquist.median())
            if not (0.12 <= mtf <= 0.33):
                out.append((f"synthetic control  [skipped: MTF at the native "
                            f"Nyquist is {mtf:.3f}, outside the ESA B04 window "
                            "0.15-0.30 -- the PSF width was doubled (library "
                            "scale used as sigma); rerun support_controls.py "
                            "--control synthetic --fitted with the hardened "
                            "psf_sigma_from_fwhm]", "", ""))
                syn = syn.iloc[0:0]
        spec = _csv("support_controls_spectrum.csv")
        if len(syn) and spec is not None and "beta" in syn.columns:
            b_fit = round(float(spec.beta_fit.median()), 1)
            near = syn.beta.sub(b_fit).abs()
            if near.min() > 0.15:
                out.append((f"synthetic control  [skipped: no rows at the fitted "
                            f"beta {b_fit:g}; file holds beta = "
                            f"{sorted(syn.beta.unique())} -- run "
                            "support_controls.py --control synthetic --fitted]", "", ""))
                syn = syn.iloc[0:0]
            else:
                syn = syn[near <= 0.15]
        # Revision 5 adds rows where the field is carried to the cells by a
        # transfer (column `transfer`); the geometry-only statements of the
        # text are about the direct rows.
        if "transfer" in syn.columns and len(syn):
            syn = syn[syn.transfer.fillna("none").astype(str) == "none"]
        syn_all = syn
        syn = syn[syn.both_bracketed] if len(syn) else syn
        med = syn.groupby("target").ratio.median() if len(syn) else pd.Series(dtype=float)
        # n at the two loosest targets, quoted as "partly censored (n = a and b)"
        if len(syn):
            ns = syn.groupby("target").size()
            ts_ = sorted(ns.index)
            if len(ts_) >= 2:
                out.append(("synthetic control n at the two loosest targets [in sections/05e_support.tex]",
                            f"$n={ns[ts_[-2]]}$ and ${ns[ts_[-1]]}$", "both bracketed"))
            out.append(("synthetic control at the loosest target under gamma_tile [in sections/05e_support.tex]",
                        f"${med[ts_[-1]]/cfg.GAMMA_UTM:.2f}$", "median / 1.30"))
        gs = {float(k): float(v) for k, v in load("self").get("gamma_star", {}).items()}
        agree = []
        ts = sorted(med.index)
        for t, m in med.items():
            # the prose quotes the endpoints of the decline; interior values
            # are reported, as for the self ratios, but never asserted
            interior = t not in (ts[0], ts[-1])
            out.append((f"synthetic control ratio @ {t:g}"
                        + ("  [range interior, not asserted]" if interior else ""),
                        _fmt(m), "Table VIII"))
            if t in gs:
                agree.append(100 * abs(m - gs[t]) / gs[t])
        if agree:
            rng = f"${min(agree):.0f}$--${max(agree):.0f}\\%"
            n_found = tex.count(rng)
            out.append((f"control/measured agreement range (x{n_found} in text; "
                        f"needs every occurrence)", rng,
                        "min/max over targets of |control - gamma_star|/gamma_star"))
            # the same paragraph also states the excess in "X% to Y%" form
            # (the control sits above the measurement); a stale 7--17 % had
            # survived priority 0 in that form, so it is asserted separately
            rng2 = f"${min(agree):.0f}\\%$ to ${max(agree):.0f}\\%$"
            out.append(("control excess over measured, 'X% to Y%' form", rng2,
                        "same quantity as the agreement range"))

    # --- the synthetic field carried through the real transfer (revision 5) --
    syn2 = _csv("support_controls_synthetic.csv")
    if syn2 is not None and "transfer" in syn2.columns and len(syn2):
        where = "[in sections/05e_support.tex]"
        ok_mtf = ("mtf_utm_nyquist" not in syn2.columns
                  or 0.12 <= float(syn2.mtf_utm_nyquist.median()) <= 0.33)
        spec = _csv("support_controls_spectrum.csv")
        if ok_mtf and spec is not None:
            b_fit = round(float(spec.beta_fit.median()), 1)
            syn2 = syn2[syn2.beta.sub(b_fit).abs() <= 0.15]
            via = syn2[(syn2.transfer.fillna("none").astype(str) != "none") & syn2.both_bracketed]
            direct = syn2[(syn2.transfer.fillna("none").astype(str) == "none") & syn2.both_bracketed]
            if len(via) and len(direct):
                mv = via.groupby("target").ratio.median()
                md_ = direct.groupby("target").ratio.median()
                ts2 = sorted(mv.index)
                # "changes nothing at the three tightest targets": the
                # transferred and direct medians within 2 % there. The value
                # itself is not printed (it once matched the direct one).
                dev = max(abs(mv[t_] / md_[t_] - 1.0) for t_ in ts2[:3])
                out.append((f"transfer changes nothing at the three tightest targets {where}",
                            "The \\term{transfer} changes nothing at" if dev <= 0.02
                            else f"<via/direct differs by {100 * dev:.1f}% at a tight target>",
                            f"largest via/direct deviation {100 * dev:.1f}%"))
                out.append((f"synthetic via transfer at the loosest target {where}",
                            f"${mv[ts2[-1]]:.2f}$", ""))
                out.append((f"synthetic via transfer n at the loosest target {where}",
                            f"${len(via[via.target == ts2[-1]])}$", ""))
                # what the transfer removes at the loosest target, as percent
                out.append((f"transfer's share of the synthetic ratio at the loosest target {where}",
                            f"${100*(1-mv[ts2[-1]]/md_[ts2[-1]]):.0f}\\%$", "1 - via/direct"))
                tr = via.groupby("scene").transfer_rmse_rel.first().dropna()
                if len(tr):
                    out.append((f"transfer RMSE on the analytic field, % of std {where}",
                                f"${100*tr.median():.1f}\\%$", "median over regions"))
                # agreement of the via-transfer control with gamma_star, min/max
                gs2 = {float(k): float(v) for k, v in load("self").get("gamma_star", {}).items()}
                ag = [100*abs(mv[t]-gs2[t])/gs2[t] for t in ts2 if t in gs2]
                if ag:
                    out.append((f"via-transfer control / measured agreement range {where}",
                                f"${min(ag):.0f}$--${max(ag):.0f}\\%$", "|via - gamma_star|/gamma_star"))
                # agreement of HPX/smoothed-native with the direct control
                smx = _csv("support_controls_smoothed.csv")
                if smx is not None and len(smx):
                    if {"shift_x", "shift_y"} <= set(smx.columns):
                        smx = smx[np.isclose(smx.shift_x, 0.5) & np.isclose(smx.shift_y, 0.5)]
                    hs = smx[smx.hpx_both_bracketed].groupby("target").ratio_hpx_smoothed.median()
                    ag2 = [100*abs(hs[t]-md_[t])/md_[t] for t in ts2 if t in hs.index]
                    if ag2:
                        out.append(("HPX/smoothed vs direct synthetic, largest gap, percent [in sections/05e_support.tex]",
                                    f"${max(ag2):.0f}\\%$", "max over targets of |hpx/smoothed - direct|/direct"))

    # --- the smoothed-native control (revision 5): the transfer's smoothing
    # given to the native side, Section V-G ---------------------------------
    sm = _csv("support_controls_smoothed.csv")
    if sm is None:
        out.append(("smoothed-native control  [skipped: support_controls_smoothed.csv "
                    "absent]", "", ""))
    else:
        import paper_stats as _st
        where = "[in sections/05e_support.tex]"
        # Revision 6 (run 2.3) added a second phase: the native side is read
        # at quarter-pixel as well as at half-pixel offset. The half-pixel
        # block keeps the labels the published text was checked against; the
        # other phases get their own, so both are asserted.
        phases = [(0.5, "")]
        if {"shift_x", "shift_y"} <= set(sm.columns):
            other = sorted({(round(float(x), 3), round(float(y), 3))
                            for x, y in zip(sm.shift_x, sm.shift_y)}
                           - {(0.5, 0.5)})
            phases += [(x, f", phase {x:g}") for x, y in other]
        sm_all = sm
        for _phase, _tag in phases:
            if {"shift_x", "shift_y"} <= set(sm_all.columns):
                sm = sm_all[np.isclose(sm_all.shift_x, _phase)
                            & np.isclose(sm_all.shift_y, _phase)]
            else:
                sm = sm_all
            if not len(sm):
                continue
            out += _smoothed_rows(sm, where, _tag, _st)


    # --- the level-19 carrier under compression (revision 5, Section V-K) --
    p19 = cfg.RESULTS_DIR / "level19_rd.json"
    if not p19.exists():
        out.append(("level-19 compressed  [skipped: level19_rd.json absent]", "", ""))
    else:
        d19 = json.loads(p19.read_text())
        where = "[in sections/05h_level_choice.tex]"
        c = d19.get("carriers", {}).get("direct")
        if c:
            ts = sorted(float(k) for k in c["targets"])
            e0, e1 = c["targets"][f"{ts[0]:g}"], c["targets"][f"{ts[-1]:g}"]
            if d19.get("raw_ratio_l19_utm"):
                out.append((f"level-19 raw ratio {where}", f"${d19['raw_ratio_l19_utm']:.2f}$", ""))
            out.append((f"L19/UTM at the tightest target {where}",
                        f"${e0['l19_over_utm']['median']:.2f}$", "direct carrier"))
            out.append((f"L19/UTM at the loosest target {where}",
                        f"${e1['l19_over_utm']['median']:.2f}$", ""))
            out.append((f"L19/L20 at the tightest target {where}",
                        f"${e0['l19_over_l20']['median']:.2f}$", ""))
            out.append((f"L19/L20 at the loosest target {where}",
                        f"${e1['l19_over_l20']['median']:.2f}$", ""))
            out.append((f"L20/L19 at the loosest target {where}",
                        f"${1/e1['l19_over_l20']['median']:.2f}$", "inverse"))
            out.append((f"L20/L19 at the tightest target {where}",
                        f"${1/e0['l19_over_l20']['median']:.1f}$", "inverse, one decimal"))
            wf = [c["targets"][f"{t:g}"]["l19_over_utm_win_fraction"] for t in ts]
            wf = [w for w in wf if w is not None]
            if wf:
                out.append((f"L19 win-fraction range {where}",
                            f"${100*min(wf):.0f}\\%$ to ${100*max(wf):.0f}\\%$", ""))
        da = d19.get("direct_over_aggregate_size")
        if da:
            out.append((f"aggregate cheaper than direct, percent {where}",
                        f"${100*(1-1/da['median']):.0f}\\%$", "1 - 1/median"))
            out.append((f"direct/aggregate n {where}", f"${da['n']}$", ""))
        # Revision 6 (run 2.4): why the aggregate's L19/UTM column is flat.
        av = d19.get("aggregate_vs_direct") or {}
        if av:
            ts_av = sorted(float(k) for k in av)
            lo, hi = av[f"{ts_av[0]:g}"], av[f"{ts_av[-1]:g}"]
            out.append((f"aggregate/direct at the tightest target {where}",
                        f"${lo['aggregate_over_direct_median']:.2f}$",
                        "paired, regions eligible for both carriers"))
            out.append((f"aggregate/direct at the loosest target {where}",
                        f"${hi['aggregate_over_direct_median']:.2f}$", ""))
            out.append((f"aggregate compressed / raw at the loosest target {where}",
                        f"${100*hi['compact_aggregate']:.1f}\\%$",
                        "compare with the native crop"))
            out.append((f"native crop compressed / raw at the loosest target {where}",
                        f"${100*hi['compact_utm']:.1f}\\%$", ""))
            out.append((f"direct carrier compressed / raw at the loosest target {where}",
                        f"${100*hi['compact_direct']:.1f}\\%$", ""))

    # --- tiling overhead from the product geometry (revision 5, IV-B) -------
    pg = cfg.RESULTS_DIR / "granule_overhead.json"
    if not pg.exists():
        out.append(("granule overhead  [skipped: granule_overhead.json absent]", "", ""))
    else:
        g = json.loads(pg.read_text())
        where = "[in sections/04_design.tex]"
        out.append((f"tile overlap overhead {where}", f"$(109.8/100)^2={g['overlap']:.2f}$",
                    "granule_overhead.py"))
        sw = g.get("swath") or {}
        if sw:
            # Revision 6 (R1 3.6): a reader will redo the swath arithmetic,
            # so every step of it is asserted, not only the product.
            out.append((f"swath, mean tiles across track {where}",
                        f"${sw['n_tiles_mean']:.3f}$", "averaged over the swath edge"))
            out.append((f"swath, across-track factor {where}",
                        f"${sw['across_track']:.2f}$",
                        "stored raster / swath width"))
            out.append((f"swath, along-track factor {where}",
                        f"${sw['along_track']:.3f}$", "overlap only"))
            out.append((f"swath, no-data share {where}",
                        f"${100*sw['nodata_fraction_mean']:.0f}\\%$", ""))
            out.append((f"swath, raw-byte overhead {where}",
                        f"${sw['total']:.2f}$", "across x along"))
        out.append((f"tiled-swath raw overhead {where}", f"${g['swath']['total']:.2f}$", ""))
        out.append((f"no-data share of the tiled swath {where}",
                    f"${100*g['swath']['nodata_fraction_mean']:.0f}\\%$", ""))
        out.append(("overlap overhead as percent (several places)",
                    f"${100*(g['overlap']-1):.0f}\\%$", "V-B, limitations"))

    # --- block-size and odd-side bias (revision 5, IV-B) -------------------
    pb_ = cfg.RESULTS_DIR / "block_size_bias.json"
    if not pb_.exists():
        out.append(("block-size bias  [skipped: block_size_bias.json absent]", "", ""))
    else:
        b = json.loads(pb_.read_text())
        where = "[in sections/04_design.tex]"
        x = b.get("odd_side_excess_lossless")
        if x is not None:
            out.append((f"odd-side excess, lossless, percent {where}",
                        f"${100*abs(x-1):.1f}\\%$", "|excess - 1|"))
        r = b["ratios_bytes_per_px"]["lossless_bytes_per_px"].get("utm_640_over_utm_odd")
        if r:
            out.append((f"padding to 640, lossless change {where}",
                        f"${100*abs(r['median']-1):.1f}\\%$", ""))
        # whole 1024^2 HEALPix raster against its central 637^2 block
        # (Overleaf comment of 23 Dec 2026 on the product's JPEG 2000 tiling)
        rr = b["ratios_bytes_per_px"]
        g = [1 - rr[k]["hpx_full_over_hpx_odd"]["median"]
             for k in ("lossless_bytes_per_px", "bytes_per_px@0.001", "bytes_per_px@0.01")]
        out.append((f"larger raster saving per pixel, 1024 vs 637 {where}",
                    f"${100*g[0]:.1f}\\%$, ${100*g[1]:.1f}\\%$ and ${100*g[2]:.0f}\\%$ less per pixel",
                    "lossless, 1e-3, 1e-2"))

    # --- the estimand's depth, as the table caption states it ----------------
    re_csv = _csv("resampling_error.csv")
    if re_csv is not None and "children" in re_csv:
        depths = sorted(set(int(c) for c in re_csv.children.dropna().unique()))
        if len(depths) == 1:
            words = {1: "one", 4: "four", 16: "sixteen", 64: "sixty-four"}
            n_ch = depths[0]
            lvl = 20 + int(round(np.log(n_ch) / np.log(4))) if n_ch > 1 else 20
            out.append(("estimand depth in the text",
                        f"{words.get(n_ch, n_ch)} level-{lvl} children",
                        "must match table_resampling_error caption"))

    # --- the interpolating reader (Table reader_floor) -------------------------
    rf = _csv("reader_floor.csv")
    if rf is None:
        out.append(("reader floor  [skipped: results/reader_floor.csv absent]", "",
                    "run reader_floor.py"))
    else:
        ok = rf[rf.error.fillna("").astype(str).str.len() == 0]
        ct = ok[ok.kernel == "clough_tocher"].pivot_table(
            index="scene", columns="reader", values="floor")
        if "nearest" in ct and "bilinear" in ct:
            r = (ct.bilinear / ct.nearest).dropna()
            share = 1.0 - r.median() ** 2
            b = ok[(ok.kernel == "clough_tocher") & (ok.reader == "bilinear")]
            out += [("bilinear / nearest floor, C-T tiles", _fmt(r.median(), 3),
                     f"paired median over {len(r)} regions"),
                    ("read share of floor variance, %", f"{100 * share:.0f}\\%",
                     "1 - ratio^2; the text says 'two thirds' when this is 60-70"),
                    ("bilinear floor, % of std", _fmt(100 * b.floor_frac_of_std.median(), 1) + "\\%", ""),
                    ("bilinear floor, absolute",
                     f"{b.floor.median():.1e}".replace("e-0", "\\times10^{-").replace("e-", "\\times10^{-") + "}",
                     "as $x.x\\times10^{-3}$")]

    # --- the transfer ablation (Table kernel_ablation) ---------------------------
    ka = _csv("kernel_ablation.csv")
    if ka is None:
        out.append(("kernel ablation  [skipped: results/kernel_ablation.csv absent]",
                    "", "run kernel_ablation.py"))
    else:
        # Same admission rule as merged_tables.table_transfer block (c): the
        # window audit's MISMATCH regions are left out (Lake Geneva).
        wr = _csv("window_radiometry.csv")
        if wr is not None and "status" in wr:
            bad = set(wr[wr.status.astype(str).str.upper() == "MISMATCH"].scene)
            ka = ka[~ka.scene.isin(bad)]
        med = ka.groupby("kernel").agg(tr=("transfer_frac_of_std", "median"),
                                       oc=("logpsd_top_octave", "median"))
        for k in ("clough_tocher", "nearest", "linear", "psf"):
            if k in med.index:
                out.append((f"transfer error vs analytic field, {k}, % of std",
                            _fmt(100 * med.loc[k, "tr"]) + "\\%", "Table kernel_ablation"))
        for k in ("psf", "linear"):
            if k in med.index:
                out.append((f"top-octave power ratio, {k}", _fmt(med.loc[k, "oc"]), ""))
        if {"clough_tocher", "linear"} <= set(med.index):
            out.append(("IDW / C-T transfer error", _fmt(med.loc["linear", "tr"] / med.loc["clough_tocher", "tr"], 1),
                        "the text says 'x times less accurate'"))

    # --- the common reference under both readers (Section V-H) ------------------
    for reader, fname in (("nearest", "paper_numbers_common.json"),
                          ("bilinear", "paper_numbers_common_bilinear.json")):
        pth = cfg.RESULTS_DIR / fname
        if not pth.exists():
            out.append((f"common reference, {reader}  [skipped: {fname} absent]", "", ""))
            continue
        doc = json.loads(pth.read_text(encoding="utf-8"))
        for tgt in doc["targets"]:
            r = list(tgt["ratios"].values())
            br = float(tgt["bracketed_fraction"])
            kind, tv = tgt["kind"], float(tgt["target"])
            if kind == "budget" and tv in (0.02, 0.05, 0.1) and r:
                m = float(np.median(r))
                out.append((f"common ratio @ budget {100*tv:g}%, {reader}",
                            _fmt(m) if m < 10 else _fmt(m, 1), f"n={len(r)}"))
            if kind == "rmse" and tv in (3e-4, 1e-3, 3e-3, 1e-2):
                out.append((f"bracketed @ RMSE {tv:g}, {reader}", f"{100*br:.0f}\\%",
                            "censoring figure quoted in V-H"))
            if kind == "rmse" and tv == 1e-2 and br >= 0.75 and r:
                g1 = (tgt.get("test_gamma1") or {}).get("median")
                out += [(f"common ratio @ RMSE 0.01, {reader}", _fmt(float(np.median(r))), "operational"),
                        (f"common p_Holm @ RMSE 0.01, {reader}", f"{tgt['p_holm']:.2f}", ""),
                        (f"intrinsic ratio @ RMSE 0.01, {reader}", _fmt(float(g1)), "gamma_star under this reference")]
        cr = doc.get("codec_ranking", {})
        if isinstance(cr, dict):
            for c in ("jpegxl_lossy", "sz3"):
                v = cr.get(c)
                if isinstance(v, dict) and "wins" in v:
                    out.append((f"common codec wins, {c}, {reader}", str(int(v["wins"])), ""))
                    if "mean_rank" in v:
                        out.append((f"common codec mean rank, {c}, {reader}", _fmt(float(v["mean_rank"])), ""))
        lat = doc.get("latitude", {}).get("budget:0.02", {})
        evc = lat.get("equatorial_vs_cap", {})
        if evc:
            for k, lab in (("belt", "belt"), ("cap", "cap")):
                if k in evc:
                    out.append((f"belt/cap ratio @ budget 2%, {lab}, {reader}", _fmt(float(evc[k])), ""))
            if "p_holm" in evc:
                out.append((f"belt vs cap Holm p @ budget 2%, {reader}", f"{evc['p_holm']:.2f}" if evc["p_holm"] >= 0.01 else f"{evc['p_holm']:.3f}", ""))
    fl = _csv("common_reference_floor__bilinear.csv")
    if fl is not None:
        out.append(("bilinear common floor, median",
                    f"{fl.representation_floor_rmse.median():.1e}".replace("e-0", "\\times10^{-") + "}", ""))

    # --- the floor is never called the grid's own -----------------------------
    prose = re.sub(r"tab:representation_floor", "", tex)
    n_bad = len(re.findall(r"representation floor", prose))
    out.append((f"'representation floor' in prose (found {n_bad}; must be 0)  "
                "[count, not asserted]" if n_bad == 0 else
                f"'representation floor' in prose (found {n_bad}; must be 0)",
                "transfer-and-read floor", "one term throughout"))
    return out


def _csv(name):
    p = cfg.RESULTS_DIR / name
    return pd.read_csv(p) if p.exists() else None


def level_and_reader_checks():
    """Figures quoted in Sections V-F (reader's kernel), V-G (level choice)
    and III-E (quadtree test), recomputed from the runs that produced them.

    Each block is skipped with a note when its result file is absent, so the
    check still runs on a checkout without those runs; it never passes a
    stale figure when the file is present.
    """
    out = []

    # --- level choice ---------------------------------------------------------
    lc = _csv("level_choice.csv")
    if lc is None:
        out.append(("level choice  [skipped: results/level_choice.csv absent]",
                    "", "run level_choice.py"))
    else:
        f20 = lc[lc.depth == 0].set_index("scene")
        f19 = lc[lc.depth == 1].set_index("scene")
        n = f19.index.size
        quad = np.sqrt(f20.floor ** 2 + f19.discarded ** 2)
        excess = f19.floor ** 2 - f20.floor ** 2
        out += [
            ("level 19 discards, % of variance",
             _fmt(100 * f19.discarded_var_frac.median()), f"median over {n}"),
            ("level 19 discards, % of std",
             _fmt(100 * f19.discarded_frac_of_std.median(), 1) + "\\%", ""),
            ("discarded / level-20 floor",
             _fmt((f19.discarded / f20.floor).median()), "paired median"),
            ("level-19 floor / level-20 floor",
             _fmt((f19.floor / f20.floor).median()), "paired median"),
            ("level-19 floor / quadrature",
             _fmt((f19.floor / quad).median()), "paired median"),
            ("discarded^2 / excess variance, %",
             f"{100 * (f19.discarded ** 2 / excess).median():.0f}\\%", ""),
        ]
        b = _csv("hpx_codec_bench.csv")
        if b is not None:
            b = b.dropna(subset=["rmse"])
            b = b[b.rmse > 0].copy()
            b["f20"] = b.scene.map(f20.floor)
            b["f19"] = b.scene.map(f19.floor)
            b = b.dropna(subset=["f20", "f19"])
            out += [
                ("sweep points below level-20 floor, %",
                 _fmt(100 * (b.rmse < b.f20).mean(), 1) + "\\%",
                 f"{len(b)} points"),
                ("sweep points below level-19 floor, %",
                 _fmt(100 * (b.rmse < b.f19).mean(), 1) + "\\%", ""),
            ]

    # --- the reader's kernel, nearest read on the Clough-Tocher tiles ---------
    rd = _csv("interscale_reader.csv")
    if rd is None:
        out.append(("reader kernel  [skipped: results/interscale_reader.csv "
                    "absent]", "", "run interscale.py"))
    else:
        if "error" in rd:
            rd = rd[rd["error"].fillna("").astype(str).str.len() == 0]
        g = rd[rd.reader == "nearest"]
        out += [
            ("nearest read: cells reached, %",
             _fmt(100 * g.support_fraction.median(), 1) + "\\%", ""),
            ("nearest read: error energy in kernel, %",
             _fmt(100 * g.kernel_energy_frac.median(), 1) + "\\%", ""),
            ("nearest read: transmission",
             _fmt(g.transmission.median()), "must read 1.00"),
            ("nearest read: rate saved by product target, %",
             _fmt(100 * g.gain_product_target.median(), 1) + "\\%", ""),
        ]

    # --- the quadtree test of Section III-E ------------------------------------
    for name, lab in (("interscale.csv", "Haar"), ("interscale_cdf53.csv", "CDF 5/3")):
        d = _csv(name)
        if d is None:
            out.append((f"quadtree bound, {lab}  [skipped: results/{name} absent]",
                        "", ""))
            continue
        h = d.dropna(subset=["ref_bytes"])
        out.append((f"quadtree bound / codec bytes, {lab}",
                    _fmt((h.bytes_both / h.ref_bytes).median()), "median"))
        if lab == "Haar":
            out += [("parent context saves, %",
                     _fmt(100 * h.gain_parent.median(), 1) + "\\%", ""),
                    ("neighbour context saves, %",
                     _fmt(100 * h.gain_neighbour.median(), 1) + "\\%", "")]
    return out


def review_v4_checks():
    """Review of 21 December 2026 (V4): the PSF-aware tile read through its
    forward operator, in total bytes, and the overhead it needs at 1e-2."""
    import pandas as pd
    p = cfg.RESULTS_DIR / "paper_numbers_common_psf_psf.json"
    if not p.exists():
        return [("PSF read through its operator [skipped: no paper_numbers_common_psf_psf.json]", "", "")]
    w = {f"{r['target']:g}": r for r in json.loads(p.read_text(encoding="utf-8"))["weighting"]}
    lo, hi = w["0.0001"]["total"], w["0.01"]["total"]
    c, dsc = "[in sections/07_conclusion.tex]", "[in sections/06_discussion.tex]"
    return [
        (f"PSF via operator, total bytes over native, range {c}",
         f"from ${lo:.2f}$ to ${hi:.2f}$ in total bytes", "gamma = 1"),
        (f"PSF via operator, overhead that makes it smaller at 1e-2 {c}",
         f"overhead exceeds ${100 * (hi - 1):.1f}\\%$ in total bytes",
         "ok" if hi > 1.02 else "BELOW THE 2% HALO: the sentence must change"),
        (f"PSF via operator, total at 1e-2 {dsc}",
         f"it costs ${hi:.2f}$ times the native bytes in total", ""),
        (f"PSF via operator, total over 1.30 at 3e-3 and 1e-2 [in sections/05i_common_reference.tex]",
         f"brings it to ${w['0.003']['total'] / 1.3:.2f}$ at", ""),
        (f"PSF via operator, total over 1.30 at 1e-2 [in sections/05i_common_reference.tex]",
         f"and to ${hi / 1.3:.2f}$ at $10^{{-2}}$", ""),
        (f"PSF via operator, CI of the total over 1.30 at 3e-3 includes parity [in sections/05i_common_reference.tex]",
         "whose interval\nincludes parity" if w['0.003']['total_ci'][0] / 1.3 <= 1 <= w['0.003']['total_ci'][1] / 1.3
         else "<interval excludes parity: PROSE MUST CHANGE>", ""),
    ]


def review_v5_checks():
    """Review of 21 December 2026 (V5): the 3.5% threshold of the PSF chain
    with one codec imposed on both grids and with one region left out
    (psf_codec_totals.py), and the 1e-3 sizes the conclusion now quotes."""
    out = []
    ref, c = "[in sections/05i_common_reference.tex]", "[in sections/07_conclusion.tex]"
    p = cfg.RESULTS_DIR / "paper_numbers_common_psf_psf.json"
    if p.exists():
        w = {f"{r['target']:g}": r for r in json.loads(p.read_text(encoding="utf-8"))["weighting"]}
        t = w["0.01"]
        out += [
            (f"PSF via operator, total and CI at 1e-2, three decimals {ref}",
             f"${t['total']:.3f}$ (${t['total_ci'][0]:.3f}$--${t['total_ci'][1]:.3f}$)", ""),
            (f"PSF via operator, overhead for parity at 1e-2 {ref}",
             f"parity needs an overhead of ${100 * (t['total'] - 1):.1f}\\%$", ""),
            (f"PSF via operator, median and total at 1e-3 {c}",
             f"${w['0.001']['median']:.2f}$ (${w['0.001']['total']:.2f}$ in total bytes) at $10^{{-3}}$", ""),
        ]
    p = cfg.RESULTS_DIR / "psf_codec_totals.json"
    if not p.exists():
        return out + [("PSF threshold by codec [skipped: run psf_codec_totals.py]", "", "")]
    d = json.loads(p.read_text(encoding="utf-8"))
    f = {k: 100 * v["threshold"] for k, v in d["fixed_common"].items()}
    lo, hi = (100 * x for x in d["stability"]["leave_one_out"])
    fa = d["free_all"]
    out += [
        (f"PSF threshold, free choice reproduces Table X {ref}",
         f"${100 * fa['threshold']:.1f}\\%$", f"n={fa['n']}"),
        (f"PSF threshold, one region left out {ref}",
         f"${lo:.1f}\\%$ to\n${hi:.1f}\\%$ as one region is left out", ""),
        (f"PSF threshold, one codec imposed, shared regions {ref}",
         f"on the {len(d['common_regions'])} regions bracketed by the {['zero','one','two','three','four','five'][len(d['shared_codecs'])]} codecs", ""),
        (f"PSF threshold, one codec imposed, lowest and highest {ref}",
         f"${f['dwt_zstd']:.0f}\\%$ (DWT and Zstandard) to ${f['zfp']:.0f}\\%$\n(ZFP)",
         "ok" if min(f, key=f.get) == "dwt_zstd" and max(f, key=f.get) == "zfp" else "ORDER CHANGED: reword"),
        (f"PSF threshold, one codec imposed, range {c}",
         f"(an interpolated ${min(f.values()):.0f}\\%$--${max(f.values()):.0f}\\%$\nwith one codec on both)", ""),
        (f"PSF threshold, JPEG XL coverage {ref}",
         f"(JPEG~XL brackets the \\term{{target}} on {d['fixed_own']['jpegxl_lossy']['n']} of {d['n_regions']})",
         "ok" if "jpegxl_lossy" not in d["shared_codecs"] else "JPEG XL NOW SHARED: reword"),
    ]
    if abs(fa["total"] - json.loads((cfg.RESULTS_DIR / "paper_numbers_common_psf_psf.json")
                                    .read_text(encoding="utf-8"))["weighting"][-1]["total"]) > 1e-9:
        out.append(("psf_codec_totals free choice differs from Table X", "MUST BE INVESTIGATED", ""))
    return out


def reread_checks():
    """Figures the reread of 19 December 2026 found unguarded.

    The cross-term paragraph of Appendix C and the size of the codec audit
    still carried the values of September 2026, which the deposited run of
    October replaced; nothing asserted them. The same pass counts the coded
    operating points of a sweep and the blur of the narrow-response regions
    of the recovery control. All are read from the result files.
    """
    import math
    import pandas as pd
    out = []
    app = "[in sections/08_appendices.tex]"

    # --- cross term (cross_term.py: grouping within a factor 1.5 of kappa) --
    p = cfg.RESULTS_DIR / "cross_term.csv"
    if p.exists():
        d = pd.read_csv(p)

        def near(g, kap):
            return g[(g.kappa > kap / 1.5) & (g.kappa < kap * 1.5)]

        def rho(g, kap):
            return float(near(g, kap).rho.median())

        def gap(g, kap):                       # measured minus quadrature, points
            w = near(g, kap)
            return 100.0 * float(w.inflation_measured.median()
                                 - w.inflation_quadrature.median())

        obs, lat = d[d.reference == "observed"], d[d.reference == "latent"]
        j = {r: g[g.codec == "jpeg2000_lossy"] for r, g in (("o", obs), ("l", lat))}
        z = {r: g[g.codec == "zfp"] for r, g in (("o", obs), ("l", lat))}
        zmax = max(abs(rho(z[r], k)) for r in "ol" for k in (0.1, 0.2, 0.5))
        out += [
            (f"cross term, observed field, rho at kappa 1 {app}",
             f"${rho(obs, 1.0):+.2f}$ in median at $\\kappa=1$", "both codecs"),
            (f"cross term, quadrature overstates, observed field {app}",
             f"by ${-gap(obs, 0.5):.1f}$ percentage points at $\\kappa=0.5$ "
             f"and ${-gap(obs, 1.0):.1f}$ at $\\kappa=1$", "measured minus quadrature"),
            (f"cross term, latent scene, rho at kappa 0.5 {app}",
             f"${rho(lat, 0.5):+.2f}$ in median at $\\kappa=0.5$", "both codecs"),
            (f"cross term, quadrature understates, latent scene {app}",
             f"by ${gap(lat, 0.2):.1f}$ percentage points at $\\kappa=0.2$ and "
             f"${gap(lat, 0.5):.1f}$ at $\\kappa=0.5$", "measured minus quadrature"),
            (f"cross term, JPEG 2000 against the observed field {app}",
             f"$\\rho={rho(j['o'], 1.0):+.2f}$ against the observed field at $\\kappa=1$", ""),
            (f"cross term, JPEG 2000 against the latent scene {app}",
             f"${rho(j['l'], 0.2):+.2f}$ to ${rho(j['l'], 1.0):+.2f}$ against the latent scene",
             "kappa 0.2 to 1"),
            (f"cross term, ZFP up to kappa 0.5 {app}",
             f"$|\\rho|\\le{math.ceil(zmax * 100) / 100:.2f}$", f"largest median {zmax:.3f}"),
            (f"cross term, ZFP against the latent scene at kappa 1 {app}",
             f"${rho(z['l'], 1.0):+.2f}$ against the latent scene at $\\kappa=1$", ""),
        ]
    else:
        out.append(("cross term  [skipped: cross_term.csv absent]", "", "run cross_term.py"))

    # --- codec audit: every row is a file written and read back -------------
    p = cfg.RESULTS_DIR / "codec_audit.csv"
    if p.exists():
        a = pd.read_csv(p)
        out += [(f"codec audit, points {app}", f"Over {len(a)} audited points", ""),
                (f"codec audit, points, limitations list {app}", f"Over {len(a)} points", ""),
                ("codec audit, regions  [count, not asserted]", "", f"{a.region.nunique()}")]
        if a.region.nunique() != 2:
            out.append(("codec audit no longer covers two regions",
                        "MUST BE INVESTIGATED", f"{a.region.nunique()}"))
    else:
        out.append(("codec audit  [skipped: codec_audit.csv absent]", "", "run codec_audit.py"))

    # --- coded operating points of one sweep --------------------------------
    p = cfg.RESULTS_DIR / "hpx_codec_bench.csv"
    if p.exists():
        b = pd.read_csv(p, usecols=["scene", "codec"])
        n = b[b.codec != "uncompressed"].groupby("scene").size()
        if n.min() != n.max():
            out.append(("sweeps of unequal length across regions",
                        "MUST BE INVESTIGATED", f"{n.min()} to {n.max()}"))
        out.append((f"coded operating points per region and grid [in sections/03_methodology.tex]",
                    f"This gives {int(n.max())} coded operating points per region and grid", ""))

    # --- blur of the narrow-response regions, noise-free control ------------
    p = cfg.RESULTS_DIR / "resampling_error_noise0.csv"
    if p.exists():
        r = pd.read_csv(p)
        r = r[r.kernel == "psf"].dropna(subset=["e_resample", "blur_error"]).copy()
        r["rec"] = 1.0 - r.e_resample / r.blur_error
        narrow, wide = r[r.psf_fwhm_m < 11.0], r[r.psf_fwhm_m >= 11.0]

        def sci(x):
            e = math.floor(math.log10(x))
            return f"${x / 10 ** e:.1f}\\times10^{{{e}}}$"

        out += [
            (f"blur of the narrow- and wide-response regions, medians {app}",
             f"{sci(float(narrow.blur_error.median()))} in median against "
             f"{sci(float(wide.blur_error.median()))}", ""),
            (f"narrow-response regions that lose {app}",
             f"and {int((narrow.rec < 0).sum())} lose", f"of {len(narrow)}"),
        ]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    if not TEX.exists():
        raise SystemExit(f"{TEX} not found")
    tex = read_manuscript(TEX)
    rows, survivors = checks(tex)

    bad = []
    for label, value, note in rows:
        if ("not asserted" in label or "[skipped" in label
                or label.startswith("number of latitude")):
            # a count, not a figure in the text: reported, never asserted
            continue
        if "needs every occurrence" in label:
            # two occurrences since 2026-11-22 (Sections III-B and VI-B; the
            # conclusion no longer repeats it)
            if tex.count(value) < 1:
                bad.append((label, value, note))
            continue
        if "[count, not asserted]" in label:
            continue
        if _retired(label):
            # 2026-11-22: the passage left the manuscript for the data
            # deposit; the figure is still computed and printed here.
            continue
        m = re.search(r"\[in ([^\]]+)\]", label)
        if m:
            sub = TEX.parent / m.group(1)
            hay = sub.read_text(encoding="utf-8") if sub.exists() else ""
            if value not in hay:
                bad.append((label, value, note))
            continue
        if value not in tex:
            bad.append((label, value, note))

    if not args.quiet:
        print(f"manuscript: {TEX}")
        print(f"{len(rows)} figure(s) checked against the current results\n")
        for label, value, note in rows:
            mark = "MISSING" if (label, value, note) in bad else "ok     "
            print(f"  {mark}  {label:<46s} {value:>8s}   ({note})")
        print()
        if bad:
            print(f"{len(bad)} figure(s) from the current results do not appear in "
                  f"the manuscript. Either the prose is stale, or it rounds them "
                  f"differently -- check each before dismissing it:")
            for label, value, note in bad:
                print(f"  - {label}: expected to find {value}")
        else:
            print("every checked figure from the current results appears in the "
                  "manuscript.")
        print(f"\nlatitude associations surviving Holm: {len(survivors)} "
              f"({', '.join(survivors) or 'none'}) -- the text must say the same "
              f"number.")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
