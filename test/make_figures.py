"""Regenerate the paper figures for the 40-region protocol.

    fig_ratio_boxplots        per-region HPX/UTM ratio distributions (Fig. 5)
    fig_storage_at_constant_rmse  median size/RMSE curves per codec and grid (Fig. 6)
    fig_utm_crop_footprints   HEALPix tile vs equal-area UTM square (Fig. 1)
    fig_region_map            where the 40 regions sit, and in which HEALPix regime
    fig_latitude_effect       intrinsic ratio against |latitude|

Figures are written to test/figures/ and, unless --no-publish, copied into
tex/figures/ as PDF.
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.ticker               # noqa: E402
import matplotlib.pyplot as plt          # noqa: E402
import numpy as np                        # noqa: E402
import pandas as pd                       # noqa: E402

import paper_config as cfg                # noqa: E402
import paper_stats as st                  # noqa: E402

CLASS_COLOR = {"urban": "#D55E00", "water": "#0072B2",
               "forest": "#009E73", "agriculture": "#E69F00"}
GRID_COLOR = {"utm": "#0072B2", "hpx": "#D55E00"}
CODEC_MARKER = {"zfp": "o", "sz3": "s", "jpeg2000_lossy": "D",
                "jpegxl_lossy": "^", "dwt_zstd": "v",
                "jpeg2000_lossless": "P", "jpegxl_lossless": "*"}
CODEC_LABEL = {"zfp": "ZFP", "sz3": "SZ3", "jpeg2000_lossy": "JPEG 2000",
               "jpegxl_lossy": "JPEG XL", "dwt_zstd": "DWT+zstd",
               "jpeg2000_lossless": "JPEG 2000 lossless",
               "jpegxl_lossless": "JPEG XL lossless"}

# Figures 5 and 6 are set at IEEE column width (3.5 in). Drawing them at
# 11 in and letting LaTeX scale them by a third made 8 pt text 2.5 pt on the
# page (revision 5, review point on legibility); the figures are now drawn
# at the width they are printed at, with fonts that survive the page.
COLUMN_IN = 3.5
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5,
                     "axes.labelsize": 7, "xtick.labelsize": 6.5,
                     "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
                     "lines.linewidth": 0.9, "lines.markersize": 3,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.5,
                     "ytick.major.width": 0.5, "pdf.fonttype": 42})
RMSE_TICK = {1e-4: "1e-4", 3e-4: "3e-4", 1e-3: "1e-3", 3e-3: "3e-3", 1e-2: "1e-2"}


def _save(fig, name, publish=True):
    cfg.FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(cfg.FIGURES_DIR / f"{name}.{ext}", bbox_inches="tight", dpi=160)
    if publish:
        cfg.TEX_FIGURES.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(cfg.FIGURES_DIR / f"{name}.pdf",
                        cfg.TEX_FIGURES / f"{name}.pdf")
    plt.close(fig)
    print(f"  {name}")


def _load(metric="self"):
    hpx = pd.read_csv(cfg.RESULTS_DIR / "hpx_codec_bench.csv")
    utm = pd.read_csv(cfg.RESULTS_DIR / "utm_codec_bench.csv")
    rmse_col = "rmse_common" if metric == "common" else "rmse"
    scenes = sorted(set(hpx.scene) & set(utm.scene))
    idx_path = cfg.TILE_DIR / "tiles_index.csv"
    index = pd.read_csv(idx_path) if idx_path.exists() else pd.DataFrame()
    codecs = [c for c in cfg.COMPRESSOR_CODECS if c in set(hpx.codec)]
    return hpx, utm, scenes, codecs, rmse_col, index


def ratios_per_target(hpx, utm, scenes, codecs, rmse_col, gamma=cfg.GAMMA_UTM):
    out = {}
    for t in cfg.TARGET_RMSE:
        d = {}
        for s in scenes:
            h = st.best_of_codecs_size(hpx, s, codecs, t, rmse_col=rmse_col)
            u = st.best_of_codecs_size(utm, s, codecs, t, gamma=gamma,
                                       rmse_col=rmse_col)
            if np.isfinite(h) and np.isfinite(u) and u > 0:
                d[s] = h / u
        out[("rmse", t)] = d
    for f in cfg.BUDGETS:
        d = {}
        for s in scenes:
            h = st.best_of_codecs_rmse(hpx, s, codecs, f * cfg.SHARED_RAW, rmse_col=rmse_col)
            u = st.best_of_codecs_rmse(utm, s, codecs, f * cfg.SHARED_RAW / gamma,
                                       rmse_col=rmse_col)
            if np.isfinite(h) and np.isfinite(u) and u > 0:
                d[s] = h / u
        out[("budget", f)] = d
    return out


def fig_ratio_boxplots(ratios, index, publish=True):
    cls = index.set_index("scene")["scene_class"].to_dict() if "scene_class" in index else {}
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(COLUMN_IN, 2.1))
    for ax, kind, targets, xlabel in (
            (axL, "rmse", cfg.TARGET_RMSE, "Target RMSE"),
            (axR, "budget", cfg.BUDGETS, "Storage budget (of shared raw)")):
        data, labels, kept = [], [], []
        for t in targets:
            d = ratios.get((kind, t), {})
            if len(d) < cfg.MIN_SCENES:
                continue
            kept.append(t)
            data.append(list(d.values()))
            labels.append(RMSE_TICK.get(t, f"{100*t:g}%") if kind == "rmse"
                          else f"{100*t:g}%")
        if not data:
            continue
        try:
            ax.boxplot(data, tick_labels=labels, showfliers=False,
                       medianprops=dict(color="black"))
        except TypeError:                       # matplotlib < 3.9
            ax.boxplot(data, labels=labels, showfliers=False,
                       medianprops=dict(color="black"))
        for i, (t, vals) in enumerate(zip(kept, data), 1):
            scenes_i = list(ratios[(kind, t)])
            x = np.random.default_rng(i).normal(i, 0.05, len(vals))
            colors = [CLASS_COLOR.get(cls.get(s, ""), "0.4") for s in scenes_i]
            ax.scatter(x, vals, s=6, c=colors, alpha=0.8, zorder=3, linewidths=0)
        ax.axhline(1.0, color="grey", linestyle="--", linewidth=0.7)
        ax.set_yscale("log")
        ax.set_xlabel(xlabel)
    axL.set_ylabel("HPX / UTM size ratio")
    axR.set_ylabel("HPX / UTM RMSE ratio")
    axL.set_title("Size ratio at constant RMSE")
    axR.set_title("Error ratio at constant budget")
    handles = [plt.Line2D([], [], marker="o", linestyle="", color=c, label=k,
                          markersize=3)
               for k, c in CLASS_COLOR.items()]
    if cls:
        fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False,
                   bbox_to_anchor=(0.5, -0.08), handletextpad=0.3,
                   columnspacing=1.0)
    fig.tight_layout(w_pad=1.0)
    _save(fig, "fig_ratio_boxplots", publish)


def fig_rd_comparison(hpx, utm, scenes, codecs, rmse_col, publish=True,
                      lossless=("jpeg2000_lossless", "jpegxl_lossless")):
    """Fig. 6: median absolute size at each target and median RMSE at each
    budget, per codec and grid, over the regions (the figure the notebook
    used to draw; column width, one panel per row, lossy codecs as curves
    and the single-configuration lossless codecs as isolated points)."""
    fig, (axT, axB) = plt.subplots(2, 1, figsize=(COLUMN_IN, 4.4))
    gamma = cfg.GAMMA_UTM
    for grid, df, g in (("utm", utm, gamma), ("hpx", hpx, 1.0)):
        col = GRID_COLOR[grid]
        for c in list(codecs) + [l for l in lossless if l in set(df.codec)]:
            mk = CODEC_MARKER.get(c, "o")
            if c in lossless:
                sub = df[df.codec == c]
                sz = sub.groupby("scene").total_bytes.min()
                er = sub.groupby("scene")[rmse_col].median()
                axT.plot([float(np.median(er))], [float(np.median(sz)) * g / cfg.SHARED_RAW],
                         marker=mk, linestyle="", color=col, markerfacecolor="none",
                         markersize=4)
                continue
            ys = []
            for t in cfg.TARGET_RMSE:
                v = [st.best_of_codecs_size(df, s, [c], t, gamma=g, rmse_col=rmse_col)
                     for s in scenes]
                v = [x for x in v if np.isfinite(x)]
                ys.append(np.median(v) / cfg.SHARED_RAW if len(v) >= cfg.MIN_SCENES
                          else np.nan)
            axT.plot(cfg.TARGET_RMSE, ys, marker=mk, color=col,
                     linestyle="-" if grid == "utm" else "--")
            ys = []
            for f in cfg.BUDGETS:
                v = [st.best_of_codecs_rmse(df, s, [c], f * cfg.SHARED_RAW / g,
                                            rmse_col=rmse_col) for s in scenes]
                v = [x for x in v if np.isfinite(x)]
                ys.append(np.median(v) if len(v) >= cfg.MIN_SCENES else np.nan)
            axB.plot([100 * f for f in cfg.BUDGETS], ys, marker=mk, color=col,
                     linestyle="-" if grid == "utm" else "--")
    axT.set_xscale("log"); axT.set_yscale("log")
    axB.set_xscale("log"); axB.set_yscale("log")
    axT.set_xlabel("Target RMSE")
    axT.set_ylabel("Median size / shared raw")
    axB.set_xlabel("Storage budget (% of shared raw)")
    axB.set_ylabel("Median RMSE")
    axT.set_title("Size at constant RMSE")
    axB.set_title("Error at constant budget")
    axB.set_xticks([100 * f for f in cfg.BUDGETS])
    axB.set_xticklabels([f"{100*f:g}%" for f in cfg.BUDGETS])
    axB.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axT.set_xticks(cfg.TARGET_RMSE)
    axT.set_xticklabels([RMSE_TICK.get(t, f"{t:g}") for t in cfg.TARGET_RMSE])
    axT.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for ax in (axT, axB):
        ax.grid(True, which="major", linewidth=0.3, alpha=0.6)
    grid_h = [plt.Line2D([], [], color=GRID_COLOR["utm"], linestyle="-",
                         label=f"UTM (x{gamma:g} overhead)"),
              plt.Line2D([], [], color=GRID_COLOR["hpx"], linestyle="--",
                         label="HEALPix level 20")]
    codec_h = [plt.Line2D([], [], marker=CODEC_MARKER[c], linestyle="",
                          color="0.3", label=CODEC_LABEL.get(c, c),
                          markerfacecolor="none" if c in lossless else "0.3")
               for c in list(codecs) + [l for l in lossless
                                        if l in set(hpx.codec)]]
    fig.legend(handles=grid_h, loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, -0.02))
    fig.legend(handles=codec_h, loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, -0.09), handletextpad=0.3,
               columnspacing=0.8)
    fig.tight_layout(h_pad=1.2)
    _save(fig, "fig_storage_at_constant_rmse", publish)


def _local_km(lon, lat, lon0, lat0):
    """Offsets in km from (lon0, lat0), local flat-Earth conversion.

    Plotting footprints in degrees is what made the previous version of this
    figure unreadable: one degree of longitude is not one degree of latitude, so
    `set_aspect("equal")` squashed every panel by cos(lat), differently at each
    site, and the axis ticks mixed a longitude offset with an absolute
    coordinate. In a local metric frame a square looks square everywhere, all
    panels share one scale, and the axes read in metres of ground.

    Over a 9 km tile the flat-Earth conversion is accurate to far better than a
    10 m pixel, which is all a figure needs; the quantitative overlap below is
    computed from HEALPix indices, not from this projection.
    """
    m_per_deg_lat = 111132.95
    m_per_deg_lon = 111320.0 * np.cos(np.radians(lat0))
    # The tile hull comes from healpix-geo, which returns longitudes in
    # [0, 360), while the UTM crop's longitudes come from the raster
    # transform in (-180, 180]. West of Greenwich the two conventions differ
    # by 360 degrees, which once put the two footprints 30 000 km apart and
    # shrank every panel to a dot. Wrap the offset into (-180, 180].
    dlon = (np.asarray(lon, dtype=np.float64) - lon0 + 180.0) % 360.0 - 180.0
    x = dlon * m_per_deg_lon
    y = (np.asarray(lat, dtype=np.float64) - lat0) * m_per_deg_lat
    return x / 1000.0, y / 1000.0


def _overlap_fractions(z):
    """Intersection of the two footprints, as a fraction of the crop, and IoU.

    A UTM pixel is inside the carrier tile exactly when the level-20 cell
    containing it belongs to the tile's child block -- the same definition the
    common-reference mask uses, so the figure and Section V-E cannot disagree.
    Both footprints have the same nominal area, so IoU = f / (2 - f).
    """
    try:
        import healpix_geo
    except Exception:                                     # noqa: BLE001
        return np.nan, np.nan
    parent = int(z["parent_id"])
    ipix = healpix_geo.nested.lonlat_to_healpix(
        np.asarray(z["utm_lon"], dtype=np.float64).ravel(),
        np.asarray(z["utm_lat"], dtype=np.float64).ravel(),
        cfg.LEVEL, ellipsoid="WGS84").astype(np.int64)
    f = float((ipix // cfg.N_CHILDREN == parent).mean())
    return f, f / (2.0 - f)


def fig_footprints(scenes, publish=True, max_panels=8, ncol=4):
    import build_tiles
    shown = [s for s in scenes[:max_panels]
             if build_tiles.tile_path(s).exists()]
    n = len(shown)
    if n == 0:
        print("  fig_utm_crop_footprints: skipped (no tiles under data/tiles)")
        return
    ncol = min(ncol, n)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.5 * ncol, 2.8 * nrow),
                             squeeze=False)
    axes = axes.ravel()

    panels, lim = [], 0.0
    for scene in shown:
        z = np.load(build_tiles.tile_path(scene))
        # circular mean of the hull longitude, safe on either side of the
        # date line and whatever the longitude convention of the file
        hl = np.radians(np.asarray(z["hull_lon"], dtype=np.float64))
        lon0 = float(np.degrees(np.arctan2(np.sin(hl).mean(), np.cos(hl).mean())))
        lat0 = float(np.mean(z["hull_lat"]))
        hx, hy = _local_km(z["hull_lon"], z["hull_lat"], lon0, lat0)
        # close the hull ring
        hx, hy = np.append(hx, hx[0]), np.append(hy, hy[0])
        lon, lat = z["utm_lon"], z["utm_lat"]
        bx = np.concatenate([lon[0, :], lon[:, -1], lon[-1, ::-1], lon[::-1, 0]])
        by = np.concatenate([lat[0, :], lat[:, -1], lat[-1, ::-1], lat[::-1, 0]])
        sx, sy = _local_km(bx, by, lon0, lat0)
        frac, iou = _overlap_fractions(z)
        panels.append((scene, hx, hy, sx, sy, frac, iou))
        lim = max(lim, np.abs(hx).max(), np.abs(hy).max(),
                  np.abs(sx).max(), np.abs(sy).max())
    lim = float(np.ceil(lim * 1.08))
    # A level-10 tile is 9 km across its bounding box, so no footprint can
    # reach further than ~7 km from its own centre; a larger limit means the
    # two footprints are drawn in different frames and the figure is wrong.
    if lim > 12.0:
        raise RuntimeError(
            f"fig_utm_crop_footprints: a footprint extends {lim:.0f} km from "
            "the tile centre; the tile hull and the UTM crop are not in the "
            "same longitude frame (check _local_km).")

    for ax, (scene, hx, hy, sx, sy, frac, iou) in zip(axes, panels):
        ax.fill(hx, hy, color="#0072B2", alpha=0.75, edgecolor="#023d63",
                linewidth=0.7, zorder=2)
        ax.plot(sx, sy, color="#D55E00", linewidth=1.6, zorder=3)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_title(scene.replace("region__", "").replace("__", " / "),
                     fontsize=7.5, pad=3)
        if np.isfinite(frac):
            ax.text(0.03, 0.03, f"∩ {100*frac:.0f}%  IoU {iou:.2f}",
                    transform=ax.transAxes, fontsize=6.5, va="bottom",
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none",
                              alpha=0.8))
        ax.tick_params(labelsize=6, length=2)
        ax.grid(alpha=0.2, linewidth=0.4)
    for ax in axes[n:]:
        ax.axis("off")
    for i, ax in enumerate(axes[:n]):
        if i % ncol:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel("km", fontsize=7)
        if i < n - ncol:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("km", fontsize=7)

    handles = [plt.Line2D([], [], color="#0072B2", linewidth=6,
                          label="HEALPix carrier tile (level-20 cell centres)"),
               plt.Line2D([], [], color="#D55E00", linewidth=1.6,
                          label=f"equal-area UTM square ({cfg.UTM_SIDE_PX}"
                                r"$^2$ px)")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               fontsize=7.5, bbox_to_anchor=(0.5, -0.015))
    fig.suptitle("Footprints in a local metric frame, common scale for every "
                 "panel", fontsize=8.5, y=1.0)
    _save(fig, "fig_utm_crop_footprints", publish)
    fr = [p[5] for p in panels if np.isfinite(p[5])]
    if fr:
        print(f"    intersection over the crop: {100*np.median(fr):.1f}% median "
              f"[{100*min(fr):.1f}, {100*max(fr):.1f}]")


# Natural Earth 1:110m coastline (public domain), read once with cartopy 0.24
# and stored next to this script as lon/lat polylines separated by NaN, so the
# map needs no cartographic package (2026-11-23: without coastlines the
# figure did not read as a world map).
COASTLINE = Path(__file__).resolve().parent / "ne_110m_coastline.npz"


def fig_region_map(index, publish=True):
    if "lat" not in index:
        # the tiles index lives with the tiles; the site table holds the same
        # anchors and classes
        import region_sites
        index = region_sites.load_sites()
    # Drawn at column width, like Figs. 5 and 6: drawn at 9 in and scaled by
    # LaTeX, its text printed at about 2.5 pt. Equal aspect: a plate carree.
    fig, ax = plt.subplots(figsize=(COLUMN_IN, 2.15))
    if COASTLINE.exists():
        c = np.load(COASTLINE)
        ax.plot(c["lon"], c["lat"], color="0.6", linewidth=0.35, zorder=1)
    marker = {"agriculture": "o", "forest": "^", "urban": "s", "water": "D"}
    for cls, g in index.groupby("scene_class"):
        ax.scatter(g.lon, g.lat, s=11, label=cls, marker=marker.get(cls, "o"),
                   color=CLASS_COLOR.get(cls, "0.4"),
                   edgecolor="black", linewidth=0.3, zorder=3)
    for lat in (cfg.EQUATORIAL_LAT_DEG, -cfg.EQUATORIAL_LAT_DEG):
        ax.axhline(lat, color="grey", linestyle=":", linewidth=0.7)
    # in the South Pacific, clear of land and of the regions; the caption
    # says what the line is
    ax.text(-176, -cfg.EQUATORIAL_LAT_DEG + 3, r"$|\mathrm{lat}|=41.81^\circ$",
            fontsize=5.5, color="0.35")
    ax.set_xlim(-180, 180)
    ax.set_ylim(-70, 75)
    ax.set_aspect("equal")
    ax.set_xticks(range(-150, 181, 50))
    ax.set_yticks(range(-60, 61, 30))
    ax.set_xlabel("Longitude (deg)")
    ax.set_ylabel("Latitude (deg)")
    ax.grid(alpha=0.25, linewidth=0.4)
    ax.legend(ncol=4, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.34),
              handletextpad=0.2, columnspacing=1.0)
    _save(fig, "fig_region_map", publish)


def fig_latitude(hpx, utm, scenes, codecs, rmse_col, index, publish=True):
    if "abs_lat" not in index:
        return
    lat = index.set_index("scene")["abs_lat"].to_dict()
    intrinsic = ratios_per_target(hpx, utm, scenes, codecs, rmse_col, gamma=1.0)
    targets = [t for t in cfg.TARGET_RMSE
               if len(intrinsic.get(("rmse", t), {})) >= cfg.MIN_SCENES]
    if not targets:
        return
    fig, axes = plt.subplots(1, len(targets), figsize=(3.2 * len(targets), 3.4),
                             sharey=True)
    axes = np.atleast_1d(axes)
    for ax, t in zip(axes, targets):
        d = intrinsic[("rmse", t)]
        xs = [lat.get(s, np.nan) for s in d]
        ys = list(d.values())
        ax.scatter(xs, ys, s=26, color="#0072B2", edgecolor="black", linewidth=0.3)
        ax.axvline(cfg.EQUATORIAL_LAT_DEG, color="grey", linestyle=":")
        ax.axhline(1.0, color="grey", linestyle="--", linewidth=1)
        sp = st.spearman(xs, ys)
        ax.set_title(f"RMSE {t:g}\n" + rf"$\rho$={sp['rho']:.2f}, p={sp['p']:.3f}",
                     fontsize=9)
        ax.set_xlabel("|latitude| (deg)")
        ax.set_yscale("log")
    axes[0].set_ylabel(r"intrinsic HPX/UTM size ratio ($\gamma=1$)")
    _save(fig, "fig_latitude_effect", publish)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metric", choices=["self", "common"], default="self")
    ap.add_argument("--no-publish", action="store_true")
    ap.add_argument("--footprint-regions", nargs="*", default=None)
    ap.add_argument("--footprint-panels", type=int, default=8)
    args = ap.parse_args(argv)

    hpx, utm, scenes, codecs, rmse_col, index = _load(args.metric)
    publish = not args.no_publish
    print(f"{len(scenes)} regions; figures -> {cfg.FIGURES_DIR}"
          + (f" and {cfg.TEX_FIGURES}" if publish else ""))

    ratios = ratios_per_target(hpx, utm, scenes, codecs, rmse_col)
    # The boxplots were dropped from the manuscript in revision 6 (review R1:
    # illegible at column width, and Fig. rd_comparison carries the same
    # message). The figure is still produced for the record and the class
    # medians it showed are quoted in Section V-D from the digest, so nothing
    # in the paper depends on it being included.
    fig_ratio_boxplots(ratios, index, publish=False)
    fig_rd_comparison(hpx, utm, scenes, codecs, rmse_col, publish)
    fp = args.footprint_regions or scenes
    fig_footprints([s for s in fp if (cfg.TILE_DIR / f"{s}.npz").exists()],
                   publish, max_panels=args.footprint_panels)
    fig_region_map(index, publish)
    fig_latitude(hpx, utm, scenes, codecs, rmse_col, index, publish)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
