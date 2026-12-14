#!/usr/bin/env python3
"""Regenerate the completed primary S1 figure and all-transcript sensitivity figure.

All rows in the four independently verified compact tables are plotted. Archived
R log values are used directly, preserving the native ties for Spearman rho.
No input table is modified. Run from any directory with:
    python make_figure_s1.py
or pass --data-dir /path/to/data --output-dir /path/to/exports.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
import numpy as np
import pandas as pd
import scipy
from scipy.stats import gaussian_kde, spearmanr


EXPECTED = {
    "primary_CDS": (21639, 21639, -0.74780355176592339),
    "primary_Promoter": (18606, 18606, -0.39890734476380191),
    "sensitivity_CDS": (42967, 21705, -0.70619189183040498),
    "sensitivity_Promoter": (35965, 19223, -0.519311431573099),
}
Y_COL = "log10_mean_percent_plus_1e_minus_6"
Y_LIM = (-2.4, 2.25)
X_LIM = {"primary": (-0.055, 2.75), "sensitivity": (-0.082, 4.1)}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_checked(path, key):
    d = pd.read_csv(path, sep="\t", float_precision="round_trip")
    n, genes, rho = EXPECTED[key]
    x, y = d.CpG_oe.to_numpy(), d[Y_COL].to_numpy()
    assert len(d) == n and d.gene_id.nunique() == genes
    assert d.included.all() and np.isfinite(x).all() and np.isfinite(y).all()
    assert not d.transcript_id.duplicated().any()
    assert np.all(x >= 0) and np.all((d.mean_percent > 0) & (d.mean_percent <= 100))
    actual_rho = float(spearmanr(x, y).statistic)
    assert abs(actual_rho - rho) < 1e-14
    if key.startswith("primary"):
        assert not d.gene_id.duplicated().any()
    return d, {"records": n, "genes": genes, "native_R_rho": rho,
               "recomputed_rho": actual_rho, "x_range": [float(x.min()), float(x.max())],
               "y_range": [float(y.min()), float(y.max())], "sha256": sha256(path)}


def density_grid(d, scope):
    # Actual full-sample Gaussian KDE, evaluated without dropping outliers.
    # Scott's rule is n**(-1/(d+4)) with d=2; each panel has unit integral.
    xmax = X_LIM[scope][1]
    xs = np.linspace(0, xmax, 240 if scope == "primary" else 320)
    ys = np.linspace(Y_LIM[0], Y_LIM[1], 240)
    xx, yy = np.meshgrid(xs, ys)
    estimator = gaussian_kde(np.vstack([d.CpG_oe, d[Y_COL]]), bw_method="scott")
    grid = np.vstack([xx.ravel(), yy.ravel()])
    zz = np.empty(grid.shape[1])
    for start in range(0, grid.shape[1], 12000):
        stop = min(start + 12000, grid.shape[1])
        zz[start:stop] = estimator(grid[:, start:stop])
    return xx, yy, zz.reshape(xx.shape), {
        "method": "scipy.stats.gaussian_kde, Gaussian kernel, Scott bandwidth rule",
        "bandwidth_factor": float(estimator.factor),
        "bandwidth_covariance": estimator.covariance.tolist(),
        "grid_shape": list(xx.shape),
        "sample_count": len(d),
        "normalization": "Each panel's estimated density has unit integral over the plane.",
        "interpretation": "Descriptive smoothing only; no samples were selected, weighted or omitted for KDE.",
    }


def make_figure(scope, datasets, grids, metadata, levels, output):
    fig = plt.figure(figsize=(10.3, 5.1), facecolor="white")
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, .045], left=.09, right=.945,
                          top=.895, bottom=.16, wspace=.19)
    axes = [fig.add_subplot(gs[0, i]) for i in range(2)]
    cax = fig.add_subplot(gs[0, 2])
    cmap = matplotlib.colormaps["viridis"]
    norm = BoundaryNorm(levels, cmap.N)
    for i, (region, title) in enumerate((("CDS", "CDS"), ("Promoter", "1-kb promoter"))):
        key = scope + "_" + region
        d = datasets[key]
        xx, yy, zz = grids[key]
        ax = axes[i]
        ax.set_axisbelow(True)
        ax.grid(which="major", color="#e3e3e3", lw=.7)
        ax.grid(which="minor", color="#f0f0f0", lw=.4)
        # Keep every observation visible, including isolated values outside the
        # displayed contour levels. Vector points are retained in PDF and SVG.
        ax.scatter(d.CpG_oe, d[Y_COL], s=1.2, color="#4d4d4d", alpha=.12,
                   linewidths=0, zorder=2, rasterized=False)
        ax.contourf(xx, yy, zz, levels=levels, cmap=cmap, norm=norm, alpha=.72, zorder=3)
        ax.contour(xx, yy, zz, levels=levels, cmap=cmap, norm=norm,
                   linewidths=.75, zorder=4)
        ax.set_xlim(*X_LIM[scope])
        ax.set_ylim(*Y_LIM)
        x, y = d.CpG_oe.to_numpy(), d[Y_COL].to_numpy()
        assert np.all((x > ax.get_xlim()[0]) & (x < ax.get_xlim()[1]))
        assert np.all((y > ax.get_ylim()[0]) & (y < ax.get_ylim()[1]))
        metadata[key]["axes_xlim"] = list(ax.get_xlim())
        metadata[key]["axes_ylim"] = list(ax.get_ylim())
        metadata[key]["points_inside_axes"] = len(d)
        ax.xaxis.set_major_locator(MultipleLocator(.5 if scope == "primary" else 1))
        ax.xaxis.set_minor_locator(MultipleLocator(.25 if scope == "primary" else .5))
        ax.xaxis.set_major_formatter(FormatStrFormatter("%g"))
        ax.yaxis.set_major_locator(MultipleLocator(1))
        ax.yaxis.set_minor_locator(MultipleLocator(.5))
        ax.tick_params(which="both", direction="out", width=.6)
        ax.set_xlabel("CpG observed/expected (CpG o/e)", labelpad=7)
        ax.set_title(title, fontsize=14, pad=13)
        ax.text(-.105, 1.085, "AB"[i], fontsize=18, fontweight="bold",
                ha="left", va="center", transform=ax.transAxes)
        n, genes, rho = EXPECTED[key]
        label = rf"$\rho = {rho:.3f}$" + "\n"
        label += f"{n:,} genes" if scope == "primary" else f"{n:,} transcripts\n{genes:,} genes"
        ax.text(.97, .965, label, ha="right", va="top", transform=ax.transAxes,
                fontsize=10.7, linespacing=1.45,
                bbox={"boxstyle":"round,pad=0.25", "facecolor":"white", "alpha":.94,
                      "edgecolor":"none"}, zorder=10)
        for spine in ax.spines.values():
            spine.set_linewidth(.7)
    axes[0].set_ylabel(r"Mean methylation ($\log_{10}$[percent + $10^{-6}$])", labelpad=9)
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                      boundaries=levels, ticks=np.arange(.5, levels[-1] + .01, .5))
    cax.set_title("Density", fontsize=10, pad=11)
    cb.ax.tick_params(labelsize=9, width=.6)
    cb.outline.set_linewidth(.6)
    name = "Figure_S1_corrected" if scope == "primary" else "Figure_S1_all_transcripts_sensitivity"
    for ext in ("pdf", "svg", "png"):
        fig.savefig(output / f"{name}.{ext}", dpi=600, facecolor="white",
                    metadata={"Creator": "make_figure_s1.py"} if ext == "pdf" else None)
    fig.savefig(output / f"{name}_preview.png", dpi=160, facecolor="white")
    plt.close(fig)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=here / "data")
    parser.add_argument("--output-dir", type=Path, default=here)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10,
                         "axes.labelsize":10.5, "xtick.labelsize":9.5, "ytick.labelsize":9.5,
                         "pdf.fonttype":42, "ps.fonttype":42, "svg.fonttype":"none"})
    metadata = {"runtime":{"numpy":np.__version__, "pandas":pd.__version__,
                            "scipy":scipy.__version__, "matplotlib":matplotlib.__version__},
                "scientific_note":"The sensitivity analysis reuses isoforms within genes; its transcript counts are not independent biological replicates.",
                "plotting_note":"All points shown. No x-axis cutoff, subsampling, deduplication or P-value inference is applied.",
                "axis_note":"Different full x extents are necessary for primary and sensitivity figures; both panels within each figure have identical axes. Both figures share y axes and density levels.",
                "density_note":"Gaussian KDE is a display summary. Its unbounded kernels may extend beyond physical data bounds; observed points remain within the verified data ranges."}
    datasets, grids = {}, {}
    for key in EXPECTED:
        datasets[key], metadata[key] = load_checked(args.data_dir / f"S1_{key}_verified_plot_data.tsv.gz", key)
        print(f"Computing full-sample density: {key}, {len(datasets[key]):,} rows", flush=True)
        xx, yy, zz, method = density_grid(datasets[key], key.split("_")[0])
        grids[key] = xx, yy, zz
        metadata[key]["density"] = method
        metadata[key]["density_grid_max"] = float(zz.max())
    max_density = max(z[2].max() for z in grids.values())
    top = np.ceil(max_density * 4) / 4
    levels = np.concatenate(([.05], np.arange(.25, top + .125, .25)))
    metadata["shared_contour_levels"] = levels.tolist()
    for scope in ("primary", "sensitivity"):
        make_figure(scope, datasets, grids, metadata, levels, args.output_dir)
    with (args.output_dir / "figure_s1_render_validation.json").open("w") as f:
        json.dump(metadata, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Finished both figures: PDF, SVG, 600-dpi PNG and preview PNG.", flush=True)


if __name__ == "__main__":
    main()
