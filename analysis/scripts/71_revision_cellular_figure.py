"""Render the verified donor-level primary and sensitivity ECM-12 contrasts."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2] / "results/major_revision"
OUT = ROOT / "figures"
COLORS = {"Endothelial": "#167279", "Pericytes": "#714F91"}


def read(folder, file):
    return pd.read_csv(ROOT / folder / file, sep="\t")


def panels():
    d = read("nuclear", "paired_donor_scores.tsv")
    s = read("nuclear", "score_contrasts.tsv")
    d = d.query("signature == 'ECM12' and reference == 'Malignant'")
    s = s.query("signature == 'ECM12' and reference == 'Malignant' and omitted.isnull()")
    ext = read("independent_cellular", "gse182109_donor_effects.tsv").query("panel == 'author'")
    ext = ext.rename(columns={"Patient": "donor", "ECM12": "difference"}).replace({"target": {"Endo": "Endothelial"}})
    se = read("independent_cellular", "gse182109_summary.tsv").query("panel == 'author' and score == 'ECM12'")
    se = se.replace({"target": {"Endo": "Endothelial"}})
    rd = read("nuclear", "nuclear_rank_donor_effects.tsv")
    rs = read("nuclear", "nuclear_rank_summary.tsv")
    expr = "reference == 'Malignant' and metric == 'ECM12' and method == 'within_site_depth_bin_matched'"
    return [
        ("A", "GBM-Space · primary cellular comparison", "Mean nuclear z-score difference",
         d.query("method == 'mean_nuclear_z'"), s.query("method == 'mean_nuclear_z'")),
        ("B", "GSE182109 · external replication", "Mean single-cell z-score difference",
         ext, se),
        ("C", "GBM-Space · depth-matched nuclear ranks", "Within-nucleus rank score difference",
         rd.query(expr), rs.query(expr)),
        ("D", "GBM-Space · site pseudobulk ranks", "Pseudobulk percentile rank difference",
         d.query("method == 'pseudobulk_rank'"), s.query("method == 'pseudobulk_rank'")),
    ]


def draw(ax, letter, title, xlabel, donors, stats):
    ax.text(-.07, 1.105, letter, transform=ax.transAxes, ha="left", va="baseline",
            fontweight="bold", fontsize=13)
    ax.set_title(title, loc="left", y=1.105, pad=0, fontweight="semibold")
    ax.axvline(0, color="#89939e", linestyle=(0, (3, 3)), linewidth=.9, zorder=1)
    labels = []
    for (name, color), y in zip(COLORS.items(), (1, 0)):
        d = donors.loc[donors.target.eq(name)].sort_values("donor")
        observed = d.difference.to_numpy()
        row, = stats.loc[stats.target.eq(name)].itertuples()
        if not d.donor.is_unique or len(observed) != row.n_donors:
            raise ValueError(f"{title}: donor denominator mismatch for {name}.")
        np.testing.assert_allclose(observed.mean(), row.mean_difference, atol=1e-10, rtol=0)
        offsets = np.linspace(.075, .205, len(observed))
        ax.scatter(observed, y + offsets, s=22, color=color, alpha=.72,
                   edgecolor="white", linewidth=.35, zorder=2)
        ax.errorbar(row.mean_difference, y - .12,
                    xerr=[[row.mean_difference - row.ci_low], [row.ci_high - row.mean_difference]],
                    fmt="D", color="#1e2936", markersize=4, capsize=3, linewidth=1.35, zorder=3)
        labels.append(f"{name}  (n = {row.n_donors})")
    ax.set(ylim=(-.38, 1.38), yticks=[1, 0], yticklabels=labels, xlabel=xlabel)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.grid(axis="x", color="#e2e8ee", linewidth=.6, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0, pad=7)
    for name in ("left", "right", "top"):
        ax.spines[name].set_visible(False)
    ax.spines["bottom"].set_color("#a7b0b9")


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42,
                         "axes.labelpad": 6, "axes.labelcolor": "#2a3340", "text.color": "#1e2936"})
    fig, grid = plt.subplots(2, 2, figsize=(10.5, 5.65))
    fig.subplots_adjust(left=.18, right=.985, bottom=.20, top=.91, wspace=.53, hspace=.74)
    for ax, spec in zip(grid.flat, panels()):
        draw(ax, *spec)
    legend = fig.legend(handles=[
        Line2D([], [], marker="o", linestyle="", color="#527178", label="One point per donor", markersize=5),
        Line2D([], [], marker="D", linestyle="-", color="#1e2936", label="Mean and 95% donor-bootstrap CI", markersize=4),
    ], ncol=2, loc="lower center", bbox_to_anchor=(.56, .035), frameon=False, handletextpad=.7)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_box = legend.get_window_extent(renderer)
    for ax in grid[-1]:
        if legend_box.overlaps(ax.xaxis.label.get_window_extent(renderer)):
            raise ValueError("The shared legend overlaps a lower panel axis label.")
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "cellular_localization.png", dpi=450, facecolor="white")
    fig.savefig(OUT / "cellular_localization.pdf", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
