"""Summarize independent identity markers and audit available stromal labels."""

import importlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

external = importlib.import_module("75_focused_gse182109_cellular")
OUT = external.OUT
NUCLEAR = OUT.parent / "nuclear"


def main():
    panels = external.MARKERS
    genes = [gene for group in panels.values() for gene in group]
    assert not (set(genes) & set(external.geo.helper.load_sets()["ECM12"]))
    space = pd.read_csv(OUT / "gbmspace_pericyte_identity_markers.tsv", sep="\t")
    space = space.rename(columns={"compartment": "population", "n_nuclei": "n_cells"})
    gse = pd.read_csv(OUT / "gse182109_marker_detection.tsv", sep="\t").query("panel == 'author'")
    gse["population"] = gse.arm.replace({"Glioma": "Malignant", "Endo": "Endothelial"})
    variables = ["mean_logCP10K", "fraction_detected"]
    parts = []
    for cohort, table in [("GBM-Space", space), ("GSE182109", gse)]:
        donors = table[table.gene.isin(genes)].groupby(
            ["population", "gene", "donor"], as_index=False)[variables].mean()
        parts.append(donors.assign(cohort=cohort))
    indicators = pd.concat(parts, ignore_index=True)
    centers = indicators.groupby(["cohort", "population", "gene"], as_index=False).agg(
        n_donors=("donor", "nunique"), mean_logCP10K=("mean_logCP10K", "mean"),
        fraction_detected=("fraction_detected", "mean"))
    indicators.to_csv(OUT / "independent_identity_marker_donor_data.tsv", sep="\t", index=False)
    centers.to_csv(OUT / "independent_identity_marker_figure_data.tsv", sep="\t", index=False)

    atlas_labels = pd.read_csv(NUCLEAR / "strata.tsv", sep="\t")
    geo_labels = pd.read_csv(external.geo.SOURCE, sep="\t", low_memory=False)
    geo_labels = geo_labels[geo_labels.Type.eq("GBM") & geo_labels.Grade.astype(str).eq("IV")]
    tables = [
        atlas_labels.groupby(["compartment", "detail"], dropna=False, as_index=False).agg(
            n_profiles=("n_cells", "sum"), n_donors=("donor", "nunique")).rename(
            columns={"compartment": "population", "detail": "subpopulation"}).assign(cohort="GBM-Space"),
        geo_labels.groupby(["Assignment", "SubAssignment"], dropna=False, as_index=False).agg(
            n_profiles=("Patient", "size"), n_donors=("Patient", "nunique")).rename(
            columns={"Assignment": "population", "SubAssignment": "subpopulation"}).assign(cohort="GSE182109")
    ]
    pd.concat(tables, ignore_index=True).to_csv(OUT / "stromal_source_label_inventory.tsv",
                                               sep="\t", index=False)

    fig, axes = plt.subplots(2, 1, figsize=(11, 5.3), layout="constrained")
    order = ["Pericytes", "VLMC", "Endothelial", "Malignant"]
    vmax = centers.mean_logCP10K.max()
    for ax, cohort, letter in zip(axes, ["GBM-Space", "GSE182109"], "AB"):
        d = centers[centers.cohort.eq(cohort)].copy()
        populations = [label for label in order if label in set(d.population)]
        missing = [gene for gene in genes if gene not in set(d.gene)]
        x = d.gene.map({gene: i for i, gene in enumerate(genes)})
        y = d.population.map({label: i for i, label in enumerate(populations)})
        dot = ax.scatter(x, y, s=125*d.fraction_detected, c=d.mean_logCP10K,
                         cmap="viridis", vmin=0, vmax=vmax)
        for gene in missing:
            ax.scatter([genes.index(gene)] * len(populations), range(len(populations)),
                       marker="x", s=18, color="#6d7782")
        ax.set_xticks(range(len(genes)), genes, rotation=35, ha="right")
        donor_labels = d.groupby("population").n_donors.first()
        ax.set_yticks(range(len(populations)), [f"{k} (n={donor_labels[k]})" for k in populations])
        ax.set_ylim(len(populations)-.5, -.5)
        ax.set_xlim(-.5, len(genes)-.5)
        ax.set_title(f"{letter}  {cohort}", loc="left", fontweight="bold", pad=20)
        start = 0
        for label, members in panels.items():
            end = start + len(members)
            ax.text((start+end-1)/2, 1.02, label.replace("_", " "),
                    transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=8)
            if start:
                ax.axvline(start-.5, color="#d4dbe1", lw=.65)
            start = end
    fig.colorbar(dot, ax=axes, location="right", shrink=.85, label="Mean log₂(CP10K + 1)")
    for fraction in (.10, .50, .90):
        axes[-1].scatter([], [], s=125*fraction, color="#566673", label=f"{fraction:.0%}")
    axes[-1].scatter([], [], marker="x", s=18, color="#6d7782", label="Unavailable")
    axes[-1].legend(title="Detected profiles", loc="upper center", bbox_to_anchor=(.50, -.36),
                    ncol=4, frameon=False, fontsize=8)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"independent_pericyte_identity_markers.{ext}", dpi=450, facecolor="white")
    plt.close(fig)
    print(centers.groupby(["cohort", "population"]).n_donors.first().to_string())


if __name__ == "__main__":
    main()
