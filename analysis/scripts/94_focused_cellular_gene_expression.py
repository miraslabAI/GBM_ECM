"""Build donor-level ECM-12 gene tables and figures in GBM-Space and GSE182109."""

import argparse
import importlib
from itertools import product
from pathlib import Path
import tarfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests

prior = importlib.import_module("75_focused_gse182109_cellular")
geo = prior.geo
OUT = prior.OUT
NUCLEAR = OUT.parent / "nuclear"
SPACE_GROUPS = ["Malignant", "Pericytes", "Endothelial", "VLMC", "Myeloid",
                "Vascular-associated", "Lymphocytes", "Astrocytes", "OPCs",
                "Oligodendrocytes", "Neurons (Exc)", "Neurons (Inh)"]
EXTERNAL_GROUPS = ["Glioma", "Pericytes", "Endo"]


def gbm_space(genes):
    sites = pd.read_csv(NUCLEAR / "signature_gene_site_expression.tsv.gz", sep="\t")
    sites = sites.rename(columns={"group": "arm", "site": "specimen",
                                  "mean_nuclear_logCP10K": "mean_logCP10K"})
    sites = sites[sites.arm.isin(SPACE_GROUPS) & sites.gene.isin(genes)].copy()
    missing_groups = set(SPACE_GROUPS) - set(sites.arm)
    if missing_groups:
        strata = pd.read_csv(NUCLEAR / "strata.tsv", sep="\t")
        feature = pd.read_csv(NUCLEAR / "features.tsv", sep="\t")
        unique = feature.SYMBOL.notna() & ~feature.SYMBOL.duplicated(keep=False)
        positions = feature.loc[unique].reset_index().set_index("SYMBOL").loc[genes, "index"].to_numpy()
        selected = strata.compartment.isin(missing_groups)
        strata = strata.loc[selected, ["donor", "site", "compartment", "n_cells"]].reset_index(drop=True)
        with np.load(NUCLEAR / "strata_matrices.npz") as archive:
            log = archive["logsum"][np.ix_(selected, positions)]
            detected = archive["detected"][np.ix_(selected, positions)]
            raw = archive["raw"]
            total = raw.sum(axis=1)[selected]
            counts = raw[np.ix_(selected, positions)]
            del raw
        extra_rows = []
        for (donor, site, group), part in strata.groupby(["donor", "site", "compartment"]):
            idx = part.index
            n_cells = int(part.n_cells.sum())
            for j, gene in enumerate(genes):
                extra_rows.append(dict(donor=donor, specimen=site, arm=group, n_cells=n_cells,
                                       gene=gene, mean_logCP10K=log[idx, j].sum() / n_cells,
                                       fraction_detected=detected[idx, j].sum() / n_cells,
                                       pseudobulk_CPM=1e6 * counts[idx, j].sum() / total[idx].sum()))
        sites = pd.concat([sites, pd.DataFrame(extra_rows)], ignore_index=True)
    sites["panel"] = "author"
    matched = pd.read_csv(NUCLEAR / "paired_site_scores.tsv", sep="\t").query(
        "target == 'Pericytes' and reference == 'Malignant' and "
        "signature == 'ECM12' and method == 'mean_nuclear_z'")
    roster = matched.rename(columns={"site": "specimen", "target_cells": "Pericytes",
                                     "reference_cells": "Malignant"})
    roster["panel"] = "author"
    contributions = pd.read_csv(NUCLEAR / "gene_contributions_by_donor.tsv", sep="\t")
    contributions = contributions.query("target == 'Pericytes'").copy()
    contributions["panel"] = "author"
    expected = matched.groupby("donor").difference.mean()
    observed = contributions.groupby("donor").contribution.sum()
    np.testing.assert_allclose(observed.loc[expected.index], expected, atol=1e-10, rtol=0)
    return sites, roster, contributions


def external_sites(archive_path, genes):
    roster = pd.read_csv(OUT / "gse182109_frozen_annotation_counts.tsv", sep="\t")
    cells = pd.read_csv(geo.SOURCE, sep="\t", index_col=0, low_memory=False)
    cells = cells[cells.Type.eq("GBM") & cells.Grade.astype(str).eq("IV") &
                  cells.Assignment.isin(EXTERNAL_GROUPS)]
    rows = []
    with tarfile.open(archive_path, "r:") as archive:
        triplets = geo.archive_triplets(archive, sorted(roster.GSMID.unique()))
        features = {gsm: prior.genes_in(archive, files[1]) for gsm, files in triplets.items()}
        common = pd.Index(sorted(set.intersection(*(set(feature) for feature in features.values()))))
        keep = common.get_indexer(genes)
        if (keep < 0).any():
            raise ValueError("Incomplete ECM-12 coverage in the shared external transcript universe")
        for gsm, (barcode_file, _, matrix_file) in triplets.items():
            annotated = cells[cells.GSMID.eq(gsm)]
            with geo.open_counts_file(barcode_file, archive) as stream:
                barcodes = pd.Index(pd.read_csv(stream, header=None, dtype=str)[0])
            index = barcodes.get_indexer(annotated.barcode)
            if not barcodes.is_unique or not annotated.barcode.is_unique or (index < 0).any():
                raise ValueError(f"{gsm}: barcode match failed")
            with geo.open_counts_file(matrix_file, archive) as stream:
                raw = mmread(stream).tocsc()[:, index].T.tocsr()
            depth = np.asarray(raw.sum(axis=1)).ravel()
            if (depth <= 0).any():
                raise ValueError(f"{gsm}: empty library")
            columns = pd.Series(features[gsm].index, index=features[gsm]).loc[common].to_numpy()
            counts = raw[:, columns].tocsr()
            lock = counts[:, keep].toarray()
            log_cell = np.log2(1 + 1e4 * lock / depth[:, None])
            concordant = annotated.CopyKatPrediction.eq(
                np.where(annotated.Assignment.eq("Glioma"), "aneuploid", "diploid"))
            for panel, valid in (("author", np.ones(len(annotated), dtype=bool)),
                                 ("CNV_concordant", concordant.to_numpy())):
                for arm in EXTERNAL_GROUPS:
                    mask = valid & annotated.Assignment.eq(arm).to_numpy()
                    if not mask.any():
                        continue
                    pool = np.asarray(counts[mask].sum(axis=0)).ravel()
                    ranks = (rankdata(pool)[keep] - 1) / (len(common) - 1)
                    for j, gene in enumerate(genes):
                        rows.append(dict(panel=panel, donor=annotated.Patient.iloc[0],
                                         specimen=gsm, arm=arm, gene=gene, n_cells=int(mask.sum()),
                                         mean_logCP10K=log_cell[mask, j].mean(),
                                         fraction_detected=(lock[mask, j] > 0).mean(),
                                         pseudobulk_CPM=1e6 * pool[keep[j]] / depth[mask].sum(),
                                         percentile_rank=ranks[j]))
            print(f"Processed external specimen {gsm}", flush=True)
    sites = pd.DataFrame(rows)
    roster = roster.query("target == 'Pericytes'").rename(
        columns={"Patient": "donor", "GSMID": "specimen"})
    matched = pair_sites(sites, roster, "Glioma")
    matched["contribution"] = (matched.percentile_rank_target - matched.percentile_rank_reference) / len(genes)
    contributions = matched.groupby(["panel", "donor", "gene"], as_index=False).contribution.mean()
    observed = contributions.groupby(["panel", "donor"]).contribution.sum()
    expected = pd.read_csv(OUT / "gse182109_donor_effects.tsv", sep="\t").query(
        "target == 'Pericytes' and score == 'ECM12' and method == 'pseudobulk_rank'")
    expected = expected.set_index(["panel", "donor"]).difference
    pd.testing.assert_index_equal(observed.index.sort_values(), expected.index.sort_values())
    np.testing.assert_allclose(observed.loc[expected.index], expected, atol=1e-10, rtol=0)
    return sites, roster, contributions


def pair_sites(sites, roster, reference):
    keys = ["panel", "donor", "specimen"]
    a = sites[sites.arm.eq("Pericytes")].drop(columns="arm")
    b = sites[sites.arm.eq(reference)].drop(columns="arm")
    pair = a.merge(b, on=keys + ["gene"], suffixes=("_target", "_reference"), validate="one_to_one")
    pair = roster[keys + ["Pericytes", reference]].merge(pair, on=keys, validate="one_to_many")
    if len(pair) != len(roster) * sites.gene.nunique():
        raise ValueError("Incomplete paired gene profiles")
    if not (pair.Pericytes.eq(pair.n_cells_target) & pair[reference].eq(pair.n_cells_reference)).all():
        raise ValueError("Frozen contrast changed its annotational counts")
    return pair


def summarize(donors):
    rng = np.random.default_rng(9401)
    rows = []
    for (panel, gene), part in donors.groupby(["panel", "gene"]):
        x = part.log2_cpm_plus_1_difference.to_numpy()
        n = len(x)
        row = dict(panel=panel, gene=gene, n_donors=n, n_positive=int((x > 0).sum()),
                   log2_cpm_plus_1_difference=x.mean(), contribution=part.contribution.mean())
        if n >= 5:
            ci = np.quantile(rng.choice(x, (20000, n), replace=True).mean(axis=1), [.025, .975])
            signs = np.array(list(product([-1, 1], repeat=n)))
            p = np.mean(np.abs(signs @ x) >= abs(x.sum()) - 1e-12)
            row.update(ci_low=ci[0], ci_high=ci[1], p_sign_flip=p)
        rows.append(row)
    table = pd.DataFrame(rows)
    for _, part in table.groupby("panel"):
        valid = part.p_sign_flip.dropna()
        if not valid.empty:
            table.loc[valid.index, "fdr_bh"] = multipletests(valid, method="fdr_bh")[1]
    return table


def figure(cohort, genes, groups, dots, donor, summary, contribution_units):
    dots = dots.query("panel == 'author'").set_index(["arm", "gene"])
    donors = donor.query("panel == 'author'").pivot(index="gene", columns="donor",
                                                     values="log2_cpm_plus_1_difference").loc[genes]
    effects = summary.query("panel == 'author'").set_index("gene").loc[genes]
    width = 15 if len(groups) > 6 else 12.5
    fig, axes = plt.subplots(1, 3, figsize=(width, 5.4), layout="constrained",
                             gridspec_kw={"width_ratios": [max(1.05, .16*len(groups)), 1.65, 1]})
    a, b, c = axes
    xs, ys, expression, sizes = [], [], [], []
    for i, group in enumerate(groups):
        for j, gene in enumerate(genes):
            if (group, gene) in dots.index:
                row = dots.loc[(group, gene)]
                xs.append(i)
                ys.append(j)
                expression.append(row.mean_logCP10K)
                sizes.append(row.fraction_detected)
    dot = a.scatter(xs, ys, c=expression, s=np.array(sizes)*155, cmap="viridis")
    a.set_xticks(range(len(groups)), ["Endothelial" if g == "Endo" else g for g in groups],
                 rotation=45, ha="right")
    a.set_yticks(range(len(genes)), genes)
    a.set_ylim(len(genes)-.5, -.5)
    fig.colorbar(dot, ax=a, location="bottom", shrink=.85, pad=.20,
                 label="Mean per-cell log₂(CP10K + 1)")
    for fraction in [.10, .50, .90]:
        a.scatter([], [], s=155*fraction, color="#607080", label=f"{fraction:.0%}")
    a.legend(title="Cells detected", loc="upper center", bbox_to_anchor=(.5, -.43),
             ncol=3, fontsize=8, title_fontsize=8, frameon=False)
    limit = max(abs(donors.to_numpy()).max(), 1)
    heat = b.imshow(donors, aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(0, -limit, limit))
    b.set_xticks(range(donors.shape[1]), donors.columns, rotation=45, ha="right", fontsize=8)
    b.set_yticks(range(len(genes)), genes)
    fig.colorbar(heat, ax=b, location="bottom", shrink=.85, pad=.20,
                 label="Paired log₂(CPM + 1) difference")
    values = effects.contribution.to_numpy()
    c.barh(range(len(values)), values, color=np.where(values >= 0, "#167279", "#ae5739"))
    c.axvline(0, color="#53606c", lw=.65)
    c.set_yticks(range(len(genes)), genes)
    c.set_ylim(len(genes)-.5, -.5)
    c.set_xlabel(contribution_units)
    for ax, title in zip(axes, ["A  Cellular expression", "B  Paired donor pseudobulk",
                                 "C  Contribution to ECM-12"]):
        ax.set_title(title, loc="left", fontsize=11, fontweight="bold", pad=10)
    fig.suptitle(cohort, fontweight="bold", fontsize=13)
    for ext in ["png", "pdf"]:
        fig.savefig(OUT / f"cellular_gene_expression_{cohort}.{ext}", dpi=450, facecolor="white")
    plt.close(fig)


def outputs(cohort, genes, groups, reference, data, contribution_units):
    sites, roster, contributions = data
    sites = sites.copy()
    pair = pair_sites(sites, roster, reference)
    pair["log2_cpm_plus_1_difference"] = np.log2(1 + pair.pseudobulk_CPM_target) - np.log2(
        1 + pair.pseudobulk_CPM_reference)
    donor = pair.groupby(["panel", "donor", "gene"], as_index=False).agg(
        log2_cpm_plus_1_difference=("log2_cpm_plus_1_difference", "mean"),
        n_specimens=("specimen", "size"))
    donor = donor.merge(contributions[["panel", "donor", "gene", "contribution"]],
                        on=["panel", "donor", "gene"], validate="one_to_one", how="left")
    if donor.contribution.isna().any():
        raise ValueError("Incomplete score contributions")
    metrics = ["mean_logCP10K", "fraction_detected"]
    dots = sites[sites.n_cells.ge(10)].groupby(
        ["panel", "arm", "gene", "donor"], as_index=False)[metrics].mean()
    dots = dots.groupby(["panel", "arm", "gene"], as_index=False).agg(
        n_donors=("donor", "size"), mean_logCP10K=("mean_logCP10K", "mean"),
        fraction_detected=("fraction_detected", "mean"))
    summary = summarize(donor)
    for name, table in [("gene_summary", summary), ("donor_gene_effects", donor),
                        ("dot_plot_data", dots), ("site_gene_data", sites)]:
        table.to_csv(OUT / f"{cohort}_{name}.tsv", sep="\t", index=False, na_rep="NA")
    figure(cohort, genes, groups, dots, donor, summary, contribution_units)
    print(summary.query("panel == 'author'").to_string(index=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--gbm-space", action="store_true")
    mode.add_argument("--archive", type=Path)
    args = parser.parse_args()
    genes = geo.helper.load_sets()["ECM12"]
    OUT.mkdir(parents=True, exist_ok=True)
    if args.gbm_space:
        outputs("GBM-Space", genes, SPACE_GROUPS, "Malignant", gbm_space(genes),
                "Mean nuclear z-score contribution")
    else:
        outputs("GSE182109", genes, EXTERNAL_GROUPS, "Glioma", external_sites(args.archive, genes),
                "Mean pseudobulk rank contribution")


if __name__ == "__main__":
    main()
