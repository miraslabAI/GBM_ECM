"""Contrast pericytes with separately annotated populations within GBM-Space sites."""

import importlib

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


state = importlib.import_module("67_revision_cell_states")
OUT = state.OUT.parent / "focused_revision"


def main():
    b = state.bench
    strata = pd.read_csv(state.OUT / "strata.tsv", sep="\t")
    masks, _ = state.definitions(strata)
    needed = ["Pericytes", "Endothelial", "VLMC", "MES", "Malignant"]
    genes = b.load_sets()["ECM12"]
    meta, scores = state.matrices(strata, {key:masks[key] for key in needed}, genes)
    state.verify_baseline(meta, scores)
    nuclear = pd.read_csv(state.OUT / "gene_contributions_by_donor.tsv", sep="\t")
    ranked = nuclear.loc[nuclear.target.eq("Pericytes")].groupby("gene").gene_standardized_difference.mean()
    panels = {"ECM12": [], "without_FN1_COL1A1": ["FN1", "COL1A1"], "without_top3": ranked.nlargest(3).index.tolist()}
    rng = np.random.default_rng(7601)
    rows, donors, sites = [], [], []
    for method, matrix in scores.items():
        for ref in needed[1:]:
            for minimum in (10, 20):
                by_donor, pairs, delta = b.donor_difference(meta, matrix, "Pericytes", ref, minimum)
                for panel, omit in panels.items():
                    columns = [i for i, g in enumerate(genes) if g not in omit]
                    effect = by_donor.iloc[:, columns].mean(axis=1)
                    key = dict(method=method, reference=ref, min_cells=minimum, panel=panel,
                               omitted=";".join(omit))
                    rows.append(key | dict(n_sites=len(pairs)) | b.inference(effect, rng))
                    donors.extend(dict(donor=donor, difference=value) | key for donor, value in effect.items())
                    sites.extend(pairs[["donor","site","n_cells_a","n_cells_b"]].assign(
                        difference=delta[:,columns].mean(axis=1), **key).to_dict("records"))
    summary = pd.DataFrame(rows)
    use = summary.min_cells.eq(10) & summary.panel.eq("ECM12") & summary.p_wilcoxon.notna()
    for _, idx in summary.loc[use].groupby("method").groups.items():
        summary.loc[idx,"p_BH"] = multipletests(summary.loc[idx,"p_wilcoxon"],method="fdr_bh")[1]
    for name,value in (("summary",summary),("donor",pd.DataFrame(donors)),("site",pd.DataFrame(sites))):
        value.to_csv(OUT/f"gbmspace_pericyte_specificity_{name}.tsv",sep="\t",index=False)
    print(summary.loc[summary.min_cells.eq(10)&summary.panel.eq("ECM12")].to_string(index=False))


if __name__ == "__main__":
    main()
