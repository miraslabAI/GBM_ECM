"""Compare annotated GBM-Space cell states within specimens and summarize by donor."""

import importlib
from itertools import chain

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests


bench = importlib.import_module("52_revision_nuclear_benchmark")
OUT = bench.OUT


def definitions(strata):
    malignant = strata.compartment.eq("Malignant")
    masks = {name: strata.compartment.eq(name) for name in bench.MAIN}
    states = sorted(strata.loc[malignant, "detail"].unique())
    masks.update({state: malignant & strata.detail.eq(state) for state in states})
    masks["NPC1_or_NPC2"] = malignant & strata.detail.isin(["NPC1", "NPC2"])
    comparisons = [("malignant_state", "MES", state) for state in
                   ["AC", "OPC", "NPC1_or_NPC2", "Cycling cells", "AC, MES", "NPC, MES", "NPC1, OPC", "OPC, NPC2"]]
    for parent in ("Endothelial", "Pericytes", "VLMC", "Myeloid"):
        in_parent = strata.compartment.eq(parent)
        for label in sorted(strata.loc[in_parent, "detail"].unique()):
            family = "myeloid_vs_malignant" if parent == "Myeloid" else "vascular_stromal_vs_malignant"
            masks[label] = in_parent & strata.detail.eq(label)
            comparisons.append((family, label, "Malignant"))
            if parent == "Pericytes" and label == "Pericytes 1":
                comparisons.append(("within_vascular_compartment", label, "Pericytes 2"))
            if parent == "Endothelial":
                reference = "Other " + parent + " excluding " + label
                masks[reference] = in_parent & ~masks[label]
                comparisons.append(("within_vascular_compartment", label, reference))
    return masks, comparisons


def matrices(strata, masks, genes):
    features = pd.read_csv(OUT / "features.tsv", sep="\t")
    valid = features.SYMBOL.notna() & ~features.SYMBOL.duplicated(keep=False)
    with np.load(OUT / "strata_matrices.npz") as data:
        logsum = data["logsum"]
        log_square = data["log_square"][1]
        raw = data["raw"]
    pool = strata.compartment.isin(bench.MAIN)
    n = strata.loc[pool, "n_cells"].sum()
    sums = logsum[pool].sum(axis=0, dtype=np.float64)
    sd = np.sqrt(np.maximum((log_square - sums**2 / n) / (n - 1), 0))
    eligible = valid & (sd > 0)
    labels = pd.Index(features.loc[eligible, "SYMBOL"])
    target = labels.get_indexer(genes)
    if len(genes) != 12 or (target < 0).any() or len(set(genes)) != 12:
        raise ValueError("Unexpected ECM-12 coverage or membership.")
    source = np.flatnonzero(eligible)[target]
    meta, (counts, log_totals) = bench.group_matrices(strata, (raw[:, eligible], logsum[:, source]), masks)
    z = ((log_totals / meta.n_cells.to_numpy()[:, None]) - (sums[source] / n)) / sd[source]
    rank = np.vstack([(rankdata(row)[target] - 1) / (len(labels) - 1) for row in counts])
    return meta, {"mean_nuclear_z": z, "pseudobulk_rank": rank}


def verify_baseline(meta, values):
    table = pd.read_csv(OUT / "score_contrasts.tsv", sep="\t")
    prior = table.loc[table.signature.eq("ECM12") & table.reference.eq("MES_strict")]
    for method, matrix in values.items():
        for target in ("Endothelial", "Pericytes"):
            donor, pairs, _ = bench.donor_difference(meta, matrix, target, "MES")
            row, = prior.loc[prior.target.eq(target) & prior.method.eq(method)].itertuples()
            if (len(donor), len(pairs)) != (row.n_donors, row.n_sites):
                raise ValueError(f"{target} vs MES donor or site counts changed.")
            np.testing.assert_allclose(donor.to_numpy().mean(), row.mean_difference, atol=1e-8, rtol=0)


def main():
    strata = pd.read_csv(OUT / "strata.tsv", sep="\t")
    genes = bench.load_sets()["ECM12"]
    masks, comparisons = definitions(strata)
    meta, values = matrices(strata, masks, genes)
    verify_baseline(meta, values)
    named_scores = {}
    omit_fn1 = [i for i, gene in enumerate(genes) if gene != "FN1"]
    for method, matrix in values.items():
        named_scores[(method, "ECM12")] = matrix.mean(axis=1)
        named_scores[(method, "ECM11_no_FN1")] = matrix[:, omit_fn1].mean(axis=1)
    rng = np.random.default_rng(6701)
    summary, donors, sites = [], [], []
    for family, target, reference in comparisons:
        for threshold in (10, 20):
            pair = bench.pair_indices(meta, target, reference, threshold)
            for (method, signature), score in named_scores.items():
                key = dict(family=family, target=target, reference=reference, min_nuclei=threshold,
                           method=method, signature=signature)
                site = pair[["donor", "site", "n_cells_a", "n_cells_b"]].assign(
                    difference=score[pair.index_a] - score[pair.index_b])
                donor = site.groupby("donor", as_index=False).agg(difference=("difference", "mean"),
                                                                n_sites=("site", "size"))
                summary.append(key | {"n_sites": len(site)} | bench.inference(donor.difference, rng))
                if not donor.empty:
                    donors.extend(donor.assign(**key).to_dict("records"))
                    sites.extend(site.assign(**key).to_dict("records"))
    result = pd.DataFrame(summary)
    main_rows = result.min_nuclei.eq(10) & result.signature.eq("ECM12") & result.p_wilcoxon.notna()
    for keys, indices in result.loc[main_rows].groupby(["family", "method"]).groups.items():
        result.loc[indices, "p_BH_primary"] = multipletests(result.loc[indices, "p_wilcoxon"], method="fdr_bh")[1]
    for suffix, table in zip(("summary", "donor", "site"),
                             (result, pd.DataFrame(donors), pd.DataFrame(sites))):
        table.to_csv(OUT / f"cell_state_comparisons_{suffix}.tsv", sep="\t", index=False)
    used = list(dict.fromkeys(chain.from_iterable((a, b) for _, a, b in comparisons)))
    annotations = meta.loc[meta.group.isin(used)].groupby("group", as_index=False).agg(
        nuclei=("n_cells", "sum"), sites=("site", "nunique"), donors=("donor", "nunique"))
    annotations.to_csv(OUT / "cell_state_comparisons_annotation_coverage.tsv", sep="\t", index=False)
    show = result.min_nuclei.eq(10) & result.signature.eq("ECM12") & result.method.eq("mean_nuclear_z")
    print(result.loc[show, ["family", "target", "reference", "n_donors", "mean_difference", "p_BH_primary"]]
          .to_string(index=False))


if __name__ == "__main__":
    main()
