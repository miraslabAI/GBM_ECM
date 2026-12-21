"""Compare vascular and malignant ECM expression within GBM-Space sampling sites."""

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import issparse
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "data/single_cell/gbm_space/GBM_space_snRNA.h5ad"
OUTPUT = ROOT / "results/reanalysis/gbm_space_site_matched_ecm"
VASCULAR = ("Endothelial", "Pericytes")


def read_release(genes):
    atlas = ad.read_h5ad(INPUT, backed="r")
    try:
        obs = atlas.obs[["donor_id", "site_id"]].copy()
        labels = atlas.obs
        obs["compartment"] = pd.Series(index=obs.index, dtype="object")
        obs.loc[labels.cell_status.eq("Malignant"), "compartment"] = "Malignant"
        tme = labels.cell_status.eq("TME")
        vascular = tme & labels.annotation_coarse.eq("Vascular-associated")
        obs.loc[tme & labels.annotation_coarse.eq("Myeloid"), "compartment"] = "Myeloid"
        for prefix, name in [("Endothelial (", "Endothelial"), ("Pericytes ", "Pericytes")]:
            match = labels.annotation_granular.str.startswith(prefix, na=False)
            obs.loc[vascular & match, "compartment"] = name
        mask = obs.compartment.notna().to_numpy()
        if not obs.index.is_unique or obs.loc[mask, ["donor_id", "site_id"]].isna().any().any():
            raise ValueError("Expected unique nuclei and complete donor/site identifiers.")
        if obs.loc[mask].groupby("site_id", observed=True).donor_id.nunique().max() != 1:
            raise ValueError("Each site must map to one donor.")
        symbols = atlas.var["SYMBOL"].to_numpy()
        columns = []
        for gene in genes:
            ix = np.flatnonzero(symbols == gene)
            if len(ix) != 1:
                raise ValueError(f"Expected one feature for {gene}, found {len(ix)}.")
            columns.append(ix.item())

        pieces = []
        matrix = atlas.X
        for start in range(0, atlas.n_obs, 4096):
            stop = min(start + 4096, atlas.n_obs)
            keep = mask[start:stop]
            if not keep.any():
                continue
            block = matrix[start:stop][keep]
            depth = np.asarray(block.sum(axis=1)).ravel()
            selected = block[:, columns]
            values = selected.toarray() if issparse(selected) else np.asarray(selected)
            if (depth <= 0).any() or not np.isfinite(values).all() or (values < 0).any() or not np.allclose(values, np.round(values)):
                raise ValueError(f"Invalid UMI counts in nuclei {start}:{stop}.")
            normalized = np.log2(1 + values / depth[:, None] * 10000)
            meta = obs.iloc[start:stop].loc[keep].copy()
            pieces.append(meta.join(pd.DataFrame(normalized, columns=genes, index=meta.index)))
            if start % (40 * 4096) == 0:
                print(f"Processed through nucleus {stop:,}", flush=True)
        return pd.concat(pieces, ignore_index=True)
    finally:
        atlas.file.close()


def analyze(cells, genes):
    scale = cells[genes].std()
    if (scale <= 0).any() or not np.isfinite(scale).all():
        raise ValueError("A locked signature gene has invalid or zero variance.")
    group_keys = ["donor_id", "site_id", "compartment"]
    groups = cells.groupby(group_keys, observed=True)
    group_counts = groups.size().rename("n_nuclei")
    # Standardize with the same compartment pool as script 43. Because the
    # transformation is linear, it can be applied to the site means.
    z = (groups[genes].mean() - cells[genes].mean()) / scale
    scores = {"ECM_12": genes, "ECM_without_FN1": [gene for gene in genes if gene != "FN1"]}
    group_scores = pd.DataFrame({key: z[members].mean(axis=1) for key, members in scores.items()})
    group_scores = group_scores.join(group_counts)
    rng = np.random.default_rng(4481)
    site_tables, donor_tables, summaries = [], [], []
    for threshold in (10, 5, 20):
        eligible = group_scores.loc[group_scores.n_nuclei.ge(threshold)].unstack("compartment")
        for compartment in VASCULAR:
            pair = eligible.reindex(columns=pd.MultiIndex.from_product(
                [[*scores, "n_nuclei"], ["Malignant", compartment]]
            ))
            valid = pair[("n_nuclei", "Malignant")].notna() & pair[("n_nuclei", compartment)].notna()
            pair = pair.loc[valid]
            for signature in scores:
                differences = pair[(signature, compartment)] - pair[(signature, "Malignant")]
                site_table = differences.rename("difference").reset_index().assign(
                    compartment=compartment, signature=signature, minimum_nuclei=threshold,
                    n_malignant=pair[("n_nuclei", "Malignant")].to_numpy(),
                    n_vascular=pair[("n_nuclei", compartment)].to_numpy(),
                )
                site_tables.append(site_table)
                donor_table = site_table.groupby("donor_id", observed=True).difference.agg(
                    mean_difference="mean", n_matched_sites="size"
                ).reset_index()
                donor_tables.append(donor_table.assign(compartment=compartment, signature=signature,
                                                       minimum_nuclei=threshold))
                delta = donor_table.mean_difference.to_numpy()
                record = dict(minimum_nuclei=threshold, signature=signature, compartment=compartment,
                              n_matched_sites=len(site_table), n_paired_tumors=len(delta),
                              n_positive=int((delta > 0).sum()), mean_difference=np.nan,
                              ci_low=np.nan, ci_high=np.nan, p_wilcoxon=np.nan)
                if len(delta):
                    record["mean_difference"] = delta.mean()
                if len(delta) >= 5:
                    boot = rng.choice(delta, size=(20000, len(delta)), replace=True).mean(axis=1)
                    record.update(ci_low=np.quantile(boot, .025), ci_high=np.quantile(boot, .975),
                                  p_wilcoxon=wilcoxon(delta).pvalue if delta.any() else 1.0)
                summaries.append(record)
    out = pd.DataFrame(summaries)
    out["p_adjusted"] = (out.p_wilcoxon * len(VASCULAR)).clip(upper=1)
    return group_scores, pd.concat(site_tables), pd.concat(donor_tables), out


def main():
    pd.set_option("compute.use_numexpr", False)
    lock = ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv"
    genes = pd.read_csv(lock, sep="\t").sort_values("signature_order").gene.tolist()
    if len(genes) != 12 or len(set(genes)) != 12 or "FN1" not in genes:
        raise ValueError("Expected 12 unique locked genes including FN1.")
    cells = read_release(genes)
    group_scores, sites, donors, summary = analyze(cells, genes)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    group_scores.to_csv(OUTPUT / "site_compartment_scores.tsv", sep="\t")
    sites.to_csv(OUTPUT / "matched_site_effects.tsv", sep="\t", index=False)
    donors.to_csv(OUTPUT / "paired_tumor_effects.tsv", sep="\t", index=False)
    summary.to_csv(OUTPUT / "contrast_summary.tsv", sep="\t", index=False)
    provenance = {
        "source": "https://www.gbmspace.org/",
        "input": INPUT.name,
        "signature": genes,
        "primary": "Locked 12-gene score, 10 nuclei per compartment and site, vascular minus malignant.",
        "sensitivity": "Omit FN1 while keeping the same gene standardization and paired sites. Repeat at 5 and 20 nuclei.",
        "inference": "Average within site and compartment. Average paired site differences within each donor. Test one value per donor. Bonferroni correction across two vascular contrasts per signature and threshold.",
        "n_nuclei_in_scaling_pool": len(cells),
    }
    (OUTPUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(summary.to_string(index=False))
    print(f"Completed. Outputs written to: {OUTPUT}")


if __name__ == "__main__":
    main()
