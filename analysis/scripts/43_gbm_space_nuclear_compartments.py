"""Test locked ECM scores across GBM-Space cell compartments with tumor pairing."""

import json
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import issparse
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/single_cell/gbm_space/GBM_space_snRNA.h5ad"
OUT = ROOT / "results/reanalysis/gbm_space_nuclear_compartments"


def main():
    # Keep large elementwise operations in NumPy and avoid loading another
    # OpenMP runtime through the optional pandas expression accelerator.
    pd.set_option("compute.use_numexpr", False)
    tumor_column = "donor_id"
    comparators = ["Endothelial", "Myeloid", "Pericytes"]
    endpoints = ["MMP2", "FN1", "MMP9"]
    genes = pd.read_csv(ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv",
                        sep="\t").sort_values("signature_order").gene.tolist()
    if len(genes) != 12 or len(set(genes)) != 12:
        raise ValueError("Expected 12 locked signature genes.")
    obj = ad.read_h5ad(DATA, backed="r")
    try:
        matrix = obj.X
        names = obj.var["SYMBOL"].to_numpy()
        columns = []
        for gene in genes:
            match = np.flatnonzero(names == gene)
            if len(match) != 1:
                raise ValueError(f"Expected exactly one feature for {gene}, found {len(match)}.")
            columns.append(match.item())
        obs = obj.obs[[tumor_column, "cell_status", "annotation_coarse", "annotation_granular"]].copy()
        obs["group"] = pd.Series(index=obs.index, dtype="object")
        obs.loc[obs.cell_status.eq("Malignant"), "group"] = "Malignant"
        tme = obs.cell_status.eq("TME")
        vascular = tme & obs.annotation_coarse.eq("Vascular-associated")
        obs.loc[tme & obs.annotation_coarse.eq("Myeloid"), "group"] = "Myeloid"
        obs.loc[vascular & obs.annotation_granular.str.startswith("Endothelial (", na=False), "group"] = "Endothelial"
        obs.loc[vascular & obs.annotation_granular.str.startswith("Pericytes ", na=False), "group"] = "Pericytes"
        if set(obs.group.dropna()) != {"Malignant", *comparators}:
            raise ValueError("Missing expected cell compartments.")
        mask = obs.group.notna().to_numpy() & obs[tumor_column].notna().to_numpy()
        tables = []
        for start in range(0, obj.n_obs, 4096):
            end = min(start + 4096, obj.n_obs)
            local = mask[start:end]
            if not local.any():
                continue
            block = matrix[start:end][local]
            selected = block[:, columns]
            values = selected.toarray() if issparse(selected) else np.asarray(selected)
            meta = obs.iloc[start:end].loc[local, [tumor_column, "group"]]
            depth = np.asarray(block.sum(axis=1)).ravel()
            if (depth <= 0).any() or (values < 0).any() or not np.allclose(values, np.round(values)):
                raise ValueError("The selected matrix is inconsistent with nonnegative raw counts.")
            values = np.log2(1 + values / depth[:, None] * 10000)
            if not np.isfinite(values).all():
                raise ValueError("Nonfinite values in selected genes.")
            tables.append(meta.join(pd.DataFrame(values, columns=genes, index=meta.index)))
            if start % (40 * 4096) == 0:
                print(f"Processed through nucleus {end:,}", flush=True)
        data = pd.concat(tables, ignore_index=True)
        n_observations = obj.n_obs
    finally:
        obj.file.close()

    scale = data[genes].std()
    if (scale <= 0).any():
        raise ValueError("A signature gene is constant.")
    data["ECM"] = ((data[genes] - data[genes].mean()) / scale).mean(axis=1)
    grouped = data.groupby([tumor_column, "group"], observed=True)
    endpoints = ["ECM", *endpoints]
    means = grouped[endpoints].mean().assign(n_cells=grouped.size())
    rows = []
    rng = np.random.default_rng(412)
    for minimum in (10, 5, 20):
        for endpoint in endpoints:
            wide = means.loc[means.n_cells.ge(minimum), endpoint].unstack().reindex(
                columns=["Malignant", *comparators]
            )
            for group in comparators:
                delta = (wide[group] - wide["Malignant"]).dropna().to_numpy()
                row = dict(minimum=minimum, endpoint=endpoint, compartment=group, paired_tumors=len(delta))
                if len(delta):
                    row.update(mean_difference=delta.mean(), n_positive=int((delta > 0).sum()))
                if len(delta) >= 5:
                    boot = rng.choice(delta, size=(20000, len(delta)), replace=True).mean(axis=1)
                    row.update(ci_low=np.quantile(boot, .025), ci_high=np.quantile(boot, .975),
                               p_wilcoxon=wilcoxon(delta).pvalue if delta.any() else 1.0)
                rows.append(row)
    effects = pd.DataFrame(rows)
    family_size = np.where(effects.endpoint.eq("ECM"), len(comparators), 3 * len(comparators))
    effects["p_bonferroni"] = (effects.p_wilcoxon * family_size).clip(upper=1)
    OUT.mkdir(parents=True, exist_ok=True)
    means.to_csv(OUT / "tumor_compartment_means.tsv", sep="\t")
    effects.to_csv(OUT / "paired_compartment_effects.tsv", sep="\t", index=False)
    provenance = {
        "source": "https://www.gbmspace.org/",
        "archive": "GBM_space_snRNA.tar.gz",
        "source_nuclei": n_observations,
        "selected_nuclei": len(data),
        "cell_assignment": "Author cell_status for malignant nuclei. TME coarse annotation for myeloid and vascular-associated cells, then granular endothelial and pericyte labels within the vascular-associated compartment.",
        "tumor_field": tumor_column,
        "signature": genes,
        "contrast": "Comparator minus malignant within tumor. Each tumor contributes one mean per compartment.",
        "score": "Mean of gene z-scores across the selected compartments. Raw-count input is library size normalized and log2 transformed.",
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    primary = effects.query("minimum == 10 and endpoint == 'ECM'")
    fig, ax = plt.subplots(figsize=(6.2, 2.8), layout="constrained")
    for i, row in enumerate(primary.itertuples()):
        ax.hlines(i, row.ci_low, row.ci_high, color="#216E79")
        ax.plot(row.mean_difference, i, "o", color="#216E79")
    ax.set_yticks(range(len(primary)), [f"{r.compartment} (n={r.paired_tumors})" for r in primary.itertuples()])
    ax.invert_yaxis()
    ax.axvline(0, color=".5", ls="--")
    ax.set_xlabel("ECM score difference vs malignant cells (95% CI)")
    ax.set_title("GBM-Space cell compartments", loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    for suffix in ("pdf", "png"):
        fig.savefig(OUT / f"gbm_space_compartment_contrasts.{suffix}", dpi=300)
    plt.close(fig)
    print(json.dumps(provenance, indent=2))
    print(effects.query("minimum == 10").to_string(index=False))


if __name__ == "__main__":
    main()
