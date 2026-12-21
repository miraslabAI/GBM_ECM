"""Compare ECM expression across author-annotated Smart-seq2 compartments."""

import gzip
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/external/GSE131928"
OUT = ROOT / "results/reanalysis/neftel_smartseq2_compartments"
COMPARTMENTS = ["Malignant", "Macrophage", "Oligodendrocyte", "T-cell"]
FOCUS = ["MMP2", "FN1", "MMP9"]


def read_expression(path, genes):
    values = {}
    diagnostic = np.zeros(12)
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        ids = pd.Index(next(stream).rstrip().split("\t")[1:], name="NAME")
        if not ids.is_unique:
            raise ValueError("Expression cell IDs are not unique.")
        for line in stream:
            gene, payload = line.rstrip().split("\t", 1)
            diagnostic += np.exp2(np.asarray(payload.split("\t", 12)[:12], dtype=float)) - 1
            if gene in genes:
                if gene in values:
                    raise ValueError(f"Multiple expression rows for {gene}.")
                values[gene] = np.asarray(payload.split("\t"), dtype=float)
    if set(genes) != set(values):
        raise ValueError(f"Missing genes: {set(genes) - set(values)}")
    # Invert the author-reported log2(TPM/10 + 1) transformation.
    if not np.allclose(10 * diagnostic, 1e6, rtol=.03):
        raise ValueError("Deposited expression does not match the expected log-TPM scale.")
    return pd.DataFrame(values, index=ids)[genes], 10 * diagnostic


def holm(values):
    values = np.asarray(values)
    order = np.argsort(values)
    adjusted = np.empty(len(values))
    adjusted[order] = np.minimum(1, np.maximum.accumulate(values[order] * np.arange(len(values), 0, -1)))
    return adjusted


def compare(means, minimum_cells, scope, rng):
    use = means.loc[means.n_cells.ge(minimum_cells)]
    rows = []
    for endpoint in ["ecm_score", *FOCUS]:
        wide = use[endpoint].unstack("CellAssignment").reindex(columns=COMPARTMENTS)
        for comparator in COMPARTMENTS[1:]:
            delta = (wide[comparator] - wide["Malignant"]).dropna().to_numpy()
            row = {"scope": scope, "minimum_cells": minimum_cells, "endpoint": endpoint,
                   "comparator": comparator, "n_paired_tumors": len(delta)}
            if len(delta):
                row["mean_difference"] = delta.mean()
            if len(delta) >= 5:
                boot = rng.choice(delta, size=(20000, len(delta)), replace=True).mean(axis=1)
                row.update(ci_low=np.quantile(boot, .025), ci_high=np.quantile(boot, .975),
                           p_wilcoxon=wilcoxon(delta).pvalue if np.any(delta) else 1.0)
            rows.append(row)
    effects = pd.DataFrame(rows)
    effects["p_holm"] = np.nan
    for family in [effects.endpoint.eq("ecm_score"), effects.endpoint.ne("ecm_score")]:
        valid = family & effects["p_wilcoxon"].notna()
        effects.loc[valid, "p_holm"] = holm(effects.loc[valid, "p_wilcoxon"])
    return effects


def main():
    genes = pd.read_csv(ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv",
                        sep="\t").sort_values("signature_order").gene.tolist()
    if len(genes) != 12 or len(set(genes)) != 12:
        raise ValueError("Expected 12 unique locked genes.")
    expression_path = DATA / "GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz"
    metadata_path = DATA / "IDHwt.GBM.Metadata.SS2.txt"
    metadata = pd.read_csv(metadata_path, sep="\t", skiprows=[1]).set_index("NAME", verify_integrity=True)
    expression, tpm_totals = read_expression(expression_path, genes)
    if set(metadata.index) != set(expression.index):
        raise ValueError("Expected exact cell ID reconciliation between GEO and SCP393.")
    if metadata.groupby("Sample").GBMType.nunique().max() != 1:
        raise ValueError("Age group must be consistent within tumors.")

    rng = np.random.default_rng(10811)
    comparisons, coverage = [], []
    for scope, mask in [("adult", metadata.GBMType.eq("Adult")), ("all_ages", metadata.GBMType.notna())]:
        info = metadata.loc[mask, ["Sample", "CellAssignment"]]
        expr = expression.loc[info.index]
        sd = expr.std()
        if (sd <= 0).any() or not np.isfinite(expr.to_numpy()).all():
            raise ValueError("Invalid expression in a locked gene.")
        cells = info.join(expr[FOCUS])
        cells["ecm_score"] = ((expr - expr.mean()) / sd).mean(axis=1)
        grouped = cells.groupby(["Sample", "CellAssignment"])
        means = grouped[["ecm_score", *FOCUS]].mean().assign(n_cells=grouped.size())
        coverage.append(means.reset_index().assign(scope=scope))
        for threshold in (10, 5, 20):
            comparisons.append(compare(means, threshold, scope, rng))

    effects = pd.concat(comparisons, ignore_index=True)
    OUT.mkdir(parents=True, exist_ok=True)
    effects.to_csv(OUT / "paired_compartment_effects.tsv", sep="\t", index=False)
    pd.concat(coverage).to_csv(OUT / "tumor_compartment_means.tsv", sep="\t", index=False)
    provenance = {
        "expression": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3828672",
        "labels": "https://singlecell.broadinstitute.org/single_cell/study/SCP393",
        "matched_cells": len(metadata),
        "adult_tumors": int(metadata.loc[metadata.GBMType.eq("Adult"), "Sample"].nunique()),
        "deposited_expression_scale": "log2(TPM/10 + 1), checked by back-transforming 12 whole transcriptomes",
        "backtransformed_tpm_range_check": [float(tpm_totals.min()), float(tpm_totals.max())],
        "analysis": "Adult tumors with at least 10 cells in each compared compartment. Average cells per tumor and compartment. Compare paired tumors. Secondary age and cell count sensitivity analyses. Holm correction separately for the signature and focus-gene families within each analysis.",
        "contrast": "Comparator minus malignant. Focus-gene effects are on the original log-TPM scale.",
        "limitations": "No annotated endothelial compartment. Relative RNA expression by cell type does not quantify contribution to bulk signal. The same study supplied the earlier marker-based analysis.",
        "signature": genes,
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")

    primary = effects.query("scope == 'adult' and minimum_cells == 10")
    records = primary[primary.endpoint.eq("ecm_score") & primary.p_wilcoxon.notna()]
    fig, ax = plt.subplots(figsize=(6.4, 2.6), layout="constrained")
    for index, row in enumerate(records.itertuples()):
        ax.hlines(index, row.ci_low, row.ci_high, color="#216E79", lw=2)
        ax.plot(row.mean_difference, index, "o", color="#216E79")
    ax.set_yticks(range(len(records)), [f"{r.comparator} (n={r.n_paired_tumors})" for r in records.itertuples()])
    ax.invert_yaxis()
    ax.axvline(0, ls="--", color=".5")
    ax.set_xlabel("Mean paired ECM score difference vs malignant cells (95% CI)")
    ax.set_title("Author-annotated compartments in adult GBM", loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"adult_smartseq2_compartments.{suffix}", dpi=300)
    plt.close(fig)
    print(primary.to_string(index=False))


if __name__ == "__main__":
    main()
