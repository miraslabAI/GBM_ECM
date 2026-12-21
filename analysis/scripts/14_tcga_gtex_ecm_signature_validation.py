"""Independent TCGA/GTEx validation of the prespecified ECM/MMP2 signature.

The expression subset was derived from the public UCSC Xena TCGA/GTEx
resource. The phenotype file is retained as the sample-label source, and all
input paths and selection rules are written to the output directory.
"""

import os
from pathlib import Path
import gzip
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr


ROOT = Path(__file__).resolve().parents[2]
PROJECT_ROOT = Path(os.environ.get("GBM_ECM_EXTERNAL_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "results" / "reanalysis" / "tcga_gtex_ecm_validation"
OUT.mkdir(parents=True, exist_ok=True)

EXPR = PROJECT_ROOT / "data" / "processed" / "disease_signature" / "xena_expression_gbm_gtex_brain_tpm.tsv.gz"
PHENO = PROJECT_ROOT / "data" / "raw" / "xena" / "TcgaTargetGTEX_phenotype.txt.gz"
ANNOT = PROJECT_ROOT / "data" / "processed" / "disease_signature" / "gbm_disease_signature_for_reversal_annotated.tsv"

SIGNATURE_GENES = [
    "MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1",
    "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1",
]


def sha256(path: Path, chunk_size: int = 1024 * 1024) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def read_annotation() -> dict[str, str]:
    ann = pd.read_csv(ANNOT, sep="\t", usecols=["gene_id", "gene_symbol"])
    ann = ann.dropna(subset=["gene_symbol"])
    mapping = {}
    for _, row in ann.iterrows():
        symbol = str(row["gene_symbol"])
        if symbol in SIGNATURE_GENES:
            mapping[str(row["gene_id"])] = symbol
            mapping[str(row["gene_id"]).split(".")[0]] = symbol
    return mapping


def read_selected_expression(mapping: dict[str, str]) -> tuple[list[str], pd.DataFrame]:
    with gzip.open(EXPR, "rt", encoding="latin1") as handle:
        header = handle.readline().rstrip("\n\r").split("\t")
        samples = header[1:]
        rows = {}
        for line in handle:
            fields = line.rstrip("\n\r").split("\t")
            gene_id = fields[0]
            symbol = mapping.get(gene_id)
            if symbol is None:
                continue
            values = pd.to_numeric(pd.Series(fields[1:]), errors="coerce").to_numpy()
            if symbol not in rows:
                rows[symbol] = values
            else:
                # Multiple Ensembl records for one symbol are collapsed by mean.
                rows[symbol] = np.nanmean(np.vstack([rows[symbol], values]), axis=0)
    expression = pd.DataFrame(rows, index=samples).T
    expression.index.name = "gene_symbol"
    return samples, expression


def main() -> None:
    mapping = read_annotation()
    samples, expression = read_selected_expression(mapping)

    pheno = pd.read_csv(PHENO, sep="\t", compression="gzip", encoding="latin1")
    pheno = pheno[pheno["sample"].isin(samples)].copy()
    pheno = pheno.set_index("sample").loc[samples].reset_index()
    pheno["group"] = np.where(
        pheno["detailed_category"].eq("Glioblastoma Multiforme"), "TCGA_GBM", "GTEX_BRAIN"
    )
    pheno = pheno[pheno["group"].isin(["TCGA_GBM", "GTEX_BRAIN"])].copy()
    expression = expression.loc[:, pheno["sample"]]

    if set(SIGNATURE_GENES) - set(expression.index):
        missing = sorted(set(SIGNATURE_GENES) - set(expression.index))
        raise RuntimeError(f"Missing signature genes in Xena expression input: {missing}")

    # The processed Xena matrix is already on a log2-like TPM scale. The
    # signature score is the mean of within-validation-cohort gene z-scores.
    log_expr = expression.loc[SIGNATURE_GENES].astype(float)
    z_expr = log_expr.sub(log_expr.mean(axis=1), axis=0).div(log_expr.std(axis=1, ddof=1), axis=0)
    signature_score = z_expr.mean(axis=0)

    summary_rows = []
    gbm_mask = pheno["group"].to_numpy() == "TCGA_GBM"
    normal_mask = pheno["group"].to_numpy() == "GTEX_BRAIN"
    for gene in SIGNATURE_GENES:
        gene_values = log_expr.loc[gene].to_numpy(dtype=float)
        gbm = pd.Series(gene_values[gbm_mask]).dropna()
        normal = pd.Series(gene_values[normal_mask]).dropna()
        stat, p_value = mannwhitneyu(gbm, normal, alternative="two-sided")
        summary_rows.append({
            "gene_symbol": gene,
            "n_tcga_gbm": len(gbm),
            "n_gtex_brain": len(normal),
            "mean_log2_tpm_tcga_gbm": gbm.mean(),
            "mean_log2_tpm_gtex_brain": normal.mean(),
            "mean_difference_tcga_minus_gtex": gbm.mean() - normal.mean(),
            "median_difference_tcga_minus_gtex": gbm.median() - normal.median(),
            "mann_whitney_u": stat,
            "mann_whitney_p": p_value,
            "direction": "up_in_gbm" if gbm.mean() > normal.mean() else "down_in_gbm",
        })

    score = pd.DataFrame({
        "sample": pheno["sample"].values,
        "group": pheno["group"].values,
        "ecm_mmp2_signature_score": signature_score.values,
    })
    gbm_score = score.loc[score["group"].eq("TCGA_GBM"), "ecm_mmp2_signature_score"].reset_index(drop=True)
    normal_score = score.loc[score["group"].eq("GTEX_BRAIN"), "ecm_mmp2_signature_score"].reset_index(drop=True)
    score_u, score_p = mannwhitneyu(gbm_score, normal_score, alternative="two-sided")

    gene_summary = pd.DataFrame(summary_rows)
    gene_summary["fdr"] = np.minimum(1.0, gene_summary["mann_whitney_p"] * len(gene_summary))
    gene_summary.to_csv(OUT / "tcga_gtex_gene_validation.tsv", sep="\t", index=False)
    score.to_csv(OUT / "tcga_gtex_signature_scores.tsv", sep="\t", index=False)

    summary = pd.DataFrame([
        {"metric": "expression_samples", "value": len(samples)},
        {"metric": "tcga_gbm_samples", "value": int(pheno["group"].eq("TCGA_GBM").sum())},
        {"metric": "gtex_brain_samples", "value": int(pheno["group"].eq("GTEX_BRAIN").sum())},
        {"metric": "signature_genes", "value": len(SIGNATURE_GENES)},
        {"metric": "signature_mean_tcga_gbm", "value": gbm_score.mean()},
        {"metric": "signature_mean_gtex_brain", "value": normal_score.mean()},
        {"metric": "signature_difference_tcga_minus_gtex", "value": gbm_score.mean() - normal_score.mean()},
        {"metric": "signature_mann_whitney_u", "value": score_u},
        {"metric": "signature_mann_whitney_p", "value": score_p},
    ])
    summary.to_csv(OUT / "tcga_gtex_signature_summary.tsv", sep="\t", index=False)

    provenance = {
        "expression_source": str(EXPR),
        "phenotype_source": str(PHENO),
        "annotation_source": str(ANNOT),
        "expression_sha256": sha256(EXPR),
        "phenotype_sha256": sha256(PHENO),
        "annotation_sha256": sha256(ANNOT),
        "selection_rule": "TCGA samples with detailed_category=Glioblastoma Multiforme versus GTEx samples retained in the brain expression subset",
        "signature_genes": SIGNATURE_GENES,
        "score_definition": "mean within-validation-cohort z-score across prespecified ECM/MMP2 genes",
        "interpretation_limit": "TCGA and GTEx are biologically heterogeneous cohorts; this is independent expression validation, not a matched case-control experiment.",
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    # Compact, reproducible sample manifest for manuscript audit.
    pheno.to_csv(OUT / "tcga_gtex_sample_manifest.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))
    print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
