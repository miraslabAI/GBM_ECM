"""Cell-line ECM-state integration with DepMap/CCLE and PRISM response.

The analysis is restricted to GBM-labelled PRISM models with matched CCLE
protein-coding expression. ECM score is prespecified; no gene selection is
performed in cell lines.
"""

from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reanalysis" / "depmap_prism_ecm_gbm"
OUT.mkdir(parents=True, exist_ok=True)

EXPR = ROOT / "data" / "external" / "DepMap" / "depmap_ccle_24Q4" / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
MODEL = ROOT / "data" / "external" / "DepMap" / "depmap_ccle_24Q4" / "Model.csv"
PRISM_DIR = ROOT / "data/external/DepMap/prism_20q2/secondary_screen"
PRISM_CURVE = PRISM_DIR / "prism-repurposing-20q2-secondary-screen-dose-response-curve-parameters.csv"
PRISM_INFO = PRISM_DIR / "prism-repurposing-20q2-secondary-screen-cell-line-info.csv"

ECM = ["MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    model = pd.read_csv(MODEL, usecols=["ModelID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype"])
    info = pd.read_csv(PRISM_INFO)
    gbm_info = info[
        info["tertiary_tissue"].astype(str).str.lower().eq("glioblastoma")
        | (info["primary_tissue"].astype(str).str.lower().eq("central_nervous_system") & info["secondary_tissue"].astype(str).str.lower().eq("glioma"))
    ].copy()
    gbm_ids = set(gbm_info["depmap_id"].dropna())
    model_ids = set(model["ModelID"])
    keep_ids = sorted(gbm_ids & model_ids)
    if len(keep_ids) < 10:
        raise RuntimeError(f"Too few matched GBM models: {len(keep_ids)}")

    header = pd.read_csv(EXPR, nrows=0).columns.tolist()
    gene_cols = {str(c).split(" (")[0].upper(): c for c in header[1:]}
    missing = sorted(set(ECM) - set(gene_cols))
    if missing:
        raise RuntimeError(f"Missing ECM genes from DepMap expression: {missing}")
    expr = pd.read_csv(EXPR, usecols=[header[0]] + [gene_cols[g] for g in ECM], index_col=0)
    expr.index.name = "ModelID"
    expr = expr.loc[expr.index.intersection(keep_ids)].copy()
    expr.columns = ECM
    expr = expr.apply(pd.to_numeric, errors="coerce")
    z = expr.sub(expr.mean(axis=0), axis=1).div(expr.std(axis=0, ddof=1), axis=1)
    scores = pd.DataFrame({"ModelID": expr.index, "ecm_signature_score": z.mean(axis=1)}).reset_index(drop=True)
    scores = scores.merge(model, on="ModelID", how="left", validate="one_to_one")
    scores = scores.merge(gbm_info[["depmap_id", "ccle_name", "row_name"]].drop_duplicates("depmap_id"), left_on="ModelID", right_on="depmap_id", how="left")
    scores.to_csv(OUT / "gbm_cell_line_ecm_scores.tsv", sep="\t", index=False)

    curve = pd.read_csv(PRISM_CURVE, low_memory=False)
    curve = curve[curve["depmap_id"].isin(keep_ids) & curve["name"].notna() & curve["auc"].notna()].copy()
    curve["auc"] = pd.to_numeric(curve["auc"], errors="coerce")
    curve = curve.merge(scores[["ModelID", "ecm_signature_score"]], left_on="depmap_id", right_on="ModelID", how="inner")
    curve.to_csv(OUT / "gbm_cell_line_prism_auc_with_ecm_score.tsv", sep="\t", index=False)

    # Collapse repeated PRISM records to one robust response value per unique
    # model–drug pair before inference. This prevents technical/duplicate
    # records from being treated as independent biological models.
    pair_counts = curve.groupby(["depmap_id", "name"], as_index=False).size().rename(columns={"size": "n_raw_records"})
    curve = (curve.groupby(["depmap_id", "name"], as_index=False)
             .agg(auc=("auc", "median"),
                  ecm_signature_score=("ecm_signature_score", "first"),
                  n_raw_records=("auc", "size")))
    curve = curve.merge(scores[["ModelID", "ecm_signature_score"]], left_on="depmap_id", right_on="ModelID", how="left", suffixes=("", "_scorecheck"))
    curve["ecm_signature_score"] = curve["ecm_signature_score_scorecheck"].fillna(curve["ecm_signature_score"])
    curve = curve.drop(columns=["ModelID", "ecm_signature_score_scorecheck"])
    curve.to_csv(OUT / "gbm_cell_line_prism_auc_model_drug_aggregated.tsv", sep="\t", index=False)

    rows = []
    for drug, d in curve.groupby("name"):
        d = d.dropna(subset=["ecm_signature_score", "auc"])
        if len(d) < 5 or d["ecm_signature_score"].nunique() < 3:
            continue
        rho, p = spearmanr(d["ecm_signature_score"], -d["auc"])
        med = d["ecm_signature_score"].median()
        high = d.loc[d["ecm_signature_score"] >= med, "auc"]
        low = d.loc[d["ecm_signature_score"] < med, "auc"]
        u, mw_p = mannwhitneyu(high, low, alternative="two-sided") if len(high) and len(low) else (np.nan, np.nan)
        rows.append({"drug": drug, "n_models": d["depmap_id"].nunique(), "n_raw_records": int(d["n_raw_records"].sum()), "spearman_ecm_vs_sensitivity": rho, "spearman_p": p, "high_ecm_minus_low_ecm_auc": high.mean() - low.mean(), "mann_whitney_p": mw_p})
    results = pd.DataFrame(rows)
    if not results.empty:
        def bh(values):
            p = values.to_numpy(dtype=float)
            order = np.argsort(p)
            ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
            ranked = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
            out = np.empty(len(p), dtype=float)
            out[order] = ranked
            return out
        results["spearman_fdr"] = bh(results["spearman_p"])
        results["mw_fdr"] = bh(results["mann_whitney_p"])
        results = results.sort_values(["spearman_fdr", "spearman_p"])
    results.to_csv(OUT / "drug_level_ecm_prism_associations.tsv", sep="\t", index=False)

    shortlist = {"foretinib", "mitoxantrone", "alvocidib", "doxorubicin", "nvp-tae226", "midostaurin", "cyt387", "vorinostat", "pha-665752", "azd-7762", "at-9283", "curcumin", "neratinib", "dasatinib", "pazopanib", "cts-1027"}
    if not results.empty:
        results[results["drug"].astype(str).str.lower().isin(shortlist)].to_csv(OUT / "prior_shortlist_drug_ecm_associations.tsv", sep="\t", index=False)

    provenance = {
        "expression_source": str(EXPR), "expression_sha256": sha256(EXPR), "model_source": str(MODEL), "model_sha256": sha256(MODEL),
        "prism_curve_source": str(PRISM_CURVE), "prism_curve_sha256": sha256(PRISM_CURVE), "prism_cell_info_source": str(PRISM_INFO),
        "selection_rule": "PRISM models labelled glioblastoma or central_nervous_system/glioma, with matched DepMap ModelID and complete ECM expression",
        "ecm_genes": ECM, "sensitivity_definition": "negative PRISM AUC; lower AUC represents greater response",
        "interpretation_limit": "Drug-level associations are exploratory pharmacogenomic evidence and do not establish causal response or clinical efficacy.",
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    print(f"matched_gbm_models\t{len(scores)}")
    print(f"matched_prism_model_drug_rows\t{len(curve)}")
    print(f"drugs_tested\t{len(results)}")
    print(results.head(20).to_string(index=False))
    print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
