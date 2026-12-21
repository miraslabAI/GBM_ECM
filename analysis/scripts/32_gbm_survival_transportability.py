"""Summarize GBM-only survival transportability across TCGA and CGGA."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reanalysis" / "gbm_survival_transportability"
OUT.mkdir(parents=True, exist_ok=True)


def meta(df):
    yi = np.log(df["hazard_ratio"].to_numpy(float))
    se = (np.log(df["ci95_high"].to_numpy(float)) - np.log(df["ci95_low"].to_numpy(float))) / (2 * 1.96)
    wi = 1 / se**2
    fixed = np.sum(wi * yi) / np.sum(wi)
    q = np.sum(wi * (yi - fixed) ** 2)
    dfree = len(yi) - 1
    tau2 = max(0.0, (q - dfree) / (np.sum(wi) - np.sum(wi**2) / np.sum(wi))) if len(yi) > 1 else 0.0
    wr = 1 / (se**2 + tau2)
    pooled = np.sum(wr * yi) / np.sum(wr)
    pooled_se = np.sqrt(1 / np.sum(wr))
    return {"k": len(df), "pooled_hr": np.exp(pooled), "ci95_low": np.exp(pooled - 1.96 * pooled_se), "ci95_high": np.exp(pooled + 1.96 * pooled_se), "q": q, "i2_percent": max(0.0, (q - dfree) / q * 100) if q > 0 and dfree > 0 else 0.0, "tau2": tau2}


def main():
    tcga = pd.read_csv(ROOT / "results/reanalysis/tcga_gbm_survival/cox_model_results.tsv", sep="\t")
    cgga = pd.read_csv(ROOT / "results/reanalysis/cgga_ecm_validation/cgga_cox_model_results.tsv", sep="\t")
    tcga_u = tcga[(tcga.model == "univariable_signature") & (tcga.term == "ecm_signature_z")].copy()
    tcga_u["dataset"] = "TCGA-GBM"
    cgga_u = cgga[(cgga.model == "univariable_signature") & (cgga.term == "ecm_signature_z")].copy()
    cgga_u["dataset"] = "CGGA-" + cgga_u["cohort"].str.replace("mRNAseq_", "mRNAseq-", regex=False)
    univ = pd.concat([tcga_u[["dataset", "n", "events", "hazard_ratio", "ci95_low", "ci95_high", "p_value"]], cgga_u[["dataset", "n", "events", "hazard_ratio", "ci95_low", "ci95_high", "p_value"]]], ignore_index=True)
    univ["analysis"] = "Univariable signature"

    tcga_a = tcga[(tcga.model == "multivariable_signature_age_sex") & (tcga.term == "ecm_signature_z")].copy()
    tcga_a["dataset"] = "TCGA-GBM"
    cgga_a = cgga[(cgga.model == "extended_signature_age_sex_treatment_mgmt") & (cgga.term == "ecm_signature_z")].copy()
    cgga_a["dataset"] = "CGGA-" + cgga_a["cohort"].str.replace("mRNAseq_", "mRNAseq-", regex=False)
    adj = pd.concat([tcga_a[["dataset", "n", "events", "hazard_ratio", "ci95_low", "ci95_high", "p_value"]], cgga_a[["dataset", "n", "events", "hazard_ratio", "ci95_low", "ci95_high", "p_value"]]], ignore_index=True)
    adj["analysis"] = "Adjusted signature"

    all_rows = pd.concat([univ, adj], ignore_index=True)
    all_rows.to_csv(OUT / "gbm_cohort_survival_effects.tsv", sep="\t", index=False)
    pooled = pd.DataFrame([{**{"analysis": "Univariable signature"}, **meta(univ)}, {**{"analysis": "Adjusted signature"}, **meta(adj)}])
    pooled.to_csv(OUT / "gbm_survival_meta_analysis.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    y = np.arange(len(all_rows))
    hr = all_rows.hazard_ratio.to_numpy(float)
    lo = all_rows.ci95_low.to_numpy(float)
    hi = all_rows.ci95_high.to_numpy(float)
    colors = ["#2C7BB6" if x == "Univariable signature" else "#D7191C" for x in all_rows.analysis]
    for yi, h, l, u, c in zip(y, hr, lo, hi, colors):
        ax.errorbar(h, yi, xerr=[[h - l], [u - h]], fmt="o", color=c, ecolor=c, capsize=3)
    ax.axvline(1, color="#777777", lw=1, ls="--")
    ax.set_yticks(y); ax.set_yticklabels(all_rows.dataset + " | " + all_rows.analysis)
    ax.set_xscale("log"); ax.set_xlabel("Hazard ratio per 1 SD increase in locked ECM/MMP2 score")
    ax.set_title("GBM-only survival transportability")
    fig.tight_layout(); fig.savefig(OUT / "gbm_survival_transportability_forest.png", dpi=220); plt.close(fig)

    prov = {"signature": "ECM_MMP2_12_gene_v1", "effect_scale": "hazard ratio per one standard-deviation increase", "adjusted_models": "age, sex, treatment indicators, and MGMT where available; covariates were not identical across cohorts", "interpretation_limit": "Cross-cohort meta-analysis is transportability evidence, not a prospective validation study."}
    (OUT / "provenance.json").write_text(json.dumps(prov, indent=2), encoding="utf-8")
    print(univ.to_string(index=False)); print(adj.to_string(index=False)); print(pooled.to_string(index=False)); print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
