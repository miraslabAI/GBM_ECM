"""Prepare reproducible independent CGGA validation datasets.

This script reads the publicly downloaded CGGA mRNAseq_325 and mRNAseq_693
expression/clinical files, applies the prespecified 12-gene ECM/MMP2 signature,
and writes sample-level validation tables for downstream survival analysis.
No genes or thresholds are re-selected from CGGA.
"""

from __future__ import annotations

from pathlib import Path
import hashlib
import json
import zipfile

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reanalysis" / "cgga_ecm_validation"
OUT.mkdir(parents=True, exist_ok=True)

SIGNATURE_GENES = [
    "MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1",
    "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1",
]

COHORTS = {
    "mRNAseq_325": {
        "expression": ROOT / "data" / "external" / "CGGA" / "mRNAseq_325" / "CGGA.mRNAseq_325.RSEM-genes.20200506.txt.zip",
        "clinical": ROOT / "data" / "external" / "CGGA" / "mRNAseq_325" / "CGGA.mRNAseq_325_clinical.20200506.txt.zip",
    },
    "mRNAseq_693": {
        "expression": ROOT / "data" / "external" / "CGGA" / "mRNAseq_693" / "CGGA.mRNAseq_693.RSEM-genes.20200506.txt.zip",
        "clinical": ROOT / "data" / "external" / "CGGA" / "mRNAseq_693" / "CGGA.mRNAseq_693_clinical.20200506.txt.zip",
    },
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def zip_member(path: Path) -> str:
    with zipfile.ZipFile(path) as zf:
        members = [m for m in zf.namelist() if not m.startswith("__MACOSX/") and not m.endswith("/")]
    if len(members) != 1:
        raise RuntimeError(f"Expected one data member in {path}, found {members}")
    return members[0]


def read_clinical(path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(path) as zf:
        with zf.open(zip_member(path)) as handle:
            dat = pd.read_csv(handle, sep="\t", dtype=str)
    required = {"CGGA_ID", "Histology", "Grade", "OS", "Censor (alive=0; dead=1)"}
    missing = required - set(dat.columns)
    if missing:
        raise RuntimeError(f"Missing clinical columns in {path.name}: {sorted(missing)}")
    dat["os_days"] = pd.to_numeric(dat["OS"], errors="coerce")
    dat["os_event"] = pd.to_numeric(dat["Censor (alive=0; dead=1)"], errors="coerce")
    dat["age_years"] = pd.to_numeric(dat.get("Age"), errors="coerce")
    return dat


def read_signature_expression(path: Path, sample_ids: list[str]) -> pd.DataFrame:
    usecols = ["Gene_Name"] + sample_ids
    with zipfile.ZipFile(path) as zf:
        with zf.open(zip_member(path)) as handle:
            expr = pd.read_csv(handle, sep="\t", usecols=usecols, low_memory=False)
    expr["Gene_Name"] = expr["Gene_Name"].astype(str).str.upper()
    expr = expr[expr["Gene_Name"].isin(SIGNATURE_GENES)].copy()
    if expr.empty:
        raise RuntimeError(f"No signature genes found in {path}")
    for col in sample_ids:
        expr[col] = pd.to_numeric(expr[col], errors="coerce")
    # RSEM values are transformed only for the score calculation; no model is
    # re-fitted. Duplicate gene rows are collapsed by mean.
    expr = expr.groupby("Gene_Name", as_index=True)[sample_ids].mean()
    missing = sorted(set(SIGNATURE_GENES) - set(expr.index))
    if missing:
        raise RuntimeError(f"Missing signature genes in {path.name}: {missing}")
    return expr.loc[SIGNATURE_GENES]


def score_expression(expr: pd.DataFrame) -> pd.DataFrame:
    log_expr = np.log2(expr.astype(float).clip(lower=0) + 1.0)
    z = log_expr.sub(log_expr.mean(axis=1), axis=0).div(log_expr.std(axis=1, ddof=1), axis=0)
    out = pd.DataFrame({"ecm_signature_score": z.mean(axis=0)})
    out.index.name = "CGGA_ID"
    return out.reset_index()


def main() -> None:
    summary_rows = []
    provenance = {
        "signature_genes": SIGNATURE_GENES,
        "score_definition": "mean within-cohort z-score of log2(RSEM + 1) values across the prespecified 12-gene signature",
        "primary_gbm_rule": "Histology == GBM",
        "gbm_family_rule": "Histology in GBM, rGBM, sGBM",
        "sources": {},
    }

    for cohort, paths in COHORTS.items():
        for key, path in paths.items():
            if not path.exists():
                raise FileNotFoundError(path)
            provenance["sources"].setdefault(cohort, {})[key] = {"path": str(path), "sha256": sha256(path)}

        clinical = read_clinical(paths["clinical"])
        sample_ids = clinical["CGGA_ID"].dropna().astype(str).tolist()
        expr = read_signature_expression(paths["expression"], sample_ids)
        scores = score_expression(expr)
        dat = clinical.merge(scores, on="CGGA_ID", how="inner", validate="one_to_one")
        dat["cohort"] = cohort
        dat["primary_gbm"] = dat["Histology"].eq("GBM")
        dat["gbm_family"] = dat["Histology"].isin(["GBM", "rGBM", "sGBM"])

        dat.to_csv(OUT / f"{cohort}_all_samples.tsv", sep="\t", index=False)
        for label, mask in [("primary_gbm", dat["primary_gbm"]), ("gbm_family", dat["gbm_family"])]:
            subset = dat.loc[mask].copy()
            subset.to_csv(OUT / f"{cohort}_{label}.tsv", sep="\t", index=False)
            complete = subset[subset["os_days"].gt(0) & subset["os_event"].isin([0, 1])]
            summary_rows.append({
                "cohort": cohort,
                "subset": label,
                "samples": len(subset),
                "complete_os": len(complete),
                "events": int(complete["os_event"].sum()),
                "signature_mean": float(subset["ecm_signature_score"].mean()),
                "signature_sd": float(subset["ecm_signature_score"].std()),
                "signature_genes_found": int(expr.shape[0]),
            })

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(OUT / "cgga_validation_summary.tsv", sep="\t", index=False)
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))
    print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
