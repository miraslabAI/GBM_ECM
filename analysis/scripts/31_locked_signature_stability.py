"""Stress-test the locked ECM/MMP2 signature without outcome-driven gene selection."""

from pathlib import Path
import hashlib
import json
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reanalysis" / "locked_signature_stability"
OUT.mkdir(parents=True, exist_ok=True)
ECM = ["MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1"]
INVASION = ["MMP2", "MMP9", "FN1", "ITGB1", "PLAU", "PLAUR", "CXCR4", "TGFBI", "SERPINE1"]
MESENCHYMAL = ["CHI3L1", "CD44", "VIM", "FN1", "TGFBI", "CCL2", "SERPINE1", "RELB", "STAT3", "MMP2", "MMP9"]


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def zscore_rows(mat):
    return mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1, ddof=1).replace(0, np.nan), axis=0)


def score(mat, genes):
    present = [g for g in genes if g in mat.index]
    return zscore_rows(mat.loc[present]).mean(axis=0), present


def evaluate(name, mat, source):
    full, present = score(mat, ECM)
    rows = []
    for gene in present:
        loo, loo_present = score(mat, [g for g in ECM if g != gene])
        tmp = pd.concat([full, loo], axis=1).dropna()
        rho, p = spearmanr(tmp.iloc[:, 0], tmp.iloc[:, 1])
        rows.append({"dataset": name, "omitted_gene": gene, "genes_used": len(loo_present), "score_full_vs_leave_one_out_rho": rho, "p_value": p})
    inv, inv_present = score(mat, INVASION)
    mes, mes_present = score(mat, MESENCHYMAL)
    assoc = []
    for state, values, genes in [("invasion", inv, inv_present), ("mesenchymal", mes, mes_present)]:
        tmp = pd.concat([full, values], axis=1).dropna()
        rho, p = spearmanr(tmp.iloc[:, 0], tmp.iloc[:, 1])
        assoc.append({"dataset": name, "comparison": state, "n": len(tmp), "spearman_rho": rho, "spearman_p": p, "genes_used": len(genes)})
    return rows, assoc, {"dataset": name, "source": source, "n_samples": int(full.notna().sum()), "signature_genes_present": ";".join(present), "signature_gene_count": len(present)}


def zip_member(path):
    with zipfile.ZipFile(path) as z:
        return next(x for x in z.namelist() if not x.startswith("__MACOSX/") and not x.endswith("/"))


def read_cgga(cohort):
    cdir = ROOT / "data" / "external" / "CGGA" / cohort
    clinical_file = cdir / f"CGGA.{cohort}_clinical.20200506.txt.zip"
    expression_file = cdir / f"CGGA.{cohort}.RSEM-genes.20200506.txt.zip"
    with zipfile.ZipFile(clinical_file) as z:
        clinical = pd.read_csv(z.open(zip_member(clinical_file)), sep="\t", dtype=str)
    samples = clinical.loc[clinical["Histology"].eq("GBM"), "CGGA_ID"].dropna().tolist()
    with zipfile.ZipFile(expression_file) as z:
        with z.open(zip_member(expression_file)) as h:
            raw = pd.read_csv(h, sep="\t", usecols=["Gene_Name"] + samples, low_memory=False)
    raw["Gene_Name"] = raw["Gene_Name"].astype(str).str.upper()
    raw = raw[raw["Gene_Name"].isin(set(ECM + INVASION + MESENCHYMAL))]
    raw = raw.groupby("Gene_Name")[samples].mean().apply(pd.to_numeric, errors="coerce")
    return np.log2(raw.clip(lower=0) + 1), str(expression_file)


def read_depmap():
    path = ROOT / "data" / "external" / "DepMap" / "depmap_ccle_24Q4" / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
    header = pd.read_csv(path, nrows=0).columns.tolist()
    genes = ECM + INVASION + MESENCHYMAL
    gene_cols = {str(c).split(" (")[0].upper(): c for c in header[1:]}
    use = [header[0]] + [gene_cols[g] for g in sorted(set(genes)) if g in gene_cols]
    mat = pd.read_csv(path, usecols=use, index_col=0).T
    mat.index = [str(x).split(" (")[0].upper() for x in mat.index]
    mat = mat.groupby(level=0).mean()
    return mat, str(path)


def main():
    stability, associations, provenance = [], [], []
    for cohort in ["mRNAseq_325", "mRNAseq_693"]:
        mat, source = read_cgga(cohort)
        x, a, p = evaluate(f"CGGA_{cohort}", mat, source)
        stability.extend(x); associations.extend(a); provenance.append(p)
    mat, source = read_depmap()
    x, a, p = evaluate("DepMap_all_models", mat, source)
    stability.extend(x); associations.extend(a); provenance.append(p)
    stability = pd.DataFrame(stability)
    associations = pd.DataFrame(associations)
    stability.to_csv(OUT / "leave_one_gene_out_stability.tsv", sep="\t", index=False)
    associations.to_csv(OUT / "locked_signature_state_associations.tsv", sep="\t", index=False)
    summary = (stability.groupby("dataset")["score_full_vs_leave_one_out_rho"]
               .agg(["min", "median", "max"]).reset_index()
               .rename(columns={"min": "min_rho", "median": "median_rho", "max": "max_rho"}))
    summary.to_csv(OUT / "locked_signature_stability_summary.tsv", sep="\t", index=False)
    (OUT / "provenance.json").write_text(json.dumps({"signature": ECM, "score_rule": "mean of within-dataset standardized expression values", "datasets": provenance}, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))
    print(associations.to_string(index=False))
    print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
