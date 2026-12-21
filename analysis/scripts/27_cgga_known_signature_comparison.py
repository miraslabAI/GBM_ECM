"""Compare the prespecified ECM/MMP2 score with established GBM state scores."""

from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "external" / "CGGA"
OUT = ROOT / "results" / "reanalysis" / "cgga_ecm_validation"

ECM = ["MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1"]
STATES = {
    "classical": ["EGFR", "NES", "SOX9", "NOTCH1", "CDK6", "PDPN"],
    "proneural": ["OLIG2", "SOX2", "ASCL1", "PDGFRA", "DLL3", "NKX2-2", "BCAN", "CSPG4"],
    "mesenchymal": ["CHI3L1", "CD44", "VIM", "FN1", "TGFBI", "CCL2", "SERPINE1", "RELB", "STAT3", "MMP2", "MMP9"],
    "proliferative": ["MKI67", "TOP2A", "BUB1", "AURKA", "CENPF", "UBE2C", "CCNB1", "CDK1"],
    "hypoxia": ["HIF1A", "VEGFA", "CA9", "LDHA", "SLC2A1", "ADM", "BNIP3"],
    "stemness": ["SOX2", "PROM1", "NES", "OLIG2", "CD44", "L1CAM", "KLF4"],
    "invasion": ["MMP2", "MMP9", "FN1", "ITGB1", "PLAU", "PLAUR", "CXCR4", "TGFBI", "SERPINE1"],
    "angiogenesis": ["VEGFA", "ANGPT2", "KDR", "FLT1", "EMCN", "PECAM1", "VWF", "PGF"],
}
HALLMARKS = {
    "hallmark_hypoxia": ["HIF1A", "VEGFA", "LDHA", "SLC2A1", "ADM", "BNIP3", "ENO1", "ALDOA"],
    "hallmark_emt": ["VIM", "FN1", "ITGB1", "TGFBI", "SERPINE1", "SPARC", "COL1A1", "COL3A1"],
    "hallmark_angiogenesis": ["VEGFA", "KDR", "FLT1", "EMCN", "VWF", "ANGPT2", "PGF"],
}
ALL = sorted(set(ECM).union(*(set(x) for x in STATES.values())).union(*(set(x) for x in HALLMARKS.values())))


def member(path):
    with zipfile.ZipFile(path) as z:
        return next(x for x in z.namelist() if not x.startswith("__MACOSX/") and not x.endswith("/"))


def extract(path, samples):
    with zipfile.ZipFile(path) as z:
        with z.open(member(path)) as h:
            rows = pd.read_csv(h, sep="\t", usecols=["Gene_Name"] + samples, low_memory=False)
    rows["Gene_Name"] = rows["Gene_Name"].astype(str).str.upper()
    rows = rows[rows["Gene_Name"].isin(ALL)].copy()
    for c in samples:
        rows[c] = pd.to_numeric(rows[c], errors="coerce")
    return rows.groupby("Gene_Name")[samples].mean()


def score(mat, genes):
    present = [g for g in genes if g in mat.index]
    z = mat.loc[present].apply(lambda x: (x - x.mean()) / x.std(ddof=1), axis=1)
    return z.mean(axis=0), present


def main():
    results = []
    for cohort in ["mRNAseq_325", "mRNAseq_693"]:
        cdir = DATA / cohort
        clinical_file = cdir / f"CGGA.{cohort}_clinical.20200506.txt.zip"
        expression_file = cdir / f"CGGA.{cohort}.RSEM-genes.20200506.txt.zip"
        with zipfile.ZipFile(clinical_file) as z:
            clinical = pd.read_csv(z.open(member(clinical_file)), sep="\t", dtype=str)
        samples = clinical["CGGA_ID"].dropna().tolist()
        mat = np.log2(extract(expression_file, samples).clip(lower=0) + 1)
        gbm = clinical[clinical["Histology"].eq("GBM")]["CGGA_ID"].tolist()
        mat = mat.loc[:, [x for x in gbm if x in mat.columns]]
        score_map = {}
        score_map["ecm_mmp2"] = score(mat, ECM)[0]
        for name, genes in {**STATES, **HALLMARKS}.items():
            score_map[name] = score(mat, genes)[0]
        for name, values in score_map.items():
            if name == "ecm_mmp2":
                continue
            tmp = pd.concat([score_map["ecm_mmp2"], values], axis=1).dropna()
            rho, p = spearmanr(tmp.iloc[:, 0], tmp.iloc[:, 1])
            results.append({"cohort": cohort, "subset": "primary_GBM", "comparison": name, "n": len(tmp), "spearman_rho": rho, "spearman_p": p})
    out = pd.DataFrame(results)
    out["fdr"] = out.groupby("cohort")["spearman_p"].transform(lambda x: np.minimum(1, x * len(x)))
    out.to_csv(OUT / "ecm_vs_known_gbm_signature_correlations.tsv", sep="\t", index=False)
    print(out.sort_values(["cohort", "spearman_p"]).to_string(index=False))
    print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
