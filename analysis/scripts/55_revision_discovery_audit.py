"""Build the gene-selection audit, TAC concordance and regional bulk comparisons."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / "results/reanalysis"
NEW = ROOT / "results/major_revision"
SRC = ROOT / "data/external/major_revision"
BIOLOGY = {
    "MMP2": "Secreted gelatinase and matrix proteolysis",
    "FN1": "Fibronectin, adhesive matrix glycoprotein",
    "MMP9": "Secreted gelatinase and matrix proteolysis",
    "ITGB1": "Transmembrane integrin receptor subunit",
    "PXDN": "Extracellular peroxidase involved in collagen IV crosslinking",
    "COL1A1": "Type I collagen alpha chain",
    "SPP1": "Osteopontin, secreted adhesion and signaling glycoprotein",
    "SPARC": "Secreted matricellular glycoprotein",
    "TIMP1": "Metalloproteinase inhibitor",
    "TIMP2": "Metalloproteinase inhibitor and regulator of MMP2 activation",
    "VIM": "Intracellular intermediate filament and cell-state marker",
    "CHI3L1": "Secreted chitinase-like glycoprotein linked to cellular state",
}
MODULE = dict.fromkeys(["MMP2","ITGB1","PXDN","COL1A1","SPP1"], "MCODE 3 named among connected members")
MODULE.update(dict.fromkeys(["MMP9","FN1"], "MCODE 2 named among connected members"))


def gmt(name):
    return set((SRC/(name+".gmt")).read_text(encoding="utf-8").strip().split("\t")[2:])


def gene_audit():
    out = NEW / "array"
    name = ROOT / "results/differential_expression/DEG_results_20261028_223111.xlsx"
    columns = ["Gene_symbol","Probe_ID","log2FC_from_means","FDR"]
    tac = pd.read_excel(name,sheet_name="DEG_all",usecols=columns)
    tac = tac.rename(columns={"Gene_symbol":"gene","Probe_ID":"TAC_probe",
                               "log2FC_from_means":"TAC_log2FC","FDR":"TAC_FDR"})
    if len(tac)!=3132 or tac.gene.duplicated().any():
        raise ValueError("Unexpected TAC gene table")
    d = pd.read_csv(out/"control_series_gene_results.tsv",sep="\t")
    primary = d.rename(columns={"probe_id":"limma_probe","logFC":"limma_log2FC",
                                  "gene_fdr":"limma_gene_fdr"})
    sig_rep = primary[primary.limma_gene_fdr.lt(.05) & primary.limma_log2FC.abs().ge(1)]
    all_p = pd.read_csv(out/"two_control_series_all_probes.tsv",sep="\t")
    valid = all_p[all_p.gene.notna() & all_p["adj.P.Val"].lt(.05) & all_p.logFC.abs().ge(1)]
    any_probe = valid.groupby("gene").logFC.agg(lambda x: len(set(np.sign(x))))
    match = tac.merge(primary[["gene","limma_probe","limma_log2FC","limma_gene_fdr","t"]],how="outer",on="gene")
    match["TAC_DE"] = match.TAC_probe.notna()
    match["limma_DE_representative"] = match.gene.isin(sig_rep.gene)
    match["limma_DE_any_unambiguous_probe"] = match.gene.isin(any_probe.index)
    match["limma_significant_probes_direction_conflict"] = match.gene.map(any_probe).eq(2)
    match["representative_direction_agreement"] = np.sign(match.TAC_log2FC) == np.sign(match.limma_log2FC)
    joint = match.TAC_DE & match.limma_DE_representative
    match.to_csv(out/"TAC_limma_gene_concordance.tsv.gz",sep="\t",index=False)
    pd.DataFrame([{
        "TAC_DE_genes":len(tac),"limma_DE_any_unambiguous_probe":len(any_probe),
        "limma_DE_genes_representative":len(sig_rep),"shared_DE_representative":int(joint.sum()),
        "shared_DE_same_direction":int((joint & match.representative_direction_agreement).sum()),
        "shared_DE_any_unambiguous_probe":int((match.TAC_DE & match.limma_DE_any_unambiguous_probe).sum()),
        "limma_gene_background":len(primary),
    }]).to_csv(out/"TAC_limma_concordance_summary.tsv",sep="\t",index=False)
    genes = pd.read_csv(OLD/"phase0_definition_lock/signature_definition_final.tsv",sep="\t")[["gene","signature_order"]]
    sets = {k:gmt(k) for k in ("NABA_CORE_MATRISOME","NABA_MATRISOME_ASSOCIATED",
                                "NABA_ECM_AFFILIATED","NABA_ECM_REGULATORS","NABA_SECRETED_FACTORS")}
    genes["functional_role"] = genes.gene.map(BIOLOGY)
    genes["Naba_membership"] = genes.gene.map(lambda gene: ";".join(k for k,v in sets.items() if gene in v) or "Outside these Naba sets")
    genes["functional_module_trace"] = genes.gene.map(MODULE).fillna("Not documented in the available module summary")
    genes["membership_provenance"] = "Exploratory candidate panel. Gene-level inclusion decision and complete candidate exclusion rules were not recorded."
    genes["outcome_selection_evidence"] = "Later definition lock prohibits outcome-driven reselection. Independence of earlier choices cannot be verified from the available record."
    ranks = pd.read_csv(OLD/"robust_string_network/focus_gene_network_stability.tsv",sep="\t")
    ranks = ranks.pivot(index="gene", columns="threshold", values="mean_rank_order").add_prefix("legacy_physical_rank_")
    genes = genes.merge(match,on="gene",how="left").join(ranks,on="gene")
    genes.to_csv(out/"ECM12_selection_and_classification.tsv",sep="\t",index=False)
    # Completeness rather than assuming a single canonical assay for MMP2.
    mmp = all_p[all_p.gene.eq("MMP2")].copy()
    mmp["specificity_status"] = "Transcript and off-target mapping not verified"
    mmp.to_csv(out/"MMP2_all_unambiguous_probes.tsv",sep="\t",index=False)


def region_contrasts():
    out = NEW/"bulk"
    out.mkdir(parents=True,exist_ok=True)
    src = OLD/"tcga_gtex_ecm_validation"
    score = pd.read_csv(src/"tcga_gtex_signature_scores.tsv",sep="\t")
    pheno = pd.read_csv(src/"tcga_gtex_sample_manifest.tsv",sep="\t")
    d = score.merge(pheno,on=["sample","group"],validate="one_to_one")
    d = d.rename(columns={"_gender":"sex","detailed_category":"region","ecm_mmp2_signature_score":"score"})
    d["is_GBM"] = d.group.eq("TCGA_GBM").astype(int)
    d["donor"] = d["sample"].map(lambda sample: "-".join(sample.split("-")[:3 if sample.startswith("TCGA") else 2]))
    tum = d[d.is_GBM.eq(1)].copy()
    gtex = d[d.is_GBM.eq(0)].copy()
    rows = []
    rng = np.random.default_rng(5501)
    for region, r in gtex.groupby("region"):
        # One observation per donor per anatomical comparison.
        t = tum.groupby(["donor","sex"],dropna=False,as_index=False).score.mean()
        c = r.groupby(["donor","sex"],dropna=False,as_index=False).score.mean()
        if min(len(t),len(c))<5:
            continue
        yt,yc=t.score.to_numpy(),c.score.to_numpy()
        boot=rng.choice(yt,(10000,len(yt))).mean(axis=1)-rng.choice(yc,(10000,len(yc))).mean(axis=1)
        joined=pd.concat([t.assign(is_GBM=1),c.assign(is_GBM=0)]).dropna(subset=["sex"])
        joined = joined[joined.sex.astype(str).str.lower().isin(["male","female"])].copy()
        joined["sex"] = joined.sex.str.lower()
        b={"region":region,"n_GBM_cases":len(t),"n_GTEx_donors":len(c),
           "difference":yt.mean()-yc.mean(),"boot_lo":np.quantile(boot,.025),"boot_hi":np.quantile(boot,.975),
           "p_mann_whitney":mannwhitneyu(yt,yc).pvalue,
           "cortical_sensitivity":bool(re.search("cortex|cortical",region,re.I))}
        if  joined.sex.nunique()>1 and joined.is_GBM.nunique()==2:
            mod=smf.ols("score ~ is_GBM + C(sex)",joined).fit(cov_type="HC3")
            lo,hi=mod.conf_int().loc["is_GBM"]
            b.update(sex_adjusted_n=len(joined),sex_adjusted_difference=mod.params["is_GBM"],sex_adjusted_p=mod.pvalues["is_GBM"],
                     sex_adjusted_lo=lo,sex_adjusted_hi=hi)
        rows.append(b)
    frame = pd.DataFrame(rows)
    for col in ("p_mann_whitney","sex_adjusted_p"):
        ok=frame[col].notna()
        frame.loc[ok,col+"_BH"]=multipletests(frame.loc[ok,col],method="fdr_bh")[1]
    frame.to_csv(out/"TCGA_vs_GTEx_by_brain_region.tsv",sep="\t",index=False)


if __name__=="__main__":
    gene_audit()
    region_contrasts()
