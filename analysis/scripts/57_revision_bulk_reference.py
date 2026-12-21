"""Resolve bulk ECM associations with a donor-balanced GBM expression reference."""
import gzip
import importlib
import io
import json
import os
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import spearmanr
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor

helper = importlib.import_module("52_revision_nuclear_benchmark")
ROOT = helper.ROOT
SRC = ROOT/"data/external/major_revision"
OUT = ROOT/"results/major_revision/bulk"
DATA = ROOT/"results/reanalysis"
PROJECT = Path(os.environ.get("GBM_ECM_EXTERNAL_ROOT", Path(__file__).resolve().parents[2]))
TYPES = ["Malignant","Endothelial","Pericytes","VLMC","Myeloid","Astrocytes","Oligodendrocytes","Other"]


def input_cohorts():
    tc = pd.read_csv(DATA/"tcga_gbm_survival/tcga_gbm_ecm_survival_analysis_dataset.tsv",sep="\t")
    tc = tc.rename(columns={"patient_id":"subject","age_at_diagnosis_years":"age"})
    tc["sample"] = tc["sample"].astype(str)
    tc = tc[tc["sample"].str.fullmatch(r"TCGA-.{2}-.{4}-01")].copy()
    tc = tc.assign(sample_id=tc["sample"]).set_index("sample_id",verify_integrity=True)
    molecular=pd.read_csv(SRC/"Matrix_WHO2021.csv").rename(columns={"Patient_ID":"subject",
                                     "classification.2021_complete.labels":"WHO2021"})
    if molecular.subject.duplicated().any():
        raise ValueError("MONET patient mapping must be unique")
    tc=tc.join(molecular.set_index("subject")[["WHO2021"]],on="subject",validate="many_to_one")
    tc["strict_primary_IDHwt"]=tc.WHO2021.eq("glioblastoma_IDHwt") & tc.age.ge(18)
    pur=pd.read_csv(SRC/"tcga_absolute.tsv",sep="\t")
    pur=pur[pur["call status"].eq("called") & pur.purity.notna()]
    # A processed TCGA barcode can occur under several aliquot records. Report
    # their disagreement and use the median only at the matched tumor sample key.
    purity=pur.groupby("array").purity.agg(["median","size","min","max"]).rename(columns={"median":"ABSOLUTE_purity"})
    tc=tc.join(purity,on="sample",validate="many_to_one")
    tables={"TCGA":tc}
    for key in ("325","693"):
        src=DATA/"cgga_ecm_validation"/f"mRNAseq_{key}_primary_gbm_survival_analysis_dataset.tsv"
        c=pd.read_csv(src,sep="\t").rename(columns={"CGGA_ID":"subject","age_years":"age"})
        c=c.assign(sample=c.subject).set_index("sample",verify_integrity=True)
        c["strict_primary_IDHwt"]=(c.PRS_type.str.lower().eq("primary") &
             c.IDH_mutation_status.str.strip().str.casefold().eq("wildtype") & c.age.ge(18))
        tables["CGGA_"+key]=c
    for k,c in tables.items():
        c["male"]=c.sex.str.lower().map({"male":1,"female":0})
        if c.subject.duplicated().any():
            raise ValueError(f"Duplicate people in {k}")
    return tables


def read_samples(stream, samples, mapping=None):
    header=next(stream).rstrip("\r\n").split("\t")
    ids=pd.Index([x.strip('"') for x in header[1:]]).get_indexer(samples)
    if (ids<0).any():
        raise ValueError(f"{(ids<0).sum()} required samples missing from expression")
    ids+=1
    genes, values=[],[]
    for line in stream:
        raw=line.partition("\t")[0].strip('"')
        gene=mapping.get(raw.split(".")[0]) if mapping is not None else raw
        if not gene or gene.startswith("ENSG"):
            continue
        fields=line.rstrip("\r\n").split("\t")
        try:
            row=np.fromiter((float(fields[i]) for i in ids),dtype=np.float64,count=len(ids))
        except ValueError:
            continue
        if np.isfinite(row).all():
            values.append(row)
            genes.append(gene)
    x=pd.DataFrame(np.vstack(values),index=genes,columns=samples)
    return x.groupby(level=0,sort=True).mean().T


def matrices(tables):
    genome=PROJECT/"data/processed/gene_annotation/gencode_v50_ensembl_to_symbol.tsv"
    a=pd.read_csv(genome,sep="\t",usecols=["ensembl_gene_id","gene_name"]).dropna()
    gene_map=dict(zip(a.ensembl_gene_id,a.gene_name))
    f=PROJECT/"data/processed/disease_signature/xena_expression_gbm_gtex_brain_tpm.tsv.gz"
    with gzip.open(f,"rt",encoding="utf-8") as stream:
        logged=read_samples(stream,tables["TCGA"].index,gene_map)
    if logged.to_numpy().min() < -10.01:
        raise ValueError("Unexpected scale for TCGA Toil deposited expression")
    result={"TCGA":(np.exp2(logged)-0.001).clip(lower=0)}
    for key in ("325","693"):
        release=f"mRNAseq_{key}"
        f=ROOT/"data/external/CGGA"/release/f"CGGA.{release}.RSEM-genes.20200506.txt.zip"
        with ZipFile(f) as z:
            member,=[name for name in z.namelist() if not name.endswith("/") and not name.startswith("__MACOSX/")]
            with io.TextIOWrapper(z.open(member),encoding="utf-8") as stream:
                data=read_samples(stream,tables["CGGA_"+key].index)
        if (data<0).any().any():
            raise ValueError("Unexpected negative CGGA values")
        result["CGGA_"+key]=data
    return result


def reference():
    path=helper.OUT
    f=pd.read_csv(path/"features.tsv",sep="\t")
    m=pd.read_csv(path/"strata.tsv",sep="\t")
    with np.load(path/"strata_matrices.npz") as a:
        counts=a["raw"]
    unique=f.SYMBOL.notna() & ~f.SYMBOL.duplicated(keep=False)
    keys=f.loc[unique,"SYMBOL"]
    m["broad"]=m.compartment.where(m.compartment.isin(TYPES),"Other")
    profiles={}
    for (donor,group), s in m.groupby(["donor","broad"],observed=True):
        if s.n_cells.sum()<20:
            continue
        x=counts[s.index].sum(axis=0)
        profiles[(donor,group)]=x[unique]/x.sum()*1e6
    df=pd.DataFrame.from_dict(profiles,orient="index",columns=keys)
    df.index=pd.MultiIndex.from_tuples(df.index,names=["donor","cell_type"])
    return df


def calibrate(ref, universe, locked):
    avg=ref.groupby(level="cell_type").mean().reindex(TYPES)
    fitgenes=avg.columns.intersection(universe).difference(locked)
    pool=avg[fitgenes].dropna(axis=1)
    chosen=set()
    for cell in TYPES:
        bg=pool.drop(index=cell).max()
        score=np.log2((pool.loc[cell]+1)/(bg+1))
        # Limit features to expressed discriminatory markers, and fit all types jointly.
        chosen.update(score[pool.loc[cell].ge(10) & score.gt(.3)].nlargest(60).index)
    if len(chosen)<100:
        raise ValueError("Insufficient ECM-disjoint reference markers")
    design=pool[sorted(chosen)].T
    weights=1/np.sqrt(design.max(axis=1).clip(lower=10))
    return design,weights


def solve(matrix, weights, y):
    w=weights.to_numpy()
    fit=matrix.to_numpy()*w[:,None]
    results=[]
    for values in y[matrix.index].to_numpy():
        norm=np.max(values)
        if norm<=0:
            results.append(np.full(matrix.shape[1],np.nan))
            continue
        coefficient,resid=nnls(fit,values*w/norm)
        results.append(coefficient/coefficient.sum() if coefficient.sum()>0 else np.full(matrix.shape[1],np.nan))
    return pd.DataFrame(results,index=y.index,columns=matrix.columns)


def validate(ref, universe, locked):
    rows=[]
    rng=np.random.default_rng(5701)
    for donor in ref.index.get_level_values("donor").unique():
        train=ref.drop(index=donor,level="donor")
        test=ref.xs(donor).reindex(TYPES).dropna(how="all")
        if len(test)<6 or not {"Endothelial","Pericytes","Malignant"}.issubset(test.index):
            continue
        design,w=calibrate(train,universe,locked)
        concentrations=[10 if x=="Malignant" else (.6 if x in ["Endothelial","Pericytes","VLMC"] else 1.4)
                        for x in test.index]
        draws=rng.dirichlet(concentrations,100)
        y=pd.DataFrame(draws@test.to_numpy(),columns=test.columns)
        est=solve(design,w,y)
        for cell in TYPES:
            actual=draws[:,test.index.get_loc(cell)] if cell in test.index else np.zeros(len(draws))
            for i,(a,b) in enumerate(zip(actual,est[cell])):
                rows.append(dict(held_out_donor=donor,mixture=i,cell_type=cell,true_rna_fraction=a,
                                 estimated_rna_fraction=b))
    return pd.DataFrame(rows)


def score_panels(x, common, sets):
    shared=sorted(common)
    values=np.log2(1+x[shared])
    rank=(x[shared].rank(axis=1,method="average")-1)/(len(shared)-1)
    sd=values.std()
    z=(values-values.mean())/sd
    out={}
    for name,genes in sets.items():
        use=[g for g in genes if g in common]
        if len(use)<5:
            continue
        out[name+"_rank"]=rank[use].mean(axis=1)
        out[name+"_z"]=z[use].mean(axis=1)
    return pd.DataFrame(out,index=x.index),rank


def compare(dataset, cohort, rows, coeff, cor):
    all_covars=["MES","vascular","malignant","VLMC_alr","Myeloid_alr","Astrocytes_alr","Oligodendrocytes_alr"]
    d=dataset.dropna(subset=["ECM12_z",*all_covars]).copy()
    for name in ["ABSOLUTE_purity","Vascular_RNA_fraction","Immune_RNA_fraction","Stromal_RNA_fraction","Endothelial","Pericytes","Myeloid"]:
        if name in dataset:
            p=dataset[["ECM12_z",name]].dropna()
            if len(p)>=5:
                c=spearmanr(p.ECM12_z,p[name])
                cor.append(dict(cohort=cohort,variable=name,n=len(p),rho=c.statistic,p=c.pvalue))
    models={"MES":["MES"],"Vascular":["vascular"],"Joint":["MES","vascular"],"Joint_composition":all_covars}
    for model, terms in models.items():
        X=d[terms].copy()
        X=(X-X.mean())/X.std(ddof=1)
        X=sm.add_constant(X,has_constant="add")
        y=(d.ECM12_z-d.ECM12_z.mean())/d.ECM12_z.std(ddof=1)
        res=sm.OLS(y,X).fit(cov_type="HC3")
        rows.append(dict(cohort=cohort,model=model,n=len(d),r_squared=res.rsquared,adjusted_r_squared=res.rsquared_adj,
                         condition_index=np.linalg.cond(X)))
        for term in terms:
            reduced=sm.OLS(y,X.drop(columns=term)).fit()
            partial=(reduced.ssr-res.ssr)/reduced.ssr
            ci=res.conf_int().loc[term]
            coeff.append(dict(cohort=cohort,model=model,term=term,beta=res.params[term],
                              lcl=ci[0],ucl=ci[1],p=res.pvalues[term],partial_r2=partial,
                              vif=variance_inflation_factor(X.values,X.columns.get_loc(term))))


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    cohorts=input_cohorts()
    expression=matrices(cohorts)
    common=set.intersection(*(set(x.columns[x.notna().all() & x.std().gt(0)]) for x in expression.values()))
    sets=helper.load_sets()
    locked=sets["ECM12"]
    for gene in locked:
        sets["omit_"+gene]=[g for g in locked if g!=gene]
    sets["Verhaak_MES_disjoint"]=[g for g in sets["Verhaak_MES"] if g not in locked]
    if not set(locked).issubset(common):
        raise ValueError("Missing ECM12 genes from shared clinical expression")
    r=reference()
    for name,count in r.groupby(level="cell_type").size().reindex(TYPES).items():
        if count<4 or pd.isna(count):
            raise ValueError(f"Insufficient reference donors for {name}: {count}")
    v=validate(r,common,locked)
    if v.empty:
        raise ValueError("No valid reference holdout")
    v.to_csv(OUT/"reference_holdout_mixtures.tsv.gz",sep="\t",index=False)
    qc=v.assign(abs_error=(v.true_rna_fraction-v.estimated_rna_fraction).abs()).groupby("cell_type").agg(
        mae=("abs_error","mean"), n_donors=("held_out_donor","nunique"))
    qc.to_csv(OUT/"reference_holdout_accuracy.tsv",sep="\t")
    design,w=calibrate(r,common,locked)
    design.assign(weight=w).to_csv(OUT/"ecm_disjoint_reference_signatures.tsv",sep="\t")
    (OUT/"shared_rank_gene_universe.txt").write_text("\n".join(sorted(common))+"\n",encoding="utf-8")
    rr,cc,ss=[],[],[]
    for label,orig in cohorts.items():
        pheno=orig.copy()
        x=expression[label]
        score,rank=score_panels(x,common,sets)
        null_path=helper.OUT/"random_signature_draws.tsv.gz"
        if null_path.exists():
            # Store a rank-based survival input on the shared null-set gene space.
            null_genes=set(";".join(pd.read_csv(null_path,sep="\t",usecols=["genes"]).genes).split(";"))
            rank[sorted(null_genes & common)].to_csv(OUT/f"{label}_null_gene_ranks.tsv.gz",sep="\t",index_label="sample_key")
        fractions=solve(design,w,x)
        frame=pheno.join(score).join(fractions)
        frame["Vascular_RNA_fraction"]=frame.Endothelial+frame.Pericytes
        frame["Immune_RNA_fraction"]=frame.Myeloid
        frame["Stromal_RNA_fraction"]=frame.Vascular_RNA_fraction+frame.VLMC
        eps=1e-4
        frame["vascular"]=np.log((frame.Vascular_RNA_fraction+eps)/(frame.Other+eps))
        frame["malignant"]=np.log((frame.Malignant+eps)/(frame.Other+eps))
        for cell in ("VLMC","Myeloid","Astrocytes","Oligodendrocytes"):
            frame[cell+"_alr"]=np.log((frame[cell]+eps)/(frame.Other+eps))
        compare(frame.assign(MES=frame.Verhaak_MES_disjoint_z),label,rr,cc,ss)
        frame.to_csv(OUT/f"{label}_clinical_scores_and_composition.tsv",sep="\t",index_label="sample_key")
    pd.DataFrame(rr).to_csv(OUT/"variance_models.tsv",sep="\t",index=False)
    pd.DataFrame(cc).to_csv(OUT/"variance_model_coefficients.tsv",sep="\t",index=False)
    s=pd.DataFrame(ss)
    s["p_bh"]=multipletests(s.p,method="fdr_bh")[1]
    s.to_csv(OUT/"purity_and_cell_associations.tsv",sep="\t",index=False)
    (OUT/"composition_methods.json").write_text(json.dumps({
        "method":"weighted nonnegative least squares on linear-scale bulk and donor-balanced reference CPM",
        "interpretation":"relative RNA contributions, not absolute cell fractions; RNA-seq to nuclear reference transfer is not validated by synthetic mixtures alone",
        "circularity":"all ECM12 omitted from deconvolution; ECM12 removed from MES score in bulk variance models",
        "reference_source":"https://www.gbmspace.org/","TCGA_classification":"https://doi.org/10.6084/m9.figshare.28173476.v1",
        "purity":"https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5",
    },indent=2),encoding="utf-8")
    print(qc.to_string())


if __name__=="__main__":
    main()
