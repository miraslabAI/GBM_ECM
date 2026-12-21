"""Describe ECM-12 variation and marker association within annotated pericytes."""

import importlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr


ROOT=Path(__file__).resolve().parents[2]/"results/major_revision"
OUT=ROOT/"focused_revision"
prior=importlib.import_module("52_revision_nuclear_benchmark")
MARKERS=["RGS5","CSPG4","PDGFRB","ABCC9","KCNJ8"]


def regress_ranks(g):
    a,b=(rankdata(g[col]) for col in ["ECM12","identity"])
    depth=rankdata(g.mean_log1p_umi)
    if np.std(depth)==0:
        return np.nan
    design=np.column_stack([np.ones(len(g)),depth])
    e=a-design@np.linalg.lstsq(design,a,rcond=None)[0]
    i=b-design@np.linalg.lstsq(design,b,rcond=None)[0]
    return np.corrcoef(e,i)[0,1] if min(e.std(),i.std())>1e-8 else np.nan


def main():
    p=prior.OUT
    s=pd.read_csv(p/"strata.tsv",sep="\t")
    f=pd.read_csv(p/"features.tsv",sep="\t")
    locked=prior.load_sets()["ECM12"]
    cols=np.array([np.flatnonzero(f.SYMBOL.eq(g)).item() for g in locked+MARKERS])
    if set(locked)&set(MARKERS):
        raise ValueError("The biological marker panel overlaps ECM-12.")
    with np.load(p/"strata_matrices.npz") as archive:
        sums=archive["logsum"][:,cols]
        square=archive["log_square"][1,cols]
    pool=s.compartment.isin(prior.MAIN)
    n=s.loc[pool,"n_cells"].sum()
    total=sums[pool].sum(axis=0,dtype=np.float64)
    sd=np.sqrt((square-total**2/n)/(n-1))
    if not (sd>0).all():
        raise ValueError("Invalid reference variance for a fixed gene.")
    peri=s.compartment.eq("Pericytes")
    pieces=[]
    for label,mask in {"Pericytes":peri,"Pericytes 1":peri&s.detail.eq("Pericytes 1"),
                       "Pericytes 2":peri&s.detail.eq("Pericytes 2")}.items():
        sites,(logged,)=prior.group_matrices(s,(sums,),{label:mask})
        z=(logged/sites.n_cells.to_numpy()[:,None]-total/n)/sd
        sites["ECM12"]=z[:,:len(locked)].mean(axis=1)
        sites["identity"]=z[:,len(locked):].mean(axis=1)
        sites["mean_log1p_umi"]=sites.set_index(["donor","site"]).index.map(
            s.loc[mask].assign(weighted=lambda t:t.mean_log1p_umi*t.n_cells)
            .groupby(["donor","site"]).apply(lambda t:t.weighted.sum()/t.n_cells.sum(),include_groups=False))
        pieces.append(sites)
    sites=pd.concat(pieces,ignore_index=True)
    results=[]
    for cut in (10,20):
        for (group,donor),d in sites[sites.n_cells.ge(cut)].groupby(["group","donor"]):
            if len(d)<4:
                continue
            results.append(dict(min_nuclei=cut,group=group,donor=donor,n_sites=len(d),
                                ECM12_range=d.ECM12.max()-d.ECM12.min(),
                                marker_spearman=spearmanr(d.ECM12,d.identity).statistic,
                                marker_depth_partial_rank=regress_ranks(d)))
    tab=pd.DataFrame(results)
    sites.to_csv(OUT/"within_pericyte_program_sites.tsv",sep="\t",index=False)
    tab.to_csv(OUT/"within_pericyte_program_donors.tsv",sep="\t",index=False)
    print(tab.groupby(["min_nuclei","group"]).agg(n_donors=("donor","size"),median_range=("ECM12_range","median"),
          median_rho=("marker_spearman","median"),median_partial_rho=("marker_depth_partial_rank","median")).to_string())


if __name__=="__main__":
    main()
