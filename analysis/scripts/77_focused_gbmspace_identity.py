"""Audit GBM-Space vascular marker identity and repeat matched ECM-12 contrasts."""

import importlib
from pathlib import Path
import warnings

import anndata as ad
import numpy as np
import pandas as pd


agg = importlib.import_module("49_revision_nuclear_aggregate")
bench = importlib.import_module("52_revision_nuclear_benchmark")
ext = importlib.import_module("75_focused_gse182109_cellular")
OUT = bench.OUT.parent / "focused_revision"
KEYS = ["donor", "site", "compartment"]
GROUPS = ["Pericytes", "Endothelial", "VLMC", "Malignant"]


def extract(atlas, marker_sets, locked, names):
    meta = agg.classify(atlas.obs)
    needed = meta.compartment.isin(GROUPS)
    meta["doublet_score"] = pd.to_numeric(atlas.obs.doublet_scores, errors="coerce")
    meta["cnv_corr"] = pd.to_numeric(atlas.obs.cnv_corr, errors="coerce")
    # Fixed quantile sensitivity, applied within donor on the full published nuclei roster.
    cut = meta.groupby("donor").doublet_score.transform("quantile", q=.95)
    meta["passes_doublet_gate"] = meta.doublet_score.notna() & meta.doublet_score.le(cut)
    cols = [np.flatnonzero(names.eq(gene)).item() for gene in locked]
    all_genes = list(dict.fromkeys([*locked, *(g for genes in marker_sets.values() for g in genes)]))
    selected = [np.flatnonzero(names.eq(gene)).item() for gene in all_genes]
    frozen = pd.read_csv(bench.OUT/"strata.tsv",sep="\t")
    pool = frozen.compartment.isin(bench.MAIN)
    n = frozen.loc[pool,"n_cells"].sum()
    with np.load(bench.OUT/"strata_matrices.npz") as f:
        sums = f["logsum"][pool][:,cols].sum(axis=0,dtype=np.float64)
        squares = f["log_square"][1,cols]
    center=sums/n
    scale=np.sqrt((squares-sums**2/n)/(n-1))
    if not (scale>0).all():
        raise ValueError("Frozen ECM gene standardization failed.")
    blocks=[]
    for lo in range(0,atlas.n_obs,8192):
        hi=min(atlas.n_obs,lo+8192)
        keep=needed.iloc[lo:hi].to_numpy()
        if not keep.any():
            continue
        x=atlas.X[lo:hi][keep]
        depth=np.asarray(x.sum(axis=1)).ravel()
        counts=x[:,selected].toarray()
        if (depth<=0).any():
            raise ValueError("Zero-depth nucleus in identity analysis.")
        values=np.log2(1+10000*counts/depth[:,None])
        block=meta.iloc[lo:hi].loc[keep].copy()
        block["umi"]=depth
        block["ECM12"]=((values[:,:len(locked)]-center)/scale).mean(axis=1)
        for i,gene in enumerate(all_genes):
            block["log_"+gene]=values[:,i]
            block["det_"+gene]=counts[:,i]>0
        blocks.append(block)
        if lo % (20*8192)==0:
            print(f"Read {hi:,}/{atlas.n_obs:,} nuclei",flush=True)
    return pd.concat(blocks,verify_integrity=True), all_genes


def matched(data, gate, name, reference, donors, rows, rng):
    peri=data.compartment.eq("Pericytes") & gate
    controls=(data.compartment.eq("Malignant") & data.detail.eq("MES") if reference=="MES"
              else data.compartment.eq(reference))
    t=data.loc[peri|controls].copy()
    t["arm"]=np.where(t.compartment.eq("Pericytes"),"target","reference")
    g=t.groupby(["donor","site","arm"]).ECM12.agg(["size","mean"]).unstack("arm")
    paired=g[g["size"].reindex(columns=["target","reference"]).ge(10).all(axis=1)]
    delta=(paired["mean"]["target"]-paired["mean"]["reference"]).groupby("donor").mean()
    key=dict(gate=name,reference=reference,n_sites=len(paired))
    rows.append(key | bench.inference(delta,rng))
    donors.extend(key | dict(donor=k,difference=v) for k,v in delta.items())


def main():
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Variable names are not unique.*")
        atlas=ad.read_h5ad(agg.SOURCE,backed="r")
    try:
        names=atlas.var.SYMBOL.reset_index(drop=True)
        valid=set(names[~names.duplicated(keep=False)].dropna())
        marker_sets={k:[g for g in genes if g in valid] for k,genes in ext.MARKERS.items()}
        locked=bench.load_sets()["ECM12"]
        if len(locked)!=12 or not set(locked).issubset(valid) or min(map(len,marker_sets.values()))<3:
            raise ValueError("Required independent identity or ECM marker coverage is incomplete.")
        data, genes=extract(atlas,marker_sets,locked,names)
    finally:
        atlas.file.close()
    # Detection-based sensitivity on author-labelled pericytes. No labels are reassigned.
    detected={k:data[["det_"+g for g in cols]].sum(axis=1) for k,cols in marker_sets.items()}
    support=detected["Pericyte"].ge(2)
    ambiguity=pd.concat([detected[k].ge(2) for k in detected if k!="Pericyte"],axis=1).any(axis=1)
    gates={"author":pd.Series(True,index=data.index),
           "doublet_score_below_donor_p95":data.passes_doublet_gate,
           "independent_marker_support":support&~ambiguity,
           "marker_support_and_doublet_sensitivity":support&~ambiguity&data.passes_doublet_gate}
    rows, donors = [], []
    rng=np.random.default_rng(7701)
    for label,gate in gates.items():
        for reference in ("Malignant","MES","Endothelial","VLMC"):
            matched(data,gate,label,reference,donors,rows,rng)
    summary=pd.DataFrame(rows)
    old=pd.read_csv(OUT/"gbmspace_pericyte_specificity_summary.tsv",sep="\t")
    base=old.query("method=='mean_nuclear_z' and min_cells==10 and panel=='ECM12'").set_index("reference")
    actual=summary.query("gate=='author'").set_index("reference")
    np.testing.assert_array_equal(actual.n_sites,base.loc[actual.index,"n_sites"])
    np.testing.assert_allclose(actual.mean_difference,base.loc[actual.index,"mean_difference"],atol=2e-6,rtol=0)
    dot=[]
    for gene in genes:
        t=data.groupby(["donor","compartment"]).agg(
            n_nuclei=("ECM12","size"), mean_logCP10K=("log_"+gene,"mean"),
            fraction_detected=("det_"+gene,"mean")).reset_index()
        dot.append(t.assign(gene=gene))
    for suffix,value in (("summary",summary),("donors",pd.DataFrame(donors)),("markers",pd.concat(dot,ignore_index=True))):
        value.to_csv(OUT/f"gbmspace_pericyte_identity_{suffix}.tsv",sep="\t",index=False)
    peri=data.compartment.eq("Pericytes")
    gate_table=pd.DataFrame({name:gate[peri] for name,gate in gates.items()}).join(data.loc[peri,KEYS])
    gate_table.groupby(["donor","site"])[list(gates)].sum().to_csv(OUT/"gbmspace_pericyte_identity_gate_counts.tsv",sep="\t")
    print(summary.to_string(index=False))


if __name__=="__main__":
    main()
