"""Fit leave-one-donor-out, ECM-disjoint spatial RNA references in GBM-Space."""

import argparse
import importlib
import h5py
import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.sparse import csr_matrix
from scipy.stats import spearmanr


bulk=importlib.import_module("57_revision_bulk_reference")
prior=importlib.import_module("81_focused_visium_spatial_dependence")
OUT=prior.OUT
ATLAS=bulk.OUT.parents[2]/"data/spatial/gbm_space"
SCORES=prior.SCORES
FRACTIONS={"vascular_combined":("Endothelial","Pericytes"),
           "endothelial":("Endothelial",),"pericytes":("Pericytes",)}


def build_design(ref, donor, genes, excluded):
    train=ref.drop(index=donor,level="donor")
    if donor in train.index.get_level_values("donor"):
        raise ValueError(f"Donor {donor} leaked into reference.")
    design,weight=bulk.calibrate(train,genes,excluded)
    if set(design.index)&set(excluded) or design.isna().any().any():
        raise ValueError(f"Invalid feature selection for {donor}.")
    a=design.to_numpy()*weight.to_numpy()[:,None]
    q,r=np.linalg.qr(a,mode="reduced")
    if np.linalg.cond(r)>1000:
        raise ValueError(f"Reference fit is ill-conditioned for {donor}.")
    return design,weight,q,r


def fit_profile(raw, design, weights, q, r, genes):
    x=raw[:,genes.get_indexer(design.index)].toarray().astype(float)
    weighted=x*weights.to_numpy()
    reduced=weighted@q
    result=np.stack([nnls(r,v)[0] for v in reduced])
    total=result.sum(axis=1,keepdims=True)
    fractions=np.divide(result,total,out=np.full_like(result,np.nan),where=total>0)
    return pd.DataFrame(fractions,columns=design.columns)


def gene_features(atlas):
    var=atlas["var"]
    names=pd.Index(var[var.attrs["_index"]].asstr()[()])
    typ=var["feature_types"]
    categories=typ["categories"].asstr()[()]
    codes=typ["codes"][()]
    flag=np.zeros(len(codes),dtype=bool)
    known=codes>=0
    flag[known]=categories[codes[known]]=="Gene Expression"
    return names,flag,int(np.sum(codes==np.flatnonzero(categories=="Cell state abundances").item()))


def spot_block(path, group, gene_panels):
    with h5py.File(path) as atlas:
        names,flag,n_abundance=gene_features(atlas)
        pos_gene=np.flatnonzero(flag)
        unique=~names[pos_gene].duplicated(keep=False)
        lookup=pd.Series(pos_gene[unique],index=names[pos_gene][unique])
        obs=atlas["obs"]
        keys=pd.Index(obs[obs.attrs["_index"]].asstr()[()])
        pos=keys.get_indexer(group.spot)
        if (pos<0).any() or not group.spot.is_unique or not keys.is_unique:
            raise ValueError(f"Invalid frozen spot roster for {path.name}.")
        union=pd.Index(sorted(set().union(*gene_panels)))
        x=atlas["X"]
        if x.attrs["encoding-type"]!="csr_matrix":
            raise ValueError(f"Unexpected count encoding for {path.name}.")
        counts=csr_matrix((x["data"][()],x["indices"][()],x["indptr"][()]),shape=tuple(x.attrs["shape"]))
        block=counts[pos][:,lookup.loc[union].to_numpy()]
        provenance=dict(has_q05_cell_abundance="q05_cell_abundance_w_sf" in atlas["obsm"],
                        has_means_cell_abundance="means_cell_abundance_w_sf" in atlas["obsm"],
                        spatial_abundance_labels=n_abundance)
        return block,union,provenance


def regress(group,fitted,donor,section,panel,rng):
    rows=[]
    for label,components in FRACTIONS.items():
        v=fitted[list(components)].sum(axis=1,skipna=False).to_numpy()
        m=fitted.Malignant.to_numpy()
        other=np.maximum(1-v-m,0)
        eps=1e-4
        x=np.column_stack([np.log((v+eps)/(other+eps)),np.log((m+eps)/(other+eps)),np.log1p(group.umi)])
        ok=np.isfinite(x).all(axis=1)
        if ok.sum()<40 or (x[ok].std(axis=0)<1e-6).any():
            continue
        xy=group.loc[ok,["x","y"]].to_numpy()
        spacing=np.median(prior.cKDTree(xy).query(xy,k=2)[0][:,1])
        if spacing<=0:
            raise ValueError(f"Zero spot spacing for {section}.")
        x=x[ok]
        x=np.column_stack([np.ones(len(x)),(x-x.mean(0))/x.std(0)])
        inverse=np.linalg.pinv(x)
        if np.linalg.matrix_rank(x)<x.shape[1] or np.linalg.cond(x)>1000:
            continue
        deposited=group[["endothelial_fraction","pericyte_fraction"]].rename(
            columns={"endothelial_fraction":"Endothelial","pericyte_fraction":"Pericytes"})
        d=deposited[list(components)].sum(axis=1).to_numpy()
        rho=spearmanr(v[ok],d[ok]).statistic if min(v[ok].std(),d[ok].std())>0 else np.nan
        for score in SCORES:
            y=group[score].to_numpy(dtype=np.float32 if score.startswith("rank") else np.float64)[ok]
            if not np.isfinite(y).all() or y.std()<1e-7:
                continue
            y=(y-y.mean())/y.std()
            beta=inverse@y
            residual=y-x@beta
            widths={}
            for width in (5,10):
                e,n=prior.block_errors(xy,residual,inverse[1],spacing,width,rng)
                if e is not None:
                    widths[width]=beta[1]+e
            rows.append(dict(donor=donor,section=section,score=score,
                             test=f"{panel}__{label}", coefficient=beta[1],widths=widths,
                             n_spots=len(y),deposited_vs_RNA_spearman=rho,
                             zero_estimate_fraction=(v[ok]==0).mean()))
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sections",nargs="+",help="Optional subset for a preflight.")
    args=p.parse_args()
    columns=["donor","section","spot","x","y","umi","endothelial_fraction","pericyte_fraction",*SCORES]
    spots=pd.read_csv(prior.ROOT/"spatial/visium_spot_scores_and_composition.tsv.gz",sep="\t",usecols=columns)
    if args.sections:
        if not set(args.sections).issubset(spots.section):
            raise ValueError("A requested section is absent from the frozen roster.")
        spots=spots[spots.section.isin(args.sections)]
    # Run 54 used a gene universe shared by all included spatial sections.
    candidate_paths=sorted(ATLAS.glob("*.h5ad"))
    frozen=pd.read_csv(prior.ROOT/"spatial/visium_spot_scores_and_composition.tsv.gz",sep="\t",usecols=["section"])
    roster=set(frozen.section)
    paths={f.stem:f for f in candidate_paths if f.stem in roster}
    if paths.keys()!=roster:
        raise ValueError("Visium file roster changed.")
    common=None
    for path in paths.values():
        with h5py.File(path) as atlas:
            names,flag,_=gene_features(atlas)
            names=names[flag]
            names=set(names[~names.duplicated(keep=False)])
            common=names if common is None else common&names
    reference=bulk.reference()
    sets=bulk.helper.load_sets()
    excluded={"ECM12_disjoint":sets["ECM12"],
              "ECM12_M17_MES_disjoint":sorted(set(sets["ECM12"]+sets["M17"]+sets["Verhaak_MES"]))}
    rng=np.random.default_rng(8201)
    rows,provenance,coverage=[],[],[]
    for donor,subset in spots.groupby("donor"):
        panels={name:build_design(reference,donor,common,genes) for name,genes in excluded.items()}
        for panel,(design,_,_,_) in panels.items():
            coverage.extend(dict(donor=donor,panel=panel,gene=g) for g in design.index)
        for section,group in subset.groupby("section",sort=False):
            raw,genes,pub=spot_block(paths[section],group,[p[0].index for p in panels.values()])
            provenance.append(dict(donor=donor,section=section,**pub))
            for panel,(design,w,q,r) in panels.items():
                fitted=fit_profile(raw,design,w,q,r,genes)
                rows.extend(regress(group,fitted,donor,section,panel,rng))
            print(f"Processed {section}",flush=True)
    results=pd.DataFrame(rows)
    if results.empty:
        raise ValueError("No eligible spatial association models.")
    summary=prior.conclude(results,rng)
    output=OUT if not args.sections else OUT/"visium_reference_preflight"
    output.mkdir(parents=True,exist_ok=True)
    for label,table in [("summary",summary),("sections",results.drop(columns="widths")),
                        ("feature_coverage",pd.DataFrame(coverage)),("deposited_provenance",pd.DataFrame(provenance))]:
        table.to_csv(output/f"visium_disjoint_reference_{label}.tsv",sep="\t",index=False)
    print(summary.to_string(index=False))


if __name__=="__main__":
    main()
