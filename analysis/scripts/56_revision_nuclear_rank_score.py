"""Run per-nucleus capped Mann–Whitney rank scoring and depth sensitivity."""
import argparse
import importlib
import json

import anndata as ad
from numba import njit, prange, set_num_threads
import numpy as np
import pandas as pd
from scipy.stats import rankdata

aggregate = importlib.import_module("49_revision_nuclear_aggregate")
bench = importlib.import_module("52_revision_nuclear_benchmark")


@njit(parallel=True)
def capped_ranks(indptr, counts, focus_counts, cap):
    result = np.empty(focus_counts.shape, dtype=np.float32)
    for i in prange(len(indptr)-1):
        begin,end = indptr[i],indptr[i+1]
        hist = np.bincount(counts[begin:end])
        above = 0
        ranks = np.empty(len(hist),dtype=np.float32)
        for j in range(len(hist)-1,0,-1):
            ranks[j] = min(cap,above+(hist[j]+1)/2)
            above += hist[j]
        for k in range(focus_counts.shape[1]):
            value = focus_counts[i,k]
            result[i,k] = ranks[value] if value>0 else cap
    return result


def u_score(ranks, cap):
    n = ranks.shape[1]
    minimum = n*(n+1)/2
    return np.clip(1-(ranks.sum(axis=1)-minimum)/(n*cap-minimum),0,1)


def core(args):
    source = ad.read_h5ad(aggregate.SOURCE,backed="r")
    try:
        meta = aggregate.classify(source.obs)
        meta["broad"] = meta.compartment
        meta.loc[meta.compartment.eq("Malignant") & meta.detail.eq("MES"),"broad"] = "MES_strict"
        keep = meta.compartment.isin(["Endothelial","Pericytes","Malignant"]).to_numpy()
        locked = bench.load_sets()["ECM12"]
        names = source.var["SYMBOL"]
        cols = [np.flatnonzero(names.eq(gene).to_numpy()).item() for gene in locked]
        pieces = []
        cap = args.max_rank
        matrix = source.X
        for start in range(0,source.n_obs,4096):
            stop = min(start+4096,source.n_obs)
            local = keep[start:stop]
            if not local.any():
                continue
            block = matrix[start:stop][local]
            block.eliminate_zeros()
            target = block[:,cols].toarray().astype(np.int32)
            ranks = capped_ranks(block.indptr,block.data.astype(np.int32),target,cap)
            sub = meta.iloc[start:stop].loc[local,["donor","site","compartment","broad"]].copy()
            sub["UMI"] = np.asarray(block.sum(axis=1)).ravel()
            sub["ECM12"] = u_score(ranks,cap)
            sub["ECM11_no_FN1"] = u_score(ranks[:,[g!="FN1" for g in locked]],cap)
            pieces.append(sub)
            if start%(40*4096)==0:
                print(f"Processed {stop:,} / {source.n_obs:,}",flush=True)
        cells=pd.concat(pieces,ignore_index=True)
    finally:
        source.file.close()
    # Match count strata within site without fitting an outcome-driven depth rule.
    cells["depth_bin"] = np.searchsorted(np.array([500,1000,2000,4000,8000,16000,32000]),
                                        cells.UMI,side="right")
    return cells


def summary(cells, args):
    metrics=["ECM12","ECM11_no_FN1"]
    rng = np.random.default_rng(5601)
    site_rows, estimates, omitted = [],[],[]
    for target in ["Endothelial","Pericytes"]:
        for ref in ["Malignant","MES_strict"]:
            reference = cells.compartment.eq("Malignant") if ref=="Malignant" else cells.broad.eq("MES_strict")
            strata = cells.loc[cells.compartment.eq(target) | reference].copy()
            strata["arm"] = np.where(strata.compartment.eq(target),"target","reference")
            for (donor,site), group in strata.groupby(["donor","site"],observed=True):
                counts=group.arm.value_counts()
                if counts.get("target",0)<10 or counts.get("reference",0)<10:
                    continue
                unweighted=group.groupby("arm")[metrics].mean()
                for name,value in (unweighted.loc["target"]-unweighted.loc["reference"]).items():
                    site_rows.append(dict(target=target,reference=ref,donor=donor,site=site,metric=name,
                                          method="equal_site",difference=value))
                pairs=group.groupby(["depth_bin","arm"],observed=True)
                n=pairs.size().unstack(fill_value=0)
                means=pairs[metrics].mean().unstack()
                common=n.min(axis=1)
                matched=common[common>0]
                if matched.sum()<10:
                    continue
                d=means.xs("target",axis=1,level="arm")-means.xs("reference",axis=1,level="arm")
                for name,value in d.loc[matched.index].mul(matched,axis=0).sum().div(matched.sum()).items():
                    site_rows.append(dict(target=target,reference=ref,donor=donor,site=site,metric=name,
                                          method="within_site_depth_bin_matched",
                                          difference=value,n_effective_depth_matched=matched.sum()))
    sites=pd.DataFrame(site_rows)
    keys=["target","reference","metric","method"]
    donors=sites.groupby([*keys,"donor"],observed=True).difference.mean().reset_index()
    for ki, group in donors.groupby(keys,observed=True):
        common=dict(zip(keys,ki))
        estimates.append(common | bench.inference(group.difference,rng))
        for donor in group.donor:
            omitted.append(common | {"omitted":donor} | bench.inference(group.loc[group.donor.ne(donor),"difference"],rng))
    path=aggregate.OUT
    sites.to_csv(path/"nuclear_rank_site_effects.tsv",sep="\t",index=False)
    donors.to_csv(path/"nuclear_rank_donor_effects.tsv",sep="\t",index=False)
    pd.DataFrame(estimates).to_csv(path/"nuclear_rank_summary.tsv",sep="\t",index=False)
    pd.DataFrame(omitted).to_csv(path/"nuclear_rank_loo.tsv",sep="\t",index=False)
    (path/"nuclear_rank_methods.json").write_text(json.dumps({
        "max_rank":args.max_rank,"zero_counts":"rank cap",
        "positive_ties":"average ranks","weighting":"equal site within donor, equal donor",
        "depth_bins":[500,1000,2000,4000,8000,16000,32000],"bootstrap_replicates":bench.BOOT,
        "source":"https://doi.org/10.1093/bioinformatics/btag055",
    },indent=2),encoding="utf-8")
    print(pd.DataFrame(estimates).to_string(index=False))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--max-rank",type=int,default=1500)
    p.add_argument("--smoke-test",action="store_true")
    args=p.parse_args()
    if args.max_rank<12 or args.threads<1:
        p.error("max-rank must be at least 12 and threads must be positive")
    set_num_threads(args.threads)
    toy=np.array([[0,1,2,2,0,4],[3,0,0,3,1,0]], dtype=np.int32)
    pos=toy[:,[0,2,3,5]]
    expected=rankdata(-toy,axis=1)[:,[0,2,3,5]]
    expected[pos==0]=args.max_rank
    actual=capped_ranks(np.array([0,4,7]),toy[toy>0],pos,args.max_rank)
    np.testing.assert_allclose(actual,expected)
    if args.smoke_test:
        print("Capped rank kernel passed the dense-rank comparison.")
        return
    summary(core(args),args)


if __name__=="__main__":
    main()
