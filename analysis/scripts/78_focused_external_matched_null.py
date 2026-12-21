"""Benchmark the external pericyte ECM-12 contrast against matched random sets."""

import argparse
import importlib
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests


prior = importlib.import_module("75_focused_gse182109_cellular")
geo = prior.geo
OUT = prior.OUT


def profiles(archive, paths, feature, common, cells):
    with geo.open_counts_file(paths[0], archive) as stream:
        barcodes = pd.Index(pd.read_csv(stream, header=None, dtype=str)[0])
    index = barcodes.get_indexer(cells.barcode)
    if not barcodes.is_unique or not cells.barcode.is_unique or (index < 0).any():
        raise ValueError(f"Barcode linkage failed for {paths[-1].name}.")
    with geo.open_counts_file(paths[2], archive) as stream:
        x = mmread(stream).tocsc()[:, index].T.tocsr()
    depth = np.asarray(x.sum(axis=1)).ravel()
    if (depth <= 0).any():
        raise ValueError("Selected cells contain an empty library.")
    locations = pd.Series(feature.index, index=feature).loc[common].to_numpy()
    counts = x[:, locations].tocsr()
    counts.eliminate_zeros()
    target = cells.Assignment.eq("Pericytes").to_numpy()
    pooled_t = np.asarray(counts[target].sum(axis=0)).ravel()
    pooled_m = np.asarray(counts[~target].sum(axis=0)).ravel()
    ranks = (rankdata(pooled_t) - rankdata(pooled_m)) / (len(common) - 1)
    malignant = pooled_m / depth[~target].sum() * 10000
    log = counts.astype(np.float64)
    log.data = np.log2(1 + log.data * np.repeat(10000 / depth, np.diff(log.indptr)))
    sum_log = np.asarray(log.sum(axis=0)).ravel()
    log.data *= log.data
    sum_sq = np.asarray(log.sum(axis=0)).ravel()
    detected = counts.getnnz(axis=0)
    return ranks, malignant, sum_log, sum_sq, detected, len(cells)


def coherence(centered_profiles, draws):
    # Mean pairwise correlation in malignant donor expression, independent of vascular effects.
    result = []
    for block in np.array_split(draws, (len(draws) + 999) // 1000):
        transposed = centered_profiles[:, block].transpose(1, 0, 2)
        total = np.square(transposed.sum(axis=2)).sum(axis=1)
        result.extend((total - block.shape[1]) / (block.shape[1] * (block.shape[1]-1)))
    return np.asarray(result)


def null_results(features, target, pools, effects, malignant, common, rng):
    observed = effects[target].mean()
    x = np.log2(1 + malignant)
    x -= x.mean(axis=0)
    norm = np.linalg.norm(x, axis=0)
    stable = norm > 0
    x = np.divide(x, norm, where=stable, out=np.zeros_like(x))
    rows, balances, saved = [], [], []
    for name, candidates in pools.items():
        draws = geo.helper.null_sets(features, target, candidates, 10000, rng)
        null = effects[draws].mean(axis=1)
        iso = np.full(len(null), np.nan)
        close = np.zeros(len(null), dtype=bool)
        if stable[target].all():
            good = stable[draws].all(axis=1)
            obs_corr = coherence(x, target[None,:]).item()
            if good.any():
                iso[good] = coherence(x, draws[good])
            # Use a fixed correlation tolerance and describe its coverage.
            close = good & (np.abs(iso - obs_corr) <= .05)
        else:
            obs_corr = np.nan
        for sensitivity, keep in [("none", np.ones(len(null),dtype=bool)), ("malignant_coherence", close)]:
            v = null[keep]
            row = dict(pool=name, sensitivity=sensitivity, candidate_genes=len(candidates),
                       n_draws=len(v), observed=observed, observed_malignant_coherence=obs_corr)
            if len(v) >= 1000:
                row.update(null_median=np.median(v), null_lo=np.quantile(v,.025), null_hi=np.quantile(v,.975),
                           empirical_p=(1+(v>=observed).sum())/(1+len(v)),
                           percentile=100*((v<observed).sum()+.5*(v==observed).sum())/len(v))
            rows.append(row)
        for j,key in enumerate(["mean_logCP10K","sd_logCP10K","detection_fraction"]):
            v=features[draws,j].mean(axis=1)
            scale=features[candidates,j].std(ddof=1)
            a=features[target,j].mean()
            balances.append(dict(pool=name,feature=key,observed=a,null_mean=v.mean(),
                                 null_lo=np.quantile(v,.025),null_hi=np.quantile(v,.975),
                                 difference_in_candidate_sd=(a-v.mean())/scale if scale else np.nan))
        saved.append(pd.DataFrame(dict(pool=name,draw=np.arange(1,len(null)+1),effect=null,
                                       coherence=iso,within_coherence_caliper=close,
                                       genes=[";".join(g) for g in common.to_numpy()[draws]])))
    result=pd.DataFrame(rows)
    keep=result.sensitivity.eq("none") & result.empirical_p.notna()
    result.loc[keep,"p_holm_primary"]=multipletests(result.loc[keep,"empirical_p"],method="holm")[1]
    return result,pd.DataFrame(balances),pd.concat(saved,ignore_index=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",required=True,type=Path)
    args=parser.parse_args()
    meta=pd.read_csv(geo.SOURCE,sep="\t",index_col=0,low_memory=False)
    meta=meta.loc[meta.Type.eq("GBM") & meta.Grade.astype(str).eq("IV") & meta.Assignment.isin(geo.GROUPS)]
    roster=geo.select_pairs(meta)
    eligible=roster.query("panel=='author' and target=='Pericytes'").set_index("GSMID")
    expected=pd.read_csv(OUT/"gse182109_specimen_effects.tsv",sep="\t").query(
        "panel=='author' and target=='Pericytes' and score=='ECM12' and method=='pseudobulk_rank'").set_index("specimen")
    if set(expected.index)!=set(eligible.index):
        raise ValueError("External pseudobulk roster changed.")
    definitions=geo.helper.load_sets()
    with tarfile.open(args.archive,"r:") as ar:
        triplets=geo.archive_triplets(ar,sorted(roster.GSMID.unique()))
        feature={gsm:prior.genes_in(ar,p[1]) for gsm,p in triplets.items()}
        common=pd.Index(sorted(set.intersection(*(set(g) for g in feature.values()))))
        target=common.get_indexer(definitions["ECM12"])
        if (target<0).any() or len(target)!=12:
            raise ValueError("Incomplete ECM-12 membership.")
        effect, malignant, moments=[],[],[]
        for gsm, row in eligible.iterrows():
            cells=meta.loc[meta.GSMID.eq(gsm)&meta.Assignment.isin(["Pericytes","Glioma"])]
            actual=cells.Assignment.value_counts()
            if actual.Pericytes!=row.Pericytes or actual.Glioma!=row.Glioma:
                raise ValueError(f"Frozen cell counts changed for {gsm}.")
            r,m,*features=profiles(ar,triplets[gsm],feature[gsm],common,cells)
            np.testing.assert_allclose(r[target].mean(),expected.loc[gsm,"difference"],rtol=0,atol=1e-10)
            effect.append(r)
            malignant.append(m)
            moments.append(features)
            print(f"Processed external specimen {gsm}",flush=True)
    total=sum(item[-1] for item in moments)
    log_sum,log_sq,det=(np.sum([item[j] for item in moments],axis=0) for j in range(3))
    features=np.column_stack([log_sum/total,np.sqrt(np.maximum((log_sq-log_sum**2/total)/(total-1),0)),det/total])
    e=pd.DataFrame(effect).groupby(eligible.Patient.to_numpy()).mean()
    m=pd.DataFrame(malignant).groupby(eligible.Patient.to_numpy()).mean().reindex(e.index)
    available=(features[:,1]>0)&(features[:,2]>0)&~common.isin(definitions["ECM12"])
    matrix=set(definitions["core_matrisome"]+definitions["associated_matrisome"])
    pools={"detectable_transcriptome":np.flatnonzero(available),"matrisome":np.flatnonzero(available & common.isin(matrix))}
    result,balance,draws=null_results(features,target,pools,e.mean().to_numpy(),m.to_numpy(),common,
                                      np.random.default_rng(7801))
    result["n_donors"]=len(e)
    result["n_specimens"]=len(eligible)
    result.to_csv(OUT/"gse182109_matched_null_summary.tsv",sep="\t",index=False)
    balance.to_csv(OUT/"gse182109_matched_null_balance.tsv",sep="\t",index=False)
    draws.to_csv(OUT/"gse182109_matched_null_draws.tsv.gz",sep="\t",index=False)
    print(result.to_string(index=False))


if __name__=="__main__":
    main()
