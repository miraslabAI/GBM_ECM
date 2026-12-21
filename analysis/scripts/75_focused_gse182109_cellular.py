"""Reevaluate external ECM localization using local GSE182109 counts."""

import argparse
import importlib
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata, wilcoxon


geo = importlib.import_module("61_revision_gse182109_cellular")
ranker = importlib.import_module("56_revision_nuclear_rank_score")
OUT = geo.OUT.parent / "focused_revision"
MARKERS = {
    "Pericyte": ["RGS5","CSPG4","PDGFRB","ABCC9","KCNJ8"],
    "Fibroblast_VLMC": ["DCN","LUM","COL1A2","PDGFRA"],
    "Smooth_muscle": ["ACTA2","TAGLN","MYH11"],
    "Endothelial": ["PECAM1","VWF","CLDN5","KDR"],
}
DEPTH_BINS = [500,1000,2000,4000,8000,16000,32000]
CAP = 1500


def genes_in(archive, member):
    with geo.open_counts_file(member, archive) as stream:
        x = pd.read_csv(stream, sep="\t", header=None, dtype=str)
    if 2 in x:
        x = x[x[2].eq("Gene Expression")]
    return x.loc[~x[1].duplicated(keep=False),1]


def fit_sample(archive, members, cells, features, common, panels, dot_genes):
    bp,_,mp=members
    with geo.open_counts_file(bp,archive) as stream:
        barcode=pd.read_csv(stream,header=None,dtype=str)[0]
    take=pd.Index(barcode).get_indexer(cells.barcode)
    if (take<0).any() or not barcode.is_unique or not cells.barcode.is_unique:
        raise ValueError(f"Barcode linkage failed for {mp.name}.")
    with geo.open_counts_file(mp,archive) as stream:
        raw=mmread(stream).tocsc()[:,take].T.tocsr()
    if raw.shape[0]!=len(cells) or max(features.index)>=raw.shape[1]:
        raise ValueError(f"Matrix dimensions failed for {mp.name}.")
    # The rank representation uses the common, uniquely mapped expression universe.
    lookup=pd.Series(features.index,index=features)
    counts=raw[:,lookup.loc[common].to_numpy()].tocsr()
    counts.eliminate_zeros()
    depth=np.asarray(raw.sum(axis=1)).ravel()
    if (depth<=0).any():
        raise ValueError(f"Empty selected count library in {mp.name}.")
    lock=panels["ECM12"]
    locked_counts=counts[:,lock].toarray().astype(np.int32)
    ranks=ranker.capped_ranks(counts.indptr,counts.data.astype(np.int32),locked_counts,CAP)
    meta=cells[["Patient","GSMID","Assignment","CopyKatPrediction"]].copy()
    meta["bin"]=np.searchsorted(DEPTH_BINS,depth,side="right")
    meta["rank_score"]=ranker.u_score(ranks,CAP)
    dot_counts=counts[:,dot_genes.to_numpy()].toarray()
    log=np.log2(1+10000*dot_counts/depth[:,None])
    summary=[]
    dots=[]
    for label, valid in (("author",np.ones(len(meta),dtype=bool)),
                         ("CNV_concordant",meta.CopyKatPrediction.eq(
                             np.where(meta.Assignment.eq("Glioma"),"aneuploid","diploid")).to_numpy())):
        for arm in geo.GROUPS:
            mask=valid & meta.Assignment.eq(arm).to_numpy()
            if not mask.any():
                continue
            pooled=np.asarray(counts[mask].sum(axis=0)).ravel()
            pool_rank=(rankdata(pooled)-1)/(len(common)-1)
            info=dict(donor=meta.Patient.iloc[0],specimen=meta.GSMID.iloc[0],panel=label,arm=arm,n_cells=int(mask.sum()))
            summary.append(info|{name:pool_rank[pos].mean() for name,pos in panels.items()})
            if label=="author":
                for i,gene in enumerate(dot_genes.index):
                    dots.append(info|dict(gene=gene,mean_logCP10K=log[mask,i].mean(),
                                          fraction_detected=(dot_counts[mask,i]>0).mean()))
        sub=meta.loc[valid].copy()
        sub["panel"]=label
        yield sub, summary, dots


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",required=True,type=Path)
    parser.add_argument("--threads",type=int,default=4)
    cli=parser.parse_args()
    ranker.set_num_threads(cli.threads)
    cells=pd.read_csv(geo.SOURCE,sep="\t",index_col=0,low_memory=False)
    cells=cells[cells.Type.eq("GBM") & cells.Grade.astype(str).eq("IV") & cells.Assignment.isin(geo.GROUPS)]
    roster=geo.select_pairs(cells)
    definitions=geo.helper.load_sets()
    definitions["Pericyte_identity_markers"]=MARKERS["Pericyte"]
    markers=list(dict.fromkeys(definitions["ECM12"]+[g for panel in MARKERS.values() for g in panel]))
    with tarfile.open(cli.archive,"r:") as archive:
        triplets=geo.archive_triplets(archive,sorted(roster.GSMID.unique()))
        feature={gsm:genes_in(archive,triplet[1]) for gsm,triplet in triplets.items()}
        common=pd.Index(sorted(set.intersection(*(set(g) for g in feature.values()))))
        use={name:common.get_indexer([g for g in genes if g in common]) for name,genes in definitions.items()}
        coverage=pd.DataFrame([dict(panel=name,n_used=len(set(genes)&set(common)),n_defined=len(genes),
                                    missing=";".join(g for g in genes if g not in common))
                               for name,genes in (definitions | {"Identity_diagnostics_"+k:v for k,v in MARKERS.items()}).items()])
        if len(use["ECM12"])!=12 or min(map(len,use.values()))<3:
            raise ValueError("Required signature or marker coverage is incomplete.")
        markers=[g for g in markers if g in common]
        dots_index=pd.Series(common.get_indexer(markers),index=markers)
        depth, aggregate, dot = [], [], []
        for gsm,triplet in triplets.items():
            groups=list(fit_sample(archive,triplet,cells[cells.GSMID.eq(gsm)],feature[gsm],common,use,dots_index))
            depth.extend(group[0] for group in groups)
            aggregate.extend(groups[-1][1])
            dot.extend(groups[-1][2])
            print(f"Processed {gsm}",flush=True)
    per_cell=pd.concat(depth,ignore_index=True)
    pooled=pd.DataFrame(aggregate)
    per_donor=[]
    detail=[]
    for (panel,target), specimens in roster.groupby(["panel","target"]):
        for case in specimens.itertuples(index=False):
            rows=pooled[(pooled.panel==panel)&(pooled.specimen==case.GSMID)].set_index("arm")
            for identity, expected in ((target,getattr(case,target)),("Glioma",case.Glioma)):
                if rows.loc[identity,"n_cells"]!=expected:
                    raise ValueError(f"Cell count changed for {case.GSMID} ({panel}, {identity}).")
            key=dict(panel=panel,target=target,donor=case.Patient,specimen=case.GSMID,
                     target_cells=getattr(case,target),glioma_cells=case.Glioma)
            for name in use:
                detail.append(key|dict(method="pseudobulk_rank",score=name,
                                       difference=rows.loc[target,name]-rows.loc["Glioma",name]))
            c=per_cell[(per_cell.panel==panel)&(per_cell.GSMID==case.GSMID)&per_cell.Assignment.isin([target,"Glioma"])]
            by=c.groupby(["bin","Assignment"]).rank_score.agg(["size","mean"]).unstack()
            weights=by["size"][[target,"Glioma"]].fillna(0).min(axis=1)
            usable=weights.gt(0)
            n=int(weights.sum())
            if n>=10:
                difference=by["mean"][target]-by["mean"]["Glioma"]
                detail.append(key|dict(method="depth_matched_rank",score="ECM12",
                                      depth_matched_pairs=n,difference=np.average(difference[usable],weights=weights[usable])))
    site=pd.DataFrame(detail)
    keys=["panel","target","method","score"]
    donor=site.groupby(keys+["donor"],as_index=False).difference.mean()
    rng=np.random.default_rng(7501)
    for key, part in donor.groupby(keys):
        v=part.difference.to_numpy()
        low,high=np.quantile(rng.choice(v,(20_000,len(v)),replace=True).mean(axis=1),[.025,.975])
        per_donor.append(dict(zip(keys,key))|dict(n_donors=len(v),n_positive=(v>0).sum(),effect=v.mean(),
                         ci_low=low,ci_high=high,p_descriptive=wilcoxon(v).pvalue if v.any() else 1))
    summary=pd.DataFrame(per_donor)
    OUT.mkdir(exist_ok=True)
    for name,obj in [("summary",summary),("specimen_effects",site),("donor_effects",donor),
                     ("marker_detection",pd.DataFrame(dot)),("coverage",coverage),("frozen_annotation_counts",roster)]:
        obj.to_csv(OUT/f"gse182109_{name}.tsv",sep="\t",index=False)
    print(summary.query("score == 'ECM12'").to_string(index=False))


if __name__=="__main__":
    main()
