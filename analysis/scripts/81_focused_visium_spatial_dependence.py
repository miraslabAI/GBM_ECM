"""Reproduce the Visium coefficients and account for within-section spatial dependence."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from statsmodels.stats.multitest import multipletests


ROOT=Path(__file__).resolve().parents[2]/"results/major_revision"
OUT=ROOT/"focused_revision"
BOOT=4000
PERM=999
SCORES=["z_ECM12","rank_ECM12"]
TESTS=["vascular_log_ratio","vessel_spot_distance"]
KEYS=["donor","section","test","score"]


def moran(e, neighbors, rng):
    centered=e-e.mean()
    den=centered@centered
    if den<=0:
        raise ValueError("Constant residuals.")
    k=neighbors.shape[1]
    actual=np.sum(centered[:,None]*centered[neighbors])/(k*den)
    extreme=0
    for _ in range(PERM):
        shuffle=rng.permutation(centered)
        i=np.sum(shuffle[:,None]*shuffle[neighbors])/(k*den)
        extreme+=i>=actual
    return actual,(1+extreme)/(1+PERM)


def block_errors(coordinates, residual, influence, spacing, width, rng):
    xy=(coordinates-coordinates.min(axis=0))/(width*spacing)
    blocks, identity=np.unique(np.floor(xy).astype(int),axis=0,return_inverse=True)
    groups=len(blocks)
    if groups<8:
        return None,groups
    weights=np.bincount(identity,weights=residual*influence)
    signs=rng.choice([-1,1],size=(BOOT,groups),replace=True)
    return np.einsum("ij,j->i",signs,weights),groups


def reconstruct(group, row, rng):
    a,b,c=(group[g].to_numpy() for g in ("endothelial_fraction","pericyte_fraction","malignant_fraction"))
    other=np.maximum(1-a-b-c,0)
    offset=1e-4
    vascular=np.log((a+b+offset)/(other+offset))
    malignant=np.log((c+offset)/(other+offset))
    predictor=vascular if row.test=="vascular_log_ratio" else np.log1p(group.distance_to_vessel_spot.to_numpy())
    predictors=np.column_stack([predictor,malignant,np.log1p(group.umi.to_numpy())])
    mask=np.isfinite(predictors).all(axis=1)
    xy=group[["x","y"]].to_numpy()[mask]
    x=predictors[mask]
    # Run 54 standardized spot ranks in float32. Reading their TSV promotes
    # them to float64, which changes some coefficients before the audit check.
    dtype=np.float32 if row.score=="rank_ECM12" else np.float64
    y=group[row.score].to_numpy(dtype=dtype)[mask]
    if len(y)!=row.spots or not np.isfinite(y).all():
        raise ValueError(f"Run 54 spot roster changed for {row.section}.")
    x=np.column_stack([np.ones(len(x)),(x-x.mean(axis=0))/x.std(axis=0)])
    y=(y-y.mean())/y.std()
    fit=np.linalg.lstsq(x,y,rcond=None)[0]
    np.testing.assert_allclose(fit[1],row.standardized_beta,atol=1e-8,rtol=0,
                               err_msg=f"Run 54 coefficient mismatch in {row.section}, {row.test}, {row.score}.")
    residual=y-x@fit
    leverage=np.linalg.pinv(x)
    distance,indices=cKDTree(xy).query(xy,k=7)
    if np.any(distance[:,1]<=0):
        raise ValueError(f"Duplicate coordinates within {row.section}.")
    spacing=np.median(distance[:,1])
    observed,p_moran=moran(residual,indices[:,1:],rng)
    key={k:getattr(row,k) for k in KEYS}
    draws={}
    report=key|dict(spots=len(y),coefficient=fit[1],moran_i=observed,moran_diagnostic_p=p_moran)
    for width in (5,10):
        err,blocks=block_errors(xy,residual,leverage[1],spacing,width,rng)
        report[f"blocks_{width}"]=blocks
        if err is not None:
            draws[width]=fit[1]+err
    return report,draws


def conclude(records, rng):
    summaries=[]
    for (test,score), part in records.groupby(["test","score"]):
        for width in (5,10):
            use=part[part.widths.map(lambda v: width in v)]
            donor=use.groupby("donor").coefficient.mean()
            donor_draws=np.stack([np.mean([payload[width] for payload in grp.widths],axis=0)
                                  for _,grp in use.groupby("donor")]) if len(use) else np.empty((0,BOOT))
            n=len(donor)
            row=dict(test=test,score=score,block_width_in_spot_spacings=width,
                     n_donors=n,n_sections=len(use),n_sections_excluded=len(part)-len(use),
                     mean_coefficient=donor.mean())
            if n>=5:
                # Resample donors and propagate the spatial wild bootstrap within each selected donor.
                idx=rng.integers(0,n,size=(BOOT,n))
                replicate=donor_draws[idx,np.arange(BOOT)[:,None]].mean(axis=1)
                row.update(ci_low=np.quantile(replicate,.025),ci_high=np.quantile(replicate,.975))
            summaries.append(row)
    return pd.DataFrame(summaries)


def run():
    frozen=pd.read_csv(ROOT/"spatial/visium_spatial_association_section.tsv",sep="\t")
    frozen=frozen[frozen.score.isin(SCORES)&frozen.test.isin(TESTS)]
    if frozen.duplicated(KEYS).any() or frozen.empty:
        raise ValueError("Invalid run 54 reference contrasts.")
    columns=["donor","section","x","y","umi","endothelial_fraction","pericyte_fraction",
             "malignant_fraction","distance_to_vessel_spot",*SCORES]
    data=pd.read_csv(ROOT/"spatial/visium_spot_scores_and_composition.tsv.gz",sep="\t",usecols=columns)
    split=data.groupby("section")
    rng=np.random.default_rng(8101)
    rows=[]
    for i, ref in enumerate(frozen.itertuples(index=False),1):
        row,widths=reconstruct(split.get_group(ref.section),ref,rng)
        rows.append(row|dict(widths=widths))
        if i%20==0 or i==len(frozen):
            print(f"Processed {i}/{len(frozen)} section regressions",flush=True)
    records=pd.DataFrame(rows)
    section=records.drop(columns="widths").copy()
    section["moran_diagnostic_BH"]=multipletests(section.moran_diagnostic_p,method="fdr_bh")[1]
    summary=conclude(records,rng)
    OUT.mkdir(exist_ok=True)
    section.to_csv(OUT/"visium_spatial_dependence_sections.tsv",sep="\t",index=False)
    summary.to_csv(OUT/"visium_spatial_dependence_summary.tsv",sep="\t",index=False)
    print(summary.to_string(index=False))


if __name__=="__main__":
    run()
