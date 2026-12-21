"""Compare existing donor-level signature contrasts on exactly the same donors."""

from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2] / "results/major_revision"
OUT = ROOT / "focused_revision"
SIGNATURES = ["ECM12","M17","core_matrisome","associated_matrisome","hallmark_EMT",
              "hallmark_angiogenesis","Verhaak_MES","Neftel_MESlike1","Neftel_MESlike2"]


def load(name, parent=ROOT):
    return pd.read_csv(parent / name, sep="\t")


def spatial_rows(name, cohort, parent=ROOT):
    d=load(name,parent)
    if "overlap_threshold" in d:
        d=d[d.overlap_threshold.eq(.5)]
    d=d[d.score.str.match(r"^(z|rank)_")].copy()
    d[["method","signature"]]=d.score.str.split("_",n=1,expand=True)
    return d.assign(cohort=cohort, comparison=d.region+" vs CT")


def main():
    nuclear=load("nuclear/paired_donor_scores.tsv")
    nuclear=nuclear[nuclear.reference.eq("Malignant")].copy()
    nuclear=nuclear.assign(cohort="GBM-Space nuclei", comparison=nuclear.target+" vs malignant")
    external=load("gse182109_donor_effects.tsv",OUT).query("panel == 'author' and method == 'pseudobulk_rank'")
    external=external.rename(columns={"score":"signature"}).assign(
        cohort="GSE182109",comparison=external.target.replace("Endo","Endothelial")+" vs malignant")
    visium=spatial_rows("spatial/visium_annotation_donor.tsv","GBM-Space Visium")
    rank_file="visium_rank_comparator_donor.tsv"
    if (OUT/rank_file).is_file():
        expanded=spatial_rows(rank_file,"GBM-Space Visium",OUT)
        keys=["donor","comparison","signature"]
        old=visium[visium.method.eq("rank")].set_index(keys).difference.sort_index()
        new=expanded.set_index(keys).difference.reindex(old.index)
        np.testing.assert_allclose(new,old,atol=1e-8,rtol=0)
        visium=pd.concat([visium[~visium.method.eq("rank")],expanded],ignore_index=True)
    combined=pd.concat([nuclear,external,
                        spatial_rows("spatial/ivy_donor_effects.tsv","Ivy GAP"),visium])
    combined=combined[combined.signature.isin(SIGNATURES)].copy()
    result=[]
    for key, d in combined.groupby(["cohort","comparison","method"]):
        x=d.pivot(index="donor",columns="signature",values="difference")
        # All available panels in a comparison use an identical donor roster.
        eligible=x.reindex(columns=[g for g in SIGNATURES if g in x]).dropna()
        if eligible.empty or "ECM12" not in eligible:
            raise ValueError(f"No common donor roster with ECM-12 for {key}.")
        for signature in SIGNATURES:
            effects=eligible[signature] if signature in eligible else pd.Series(dtype=float)
            n=len(effects)
            sd=effects.std(ddof=1)
            result.append(dict(zip(["cohort","comparison","method"],key))|dict(
                signature=signature, status="evaluated" if n else "unavailable on this scale",
                n_donors=n,n_positive=int(effects.gt(0).sum()) if n else None,
                mean_difference=effects.mean(),paired_standardized_mean=effects.mean()/sd if n>=5 and sd>0 else np.nan,
                mean_difference_minus_ECM12=(effects-eligible.ECM12).mean() if n else np.nan))
    out=pd.DataFrame(result)
    out.to_csv(OUT/"comparator_effects_common_donors.tsv",sep="\t",index=False)
    print(out.query("cohort=='GSE182109' and comparison=='Pericytes vs malignant'")[
        ["signature","n_donors","mean_difference","paired_standardized_mean"]].to_string(index=False))


if __name__=="__main__":
    main()
