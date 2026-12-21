"""Reanalyze completed outputs for the focused revision."""

import importlib
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[2] / "results/major_revision"
OUT = ROOT / "focused_revision"
helper = importlib.import_module("52_revision_nuclear_benchmark")


def load(name):
    return pd.read_csv(ROOT / name, sep="\t")


def main():
    OUT.mkdir(exist_ok=True)
    genes = helper.load_sets()["ECM12"]
    primary = load("nuclear/gene_contributions_by_donor.tsv").query("target == 'Pericytes'").pivot(
        index="donor", columns="gene", values="gene_standardized_difference")[genes]
    ext = load("independent_cellular/gse182109_donor_effects.tsv").query("panel == 'author' and target == 'Pericytes'").set_index("Patient")
    np.testing.assert_allclose(ext[genes].mean(axis=1), ext.ECM12)
    ranked = primary.mean().nlargest(3).index.tolist()
    rng = np.random.default_rng(7401)
    estimates = []
    for label, scores in (("GBM-Space", primary), ("GSE182109", ext[genes])):
        for omit in ([], ["FN1"], ["COL1A1"], ["FN1", "COL1A1"], ranked):
            use = [g for g in genes if g not in omit]
            v = scores[use].mean(axis=1).to_numpy()
            lo,hi=np.quantile(rng.choice(v,(20_000,len(v)),replace=True).mean(axis=1),[.025,.975])
            estimates.append(dict(cohort=label, omitted=";".join(omit) or "none", n=len(v),
                                  n_positive=sum(v>0), effect=v.mean(), ci_low=lo, ci_high=hi,
                                  p_descriptive=wilcoxon(v).pvalue if v.any() else 1))
    result = pd.DataFrame(estimates)
    result.to_csv(OUT/"pericyte_joint_gene_omission.tsv",sep="\t",index=False)
    print(result.to_string(index=False))

    spatial = load("spatial/visium_spatial_association_section.tsv")
    pairs = spatial[spatial.score.isin(["z_ECM12","rank_ECM12"])].pivot(
        index=["test","donor","section"],columns="score",values="standardized_beta").dropna()
    donors=pairs.groupby(["test","donor"]).mean()
    donors.to_csv(OUT/"spatial_common_section_donor_effects.tsv",sep="\t")
    print(donors.groupby("test").agg(["mean","size"]).to_string())

    fits = load("bulk/reference_holdout_mixtures.tsv.gz")
    validation=[]
    for group, d in fits.groupby("cell_type"):
        x,y=d.true_rna_fraction,d.estimated_rna_fraction
        err=y-x
        validation.append(dict(cell_type=group,n_donors=d.held_out_donor.nunique(),n_mixtures=len(d),
                               pearson=x.corr(y),spearman=x.corr(y,method="spearman"),
                               mae=err.abs().mean(),rmse=np.sqrt(np.mean(err**2)),bias=err.mean()))
    pd.DataFrame(validation).to_csv(OUT/"bulk_heldout_accuracy_expanded.tsv",sep="\t",index=False)
    wide=fits.pivot(index=["held_out_donor","mixture"],columns="cell_type",
                    values=["true_rna_fraction","estimated_rna_fraction"])
    error=wide["estimated_rna_fraction"]-wide["true_rna_fraction"]
    error.corr().to_csv(OUT/"bulk_holdout_error_correlations.tsv",sep="\t")
    peri=fits[fits.cell_type.eq("Pericytes")].copy()
    peri["true_band"]=pd.cut(peri.true_rna_fraction,[-1e-12,.01,.025,.05,.1,1.00001],right=False)
    peri["estimated_at_least_1pct"]=peri.estimated_rna_fraction.ge(.01)
    peri.groupby("true_band",observed=True).agg(n=("mixture","size"),
        estimates_at_least_1pct=("estimated_at_least_1pct","mean")).to_csv(OUT/"bulk_pericyte_low_fraction.tsv",sep="\t")

    membership=load("array/array_model_membership.tsv")
    keep=membership[membership.discovery]
    # Exact named extracts can be audited without assuming that unmapped records are distinct people.
    extract=keep.rembrandt_extract.dropna().astype(str).str.strip()
    audit=pd.DataFrame([dict(n_primary=len(keep), n_confirmed=int(keep.confirmed.sum()),
                            n_with_extract=len(extract), repeated_named_extract_rows=int(extract.duplicated(keep=False).sum()),
                            repeated_CEL_GSM_rows=int(keep.cel_gsm.duplicated(keep=False).sum()))])
    audit.to_csv(OUT/"array_primary_dedup_audit.tsv",sep="\t",index=False)
    locked=load("array/ECM12_selection_and_classification.tsv")
    effects=load("array/deduplicated_histology_all_probes.tsv")
    locked[["gene","limma_probe"]].merge(effects,left_on="limma_probe",right_on="probe_id",validate="one_to_one",
        suffixes=("_panel","_probe")).to_csv(OUT/"array_deduplicated_fixed_panel_probes.tsv",sep="\t",index=False)
    print(audit.to_string(index=False))


if __name__=="__main__":
    main()
