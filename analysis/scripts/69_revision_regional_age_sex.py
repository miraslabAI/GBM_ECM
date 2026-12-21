"""Standardize TCGA–GTEx regional contrasts to age-by-sex overlap."""

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data/external/major_revision"
OLD = ROOT / "results/reanalysis"
OUT = ROOT / "results/major_revision/bulk"
KEYS = ["age_band", "sex"]
N_BOOT = 10_000


def age_band(age):
    return pd.cut(age, bins=[20, 30, 40, 50, 60, 70, 80], right=False,
                  labels=[f"{lo}-{lo+9}" for lo in range(20, 80, 10)])


def load_data():
    base = OLD / "tcga_gtex_ecm_validation"
    scores = pd.read_csv(base / "tcga_gtex_signature_scores.tsv", sep="\t")
    manifest = pd.read_csv(base / "tcga_gtex_sample_manifest.tsv", sep="\t")
    samples = manifest.merge(scores, on=["sample", "group"], validate="one_to_one").rename(
        columns={"_gender": "sex", "detailed_category": "region", "ecm_mmp2_signature_score": "score"})
    t = samples.loc[samples.group.eq("TCGA_GBM")].copy()
    t["donor"] = t["sample"].str.extract(r"^(TCGA-[^-]+-[^-]+)-01$")[0]
    if t.donor.isna().any() or t.donor.duplicated().any():
        raise ValueError("Unexpected or duplicate primary tumor identifiers.")
    clinical = pd.read_csv(OLD / "tcga_gbm_survival/tcga_gbm_gdc_clinical_raw_reduced.tsv", sep="\t",
                           usecols=["patient_id", "age_at_diagnosis_years", "sex"]).rename(
        columns={"patient_id": "donor", "age_at_diagnosis_years": "gdc_age", "sex": "gdc_sex"})
    legacy = pd.read_csv(SRC / "TCGA_GBM_legacy_clinicalMatrix.tsv", sep="\t",
                         usecols=["sampleID", "age_at_initial_pathologic_diagnosis", "gender"])
    legacy = legacy.rename(columns={"sampleID": "sample", "age_at_initial_pathologic_diagnosis": "legacy_age",
                                    "gender": "legacy_sex"})
    t = t.merge(clinical, on="donor", how="left", validate="one_to_one").merge(
        legacy, on="sample", how="left", validate="one_to_one")
    for label in ("gdc_sex", "legacy_sex"):
        observed = t.loc[t[label].notna()]
        if not observed.sex.str.casefold().eq(observed[label].str.casefold()).all():
            raise ValueError(f"Tumor sex disagreement against {label}.")
    t["age_years"] = t.gdc_age.combine_first(t.legacy_age)
    t["age_band"] = age_band(t.age_years).astype("string")
    molecular = pd.read_csv(SRC / "Matrix_WHO2021.csv", usecols=["Patient_ID", "classification.2021_complete.labels"])
    t = t.merge(molecular.rename(columns={"Patient_ID": "donor",
                                          "classification.2021_complete.labels": "WHO2021"}),
                on="donor", how="left", validate="one_to_one")
    n = samples.loc[samples.group.eq("GTEX_BRAIN")].copy()
    n["donor"] = n["sample"].str.extract(r"^(GTEX-[^-]+)-")[0]
    demos = pd.read_csv(SRC / "GTEx_v8_subject_phenotypes.tsv", sep="\t", usecols=["SUBJID", "SEX", "AGE"])
    demos["donor_sex"] = demos.SEX.map({1: "Male", 2: "Female"})
    n = n.merge(demos.rename(columns={"SUBJID": "donor", "AGE": "age_band"}),
                on="donor", how="left", validate="many_to_one")
    if n[["donor", "age_band", "donor_sex"]].isna().any().any() or not n.sex.eq(n.donor_sex).all():
        raise ValueError("Missing or discordant GTEx demographic linkage.")
    gtex = n.groupby(["region", "donor", *KEYS], as_index=False).score.mean()
    audit = {
        "TCGA_total": len(t), "TCGA_GDC_age_available": int(t.gdc_age.notna().sum()),
        "TCGA_legacy_age_only": int((t.gdc_age.isna() & t.legacy_age.notna()).sum()),
        "TCGA_age_outside_GTex_range_or_missing": int(t.age_band.isna().sum()),
        "GTEx_samples": len(n), "GTEx_donors": n.donor.nunique(),
        "GTEx_phenotypes": "Public v8 SubjectPhenotypesDS; archival copy linked by donor ID to Toil samples.",
        "GTEx_phenotype_source": "https://raw.githubusercontent.com/adziulko/Differential_Expression-Aging_Brain_Tissue/master/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",
        "TCGA_legacy_source": "https://tcga.xenahubs.net/download/TCGA.GBM.sampleMap/GBM_clinicalMatrix",
        "TCGA_site_source": "GDC cases endpoint, TCGA-GBM diagnoses and sample donor identifiers.",
    }
    return t, gtex, audit


def site_audit(t):
    source = json.loads((SRC / "TCGA_GBM_GDC_site_metadata.json").read_text(encoding="utf-8"))
    fields = ("tissue_or_organ_of_origin", "site_of_resection_or_biopsy")
    cases = {r["submitter_id"]: r for r in source["data"]["hits"]}
    rows = []
    for donor in t.donor:
        diagnoses = cases.get(donor, {}).get("diagnoses", [])
        row = dict(donor=donor, in_GDC_site_response=donor in cases)
        for field in fields:
            row[field] = ";".join(sorted({d[field] for d in diagnoses if d.get(field)}))
        rows.append(row)
    table = pd.DataFrame(rows)
    table["has_lobar_GDC_annotation"] = table[list(fields)].apply(
        lambda col: col.str.contains(r"\b(?:frontal|temporal|parietal|occipital) lobe\b", case=False, regex=True)
    ).any(axis=1)
    return table


def compare(tumor, control, min_arm, rng):
    tumor_groups = tumor.dropna(subset=KEYS).groupby(KEYS)["score"]
    controls = {key: values.to_numpy() for key, values in control.groupby(KEYS)["score"]}
    cells, resamples = [], []
    for key, tv in tumor_groups:
        a = tv.to_numpy()
        b = controls.get(key, np.array([]))
        if min(len(a), len(b)) < min_arm:
            continue
        d = a.mean() - b.mean()
        resamples.append(rng.choice(a, size=(N_BOOT, len(a)), replace=True).mean(axis=1)
                         - rng.choice(b, size=(N_BOOT, len(b)), replace=True).mean(axis=1))
        cells.append(dict(age_band=key[0], sex=key[1], n_tcga=len(a), n_gtex=len(b), difference=d))
    if not cells:
        raise ValueError("No age-by-sex strata met the minimum sizes.")
    table = pd.DataFrame(cells)
    weights = table.n_tcga / table.n_tcga.sum()
    low, high = np.quantile(weights @ np.stack(resamples), [.025, .975])
    return table, dict(n_tcga=table.n_tcga.sum(), n_gtex=table.n_gtex.sum(), strata=len(table),
                       difference=weights @ table.difference, ci_low=low, ci_high=high)


def main():
    t, gtex, audit = load_data()
    sites = site_audit(t)
    sites.to_csv(OUT / "TCGA_GBM_anatomic_linkage_audit.tsv", sep="\t", index=False)
    audit["TCGA_GDC_site_linked"] = int(sites.in_GDC_site_response.sum())
    audit["TCGA_informative_lobar_GDC_annotation"] = int(sites.has_lobar_GDC_annotation.sum())
    audit["method"] = "One GTEx observation per donor and region. Exact age-band and sex strata; estimate weighted by retained TCGA cases. Fixed-stratum donor bootstrap, 10000 replicates."
    audit["not_identified"] = "Study/project and disease condition coincide; tumor neuroanatomic matching requires more detailed sites."
    rng = np.random.default_rng(6901)
    summary, strata = [], []
    for scope, cases in (("historic_primary_GBM", t), ("molecular_IDHwt", t[t.WHO2021.eq("glioblastoma_IDHwt")])):
        for region, controls in gtex.groupby("region"):
            for minimum in (3, 5):
                matched, effect = compare(cases, controls, minimum, rng)
                key = dict(scope=scope, region=region, min_per_arm=minimum,
                           is_cortical_control=("Cortex" in region or "Cortical" in region),
                           tcga_source_n=len(cases), gtex_source_n=len(controls))
                summary.append(key | effect)
                strata.append(matched.assign(**key))
    result = pd.DataFrame(summary)
    result.to_csv(OUT / "TCGA_vs_GTEx_age_sex_standardized.tsv", sep="\t", index=False)
    pd.concat(strata, ignore_index=True).to_csv(OUT / "TCGA_vs_GTEx_age_sex_strata.tsv", sep="\t", index=False)
    (OUT / "TCGA_vs_GTEx_age_sex_methods.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(result.loc[result.min_per_arm.eq(3) & result.is_cortical_control,
                     ["scope", "region", "n_tcga", "n_gtex", "difference", "ci_low", "ci_high"]].to_string(index=False))
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
