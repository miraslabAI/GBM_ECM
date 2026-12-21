"""Prepare a provenance-tracked TCGA-GBM survival dataset for ECM signature analysis.

Clinical data are retrieved from the public NCI Genomic Data Commons (GDC) API,
restricted to project TCGA-GBM. The expression-derived ECM signature is taken
from the independently validated TCGA/GTEx result generated in this study.
This script does not perform survival modeling; it creates the auditable input
for the R survival-analysis stage.
"""

from __future__ import annotations

import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
SIGNATURE_FILE = ROOT / "results" / "reanalysis" / "tcga_gtex_ecm_validation" / "tcga_gtex_signature_scores.tsv"
OUT_DIR = ROOT / "results" / "reanalysis" / "tcga_gbm_survival"
GDC_URL = "https://api.gdc.cancer.gov/cases"


def gdc_cases() -> list[dict]:
    payload = {
        "filters": {"op": "=", "content": {"field": "project.project_id", "value": "TCGA-GBM"}},
        "format": "JSON",
        "size": 1000,
        "expand": "diagnoses,demographic,follow_ups",
    }
    request = urllib.request.Request(
        GDC_URL,
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json", "Accept": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        result = json.loads(response.read().decode("utf-8"))
    return result["data"]["hits"]


def first_primary_diagnosis(case: dict) -> dict:
    diagnoses = case.get("diagnoses") or []
    primary = [d for d in diagnoses if d.get("diagnosis_is_primary_disease") is True]
    return primary[0] if primary else (diagnoses[0] if diagnoses else {})


def max_followup_days(case: dict, diagnosis: dict) -> float | None:
    values: list[float] = []
    for item in case.get("follow_ups") or []:
        value = item.get("days_to_follow_up")
        if isinstance(value, (int, float)) and value >= 0:
            values.append(float(value))
    for key in ("days_to_last_follow_up", "days_to_last_known_disease_status"):
        value = diagnosis.get(key)
        if isinstance(value, (int, float)) and value >= 0:
            values.append(float(value))
    return max(values) if values else None


def build_clinical(cases: list[dict]) -> pd.DataFrame:
    rows = []
    for case in cases:
        diagnosis = first_primary_diagnosis(case)
        demographic = case.get("demographic") or {}
        death_days = demographic.get("days_to_death")
        if not isinstance(death_days, (int, float)) or death_days < 0:
            death_days = None
        followup_days = max_followup_days(case, diagnosis)
        os_days = death_days if death_days is not None else followup_days
        vital = str(demographic.get("vital_status") or "").strip().lower()
        event = 1 if vital == "dead" and death_days is not None else 0
        rows.append(
            {
                "patient_id": case.get("submitter_id"),
                "case_id": case.get("case_id") or case.get("id"),
                "vital_status": demographic.get("vital_status"),
                "os_days": os_days,
                "os_event": event,
                "age_at_diagnosis_days": diagnosis.get("age_at_diagnosis"),
                "age_at_diagnosis_years": (
                    float(diagnosis["age_at_diagnosis"]) / 365.25
                    if isinstance(diagnosis.get("age_at_diagnosis"), (int, float))
                    else None
                ),
                "sex": demographic.get("sex_at_birth"),
                "race": demographic.get("race"),
                "ethnicity": demographic.get("ethnicity"),
                "primary_diagnosis": diagnosis.get("primary_diagnosis"),
                "diagnosis_is_primary_disease": diagnosis.get("diagnosis_is_primary_disease"),
                "gdc_updated_datetime": case.get("updated_datetime"),
            }
        )
    return pd.DataFrame(rows).drop_duplicates("patient_id")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    signature = pd.read_csv(SIGNATURE_FILE, sep="\t")
    signature = signature.loc[signature["group"].eq("TCGA_GBM")].copy()
    signature["patient_id"] = signature["sample"].astype(str).str[:12]
    signature = signature.rename(columns={"ecm_mmp2_signature_score": "ecm_signature_score"})
    signature = signature[["sample", "patient_id", "ecm_signature_score"]].drop_duplicates("patient_id")

    cases = gdc_cases()
    clinical = build_clinical(cases)
    merged = signature.merge(clinical, on="patient_id", how="left", validate="one_to_one")
    merged.to_csv(OUT_DIR / "tcga_gbm_ecm_survival_dataset.tsv", sep="\t", index=False)
    clinical.to_csv(OUT_DIR / "tcga_gbm_gdc_clinical_raw_reduced.tsv", sep="\t", index=False)

    summary = {
        "source": "NCI Genomic Data Commons cases API",
        "source_url": GDC_URL,
        "project_filter": "TCGA-GBM",
        "retrieval_utc": datetime.now(timezone.utc).isoformat(),
        "signature_source": str(SIGNATURE_FILE),
        "signature_samples": int(len(signature)),
        "gdc_cases": int(len(clinical)),
        "merged_samples": int(len(merged)),
        "samples_with_os": int(merged["os_days"].notna().sum()),
        "samples_with_death_event": int(merged["os_event"].eq(1).sum()),
        "samples_with_age": int(merged["age_at_diagnosis_years"].notna().sum()),
        "definition": "OS days = days_to_death for deceased cases; otherwise the maximum available follow-up interval; event=1 only when vital_status=Dead and days_to_death is available.",
        "caveat": "This is an observational external validation cohort; survival associations are not evidence of treatment benefit or causality.",
    }
    (OUT_DIR / "provenance.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    pd.DataFrame(
        [
            {"metric": key, "value": value}
            for key, value in summary.items()
            if key not in {"source", "source_url", "project_filter", "retrieval_utc", "signature_source", "definition", "caveat"}
        ]
    ).to_csv(OUT_DIR / "survival_input_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame([{"metric": k, "value": v} for k, v in summary.items() if k in {"signature_samples", "gdc_cases", "merged_samples", "samples_with_os", "samples_with_death_event", "samples_with_age"}]).to_string(index=False))
    print(f"Outputs written to: {OUT_DIR}")


if __name__ == "__main__":
    main()
