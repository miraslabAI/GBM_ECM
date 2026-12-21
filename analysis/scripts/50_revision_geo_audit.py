"""Reconcile CEL roster labels with public GEO sample metadata and extracts."""
import csv
import gzip
import json
from pathlib import Path
import re

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PUBLIC = ROOT / "data/external/major_revision"
OUT = ROOT / "results/major_revision/array"
SERIES = ("GSE108474", "GSE4290", "GSE50161", "GSE68848")


def parse_series(series):
    path = PUBLIC / f"{series}.series_matrix.txt.gz"
    rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as source:
        for row in csv.reader(source, delimiter="\t"):
            if row and row[0] == "!series_matrix_table_begin":
                break
            if row and row[0].startswith("!Sample_"):
                rows.append((row[0][8:], row[1:]))
        else:
            raise ValueError(f"Could not verify a complete metadata header in {path}")
    accessions = dict(rows)["geo_accession"]
    for i, accession in enumerate(accessions):
        meta = {"series": series, "gsm": accession}
        for key, vals in rows:
            if i >= len(vals):
                continue
            value = vals[i].strip()
            if key in {"title", "source_name_ch1", "description"} and key not in meta:
                meta[key] = value
            if key == "characteristics_ch1" and ":" in value:
                name, item = (word.strip() for word in value.split(":", 1))
                if item not in {"", "--", "NA", "N/A"}:
                    meta[name.lower()] = item
        diagnosis = " ".join(str(meta.get(key, "")) for key in ("disease", "disease state", "histopathological diagnostic", "tissue", "source_name_ch1"))
        meta["diagnosis_reported"] = diagnosis.strip()
        if re.search(r"glioblastoma|\bgbm\b", diagnosis, re.I):
            meta["diagnosis_class"] = "histologic_GBM"
        elif re.search(r"normal|non.tumor|epilepsy", diagnosis, re.I):
            meta["diagnosis_class"] = "non_tumor"
        elif re.search(r"oligodendroglioma|astrocytoma|mixed|ependymoma|medulloblastoma|pilocytic", diagnosis, re.I):
            meta["diagnosis_class"] = "other_tumor"
        else:
            meta["diagnosis_class"] = "unknown"
        meta["grade"] = meta.get("tumor grade") or meta.get("tumor grading") or next(
            iter(re.findall(r"grade\s+[1-4]", diagnosis, re.I)), "")
        meta["idh_status"] = meta.get("idh status", meta.get("idh mutation status", ""))
        meta["primary_recurrent"] = meta.get("tumor status", meta.get("primary/recurrent", ""))
        meta["patient_id_reported"] = meta.get("patient id", meta.get("patient_id", ""))
        if series in {"GSE108474", "GSE68848"}:
            extract = meta.get("extract name") or meta.get("sample") or meta.get("title", "").split(":")[-1]
            meta["rembrandt_extract"] = re.sub(r"[^A-Z0-9]", "", extract.strip().upper())
        yield meta


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    public = pd.DataFrame([r for series in SERIES for r in parse_series(series)]).fillna("")
    by_extract = {name: group for name, group in public[public.rembrandt_extract.ne("")].groupby("rembrandt_extract")}
    manifest = pd.read_csv(ROOT / "analysis/audit/cohort_manifest_unique.tsv", sep="\t")
    rows = []
    for row in manifest[manifest.tac_included.eq("yes")].itertuples(index=False):
        gsm = re.search(r"GSM\d+", row.file_name, re.I)
        gsm = gsm.group().upper() if gsm else ""
        candidates = public[public.gsm.eq(gsm)]
        direct = candidates[candidates.series.eq(row.study.upper())]
        chosen = direct if len(direct) else candidates
        hit = chosen.iloc[0].to_dict() if len(chosen) == 1 else {}
        extract = hit.get("rembrandt_extract", "")
        linked = by_extract.get(extract, public.iloc[:0])
        roster_match = linked[linked.series.eq(row.study.upper())]
        classes = set(linked.diagnosis_class) - {"unknown"}
        if hit.get("diagnosis_class", "unknown") != "unknown":
            classes.add(hit["diagnosis_class"])
        diagnosis = next(iter(classes)) if len(classes) == 1 else ("conflict" if classes else "unknown")
        rows.append({"file_name": row.file_name, "roster_study": row.study.upper(),
                     "roster_condition": row.condition, "cel_gsm": gsm,
                     "gsm_geo_series": hit.get("series", ""),
                     "geo_title": hit.get("title", ""),
                     "source_name": hit.get("source_name_ch1", ""),
                     "control_tissue": hit.get("tissue", "") if diagnosis == "non_tumor" else "",
                     "diagnosis_reported": hit.get("diagnosis_reported", ""), "diagnosis": diagnosis,
                     "tumor_grade": hit.get("grade", ""), "idh_status": hit.get("idh_status", ""),
                     "primary_recurrent": hit.get("primary_recurrent", ""),
                     "patient_id_reported": hit.get("patient_id_reported", ""), "rembrandt_extract": extract,
                     "linked_roster_series_gsm": ";".join(roster_match.gsm),
                     "all_matching_extract_accessions": ";".join(linked.series + ":" + linked.gsm)})
    audit = pd.DataFrame(rows)
    audit["extract_duplicate_within_roster"] = audit.rembrandt_extract.ne("") & audit.rembrandt_extract.duplicated(keep=False)
    audit["roster_series_differs_from_cel_gsm"] = audit.gsm_geo_series.ne("") & audit.roster_study.ne(audit.gsm_geo_series)
    audit.to_csv(OUT / "audited_array_metadata.tsv", sep="\t", index=False)
    public.to_csv(OUT / "GEO_sample_metadata_full.tsv", sep="\t", index=False)
    coverage = {col: int(audit[col].ne("").sum()) for col in
                ("gsm_geo_series", "tumor_grade", "idh_status", "primary_recurrent", "patient_id_reported", "rembrandt_extract")}
    coverage.update(roster_mismatches=int(audit.roster_series_differs_from_cel_gsm.sum()),
                    within_roster_exact_extract_overlap=int(audit.extract_duplicate_within_roster.sum()))
    (OUT / "array_audit_summary.json").write_text(json.dumps(coverage, indent=2), encoding="utf-8")
    print(audit.groupby(["roster_study", "roster_condition", "diagnosis"]).size().to_string())
    print(coverage)


if __name__ == "__main__":
    main()
