from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "analysis" / "audit"
RAW = ROOT / "data" / "raw" / "cel"


def main() -> None:
    with (AUDIT / "cohort_manifest_unique.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    selected = []
    for row in rows:
        if row["tac_included"] != "yes":
            continue
        paths = [ROOT / p for p in row["raw_paths"].split(";")]
        fixed = [p for p in paths if "CEL_fixed" in p.parts]
        study = row["study"].upper()
        preferred_labels = [study]
        if row["condition"] == "healthy":
            preferred_labels.insert(0, f"{study}_HEALTHY")

        preferred = [
            p for p in paths
            if any(label in p.parts for label in preferred_labels)
            and "CORRECTION" not in p.parts
        ]

        if fixed:
            chosen = sorted(fixed)[0]
            reason = "CEL_fixed_preferred_for_converted_or_repaired_sample"
        elif preferred:
            chosen = sorted(preferred)[0]
            reason = "dataset_specific_source_preferred"
        elif row["condition"] == "healthy" and any("GSE68848_HEALTHY" in p.parts for p in paths):
            chosen = sorted(paths)[0]
            reason = "TAC_labeled_gse108474_healthy_stored_under_GSE68848_HEALTHY"
        else:
            chosen = sorted(paths)[0]
            reason = "fallback_first_available_copy"

        selected.append(
            {
                "file_name": row["file_name"],
                "condition": row["condition"],
                "study": row["study"],
                "selected_path": str(chosen.relative_to(ROOT)),
                "selection_reason": reason,
                "available_copy_count": row["raw_copy_count"],
                "available_paths": row["raw_paths"],
            }
        )

    fields = [
        "file_name",
        "condition",
        "study",
        "selected_path",
        "selection_reason",
        "available_copy_count",
        "available_paths",
    ]
    out = AUDIT / "analysis_input_manifest.tsv"
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(selected)

    print(f"selected_samples={len(selected)}")
    for reason in sorted({x["selection_reason"] for x in selected}):
        print(reason, sum(x["selection_reason"] == reason for x in selected))
    print(f"wrote={out}")


if __name__ == "__main__":
    main()
