from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "analysis" / "audit"
RAW = ROOT / "data" / "raw" / "cel"


def main() -> None:
    tac_path = AUDIT / "tac_sample_manifest.tsv"
    with tac_path.open(encoding="utf-8", newline="") as handle:
        tac_rows = list(csv.DictReader(handle, delimiter="\t"))

    tac_by_name = {}
    for row in tac_rows:
        key = row["file_name"].lower()
        if key in tac_by_name:
            raise ValueError(f"Duplicate filename in TAC manifest: {row['file_name']}")
        tac_by_name[key] = row

    raw_paths = defaultdict(list)
    for path in sorted(RAW.rglob("*")):
        if path.is_file() and path.suffix.lower() == ".cel":
            raw_paths[path.name.lower()].append(path)

    rows = []
    for key in sorted(raw_paths):
        paths = raw_paths[key]
        tac = tac_by_name.get(key)
        rows.append(
            {
                "file_name": paths[0].name,
                "tac_included": "yes" if tac else "no",
                "condition": tac["condition"] if tac else "",
                "study": tac["study"] if tac else "",
                "raw_copy_count": len(paths),
                "raw_paths": ";".join(str(p.relative_to(ROOT)) for p in paths),
                "raw_folder_labels": ";".join(sorted({p.relative_to(RAW).parts[0] for p in paths})),
            }
        )

    AUDIT.mkdir(parents=True, exist_ok=True)
    fields = [
        "file_name",
        "tac_included",
        "condition",
        "study",
        "raw_copy_count",
        "raw_paths",
        "raw_folder_labels",
    ]
    with (AUDIT / "cohort_manifest_unique.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    duplicate_rows = [row for row in rows if int(row["raw_copy_count"]) > 1]
    with (AUDIT / "duplicate_raw_copies.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(duplicate_rows)

    summary = {
        "unique_raw_cel_files": len(rows),
        "tac_included_unique_files": sum(row["tac_included"] == "yes" for row in rows),
        "raw_not_in_tac_unique_files": sum(row["tac_included"] == "no" for row in rows),
        "unique_files_with_multiple_raw_copies": len(duplicate_rows),
        "total_raw_paths": sum(int(row["raw_copy_count"]) for row in rows),
        "tac_condition_counts": {
            condition: sum(row["condition"] == condition and row["tac_included"] == "yes" for row in rows)
            for condition in sorted({row["condition"] for row in rows if row["condition"]})
        },
        "tac_study_counts": {
            study: sum(row["study"] == study and row["tac_included"] == "yes" for row in rows)
            for study in sorted({row["study"] for row in rows if row["study"]})
        },
    }
    (AUDIT / "cohort_manifest_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
