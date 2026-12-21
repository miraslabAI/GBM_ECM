from __future__ import annotations

import csv
import json
import re
from collections import Counter
from datetime import datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis" / "audit"


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    generated = datetime.now().isoformat(timespec="seconds")

    # Raw-file inventory. Nothing is moved, deleted, or modified.
    inventory = []
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "analysis" in path.parts:
            continue
        rel = path.relative_to(ROOT)
        inventory.append(
            {
                "relative_path": str(rel),
                "extension": path.suffix.lower(),
                "size_bytes": path.stat().st_size,
                "dataset_folder": rel.parts[0] if rel.parts else "",
                "filename": path.name,
            }
        )
    write_tsv(
        OUT / "file_inventory.tsv",
        inventory,
        ["relative_path", "extension", "size_bytes", "dataset_folder", "filename"],
    )

    # Count CEL files by top-level folder and filename pattern.
    folder_rows = []
    for folder in sorted(p for p in ROOT.iterdir() if p.is_dir() and p.name != "analysis"):
        files = [p for p in folder.rglob("*") if p.is_file()]
        cels = [p for p in files if p.suffix.lower() == ".cel"]
        folder_rows.append(
            {
                "folder": folder.name,
                "all_files": len(files),
                "cel_files": len(cels),
                "chp_files": sum(p.suffix.lower() == ".chp" for p in files),
                "xlsx_files": sum(p.suffix.lower() == ".xlsx" for p in files),
                "other_files": sum(p.suffix.lower() not in {".cel", ".chp", ".xlsx"} for p in files),
            }
        )
    write_tsv(
        OUT / "folder_summary.tsv",
        folder_rows,
        ["folder", "all_files", "cel_files", "chp_files", "xlsx_files", "other_files"],
    )

    # Parse the TAC sample list if present.
    tac_files = sorted(
        p for p in ROOT.rglob("*.txt")
        if "tac" in p.name.lower() and "analysis" in p.name.lower()
        and "analysis" not in p.parts
    )
    tac_rows = []
    if tac_files:
        tac_path = tac_files[0]
        with tac_path.open("r", encoding="utf-8-sig", errors="replace") as handle:
            for line_number, line in enumerate(handle, start=1):
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 3 and parts[0].lower() != "file name":
                    tac_rows.append(
                        {
                            "line_number": line_number,
                            "file_name": parts[0],
                            "condition": parts[1],
                            "study": parts[2],
                        }
                    )
    write_tsv(OUT / "tac_sample_manifest.tsv", tac_rows, ["line_number", "file_name", "condition", "study"])

    # Compare files named in TAC with the raw CEL basenames.
    raw_cel_names = {p.name.lower() for p in ROOT.rglob("*.CEL") if "analysis" not in p.parts}
    tac_names = {row["file_name"].lower() for row in tac_rows}
    missing_from_raw = sorted(tac_names - raw_cel_names)
    raw_not_in_tac = sorted(raw_cel_names - tac_names)
    write_tsv(
        OUT / "tac_raw_name_reconciliation.tsv",
        ([{"status": "tac_not_found_in_raw", "filename": x} for x in missing_from_raw]
         + [{"status": "raw_not_listed_in_tac", "filename": x} for x in raw_not_in_tac]),
        ["status", "filename"],
    )

    summary = {
        "generated": generated,
        "root": str(ROOT),
        "tac_file": str(tac_files[0]) if tac_files else None,
        "raw_cel_total": len(raw_cel_names),
        "tac_total": len(tac_rows),
        "tac_condition_counts": dict(Counter(row["condition"] for row in tac_rows)),
        "tac_study_condition_counts": {
            study: dict(Counter(row["condition"] for row in tac_rows if row["study"] == study))
            for study in sorted({row["study"] for row in tac_rows})
        },
        "tac_names_missing_from_raw": missing_from_raw,
        "raw_names_not_listed_in_tac_count": len(raw_not_in_tac),
        "raw_names_not_listed_in_tac_preview": raw_not_in_tac[:50],
    }
    (OUT / "cohort_audit_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(json.dumps(summary, indent=2))
    print(f"\nWrote audit outputs to: {OUT}")


if __name__ == "__main__":
    main()
