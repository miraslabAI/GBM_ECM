from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "analysis" / "audit"


def sha256(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    duplicate_file = AUDIT / "duplicate_raw_copies.tsv"
    with duplicate_file.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    fields = [
        "file_name",
        "tac_included",
        "condition",
        "study",
        "copy_count",
        "hash_count",
        "byte_identical",
        "paths",
        "sha256_values",
    ]
    out_path = AUDIT / "duplicate_hash_audit.tsv"
    if out_path.exists():
        with out_path.open(encoding="utf-8", newline="") as handle:
            output = list(csv.DictReader(handle, delimiter="\t"))
        if len(output) != len(rows):
            output = []
    else:
        output = []

    if not output:
        for index, row in enumerate(rows, start=1):
            paths = [ROOT / p for p in row["raw_paths"].split(";")]
            hashes = [sha256(p) for p in paths]
            output.append(
                {
                    "file_name": row["file_name"],
                    "tac_included": row["tac_included"],
                    "condition": row["condition"],
                    "study": row["study"],
                    "copy_count": len(paths),
                    "hash_count": len(set(hashes)),
                    "byte_identical": "yes" if len(set(hashes)) == 1 else "no",
                    "paths": row["raw_paths"],
                    "sha256_values": ";".join(hashes),
                }
            )
            print(f"{index}/{len(rows)} {row['file_name']}")
        with out_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(output)

    summary = {
        "duplicate_unique_names": len(output),
        "byte_identical_names": sum(x["byte_identical"] == "yes" for x in output),
        "non_identical_names": sum(x["byte_identical"] == "no" for x in output),
        "by_folder_pair": dict(Counter(
            ";".join(sorted(str(Path(p).parts[3]) for p in x["paths"].split(";") if p))
            for x in output
        )),
    }
    (AUDIT / "duplicate_hash_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
