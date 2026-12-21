from __future__ import annotations

import argparse
import csv
import hashlib
import shutil
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
AUDIT = ROOT / "analysis" / "audit"
DEST = ROOT / "data" / "analysis_input" / "cel"


def sha256(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--force", action="store_true", help="replace existing staged files")
    args = parser.parse_args()

    manifest_path = AUDIT / "analysis_input_manifest.tsv"
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    DEST.mkdir(parents=True, exist_ok=True)
    staged = []
    for index, row in enumerate(rows, start=1):
        source = ROOT / row["selected_path"]
        target = DEST / row["file_name"]
        if target.exists() and not args.force:
            raise FileExistsError(f"Target exists; use --force to replace: {target}")
        shutil.copy2(source, target)
        source_hash = sha256(source)
        staged_hash = sha256(target)
        staged.append(
            {
                "file_name": row["file_name"],
                "condition": row["condition"],
                "study": row["study"],
                "source_path": row["selected_path"],
                "staged_path": str(target.relative_to(ROOT)),
                "source_sha256": source_hash,
                "staged_sha256": staged_hash,
                "verified": "yes" if source_hash == staged_hash else "no",
                "selection_reason": row["selection_reason"],
            }
        )
        print(f"{index}/{len(rows)} {row['file_name']}")

    fields = list(staged[0])
    out = AUDIT / "staged_analysis_input_manifest.tsv"
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(staged)

    bad = [row for row in staged if row["verified"] != "yes"]
    print(f"staged_samples={len(staged)}")
    print(f"verification_failures={len(bad)}")
    print(f"output_manifest={out}")
    if bad:
        raise RuntimeError("At least one staged file failed SHA256 verification")


if __name__ == "__main__":
    main()
