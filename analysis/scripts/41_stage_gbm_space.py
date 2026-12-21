"""Stage GBM-Space AnnData members from the two public release archives."""

import argparse
import shutil
import tarfile
from pathlib import Path, PurePosixPath


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    with tarfile.open(args.archive, "r|gz", bufsize=1024 * 1024) as archive:
        for member in archive:
            if not member.isfile() or not member.name.lower().endswith(".h5ad"):
                continue
            name = PurePosixPath(member.name).name
            target = args.destination / name
            if target.exists():
                if target.stat().st_size != member.size:
                    raise ValueError(f"Existing file size differs: {target}")
                continue
            partial = target.with_suffix(".partial")
            print(f"Extracting {name} ({member.size:,} bytes)", flush=True)
            with archive.extractfile(member) as src, partial.open("wb") as dst:
                shutil.copyfileobj(src, dst, 8 * 1024 * 1024)
            if partial.stat().st_size != member.size:
                raise ValueError(f"Incomplete file: {partial}")
            partial.rename(target)


if __name__ == "__main__":
    main()
