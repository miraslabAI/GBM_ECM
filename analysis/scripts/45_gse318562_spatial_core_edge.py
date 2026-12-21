"""Score the locked ECM signature in author-labelled GSE318562 core and edge sections."""

import argparse
import gzip
import io
import json
import re
import tarfile
from pathlib import Path, PurePosixPath
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/reanalysis/gse318562_spatial"
COMMIT = "444e2757f06608698cc1bf9b6c8b94988f10d2ac"
METADATA_URL = (
    "https://raw.githubusercontent.com/Petti-Lab/GBM_Spatial_paper_figures_code/"
    + COMMIT + "/Figure_2/spatial_data_metadata.txt"
)
MEMBER = re.compile(r"^(GSM\d+)_(.+)_(filtered_feature_bc_matrix|spatial)\.tar\.gz$")
SECTION_PREFIX = re.compile(r"^(?:TWBK|TWKI)-")
DONOR = re.compile(r"^(B\d+|ST\d+|WU\d+)-", re.I)


def read_section(archive, matrix_member, spatial_member, genes):
    contents = {}
    for member, required in [
        (matrix_member, {"barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"}),
        (spatial_member, {"tissue_positions_list.csv", "tissue_positions.csv"}),
    ]:
        with tarfile.open(fileobj=archive.extractfile(member), mode="r|*") as section:
            for entry in section:
                name = PurePosixPath(entry.name).name
                if entry.isfile() and name in required:
                    if name in contents:
                        raise ValueError(f"Duplicate file {name} in {member.name}")
                    contents[name] = section.extractfile(entry).read()
    features = pd.read_csv(io.BytesIO(contents["features.tsv.gz"]), compression="gzip", sep="\t", header=None)
    barcodes = pd.read_csv(io.BytesIO(contents["barcodes.tsv.gz"]), compression="gzip", header=None)[0]
    with threadpool_limits(limits=4), gzip.GzipFile(fileobj=io.BytesIO(contents["matrix.mtx.gz"])) as stream:
        matrix = mmread(stream).tocsr()
    if matrix.shape != (len(features), len(barcodes)) or not barcodes.is_unique:
        raise ValueError("Matrix dimensions or barcode uniqueness check failed.")
    if len(features.columns) >= 3:
        gene_rows = features[2].eq("Gene Expression").to_numpy()
    else:
        gene_rows = np.ones(len(features), dtype=bool)
    depth = np.asarray(matrix[gene_rows].sum(axis=0)).ravel()
    present = {}
    for gene in genes:
        mask = gene_rows & features[1].eq(gene).to_numpy()
        if mask.sum() > 1:
            raise ValueError(f"Ambiguous feature for {gene} in {matrix_member.name}")
        if mask.any():
            present[gene] = np.asarray(matrix[mask].sum(axis=0)).ravel()
    columns = ["barcode", "in_tissue", "array_row", "array_col", "pixel_row", "pixel_col"]
    if "tissue_positions_list.csv" in contents:
        coords = pd.read_csv(io.BytesIO(contents["tissue_positions_list.csv"]), header=None, names=columns)
    else:
        coords = pd.read_csv(io.BytesIO(contents["tissue_positions.csv"]))
        coords = coords.rename(columns={"pxl_row_in_fullres": "pixel_row", "pxl_col_in_fullres": "pixel_col"})
    frame = pd.DataFrame({"barcode": barcodes, "umi": depth, **present}).merge(
        coords[columns], on="barcode", how="left", validate="one_to_one"
    )
    missing_coordinates = int(frame.in_tissue.isna().sum())
    frame = frame.loc[frame.in_tissue.eq(1) & frame.umi.gt(0)].copy()
    for gene in present:
        frame[gene] = np.log2(1 + 10000 * frame[gene] / frame.umi)
    return frame, list(present), missing_coordinates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, help="Optional local copy of the authors' section metadata.")
    args = parser.parse_args()
    pd.set_option("compute.use_numexpr", False)
    genes = pd.read_csv(ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv",
                        sep="\t").sort_values("signature_order").gene.tolist()
    if len(set(genes)) != 12:
        raise ValueError("Expected 12 distinct locked genes.")
    if args.metadata:
        raw_metadata = args.metadata.read_bytes()
    else:
        with urlopen(METADATA_URL, timeout=25) as response:
            raw_metadata = response.read()
    metadata = pd.read_csv(io.BytesIO(raw_metadata), sep="\t").rename(
        columns={"sampe_name": "section_id", "Location": "region", "Kit": "kit"}
    ).set_index("section_id", verify_integrity=True)

    tables, audit = [], []
    with tarfile.open(args.archive) as archive:
        pairs = {}
        for member in archive:
            match = MEMBER.fullmatch(PurePosixPath(member.name).name)
            if member.isfile() and match:
                gsm, section_name, kind = match.groups()
                pair = pairs.setdefault((gsm, section_name), {})
                if kind in pair:
                    raise ValueError(f"Duplicate member for {gsm}: {kind}")
                pair[kind] = member
        if not pairs:
            raise ValueError("No Visium sections found in this archive.")
        for (gsm, section_name), pair in sorted(pairs.items()):
            section_id = SECTION_PREFIX.sub("", section_name)
            donor_match = DONOR.match(section_id)
            if section_id not in metadata.index or donor_match is None:
                raise ValueError(f"Section missing from metadata or unmatched donor prefix: {section_name}")
            donor = donor_match.group(1)
            row = metadata.loc[section_id]
            frame, present, missing_coordinates = read_section(
                archive, pair["filtered_feature_bc_matrix"], pair["spatial"], genes
            )
            info = dict(gsm=gsm, section=section_id, donor=donor, region=row.region, kit=row.kit)
            audit.append(dict(**info, n_spots=len(frame), n_genes=len(present),
                              missing_genes=",".join(g for g in genes if g not in present),
                              spots_without_coordinates=missing_coordinates))
            print(f"{gsm} {section_id}: {len(frame):,} spots, {len(present)}/12 signature genes", flush=True)
            if len(present) == 12 and len(frame):
                tables.append(frame.assign(**info))

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "author_section_metadata.tsv").write_bytes(raw_metadata)
    pd.DataFrame(audit).to_csv(OUT / "section_inventory.tsv", sep="\t", index=False)
    if not tables:
        raise ValueError("No section contains all 12 signature genes. See section_inventory.tsv.")
    spots = pd.concat(tables, ignore_index=True)
    scores = []
    for kit, group in spots.groupby("kit", observed=True):
        scale = group[genes].std()
        if (scale <= 0).any():
            print(f"Skipping {kit}: at least one signature gene has no variation.", flush=True)
            continue
        z = (group[genes] - group[genes].mean()) / scale
        scores.append(group.assign(ecm_score=z.mean(axis=1)))
    scored = pd.concat(scores, ignore_index=True)
    section_scores = scored.groupby(["donor", "kit", "region", "section"], observed=True).ecm_score.agg(
        mean_score="mean", n_spots="size"
    ).reset_index()
    eligible = section_scores.loc[section_scores.region.isin(["core", "edge"])]
    wide = eligible.groupby(["donor", "kit", "region"]).mean_score.mean().unstack().reindex(columns=["core", "edge"])
    wide = wide.dropna()
    wide["edge_minus_core"] = wide.edge - wide.core
    effects = wide.groupby(level="donor").edge_minus_core.mean()
    result = {"n_paired_donors": len(effects), "n_edge_lower": int(effects.lt(0).sum()),
              "mean_edge_minus_core": float(effects.mean()) if len(effects) else None}
    if len(effects) >= 5:
        delta = effects.to_numpy()
        boot = np.random.default_rng(318562).choice(delta, size=(20000, len(delta)), replace=True).mean(axis=1)
        result.update(ci_low=float(np.quantile(boot, .025)), ci_high=float(np.quantile(boot, .975)),
                      p_wilcoxon=float(wilcoxon(delta).pvalue) if delta.any() else 1.)
    section_scores.to_csv(OUT / "section_scores.tsv", sep="\t", index=False)
    wide.to_csv(OUT / "paired_donor_kit_effects.tsv", sep="\t")
    effects.to_csv(OUT / "paired_donor_effects.tsv", sep="\t")
    pd.DataFrame([result]).to_csv(OUT / "contrast_summary.tsv", sep="\t", index=False)
    provenance = {
        "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE318562",
        "metadata_source": str(args.metadata) if args.metadata else METADATA_URL,
        "signature": genes,
        "score": "Mean of gene z-scores within kit across eligible spots after log2(1 + CP10K). All 12 features required.",
        "contrast": "Author section labels, exact edge minus exact core. Donor inferred from coded section-name prefix. Paired within donor and kit, with equal section and donor weights. Hypothesis test requires at least five donors.",
        "pathology_scope": "Section-level sampling labels are distinct from spot-level pathology. MVP is not tested by this script.",
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    print(f"Completed. Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
