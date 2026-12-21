"""Map the locked ECM program in Ravi et al. Visium sections."""

import argparse
import io
import json
import re
from pathlib import Path
from zipfile import ZipFile

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix


ROOT = Path(__file__).resolve().parents[2]
SOURCE = "https://doi.org/10.5061/dryad.h70rxwdmj"
SECTION_PATTERN = re.compile(r"^#?(UKF\d+)_(C|T|TC|TI)_ST$")


def read_section(bundle, member, section, donor, region, genes):
    with h5py.File(io.BytesIO(bundle.read(member)), "r") as handle:
        matrix = handle["matrix"]
        counts = csc_matrix(
            (matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
            shape=tuple(matrix["shape"][:]),
        )
        names = matrix["features/name"].asstr()[:]
        feature_types = matrix["features/feature_type"].asstr()[:]
        barcodes = matrix["barcodes"].asstr()[:]
    expression = counts[feature_types == "Gene Expression"]
    names = names[feature_types == "Gene Expression"]
    depth = np.asarray(expression.sum(axis=0)).ravel()
    values = {}
    for gene in genes:
        match = names == gene
        if not match.any():
            raise ValueError(f"{section} lacks a feature for {gene}")
        values[gene] = np.asarray(expression[match].sum(axis=0)).ravel()
    prefix = member.rsplit("/", 1)[0] + "/spatial/"
    legacy = prefix + "tissue_positions_list.csv"
    if legacy in bundle.namelist():
        positions = pd.read_csv(bundle.open(legacy), header=None, names=[
            "barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"
        ])
    else:
        positions = pd.read_csv(bundle.open(prefix + "tissue_positions.csv"))
    spots = pd.DataFrame(dict(barcode=barcodes, umi=depth, **values)).merge(
        positions, on="barcode", how="left", validate="one_to_one"
    )
    usable = spots.in_tissue.eq(1) & spots.umi.gt(0)
    audit = {
        "section": section,
        "input_spots": len(spots),
        "unmatched_coordinates": int(spots.in_tissue.isna().sum()),
        "off_tissue": int(spots.in_tissue.eq(0).sum()),
        "on_tissue_zero_umi": int((spots.in_tissue.eq(1) & spots.umi.le(0)).sum()),
        "retained_spots": int(usable.sum()),
    }
    if not usable.any():
        raise ValueError(f"No usable mapped tissue spots in {section}")
    spots = spots.loc[usable].copy()
    spots["section"] = section
    spots["donor"] = donor
    spots["region"] = region
    return spots, prefix, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--output", type=Path, default=ROOT / "results/reanalysis/visium_ecm_spatial_pilot")
    args = parser.parse_args()
    genes = pd.read_csv(
        ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv", sep="\t"
    ).sort_values("signature_order")["gene"].tolist()
    if len(genes) != 12 or len(set(genes)) != 12:
        raise ValueError("Expected the 12 unique locked signature genes.")

    with ZipFile(args.archive) as bundle:
        tables, prefixes, excluded, audit = [], {}, [], []
        for member in sorted(bundle.namelist()):
            if member.startswith("__MACOSX") or not member.endswith("/outs/filtered_feature_bc_matrix.h5"):
                continue
            section = member.split("/")[-3]
            match = SECTION_PATTERN.fullmatch(section)
            if match is None:
                excluded.append(section)
                continue
            table, prefixes[section], section_audit = read_section(bundle, member, section, *match.groups(), genes)
            tables.append(table)
            audit.append(section_audit)
        spots = pd.concat(tables, ignore_index=True)
        normalized = np.log2(1 + spots[genes].div(spots.umi, axis=0) * 10000)
        scale = normalized.std()
        if (scale <= 0).any():
            raise ValueError("A locked gene has no variation in the included Visium sections.")
        spots["ecm_score"] = ((normalized - normalized.mean()) / scale).mean(axis=1)
        by_section = spots.groupby(["donor", "region", "section"]).agg(
            n_spots=("barcode", "size"), median_umi=("umi", "median"),
            mean_ecm_score=("ecm_score", "mean")
        ).reset_index()
        by_donor = by_section.groupby(["donor", "region"]).mean_ecm_score.mean().unstack()
        for left, right in (("TC", "TI"), ("T", "C")):
            if left in by_donor and right in by_donor:
                by_donor[f"{left}_minus_{right}"] = by_donor[left] - by_donor[right]

        args.output.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(audit).to_csv(args.output / "spot_qc.tsv", sep="\t", index=False)
        spots.to_csv(args.output / "spot_scores.tsv.gz", sep="\t", index=False)
        by_section.to_csv(args.output / "section_summary.tsv", sep="\t", index=False)
        by_donor.to_csv(args.output / "donor_region_summary.tsv", sep="\t")
        example_donor = by_section.loc[by_section.region.eq("TC"), "donor"].sort_values().iloc[0]
        examples = by_section.loc[by_section.donor.eq(example_donor)].sort_values("region")
        fig, axes = plt.subplots(1, len(examples), figsize=(3.3 * len(examples), 3.7), squeeze=False,
                                 layout="constrained")
        vmax = float(np.abs(spots.ecm_score).quantile(.98))
        for ax, row in zip(axes.flat, examples.itertuples()):
            section_spots = spots[spots.section.eq(row.section)]
            prefix = prefixes[row.section]
            scale_factor = json.loads(bundle.read(prefix + "scalefactors_json.json"))["tissue_lowres_scalef"]
            ax.imshow(plt.imread(io.BytesIO(bundle.read(prefix + "tissue_lowres_image.png")), format="png"))
            artist = ax.scatter(section_spots.pxl_col_in_fullres * scale_factor,
                                section_spots.pxl_row_in_fullres * scale_factor,
                                c=section_spots.ecm_score, s=3, cmap="RdBu_r",
                                vmin=-vmax, vmax=vmax, linewidths=0)
            ax.set_title(f"{row.donor} | {row.region}")
            ax.set_axis_off()
        fig.colorbar(artist, ax=list(axes.flat), label="ECM signature score", shrink=.75)
        for suffix in ("png", "pdf"):
            fig.savefig(args.output / f"visium_example_maps.{suffix}", dpi=300)
        plt.close(fig)
    provenance = {
        "source": SOURCE, "archive": args.archive.name, "archive_bytes": args.archive.stat().st_size,
        "genes": genes, "excluded_nonstandard_section_labels": excluded,
        "scoring": "For each spot, log2(1 + counts per 10,000 gene-expression UMIs), gene-wise standardization across included spots, then mean across locked genes",
        "display": f"Alphabetically first donor with a TC section: {example_donor}. Shared color limits at the 98th percentile of absolute scores.",
        "interpretation": "Exploratory section-level estimates. Section labels indicate sampling locations. No spot-level tests, vascular pathology labels or independent proof of the Ivy GAP contrasts.",
        "n_sections": len(by_section), "n_donors": len(by_donor), "n_spots": len(spots),
    }
    (args.output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(provenance, indent=2))
    print(by_donor.filter(like="minus").count().to_string())


if __name__ == "__main__":
    main()
