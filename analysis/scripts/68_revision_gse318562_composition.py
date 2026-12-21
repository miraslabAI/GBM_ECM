"""Describe within-donor, within-kit composition shifts in GSE318562 core–edge pairs."""

import argparse
import importlib
from pathlib import Path, PurePosixPath
import tarfile

import numpy as np
import pandas as pd


geo = importlib.import_module("45_gse318562_spatial_core_edge")
bulk = importlib.import_module("57_revision_bulk_reference")
OUT = geo.ROOT / "results/major_revision/spatial"
KEYS = ["donor", "kit", "region", "section"]


def load_sections(archive_path, expected, genes):
    coverage, profiles = [], []
    with tarfile.open(archive_path, "r:") as archive:
        selected = set(expected.gsm)
        pairs = {gsm: {} for gsm in selected}
        for member in archive:
            match = geo.MEMBER.fullmatch(PurePosixPath(member.name).name)
            if member.isfile() and match and match[1] in selected:
                gsm, section, kind = match.groups()
                if kind in pairs[gsm] or geo.SECTION_PREFIX.sub("", section) != expected.loc[expected.gsm.eq(gsm), "section"].item():
                    raise ValueError(f"Unmatched or duplicate archive member for {gsm}.")
                pairs[gsm][kind] = member
        for row in expected.itertuples(index=False):
            members = pairs[row.gsm]
            if set(members) != {"filtered_feature_bc_matrix", "spatial"}:
                raise ValueError(f"Missing Visium files for {row.gsm}.")
            frame, present, missing = geo.read_section(
                archive, members["filtered_feature_bc_matrix"], members["spatial"], genes)
            if len(frame) != row.n_spots or missing != row.spots_without_coordinates:
                raise ValueError(f"Spot roster changed for {row.gsm}.")
            # Summing library-weighted CP10K reconstructs a section-wide RNA profile.
            counts = np.expm1(frame[present].to_numpy() * np.log(2)) * (frame.umi.to_numpy()[:, None] / 10_000)
            profiles.append(pd.Series(counts.sum(axis=0) / frame.umi.sum() * 1e6,
                                      index=present, name=row.section))
            coverage.append(dict(section=row.section, gsm=row.gsm, n_spots=len(frame),
                                 genes_measured=len(present), total_umi=frame.umi.sum()))
            print(f"Read {row.gsm} {row.section}: {len(frame):,} spots", flush=True)
    return pd.DataFrame(profiles), pd.DataFrame(coverage)


def edge_contrasts(data, paired):
    measures = [c for c in data if c not in KEYS]
    means = data.groupby(["donor", "kit", "region"])[measures].mean()
    wide = means.unstack("region").dropna()
    if not wide.index.equals(paired.index):
        raise ValueError("The matched donor and kit roster differs from run 45.")
    delta = wide.xs("edge", axis=1, level="region") - wide.xs("core", axis=1, level="region")
    np.testing.assert_allclose(delta.mean_score, paired.edge_minus_core, rtol=0, atol=1e-10)
    delta.index.names = ["donor", "kit"]
    return delta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    args = parser.parse_args()
    prior = pd.read_csv(geo.OUT / "section_inventory.tsv", sep="\t")
    prior_scores = pd.read_csv(geo.OUT / "section_scores.tsv", sep="\t", usecols=[*KEYS, "mean_score"])
    paired = pd.read_csv(geo.OUT / "paired_donor_kit_effects.tsv", sep="\t").set_index(["donor", "kit"]).sort_index()
    keep = pd.MultiIndex.from_frame(prior[["donor", "kit"]]).isin(paired.index)
    expected = prior.loc[keep & prior.region.isin(["core", "edge"])].copy()
    reference = pd.read_csv(bulk.OUT / "ecm_disjoint_reference_signatures.tsv", sep="\t", index_col="SYMBOL")
    locked = set(bulk.helper.load_sets()["ECM12"])
    mes = set(bulk.helper.load_sets()["Verhaak_MES"]) - locked - set(reference.index)
    if locked.intersection(reference.index):
        raise ValueError("Reference matrix contains an ECM-12 gene.")
    profiles, section_coverage = load_sections(args.archive, expected, sorted(set(reference.index) | mes))
    shared = profiles.columns[profiles.notna().all(axis=0)]
    markers = reference.index.intersection(shared)
    mes_shared = sorted(mes.intersection(shared))
    if len(markers) < .9 * len(reference) or len(mes_shared) < 20:
        raise ValueError("Insufficient shared coverage for the frozen reference or disjoint MES panel.")
    section_counts = bulk.solve(reference.loc[markers, bulk.TYPES], reference.loc[markers, "weight"], profiles)
    if not np.isfinite(section_counts.to_numpy()).all():
        raise ValueError("Reference fitting failed for at least one section.")
    section_counts.index.name = "section"
    section_counts["vascular_RNA"] = section_counts.Endothelial + section_counts.Pericytes
    section_counts["glial_RNA"] = section_counts.Astrocytes + section_counts.Oligodendrocytes
    section_counts["MES_expression"] = np.log2(1 + profiles[mes_shared]).mean(axis=1)
    data = expected[KEYS].merge(prior_scores, on=KEYS, validate="one_to_one").join(
        section_counts, on="section", validate="one_to_one")
    if len(data) != len(expected):
        raise ValueError("A matched section is missing its original ECM-12 score.")
    delta = edge_contrasts(data, paired)
    data.to_csv(OUT / "gse318562_composition_sections.tsv", sep="\t", index=False)
    delta.to_csv(OUT / "gse318562_composition_paired_edge_minus_core.tsv", sep="\t")
    section_coverage.assign(frozen_markers_used=len(markers), frozen_markers_total=len(reference),
                            mes_genes_used=len(mes_shared), mes_genes_defined=len(mes)).to_csv(
        OUT / "gse318562_composition_coverage.tsv", sep="\t", index=False)
    selected = delta[["mean_score", "vascular_RNA", "Malignant", "glial_RNA", "MES_expression"]]
    print(selected.to_string())
    print("\nDescriptive kit-specific means (edge minus core):")
    print(selected.groupby("kit").mean().to_string())


if __name__ == "__main__":
    main()
