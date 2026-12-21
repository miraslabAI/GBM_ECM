"""Prepare feature-disjoint, matched cohort inputs for the reference-based BayesPrism sensitivity."""

import importlib

import numpy as np
import pandas as pd

bulk = importlib.import_module("57_revision_bulk_reference")
base = bulk.OUT.parent / "focused_revision"
OUT = base / "bayesprism_inputs"


def main():
    cases = bulk.input_cohorts()
    matrices = bulk.matrices(cases)
    common = (bulk.OUT / "shared_rank_gene_universe.txt").read_text().splitlines()
    locked = set().union(*(bulk.helper.load_sets()[key] for key in ("ECM12", "M17", "Verhaak_MES")))
    reference = bulk.reference()
    design, _ = bulk.calibrate(reference, common, locked)
    genes = list(design.index)
    broad = reference.groupby(level="cell_type")[genes].mean().drop(index="Malignant")
    malignant = reference.xs("Malignant", level="cell_type")[genes].copy()
    malignant.index = "Malignant_" + malignant.index.astype(str)
    profiles = pd.concat([broad, malignant])
    profile_type = pd.Series(
        ["Malignant" if str(row).startswith("Malignant_") else row for row in profiles.index],
        index=profiles.index, name="cell_type")
    assert profiles.index.is_unique and not set(genes) & locked
    assert np.isfinite(profiles.to_numpy()).all() and (profiles.sum(axis=1) > 0).all()
    OUT.mkdir(parents=True, exist_ok=True)
    profiles.to_csv(OUT / "reference_GEP.tsv", sep="\t", index_label="cell_state")
    profile_type.to_csv(OUT / "reference_labels.tsv", sep="\t", index_label="cell_state")
    for cohort, matrix in matrices.items():
        table = matrix[genes].copy()
        if not np.isfinite(table.to_numpy()).all() or (table.to_numpy() < 0).any():
            raise ValueError(f"{cohort}: required finite, nonnegative linear expression")
        if (table.sum(axis=1) <= 0).any():
            raise ValueError(f"{cohort}: zero expression on retained features")
        table.to_csv(OUT / f"{cohort}_mixture.tsv", sep="\t", index_label="sample_key")
        print(f"{cohort}: {len(table)} samples, {len(genes)} disjoint markers", flush=True)


if __name__ == "__main__":
    main()
