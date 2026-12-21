"""Extend the matched GBM-Space Visium rank comparisons to all locked benchmark panels."""

import argparse
import importlib
import warnings

import h5py
import numpy as np
import pandas as pd

spatial = importlib.import_module("54_revision_spatial")
OUT = spatial.OUT.parent / "focused_revision"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true", help="Check scoring on one section without exporting results.")
    args = parser.parse_args()
    archived = pd.read_csv(spatial.OUT / "visium_spot_scores_and_composition.tsv.gz", sep="\t")
    sections = sorted(archived.section.unique())
    annotated = sorted(archived.loc[archived.has_histology_annotation, "section"].unique())
    universe = None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for section in sections:
            with h5py.File(spatial.ATLAS / f"{section}.h5ad") as handle:
                # AnnData restores categorical feature types and their original row order.
                var = spatial.ad.io.read_elem(handle["var"])
            names = var.index[var.feature_types.eq("Gene Expression")]
            names = set(names[~names.duplicated(keep=False)])
            universe = names if universe is None else universe & names
    universe = pd.Index(sorted(universe))
    sets = spatial.helper.load_sets()
    panels = {name: universe.get_indexer([gene for gene in genes if gene in universe])
              for name, genes in sets.items()}
    if not panels or min(map(len, panels.values())) < 5:
        raise ValueError("Insufficient shared-transcript coverage")
    release = spatial.ad.read_h5ad(spatial.ROOT / "data/single_cell/gbm_space/GBM_space_snRNA.h5ad",
                                  backed="r")
    try:
        malignant = release.obs.cell_status.eq("Malignant")
        fine_malignant = set(release.obs.loc[malignant, "annotation_granular"].astype(str))
        fine_mes = set(release.obs.loc[malignant & release.obs.neftel.eq("MES"),
                                       "annotation_granular"].astype(str))
    finally:
        release.file.close()
    parts = []
    use = annotated[:1] if args.smoke else annotated
    for i, section in enumerate(use, 1):
        path = spatial.ATLAS / f"{section}.h5ad"
        scores, _ = spatial.feature_blocks(path, sets["ECM12"], universe.tolist(), panels,
                                            fine_malignant, fine_mes)
        expected = archived[archived.section.eq(section)].set_index("spot")
        observed = scores.set_index("spot")
        pd.testing.assert_index_equal(observed.index, expected.index)
        np.testing.assert_array_equal(observed["rank_ECM12"].to_numpy(dtype=np.float32),
                                      expected["rank_ECM12"].to_numpy(dtype=np.float32))
        parts.append(scores)
        print(f"Scored {i}/{len(use)} annotated sections", flush=True)
    if args.smoke:
        print(f"Reproduced archived ECM-12 ranks. Shared universe: {len(universe)} genes.")
        return
    spots = pd.concat(parts, ignore_index=True)
    rows = []
    for (donor, section), group in spots.groupby(["donor", "section"]):
        for region in ("MVP", "LE"):
            for threshold in (.30, .50, .70):
                target = group[region].ge(threshold) & group.CT.lt(threshold)
                control = group.CT.ge(threshold) & group[region].lt(threshold)
                if min(target.sum(), control.sum()) < 10:
                    continue
                signature_cols = ["rank_" + name for name in panels]
                effect = group.loc[target, signature_cols].mean() - group.loc[control, signature_cols].mean()
                for key, difference in effect.items():
                    rows.append(dict(donor=donor, section=section, region=region, score=key,
                                     overlap_threshold=threshold, n_target=int(target.sum()),
                                     n_control=int(control.sum()), difference=difference))
    paired = pd.DataFrame(rows)
    keys = ["region", "score", "overlap_threshold"]
    donors = paired.groupby(keys + ["donor"], as_index=False).difference.mean()
    rng = np.random.default_rng(9601)
    results = pd.DataFrame([dict(zip(keys, row)) | spatial.helper.inference(d.difference, rng)
                            for row, d in donors.groupby(keys)])
    OUT.mkdir(parents=True, exist_ok=True)
    for label, table in [("section", paired), ("donor", donors), ("summary", results)]:
        table.to_csv(OUT / f"visium_rank_comparator_{label}.tsv", sep="\t", index=False)
    pd.DataFrame([dict(signature=name, measured=len(pos), defined=len(sets[name]),
                       transcript_universe=len(universe)) for name, pos in panels.items()]
                 ).to_csv(OUT / "visium_rank_comparator_coverage.tsv", sep="\t", index=False)
    print(results[results.overlap_threshold.eq(.5)].to_string(index=False))


if __name__ == "__main__":
    main()
