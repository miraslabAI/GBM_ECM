"""Reproduce the run 54 Visium regional contrasts after omitting each ECM-12 gene."""

import importlib
import json
import warnings

import anndata as ad
import numpy as np
import pandas as pd


spatial = importlib.import_module("54_revision_spatial")
OUT = spatial.OUT
KEYS = ["donor", "section", "region", "overlap_threshold"]
METHODS = {"z": "z_ECM12", "rank": "rank_ECM12"}


def frozen_inputs():
    spots = pd.read_csv(OUT / "visium_spot_scores_and_composition.tsv.gz", sep="\t",
                        usecols=["section", "spot", "has_histology_annotation"])
    methods = json.loads((OUT / "methods.json").read_text(encoding="utf-8"))
    sections = set(spots.section)
    annotated = set(spots.loc[spots.has_histology_annotation, "section"])
    if (len(sections), len(annotated), len(spots)) != (
        methods["n_sections"], methods["n_annotated_sections"], methods["n_spots"]
    ):
        raise ValueError("The frozen run 54 spot roster does not match its provenance file.")
    paths = {p.stem: p for p in spatial.ATLAS.glob("*.h5ad") if p.stem in sections}
    if paths.keys() != sections:
        raise ValueError(f"Missing Visium files: {sorted(sections - paths.keys())}")
    baseline = pd.read_csv(OUT / "visium_annotation_section.tsv", sep="\t")
    baseline = baseline.loc[baseline.score.isin(METHODS.values())].copy()
    if baseline.empty or baseline.duplicated([*KEYS, "score"]).any():
        raise ValueError("The frozen run 54 section contrasts are missing or duplicated.")
    return spots, paths, annotated, methods, baseline


def shared_genes(paths):
    universe = None
    for path in paths:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            obj = ad.read_h5ad(path, backed="r")
        try:
            names = obj.var_names[obj.var.feature_types.eq("Gene Expression")]
            unique = set(names[~names.duplicated(keep=False)])
            universe = unique if universe is None else universe & unique
        finally:
            obj.file.close()
    return sorted(universe)


def section_contrasts(frame, scores):
    for threshold in (.30, .50, .70):
        for region in ("MVP", "LE"):
            target = frame[region].ge(threshold) & frame.CT.lt(threshold)
            control = frame.CT.ge(threshold) & frame[region].lt(threshold)
            if min(target.sum(), control.sum()) < 10:
                continue
            yield (region, threshold, int(target.sum()), int(control.sum()),
                   scores[target].mean(axis=0) - scores[control].mean(axis=0))


def effect_tables(frames, genes, normalize, baseline):
    rows = []
    for section, (frame, logged) in frames.items():
        gene_scores = {
            "z": normalize(logged),
            "rank": frame[["rank_gene_" + gene for gene in genes]].to_numpy(dtype=np.float64),
        }
        for method, matrix in gene_scores.items():
            total = matrix.sum(axis=1, keepdims=True)
            scores = np.column_stack((total / len(genes), (total - matrix) / (len(genes) - 1)))
            for region, threshold, n_target, n_control, values in section_contrasts(frame, scores):
                for gene, effect in zip(["none", *genes], values):
                    rows.append(dict(donor=frame.donor.iloc[0], section=section, region=region,
                                     overlap_threshold=threshold, score=METHODS[method], omitted_gene=gene,
                                     n_target=n_target, n_control=n_control, difference=effect))
    site = pd.DataFrame(rows)
    keys = [*KEYS, "score"]
    original = baseline.set_index(keys).sort_index()
    recreated = site.loc[site.omitted_gene.eq("none")].set_index(keys).sort_index()
    if not original.index.equals(recreated.index):
        raise ValueError("Recomputed full-score section pairs differ from run 54.")
    np.testing.assert_array_equal(recreated[["n_target", "n_control"]], original[["n_target", "n_control"]])
    np.testing.assert_allclose(recreated.difference, original.difference, atol=2e-6, rtol=0,
                               err_msg="Recomputed full-score contrasts differ from run 54.")
    site = site.join(recreated.difference.rename("full_difference"), on=keys, validate="many_to_one")
    site["difference_change"] = site.difference - site.full_difference
    grouping = ["region", "overlap_threshold", "score", "omitted_gene"]
    donor = site.groupby([*grouping, "donor"], as_index=False)[["difference", "difference_change"]].mean()
    rng = np.random.default_rng(6301)
    rows = []
    for key, group in donor.groupby(grouping):
        score_info = spatial.helper.inference(group.difference, rng)
        change_info = spatial.helper.inference(group.difference_change, rng)
        row = dict(zip(grouping, key)) | score_info
        row.update(mean_change_from_full=change_info["mean_difference"],
                   change_ci_low=change_info.get("ci_low"), change_ci_high=change_info.get("ci_high"))
        row.pop("p_wilcoxon", None)
        rows.append(row)
    return site, donor, pd.DataFrame(rows)


def main():
    genes = spatial.helper.load_sets()["ECM12"]
    if len(genes) != 12 or len(set(genes)) != 12:
        raise ValueError("The frozen ECM-12 panel must contain twelve unique genes.")
    spots, paths, annotated, methods, baseline = frozen_inputs()
    universe = shared_genes(paths.values())
    if len(universe) != methods["rank_universe_size"] or not set(genes).issubset(universe):
        raise ValueError("The frozen genomic rank universe could not be reproduced.")
    gene_index = {gene: idx for idx, gene in enumerate(universe)}
    rank_sets = {"gene_" + gene: np.array([gene_index[gene]]) for gene in genes}
    tested = set(baseline.section)
    if not tested.issubset(annotated):
        raise ValueError("Some frozen tumor-region contrasts lack pathology annotations.")
    expected_spots = spots[spots.has_histology_annotation].groupby("section")["spot"]
    frames, expressions = {}, []
    for i, section in enumerate(sorted(annotated), 1):
        frame, logged = spatial.feature_blocks(
            paths[section], genes, universe, rank_sets if section in tested else {}, set(), set())
        np.testing.assert_array_equal(frame.spot.to_numpy(), expected_spots.get_group(section).to_numpy(),
                                      err_msg=f"Spot identities changed in {section}.")
        expressions.append(logged)
        if section in tested:
            frames[section] = frame, logged
        if i % 5 == 0 or i == len(annotated):
            print(f"Read {i}/{len(annotated)} pathology-annotated Visium sections", flush=True)
    logged = np.concatenate(expressions)
    center = logged.mean(axis=0, dtype=np.float64)
    sd = logged.std(axis=0, ddof=1, dtype=np.float64)
    if not np.all(np.isfinite(sd) & (sd > 0)):
        raise ValueError("At least one ECM-12 gene has invalid expression variance.")
    site, donor, summary = effect_tables(frames, genes, lambda x: (x - center) / sd, baseline)
    for suffix, table in (("section", site), ("donor", donor), ("summary", summary)):
        table.to_csv(OUT / f"visium_ecm12_gene_omission_{suffix}.tsv", sep="\t", index=False)
    half = summary.loc[summary.overlap_threshold.eq(.5)]
    print(half[["region", "score", "omitted_gene", "n_donors", "mean_difference",
                "mean_change_from_full"]].to_string(index=False))


if __name__ == "__main__":
    main()
