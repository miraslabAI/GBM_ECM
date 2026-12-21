"""Prepare a shared bulk RNA-seq matched null for the run 59 survival score test."""

import importlib
import json

import numpy as np
import pandas as pd


bulk = importlib.import_module("57_revision_bulk_reference")
OUT = bulk.OUT.parent / "survival" / "bulk_matched_null_inputs"
N_DRAWS = 10_000
SEED = 6001
DETECTION_THRESHOLD = 1e-5
SCORES = ["os_days", "os_event", "age", "male", "ECM12_rank"]


def prepare(cohorts, expression, shared, locked, out):
    genes = pd.Index(shared)
    targets = genes.get_indexer(locked)
    if len(locked) != 12 or len(set(locked)) != 12 or (targets < 0).any():
        raise ValueError("The frozen ECM-12 must contain 12 unique shared genes.")

    features = {}
    ranks = {}
    measurable = np.ones(len(genes), dtype=bool)
    metadata = {}
    for cohort, clinical in cohorts.items():
        eligible = clinical.loc[clinical.strict_primary_IDHwt.eq(True)].dropna(subset=SCORES)
        if eligible.empty or not eligible.index.is_unique:
            raise ValueError(f"Missing or duplicate eligible samples in {cohort}.")
        x = expression[cohort].loc[eligible.index, genes]
        if not np.isfinite(x.to_numpy()).all():
            raise ValueError(f"Non-finite expression in {cohort}.")
        log = np.log2(1 + x)
        features[(cohort, "log_expression_mean")] = log.mean().to_numpy()
        features[(cohort, "log_expression_sd")] = log.std().to_numpy()
        features[(cohort, "detected_sample_fraction")] = x.gt(DETECTION_THRESHOLD).mean().to_numpy()
        measurable &= log.std().gt(0).to_numpy() & x.gt(DETECTION_THRESHOLD).any().to_numpy()
        rank = (x.rank(axis=1, method="average") - 1) / (len(genes) - 1)
        np.testing.assert_allclose(rank[locked].mean(axis=1), eligible.ECM12_rank, atol=1e-10, rtol=0,
                                   err_msg=f"Frozen ECM-12 score mismatch in {cohort}.")
        ranks[cohort] = rank
        metadata[cohort] = {"cases": len(eligible), "events": int(eligible.os_event.sum())}
    if not measurable[targets].all():
        raise ValueError("An ECM-12 gene is undetected or invariant in an eligible cohort.")
    candidates = np.flatnonzero(measurable & ~genes.isin(locked))
    if len(candidates) < 40:
        raise ValueError("Fewer than 40 shared expressed genes are eligible for matching.")
    profile = pd.DataFrame(features, index=genes)
    draws = bulk.helper.null_sets(profile.to_numpy(), targets, candidates, N_DRAWS, np.random.default_rng(SEED))
    draw_number = np.arange(1, len(draws) + 1)
    draw_genes = genes.to_numpy()[draws]
    used = sorted(set(draw_genes.ravel()) | set(locked))

    balance = []
    for (cohort, feature), values in features.items():
        observed = values[targets].mean()
        null_mean = values[draws].mean(axis=1)
        null_low, null_high = np.quantile(null_mean, [0.025, 0.975])
        sd = values[candidates].std(ddof=1)
        balance.append({"cohort": cohort, "feature": feature, "ecm12_mean": observed,
                        "null_mean": null_mean.mean(), "null_2.5pct": null_low, "null_97.5pct": null_high,
                        "difference_in_candidate_sd": (observed - null_mean.mean()) / sd if sd > 0 else np.nan})

    out.mkdir(parents=True, exist_ok=True)
    for cohort, rank in ranks.items():
        rank[used].to_csv(out / f"{cohort}_null_gene_ranks.tsv.gz", sep="\t", index_label="sample_key")
    pd.DataFrame({"pool": "bulk_detectable_transcriptome", "draw": draw_number,
                  "genes": [";".join(row) for row in draw_genes]}).to_csv(
        out / "random_signature_draws.tsv.gz", sep="\t", index=False)
    pd.DataFrame(balance).to_csv(out / "match_balance.tsv", sep="\t", index=False)
    (out / "methods.json").write_text(json.dumps({
        "seed": SEED, "draws": N_DRAWS, "frozen_rank_universe_size": len(genes),
        "detected_expression_threshold": DETECTION_THRESHOLD, "candidate_genes": len(candidates),
        "unique_genes_in_draws": len(used) - len(locked), "eligible_cohorts": metadata,
        "matching": "For each ECM-12 gene, draw from its 40 nearest candidates by squared Euclidean distance "
                    "on percentile-transformed abundance, dispersion and detection features in all three cohorts. "
                    "Each draw contains 12 distinct non-ECM-12 genes and is unique as an unordered set. "
                    "Survival times and event indicators are not included in the matching features.",
    }, indent=2) + "\n", encoding="utf-8")
    print(f"Prepared {N_DRAWS:,} shared draws from {len(candidates):,} eligible genes in {out}")


def main():
    tables = bulk.input_cohorts()
    locked = bulk.helper.load_sets()["ECM12"]
    shared = (bulk.OUT / "shared_rank_gene_universe.txt").read_text(encoding="utf-8").splitlines()
    if len(shared) < 2 or len(shared) != len(set(shared)):
        raise ValueError("The saved rank universe must contain distinct gene symbols.")
    clinical = {
        name: pd.read_csv(bulk.OUT / f"{name}_clinical_scores_and_composition.tsv", sep="\t",
                          usecols=["sample_key", "strict_primary_IDHwt", *SCORES], index_col="sample_key")
        for name in tables
    }
    prepare(clinical, bulk.matrices(tables), shared, locked, OUT)


if __name__ == "__main__":
    main()
