"""Audit external barcode coverage and stress-test the paired ECM-12 result."""

import argparse
import importlib
from pathlib import Path
import tarfile

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import rankdata

prior = importlib.import_module("75_focused_gse182109_cellular")
geo = prior.geo
OUT = prior.OUT


def pooled_score(pool, gene_positions):
    return (rankdata(pool)[gene_positions].mean() - 1) / (len(pool) - 1)


def subtract_profile(pool, profile, fraction):
    return np.maximum(pool - fraction * pool.sum() * profile, 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--smoke", action="store_true", help="Check one paired specimen without writing results.")
    args = parser.parse_args()
    annotation = pd.read_csv(geo.SOURCE, sep="\t", low_memory=False)
    roster = pd.read_csv(OUT / "gse182109_frozen_annotation_counts.tsv", sep="\t")
    selected = roster.query("panel == 'author' and target == 'Pericytes'").set_index("GSMID")
    genes = geo.helper.load_sets()["ECM12"]
    qc, effects = [], []
    with tarfile.open(args.archive, "r:") as archive:
        # Preserve the shared universe used in run 75, including endothelial-only pairs.
        triplets = geo.archive_triplets(archive, sorted(roster.GSMID.unique()))
        feature_sets = {gsm: prior.genes_in(archive, files[1]) for gsm, files in triplets.items()}
        common = pd.Index(sorted(set.intersection(*(set(feature) for feature in feature_sets.values()))))
        gene_positions = common.get_indexer(genes)
        if (gene_positions < 0).any():
            raise ValueError("Incomplete ECM-12 coverage")
        work = selected.iloc[:1] if args.smoke else selected
        for gsm, case in work.iterrows():
            barcode_file, _, matrix_file = triplets[gsm]
            with geo.open_counts_file(barcode_file, archive) as stream:
                barcodes = pd.Index(pd.read_csv(stream, header=None, dtype=str)[0])
            with geo.open_counts_file(matrix_file, archive) as stream:
                raw = mmread(stream).tocsc()
            local = annotation[annotation.GSMID.eq(gsm)].set_index("barcode")
            if not local.index.is_unique or not barcodes.is_unique or raw.shape[1] != len(barcodes):
                raise ValueError(f"{gsm}: invalid barcode roster")
            labels = local.reindex(barcodes)
            peri = labels.Assignment.eq("Pericytes").to_numpy()
            malignant = labels.Assignment.eq("Glioma").to_numpy()
            if (peri.sum(), malignant.sum()) != (case.Pericytes, case.Glioma):
                raise ValueError(f"{gsm}: changed matched counts")
            depth = np.asarray(raw.sum(axis=0)).ravel()
            unnamed = (~barcodes.isin(local.index)) & (depth > 0)
            if unnamed.sum() < 30:
                raise ValueError(f"{gsm}: insufficient low-depth proxy barcodes")
            low = unnamed & (depth <= np.quantile(depth[unnamed], .10))
            if low.sum() < 30:
                raise ValueError(f"{gsm}: insufficient low-depth proxy barcodes")
            qc.append(dict(donor=case.Patient, specimen=gsm, n_barcodes=len(barcodes),
                           n_unannotated=int(unnamed.sum()), n_unannotated_1_to_100=int(
                               (unnamed & (depth <= 100)).sum()), n_proxy=int(low.sum()),
                           proxy_min_umi=int(depth[low].min()), proxy_max_umi=int(depth[low].max())))
            positions = pd.Series(feature_sets[gsm].index, index=feature_sets[gsm]).loc[common]

            def pool(mask):
                return np.asarray(raw[:, mask].sum(axis=1)).ravel()[positions.to_numpy()]

            t, c, profile = pool(peri), pool(malignant), pool(low)
            profile = profile / profile.sum()
            for label, rate in [("none", 0), *[(model, rate) for model in (
                    "both_arms", "pericytes_only") for rate in (.05, .10, .20)]]:
                a = subtract_profile(t, profile, rate)
                b = subtract_profile(c, profile, rate) if label == "both_arms" else c
                effects.append(dict(donor=case.Patient, specimen=gsm, sensitivity=label,
                                    fraction_subtracted=rate,
                                    difference=pooled_score(a, gene_positions) -
                                    pooled_score(b, gene_positions)))
            print(f"Audited {gsm}", flush=True)
    estimates = pd.DataFrame(effects)
    if args.smoke:
        expected = pd.read_csv(OUT / "gse182109_specimen_effects.tsv", sep="	").query(
            "panel == 'author' and target == 'Pericytes' and score == 'ECM12' and method == 'pseudobulk_rank'")
        expected = expected.set_index("specimen").difference
        observed = estimates[estimates.sensitivity.eq("none")].set_index("specimen").difference
        np.testing.assert_allclose(observed, expected.loc[observed.index], atol=1e-10, rtol=0)
        print("Reproduced the frozen specimen score before the subtraction stress test.")
        return
    keys = ["sensitivity", "fraction_subtracted"]
    donor = estimates.groupby(keys + ["donor"], as_index=False).difference.mean()
    expected = pd.read_csv(OUT / "gse182109_donor_effects.tsv", sep="\t").query(
        "panel == 'author' and target == 'Pericytes' and score == 'ECM12' and method == 'pseudobulk_rank'")
    expected = expected.set_index("donor").difference
    observed = donor[donor.sensitivity.eq("none")].set_index("donor").difference
    pd.testing.assert_index_equal(observed.index.sort_values(), expected.index.sort_values())
    np.testing.assert_allclose(observed.loc[expected.index], expected, atol=1e-10, rtol=0)
    summary = donor.groupby(keys, as_index=False).agg(
        n_donors=("donor", "nunique"), mean_difference=("difference", "mean"),
        n_positive=("difference", lambda x: (x > 0).sum()))
    for label, data in [("barcode_inventory", pd.DataFrame(qc)), ("donor_effects", donor),
                        ("summary", summary)]:
        data.to_csv(OUT / f"gse182109_background_proxy_{label}.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
