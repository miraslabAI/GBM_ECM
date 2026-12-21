"""Audit low vascular RNA recovery and confusion with VLMC in held-out mixtures."""

import importlib

import numpy as np
import pandas as pd

bulk = importlib.import_module("57_revision_bulk_reference")
OUT = bulk.ROOT / "results/major_revision/focused_revision"
SWAPS = [("Pericytes", "VLMC"), ("Pericytes", "Endothelial"), ("Endothelial", "VLMC")]
LEVELS = np.array([0, .0025, .005, .01, .02, .05, .10])
TOTALS = [.02, .05, .10]
N_BACKGROUNDS = 20


def mixtures(test, rng):
    """Keep the pair's total RNA fixed while redistributing it across the two labels."""
    truth, annotations = [], []
    for first, second in SWAPS:
        if not {first, second, "Malignant"}.issubset(test.index):
            continue
        background = test.index.difference([first, second], sort=False)
        draws = rng.dirichlet([10 if label == "Malignant" else 1 for label in background],
                              N_BACKGROUNDS)
        for total in TOTALS:
            for level in LEVELS[LEVELS <= total]:
                frame = pd.DataFrame(draws * (1 - total), columns=background)
                frame[first] = level
                frame[second] = total - level
                truth.append(frame.reindex(columns=test.index))
                annotations.extend(dict(first=first, second=second, pair_total=total,
                                        first_fraction=level, background=i)
                                   for i in range(N_BACKGROUNDS))
    if not truth:
        return None, None
    return pd.concat(truth, ignore_index=True), pd.DataFrame(annotations)


def summarize(fits):
    fits = fits.assign(first_error=fits.first_estimate - fits.first_fraction,
                       second_error=fits.second_estimate - fits.second_fraction,
                       first_above_half_percent=fits.first_estimate >= .005)
    fits["first_abs_error"] = fits.first_error.abs()
    fits["first_sq_error"] = fits.first_error.pow(2)
    keys = ["reference", "first", "second", "pair_total", "first_fraction"]
    # Average perturbations and backgrounds within donor before aggregating.
    by_donor = fits.groupby(keys + ["held_out_donor"], as_index=False).agg(
        first_bias=("first_error", "mean"), second_bias=("second_error", "mean"),
        first_mae=("first_abs_error", "mean"), first_mse=("first_sq_error", "mean"),
        first_above_half_percent=("first_above_half_percent", "mean"),
        n_mixtures=("first_estimate", "size"))
    summary = by_donor.groupby(keys, as_index=False).agg(
        n_donors=("held_out_donor", "size"), n_fits=("n_mixtures", "sum"),
        first_bias=("first_bias", "mean"), second_bias=("second_bias", "mean"),
        first_mae=("first_mae", "mean"), first_mse=("first_mse", "mean"),
        first_above_half_percent=("first_above_half_percent", "mean"))
    summary["first_rmse"] = np.sqrt(summary.pop("first_mse"))
    return summary


def main():
    rng = np.random.default_rng(8801)
    ref = bulk.reference()
    donors = sorted(ref.index.get_level_values("donor").unique())
    universe = (bulk.OUT / "shared_rank_gene_universe.txt").read_text().splitlines()
    signatures = bulk.helper.load_sets()
    locked = set().union(*(signatures[name] for name in ("ECM12", "M17", "Verhaak_MES")))
    rows = []
    for donor in donors:
        test = ref.xs(donor)
        truth, meta = mixtures(test, rng)
        if truth is None:
            continue
        train = ref.drop(index=donor, level="donor")
        for omitted in [None, *[candidate for candidate in donors if candidate != donor]]:
            training = train if omitted is None else train.drop(index=omitted, level="donor")
            design, weights = bulk.calibrate(training, universe, locked)
            y = pd.DataFrame(truth.to_numpy() @ test[design.index].to_numpy(),
                             columns=design.index)
            estimates = bulk.solve(design, weights, y)
            if not np.isfinite(estimates.to_numpy()).all():
                raise ValueError(f"Nonfinite coefficients for held-out donor {donor}")
            for (first, second), group in meta.groupby(["first", "second"], sort=False):
                rows.append(group.assign(
                    held_out_donor=donor, omitted_reference_donor=omitted or "",
                    reference="leave_one_training_donor_out" if omitted else "all_training_donors",
                    second_fraction=group.pair_total - group.first_fraction,
                    first_estimate=estimates.loc[group.index, first],
                    second_estimate=estimates.loc[group.index, second]))
        print(f"Completed synthetic mixtures for {donor}", flush=True)

    fits = pd.concat(rows, ignore_index=True)
    keys = ["held_out_donor", "first", "second", "pair_total", "first_fraction", "background"]
    original = fits[fits.reference == "all_training_donors"].set_index(keys).first_estimate
    perturbations = fits[fits.reference == "leave_one_training_donor_out"].copy()
    perturbations["shift"] = perturbations.first_estimate - original.reindex(
        pd.MultiIndex.from_frame(perturbations[keys])).to_numpy()
    shifts = perturbations.groupby(["held_out_donor", "omitted_reference_donor", "first",
                                    "second", "first_fraction"], as_index=False).agg(
        median_shift=("shift", "median"), min_shift=("shift", "min"), max_shift=("shift", "max"))
    summary = summarize(fits)
    OUT.mkdir(parents=True, exist_ok=True)
    fits.to_csv(OUT / "bulk_reference_titration_fits.tsv.gz", sep="\t", index=False)
    summary.to_csv(OUT / "bulk_reference_titration_summary.tsv", sep="\t", index=False)
    shifts.to_csv(OUT / "bulk_reference_donor_perturbations.tsv", sep="\t", index=False)
    panel = summary[(summary.pair_total == .05) & (summary.reference == "all_training_donors")]
    print(panel[["first", "second", "first_fraction", "n_donors", "first_bias",
                 "second_bias", "first_above_half_percent"]].to_string(index=False))


if __name__ == "__main__":
    main()
