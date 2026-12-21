"""Compare two loss functions for disjoint bulk RNA deconvolution and assess ECM models."""

import importlib

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import sparse
from scipy.optimize import linprog
from sklearn.model_selection import RepeatedKFold
from statsmodels.stats.outliers_influence import variance_inflation_factor

bulk = importlib.import_module("57_revision_bulk_reference")
OUT = bulk.ROOT / "results/major_revision/focused_revision"
BASE = ["MES"]
JOINT = ["MES", "vascular"]
FULL = JOINT + ["malignant", "myeloid", "glial", "vlmc"]
BOOT = 2000


def absolute_deviation(design, weights, expression):
    """Fit nonnegative coefficients by weighted least absolute deviations."""
    w = weights.loc[design.index].to_numpy()
    matrix = design.to_numpy() * w[:, None]
    column_scale = np.max(np.abs(matrix), axis=0)
    if not np.isfinite(column_scale).all() or (column_scale <= 0).any():
        raise ValueError("Invalid weighted reference column scale")
    matrix = matrix / column_scale
    n_genes, n_types = matrix.shape
    identity = sparse.eye(n_genes, format="csc")
    positive = sparse.hstack([sparse.csc_matrix(matrix), -identity])
    negative = sparse.hstack([sparse.csc_matrix(-matrix), -identity])
    constraints = sparse.vstack([positive, negative], format="csc")
    objective = np.r_[np.zeros(n_types), np.ones(n_genes)]
    result = []
    feasibility_tolerance = 1e-9
    for sample, row in zip(expression.index, expression[design.index].to_numpy()):
        target = row * w
        scale = target.max()
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError(f"{sample}: invalid sample scale for absolute-deviation fit")
        target = target / scale
        fit = linprog(objective, A_ub=constraints, b_ub=np.r_[target, -target],
                      bounds=(0, None), method="highs",
                      options={"primal_feasibility_tolerance": feasibility_tolerance,
                               "dual_feasibility_tolerance": feasibility_tolerance})
        if not fit.success:
            raise RuntimeError(f"{sample}: absolute-deviation fit failed: {fit.message}")
        scaled_coef = fit.x[:n_types]
        if not np.isfinite(scaled_coef).all() or (scaled_coef < -feasibility_tolerance).any():
            raise ValueError(f"{sample}: fitted coefficients violate nonnegativity")
        # Remove bound-level roundoff before undoing the column scaling.
        coef = np.maximum(scaled_coef, 0) / column_scale
        if coef.sum() <= 0:
            raise ValueError(f"{sample}: zero total fitted RNA contribution")
        result.append(coef / coef.sum())
    return pd.DataFrame(result, index=expression.index, columns=design.columns)


def design_matrix(frame, terms):
    return np.column_stack((np.ones(len(frame)), frame[terms].to_numpy()))


def sse(x, y):
    coefficients, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    if rank != x.shape[1]:
        return np.nan
    return np.square(y - x @ coefficients).sum()


def evaluate(frame, labels, log_expression, gene_panels):
    models, terms_out = [], []
    y = frame.ECM12_z.to_numpy()
    rng = np.random.default_rng(891)
    boot = rng.integers(0, len(frame), size=(BOOT, len(frame)))
    folds = list(RepeatedKFold(n_splits=5, n_repeats=10, random_state=891).split(frame))
    log_expression = log_expression.loc[frame.index]
    fold_scores = []
    for train, test in folds:
        training = log_expression.iloc[train]
        sd = training.std(ddof=1)
        usable = sd.index[sd.gt(0)]
        if any(len(usable.intersection(genes)) < 5 for genes in gene_panels.values()):
            raise ValueError(f"Too few variable score genes in a training fold: {labels}")
        z_genes = (log_expression[usable] - training[usable].mean()) / sd[usable]
        fold_frame = frame.assign(**{
            name: z_genes[usable.intersection(genes)].mean(axis=1)
            for name, genes in gene_panels.items()
        })
        fold_scores.append((train, test, fold_frame))
    for name, terms, reduced in [
        ("MES", BASE, None), ("MES_vascular", JOINT, BASE),
        ("MES_full_composition", FULL, JOINT),
        ("MES_nonvascular_composition", [term for term in FULL if term != "vascular"], BASE),
    ]:
        x = design_matrix(frame, terms)
        if not np.isfinite(sse(x, y)):
            raise ValueError(f"Rank-deficient design in {labels}, model {name}")
        e_test = np.zeros(10)
        null_test = np.zeros(10)
        for i, (train, test, fold_frame) in enumerate(fold_scores):
            fold_x = design_matrix(fold_frame, terms)
            fold_y = fold_frame.ECM12_z.to_numpy()
            coef = np.linalg.lstsq(fold_x[train], fold_y[train], rcond=None)[0]
            e_test[i // 5] += np.square(fold_y[test] - fold_x[test] @ coef).sum()
            null_test[i // 5] += np.square(fold_y[test] - fold_y[train].mean()).sum()
        cv_r2 = 1 - e_test / null_test
        z = frame[terms].apply(lambda col: (col - col.mean()) / col.std(ddof=1))
        z = sm.add_constant(z, has_constant="add")
        fit = sm.OLS((y - y.mean()) / y.std(ddof=1), z).fit(cov_type="HC3")
        record = dict(**labels, model=name, n=len(y), r2=fit.rsquared,
                      cv_r2=cv_r2.mean(), cv_r2_min=cv_r2.min(), cv_r2_max=cv_r2.max(),
                      cv_rmse=np.sqrt(e_test.mean() / len(y)))
        if reduced is not None:
            baseline = design_matrix(frame, reduced)
            record["incremental_r2"] = (sse(baseline, y) - sse(x, y)) / np.square(y - y.mean()).sum()
        models.append(record)
        full_error = sse(x, y)
        full_boot = np.array([sse(x[idx], y[idx]) for idx in boot])
        for i, term in enumerate(terms, start=1):
            drop = np.delete(x, i, axis=1)
            restricted = sse(drop, y)
            restricted_boot = np.array([sse(drop[idx], y[idx]) for idx in boot])
            valid = np.isfinite(full_boot) & np.isfinite(restricted_boot) & (restricted_boot > 0)
            limits = np.quantile(1 - full_boot[valid] / restricted_boot[valid], [.025, .975]) if valid.any() else [np.nan, np.nan]
            ci = fit.conf_int().loc[term]
            terms_out.append(dict(**labels, model=name, term=term, n=len(y),
                                  beta=fit.params[term], beta_low=ci.iloc[0], beta_high=ci.iloc[1],
                                  partial_r2=1 - full_error / restricted,
                                  partial_r2_low=limits[0], partial_r2_high=limits[1],
                                  valid_boot=int(valid.sum()),
                                  vif=variance_inflation_factor(z.to_numpy(), i)))
    table = pd.DataFrame(models)
    benchmarks = table.set_index("model").cv_r2
    table["cv_delta_vs_MES"] = table.cv_r2 - benchmarks["MES"]
    table["cv_delta_vascular_given_other_composition"] = np.where(
        table.model.eq("MES_full_composition"),
        table.cv_r2 - benchmarks["MES_nonvascular_composition"], np.nan)
    return table, pd.DataFrame(terms_out)


def models_frame(scores, fractions):
    values = fractions.to_numpy()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("RNA fractions must be finite and nonnegative before log-ratio calculation")
    if not np.allclose(values.sum(axis=1), 1, atol=1e-10, rtol=0):
        raise ValueError("RNA fractions must sum to one per sample")
    frame = scores[["ECM12_z", "Verhaak_MES_disjoint_z", "strict_primary_IDHwt"]].join(fractions)
    frame = frame.rename(columns={"Verhaak_MES_disjoint_z": "MES"})
    frame["vascular_RNA"] = frame.Endothelial + frame.Pericytes
    frame["glial_RNA"] = frame.Astrocytes + frame.Oligodendrocytes
    for term, column in {"vascular": "vascular_RNA", "malignant": "Malignant",
                         "myeloid": "Myeloid", "glial": "glial_RNA", "vlmc": "VLMC"}.items():
        frame[term] = np.log((frame[column] + 1e-4) / (frame.Other + 1e-4))
    return frame


def main():
    cases = bulk.input_cohorts()
    expression = bulk.matrices(cases)
    common = (bulk.OUT / "shared_rank_gene_universe.txt").read_text().splitlines()
    sets = bulk.helper.load_sets()
    locked = set().union(*(sets[name] for name in ("ECM12", "M17", "Verhaak_MES")))
    design, weights = bulk.calibrate(bulk.reference(), common, locked)
    gene_panels = {"ECM12_z": sets["ECM12"],
                   "MES": sorted((set(sets["Verhaak_MES"]) - set(sets["ECM12"])) & set(common))}
    models, terms, associations, compositions = [], [], [], []
    for cohort, matrix in expression.items():
        scores = pd.read_csv(bulk.OUT / f"{cohort}_clinical_scores_and_composition.tsv",
                             sep="\t", index_col="sample_key")
        if not scores.index.is_unique or set(scores.index) != set(matrix.index):
            raise ValueError(f"Score and expression sample mismatch in {cohort}")
        log_expression = np.log2(1 + matrix[sorted(set().union(*gene_panels.values()))])
        fractions = {
            "weighted_NNLS": bulk.solve(design, weights, matrix),
            "weighted_nonnegative_LAD": absolute_deviation(design, weights, matrix),
        }
        for method, estimate in fractions.items():
            frame = models_frame(scores, estimate)
            if frame[["ECM12_z", *FULL]].isna().any().any():
                raise ValueError(f"Incomplete matched-case inputs for {cohort}, {method}")
            compositions.append(frame.assign(cohort=cohort, method=method).rename_axis("sample_key"))
            for scope, subset in [("all_primary", frame),
                                  ("strict_primary_IDHwt", frame.loc[frame.strict_primary_IDHwt])]:
                labels = dict(cohort=cohort, scope=scope, method=method)
                for label in ["vascular_RNA", "Endothelial", "Pericytes"]:
                    associations.append(dict(**labels, component=label, n=len(subset),
                                             rho=subset[label].corr(subset.ECM12_z, method="spearman"),
                                             n_zero=int(subset[label].eq(0).sum())))
                model, term = evaluate(subset, labels, log_expression, gene_panels)
                models.append(model)
                terms.append(term)
        print(f"Completed {cohort}: {len(scores)} cases", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    pd.concat(compositions).to_csv(OUT / "bulk_composition_loss_sensitivity_samples.tsv", sep="\t")
    model_table = pd.concat(models, ignore_index=True)
    model_table.to_csv(OUT / "bulk_composition_loss_sensitivity_models.tsv", sep="\t", index=False)
    pd.concat(terms, ignore_index=True).to_csv(OUT / "bulk_composition_loss_sensitivity_terms.tsv", sep="\t", index=False)
    pd.DataFrame(associations).to_csv(OUT / "bulk_composition_loss_sensitivity_associations.tsv", sep="\t", index=False)
    design.assign(weight=weights).to_csv(OUT / "bulk_composition_loss_sensitivity_features.tsv", sep="\t")
    print(model_table.loc[model_table.model.eq("MES_vascular"),
                          ["cohort", "scope", "method", "n", "incremental_r2", "cv_delta_vs_MES"]].to_string(index=False))


if __name__ == "__main__":
    main()
