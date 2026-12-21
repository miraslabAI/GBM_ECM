"""Compare frozen ECM-12 with bulk signatures before and after removing overlapping genes."""

import importlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests


bulk = importlib.import_module("57_revision_bulk_reference")
OUT = bulk.OUT.parent / "bulk_comparators"
PATHWAYS = {
    "TGF_beta": "HALLMARK_TGF_BETA_SIGNALING",
    "focal_adhesion": "KEGG_FOCAL_ADHESION",
    "integrin_interactions": "REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS",
    "hypoxia": "HALLMARK_HYPOXIA",
    "PI3K_AKT_mTOR": "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
    "ECM_receptor_interaction": "KEGG_ECM_RECEPTOR_INTERACTION",
    "inflammation": "HALLMARK_INFLAMMATORY_RESPONSE",
}


def panels():
    frozen = bulk.helper.load_sets()
    genes = frozen.pop("ECM12")
    frozen.pop("ECM11_no_FN1")
    comparators = {name: ("comparator", members) for name, members in frozen.items()}
    for name, stem in PATHWAYS.items():
        lines = (bulk.SRC / f"{stem}.gmt").read_text(encoding="utf-8").strip().splitlines()
        if len(lines) != 1 or lines[0].split("\t")[0] != stem:
            raise ValueError(f"Unexpected pathway identifier in {stem}.gmt")
        members = lines[0].split("\t")[2:]
        comparators[name] = ("pathway", list(dict.fromkeys({"CYR61": "CCN1", "ACPP": "ACP3"}.get(g, g)
                                                           for g in members)))
    return genes, comparators


def panel_memberships(locked, definitions, shared):
    memberships, models = [], {"ECM12": locked}
    for name, (family, members) in definitions.items():
        observed = sorted(set(members) & shared)
        overlap = sorted(set(observed) & set(locked))
        disjoint = sorted(set(observed) - set(overlap))
        if len(disjoint) < 5:
            raise ValueError(f"Insufficient nonoverlapping coverage for {name}.")
        memberships.append(dict(panel=name, family=family, n_defined=len(members),
                                n_measured=len(observed), n_disjoint=len(disjoint),
                                overlapping_genes=";".join(overlap), disjoint_genes=";".join(disjoint)))
        models[name + "__full"] = observed
        models[name + "__disjoint"] = disjoint
    return pd.DataFrame(memberships), models


def correlations(cohort, scores, memberships):
    rows = []
    for name, family in memberships[["panel", "family"]].itertuples(index=False, name=None):
        for variant in ("full", "disjoint"):
            for metric in ("rank", "z"):
                comparator = scores[f"{name}__{variant}_{metric}"]
                ecm = scores[f"ECM12_{metric}"]
                rho, p = spearmanr(ecm, comparator)
                rows.append(dict(cohort=cohort, panel=name, family=family, variant=variant,
                                 metric=metric, n=len(ecm), spearman_rho=rho, p_nominal=p))
    return pd.DataFrame(rows)


def main():
    clinical = bulk.input_cohorts()
    expression = bulk.matrices(clinical)
    shared = set((bulk.OUT / "shared_rank_gene_universe.txt").read_text(encoding="utf-8").splitlines())
    locked, definitions = panels()
    if len(locked) != 12 or len(set(locked)) != 12 or not set(locked).issubset(shared):
        raise ValueError("The fixed ECM-12 definition or expression universe has changed.")
    memberships, models = panel_memberships(locked, definitions, shared)
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, matrix in expression.items():
        frozen = pd.read_csv(bulk.OUT / f"{name}_clinical_scores_and_composition.tsv", sep="\t",
                             index_col="sample_key")
        if not (matrix.index.equals(frozen.index) and shared.issubset(matrix.columns)):
            raise ValueError(f"Expression samples or the shared rank universe changed for {name}.")
        values, _ = bulk.score_panels(matrix, shared, models)
        for score in ("rank", "z"):
            checks = {"ECM12": "ECM12", "M17__full": "M17", "Verhaak_MES__full": "Verhaak_MES",
                      "Verhaak_MES__disjoint": "Verhaak_MES_disjoint"}
            for new, old in checks.items():
                np.testing.assert_allclose(values[f"{new}_{score}"], frozen[f"{old}_{score}"],
                                           rtol=0, atol=1e-10, err_msg=f"{name}: {old} changed")
        eligible = frozen.loc[frozen.strict_primary_IDHwt.eq(True)].dropna(
            subset=["os_days", "os_event", "age", "male", "Vascular_RNA_fraction",
                    "ECM12_rank", "M17_rank", "Verhaak_MES_rank"])
        patient_scores = values.loc[eligible.index]
        patient_scores.to_csv(OUT / f"{name}_scores.tsv", sep="\t", index_label="sample_key")
        rows.append(correlations(name, patient_scores, memberships))
        print(f"{name}: {len(eligible)} common-case patients and {len(memberships)} paired panels", flush=True)
    metrics = pd.concat(rows, ignore_index=True)
    primary = metrics.variant.eq("disjoint") & metrics.metric.eq("rank")
    for indices in metrics.loc[primary].groupby("family").groups.values():
        metrics.loc[indices, "p_BH_primary"] = multipletests(metrics.loc[indices, "p_nominal"],
                                                           method="fdr_bh")[1]
    metrics.to_csv(OUT / "bulk_score_correlations.tsv", sep="\t", index=False)
    memberships.to_csv(OUT / "bulk_comparator_membership.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
