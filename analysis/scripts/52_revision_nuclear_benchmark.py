"""Evaluate cell-type, site and donor effects from the streamed nuclear matrices."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, wilcoxon
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/major_revision/nuclear"
LOCAL = ROOT / "data/external/major_revision"
BASE = ROOT / "results/reanalysis"
KEYS = ["donor", "site", "group"]
MAIN = ["Malignant", "Endothelial", "Pericytes", "Myeloid"]
VASC = ["Endothelial", "Pericytes"]
BOOT = 20000


def load_sets():
    locked = pd.read_csv(BASE / "phase0_definition_lock/signature_definition_final.tsv", sep="\t").gene.tolist()
    # Use the published Figure 5a membership already audited in benchmark 46.
    m17 = "IGFBP4 COL18A1 SPON2 EMILIN1 LTBP3 SNED1 COL22A1 PODNL1 IGFBP6 COL1A2 COL5A1 COL6A2 COL6A3 ASPN CCN1 TGFBI THBS1".split()
    paths = {
        "core_matrisome": LOCAL / "NABA_CORE_MATRISOME.gmt",
        "associated_matrisome": LOCAL / "NABA_MATRISOME_ASSOCIATED.gmt",
        "hallmark_EMT": LOCAL / "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION.gmt",
        "hallmark_angiogenesis": LOCAL / "HALLMARK_ANGIOGENESIS.gmt",
        "Verhaak_MES": BASE / "ecm_m17_mes_benchmark/verhaak_mes.gmt",
    }
    sets = {"ECM12": locked, "ECM11_no_FN1": [g for g in locked if g != "FN1"], "M17": m17}
    for name, path in paths.items():
        source = path.read_text(encoding="utf-8").strip().split("\t")[2:]
        sets[name] = list(dict.fromkeys({"CYR61": "CCN1", "ACPP": "ACP3"}.get(g, g) for g in source))
    neftel = LOCAL / "neftel_meta_modules.tsv"
    if neftel.exists():
        modules = pd.read_csv(neftel, sep="\t")
        for col in modules:
            if col.upper().replace("_", "").replace("-", "") in {"MES1", "MES2", "MES1LIKE", "MES2LIKE", "MESLIKE1", "MESLIKE2"}:
                sets["Neftel_" + col] = modules[col].dropna().astype(str).unique().tolist()
    return sets


def group_matrices(strata, arrays, selectors, by_site=True):
    group_fields = ["donor", "site"] if by_site else ["donor"]
    tables, stacks = [], [[] for _ in arrays]
    for name, selector in selectors.items():
        part = strata.loc[selector]
        for key, frame in part.groupby(group_fields, observed=True):
            key = key if isinstance(key, tuple) else (key,)
            record = dict(zip(group_fields, key))
            record.update(group=name, n_cells=int(frame.n_cells.sum()))
            record["mean_umi"] = np.average(frame.mean_umi, weights=frame.n_cells)
            record["mean_detected_genes"] = np.average(frame.mean_detected_genes, weights=frame.n_cells)
            record["mean_detected_ecm_genes"] = np.average(frame.mean_detected_ecm_genes, weights=frame.n_cells)
            tables.append(record)
            for i, a in enumerate(arrays):
                stacks[i].append(a[frame.index].sum(axis=0))
    return pd.DataFrame(tables), [np.asarray(stack) for stack in stacks]


def pair_indices(meta, target, reference="Malignant", minimum=10):
    s = meta.loc[meta.n_cells.ge(minimum)].reset_index()
    keys = [key for key in ["donor", "site"] if key in s]
    a = s[s.group.eq(target)].set_index(keys)
    b = s[s.group.eq(reference)].set_index(keys)
    pair = a[["index", "n_cells"]].join(b[["index", "n_cells"]], lsuffix="_a", rsuffix="_b", how="inner")
    return pair.reset_index()


def donor_difference(meta, values, target, reference="Malignant", threshold=10):
    pair = pair_indices(meta, target, reference, threshold)
    delta = values[pair.index_a] - values[pair.index_b]
    frame = pd.DataFrame(delta)
    frame["donor"] = pair.donor.values
    return frame.groupby("donor", observed=True).mean(), pair, delta


def inference(delta, rng):
    delta = np.asarray(delta)
    n = len(delta)
    if n == 0:
        return {"n_donors": 0}
    info = {"n_donors": n, "n_positive": int((delta > 0).sum()), "mean_difference": float(delta.mean())}
    if n >= 5:
        boot = rng.choice(delta, (BOOT, n), replace=True).mean(axis=1)
        info.update(ci_low=float(np.quantile(boot, .025)), ci_high=float(np.quantile(boot, .975)),
                    p_wilcoxon=wilcoxon(delta).pvalue if delta.any() else 1.)
    return info


def null_sets(features, target, candidates, n_draws, rng):
    transformed = np.column_stack([rankdata(features[:, i]) / len(features)
                                   for i in range(features.shape[1])])
    distance = ((transformed[target, None, :] - transformed[None, candidates, :]) ** 2).sum(axis=2)
    nearest = candidates[np.argsort(distance, axis=1)[:, :min(40, len(candidates))]]
    selected = set()
    draws = []
    while len(draws) < n_draws:
        genes = []
        for ix in rng.permutation(len(target)):
            available = np.setdiff1d(nearest[ix], genes, assume_unique=True)
            if not len(available):
                raise ValueError("Insufficient unique matched genes")
            genes.append(int(rng.choice(available)))
        key = tuple(sorted(genes))
        if key not in selected:
            selected.add(key)
            draws.append(genes)
    return np.asarray(draws)


def primary_adjust(frame, rows):
    frame["p_adjusted"] = np.nan
    ix = frame.index[rows & frame.p_wilcoxon.notna()]
    if len(ix):
        frame.loc[ix, "p_adjusted"] = multipletests(frame.loc[ix, "p_wilcoxon"], method="holm")[1]
    return frame


def main():
    rng = np.random.default_rng(5201)
    s = pd.read_csv(OUT / "strata.tsv", sep="\t")
    f = pd.read_csv(OUT / "features.tsv", sep="\t")
    with np.load(OUT / "strata_matrices.npz") as matrices:
        raw, logsum, detected = (matrices[x] for x in ["raw", "logsum", "detected"])
        squares = matrices["log_square"][1]
    valid = f.SYMBOL.notna() & ~f.SYMBOL.duplicated(keep=False)
    g = f.loc[valid, "SYMBOL"].reset_index(drop=True)
    scoresets = load_sets()
    pool = s.compartment.isin(MAIN)
    n_pool = s.loc[pool, "n_cells"].sum()
    la = logsum[pool].sum(axis=0, dtype=np.float64)[valid]
    avg = la / n_pool
    var = np.maximum((squares[valid] - la ** 2 / n_pool) / (n_pool - 1), 0)
    sd = np.sqrt(var)
    det = detected[pool].sum(axis=0, dtype=np.float64)[valid] / n_pool
    lookup = {name: j for j, name in enumerate(g) if sd[j] > 0}
    member = {k: np.array([lookup[x] for x in v if x in lookup]) for k, v in scoresets.items()}
    coverage = pd.DataFrame([{"signature": k, "n_defined": len(v), "n_used": len(member[k]),
                              "missing": ";".join(x for x in v if x not in lookup)}
                             for k, v in scoresets.items()])
    coverage.to_csv(OUT / "signature_coverage.tsv", sep="\t", index=False)
    locked = scoresets["ECM12"]
    if len(member["ECM12"]) != 12:
        raise ValueError("Incomplete locked signature")
    masks = {name: s.compartment.eq(name) for name in MAIN}
    malignant = masks["Malignant"]
    masks.update({
        "MES_strict": malignant & s.detail.eq("MES"),
        "AC_strict": malignant & s.detail.eq("AC"),
        "OPC_strict": malignant & s.detail.eq("OPC"),
        "NPC_strict": malignant & s.detail.isin(["NPC1", "NPC2"]),
    })
    tme_detail = s.compartment.isin(["Endothelial", "Pericytes", "VLMC", "Myeloid"])
    for name in sorted(s.loc[tme_detail, "detail"].unique()):
        masks["Subtype: " + name] = tme_detail & s.detail.eq(name)
    meta, (counts, sums, frequency) = group_matrices(s, (raw, logsum, detected), masks)
    denominator = meta.n_cells.to_numpy()[:, None]
    logavg = sums[:, valid] / denominator
    z = np.divide(logavg - avg, sd, out=np.zeros_like(logavg), where=sd > 0)
    # Full-transcriptome mean percent rank (singscore-style) on pseudobulk counts.
    # This is a secondary pseudobulk scoring method, not a nucleus-level UCell run.
    eligible = sd > 0
    rank = np.zeros_like(z)
    rank[:, eligible] = (rankdata(counts[:, valid][:, eligible], axis=1) - 1) / (eligible.sum() - 1)
    expression = pd.DataFrame(counts, columns=f.ENSEMBL)
    expression.index.name = "library_index"
    expression.to_csv(OUT / "site_raw_counts.tsv.gz", sep="\t")
    f.to_csv(OUT / "pseudobulk_gene_map.tsv", sep="\t", index=False)
    meta.to_csv(OUT / "site_library_metadata.tsv", sep="\t", index_label="library_index")

    stats, donor_rows, site_rows, contributions = [], [], [], []
    methods = {"mean_nuclear_z": z, "pseudobulk_rank": rank}
    for method, values in methods.items():
        for target in VASC:
            for ref in ["Malignant", "MES_strict"]:
                paired, sites, delta = donor_difference(meta, values, target, ref)
                for name, cols in member.items():
                    if len(cols) < 5:
                        continue
                    donor_score = paired.iloc[:, cols].mean(axis=1)
                    info = {"method": method, "target": target, "reference": ref,
                            "signature": name, "n_sites": len(sites)}
                    stats.append(info | inference(donor_score, rng))
                    for donor, value in donor_score.items():
                        donor_rows.append(info | {"donor": donor, "difference": value})
                    if name == "ECM12":
                        for row, val in zip(sites.itertuples(index=False), delta[:, cols].mean(axis=1)):
                            site_rows.append(info | {"donor": row.donor, "site": row.site,
                                                     "target_cells": row.n_cells_a, "reference_cells": row.n_cells_b,
                                                     "difference": val})
                if ref == "Malignant" and method == "mean_nuclear_z":
                    cols = member["ECM12"]
                    means = paired.iloc[:, cols].mean(axis=0).to_numpy()
                    for j, name in enumerate(locked):
                        for donor, value in paired.iloc[:, cols[j]].items():
                            contributions.append({"target": target, "donor": donor, "gene": name,
                                                  "gene_standardized_difference": value, "contribution": value / 12})
                    order = np.argsort(-means)
                    deletions = {f"omit_{name}": [j] for j, name in enumerate(locked)}
                    deletions.update({f"omit_top_{n}_descriptive": order[:n] for n in [2, 3]})
                    for name, removed in deletions.items():
                        retained = np.delete(cols, removed)
                        stats.append({"method": method, "target": target, "reference": ref,
                                      "signature": name, "n_sites": len(sites),
                                      "omitted": ";".join(locked[i] for i in removed)}
                                     | inference(paired.iloc[:, retained].mean(axis=1), rng))
    contrasts = pd.DataFrame(stats)
    locked_primary = contrasts.method.eq("mean_nuclear_z") & contrasts.reference.eq("Malignant") & contrasts.signature.eq("ECM12")
    primary_adjust(contrasts, locked_primary)
    benchmark = contrasts.method.eq("mean_nuclear_z") & contrasts.reference.eq("Malignant") & contrasts.signature.isin(
        [k for k in scoresets if not k.startswith("ECM")])
    ix = contrasts.index[benchmark & contrasts.p_wilcoxon.notna()]
    contrasts["p_benchmark_bh"] = np.nan
    if len(ix):
        contrasts.loc[ix, "p_benchmark_bh"] = multipletests(contrasts.loc[ix, "p_wilcoxon"], method="fdr_bh")[1]
    contrasts.to_csv(OUT / "score_contrasts.tsv", sep="\t", index=False)
    d = pd.DataFrame(donor_rows)
    d.to_csv(OUT / "paired_donor_scores.tsv", sep="\t", index=False)
    pd.DataFrame(site_rows).to_csv(OUT / "paired_site_scores.tsv", sep="\t", index=False)
    pd.DataFrame(contributions).to_csv(OUT / "gene_contributions_by_donor.tsv", sep="\t", index=False)

    loo = []
    selected = d[d.signature.isin(["ECM12", "ECM11_no_FN1"])]
    for (method, target, ref, signature), sub in selected.groupby(["method", "target", "reference", "signature"]):
        for donor in sub.donor:
            loo.append(dict(method=method, target=target, reference=ref, signature=signature, omitted=donor)
                       | inference(sub.loc[sub.donor.ne(donor), "difference"], rng))
    pd.DataFrame(loo).to_csv(OUT / "leave_one_donor_out.tsv", sep="\t", index=False)

    # Feature-matched nulls use abundance, within-nucleus variance and detection
    # estimated without a compartment contrast. The same draws are used for both endpoints.
    n_draws = 10000
    locked_idx = member["ECM12"]
    donors = {v: donor_difference(meta, z, v)[0] for v in VASC}
    matri = np.unique(np.concatenate([member["core_matrisome"], member["associated_matrisome"]]))
    candidate_all = np.flatnonzero((det >= .005) & eligible)
    features = np.column_stack([avg, sd, det])
    null_rows, null_draws, balances = [], [], []
    for label, candidate in [("detectable_transcriptome", candidate_all), ("matrisome", np.intersect1d(matri, candidate_all))]:
        candidates = np.setdiff1d(candidate, locked_idx)
        picks = null_sets(features, locked_idx, candidates, n_draws, rng)
        df = pd.DataFrame({"pool": label, "draw": np.arange(n_draws) + 1})
        df["genes"] = [";".join(names) for names in g.to_numpy()[picks]]
        scale = np.std(features[candidates], axis=0, ddof=1)
        for k, (avg_obs, avg_null, avg_sd) in enumerate(zip(features[locked_idx].mean(axis=0),
                 features[picks].mean(axis=(0, 1)), scale)):
            balances.append({"pool": label, "feature": ["mean_log_expression", "sd_log_expression", "detection"][k],
                             "mean_ECM12": avg_obs, "mean_null": avg_null, "normalized_difference": (avg_obs-avg_null)/avg_sd})
        for target, paired in donors.items():
            effects = paired.mean(axis=0).to_numpy()
            actual = effects[locked_idx].mean()
            null = effects[picks].mean(axis=1)
            df[target] = null
            null_rows.append({"pool": label, "target": target, "candidate_genes": len(candidates),
                              "permutations": n_draws, "observed": actual, "null_median": np.median(null),
                              "null_ci_low": np.quantile(null,.025), "null_ci_high": np.quantile(null,.975),
                              "empirical_p_upper": (1 + np.sum(null >= actual)) / (n_draws + 1),
                              "percentile": 100 * (np.sum(null < actual) + .5 * np.sum(null == actual)) / n_draws})
        null_draws.append(df)
    result = pd.DataFrame(null_rows)
    result["empirical_p_holm"] = multipletests(result.empirical_p_upper, method="holm")[1]
    result.to_csv(OUT / "random_signature_benchmark.tsv", sep="\t", index=False)
    pd.concat(null_draws).to_csv(OUT / "random_signature_draws.tsv.gz", sep="\t", index=False)
    pd.DataFrame(balances).to_csv(OUT / "random_signature_match_balance.tsv", sep="\t", index=False)

    gene_tables = []
    for j, gene in enumerate(locked):
        k = np.flatnonzero(valid)[locked_idx[j]]
        tbl = meta.copy()
        tbl["gene"] = gene
        tbl["mean_nuclear_logCP10K"] = sums[:, k] / tbl.n_cells
        tbl["fraction_detected"] = frequency[:, k] / tbl.n_cells
        tbl["raw_pseudobulk_count"] = counts[:, k]
        tbl["pseudobulk_CPM"] = counts[:, k] / counts.sum(axis=1) * 1e6
        gene_tables.append(tbl)
    pd.concat(gene_tables).to_csv(OUT / "signature_gene_site_expression.tsv.gz", sep="\t", index=False)
    compartment = meta[meta.n_cells.ge(10)].copy()
    for k, cols in member.items():
        compartment[k] = z[compartment.index][:, cols].mean(axis=1)
    compartment.to_csv(OUT / "state_and_subtype_scores.tsv", sep="\t", index=False)
    qc_rows = []
    for target in VASC:
        for metric in ["mean_umi", "mean_detected_genes", "mean_detected_ecm_genes"]:
            diffs, sites, _ = donor_difference(meta, meta[[metric]].to_numpy(), target)
            qc_rows.append({"target": target, "metric": metric, "n_sites": len(sites)}
                           | inference(diffs.iloc[:, 0], rng))
    pd.DataFrame(qc_rows).to_csv(OUT / "site_paired_technical_qc.tsv", sep="\t", index=False)
    (OUT / "nuclear_benchmark_methods.json").write_text(json.dumps({
        "n_bootstrap": BOOT, "minimum_nuclei_each_side": 10, "weighting": "equal sites within equally weighted donors",
        "mixed_reference": "exact published neftel MES label only",
        "null": "unique sets sampled without replacement within each set from 40 nearest eligible records by ranks of mean, SD and detection",
        "null_test": "upper-tail +1 correction, four Holm-adjusted pool-contrast tests",
    }, indent=2), encoding="utf-8")
    print(contrasts[locked_primary].to_string(index=False))
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
