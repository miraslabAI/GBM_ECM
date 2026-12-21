"""Stream GBM-Space counts into disjoint donor/site/cell strata for revision."""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data/single_cell/gbm_space/GBM_space_snRNA.h5ad"
OUT = ROOT / "results/major_revision/nuclear"
LOCK = ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv"


def classify(obs):
    coarse = obs.annotation_coarse.astype(str)
    fine = obs.annotation_granular.astype(str)
    malignant = obs.cell_status.eq("Malignant")
    broad = coarse.copy()
    broad[malignant] = "Malignant"
    vascular = obs.cell_status.eq("TME") & coarse.eq("Vascular-associated")
    broad[vascular & fine.str.startswith("Endothelial (")] = "Endothelial"
    broad[vascular & fine.str.startswith("Pericytes ")] = "Pericytes"
    broad[vascular & fine.eq("VLMC")] = "VLMC"
    # The release's exact pure-state MES label is used for the strict comparison.
    detail = fine.copy()
    detail[malignant] = obs.loc[malignant, "neftel"].astype(str)
    return pd.DataFrame({"donor": obs.donor_id.astype(str), "site": obs.site_id.astype(str),
                         "compartment": broad, "detail": detail}, index=obs.index)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    genes = pd.read_csv(LOCK, sep="\t").gene.tolist()
    atlas = ad.read_h5ad(SOURCE, backed="r")
    try:
        strata = classify(atlas.obs)
        if not strata.index.is_unique or strata[["donor", "site"]].isin(["nan", "", "None"]).any().any():
            raise ValueError("Invalid sample or site identifiers")
        grouped = strata.groupby(list(strata.columns), sort=True, observed=True)
        meta = grouped.size().rename("n_cells").reset_index()
        idx = grouped.ngroup().to_numpy()
        shape = len(meta), atlas.n_vars
        raw = np.zeros(shape, dtype=np.int64)
        logsum = np.zeros(shape, dtype=np.float32)
        detected = np.zeros(shape, dtype=np.int32)
        log_square = np.zeros((2, atlas.n_vars), dtype=np.float64)
        selected_n = np.zeros(2, dtype=np.int64)
        qc = np.zeros((len(meta), 4), dtype=np.float64)
        features = atlas.var[["ENSEMBL", "SYMBOL"]].reset_index(drop=True)
        focus = np.array([features.index[features.SYMBOL.eq(gene)].item() for gene in genes])
        legacy = strata.compartment.isin(["Malignant", "Myeloid", "Endothelial", "Pericytes"]).to_numpy()
        pcs = atlas.obsm["X_umap"]
        umap = []
        matrix = atlas.X
        for start in range(0, atlas.n_obs, 4096):
            stop = min(start + 4096, atlas.n_obs)
            block = matrix[start:stop]
            if not sparse.isspmatrix_csr(block):
                raise ValueError("Expected the published sparse CSR matrix")
            data = block.data
            if not np.isfinite(data).all() or (data < 0).any() or (data != np.floor(data)).any():
                raise ValueError(f"Noninteger or negative raw counts at rows {start}:{stop}")
            block.eliminate_zeros()
            rows = idx[start:stop]
            ids, inv = np.unique(rows, return_inverse=True)
            depth = np.asarray(block.sum(axis=1)).ravel()
            if (depth <= 0).any():
                raise ValueError("Zero-count nuclei in atlas")
            counters = sparse.csr_matrix((np.ones(len(rows), dtype=np.int32),
                                         (inv, np.arange(len(rows)))), shape=(len(ids), len(rows)))
            raw[ids] += (counters @ block.astype(np.int64)).toarray()
            binary = block.copy()
            binary.data = np.ones(block.nnz, dtype=np.int32)
            detected[ids] += (counters @ binary).toarray()
            scaled = block.astype(np.float32)
            scaled.data = np.log2(1 + scaled.data * np.repeat((10000 / depth).astype(np.float32),
                                                              np.diff(scaled.indptr)))
            logsum[ids] += (counters @ scaled).toarray()
            square = scaled.copy()
            square.data **= 2
            use = legacy[start:stop]
            log_square[0] += np.asarray(square.sum(axis=0, dtype=np.float64)).ravel()
            log_square[1] += np.asarray(square[use].sum(axis=0, dtype=np.float64)).ravel()
            selected_n += [len(rows), use.sum()]
            measured = np.column_stack([depth, np.diff(block.indptr),
                                        np.asarray(binary[:, focus].sum(axis=1)).ravel(),
                                        np.log1p(depth)])
            qc[ids] += counters @ measured
            # Sample the UMAP deterministically, retaining all vascular nuclei.
            subset = np.arange(start, stop)
            take = (subset % 17 == 0) | strata.compartment.iloc[start:stop].isin(
                ["Endothelial", "Pericytes", "VLMC"]).to_numpy()
            umap.append(np.column_stack([subset[take], pcs[start:stop][take], rows[take],
                                         scaled[:, focus][take].toarray()]))
            if start % (40 * 4096) == 0:
                print(f"Processed {stop:,} / {atlas.n_obs:,} nuclei", flush=True)
    finally:
        atlas.file.close()
    if int(meta.n_cells.sum()) != int(selected_n[0]) or not np.allclose(raw.sum(axis=1), qc[:, 0]):
        raise ValueError("Totals changed during sparse aggregation")
    for i, name in enumerate(["mean_umi", "mean_detected_genes", "mean_detected_ecm_genes", "mean_log1p_umi"]):
        meta[name] = qc[:, i] / meta.n_cells
    meta["stratum_id"] = [f"G{x:04d}" for x in range(len(meta))]
    meta.to_csv(OUT / "strata.tsv", sep="\t", index=False)
    features.to_csv(OUT / "features.tsv", sep="\t", index=False)
    np.savez_compressed(OUT / "strata_matrices.npz", raw=raw, logsum=logsum, detected=detected,
                        log_square=log_square, selected_n=selected_n)
    umap = pd.DataFrame(np.concatenate(umap), columns=["row", "UMAP1", "UMAP2", "stratum", *genes])
    umap["stratum"] = umap.stratum.astype(int)
    umap.to_csv(OUT / "umap_sample.tsv.gz", sep="\t", index=False)
    (OUT / "aggregation.json").write_text(json.dumps({
        "source": str(SOURCE.relative_to(ROOT)), "n_nuclei": int(selected_n[0]),
        "legacy_score_pool": int(selected_n[1]), "strata": len(meta), "features": len(features),
        "count_conservation": True, "transform": "log2(1 + 10000 * count / total count)",
        "strict_MES_label": "Malignant and neftel == MES",
    }, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
