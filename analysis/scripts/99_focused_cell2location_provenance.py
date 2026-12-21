"""Reconstruct feature eligibility under the published GBM-Space cell2location filter."""

import importlib

import h5py
import numpy as np
import pandas as pd

benchmark = importlib.import_module("96_focused_visium_rank_benchmark")
spatial = benchmark.spatial
OUT = benchmark.OUT
NUCLEAR = OUT.parent / "nuclear"


def main():
    features = pd.read_csv(NUCLEAR / "features.tsv", sep="	")
    unique = features.SYMBOL.notna() & ~features.SYMBOL.duplicated(keep=False)
    positions = features.loc[unique].reset_index().set_index("SYMBOL")["index"]
    sets = spatial.helper.load_sets()
    genes = list(dict.fromkeys(sets["ECM12"] + sets["M17"] + sets["Verhaak_MES"]))
    genes = [gene for gene in genes if gene in positions]
    take = positions.loc[genes].to_numpy()
    strata = pd.read_csv(NUCLEAR / "strata.tsv", sep="	")
    with np.load(NUCLEAR / "strata_matrices.npz") as archive:
        counts = archive["raw"][:, take].copy()
        detected = archive["detected"][:, take].copy()
    rows = []
    for donor, group in strata.groupby("donor"):
        measured = set()
        for path in spatial.ATLAS.glob(f"{donor}-*.h5ad"):
            with h5py.File(path) as handle:
                var = spatial.ad.io.read_elem(handle["var"])
            measured.update(var.index[var.feature_types.eq("Gene Expression")])
        n_nuclei = int(group.n_cells.sum())
        for j, gene in enumerate(genes):
            n_detected = int(detected[group.index, j].sum())
            total = int(counts[group.index, j].sum())
            nonzero_mean = total / n_detected if n_detected else 0
            passes = n_detected > n_nuclei * .5 or (n_detected > 100 and nonzero_mean > 1.1)
            rows.append(dict(donor=donor, gene=gene, n_nuclei=n_nuclei, n_detected=n_detected,
                             nonzero_mean=nonzero_mean, passes_published_filter=passes,
                             measured_in_deposited_visium=gene in measured,
                             reconstructed_candidate=passes and gene in measured,
                             ECM12=gene in sets["ECM12"], M17=gene in sets["M17"],
                             Verhaak_MES=gene in sets["Verhaak_MES"]))
    data = pd.DataFrame(rows)
    data.to_csv(OUT / "visium_cell2location_reconstructed_feature_inclusion.tsv", sep="	", index=False)
    print(data[data.ECM12].groupby("gene").reconstructed_candidate.agg(["sum", "count"]))


if __name__ == "__main__":
    main()
