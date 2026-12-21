"""Marker-based cell-state attribution for GSE131928 processed matrices.

This is an attribution analysis, not a formal cell-type deconvolution. It uses
prespecified marker panels to test whether the ECM/MMP2 signature is enriched
in tumor-like, macrophage/microglial, endothelial, astrocytic, neuronal, or
oligodendrocyte-like cells.
"""

from __future__ import annotations

from pathlib import Path
import gzip
import json

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "external" / "GSE131928"
OUT = ROOT / "results" / "reanalysis" / "gse131928_cell_state"
OUT.mkdir(parents=True, exist_ok=True)

SIGNATURE = ["MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1"]
MARKERS = {
    "tumor_like_mesenchymal": ["SOX2", "EGFR", "OLIG2", "GFAP", "VIM", "NES", "PDGFRA", "CHI3L1", "CD44"],
    "macrophage_microglia": ["PTPRC", "AIF1", "CD68", "C1QA", "C1QB", "CSF1R", "TYROBP", "LST1"],
    "endothelial": ["KDR", "EMCN", "PECAM1", "VWF", "CLDN5", "RAMP2", "ENG"],
    "astrocyte": ["AQP4", "SLC1A3", "ALDH1L1", "GJA1", "SOX9"],
    "neuron": ["RBFOX3", "SNAP25", "SYT1", "MAP2", "NEFL"],
    "oligodendrocyte": ["MOG", "MBP", "PLP1", "MAG", "MOBP"],
}
SELECTED = sorted(set(SIGNATURE).union(*(set(v) for v in MARKERS.values())))


def read_selected(path: Path) -> tuple[list[str], dict[str, np.ndarray]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        cells = header[1:]
        selected = {}
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            gene = fields[0].upper()
            if gene not in SELECTED:
                continue
            values = pd.to_numeric(pd.Series(fields[1:]), errors="coerce").to_numpy(dtype=float)
            if gene in selected:
                selected[gene] = np.nanmean(np.vstack([selected[gene], values]), axis=0)
            else:
                selected[gene] = values
    missing = sorted(set(SELECTED) - set(selected))
    if missing:
        print(f"Warning: missing markers in {path.name}: {missing}")
    return cells, selected


def score(cells: list[str], values: dict[str, np.ndarray], dataset: str) -> pd.DataFrame:
    present = sorted(values)
    log_expr = pd.DataFrame({gene: np.log2(np.clip(values[gene], 0, None) + 1.0) for gene in present}, index=cells)
    z = log_expr.sub(log_expr.mean(axis=0), axis=1).div(log_expr.std(axis=0, ddof=1), axis=1)
    out = pd.DataFrame(index=cells)
    out["dataset"] = dataset
    out["patient"] = [c.split("-")[0].split("_")[0] for c in cells]
    for gene in SIGNATURE:
        out[f"gene_{gene}"] = log_expr[gene] if gene in log_expr else np.nan
    available_sig = [g for g in SIGNATURE if g in z]
    out["ecm_signature_score"] = z[available_sig].mean(axis=1)
    for state, genes in MARKERS.items():
        available = [g for g in genes if g in z]
        out[f"state_{state}_score"] = z[available].mean(axis=1) if available else np.nan
    state_cols = [f"state_{s}_score" for s in MARKERS]
    out["dominant_marker_state"] = out[state_cols].idxmax(axis=1).str.replace("state_", "", regex=False).str.replace("_score", "", regex=False)
    out.index.name = "cell_id"
    return out.reset_index()


def main() -> None:
    files = {
        "Smartseq2": DATA / "GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz",
        "10X": DATA / "GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz",
    }
    all_cells = []
    provenance = {"signature_genes": SIGNATURE, "marker_panels": MARKERS, "files": {}}
    for dataset, path in files.items():
        if not path.exists():
            raise FileNotFoundError(path)
        cells, values = read_selected(path)
        dat = score(cells, values, dataset)
        dat.to_csv(OUT / f"{dataset.lower()}_cell_scores.tsv", sep="\t", index=False)
        all_cells.append(dat)
        provenance["files"][dataset] = {"path": str(path), "bytes": path.stat().st_size}

    combined = pd.concat(all_cells, ignore_index=True)
    combined.to_csv(OUT / "combined_cell_scores.tsv", sep="\t", index=False)
    state_cols = [f"state_{s}_score" for s in MARKERS]
    summary = combined.groupby(["dataset", "dominant_marker_state"], dropna=False).agg(
        cells=("cell_id", "size"),
        mean_ecm_signature=("ecm_signature_score", "mean"),
        median_ecm_signature=("ecm_signature_score", "median"),
    ).reset_index()
    summary.to_csv(OUT / "cell_state_summary.tsv", sep="\t", index=False)
    patient_summary = combined.groupby(["dataset", "patient"], dropna=False).agg(
        cells=("cell_id", "size"),
        mean_ecm_signature=("ecm_signature_score", "mean"),
        median_ecm_signature=("ecm_signature_score", "median"),
        mean_tumor_like=("state_tumor_like_mesenchymal_score", "mean"),
        mean_macrophage=("state_macrophage_microglia_score", "mean"),
        mean_endothelial=("state_endothelial_score", "mean"),
    ).reset_index()
    patient_summary.to_csv(OUT / "patient_state_summary.tsv", sep="\t", index=False)
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))
    print(f"Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
