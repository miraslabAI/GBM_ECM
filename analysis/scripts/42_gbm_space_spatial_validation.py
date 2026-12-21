"""Test Ivy GAP contrasts in independently annotated GBM-Space Visium sections."""

import json
import re
import warnings
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/spatial/gbm_space"
OUT = ROOT / "results/reanalysis/gbm_space_spatial_validation"
CT = "Cellular tumor"
CONTRASTS = {
    "Microvascular proliferation": r"Microvascular proliferation",
    "Leading edge": r"Leading edge.*",
}


def section(path, genes):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Variable names are not unique.*")
        obj = ad.read_h5ad(path, backed="r")
    try:
        kind = obj.var.feature_types
        hist = kind.eq("Histopath annotation overlap").to_numpy()
        if not hist.any():
            return None
        expr = kind.eq("Gene Expression").to_numpy()
        x = obj.X[:]
        depths = np.asarray(x[:, expr].sum(axis=1)).ravel()
        annotations = pd.DataFrame(x[:, hist].toarray(), columns=obj.var_names[hist], index=obj.obs_names)
        overlap = annotations.to_numpy()
        if (not annotations.columns.is_unique or not np.isfinite(overlap).all()
                or overlap.min() < -1e-9 or overlap.max() > 1 + 1e-9):
            raise ValueError(f"Unexpected histopathology features in {path.name}")
        annotations = annotations.clip(0, 1)
        values = {}
        for gene in genes:
            cols = expr & (obj.var_names == gene)
            if cols.sum() != 1:
                raise ValueError(f"Expected one expression feature for {gene} in {path.name}")
            values[gene] = np.asarray(x[:, cols].sum(axis=1)).ravel()
        for name, pattern in {CT: CT, **CONTRASTS}.items():
            cols = [label for label in annotations if re.fullmatch(pattern, label, flags=re.I)]
            values[name] = annotations[cols].max(axis=1).to_numpy() if cols else 0.0
        keep = (depths > 0) & obj.obs.in_tissue.eq(1).to_numpy()
        frame = pd.DataFrame(values, index=obj.obs_names).loc[keep].copy()
        frame[genes] = np.log2(1 + frame[genes].div(depths[keep], axis=0) * 10000)
        frame["section"] = path.stem
        frame["tumor"] = re.match(r"AT\d+", path.stem).group(0)
        return frame
    finally:
        obj.file.close()


def main():
    pd.set_option("compute.use_numexpr", False)
    genes = pd.read_csv(ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv",
                        sep="\t").sort_values("signature_order").gene.tolist()
    if len(genes) != 12 or len(set(genes)) != 12:
        raise ValueError("Expected 12 locked genes.")
    files = sorted(DATA.glob("*.h5ad"))
    inputs = [(p, section(p, genes)) for p in files]
    spots = pd.concat([frame for _, frame in inputs if frame is not None], ignore_index=True)
    sd = spots[genes].std()
    if (sd <= 0).any():
        raise ValueError("A locked gene has no variation.")
    spots["score"] = ((spots[genes] - spots[genes].mean()) / sd).mean(axis=1)
    rows = []
    for cutoff in (.5, .25, .75):
        for (tumor, name), df in spots.groupby(["tumor", "section"]):
            for region in CONTRASTS:
                target = df[region].ge(cutoff) & df[CT].lt(cutoff)
                ref = df[CT].ge(cutoff) & df[region].lt(cutoff)
                rows.append(dict(tumor=tumor, section=name, region=region, cutoff=cutoff,
                                 n_target=int(target.sum()), n_ct=int(ref.sum()),
                                 mean_difference=df.loc[target, "score"].mean() - df.loc[ref, "score"].mean()))
    sections = pd.DataFrame(rows)
    rng = np.random.default_rng(411)
    per_tumor, summary = [], []
    for cutoff, min_spots in ((.5, 10), (.5, 5), (.5, 20), (.25, 10), (.75, 10)):
        effects = sections.loc[sections.cutoff.eq(cutoff)
                               & sections.n_target.ge(min_spots) & sections.n_ct.ge(min_spots)]
        donor = effects.groupby(["region", "tumor"]).mean_difference.agg(["mean", "size"]).reset_index()
        per_tumor.append(donor.assign(cutoff=cutoff, min_spots=min_spots))
        for region in CONTRASTS:
            delta = donor.loc[donor.region.eq(region), "mean"].to_numpy()
            result = dict(region=region, cutoff=cutoff, min_spots=min_spots, paired_tumors=len(delta),
                          mean_difference=np.nan, n_positive=0, ci_low=np.nan, ci_high=np.nan, p_wilcoxon=np.nan)
            if len(delta):
                result.update(mean_difference=delta.mean(), n_positive=int((delta > 0).sum()))
            if len(delta) >= 5:
                boot = rng.choice(delta, size=(20000, len(delta)), replace=True).mean(axis=1)
                result.update(ci_low=np.quantile(boot, .025), ci_high=np.quantile(boot, .975),
                              p_wilcoxon=wilcoxon(delta).pvalue if delta.any() else 1.0)
            summary.append(result)
    results = pd.DataFrame(summary)
    results["p_bonferroni"] = (2 * results["p_wilcoxon"]).clip(upper=1)
    donor_results = pd.concat(per_tumor, ignore_index=True)
    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{"file": p.name, "histopath_available": f is not None} for p, f in inputs]).to_csv(
        OUT / "section_inventory.tsv", sep="\t", index=False
    )
    sections.to_csv(OUT / "section_effects.tsv", sep="\t", index=False)
    donor_results.to_csv(OUT / "tumor_effects.tsv", sep="\t", index=False)
    results.to_csv(OUT / "contrast_summary.tsv", sep="\t", index=False)
    provenance = {
        "source": "https://www.gbmspace.org/",
        "archive": "spatial_data_visium.tar.gz",
        "sections_screened": len(files),
        "sections_with_histopathology": sum(frame is not None for _, frame in inputs),
        "scoring": "Log2(1 + counts per 10,000 gene-expression UMIs), gene z-scores across annotated sections, mean of 12 genes",
        "primary": "At least 50% overlap with a region and less than 50% with its comparator. At least ten spots per region per section. Equal section weight within tumor and equal tumor weight. Two nominal contrasts, Bonferroni correction.",
        "signature": genes,
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    fig, ax = plt.subplots(figsize=(6.8, 2.8), layout="constrained")
    for y, region in enumerate(CONTRASTS):
        points = donor_results.query("cutoff == .5 and min_spots == 10 and region == @region")
        ax.scatter(points["mean"], np.full(len(points), y), s=36, color="#216E79", alpha=.7)
    ax.set_yticks(range(len(CONTRASTS)), list(CONTRASTS))
    ax.set_ylim(-.55, 1.55)
    ax.invert_yaxis()
    ax.axvline(0, color=".5", ls="--")
    ax.set_xlabel("Paired ECM score difference vs cellular tumor")
    ax.set_title("GBM-Space histopathology contrasts", loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    for suffix in ("pdf", "png"):
        fig.savefig(OUT / f"gbm_space_spatial_contrasts.{suffix}", dpi=300)
    plt.close(fig)
    print(json.dumps(provenance, indent=2))
    print(results.to_string(index=False))


if __name__ == "__main__":
    main()
