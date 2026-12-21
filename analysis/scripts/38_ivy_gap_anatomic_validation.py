"""Score the locked ECM signature in the Ivy GAP anatomical RNA-seq cohort."""

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon


ROOT = Path(__file__).resolve().parents[2]
SOURCE = "https://glioblastoma.alleninstitute.org/static/download"
REGIONS = {
    "LE": "Leading edge",
    "IT": "Infiltrating tumor",
    "CT": "Cellular tumor",
    "CTmvp": "Microvascular proliferation",
    "CTpan": "Pseudopalisading cells",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data/spatial/ivy_gap")
    parser.add_argument("--output", type=Path, default=ROOT / "results/reanalysis/ivy_gap_anatomic_validation")
    args = parser.parse_args()
    archive = args.input / "gene_expression_matrix_2014-11-25.zip"
    metadata = args.input / "rna_seq_samples_details.csv"
    signature = pd.read_csv(
        ROOT / "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv",
        sep="\t",
    ).sort_values("signature_order")["gene"].tolist()
    if len(signature) != 12 or len(set(signature)) != 12:
        raise ValueError("Expected 12 unique genes in the locked signature.")

    with ZipFile(archive) as bundle:
        genes = pd.read_csv(bundle.open("rows-genes.csv"), dtype={"gene_id": str})
        matrix = pd.read_csv(bundle.open("fpkm_table.csv"), index_col=0)
    matrix.index = matrix.index.astype(str)
    if not matrix.index.is_unique or not matrix.columns.is_unique:
        raise ValueError("Ivy GAP matrix identifiers must be unique.")
    samples = pd.read_csv(metadata, dtype={"sample_id": str, "donor_id": str})
    samples = samples.loc[samples.study_name.eq("Anatomic Structures RNA Seq")].copy()
    if samples.empty or samples.sample_id.duplicated().any():
        raise ValueError("Expected one metadata row per anatomical RNA-seq sample.")
    if set(samples.structure_parent_acronym) != set(REGIONS) or samples.donor_id.isna().any():
        raise ValueError("Unexpected region codes or missing donor identifiers.")
    selected = genes.loc[genes.gene_symbol.isin(signature)]
    if selected.gene_symbol.duplicated().any() or set(selected.gene_symbol) != set(signature):
        raise ValueError("Each locked gene must map to exactly one Ivy GAP gene ID.")
    expression = matrix.loc[selected.gene_id, samples.sample_id].T
    expression.columns = selected.gene_symbol
    expression = expression[signature]
    if not np.isfinite(expression.to_numpy()).all() or (expression < 0).any().any():
        raise ValueError("Invalid normalized FPKM values.")
    logged = np.log2(1 + expression)
    sd = logged.std(ddof=1)
    if (sd <= 0).any():
        raise ValueError("A locked gene has no variation.")
    z = (logged - logged.mean()) / sd
    samples = samples.set_index("sample_id")
    samples["ecm_score"] = z.mean(axis=1)
    sample_scores = samples[["donor_id", "structure_parent_acronym", "ecm_score"]].join(z.add_prefix("z_"))
    donor_region = sample_scores.groupby(["donor_id", "structure_parent_acronym"]).agg(
        ecm_score=("ecm_score", "mean"), n_samples=("ecm_score", "size")
    )
    wide = donor_region.ecm_score.unstack()

    rng = np.random.default_rng(1907)
    rows = []
    for region in REGIONS:
        if region == "CT":
            continue
        delta = (wide[region] - wide["CT"]).dropna().to_numpy()
        if not len(delta):
            raise ValueError(f"No paired donors for {region} vs CT.")
        bootstrap = rng.choice(delta, size=(20000, len(delta)), replace=True).mean(axis=1)
        p = wilcoxon(delta, method="auto").pvalue if np.any(delta) else 1.0
        rows.append(dict(region=region, reference="CT", n_paired_donors=len(delta),
                         mean_difference=delta.mean(), ci_low=np.quantile(bootstrap, .025),
                         ci_high=np.quantile(bootstrap, .975), p_wilcoxon=p))
    effects = pd.DataFrame(rows)
    order = np.argsort(effects.p_wilcoxon.to_numpy())
    adjusted = np.maximum.accumulate((len(order) - np.arange(len(order))) * effects.p_wilcoxon.to_numpy()[order])
    effects.loc[order, "p_holm"] = np.minimum(adjusted, 1)
    gene_scores = sample_scores.groupby(["donor_id", "structure_parent_acronym"])[
        [f"z_{gene}" for gene in signature]
    ].mean()
    omissions = []
    for gene in signature:
        loo = gene_scores.drop(columns=f"z_{gene}").mean(axis=1).unstack()
        for region in effects.region:
            delta = (loo[region] - loo["CT"]).dropna()
            omissions.append({"omitted_gene": gene, "region": region,
                              "n_paired_donors": len(delta), "mean_difference": delta.mean()})

    args.output.mkdir(parents=True, exist_ok=True)
    sample_scores.to_csv(args.output / "sample_scores.tsv", sep="\t")
    donor_region.to_csv(args.output / "donor_region_scores.tsv", sep="\t")
    effects.to_csv(args.output / "paired_region_effects.tsv", sep="\t", index=False)
    pd.DataFrame(omissions).to_csv(args.output / "leave_one_gene_out.tsv", sep="\t", index=False)
    provenance = {
        "source": SOURCE,
        "input_sha256": {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in (archive, metadata)},
        "signature": signature,
        "scoring": "Mean of gene z-scores after log2(normalized FPKM + 1) across anatomical specimens",
        "inference": "Equal donor weight after averaging replicate specimens per donor and region. Two-sided paired Wilcoxon tests versus CT, Holm correction across four contrasts. Descriptive percentile donor bootstrap intervals.",
        "n_samples": len(samples),
        "n_donors": len(wide),
    }
    (args.output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 3.7), layout="constrained", gridspec_kw={"width_ratios": [1.15, 1]})
    for _, donor in wide.iterrows():
        values = donor[list(REGIONS)].to_numpy()
        keep = np.isfinite(values)
        axes[0].plot(np.arange(len(values))[keep], values[keep], "o-", color="#397A86", alpha=.45, ms=4)
    axes[0].set_xticks(range(len(REGIONS)), list(REGIONS))
    axes[0].set_ylabel("ECM signature score")
    axes[0].set_title("A   Anatomical profiles by donor", loc="left", fontweight="bold")
    for position, record in enumerate(effects.itertuples()):
        axes[1].hlines(position, record.ci_low, record.ci_high, color="#216E79", linewidth=2)
        axes[1].plot(record.mean_difference, position, "o", color="#216E79")
    axes[1].axvline(0, color=".5", linestyle="--", linewidth=1)
    axes[1].set_yticks(range(len(effects)), [f"{REGIONS[r.region]} (n={r.n_paired_donors})" for r in effects.itertuples()])
    axes[1].invert_yaxis()
    axes[1].set_xlabel("Mean paired difference vs cellular tumor (95% CI)")
    axes[1].set_title("B   Within-donor contrasts", loc="left", fontweight="bold")
    for ax in axes:
        ax.spines[["right", "top"]].set_visible(False)
    for suffix in ("png", "pdf"):
        fig.savefig(args.output / f"ivy_gap_anatomic_panel.{suffix}", dpi=300)
    plt.close(fig)
    print(f"Ivy GAP: {len(samples)} samples from {len(wide)} donors")
    print(effects.to_string(index=False))


if __name__ == "__main__":
    main()
