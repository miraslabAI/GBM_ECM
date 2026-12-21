"""Benchmark the locked ECM, M17, and Verhaak MES gene sets in three GBM cohorts."""

import argparse
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import chi2
from statsmodels.duration.hazard_regression import PHReg


ROOT = Path(__file__).resolve().parents[2]
PROJECT = Path(os.environ.get("GBM_ECM_EXTERNAL_ROOT", Path(__file__).resolve().parents[2]))
RESULTS = ROOT / "results/reanalysis"
OUT = RESULTS / "ecm_m17_mes_benchmark"
M17 = "IGFBP4 COL18A1 SPON2 EMILIN1 LTBP3 SNED1 COL22A1 PODNL1 IGFBP6 COL1A2 COL5A1 COL6A2 COL6A3 ASPN CCN1 TGFBI THBS1".split()
M17_SOURCE = "https://www.nature.com/articles/s42003-025-09245-8/figures/5"
MES_NAME = "VERHAAK_GLIOBLASTOMA_MESENCHYMAL"
MES_URL = ("https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp"
           "?fileType=gmt&geneSetName=" + MES_NAME)
ALIASES = {"CYR61": "CCN1", "ACPP": "ACP3"}
BASE = ["age10", "male"]
MODELS = {
    "clinical": BASE,
    "clinical_ECM": BASE + ["ECM"],
    "clinical_M17": BASE + ["M17"],
    "clinical_MES": BASE + ["MES"],
    "clinical_FN1": BASE + ["FN1"],
    "clinical_MMP2": BASE + ["MMP2"],
    "clinical_M17_MES": BASE + ["M17", "MES"],
    "clinical_M17_MES_ECM": BASE + ["M17", "MES", "ECM"],
    "clinical_M17_MES_disjoint": BASE + ["M17_disjoint", "MES_disjoint"],
    "clinical_M17_MES_disjoint_ECM": BASE + ["M17_disjoint", "MES_disjoint", "ECM"],
}


def symbol(value):
    key = str(value).strip().upper()
    return ALIASES.get(key, key)


def extract_rows(stream, samples, wanted, mapper, source):
    header = next(stream).rstrip("\r\n").split("\t")
    columns = pd.Index(header[1:])
    if not columns.is_unique:
        raise ValueError(f"Nonunique samples in {source}")
    ix = columns.get_indexer(samples)
    if (ix < 0).any():
        raise ValueError(f"{(ix < 0).sum()} clinical samples missing in {source}")
    selection = ix + 1
    rows = []
    keys = []
    for line in stream:
        key, _, _ = line.partition("\t")
        gene = mapper(key.strip('"'))
        if gene not in wanted:
            continue
        fields = line.rstrip("\r\n").split("\t")
        vals = pd.to_numeric(pd.Series([fields[i] for i in selection]), errors="coerce").to_numpy()
        keys.append(gene)
        rows.append(vals)
    if not rows:
        raise ValueError(f"No expression matches in {source}")
    return pd.DataFrame(rows, index=keys, columns=samples).groupby(level=0).mean().T


def read_clinical(path, sample_key, age_key, patient_key=None):
    frame = pd.read_csv(path, sep="\t")
    frame["age10"] = pd.to_numeric(frame[age_key], errors="coerce") / 10
    frame["male"] = frame.sex.str.strip().str.lower().map({"female": 0, "male": 1})
    frame = frame.loc[frame.os_days.gt(0) & frame.os_event.isin([0, 1])].dropna(subset=BASE)
    if patient_key is not None and frame[patient_key].duplicated().any():
        raise ValueError(f"Expected one observation per patient in {path.name}")
    return frame.set_index(sample_key, verify_integrity=True)


def zscore(frame):
    scale = frame.std()
    return (frame - frame.mean()) / scale


def fit(data, covariates):
    model = PHReg(data.os_days.to_numpy(float), data[covariates].to_numpy(float),
                  status=data.os_event.to_numpy(int), ties="efron")
    result = model.fit(disp=0)
    if not np.isfinite(result.params).all() or not np.isfinite(result.bse).all():
        raise ValueError(f"Nonfinite Cox estimates for {covariates}")
    return result


def cindex(time, event, risk):
    comparable = (time[:, None] < time[None, :]) & event[:, None].astype(bool)
    delta = risk[:, None] - risk[None, :]
    if comparable.any():
        return float(((delta > 0)[comparable] + .5 * (delta == 0)[comparable]).mean())
    return np.nan


def transfer_delta(data, baseline, expanded, rng):
    time, event = data.os_days.to_numpy(), data.os_event.to_numpy()
    before = cindex(time, event, baseline)
    after = cindex(time, event, expanded)
    diffs = []
    for _ in range(1000):
        ix = rng.integers(len(time), size=len(time))
        diffs.append(cindex(time[ix], event[ix], expanded[ix]) - cindex(time[ix], event[ix], baseline[ix]))
    low, high = np.nanquantile(diffs, [.025, .975])
    return before, after, after - before, low, high


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tcga-expression", type=Path, default=PROJECT / "data/processed/disease_signature/xena_expression_gbm_gtex_brain_tpm.tsv.gz")
    parser.add_argument("--annotation", type=Path, default=PROJECT / "data/processed/gene_annotation/gencode_v50_ensembl_to_symbol.tsv")
    parser.add_argument("--mes-gmt", type=Path, help="Optional local copy of the official Verhaak MES GMT.")
    args = parser.parse_args()
    pd.set_option("compute.use_numexpr", False)
    if args.mes_gmt:
        gmt = args.mes_gmt.read_bytes()
    else:
        with urlopen(MES_URL, timeout=25) as response:
            gmt = response.read()
    fields = gmt.decode("utf-8-sig").strip().split("\t")
    mes = list(dict.fromkeys(symbol(g) for g in fields[2:]))
    if fields[0] != MES_NAME or len(mes) < 200:
        raise ValueError("Invalid Verhaak MES GMT file.")
    ecm = pd.read_csv(RESULTS / "phase0_definition_lock/signature_definition_final.tsv",
                      sep="\t").sort_values("signature_order").gene.tolist()
    if len(set(ecm)) != 12 or len(set(M17)) != 17:
        raise ValueError("Invalid signature definitions.")
    panels = {"ECM": ecm, "M17": M17, "MES": mes, "FN1": ["FN1"], "MMP2": ["MMP2"],
              "M17_disjoint": [g for g in M17 if g not in ecm],
              "MES_disjoint": [g for g in mes if g not in ecm]}
    wanted = set(ecm + M17 + mes)
    tcga = read_clinical(RESULTS / "tcga_gbm_survival/tcga_gbm_ecm_survival_analysis_dataset.tsv",
                         "sample", "age_at_diagnosis_years", "patient_id")
    ann = pd.read_csv(args.annotation, sep="\t", usecols=["ensembl_gene_id", "gene_name"])
    ann["symbol"] = ann.gene_name.map(symbol)
    mapping = dict(zip(ann.ensembl_gene_id, ann.symbol))
    print(f"Reading TCGA expression for {len(tcga)} samples", flush=True)
    with gzip.open(args.tcga_expression, "rt", encoding="utf-8") as stream:
        expr = extract_rows(stream, tcga.index, wanted, lambda key: mapping.get(key.split(".")[0]), "TCGA")
    cohorts = {"TCGA": (tcga, expr)}
    for code in ("325", "693"):
        release = f"mRNAseq_{code}"
        clinical = read_clinical(RESULTS / "cgga_ecm_validation" /
                                 f"{release}_primary_gbm_survival_analysis_dataset.tsv",
                                 "CGGA_ID", "age_years")
        file = ROOT / "data/external/CGGA" / release / f"CGGA.{release}.RSEM-genes.20200506.txt.zip"
        print(f"Reading CGGA-{code} expression for {len(clinical)} samples", flush=True)
        with ZipFile(file) as archive:
            member, = [i for i in archive.namelist() if not i.endswith("/") and not i.startswith("__MACOSX/")]
            matrix = extract_rows(io.TextIOWrapper(archive.open(member), encoding="utf-8"),
                                  clinical.index, wanted, symbol, release)
        if (matrix < 0).any().any():
            raise ValueError(f"Unexpected negative CGGA expression in {file.name}")
        cohorts[f"CGGA-{code}"] = (clinical, np.log2(1 + matrix))

    common = set.intersection(*(set(x.columns[x.notna().all() & x.std().gt(0)]) for _, x in cohorts.values()))
    coverage, correlations, coefficients, comparisons, transfer = [], [], [], [], []
    datasets, fits = {}, {}
    for name, (clinical, expression) in cohorts.items():
        z = zscore(expression[sorted(common)])
        scores = {}
        for panel, genes in panels.items():
            present = [g for g in genes if g in common]
            coverage.append(dict(cohort=name, signature=panel, expected=len(genes), retained=len(present),
                                 missing=",".join(g for g in genes if g not in common),
                                 overlap_with_ecm=",".join(sorted(set(genes) & set(ecm)))))
            if len(present) < (len(genes) if panel in {"ECM", "M17", "M17_disjoint", "FN1", "MMP2"}
                               else .85 * len(genes)):
                raise ValueError(f"Insufficient shared gene coverage for {panel}: {len(present)}/{len(genes)}")
            scores[panel] = z[present].mean(axis=1)
        scores = zscore(pd.DataFrame(scores))
        data = clinical[["os_days", "os_event", *BASE]].join(scores)
        if data.isna().any().any() or not np.isfinite(data.to_numpy()).all():
            raise ValueError(f"Nonfinite benchmark input in {name}")
        datasets[name] = data
        rho = scores.corr(method="spearman").loc["ECM"]
        correlations.extend(dict(cohort=name, comparison=k, rho=v) for k, v in rho.items() if k != "ECM")
        fits[name] = {}
        for label, covariates in MODELS.items():
            model = fit(data, covariates)
            fits[name][label] = model
            for i, term in enumerate(covariates):
                ci = np.exp(model.conf_int()[i])
                coefficients.append(dict(cohort=name, model=label, term=term, n=len(data),
                                         events=int(data.os_event.sum()), hr=np.exp(model.params[i]),
                                         ci_low=ci[0], ci_high=ci[1], p=model.pvalues[i]))
        for suffix in ("", "_disjoint"):
            base = f"clinical_M17_MES{suffix}"
            full = f"{base}_ECM"
            lr = 2 * (fits[name][full].llf - fits[name][base].llf)
            comparisons.append(dict(cohort=name, base=base, expanded=full, n=len(data),
                                    events=int(data.os_event.sum()), likelihood_ratio=lr,
                                    p_add_ecm=chi2.sf(max(lr, 0), 1)))
    rng = np.random.default_rng(4603)
    for target in ("CGGA-325", "CGGA-693"):
        data = datasets[target]
        risks = {label: data[features].to_numpy() @ fits["TCGA"][label].params
                 for label, features in MODELS.items()}
        for label in ["clinical_ECM", "clinical_M17", "clinical_MES", "clinical_FN1", "clinical_MMP2"]:
            base, current, diff, low, high = transfer_delta(data, risks["clinical"], risks[label], rng)
            transfer.append(dict(target=target, base="clinical", expanded=label, c_base=base,
                                 c_expanded=current, delta_c=diff, ci_low=low, ci_high=high))
        for suffix in ("", "_disjoint"):
            label = f"clinical_M17_MES{suffix}"
            full = label + "_ECM"
            base, current, diff, low, high = transfer_delta(data, risks[label], risks[full], rng)
            transfer.append(dict(target=target, base=label, expanded=full, c_base=base,
                                 c_expanded=current, delta_c=diff, ci_low=low, ci_high=high))

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "verhaak_mes.gmt").write_bytes(gmt)
    for stem, records in [("gene_coverage", coverage), ("score_correlations", correlations),
                          ("cox_coefficients", coefficients), ("nested_cox_tests", comparisons),
                          ("tcga_to_cgga_concordance", transfer)]:
        pd.DataFrame(records).to_csv(OUT / f"{stem}.tsv", sep="\t", index=False)
    provenance = {
        "sources": {"M17 Figure 5a": M17_SOURCE, "MES": MES_URL, "TCGA expression": str(args.tcga_expression),
                    "TCGA annotation": str(args.annotation), "CGGA": "Published RSEM releases dated 2020-05-06"},
        "mes_gmt_sha256": hashlib.sha256(gmt).hexdigest(),
        "panels": panels,
        "score": "Per-cohort gene z scores, equal weights, then standardize each composite. Continuous M17 benchmark uses published membership, not published clustering. TCGA Xena deposited log scale, CGGA log2(1 + RSEM). Identical usable genes across cohorts.",
        "covariates": "Age per decade and sex. Common complete cases within every cohort.",
        "transport": "TCGA coefficients held fixed in CGGA. Gene and composite standardization uses unlabeled target-cohort expression, so this evaluates cohort-level transfer after unsupervised normalization. Paired target bootstrap conditions on TCGA coefficients.",
        "multiplicity": "Primary increment is clinical_M17_MES_ECM versus clinical_M17_MES. Disjoint scores and comparator-only models are sensitivity and descriptive analyses.",
    }
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    print(pd.DataFrame(comparisons).to_string(index=False))
    print(pd.DataFrame(transfer).to_string(index=False))
    print(f"Completed. Outputs written to: {OUT}")


if __name__ == "__main__":
    main()
