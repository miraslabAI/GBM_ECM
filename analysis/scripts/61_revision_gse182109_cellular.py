"""Independent, within-specimen ECM-12 contrasts using GSE182109 author annotations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import gzip
import importlib
from pathlib import Path
import re
import shutil
import tarfile

import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from scipy.io import mmread
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
from urllib3.util.retry import Retry


helper = importlib.import_module("52_revision_nuclear_benchmark")
SOURCE = helper.LOCAL / "GSE182109_author_cell_metadata.tsv"
DATA = helper.LOCAL / "GSE182109_matrices"
OUT = helper.ROOT / "results/major_revision/independent_cellular"
ARMS = ("Endo", "Pericytes")
GROUPS = (*ARMS, "Glioma")
SUFFIXES = ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
MIN_CELLS = 10


def select_pairs(cells):
    cnv = np.where(cells.Assignment.eq("Glioma"), "aneuploid", "diploid")
    pairs = []
    for panel, subset in (("author", cells), ("CNV_concordant", cells.loc[cells.CopyKatPrediction.eq(cnv)])):
        tally = subset.groupby(["Patient", "GSMID", "Assignment"]).size().unstack(fill_value=0)
        tally = tally.reindex(columns=GROUPS, fill_value=0)
        for arm in ARMS:
            eligible = tally.loc[tally[[arm, "Glioma"]].ge(MIN_CELLS).all(axis=1)]
            pairs.append(eligible.reset_index().assign(panel=panel, target=arm))
    return pd.concat(pairs, ignore_index=True)


def matrix_files(gsm, download):
    folder = DATA / gsm
    local = [[*folder.glob(gsm + "_*" + suffix)] for suffix in SUFFIXES]
    if all(len(paths) == 1 for paths in local):
        return [paths[0] for paths in local]
    if not download:
        raise FileNotFoundError(f"Expected one 10X triplet in {folder}. Pass --download to fetch missing files.")
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/"
    with requests.Session() as session:
        retry = Retry(total=4, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))
        session.mount("https://", HTTPAdapter(max_retries=retry))
        return fetch_triplet(session, folder, url, gsm)


def fetch_triplet(session, folder, url, gsm):
    listing = session.get(url, timeout=30)
    listing.raise_for_status()
    files = re.findall(r'href="(' + gsm + r'_[A-Za-z0-9_.-]+)"', listing.text)
    folder.mkdir(parents=True, exist_ok=True)
    result = []
    for suffix in SUFFIXES:
        matches = [name for name in files if name.endswith(suffix)]
        if len(matches) != 1:
            raise ValueError(f"Expected one {suffix} for {gsm}, found {matches}.")
        dest = folder / matches[0]
        if not dest.is_file():
            partial = dest.with_suffix(".part")
            with session.get(url + dest.name, stream=True, timeout=(20, 90)) as response:
                response.raise_for_status()
                with partial.open("wb") as target:
                    shutil.copyfileobj(response.raw, target)
                if "Content-Length" in response.headers and partial.stat().st_size != int(response.headers["Content-Length"]):
                    raise IOError(f"Incomplete download for {dest.name}")
            partial.replace(dest)
        result.append(dest)
    return result


def archive_triplets(archive, gsm_ids):
    index = {gsm: {suffix: [] for suffix in SUFFIXES} for gsm in gsm_ids}
    for member in archive:
        if not member.isfile():
            continue
        name = Path(member.name).name
        gsm = name.partition("_")[0]
        if gsm in index:
            for suffix in SUFFIXES:
                if name.endswith(suffix):
                    index[gsm][suffix].append(member)
    triplets = {}
    for gsm, members_by_suffix in index.items():
        triplets[gsm] = []
        for suffix, matches in members_by_suffix.items():
            if len(matches) != 1:
                raise ValueError(f"Expected one {suffix} for {gsm} in the archive, found {len(matches)}.")
            triplets[gsm].append(matches[0])
    return triplets


@contextmanager
def open_counts_file(source, archive):
    if archive is None:
        with gzip.open(source, "rb") as stream:
            yield stream
    else:
        with archive.extractfile(source) as compressed, gzip.GzipFile(fileobj=compressed) as stream:
            yield stream


def score_sample(paths, anno, genes, archive=None):
    bp, fp, mp = paths
    with open_counts_file(bp, archive) as stream:
        barcodes = pd.read_csv(stream, sep="\t", header=None, dtype=str)[0]
    with open_counts_file(fp, archive) as stream:
        features = pd.read_csv(stream, sep="\t", header=None, dtype=str)
    if not barcodes.is_unique or not anno.barcode.is_unique:
        raise ValueError(f"Non-unique barcodes in {mp.name}")
    selected = pd.Index(barcodes).get_indexer(anno.barcode)
    if (selected < 0).any():
        raise ValueError(f"Unmatched author barcodes in {mp.name}")
    symbol = features[1]
    gene_expression = features[2].eq("Gene Expression") if 2 in features else pd.Series(True, index=features.index)
    with open_counts_file(mp, archive) as stream:
        raw = mmread(stream).tocsc()
    if raw.shape != (len(features), len(barcodes)):
        raise ValueError(f"Unexpected count matrix dimensions in {mp.name}")
    raw = raw[:, selected].tocsr()
    libraries = np.asarray(raw[gene_expression.to_numpy(), :].sum(axis=0)).ravel()
    if (libraries <= 0).any():
        raise ValueError(f"Empty count library in {mp.name}")
    values = []
    for gene in genes:
        rows = (gene_expression & symbol.eq(gene)).to_numpy()
        if not rows.any():
            raise ValueError(f"Missing signature gene {gene} in {mp.name}")
        values.append(np.asarray(raw[rows, :].sum(axis=0)).ravel())
    log_cpm = np.log2(1 + 10_000 * np.column_stack(values) / libraries[:, None])
    return pd.DataFrame(log_cpm, index=anno.index, columns=genes)


def analyze(cells, pairs, expression, locked):
    # Standardize on author-labelled target and reference cells, once per gene.
    sd = expression.std()
    if sd.le(0).any():
        raise ValueError("A signature gene has zero variance in this cohort.")
    z = (expression - expression.mean()) / sd
    annot = cells.join(z.assign(ECM12=z[locked].mean(axis=1),
                               ECM11_no_FN1=z[[g for g in locked if g != "FN1"]].mean(axis=1)))
    eligible = annot.dropna(subset=["ECM12"])
    cnv = np.where(eligible.Assignment.eq("Glioma"), "aneuploid", "diploid")
    scores = [*locked, "ECM12", "ECM11_no_FN1"]
    contrasts = []
    for panel, subset in (("author", eligible), ("CNV_concordant", eligible.loc[eligible.CopyKatPrediction.eq(cnv)])):
        means = subset.groupby(["Patient", "GSMID", "Assignment"])[scores].mean().unstack("Assignment")
        for arm in ARMS:
            ids = pairs.loc[pairs.panel.eq(panel) & pairs.target.eq(arm), ["Patient", "GSMID"]]
            index = pd.MultiIndex.from_frame(ids)
            paired = means.loc[index].xs(arm, axis=1, level=1) - means.loc[index].xs("Glioma", axis=1, level=1)
            contrasts.append(paired.reset_index().assign(panel=panel, target=arm))
    site = pd.concat(contrasts, ignore_index=True)
    donor = site.groupby(["panel", "target", "Patient"], as_index=False)[scores].mean()
    summary = []
    rng = np.random.default_rng(6101)
    for (panel, target), group in donor.groupby(["panel", "target"]):
        for metric in ("ECM12", "ECM11_no_FN1"):
            v = group[metric].to_numpy()
            boot = rng.choice(v, size=(20_000, len(v)), replace=True).mean(axis=1)
            low, high = np.quantile(boot, [0.025, 0.975])
            summary.append(dict(panel=panel, target=target, score=metric, n_donors=len(v),
                                n_positive=(v > 0).sum(), mean_difference=v.mean(), ci_low=low, ci_high=high,
                                p_wilcoxon=wilcoxon(v).pvalue if np.any(v != 0) else 1.0))
    summary = pd.DataFrame(summary)
    primary = summary.panel.eq("author") & summary.score.eq("ECM12")
    summary.loc[primary, "p_holm_primary"] = multipletests(summary.loc[primary, "p_wilcoxon"], method="holm")[1]
    return site, donor, summary


def score_specimens(triplets, cells, locked, archive=None):
    blocks = []
    for i, (gsm, triplet) in enumerate(triplets.items(), start=1):
        subset = cells.loc[cells.GSMID.eq(gsm)]
        blocks.append(score_sample(triplet, subset, locked, archive))
        print(f"Scored {gsm} ({i}/{len(triplets)})", flush=True)
    return pd.concat(blocks, verify_integrity=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--metadata-only", action="store_true")
    group.add_argument("--download", action="store_true", help="Download only the selected GEO specimen matrices.")
    group.add_argument("--archive", type=Path, help="Read selected 10X matrices directly from a local GEO tar.")
    args = parser.parse_args()
    cells = pd.read_csv(SOURCE, sep="\t", index_col=0, low_memory=False)
    if not cells.index.is_unique:
        raise ValueError("Author cell IDs are not unique.")
    cells = cells.loc[cells.Type.eq("GBM") & cells.Grade.astype(str).eq("IV") & cells.Assignment.isin(GROUPS)].copy()
    pairs = select_pairs(cells)
    OUT.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(OUT / "gse182109_eligible_pairs.tsv", sep="\t", index=False)
    print(pairs.groupby(["panel", "target"]).agg(specimens=("GSMID", "size"), donors=("Patient", "nunique")))
    if args.metadata_only:
        return
    gsm_ids = sorted(pairs.GSMID.unique())
    locked = helper.load_sets()["ECM12"]
    if len(set(locked)) != 12 or "FN1" not in locked:
        raise ValueError("Unexpected ECM-12 definition.")
    if args.archive is not None:
        with tarfile.open(args.archive, "r:") as archive:
            triplets = archive_triplets(archive, gsm_ids)
            print(f"Reading {len(triplets)} specimens from {args.archive}", flush=True)
            expression = score_specimens(triplets, cells, locked, archive)
    else:
        with ThreadPoolExecutor(max_workers=4) as pool:
            files = list(pool.map(lambda gsm: matrix_files(gsm, args.download), gsm_ids))
        expression = score_specimens(dict(zip(gsm_ids, files)), cells, locked)
    site, donor, summary = analyze(cells, pairs, expression, locked)
    for name, table in (("site_effects", site), ("donor_effects", donor), ("summary", summary)):
        table.to_csv(OUT / f"gse182109_{name}.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
