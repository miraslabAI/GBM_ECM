"""Benchmark the spatial score and use deposited GBM-Space abundance estimates."""
import importlib
import json
from pathlib import Path
import re
import warnings
from zipfile import ZipFile

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests

helper = importlib.import_module("52_revision_nuclear_benchmark")
ROOT = helper.ROOT
OUT = ROOT / "results/major_revision/spatial"
ATLAS = ROOT / "data/spatial/gbm_space"
IVY = ROOT / "data/spatial/ivy_gap"
REGIONS = {
    "CT": r"Cellular tumor", "MVP": r"Microvascular proliferation",
    "LE": r"Leading edge.*", "Vessel": r"Hyperplastic blood vessels",
}


def effect_table(data, id_col, signature_columns, rng):
    result, donor = [], []
    for outcome in signature_columns:
        means = data.groupby(["donor", id_col], observed=True)[outcome].mean().unstack()
        for region in ["MVP", "LE"]:
            if region not in means or "CT" not in means:
                continue
            delta = (means[region] - means.CT).dropna()
            result.append({"score": outcome, "region": region,
                           **helper.inference(delta, rng)})
            donor += [{"score": outcome, "region": region, "donor": d, "difference": value}
                      for d, value in delta.items()]
    return pd.DataFrame(result), pd.DataFrame(donor)


def ivy(sets, rng):
    with ZipFile(IVY / "gene_expression_matrix_2014-11-25.zip") as z:
        anno = pd.read_csv(z.open("rows-genes.csv"), dtype={"gene_id": str})
        matrix = pd.read_csv(z.open("fpkm_table.csv"), index_col=0)
    matrix.index = matrix.index.astype(str)
    samples = pd.read_csv(IVY / "rna_seq_samples_details.csv", dtype={"sample_id": str, "donor_id": str})
    samples = samples[samples.study_name.eq("Anatomic Structures RNA Seq")].set_index("sample_id")
    annot = anno[anno.gene_symbol.notna() & ~anno.gene_symbol.duplicated(keep=False)]
    expression = matrix.loc[annot.gene_id, samples.index].T
    expression.columns = annot.gene_symbol
    exp = np.log2(1 + expression)
    keep = exp.std().gt(0)
    exp = exp.loc[:, keep]
    z = (exp - exp.mean()) / exp.std()
    ranks = (rankdata(exp.to_numpy(), axis=1) - 1) / (exp.shape[1] - 1)
    rank = pd.DataFrame(ranks, index=exp.index, columns=exp.columns)
    meta = samples[["donor_id","structure_parent_acronym"]].rename(
        columns={"donor_id":"donor","structure_parent_acronym":"region"})
    meta["region"] = meta.region.replace({"CTmvp":"MVP"})
    scores, coverage = {}, []
    for name, signature in sets.items():
        cols = [g for g in signature if g in z]
        coverage.append({"data":"Ivy GAP","signature":name,"present":len(cols),"defined":len(signature)})
        if len(cols) >= 5:
            scores["z_"+name] = z[cols].mean(axis=1)
            scores["rank_"+name] = rank[cols].mean(axis=1)
    for gene in sets["ECM12"]:
        scores["omit_"+gene] = z[[g for g in sets["ECM12"] if g != gene]].mean(axis=1)
    summary, donor = effect_table(meta.assign(**scores), "region", scores, rng)
    summary.to_csv(OUT/"ivy_benchmarks.tsv", sep="\t", index=False)
    donor.to_csv(OUT/"ivy_donor_effects.tsv", sep="\t", index=False)
    return coverage


def score_spot_ranks(expr, panels):
    """Average per-gene percentile rank in a common transcript universe, including zero ties."""
    expr.sort_indices()
    expr.eliminate_zeros()
    n_columns = expr.shape[1]
    result = {name: np.empty(expr.shape[0], dtype=np.float32) for name in panels}
    for i in range(expr.shape[0]):
        start, stop = expr.indptr[i:i+2]
        ix, values = expr.indices[start:stop], expr.data[start:stop]
        n_zero = n_columns-len(values)
        nonzero = rankdata(values) + n_zero
        for name, genes in panels.items():
            loc = np.searchsorted(ix, genes)
            match = loc < len(ix)
            match[match] &= ix[loc[match]] == genes[match]
            ranks = np.full(len(genes),(n_zero+1)/2)
            ranks[match] = nonzero[loc[match]]
            result[name][i] = (ranks.mean()-1)/(n_columns-1)
    return result


def feature_blocks(path, wanted, rank_universe, rank_sets, fine_malignant, fine_mes):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Variable names are not unique.*")
        a = ad.read_h5ad(path, backed="r")
    try:
        f = a.var.feature_types.astype(str)
        gene = f.eq("Gene Expression").to_numpy()
        hist = f.eq("Histopath annotation overlap").to_numpy()
        abundance = f.eq("Cell state abundances").to_numpy()
        if not (gene.any() and abundance.any()):
            return None
        names = a.var_names[gene]
        # Restrict expression to the intersection in all analysed assays before scoring.
        unique_rows = np.flatnonzero(~names.duplicated(keep=False))
        feature_index = pd.Series(unique_rows,index=names[unique_rows])
        index = feature_index.reindex(wanted)
        if index.isna().any():
            raise ValueError(f"Shared genes absent or duplicated in {path.name}")
        index = index.to_numpy(dtype=int)
        m = a.X[:]
        spatial = m[:, abundance].toarray()
        labels = a.var_names[abundance]
        total = spatial.sum(axis=1)
        if not np.isfinite(spatial).all() or spatial.min() < 0:
            raise ValueError(f"Invalid author abundance values in {path.name}")
        endothelial = labels.str.startswith("Endothelial (")
        pericyte = labels.str.startswith("Pericytes ")
        malignant = labels.isin(fine_malignant)
        mes = labels.isin(fine_mes)
        expr = m[:, gene]
        depth = np.asarray(expr.sum(axis=1)).ravel()
        good = (depth > 0) & (total > 0) & a.obs.in_tissue.astype(int).eq(1).to_numpy()
        log = np.log2(1 + 10000 * expr[good][:, index].toarray() / depth[good, None]).astype(np.float32)
        coord = a.obsm["spatial"][good]
        frame = pd.DataFrame({"spot": a.obs_names[good], "x": coord[:,0], "y": coord[:,1],
                              "donor": re.match(r"AT\d+", path.name).group(),
                              "section": path.stem, "has_histology_annotation": bool(hist.any()),
                              "umi": depth[good], "abundance_total": total[good]})
        for term, mask in [("endothelial",endothelial),("pericyte",pericyte),("malignant",malignant),("mes_like",mes)]:
            frame[term+"_fraction"] = spatial[good][:,mask].sum(axis=1) / total[good]
        if hist.any() and rank_sets:
            rank_index = feature_index.loc[rank_universe].to_numpy(dtype=int)
            ranks = score_spot_ranks(expr[good][:,rank_index].tocsr(),rank_sets)
            for signature, score in ranks.items():
                frame["rank_"+signature] = score
        histv = m[good][:,hist].toarray()
        histn = a.var_names[hist]
        for name, pattern in REGIONS.items():
            mask = np.array([bool(re.fullmatch(pattern, label, flags=re.I)) for label in histn])
            frame[name] = histv[:,mask].max(axis=1) if mask.any() else 0.
        if hist.any() and ((histv < -1e-7).any() or (histv > 1+1e-7).any()):
            raise ValueError("Histology overlaps must be fractions")
        near = frame.Vessel.ge(.50).to_numpy()
        if near.sum() >= 5 and (~near).sum() >= 30:
            nearest_px = cKDTree(coord[near]).query(coord)[0]
            spot_distance = cKDTree(coord).query(coord,k=2)[0][:,1]
            spacing = np.median(spot_distance)
            frame["distance_to_vessel_spot"] = nearest_px / spacing if spacing > 0 else np.nan
        else:
            frame["distance_to_vessel_spot"] = np.nan
        return frame, log
    finally:
        a.file.close()


def section_models(spots, response_columns, rng):
    sections, regional, summary, donors = [], [], [], []
    for (donor, section), group in spots.groupby(["donor","section"], observed=True):
        for threshold in (.30,.50,.70):
            for region in ("MVP", "LE"):
                target = group[region].ge(threshold) & group.CT.lt(threshold)
                control = group.CT.ge(threshold) & group[region].lt(threshold)
                if min(target.sum(),control.sum()) >= 10:
                    for score in [*response_columns,"endothelial_fraction","pericyte_fraction","malignant_fraction"]:
                        diff = group.loc[target,score].mean() - group.loc[control,score].mean()
                        regional.append(dict(donor=donor,section=section,region=region,score=score,
                                             overlap_threshold=threshold,n_target=int(target.sum()),
                                             n_control=int(control.sum()),difference=diff))
        endo = group.endothelial_fraction.to_numpy()
        peri = group.pericyte_fraction.to_numpy()
        mal = group.malignant_fraction.to_numpy()
        other = np.maximum(1-endo-peri-mal,0)
        eps = 1e-4
        vascular = np.log((endo+peri+eps)/(other+eps))
        malignant = np.log((mal+eps)/(other+eps))
        logdepth = np.log1p(group.umi.to_numpy())
        distance = np.log1p(group.distance_to_vessel_spot.to_numpy())
        tests = [
            ("vascular_log_ratio", np.column_stack([vascular,malignant,logdepth])),
            ("vessel_spot_distance", np.column_stack([distance,malignant,logdepth])),
        ]
        for label, inputs in tests:
            keep = np.isfinite(inputs).all(axis=1)
            x = inputs[keep]
            if len(x)<40 or (x.std(axis=0) < 1e-6).any():
                continue
            x = np.column_stack([np.ones(len(x)),(x-x.mean(axis=0))/x.std(axis=0)])
            if np.linalg.matrix_rank(x)<x.shape[1] or np.linalg.cond(x)>1000:
                continue
            for score in response_columns:
                y = group[score].to_numpy()[keep]
                if not np.isfinite(y).all() or np.std(y)<1e-7:
                    continue
                beta = np.linalg.lstsq(x,(y-y.mean())/y.std(),rcond=None)[0]
                sections.append(dict(donor=donor,section=section,test=label,score=score,
                                     standardized_beta=beta[1],spots=len(y)))
    for name, rows, keys, effect in [
        ("visium_annotation",regional,["region","score","overlap_threshold"],"difference"),
        ("visium_spatial_association",sections,["test","score"],"standardized_beta"),
    ]:
        tab = pd.DataFrame(rows)
        if tab.empty:
            continue
        tab.to_csv(OUT/(name+"_section.tsv"),sep="\t",index=False)
        data = tab.groupby([*keys,"donor"],observed=True)[effect].mean().reset_index()
        data.to_csv(OUT/(name+"_donor.tsv"),sep="\t",index=False)
        rows = [dict(zip(keys,group)) | helper.inference(part[effect],rng)
                for group,part in data.groupby(keys,observed=True)]
        table = pd.DataFrame(rows)
        if "p_wilcoxon" in table.columns:
            eligible = table.p_wilcoxon.notna()
            if eligible.any():
                table.loc[eligible,"p_bh_within_output"] = multipletests(table.loc[eligible,"p_wilcoxon"],method="fdr_bh")[1]
        table.to_csv(OUT/(name+"_summary.tsv"),sep="\t",index=False)


def maps(spots):
    # Choose by paired-region annotation coverage, independent of scores.
    candidates = []
    for (donor, sid), g in spots.groupby(["donor","section"]):
        candidates.append({"donor":donor,"section":sid,"n_mvp":int(g.MVP.ge(.5).sum()),
                           "n_le":int(g.LE.ge(.5).sum()),"n_ct":int(g.CT.ge(.5).sum())})
    ranking = pd.DataFrame(candidates)
    chosen = []
    for region in ("n_mvp","n_le"):
        eligible = ranking[ranking.n_ct.ge(10) & ranking[region].ge(10) & ~ranking.donor.isin(chosen)]
        if eligible.empty:
            continue
        row = eligible.sort_values([region,"n_ct","section"],ascending=[False,False,True]).iloc[0]
        chosen.append(row.donor)
        g = spots[spots.section.eq(row.section)]
        fig, ax = plt.subplots(2,4,figsize=(13,6.7),layout="constrained")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            a = ad.read_h5ad(ATLAS/(row.section+".h5ad"),backed="r")
        try:
            hi = next(iter(a.uns["spatial"].values()))
            tissue = hi.get("images",{}).get("hires")
            sf = hi.get("scalefactors",{}).get("tissue_hires_scalef")
        finally:
            a.file.close()
        columns = ["z_ECM12","z_M17","z_Verhaak_MES","endothelial_fraction",
                   "pericyte_fraction","malignant_fraction","histology"]
        titles = ["ECM-12","M17","Verhaak MES","Endothelial fraction","Pericyte fraction",
                  "Malignant fraction","Histology annotation"]
        first = ax.flat[0]
        if tissue is not None and sf is not None:
            first.imshow(tissue)
            first.set_xlim(g.x.min()*sf-20,g.x.max()*sf+20)
            first.set_ylim(g.y.max()*sf+20,g.y.min()*sf-20)
        else:
            first.scatter(g.x,g.y,c=g.umi,s=6,cmap="Greys",linewidths=0)
            first.invert_yaxis()
        first.set_title("A  H&E" if tissue is not None and sf is not None else "A  Tissue coverage",loc="left")
        for i,(key,title) in enumerate(zip(columns,titles),1):
            a = ax.flat[i]
            if key=="histology":
                palette={"CT":"#778a99","MVP":"#b44d27","LE":"#245e9c","Vessel":"#0b8078"}
                a.scatter(g.x,g.y,c="#dce4e7",s=5,linewidths=0)
                for region,color in palette.items():
                    keep=g[region].ge(.5)
                    if keep.any():
                        a.scatter(g.loc[keep,"x"],g.loc[keep,"y"],c=color,s=6,linewidths=0,label=region)
                a.legend(loc="upper center",bbox_to_anchor=(.5,-.04),ncol=2,frameon=False,fontsize=8)
            else:
                lo, hi = np.quantile(g[key],[.02,.98])
                art=a.scatter(g.x,g.y,c=g[key],s=6,cmap="viridis",vmin=lo,vmax=hi,linewidths=0)
                fig.colorbar(art,ax=a,shrink=.65,pad=.01)
            a.invert_yaxis()
            a.set_title(f"{chr(65+i)}  {title}",loc="left")
        for a in ax.flat:
            a.set_aspect("equal")
            a.axis("off")
        fig.savefig(OUT/f"map_{row.section}.pdf")
        fig.savefig(OUT/f"map_{row.section}.png",dpi=260)
        plt.close(fig)
    ranking.to_csv(OUT/"map_section_eligibility.tsv",sep="\t",index=False)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(5401)
    sets = helper.load_sets()
    coverage = ivy(sets,rng)
    candidates = sorted(ATLAS.glob("*.h5ad"))
    common = set().union(*map(set,sets.values()))
    rank_universe = None
    release = ad.read_h5ad(ROOT/"data/single_cell/gbm_space/GBM_space_snRNA.h5ad",backed="r")
    try:
        malignant = release.obs.cell_status.eq("Malignant")
        fine_malignant = set(release.obs.loc[malignant,"annotation_granular"].astype(str))
        fine_mes = set(release.obs.loc[malignant & release.obs.neftel.eq("MES"),"annotation_granular"].astype(str))
    finally:
        release.file.close()
    use = []
    for p in candidates:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            obj = ad.read_h5ad(p,backed="r")
        try:
            ft = obj.var.feature_types
            if ft.eq("Cell state abundances").any():
                names = obj.var_names[ft.eq("Gene Expression")]
                unique = set(names[~names.duplicated(keep=False)])
                common &= unique
                rank_universe = unique if rank_universe is None else rank_universe & unique
                use.append(p)
        finally:
            obj.file.close()
    genes = sorted(common)
    lookup = {g:i for i,g in enumerate(genes)}
    universe = sorted(rank_universe)
    rank_lookup = {gene:i for i,gene in enumerate(universe)}
    rank_sets = {name:np.array([rank_lookup[g] for g in sets[name] if g in rank_lookup])
                 for name in ("ECM12","M17","Verhaak_MES")}
    if min(map(len,rank_sets.values()))<5:
        raise ValueError("Insufficient common rank-panel coverage")
    parts, expressions = [], []
    for i,p in enumerate(use,1):
        frame, values = feature_blocks(p,genes,universe,rank_sets,fine_malignant,fine_mes)
        parts.append(frame); expressions.append(values)
        if i%10==0: print(f"Read {i}/{len(use)} Visium sections",flush=True)
    spots = pd.concat(parts,ignore_index=True)
    expression = np.concatenate(expressions)
    annotated = spots.has_histology_annotation.to_numpy()
    center = expression[annotated].mean(axis=0,dtype=np.float64)
    scale = expression[annotated].std(axis=0,ddof=1,dtype=np.float64)
    response = ["rank_"+name for name in rank_sets]
    for name,members in sets.items():
        indices = [lookup[g] for g in members if g in lookup and scale[lookup[g]]>0]
        coverage.append({"data":"GBM-Space Visium","signature":name,"present":len(indices),"defined":len(members)})
        if len(indices) < 5:
            continue
        key = "z_"+name
        spots[key] = ((expression[:,indices]-center[indices])/scale[indices]).mean(axis=1)
        response.append(key)
    if not set(sets["ECM12"]).issubset(lookup):
        raise ValueError("Incomplete ECM12 score")
    pd.DataFrame(coverage).to_csv(OUT/"gene_coverage.tsv",sep="\t",index=False)
    spots.to_csv(OUT/"visium_spot_scores_and_composition.tsv.gz",sep="\t",index=False)
    section_models(spots,response,rng)
    maps(spots)
    (OUT/"methods.json").write_text(json.dumps({"n_sections":len(use),"n_spots":len(spots),
        "n_annotated_sections":int(spots.loc[annotated,"section"].nunique()),
        "rank_universe_size":len(universe),"rank_sections":"pathology-annotated sections",
        "cell_abundance":"author Cell state abundances features normalized by total estimated abundance",
        "vessel_distance":"nearest spot with >=50% hyperplastic blood vessel overlap, divided by median nearest-neighbor spot spacing",
        "inference":"no spot-level significance; section coefficients/differences averaged within donor", 
        "strict_MES_spatial_annotation_names":sorted(fine_mes)},indent=2),encoding="utf-8")
    print(f"Scored {len(spots):,} spots across {len(use)} sections")


if __name__ == "__main__":
    main()
