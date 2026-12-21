"""Audit GSE318562 pericyte marker detection and reference sensitivity."""

import argparse
import importlib
from pathlib import Path, PurePosixPath
import tarfile

import numpy as np
import pandas as pd


prior=importlib.import_module("68_revision_gse318562_composition")
geo=prior.geo
bulk=prior.bulk
OUT=prior.OUT.parent/"focused_revision"
MARKERS={
    "pericyte":["RGS5","CSPG4","PDGFRB","ABCC9","KCNJ8"],
    "fibroblast_VLMC":["DCN","LUM","COL1A2","PDGFRA"],
    "smooth_muscle":["ACTA2","TAGLN","MYH11"],
    "endothelial":["PECAM1","VWF","CLDN5","KDR"],
}


def read_profiles(archive_path,expected,genes):
    results,profiles=[],[]
    with tarfile.open(archive_path,"r:") as archive:
        members={gsm:{} for gsm in expected.gsm}
        for item in archive:
            m=geo.MEMBER.fullmatch(PurePosixPath(item.name).name)
            if item.isfile() and m and m[1] in members:
                if m[3] in members[m[1]]:
                    raise ValueError(f"Duplicated file for {m[1]}.")
                members[m[1]][m[3]]=item
        for row in expected.itertuples(index=False):
            part=members[row.gsm]
            frame,present,missing=geo.read_section(archive,part["filtered_feature_bc_matrix"],part["spatial"],genes)
            if len(frame)!=row.n_spots or missing!=row.spots_without_coordinates:
                raise ValueError(f"Section roster changed for {row.section}.")
            counts=np.expm1(frame[present].to_numpy()*np.log(2))*frame.umi.to_numpy()[:,None]/10000
            cpm=pd.Series(counts.sum(axis=0)*1e6/frame.umi.sum(),index=present,name=row.section)
            profiles.append(cpm)
            for name,panel in MARKERS.items():
                for g in panel:
                    used=g in present
                    results.append(dict(section=row.section, donor=row.donor, kit=row.kit, region=row.region,
                        panel=name,gene=g,available=used,n_spots=len(frame),
                        n_detected=int(frame[g].gt(0).sum()) if used else None,
                        detection_fraction=frame[g].gt(0).mean() if used else np.nan,
                        pseudobulk_cpm=cpm[g] if used else np.nan))
            print(f"Reading {row.section} ({row.kit}), {len(frame):,} spots",flush=True)
    return pd.DataFrame(profiles),pd.DataFrame(results)


def regress(profiles,roster,reference):
    marker_names=set(sum(MARKERS.values(),[]))
    available=profiles.columns[profiles.notna().all(axis=0)]
    common=reference.index.intersection(available)
    if len(common)<.9*len(reference):
        raise ValueError("Frozen reference coverage changed.")
    base=reference.loc[common,bulk.TYPES]
    weights=reference.loc[common,"weight"]
    option={"frozen_mean":(base,weights)}
    average=bulk.reference()
    median=average.groupby(level="cell_type").median().reindex(bulk.TYPES).T
    by_donor=average.index.get_level_values("donor").unique()
    genes=common.union(pd.Index(sorted(marker_names.intersection(available).intersection(median.index))))
    extra=median.loc[genes,bulk.TYPES]
    alt_weights=1/np.sqrt(extra.max(axis=1).clip(lower=10))
    # Keep one fit per change so marker choice and reference aggregation can be separated.
    option["median_reference_fixed_genes"]=(median.loc[common,bulk.TYPES],weights)
    option["median_reference_with_identity_genes"]=(extra,alt_weights)
    emphasis=alt_weights.copy()
    emphasis.loc[emphasis.index.isin(MARKERS["pericyte"])]*=2
    option["median_reference_pericyte_marker_weighted"]=(extra,emphasis)
    for donor in by_donor:
        hold=average.drop(index=donor,level="donor")
        med=hold.groupby(level="cell_type").median().reindex(bulk.TYPES).T.loc[genes]
        if med.notna().all().all():
            option[f"median_leave_{donor}_out"]=(med,alt_weights)
    parts=[]
    for name,(design,w) in option.items():
        fitted=bulk.solve(design,w,profiles)
        fitted.index.name="section"
        parts.append(fitted.reset_index().merge(roster[prior.KEYS],on="section",validate="one_to_one")
                     .assign(reference_model=name,n_markers=len(design)))
    return pd.concat(parts,ignore_index=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",required=True,type=Path)
    args=p.parse_args()
    prior_sections=pd.read_csv(prior.OUT/"gse318562_composition_sections.tsv",sep="\t")
    roster=pd.read_csv(geo.OUT/"section_inventory.tsv",sep="\t")
    roster=roster[roster.section.isin(prior_sections.section)].copy()
    reference=pd.read_csv(bulk.OUT/"ecm_disjoint_reference_signatures.tsv",sep="\t",index_col="SYMBOL")
    locked=set(bulk.helper.load_sets()["ECM12"])
    markers=set(sum(MARKERS.values(),[]))
    if locked&(set(reference.index)|markers):
        raise ValueError("The audit feature set overlaps ECM-12.")
    profiles,detection=read_profiles(args.archive,roster,sorted(set(reference.index)|markers))
    fits=regress(profiles,roster,reference)
    if (~np.isfinite(fits[bulk.TYPES])).any().any():
        raise ValueError("A section had no usable coefficients.")
    cols=["section",*bulk.TYPES]
    current=fits.loc[fits.reference_model.eq("frozen_mean"),cols].set_index("section").sort_index()
    frozen=prior_sections[cols].set_index("section").sort_index()
    pd.testing.assert_index_equal(current.index,frozen.index)
    np.testing.assert_allclose(current,frozen,atol=1e-8,rtol=0)
    estimates=fits.groupby(["kit","reference_model"]).agg(n_sections=("section","size"),
        n_zero=("Pericytes",lambda x:np.isclose(x,0,atol=1e-10).sum()),median_pericyte_RNA=("Pericytes","median"))
    grouped=fits.groupby(["donor","kit","reference_model","region"]).Pericytes.mean().unstack()
    grouped["edge_minus_core"]=grouped.edge-grouped.core
    OUT.mkdir(exist_ok=True)
    for name,table in (("marker_detection",detection),("fits",fits),("kit_summary",estimates.reset_index()),
                       ("paired_effects",grouped.reset_index())):
        table.to_csv(OUT/f"gse318562_ffpe_pericyte_{name}.tsv",sep="\t",index=False)
    print(estimates.loc[~estimates.index.get_level_values("reference_model").str.contains("leave_")].to_string())


if __name__=="__main__":
    main()
