"""Render prespecified contrasting H&E and Visium examples from three donors."""

from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.cm import ScalarMappable
import numpy as np
import pandas as pd


ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/"results/major_revision"
OUT=DATA/"focused_revision"
ATLAS=ROOT/"data/spatial/gbm_space"
REGIONS={"CT":("Cellular tumor","#607485"),"MVP":("Microvascular proliferation","#af5744"),
         "LE":("Leading edge","#25589b"),"Vessel":("Vascular annotation","#388675")}


def select(spots):
    p=DATA/"spatial"
    region=pd.read_csv(p/"visium_annotation_section.tsv",sep="\t")
    region=region.query("overlap_threshold == .5 and score == 'z_ECM12'")
    coef=pd.read_csv(p/"visium_spatial_association_section.tsv",sep="\t").query(
        "test == 'vascular_log_ratio' and score == 'z_ECM12'")
    available={}
    for section in spots.loc[spots.has_histology_annotation,"section"].unique():
        with h5py.File(ATLAS/f"{section}.h5ad") as handle:
            samples=handle.get("uns/spatial")
            if samples is not None and len(samples)==1:
                root=next(iter(samples.values()))
                if "images/hires" in root and "scalefactors/tissue_hires_scalef" in root:
                    available[section]=True
    available=set(available)
    mvp=region.query("region=='MVP' and difference<0")
    mvp=mvp[mvp.section.isin(available)].sort_values(["difference","section"]).iloc[0]
    edge=region.query("region=='LE'")
    edge=edge[edge.section.isin(available)&edge.donor.ne(mvp.donor)].sort_values(
        ["n_target","section"],ascending=[False,True]).iloc[0]
    rich=coef[coef.section.isin(available)&~coef.donor.isin([mvp.donor,edge.donor])]
    rich=rich.sort_values(["standardized_beta","section"],ascending=[False,True]).iloc[0]
    return pd.DataFrame([
        dict(example="Positive vascular association",donor=rich.donor,section=rich.section,
             criterion="Highest adjusted vascular coefficient among eligible annotated sections from remaining donors",
             selection_value=rich.standardized_beta),
        dict(example="Lower ECM-12 in MVP",donor=mvp.donor,section=mvp.section,
             criterion="Most negative eligible MVP minus CT difference at 50% annotation overlap",
             selection_value=mvp.difference),
        dict(example="Leading edge",donor=edge.donor,section=edge.section,
             criterion="Largest eligible leading-edge spot count at 50% overlap after excluding MVP donor",
             selection_value=edge.n_target),
    ])


def draw(spots, roster):
    selected=spots[spots.section.isin(roster.section)]
    score_bounds=np.quantile(selected.z_ECM12,[.02,.98])
    vascular_bounds=np.quantile(selected.endothelial_fraction+selected.pericyte_fraction,[.02,.98])
    score_norm=Normalize(*score_bounds,clip=True)
    vascular_norm=Normalize(*vascular_bounds,clip=True)
    fig,ax=plt.subplots(3,4,figsize=(11,9.3),layout="constrained")
    fig.get_layout_engine().set(rect=(0,0,1,.95))
    for i,row in enumerate(roster.itertuples(index=False)):
        d=selected[selected.section.eq(row.section)]
        with h5py.File(ATLAS/f"{row.section}.h5ad") as f:
            src=next(iter(f["uns/spatial"].values()))
            img=src["images/hires"][()]
            multiplier=float(src["scalefactors/tissue_hires_scalef"][()])
        x,y=d.x*multiplier,d.y*multiplier
        ax[i,0].imshow(img)
        ax[i,1].scatter(x,y,c=d.z_ECM12,cmap="viridis",norm=score_norm,s=3.5,linewidths=0)
        ax[i,2].scatter(x,y,c=d.endothelial_fraction+d.pericyte_fraction,cmap="magma",
                        norm=vascular_norm,s=3.5,linewidths=0)
        labels=list(REGIONS)
        overlay=d[labels].to_numpy()
        winner=overlay.argmax(axis=1)
        decorated=(overlay.max(axis=1)>=.5)&((overlay==overlay.max(axis=1)[:,None]).sum(axis=1)==1)
        ax[i,3].scatter(x,y,c="#d9e0e6",s=3.5,linewidths=0)
        for j,key in enumerate(labels):
            keep=decorated&(winner==j)
            ax[i,3].scatter(x[keep],y[keep],c=REGIONS[key][1],s=4,linewidths=0)
        for j in range(4):
            panel=ax[i,j]
            panel.set(xlim=(x.min()-20,x.max()+20),ylim=(y.max()+20,y.min()-20))
            panel.axis("off")
            panel.set_aspect("equal")
        ax[i,0].set_title(f"{chr(65+i)}  {row.donor} · {row.example}",
                          fontsize=8, fontweight="bold", loc="left", pad=4)
    for j,cmap,norm,label in [(1,"viridis",score_norm,"ECM-12"),
                              (2,"magma",vascular_norm,"Normalized abundance")]:
        fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=ax[:,j],orientation="horizontal",
                     shrink=.78,pad=.025,aspect=20,label=label)
    ax[-1,3].legend(handles=[Line2D([],[],marker="o",linestyle="",color=c,label=l,markersize=4)
                            for l,c in REGIONS.values()],loc="upper center",bbox_to_anchor=(.5,-.05),
                    fontsize=7,frameon=False)
    fig.canvas.draw()
    for j,title in enumerate(["H&E","ECM-12 z-score","Relative vascular abundance","Pathology"]):
        box=ax[0,j].get_position()
        fig.text((box.x0+box.x1)/2,.964,title,ha="center",va="bottom",fontsize=10,weight="bold")
    for ext in ("png","pdf"):
        fig.savefig(OUT/f"visium_three_donor_tissue_maps.{ext}",dpi=400,facecolor="white")
    plt.close(fig)


def main():
    cols=["donor","section","has_histology_annotation","x","y","z_ECM12",
          "endothelial_fraction","pericyte_fraction",*REGIONS]
    spots=pd.read_csv(DATA/"spatial/visium_spot_scores_and_composition.tsv.gz",sep="\t",usecols=cols)
    roster=select(spots)
    if not roster.donor.is_unique:
        raise ValueError("The exemplars must come from three distinct donors.")
    draw(spots,roster)
    roster.to_csv(OUT/"visium_three_donor_selection.tsv",sep="\t",index=False)
    print(roster.to_string(index=False))


if __name__=="__main__":
    main()
