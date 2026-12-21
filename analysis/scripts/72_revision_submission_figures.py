"""Rebuild the main revision figures from verified analysis outputs."""
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parents[2]
ROOT = PROJECT / "results/major_revision"
OUT = PROJECT / "manuscript_focused_revision/Figures"
OLD = PROJECT / "results/reanalysis"
TEAL, PURPLE, INK, RUST = "#167279", "#714F91", "#243143", "#ae5739"


def read(name):
    return pd.read_csv(ROOT / name, sep="\t")


def save(fig, number, name):
    for form in ("png", "pdf"):
        fig.savefig(OUT / f"Figure_{number}_{name}.{form}", dpi=450, facecolor="white")
    plt.close(fig)


def panel(ax, letter, title):
    ax.set_title(f"{letter}   {title}", loc="left", fontweight="bold", pad=10)


def forest(ax, table, column, low, high, labels, zero=0, log=False, color=TEAL):
    y = np.arange(len(table))
    val = table[column].to_numpy()
    ax.errorbar(val, y, xerr=[val-table[low].to_numpy(), table[high].to_numpy()-val],
                fmt="o", color=color, capsize=3)
    if log:
        ax.set_xscale("log")
    ax.axvline(zero, color="#7f8994", linestyle="--", linewidth=1)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()


def workflow():
    fig, ax = plt.subplots(figsize=(8.6, 3.8))
    ax.axis("off")
    cards = [
        (.23, .76, "Discovery microarrays", "418 CEL files reconciled\n296 arrays in the internally controlled analysis"),
        (.77, .76, "Cellular localization", "12 GBM-Space donors in the primary tests\nGSE182109 external scRNA-seq replication"),
        (.23, .24, "Tissue distribution", "Ivy GAP and paired GBM-Space Visium\nIndependent GSE318562 core–edge comparison"),
        (.77, .24, "Bulk and survival benchmarks", "TCGA, GTEx and two CGGA cohorts\nFrozen TCGA-to-CGGA risk model transfer"),
    ]
    for x, y, title, caption in cards:
        ax.add_patch(plt.Rectangle((x-.22,y-.16),.44,.32, transform=ax.transAxes,
                                   fc="#f2f6f7", ec="#b8c5c8", lw=1))
        ax.text(x,y+.047,title,transform=ax.transAxes,ha="center",weight="bold",color=TEAL)
        ax.text(x,y-.05,caption,transform=ax.transAxes,ha="center",va="center",linespacing=1.5)
    ax.annotate("",xy=(.54,.76),xytext=(.46,.76),xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->",color=INK))
    ax.annotate("",xy=(.77,.41),xytext=(.77,.59),xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->",color=INK))
    ax.annotate("",xy=(.24,.41),xytext=(.67,.59),xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->",color=INK))
    save(fig, 1, "Workflow")


def discovery():
    fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.7), layout="constrained")
    pca = read("array/pca_by_study_and_condition.tsv")
    for ax, model, letter, title in zip(axes[0],["RMA","study_adjusted_condition_preserved"],
                                       ["A","B"],["RMA expression","Study-adjusted expression"]):
        ax.set_xlabel("PC1")
        ax.set_ylabel("PC2")
        for i, ((study, condition), group) in enumerate(pca.loc[pca.model.eq(model)].groupby(["study","condition"])):
            ax.scatter(group.PC1,group.PC2,s=12,alpha=.60,
                       c=[(TEAL,PURPLE)[i//2]], marker=("o","^")[i%2],label=f"{study} · {condition}")
        panel(ax,letter,title)
    axes[0,1].legend(frameon=False,fontsize=7,loc="best")
    p = read("array/MMP2_all_unambiguous_probes.tsv")
    forest(axes[1,0], p,"logFC","CI.L","CI.R",p.probe_id)
    axes[1,0].set_xlabel("Tumor–control log₂ fold change")
    panel(axes[1,0],"C","MMP2-annotated probe sets")
    g = read("array/ranked_gsea_curated_panel.tsv").nlargest(6,"NES").sort_values("NES")
    labels = g.pathway.str.replace(r"^(HALLMARK|NABA|REACTOME|KEGG)_","",regex=True).str.replace("_"," ").str.capitalize()
    axes[1,1].barh(labels,g.NES,color=TEAL,alpha=.85)
    axes[1,1].set_xlabel("Normalized enrichment score")
    panel(axes[1,1],"D","Top curated positive pathways")
    save(fig,2,"Discovery")


def benchmark():
    fig, axes = plt.subplots(2,2,figsize=(9.5,6.6),layout="constrained")
    v=read("nuclear/random_signature_draws.tsv.gz")
    s=read("nuclear/random_signature_benchmark.tsv")
    for ax,target,color,letter in zip(axes[0],["Endothelial","Pericytes"],[TEAL,PURPLE],"AB"):
        for pool,line in [("detectable_transcriptome","#aab8bf"),("matrisome",color)]:
            ax.hist(v.loc[v.pool.eq(pool),target],bins=35,density=True,histtype="step",
                    linewidth=1.7,color=line,label=pool.replace("_"," ").capitalize())
        actual=s.loc[s.target.eq(target),"observed"].iloc[0]
        ax.axvline(actual,color=INK,linestyle="--",label="Observed ECM-12")
        ax.set(xlabel="Vascular minus malignant score",ylabel="Density")
        panel(ax,letter,target)
        ax.legend(frameon=False,fontsize=7)
    comparators=read("focused_revision/comparator_effects_common_donors.tsv")
    labels={"ECM12":"ECM-12","M17":"M17","core_matrisome":"Core matrisome",
            "associated_matrisome":"Associated matrisome","hallmark_EMT":"Hallmark EMT",
            "hallmark_angiogenesis":"Hallmark angiogenesis","Verhaak_MES":"Verhaak MES",
            "Neftel_MESlike1":"Neftel MES-like 1","Neftel_MESlike2":"Neftel MES-like 2"}
    for ax,letter,target,reference,title in [
        (axes[1,0],"C","GBM-Space nuclei","Pericytes vs malignant","GBM-Space pericytes"),
        (axes[1,1],"D","GSE182109","Pericytes vs malignant","External pericytes"),
    ]:
        d=comparators[(comparators.cohort==target)&(comparators.comparison==reference)&
                      comparators.method.eq("pseudobulk_rank")].set_index("signature")
        d=d.loc[list(labels)]
        y=np.arange(len(d))
        ax.barh(y,d.mean_difference,color=[PURPLE]+[TEAL]*(len(d)-1),height=.65)
        ax.axvline(0,color="#647980",lw=.8)
        ax.set_yticks(y,list(labels.values()))
        ax.invert_yaxis()
        ax.set(xlim=(-.12,.17),xlabel="Mean pericyte minus malignant rank score")
        panel(ax,letter,title)
    save(fig,5,"Matched_nulls")


def discovery_robustness():
    fig,axes=plt.subplots(1,2,figsize=(9,5.1),layout="constrained")
    genes=read("array/ECM12_selection_and_classification.tsv").sort_values("signature_order")
    for label,color,offset in [("GSE108474",TEAL,-.17),("GSE50161",PURPLE,.17)]:
        e=read(f"array/{label}_all_probes.tsv").set_index("probe_id").loc[genes.limma_probe]
        axes[0].errorbar(e.logFC,np.arange(len(e))+offset,xerr=[e.logFC-e["CI.L"],e["CI.R"]-e.logFC],
                         fmt="o",ms=3.6,capsize=2,color=color,label=label)
    axes[0].set_yticks(np.arange(len(genes)),genes.gene)
    axes[0].invert_yaxis()
    axes[0].axvline(0,color="#88929a",ls="--")
    axes[0].set_xlabel("Study-level log₂ fold change")
    axes[0].legend(frameon=False,fontsize=7)
    panel(axes[0],"A","Representative ECM-12 probes")
    d=pd.read_csv(OLD/"leave_one_study_out/focus_gene_results.tsv",sep="\t").query("probe_id == '201069_at'")
    axes[1].scatter(d.logFC,np.arange(len(d)),c=TEAL,s=30)
    v=read("array/MMP2_all_unambiguous_probes.tsv").query("probe_id == '201069_at'").logFC.item()
    axes[1].axvline(v,color=INK,ls="--",label="Primary study-adjusted estimate")
    axes[1].set_yticks(np.arange(len(d)),d.held_out.str.upper())
    axes[1].set_xlabel("MMP2 201069_at log₂ fold change")
    axes[1].invert_yaxis()
    axes[1].legend(frameon=False,fontsize=7)
    panel(axes[1],"B","Series omitted in sensitivity fit")
    save(fig,3,"Discovery_robustness")


def histology():
    for form in ("png", "pdf"):
        shutil.copy2(ROOT / "focused_revision" / f"visium_three_donor_tissue_maps.{form}",
                     OUT / f"Figure_6_Tissue_maps.{form}")


def spatial():
    fig,axes=plt.subplots(1,2,figsize=(9,3.85),layout="constrained")
    ivy=read("spatial/ivy_donor_effects.tsv").query("score == 'z_ECM12'")
    vis=read("spatial/visium_annotation_donor.tsv").query("score == 'z_ECM12' and overlap_threshold == .5")
    for i,(frame,name,color) in enumerate([(ivy,"Ivy GAP",TEAL),(vis,"GBM-Space Visium",PURPLE)]):
        for j,region in enumerate(("MVP","LE")):
            x=frame.loc[frame.region.eq(region),"difference"]
            y=3-j*2-i
            axes[0].scatter(x,y+np.linspace(-.14,.14,len(x)),c=color,s=20)
            axes[0].plot(x.mean(),y,marker="D",mec="white",color=color,ms=6.5)
            axes[0].text(.99,y+.19,f"n = {len(x)}",transform=axes[0].get_yaxis_transform(),
                         ha="right",va="center",fontsize=7,color=INK)
    axes[0].set_yticks([3,2,1,0],["Ivy GAP · MVP","Visium · MVP","Ivy GAP · LE","Visium · LE"])
    axes[0].axvline(0,color="#88929a",ls="--")
    axes[0].set_xlabel("Score difference relative to cellular tumor")
    panel(axes[0],"A","Pathology-defined regions")
    p=read("spatial/gse318562_composition_paired_edge_minus_core.tsv")
    for row in p.itertuples():
        color=TEAL if row.kit=="FFPE" else RUST
        axes[1].scatter(row.mean_score,row.Malignant,color=color,s=34)
        axes[1].annotate(row.donor,(row.mean_score,row.Malignant),xytext=(5,4),
                         textcoords="offset points",fontsize=7)
    axes[1].axhline(0,color="#bac3ca",ls="--")
    axes[1].axvline(0,color="#bac3ca",ls="--")
    axes[1].set(xlabel="ECM-12 edge minus core",ylabel="Estimated malignant RNA edge minus core",
                xlim=(-1.42,1.30),ylim=(-.30,.10))
    panel(axes[1],"B","GSE318562 matched pairs")
    save(fig,7,"Spatial_contrasts")


def marker_context():
    for form in ("png", "pdf"):
        filename = f"Figure_8_Bulk_marker_context.{form}"
        shutil.copy2(ROOT / "focused_revision" / filename, OUT / filename)


def survival():
    fig,grid=plt.subplots(2,2,figsize=(9.5,6.1),layout="constrained")
    axes=grid.flat
    x=read("survival/cox.tsv").query("scope == 'primary_IDHwt_adult' and model == 'M8' and term == 'ECM'")
    forest(axes[0],x,"HR","lo","hi",x.cohort.str.replace("_","-"),zero=1,log=True)
    axes[0].set_xlabel("Adjusted hazard ratio per SD")
    panel(axes[0],"A","Survival association")
    v=read("survival/frozen_TCGA_transfer.tsv").query("metric == 'delta_Harrell'")
    forest(axes[1],v,"value","ci_low","ci_high",v.target.str.replace("_","-"),color=PURPLE)
    axes[1].set_xlabel("Change in Harrell’s C")
    panel(axes[1],"B","External model transfer")
    c=read("bulk_comparators/bulk_score_correlations.tsv")
    q=c.query("variant == 'disjoint' and metric == 'rank' and panel in ['M17','Verhaak_MES','hallmark_EMT']")
    for i,(cohort,g) in enumerate(q.groupby("cohort")):
        y=np.arange(3)+.19*(i-1)
        order=g.set_index("panel").loc[["M17","Verhaak_MES","hallmark_EMT"]]
        axes[2].scatter(order.spearman_rho,y,label=cohort.replace("_","-"),color=[TEAL,PURPLE,RUST][i],s=22)
    axes[2].set(yticks=np.arange(3),yticklabels=["M17","Verhaak MES","Hallmark EMT"],xlim=(.35,1))
    axes[2].invert_yaxis()
    axes[2].set_xlabel("Spearman correlation with ECM-12")
    axes[2].legend(frameon=False,fontsize=7,loc="lower left")
    panel(axes[2],"C","Nonoverlapping bulk signatures")
    perf=read("survival/frozen_TCGA_transfer.tsv")
    for label,metric,offset,color in [("Clinical + M17 + MES","Harrell_benchmark",-.10,TEAL),
                                     ("With ECM-12","Harrell_full",.10,PURPLE)]:
        rows=perf[perf.metric.eq(metric)].set_index("target").loc[["CGGA_325","CGGA_693"]]
        axes[3].errorbar(rows.value,np.arange(len(rows))+offset,
                         xerr=[rows.value-rows.ci_low,rows.ci_high-rows.value],
                         fmt="o",color=color,label=label,capsize=3)
    axes[3].set(yticks=[0,1],yticklabels=["CGGA-325","CGGA-693"],xlabel="Harrell’s C",
                ylim=(1.55,-.55),xlim=(.38,.72))
    axes[3].axvline(.5,ls="--",color="#aab8bf",lw=.8)
    axes[3].legend(frameon=False,fontsize=7,loc="lower right")
    panel(axes[3],"D","Absolute external discrimination")
    save(fig,9,"Bulk_and_survival")


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,
                         "axes.spines.top":False,"axes.spines.right":False,"text.color":INK})
    for make in (workflow,discovery,discovery_robustness,benchmark,histology,spatial,marker_context,survival):
        make()
    for form in ("png","pdf"):
        shutil.copyfile(ROOT/"figures"/f"cellular_localization.{form}",OUT/f"Figure_4_Cellular.{form}")


if __name__=="__main__":
    main()
