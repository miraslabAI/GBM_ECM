options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(data.table)
  library(fgsea)
})

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
out <- file.path(root, "results/major_revision/array")
run_discovery_models <- function() {
load(file.path(root, "results/reanalysis/baseline_qc/rma_expression_set.RData"))
expr <- exprs(norm_eset)
meta <- fread(file.path(out, "audited_array_metadata.tsv"), data.table = FALSE)
meta <- meta[match(colnames(expr), meta$file_name), ]
stopifnot(identical(meta$file_name, colnames(expr)), !anyDuplicated(meta$file_name))
meta$condition <- factor(meta$roster_condition, levels = c("healthy", "patient"))
meta$study <- factor(meta$roster_study)
meta$confirmed <- (meta$condition == "patient" & meta$diagnosis == "histologic_GBM") |
  (meta$condition == "healthy" & meta$diagnosis == "non_tumor")
meta$discovery <- meta$confirmed & meta$roster_study %in% c("GSE108474","GSE50161")
meta$dedup <- meta$confirmed
rem <- which(meta$rembrandt_extract != "" & meta$confirmed)
rem <- rem[order(meta$roster_study[rem] != "GSE108474", meta$file_name[rem])]
meta$dedup[rem[duplicated(meta$rembrandt_extract[rem])]] <- FALSE
write.table(meta, file.path(out,"array_model_membership.tsv"), sep="\t", row.names=FALSE, quote=FALSE)

symbol <- mapIds(hgu133plus2.db, keys=rownames(expr), keytype="PROBEID", column="SYMBOL",
                 multiVals=function(x) if(length(unique(x))==1) x[1] else NA_character_)
gene <- fread(file.path(root,"results/reanalysis/phase0_definition_lock/signature_definition_final.tsv"))$gene
probe_rank <- data.frame(probe_id=rownames(expr), gene=unname(symbol), ave=rowMeans(expr[, meta$discovery]))
probe_rank <- probe_rank[!is.na(probe_rank$gene) & nzchar(probe_rank$gene), ]
probe_rank <- probe_rank[order(-probe_rank$ave, probe_rank$probe_id), ]
rep_gene <- probe_rank[!duplicated(probe_rank$gene), ]

fit_model <- function(keep, label) {
  info <- droplevels(meta[keep, , drop=FALSE])
  dat <- expr[, keep, drop=FALSE]
  design <- if (nlevels(info$study) > 1) model.matrix(~ study + condition, info) else model.matrix(~ condition, info)
  stopifnot(qr(design)$rank==ncol(design), "conditionpatient" %in% colnames(design))
  fit <- eBayes(lmFit(dat, design), robust=TRUE)
  idx <- match("conditionpatient", colnames(coef(fit)))
  result <- topTable(fit, coef=idx, number=Inf, sort.by="none", confint=TRUE)
  result$probe_id <- rownames(result)
  result$gene <- unname(symbol[result$probe_id])
  result$se_moderated <- abs(result$logFC/result$t)
  result$analysis <- label
  result$n_arrays <- nrow(info)
  result
}

fits <- list(
  all_roster_arrays=fit_model(rep(TRUE,nrow(meta)), "all_roster_arrays"),
  deduplicated_histology=fit_model(meta$dedup, "deduplicated_histology"),
  two_control_series=fit_model(meta$discovery,"two_control_series"),
  GSE108474=fit_model(meta$discovery & meta$roster_study=="GSE108474","GSE108474"),
  GSE50161=fit_model(meta$discovery & meta$roster_study=="GSE50161","GSE50161")
)
for (n in names(fits)) fwrite(fits[[n]], file.path(out,paste0(n,"_all_probes.tsv")), sep="\t")
focus <- rbindlist(lapply(fits, function(x) x[x$gene %in% gene, ]))
fwrite(focus,file.path(out,"signature_all_probes_by_analysis.tsv"),sep="\t")
primary <- fits$two_control_series[match(rep_gene$probe_id, fits$two_control_series$probe_id), ]
primary$gene_fdr <- p.adjust(primary$P.Value,"BH")
fwrite(primary,file.path(out,"control_series_gene_results.tsv"),sep="\t")
fwrite(primary[primary$gene %in% gene, ],file.path(out,"signature_gene_representatives.tsv"),sep="\t")
fwrite(rbindlist(lapply(names(fits),function(n) {
  x <- fits[[n]]
  sig <- x$adj.P.Val < .05 & abs(x$logFC)>=1
  data.frame(analysis=n,n_arrays=x$n_arrays[1], significant_probes=sum(sig),
             up=sum(sig & x$logFC>0), down=sum(sig & x$logFC<0),
             unique_unambiguous_symbols=length(unique(na.omit(x$gene[sig]))))
})),file.path(out,"limma_summary.tsv"),sep="\t")

# Factor-specific partial R² from nested fits on per-probe expression.
ii <- meta$discovery
z <- t(expr[,ii])
m <- droplevels(meta[ii, ])
study <- model.matrix(~ study,m)
condition <- model.matrix(~ condition,m)
both <- model.matrix(~ study+condition,m)
rss <- function(d) colSums(qr.resid(qr(d), z)^2)
rs <- rss(study); rc <- rss(condition); rb <- rss(both)
fwrite(data.frame(probe_id=rownames(expr),partial_r2_study=(rc-rb)/rc,
                  partial_r2_condition=(rs-rb)/rs),file.path(out,"variance_partition.tsv"),sep="\t")
# Residualize study while retaining the fitted condition effect.
adjusted <- removeBatchEffect(expr[,ii], batch=m$study, design=condition)
pc <- prcomp(t(adjusted), rank.=5)
raw_pc <- prcomp(t(expr[,ii]), rank.=5)
pca <- function(p, model) data.frame(file_name=m$file_name,study=m$study,condition=m$condition,
                                    model=model,PC1=p$x[,1],PC2=p$x[,2])
fwrite(rbind(pca(raw_pc,"RMA"),pca(pc,"study_adjusted_condition_preserved")),
       file.path(out,"pca_by_study_and_condition.tsv"),sep="\t")
fwrite(data.frame(model=rep(c("RMA","study_adjusted_condition_preserved"),each=5),
                  PC=rep(1:5,2), variance_fraction=c(raw_pc$sdev[1:5]^2/sum(raw_pc$sdev^2),
                  pc$sdev[1:5]^2/sum(pc$sdev^2))),file.path(out,"pca_variance.tsv"),sep="\t")
}
if (!("--enrichment-only" %in% commandArgs(trailingOnly=TRUE))) run_discovery_models()
primary <- fread(file.path(out,"control_series_gene_results.tsv"),data.table=FALSE)

files <- list.files(file.path(root,"data/external/major_revision"), pattern="^(NABA|HALLMARK|KEGG|REACTOME).*[.]gmt$",full.names=TRUE)
sets <- do.call(c,lapply(files,gmtPathways))
stopifnot(length(sets)>0,!anyDuplicated(names(sets)))
stats <- setNames(primary$t, primary$gene)
set.seed(5101)
gsea <- fgseaMultilevel(sets,stats,minSize=10,maxSize=1000,nproc=1,eps=0)
gsea[,leadingEdge:=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))]
fwrite(gsea,file.path(out,"ranked_gsea_curated_panel.tsv"),sep="\t")
ora <- lapply(c("up","down"),function(direction) {
  is_concordant <- if(direction=="up") primary$logFC>=1 else primary$logFC<=-1
  sel <- primary$gene_fdr<.05 & is_concordant
  hit <- primary$gene[sel]
  rbindlist(lapply(names(sets),function(s) {
    g <- intersect(sets[[s]],names(stats))
    if(length(g)<10) return(NULL)
    k <- length(intersect(g,hit))
    data.frame(direction=direction,pathway=s,overlap=k,set_size=length(g),eligible_background=length(stats),
               selected_size=length(hit),p=phyper(k-1,length(g),length(stats)-length(g),length(hit),lower.tail=FALSE),
               overlap_genes=paste(intersect(g,hit),collapse=";"))
  }))
})
ora <- rbindlist(ora); ora[,fdr:=p.adjust(p,"BH")]
fwrite(ora,file.path(out,"ora_curated_panel.tsv"),sep="\t")
cat("Completed study-adjusted discovery, sensitivity models and enrichment.\n")
