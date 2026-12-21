options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(data.table); library(edgeR); library(limma); library(lme4)})

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
path <- file.path(root,"results/major_revision/nuclear")
run_pseudobulk <- function() {
meta <- fread(file.path(path,"site_library_metadata.tsv"),data.table=FALSE)
genes <- fread(file.path(path,"pseudobulk_gene_map.tsv"),data.table=FALSE)
lock <- fread(file.path(root,"results/reanalysis/phase0_definition_lock/signature_definition_final.tsv"))$gene
all <- fread(file.path(path,"site_raw_counts.tsv.gz"),data.table=FALSE)
stopifnot(identical(all$library_index,meta$library_index),
          identical(names(all)[-1],genes$ENSEMBL),!anyDuplicated(genes$ENSEMBL))
take <- meta$group %in% c("Malignant","MES_strict","Endothelial","Pericytes","Myeloid")
meta <- meta[take,]
counts <- t(as.matrix(all[take,-1]))
rm(all); invisible(gc())
stopifnot(all(is.finite(counts)),all(counts>=0),all(counts==floor(counts)))
rownames(counts) <- genes$ENSEMBL
colnames(counts) <- as.character(meta$library_index)
outputs <- list()
diagnostics <- list()

for (ref in c("Malignant","MES_strict")) for (target in c("Endothelial","Pericytes","Myeloid")) {
  a <- meta[meta$group==target & meta$n_cells>=10,]
  b <- meta[meta$group==ref & meta$n_cells>=10,]
  p <- merge(a,b,by=c("donor","site"),suffixes=c("_a","_b"),sort=TRUE)
  if (length(unique(p$donor))<5) next
  # Donor model sums counts over only the matched sites contributing to each arm.
  arr <- cbind(counts[, as.character(p$library_index_b),drop=FALSE],
               counts[, as.character(p$library_index_a),drop=FALSE])
  donor_site <- data.frame(donor=factor(rep(p$donor,2)),site=factor(rep(p$site,2)),
                           side=factor(rep(c("reference","target"),each=nrow(p)),levels=c("reference","target")))
  group <- interaction(donor_site$donor,donor_site$side,drop=TRUE)
  agg <- t(rowsum(t(arr),group,reorder=FALSE))
  samples <- donor_site[match(colnames(agg),group),c("donor","side")]
  stopifnot(all(table(samples$donor,samples$side)==1))
  design <- model.matrix(~ donor + side,samples)
  y <- DGEList(agg)
  accepted <- filterByExpr(y,group=samples$side)
  y <- calcNormFactors(y[accepted,,keep.lib.sizes=FALSE],method="TMM")
  fit <- glmQLFit(y,design,robust=TRUE)
  tt <- topTags(glmQLFTest(fit,coef="sidetarget"),n=Inf,sort.by="none")$table
  tt$ENSEMBL <- rownames(tt)
  outputs[[length(outputs)+1]] <- data.frame(target=target,reference=ref,model="paired_donor_edgeR_QL",
                                                  n_donors=length(unique(p$donor)),n_sites=nrow(p),tt)
  # Site-level pseudobulks are paired before inference. Equal site weights give
  # one averaged logCPM contrast per donor. limma moderates variance across genes.
  yy <- DGEList(arr)
  keep <- filterByExpr(yy,group=donor_site$side)
  yy <- calcNormFactors(yy[keep,,keep.lib.sizes=FALSE],method="TMM")
  logc <- cpm(yy,log=TRUE,prior.count=2)
  n <- nrow(p)
  diff <- logc[,n+seq_len(n),drop=FALSE]-logc[,seq_len(n),drop=FALSE]
  donor_means <- t(rowsum(t(diff),p$donor,reorder=TRUE) / as.numeric(table(p$donor)))
  model <- eBayes(lmFit(donor_means,matrix(1,ncol(donor_means),1)),robust=TRUE)
  tt <- topTable(model,coef=1,number=Inf,sort.by="none",confint=TRUE)
  outputs[[length(outputs)+1]] <- data.frame(target=target,reference=ref,model="site_paired_donor_equal_limma",
     n_donors=ncol(donor_means),n_sites=n,logFC=tt$logFC,logCPM=rowMeans(logc)[rownames(tt)],F=tt$t^2,
     PValue=tt$P.Value,FDR=tt$adj.P.Val,ENSEMBL=rownames(tt),CI.L=tt$CI.L,CI.R=tt$CI.R)
  diagnostics[[length(diagnostics)+1]] <- data.frame(target=target,reference=ref,
     n_donors=ncol(donor_means),n_sites=n,donor_QL_genes=sum(accepted),paired_site_genes=sum(keep))
}
effects <- rbindlist(outputs,fill=TRUE)
effects <- merge(effects,genes,by="ENSEMBL",all.x=TRUE,sort=FALSE)
fwrite(effects,file.path(path,"pseudobulk_all_genes.tsv.gz"),sep="\t")
focus <- effects[SYMBOL %in% lock]
focus[, BH_ECM12_vascular_family:=NA_real_]
focus[reference=="Malignant" & target %in% c("Endothelial","Pericytes"), 
      BH_ECM12_vascular_family:=p.adjust(PValue,"BH",n=24),by=model]
fwrite(focus,file.path(path,"pseudobulk_ECM12_genes.tsv"),sep="\t")
fwrite(rbindlist(diagnostics),file.path(path,"pseudobulk_model_denominators.tsv"),sep="\t")
print(rbindlist(diagnostics))
}
if (!("--mixed-only" %in% commandArgs(trailingOnly=TRUE))) run_pseudobulk()

sites <- fread(file.path(path,"paired_site_scores.tsv"))
mixed <- list()
for (method_name in unique(sites$method)) for (target in c("Endothelial","Pericytes")) {
  target_name <- target
  ss <- sites[method==method_name & target==target_name & reference=="Malignant"]
  ss[, effective_n := 1/(1/target_cells+1/reference_cells)]
  ss[, precision := pmin(effective_n,quantile(effective_n,.95))]
  for (weight in c("equal_site","capped_harmonic_nuclei")) {
    ww <- if(weight=="equal_site") rep(1,nrow(ss)) else ss$precision / mean(ss$precision)
    mod <- lmer(difference ~ 1 + (1|donor),data=ss,weights=ww,REML=TRUE)
    est <- unname(fixef(mod)[1])
    se <- sqrt(vcov(mod)[1,1])
    n_donor <- uniqueN(ss$donor)
    ci <- est+c(-1,1)*qt(.975,n_donor-1)*se
    mixed[[length(mixed)+1]] <- data.frame(method=method_name,compartment=target,weight=weight,
       n_sites=nrow(ss),n_donors=n_donor,estimate=est,se=se,ci_low=ci[1],ci_high=ci[2],
       p_t_approx=2*pt(-abs(est/se),df=n_donor-1),singular=isSingular(mod))
  }
}
fwrite(rbindlist(mixed),file.path(path,"paired_site_mixed_models.tsv"),sep="\t")
print(rbindlist(mixed))
