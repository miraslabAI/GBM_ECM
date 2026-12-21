options(stringsAsFactors=FALSE)
root <- 'E:/momayez'
qc <- file.path(root,'results/reanalysis/baseline_qc')
out <- file.path(root,'results/reanalysis/independent_microenvironment')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(Biobase);library(limma);library(AnnotationDbi);library(hgu133plus2.db);library(ggplot2)})
load(file.path(qc,'rma_expression_set.RData'))
expr <- exprs(norm_eset); pheno <- pData(norm_eset); pheno$condition <- factor(pheno$condition,levels=c('healthy','patient')); pheno$study <- factor(pheno$study)
symbols <- unname(mapIds(hgu133plus2.db,keys=rownames(expr),keytype='PROBEID',column='SYMBOL',multiVals='first')); keep <- !is.na(symbols)&symbols!=''; expr <- expr[keep,,drop=FALSE]; symbols <- symbols[keep]
pv <- apply(expr,1,var,na.rm=TRUE); reps <- unlist(lapply(split(seq_along(symbols),symbols),function(i)i[which.max(pv[i])]),use.names=FALSE); gene_expr <- expr[reps,,drop=FALSE]; rownames(gene_expr) <- symbols[reps]
signature <- c('MMP2','FN1','MMP9','ITGB1','PXDN','COL1A1','SPP1','SPARC','TIMP1','TIMP2','VIM','CHI3L1')
markers <- list(astrocyte=c('GFAP','AQP4','SLC1A3','ALDH1L1','SOX9','GJA1'),neuron=c('SNAP25','SYT1','RBFOX3','NEFL','TUBB3','MAP2'),endothelial=c('PECAM1','VWF','EMCN','KDR','ENG','CLDN5','RAMP2'),macrophage_microglia=c('AIF1','C1QA','C1QB','C1QC','C3','TYROBP','CSF1R','PTPRC'),oligodendrocyte=c('MBP','PLP1','OLIG1','OLIG2','MAG','MOBP','CLDN11'),tumor_like_mesenchymal=c('SOX2','EGFR','OLIG2','GFAP','NES','PDGFRA','CD44','SERPINE1','TGFBI'),mesenchymal_state=c('CCL2','CXCL8','TGFB1','SERPINE1','CD44','RELB','STAT3','TGFBI'))
score_set <- function(g){p <- intersect(g,rownames(gene_expr)); if(length(p)<2)return(list(score=rep(NA_real_,ncol(gene_expr)),present=p)); z <- t(scale(t(gene_expr[p,,drop=FALSE]))); list(score=colMeans(z,na.rm=TRUE),present=p)}
scores <- data.frame(file_name=colnames(gene_expr),condition=pheno$condition,study=pheno$study)
coverage <- data.frame()
for(n in names(markers)){r <- score_set(markers[[n]]); scores[[n]] <- r$score; coverage <- rbind(coverage,data.frame(score=n,requested_markers=length(markers[[n]]),observed_markers=length(r$present),observed_marker_genes=paste(r$present,collapse=';')))}
present <- intersect(signature,rownames(gene_expr)); z <- t(scale(t(gene_expr[present,,drop=FALSE]))); scores$ecm_mmp2_signature <- colMeans(z,na.rm=TRUE)
for(g in intersect(c('MMP2','FN1','MMP9','CXCL8'),rownames(gene_expr)))scores[[paste0('expression_',g)]] <- as.numeric(gene_expr[g,])
write.table(scores,file.path(out,'sample_independent_marker_scores.tsv'),sep='\t',quote=FALSE,row.names=FALSE); write.table(coverage,file.path(out,'independent_marker_coverage.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
patient <- scores[scores$condition=='patient',,drop=FALSE]
adj <- do.call(rbind,lapply(names(markers),function(n){a <- residuals(lm(patient[[n]]~patient$study)); b <- residuals(lm(patient$ecm_mmp2_signature~patient$study)); ct <- cor.test(a,b,method='spearman',exact=FALSE); data.frame(score=n,n_patient=nrow(patient),study_adjusted_spearman_ecm=unname(ct$estimate),study_adjusted_p=ct$p.value)})); adj$fdr <- p.adjust(adj$study_adjusted_p,'BH'); write.table(adj,file.path(out,'independent_patient_study_adjusted_ecm_associations.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
partial <- do.call(rbind,lapply(names(markers),function(n){outrow <- data.frame(score=n,n_patient=nrow(patient)); for(g in c('MMP2','FN1','MMP9')){v <- paste0('expression_',g); a <- residuals(lm(patient[[n]]~patient$study)); b <- residuals(lm(patient[[v]]~patient$study)); ct <- cor.test(a,b,method='spearman',exact=FALSE); outrow[[paste0('partial_rho_',g)]] <- unname(ct$estimate); outrow[[paste0('partial_p_',g)]] <- ct$p.value}; outrow})); write.table(partial,file.path(out,'independent_marker_gene_partial_associations.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
long <- rbind(data.frame(score='ecm_mmp2_signature',value=scores$ecm_mmp2_signature,condition=scores$condition),do.call(rbind,lapply(names(markers),function(n)data.frame(score=n,value=scores[[n]],condition=scores$condition))) )
p <- ggplot(long,aes(condition,value,fill=condition))+geom_boxplot(outlier.shape=NA,alpha=.75)+geom_jitter(width=.12,size=.45,alpha=.3)+facet_wrap(~score,scales='free_y')+theme_bw(base_size=10)+theme(legend.position='none')+labs(title='Independent marker-based microenvironment and state scores',x=NULL,y='Within-gene standardized score'); ggsave(file.path(out,'independent_marker_scores_by_condition.png'),p,width=12,height=8,dpi=180)
writeLines(c(paste0('arrays\t',ncol(gene_expr)),paste0('patient_arrays\t',sum(scores$condition=='patient')),paste0('healthy_arrays\t',sum(scores$condition=='healthy')),paste0('signature_genes_present\t',length(present)),'marker_overlap_policy\tAll ECM/MMP2 signature genes removed from independent marker panels','interpretation\tIndependent marker-based state scores; not formal deconvolution or definitive cell origin'),file.path(out,'independent_microenvironment_summary.tsv'))
message('Completed. Outputs written to: ',out)
