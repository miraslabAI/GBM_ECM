options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(data.table);library(survival)})
root <- file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
out <- file.path(root,"survival")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) && !identical(args, "--bulk-specific")) stop("Expected --bulk-specific or no argument")
bulk_specific <- length(args) > 0
rank_dir <- if (bulk_specific) file.path(out,"bulk_matched_null_inputs") else file.path(root,"bulk")
sets_dir <- if (bulk_specific) rank_dir else file.path(root,"nuclear")
prefix <- if (bulk_specific) "bulk_feature_matched_signature_survival" else "nucleus_matched_signature_survival"
sets <- fread(file.path(sets_dir,"random_signature_draws.tsv.gz"),select=c("pool","draw","genes"))
genelists <- strsplit(sets$genes,";",fixed=TRUE)

# Efficient score under an age/sex-adjusted Cox null with Breslow ties. The
# nuisance-information correction is applied to every signature column.
efficient_score <- function(y,C,X) {
  clinical <- coxph(y~C,ties="breslow")
  beta <- coef(clinical)
  risk <- exp(as.numeric(C%*%beta))
  event_times <- sort(unique(y[y[,2]==1,1]))
  U <- colSums(X[y[,2]==1,,drop=FALSE])
  UC <- colSums(C[y[,2]==1,,drop=FALSE])
  I <- numeric(ncol(X))
  Icc <- matrix(0,ncol(C),ncol(C))
  Icx <- matrix(0,ncol(C),ncol(X))
  for (t in event_times) {
    r <- y[,1]>=t
    deaths <- sum(y[,1]==t & y[,2]==1)
    weights <- risk[r]/sum(risk[r])
    xs <- X[r,,drop=FALSE]; cs <- C[r,,drop=FALSE]
    mx <- colSums(xs*weights)
    mc <- colSums(cs*weights)
    U <- U-deaths*mx
    UC <- UC-deaths*mc
    I <- I+deaths*(colSums(xs*xs*weights)-mx^2)
    Icc <- Icc+deaths*(crossprod(cs,cs*weights)-tcrossprod(mc))
    Icx <- Icx+deaths*(crossprod(cs,xs*weights)-outer(mc,mx))
  }
  inverse <- solve(Icc,Icx)
  adjusted_U <- U-as.numeric(UC%*%inverse)
  adjusted_I <- I-colSums(Icx*inverse)
  ifelse(adjusted_I > 1e-8,adjusted_U/sqrt(adjusted_I),NA_real_)
}

results <- all_null <- list()
for (name in c("TCGA","CGGA_325","CGGA_693")) {
  clinical <- fread(file.path(root,"bulk",paste0(name,"_clinical_scores_and_composition.tsv")),data.table=FALSE)
  rank <- fread(file.path(rank_dir,paste0(name,"_null_gene_ranks.tsv.gz")),data.table=FALSE)
  clinical <- clinical[clinical$strict_primary_IDHwt %in% TRUE & complete.cases(
    clinical[,c("os_days","os_event","age","male","ECM12_rank")]),]
  ix <- match(clinical$sample_key,rank$sample_key)
  stopifnot(!anyNA(ix),!anyDuplicated(clinical$sample_key))
  values <- as.matrix(rank[ix,-1])
  y <- Surv(clinical$os_days,clinical$os_event)
  C <- cbind(age10=clinical$age/10,male=clinical$male)
  for (group in unique(sets$pool)) {
    available <- which(sets$pool==group & vapply(genelists,function(z) all(z %in% colnames(values)),logical(1)))
    if (bulk_specific && (length(available) != nrow(sets) || length(available) < 1000L))
      stop("Incomplete shared bulk draw coverage for ", name)
    if(length(available)<1000) {
      results[[length(results)+1]] <- data.frame(cohort=name,pool=group,n=nrow(clinical),
        events=sum(clinical$os_event),valid_null=length(available),status="insufficient shared gene sets")
      next
    }
    s <- vapply(genelists[available],function(z) rowMeans(values[,z,drop=FALSE]),numeric(nrow(clinical)))
    stat <- efficient_score(y,C,cbind(clinical$ECM12_rank,s))
    null <- stat[-1]
    null_n <- sum(is.finite(null))
    if (bulk_specific && (!is.finite(stat[1]) || null_n < 1000L))
      stop("Insufficient finite score statistics for ", name)
    result <- data.frame(cohort=name,pool=group,n=nrow(clinical),events=sum(clinical$os_event),valid_null=null_n,
      ECM_score_z=stat[1],empirical_two_sided_p=(1+sum(abs(null)>=abs(stat[1]),na.rm=TRUE))/(null_n+1),
      signed_percentile=100*mean(null<=stat[1],na.rm=TRUE),status="evaluated")
    results[[length(results)+1]] <- result
    all_null[[length(all_null)+1]] <- data.frame(cohort=name,pool=group,draw=sets$draw[available],score_z=null)
  }
}
result <- rbindlist(results,fill=TRUE)
if("empirical_two_sided_p" %in% names(result))
  result[,BH_empirical:=p.adjust(empirical_two_sided_p,"BH")]
fwrite(result,file.path(out,paste0(prefix,"_null.tsv")),sep="\t")
if(length(all_null)) fwrite(rbindlist(all_null),file.path(out,paste0(prefix,"_draws.tsv.gz")),sep="\t")
if (bulk_specific) cat("Matched nulls were defined by shared bulk expression features.\n") else
  cat("Matched nulls were defined by nuclear features and filtered for shared bulk coverage.\n")
print(result)
