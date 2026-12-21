options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(data.table);library(survival);library(splines);library(glmnet)})
args <- commandArgs(trailingOnly=TRUE)
root_arg <- sub("^--root=","",grep("^--root=",args,value=TRUE))
boot_arg <- sub("^--bootstrap=","",grep("^--bootstrap=",args,value=TRUE))
root <- if(length(root_arg)) root_arg[1] else file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
nboot <- if(length(boot_arg)) as.integer(boot_arg[1]) else 1000L
stopifnot(is.finite(nboot),nboot>0)
out <- file.path(root,"survival")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cohorts <- c("TCGA","CGGA_325","CGGA_693")
base <- c("age10","male")
mods <- list(M1=base,M2=c(base,"ECM"),M3=c(base,"M17"),M4=c(base,"MES"),
             M5=c(base,"M17","MES"),M6=c(base,"vascular"),
             M7=c(base,"M17","MES","ECM"),M8=c(base,"M17","MES","vascular","ECM"))
forms <- function(terms) reformulate(terms,response="Surv(os_days,os_event)")
fit <- function(data, terms, x=FALSE) coxph(forms(terms), data=data, ties="efron",x=x,y=x)
standard <- function(x) {
  s <- sd(x,na.rm=TRUE)
  if(!is.finite(s) || s==0) return(rep(NA_real_,length(x)))
  (x-mean(x,na.rm=TRUE))/s
}

records <- missing <- effects <- performance <- ph <- resids <- nonlin <- stability <- vascular_sensitivity <- list()
samples <- clinical <- list()
for (name in cohorts) {
  x <- fread(file.path(root,"bulk",paste0(name,"_clinical_scores_and_composition.tsv")),data.table=FALSE)
  x$age10 <- x$age/10
  # The fitted Other fraction often equals zero. Contrast vascular RNA
  # against its full complement and keep the Other-denominator fit as sensitivity.
  x$vascular_vs_other <- x$vascular
  fraction <- x$Vascular_RNA_fraction
  stopifnot(all(is.na(fraction) | (is.finite(fraction) & fraction>=0 & fraction<=1+1e-10)))
  fraction <- pmin(fraction,1)
  x$vascular <- log((fraction+1e-4)/(1-fraction+1e-4))
  for (scope in c("primary_IDHwt_adult","historical_histology")) {
    d <- if (scope=="primary_IDHwt_adult") x[x$strict_primary_IDHwt %in% TRUE,] else x
    d$ECM <- standard(d$ECM12_rank)
    d$M17 <- standard(d$M17_rank)
    d$MES <- standard(d$Verhaak_MES_rank)
    vars <- unique(unlist(mods))
    complete <- complete.cases(d[,c("os_days","os_event",vars)])
    if(scope=="primary_IDHwt_adult") {
      samples[[name]] <- d[complete,]
      clinical[[name]] <- d
    }
    availability <- intersect(c(vars,"radio","chemo","mgmt","ABSOLUTE_purity"),names(d))
    missing[[length(missing)+1]] <- data.frame(cohort=name,scope=scope,variable=availability,
      missing=vapply(availability,function(k) sum(is.na(d[[k]]) | d[[k]]==""),integer(1)),total=nrow(d))
    records[[length(records)+1]] <- rbindlist(lapply(c(TRUE,FALSE),function(flag) {
      s <- d[complete==flag,]
      data.frame(cohort=name,scope=scope,common_complete_case=flag,n=nrow(s),events=sum(s$os_event),
        age_median=if(nrow(s)) median(s$age,na.rm=TRUE) else NA,
        female=if(nrow(s)) sum(s$male==0,na.rm=TRUE) else NA)
    }))
    common <- d[complete,]
    if(sum(common$os_event)<40) next
    if (all(is.finite(common$vascular_vs_other))) {
      for (key in c("M6","M8")) {
        for (predictor in c("vascular_vs_other","Vascular_RNA_fraction")) {
          alt <- fit(common,sub("^vascular$",predictor,mods[[key]]))
          c_alt <- summary(alt)
          keep <- rownames(c_alt$coefficients) %in% c(predictor,"ECM")
          vascular_sensitivity[[length(vascular_sensitivity)+1]] <- data.frame(
            cohort=name,scope=scope,model=key,vascular_predictor=predictor,
            n=nrow(common),events=sum(common$os_event),
            term=rownames(c_alt$coefficients)[keep],
            HR=c_alt$conf.int[keep,"exp(coef)"],lo=c_alt$conf.int[keep,"lower .95"],
            hi=c_alt$conf.int[keep,"upper .95"],p=c_alt$coefficients[keep,"Pr(>|z|)"])
        }
      }
    }
    xm <- as.matrix(common[,mods$M8])
    scale_x <- scale(xm)
    vifs <- diag(solve(cor(xm)))
    stability[[length(stability)+1]] <- data.frame(cohort=name,scope=scope,term=names(vifs),VIF=vifs,
      condition_index=max(svd(scale_x,nu=0,nv=0)$d)/min(svd(scale_x,nu=0,nv=0)$d))
    for (key in names(mods)) {
      f <- fit(common,mods[[key]],TRUE)
      z <- summary(f)
      coef <- as.data.frame(z$coefficients)
      ci <- as.data.frame(z$conf.int)
      effects[[length(effects)+1]] <- data.frame(cohort=name,scope=scope,model=key,
        n=nrow(common),events=sum(common$os_event),term=rownames(coef),logHR=coef$coef,
        SE=coef[["se(coef)"]],HR=ci[["exp(coef)"]],lo=ci[["lower .95"]],hi=ci[["upper .95"]],
        p=coef[["Pr(>|z|)"]])
      p_test <- cox.zph(f,transform="km")$table
      ph[[length(ph)+1]] <- data.frame(cohort=name,scope=scope,model=key,term=rownames(p_test),p_test)
      cd <- concordance(f)
      # Uno weighting through a fixed 730-day horizon; no value with inadequate follow-up.
      enough <- sum(common$os_days>730)>=10 && sum(common$os_days<=730 & common$os_event==1)>=10
      uno <- if(enough) concordance(f,timewt="n/G2",ymax=730)$concordance else NA_real_
      performance[[length(performance)+1]] <- data.frame(cohort=name,scope=scope,model=key,
        n=nrow(common),events=sum(common$os_event),Harrell=cd$concordance,Harrell_se=sqrt(cd$var),Uno_730=uno,
        logLik=as.numeric(logLik(f)),df=attr(logLik(f),"df"))
      if (scope=="primary_IDHwt_adult" && key %in% c("M2","M7","M8")) {
        ri <- residuals(f,type="dfbeta")
        resids[[length(resids)+1]] <- data.frame(cohort=name,model=key,sample=common$sample_key,
             martingale=residuals(f,type="martingale"),
             ECM_df_beta=ri[,match("ECM",names(coef(f)))])
      }
    }
    lin <- fit(common,mods$M8)
    spl <- fit(common,c(setdiff(mods$M8,"ECM"),"ns(ECM, df=3)"))
    lr <- 2*(as.numeric(logLik(spl))-as.numeric(logLik(lin)))
    nonlin[[length(nonlin)+1]] <- data.frame(cohort=name,scope=scope,LR=lr,df=2,p=pchisq(lr,2,lower.tail=FALSE))
    if(scope!="primary_IDHwt_adult") next
    med <- common[1,mods$M8,drop=FALSE]
    for (term in names(med)) med[[term]] <- median(common[[term]])
    grid <- seq(quantile(common$ECM,.05),quantile(common$ECM,.95),length.out=101)
    nd <- med[rep(1,length(grid)),]; nd$ECM <- grid
    # Compare the predicted curve to ECM = 0 with identical other covariates.
    ref <- med; ref$ECM <- 0
    tt <- delete.response(terms(spl)); design <- model.matrix(tt,nd)[,names(coef(spl)),drop=FALSE]
    ref <- model.matrix(tt,ref)[,names(coef(spl)),drop=FALSE]
    dm <- sweep(design,2,as.numeric(ref),"-")
    eta <- as.numeric(dm %*% coef(spl))
    se <- sqrt(rowSums((dm %*% vcov(spl))*dm))
    fwrite(data.frame(ECM_SD=grid,HR=exp(eta),lo=exp(eta-1.96*se),hi=exp(eta+1.96*se)),
           file.path(out,paste0(name,"_spline.tsv")),sep="\t")
    set.seed(5810)
    fold <- integer(nrow(common))
    for (event in c(0,1)) {
      idx <- which(common$os_event==event)
      fold[idx] <- sample(rep(1:5,length.out=length(idx)))
    }
    cv <- cv.glmnet(xm,Surv(common$os_days,common$os_event),family="cox",alpha=0,foldid=fold)
    ridge <- as.matrix(coef(cv,s="lambda.1se"))
    fwrite(data.frame(term=rownames(ridge),coefficient=ridge[,1],lambda=cv$lambda.1se),
           file.path(out,paste0(name,"_ridge_coefficients.tsv")),sep="\t")

    extra <- intersect(c("radio","chemo","mgmt","ABSOLUTE_purity"),names(d))
    if(length(extra)) {
      for(term in extra) if(!is.numeric(d[[term]])) d[[term]] <- factor(d[[term]])
      keep <- complete.cases(d[,c("os_days","os_event",mods$M8,extra)])
      ext <- droplevels(d[keep,])
      if(sum(ext$os_event)>=5*(length(mods$M8)+length(extra))) {
        fm <- fit(ext,c(mods$M8,extra),TRUE)
        cf <- summary(fm)$coef
        ci <- summary(fm)$conf.int
        fwrite(data.frame(term=rownames(cf),n=nrow(ext),events=sum(ext$os_event),cf,ci,check.names=FALSE),
               file.path(out,paste0(name,"_extended_clinical_model.tsv")),sep="\t")
        fwrite(as.data.frame(cox.zph(fm)$table),file.path(out,paste0(name,"_extended_PH.tsv")),sep="\t",row.names=TRUE)
      }
    }
  }
}

tables <- list(eligibility=records,missingness=missing,cox=effects,model_apparent_performance=performance,
          schoenfeld=ph,patient_residual_diagnostics=resids,nonlinearity=nonlin,model_collinearity=stability,
          vascular_parameterization_sensitivity=vascular_sensitivity)
for (name in names(tables))
  fwrite(rbindlist(tables[[name]],fill=TRUE),file.path(out,paste0(name,".tsv")),sep="\t")
metrics <- rbindlist(performance)
comparisons <- merge(metrics[model=="M7"],metrics[model=="M5"],by=c("cohort","scope"),suffixes=c("_new","_base"))
comparisons[, LR:=2*(logLik_new-logLik_base)]
comparisons[, p:=pchisq(LR,df_new-df_base,lower.tail=FALSE)]
fwrite(comparisons,file.path(out,"common_case_nested_likelihood.tsv"),sep="\t")

combine_survival <- function(data) {
  k <- nrow(data); y <- data$logHR; v <- data$SE^2
  inverse <- function(tau2) 1/(v+tau2)
  loss <- function(tau2) {
    w <- inverse(tau2); center <- weighted.mean(y,w)
    sum(log(v+tau2))+log(sum(w))+sum(w*(y-center)^2)
  }
  upper <- max(1,10*var(y),10*max(v))
  re <- optimize(loss,c(0,upper))$minimum
  if(loss(0)<=loss(re)) re <- 0
  w0 <- inverse(0)
  q <- sum(w0*(y-weighted.mean(y,w0))^2)
  dl <- max(0,(q-(k-1))/(sum(w0)-sum(w0^2)/sum(w0)))
  rbindlist(lapply(c("REML_normal","REML_modified_Hartung_Knapp","fixed","DL_normal"),function(method) {
    tau2 <- switch(method,fixed=0,DL_normal=dl,re)
    w <- inverse(tau2); mean <- weighted.mean(y,w); se <- sqrt(1/sum(w)); critical <- qnorm(.975)
    if(method=="REML_modified_Hartung_Knapp") {
      se <- se*sqrt(max(1,sum(w*(y-mean)^2)/(k-1)))
      critical <- qt(.975,k-1)
    }
    data.frame(method=method,k=k,tau2=tau2,I2=max(0,(q-(k-1))/max(q,.Machine$double.eps))*100,
               HR=exp(mean),lo=exp(mean-critical*se),hi=exp(mean+critical*se))
  }))
}
main_ecm <- rbindlist(effects)[scope=="primary_IDHwt_adult" & model %in% c("M2","M7","M8") & term=="ECM"]
each_model <- split(main_ecm,main_ecm$model)
summary_meta <- rbindlist(lapply(each_model,function(e) {
  if(nrow(e)<3) return(NULL)
  rbindlist(lapply(c("none",sort(e$cohort)),function(omit) {
    data.frame(model=e$model[1],omitted=omit,combine_survival(e[e$cohort!=omit]))
  }))
}))
fwrite(summary_meta,file.path(out,"meta_analysis_sensitivity.tsv"),sep="\t")

# External transfer: ranks use one fixed transcript universe. Score centering
# and scaling are estimated on TCGA pairs only and then applied to each target.
transport_vars <- list(clinical=base,comparators=c(base,"M17","MES"),plus_ECM=c(base,"M17","MES","ECM"))
freeze <- function(train,target) {
  for (key in c("ECM","M17","MES")) {
    source <- c(ECM="ECM12_rank",M17="M17_rank",MES="Verhaak_MES_rank")[[key]]
    mu <- mean(train[[source]]); sd <- sd(train[[source]])
    train[[key]] <- (train[[source]]-mu)/sd
    target[[key]] <- (target[[source]]-mu)/sd
  }
  list(train=train,target=target)
}
td_auc <- function(subjects,risk,threshold) {
  cases <- which(subjects$os_days<=threshold & subjects$os_event==1)
  controls <- which(subjects$os_days>threshold)
  if(min(length(cases),length(controls))<10) return(NA_real_)
  km <- survfit(Surv(os_days,1-os_event)~1,data=subjects)
  G <- c(1,km$surv)
  gc <- G[1+findInterval(subjects$os_days[cases],km$time,left.open=TRUE)]
  gt <- G[1+findInterval(threshold,km$time)]
  if (any(gc<=.05) || gt<=.05) return(NA_real_)
  dif <- outer(risk[cases],risk[controls],"-")
  weighted.mean(rowMeans((dif>0)+0.5*(dif==0)),1/gc)
}
point <- function(train,target) {
  x <- freeze(train,target)
  lp <- lapply(transport_vars,function(terms) {
    f <- fit(x$train,terms)
    coefficients <- coef(f)
    if (any(!is.finite(coefficients))) stop("Non-estimable TCGA transfer coefficient")
    as.numeric(as.matrix(x$target[,names(coefficients),drop=FALSE])%*%coefficients)
  })
  metric <- function(risk,uno=FALSE) {
    concordance(Surv(os_days,os_event)~risk,data=target,reverse=TRUE,
                timewt=if(uno)"n/G2" else "n",ymax=if(uno)730 else NULL)$concordance
  }
  h <- vapply(lp,metric,numeric(1))
  if(sum(target$os_days>730)>=10 && sum(target$os_event==1 & target$os_days<=730)>=10) {
    u <- vapply(lp,metric,numeric(1),uno=TRUE)
  } else u <- rep(NA_real_,3)
  auc <- unlist(lapply(c(365.25,547.875,730.5),function(t) {
    value <- vapply(lp,function(risk) td_auc(target,risk,t),numeric(1))
    months <- round(t/30.4375)
    setNames(c(value,unname(value[3]-value[2])),
             paste0(c("AUC_clinical_","AUC_benchmark_","AUC_full_","delta_AUC_"),months,"m"))
  }))
  c(Harrell_base=unname(h[1]),Harrell_benchmark=unname(h[2]),Harrell_full=unname(h[3]),delta_Harrell=unname(h[3]-h[2]),
    Uno730_base=unname(u[1]),Uno730_benchmark=unname(u[2]),Uno730_full=unname(u[3]),delta_Uno730=unname(u[3]-u[2]),auc)
}

set.seed(5820)
transfer <- list()
for(name in c("CGGA_325","CGGA_693")) {
  train <- samples$TCGA
  target <- samples[[name]]
  estimate <- point(train,target)
  boot <- replicate(nboot,tryCatch(point(train[sample(nrow(train),replace=TRUE),],
                target[sample(nrow(target),replace=TRUE),]),error=function(e)rep(NA_real_,length(estimate))))
  bound <- t(apply(boot,1,function(x) if(sum(is.finite(x))>=.8*nboot) quantile(x,c(.025,.975),na.rm=TRUE) else c(NA,NA)))
  transfer[[name]] <- data.frame(target=name,n=nrow(target),events=sum(target$os_event),metric=names(estimate),
    value=as.numeric(estimate),ci_low=bound[,1],ci_high=bound[,2],valid_boot=rowSums(is.finite(boot)),planned_boot=nboot)
}
fwrite(rbindlist(transfer),file.path(out,"frozen_TCGA_transfer.tsv"),sep="\t")
writeLines(c("Primary M6/M8 vascular term: log((vascular RNA fraction + 0.0001)/(all remaining RNA fractions + 0.0001)).",
             "Sensitivity terms on the same cases: vascular relative to the fitted Other component and untransformed vascular RNA fraction.",
             "These are reference-estimated relative RNA fractions."),file.path(out,"vascular_parameterization.txt"))
print(rbindlist(transfer))
