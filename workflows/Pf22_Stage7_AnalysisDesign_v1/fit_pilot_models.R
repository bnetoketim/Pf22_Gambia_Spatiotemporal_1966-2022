# Stage 7 exploratory model-fitting. Base R only; never changes source files.
# No published inference is warranted without reviewing confounding, data quality,
# genetic population structure, dispersion, marker evidence and the analysis plan.
args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args) >= 1L) normalizePath(path.expand(args[[1]]), mustWork=TRUE) else normalizePath(path.expand('~/Documents/non_conventional_manuscript/plasmodium'),mustWork=TRUE)
out <- if (length(args) >= 2L) normalizePath(path.expand(args[[2]]),mustWork=TRUE) else file.path(root,'Pf22_Stage7_AnalysisDesign_v1','results')
scenarios <- c('GT_recorded','GT_DP5','GT_DP10')
types <- c('PURE_GT','INCLUSIVE_ALT_CARRIER')
read_tsv <- function(path) read.delim(path,sep='\t',header=TRUE,check.names=FALSE,stringsAsFactors=FALSE,quote='',comment.char='')
keycols <- c('gene_id','gene_symbol','chrom','pos','ref','alt','effect','amino_acid_change','protein_change','scenario')
make_key <- function(df) do.call(paste,c(df[c('gene_id','chrom','pos','ref','alt','scenario')],sep=':'))
pfit <- function(dat,type,kind) {
  d <- dat
  if (type=='PURE_GT') {
    d$success <- d$n_alt_only
    d$failure <- d$n_ref_only
  } else {
    d$success <- d$n_alt_only+d$n_mixed
    d$failure <- d$n_ref_only
  }
  d <- d[(d$success+d$failure)>0,,drop=FALSE]
  # Missing samples are NOT assigned to the reference class.
  if (kind=='MODERN') {
    n_year <- length(unique(d$year))
    n_reg <- length(unique(d$region))
    if(n_year<3L||n_reg<2L||sum(d$success)<10||sum(d$failure)<10) return(list(status='INSUFFICIENT_AFTER_STRATUM_RESTRICTION'))
    d$year_decade <- (d$year-2018)/10
    d$region <- factor(d$region)
    f <- cbind(success,failure) ~ year_decade + region
    f0 <- cbind(success,failure) ~ region
    term <- 'year_decade'
  } else {
    n_year <- length(unique(d$year))
    n_reg <- length(unique(d$region))
    if(n_reg<3L||sum(d$success)<10||sum(d$failure)<10) return(list(status='INSUFFICIENT_2019_REGIONS'))
    d$region<-factor(d$region)
    f <- cbind(success,failure) ~ region
    f0 <- cbind(success,failure) ~ 1
    term <- NULL
  }
  warn <- character(0)
  fit <- withCallingHandlers(tryCatch(glm(f,family=binomial(link='logit'),data=d,control=glm.control(maxit=100)),error=function(e)e),warning=function(w){warn <<- c(warn,conditionMessage(w));invokeRestart('muffleWarning')})
  if(inherits(fit,'error'))return(list(status=paste0('MODEL_ERROR: ',conditionMessage(fit))))
  if(!isTRUE(fit$converged)||fit$rank<length(coef(fit)))return(list(status='NONCONVERGENT_OR_RANK_DEFICIENT'))
  if(any(!is.finite(coef(fit))))return(list(status='NONFINITE_COEFFICIENT'))
  if(any(fitted(fit)<1e-6|fitted(fit)>1-1e-6))return(list(status='FITTED_NEAR_BOUNDARY_SEPARATION_RISK'))
  if(any(grepl('fitted probabilities numerically|did not converge',warn,ignore.case=TRUE)))return(list(status='WARNING_SEPARATION_RISK'))
  reduced <- tryCatch(glm(f0,family=binomial(link='logit'),data=d,control=glm.control(maxit=100)),error=function(e)e)
  if(inherits(reduced,'error')||!isTRUE(reduced$converged))return(list(status='REDUCED_MODEL_UNSTABLE'))
  lrt <- as.numeric(deviance(reduced)-deviance(fit)); df <- as.numeric(df.residual(reduced)-df.residual(fit))
  if(!is.finite(lrt)||df<=0||lrt < -1e-5)return(list(status='MODEL_COMPARISON_INVALID'))
  p <- pchisq(max(0,lrt),df=df,lower.tail=FALSE)
  ci <- c(NA_real_,NA_real_); or <- NA_real_; b <- NA_real_; se <- NA_real_
  if(kind=='MODERN') {
    b <- unname(coef(fit)[term]); se <- unname(sqrt(diag(vcov(fit)))[term]);
    if(!is.finite(b)||!is.finite(se)||se<=0) return(list(status='NONFINITE_TEMPORAL_SE'))
    or <- exp(b);ci<-exp(b+c(-1.96,1.96)*se)
  }
  list(status='PILOT_MODEL_FITTED',p=p,or=or,lo=ci[1],hi=ci[2],beta=b,se=se,df=df,
       n_strata=nrow(d),n_years=n_year,n_regions=n_reg,n_alt=sum(d$success),n_ref=sum(d$failure),n_total=sum(d$success+d$failure),
       overdispersion=ifelse(df.residual(fit)>0,sum(residuals(fit,type='pearson')^2)/df.residual(fit),NA_real_),warning=paste(unique(warn),collapse=' | '))
}
model_family <- function(fname, kind) {
  path <- file.path(out,fname)
  d <- read_tsv(path)
  if(nrow(d)==0)stop('No model strata in ',path)
  d$pos <- as.integer(d$pos)
  for(c in c('year','n_samples','n_called','n_ref_only','n_alt_only','n_mixed','n_alt_carrier','n_pure_called')) d[[c]]<-as.integer(d[[c]])
  if(any(d$n_ref_only+d$n_alt_only+d$n_mixed!=d$n_called))stop('Stage7 model input genotype categories do not sum')
  d$key<-make_key(d)
  spl<-split(d, d$key)
  rows<-list();j<-0L
  for(k in names(spl)){
    site<-spl[[k]];one<-site[1L,keycols,drop=FALSE]
    for(t in types){
      j<-j+1L
      r<-pfit(site,t,kind)
      rows[[j]]<-data.frame(one,model_family=kind,genotype_definition=t,status=r$status,
        n_input_strata=nrow(site),n_model_strata=ifelse(is.null(r$n_strata),NA,r$n_strata),
        n_model_years=ifelse(is.null(r$n_years),NA,r$n_years),n_model_regions=ifelse(is.null(r$n_regions),NA,r$n_regions),
        n_alt_class=ifelse(is.null(r$n_alt),NA,r$n_alt),n_ref_class=ifelse(is.null(r$n_ref),NA,r$n_ref),
        n_model_called=ifelse(is.null(r$n_total),NA,r$n_total),
        odds_ratio_per_decade=ifelse(is.null(r$or),NA,r$or),or95_lower=ifelse(is.null(r$lo),NA,r$lo),or95_upper=ifelse(is.null(r$hi),NA,r$hi),
        beta_per_decade=ifelse(is.null(r$beta),NA,r$beta),se_beta=ifelse(is.null(r$se),NA,r$se),
        exploratory_LRT_p=ifelse(is.null(r$p),NA,r$p), exploratory_LRT_df=ifelse(is.null(r$df),NA,r$df),
        pearson_dispersion=ifelse(is.null(r$overdispersion),NA,r$overdispersion),
        fit_warnings=ifelse(is.null(r$warning),'',r$warning),stringsAsFactors=FALSE)
    }
  }
  res<-do.call(rbind,rows)
  res$exploratory_BH_q<-NA_real_
  for(sc in scenarios)for(t in types){
    ix<-which(res$scenario==sc & res$genotype_definition==t & res$status=='PILOT_MODEL_FITTED' & is.finite(res$exploratory_LRT_p))
    if(length(ix)>0)res$exploratory_BH_q[ix]<-p.adjust(res$exploratory_LRT_p[ix],method='BH')
  }
  res<-res[order(res$gene_id,res$pos,res$ref,res$alt,res$scenario,res$genotype_definition),]
  outname<-if(kind=='MODERN')'06_pilot_2014_2022_adjusted_temporal_models.tsv' else '07_pilot_2019_regional_heterogeneity.tsv'
  write.table(res,file=file.path(out,outname),sep='\t',quote=FALSE,row.names=FALSE,na='')
  res
}
modern<-model_family('03_model_strata_modern_2014_2022.tsv','MODERN')
regional<-model_family('04_model_strata_2019_region.tsv','2019_REGION')
report<-c('STAGE 7 EXPLORATORY BINOMIAL PILOT MODELS — NOT CONFIRMATORY',
          'Input: Stage7 provisional design outputs from all 22 genes',
          'Primary response: ALT-only vs REF-only among PURE GTs; mixed excluded.',
          'Sensitivity response: ALT-carrier (ALT-only + mixed) vs REF-only among called GTs.',
          '2014–2022 temporal: grouped binomial with continuous year (per decade) and region fixed effects.',
          '2019 regional: grouped binomial with region factors vs intercept-only null.',
          'Boundary/separation risk, nonconvergence, rank deficiency cause suppressed model results.',
          'Exploratory likelihood-ratio p-values and BH q-values are computed within each scenario x response family.',
          'Multiple markers are correlated; BH q-values do not prove independent selection or drug resistance.',
          'Repeated region sampling, population structure, time-region confounding and batch effects require further scrutiny.',
          'Recorded GT is not validated via read-depth alone. No single depth threshold is a final rule.',
          'Unmodelled variants remain in the complete 22-gene register. Rare sites require descriptive treatment.',
          'Source 1966–2022 historical cohorts are not discarded and remain in Stage 5 descriptive outputs.',
          'No molecular resistance classification assigned; evidence queue remains NOT_CURATED.')
for (label in c('MODERN','REGIONAL_2019')){
  table<-if(label=='MODERN')modern else regional
  report<-c(report,paste0('\n',label,':'))
  for(sc in scenarios)for(t in types){
    ss<-table[table$scenario==sc & table$genotype_definition==t,,drop=FALSE]
    report<-c(report,sprintf('  %s / %s: attempted %d, fitted %d, flagged %d, BH_q<0.05 %d [EXPLORATORY]',sc,t,nrow(ss),sum(ss$status=='PILOT_MODEL_FITTED'),sum(ss$status!='PILOT_MODEL_FITTED'),sum(is.finite(ss$exploratory_BH_q) & ss$exploratory_BH_q<0.05)))
  }
}
writeLines(report,file.path(out,'STAGE7_PILOT_MODEL_REPORT.txt'))
cat(paste(report,collapse='\n'),'\n')
