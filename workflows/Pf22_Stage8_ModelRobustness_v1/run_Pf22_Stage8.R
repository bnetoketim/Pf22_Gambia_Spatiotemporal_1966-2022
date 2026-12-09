#!/usr/bin/env Rscript
# Stage 8: independent refits and leave-one-year/region checks for recorded-GT / pure-GT
# 2014-2022 pilot models. NO permanent genotype/site exclusions and NO resistance interpretation.
options(stringsAsFactors=FALSE)
args <- commandArgs(trailingOnly=TRUE)
work <- if (length(args)>=1L) path.expand(args[[1]]) else path.expand('~/Documents/non_conventional_manuscript/plasmodium')
work <- normalizePath(work, mustWork=TRUE)
s7 <- file.path(work,'Pf22_Stage7_AnalysisDesign_v1','results')
out <- file.path(work,'Pf22_Stage8_ModelRobustness_v1','results')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
needed <- c('01_full_22gene_analysis_register.tsv','02_gene_model_feasibility_all22.tsv','03_model_strata_modern_2014_2022.tsv','06_pilot_2014_2022_adjusted_temporal_models.tsv','07_pilot_2019_regional_heterogeneity.tsv')
for(f in needed) if(!file.exists(file.path(s7,f)))stop('Missing Stage7 result: ',file.path(s7,f))
readtab <- function(x) read.delim(file.path(s7,x),sep='\t',check.names=FALSE,quote='',stringsAsFactors=FALSE)
reg <- readtab(needed[1]); gene <- readtab(needed[2]); strata <- readtab(needed[3]); modern <- readtab(needed[4]); region2019 <- readtab(needed[5])
stopifnot(length(unique(reg$gene_id))==22L,length(unique(paste(reg$gene_id,reg$chrom,reg$pos,reg$ref,reg$alt,sep='|')))==6320L,nrow(reg)==18960L)
stopifnot(all(strata$n_ref_only+strata$n_alt_only+strata$n_mixed==strata$n_called))
cat('Stage 8: read Stage 7 outputs; 22 genes, 6,320 gene-supported sites.\n')
keyfun <- function(d) paste(d$gene_id,d$chrom,d$pos,d$ref,d$alt,d$scenario,sep='|')
strata$key <- keyfun(strata)
by_key <- split(strata,strata$key)
fits <- modern[modern$status=='PILOT_MODEL_FITTED' & modern$scenario=='GT_recorded' & modern$genotype_definition=='PURE_GT',,drop=FALSE]
stopifnot(nrow(fits)==92L)
fit_one <- function(d) {
  d <- d[d$n_ref_only+d$n_alt_only>0L,,drop=FALSE]
  outrow <- data.frame(n_years_after_holdout=length(unique(d$year)),
                       n_regions_after_holdout=length(unique(d$region)),
                       n_alt_after_holdout=sum(d$n_alt_only),n_ref_after_holdout=sum(d$n_ref_only),
                       n_strata_after_holdout=nrow(d),refit_status='LOW_INFORMATION',
                       log_or_per_decade=NA_real_,or_per_decade=NA_real_,
                       pearson_dispersion=NA_real_, fitted_prob_near_boundary=NA)
  if(outrow$n_years_after_holdout<3L || outrow$n_regions_after_holdout<2L ||
     outrow$n_alt_after_holdout<10L || outrow$n_ref_after_holdout<10L || nrow(d)<6L) return(outrow)
  d$year_per_decade <- (as.numeric(d$year)-2014)/10
  d$region_factor <- factor(d$region)
  f <- tryCatch(suppressWarnings(glm(cbind(n_alt_only,n_ref_only) ~ year_per_decade+region_factor,
                       family=binomial(),data=d,control=glm.control(maxit=30))),error=function(e)NULL)
  if(is.null(f)) {outrow$refit_status <- 'MODEL_ERROR';return(outrow)}
  slope <- unname(coef(f)['year_per_decade'])
  p <- fitted(f)
  boundary <- any(p<1e-5 | p>1-1e-5) || any(abs(unname(coef(f)))>15,na.rm=TRUE)
  if(!isTRUE(f$converged) || !is.finite(slope) || isTRUE(boundary) || anyNA(coef(f))) {
    outrow$refit_status <- 'BOUNDARY_OR_CONVERGENCE_RISK'
    outrow$fitted_prob_near_boundary <- isTRUE(boundary)
    return(outrow)
  }
  outrow$refit_status <- 'REFIT_OK'
  outrow$log_or_per_decade <- slope
  outrow$or_per_decade <- exp(slope)
  outrow$pearson_dispersion <- if(f$df.residual>0) sum(residuals(f,type='pearson')^2)/f$df.residual else NA_real_
  outrow$fitted_prob_near_boundary <- FALSE
  outrow
}

rows <- vector('list',length=0L)
mismatch <- 0L
for(i in seq_len(nrow(fits))) {
  z <- fits[i,,drop=FALSE]
  key <- keyfun(z)
  d <- by_key[[key]]
  if(is.null(d))stop('No modern pilot strata for key ',key)
  f <- fit_one(d)
  if(f$refit_status!='REFIT_OK' || abs(f$log_or_per_decade-log(z$odds_ratio_per_decade))>0.001) {
    mismatch <- mismatch+1L
    warning('Full-model reproduction mismatch at ',key)
  }
  for(kind in c('YEAR','REGION')) {
    vals <- if(kind=='YEAR')sort(unique(d$year)) else sort(unique(d$region))
    for(v in vals) {
      rem <- if(kind=='YEAR') d[d$year!=v,,drop=FALSE] else d[d$region!=v,,drop=FALSE]
      res <- fit_one(rem)
      rows[[length(rows)+1L]] <- cbind(z[,c('gene_id','gene_symbol','chrom','pos','ref','alt','scenario','genotype_definition'),drop=FALSE],
             data.frame(source_status=z$status,source_or=z$odds_ratio_per_decade,source_q=z$exploratory_BH_q,
               source_pearson_dispersion=z$pearson_dispersion,omitted_type=kind,omitted_value=as.character(v)),res)
    }
  }
  if(i%%20L==0L)cat('Refitted',i,'/',nrow(fits),'source models\n')
}
loo <- do.call(rbind,rows)
write.table(loo,file.path(out,'01_leave_one_year_region_model_refits.tsv'),sep='\t',row.names=FALSE,quote=FALSE,na='')

sk <- paste(loo$gene_id,loo$chrom,loo$pos,loo$ref,loo$alt,loo$scenario,loo$genotype_definition,loo$omitted_type,sep='|')
groups <- split(seq_len(nrow(loo)),sk)
stab <- do.call(rbind,lapply(groups,function(ix) {
  d <- loo[ix,,drop=FALSE]
  good <- d[d$refit_status=='REFIT_OK',,drop=FALSE]
  cbind(d[1,c('gene_id','gene_symbol','chrom','pos','ref','alt','scenario','genotype_definition','omitted_type'),drop=FALSE],
    data.frame(n_holdouts=nrow(d),n_robust_refits=nrow(good),
      n_boundary=sum(d$refit_status=='BOUNDARY_OR_CONVERGENCE_RISK'),
      n_low_information=sum(d$refit_status=='LOW_INFORMATION'),
      n_same_direction=sum(sign(good$log_or_per_decade)==sign(log(good$source_or))),
      n_large_effect_shift=sum(abs(good$log_or_per_decade-log(good$source_or))>log(2)),
      min_OR=if(nrow(good))min(good$or_per_decade) else NA_real_,
      max_OR=if(nrow(good))max(good$or_per_decade) else NA_real_,
      all_refits_successful=nrow(good)==nrow(d),
      direction_consistent_when_fitted=if(nrow(good))all(sign(good$log_or_per_decade)==sign(log(good$source_or))) else FALSE,
      effect_within_twofold_log_OR=if(nrow(good))all(abs(good$log_or_per_decade-log(good$source_or))<=log(2)) else FALSE))
}))
rownames(stab) <- NULL
write.table(stab,file.path(out,'02_per_variant_leaveout_stability.tsv'),sep='\t',row.names=FALSE,quote=FALSE,na='')

# Balanced 22-gene summary: genes with no eligible model remain explicit zero rows.
base <- unique(gene[gene$scenario=='GT_recorded',c('gene_id','gene_symbol','n_sites'),drop=FALSE])
gsumm <- list()
for(i in seq_len(nrow(base)))for(sc in c('GT_recorded','GT_DP5','GT_DP10'))for(typ in c('PURE_GT','INCLUSIVE_ALT_CARRIER')) {
  x <- modern[modern$gene_id==base$gene_id[i] & modern$scenario==sc & modern$genotype_definition==typ,,drop=FALSE]
  y <- region2019[region2019$gene_id==base$gene_id[i] & region2019$scenario==sc & region2019$genotype_definition==typ,,drop=FALSE]
  w <- stab[stab$gene_id==base$gene_id[i] & stab$scenario==sc & stab$genotype_definition==typ & stab$omitted_type=='YEAR',,drop=FALSE]
  gsumm[[length(gsumm)+1L]] <- data.frame(gene_id=base$gene_id[i],gene_symbol=base$gene_symbol[i],n_gene_sites=base$n_sites[i],scenario=sc,genotype_definition=typ,
    modern_attempted=nrow(x),modern_fitted=sum(x$status=='PILOT_MODEL_FITTED'),modern_boundary_or_unfitted=sum(x$status!='PILOT_MODEL_FITTED'),
    modern_q_lt_005_exploratory=sum(x$exploratory_BH_q<.05,na.rm=TRUE),modern_fitted_dispersion_gt2=sum(x$pearson_dispersion>2,na.rm=TRUE),
    modern_all_year_leaveouts_ok=sum(w$all_refits_successful),
    modern_year_leaveouts_direction_consistent=sum(w$direction_consistent_when_fitted & w$all_refits_successful),
    regional_2019_attempted=nrow(y),regional_2019_fitted=sum(y$status=='PILOT_MODEL_FITTED'),
    regional_2019_boundary_or_unfitted=sum(y$status!='PILOT_MODEL_FITTED'),
    regional_2019_q_lt_005_exploratory=sum(y$exploratory_BH_q<.05,na.rm=TRUE))
}
summary <- do.call(rbind,gsumm)
write.table(summary,file.path(out,'03_gene_panel_model_robustness_all22.tsv'),sep='\t',row.names=FALSE,quote=FALSE,na='')
k13 <- modern[modern$gene_symbol %in% c('K-13','K13'),,drop=FALSE]
write.table(k13,file.path(out,'04_K13_pilot_effects_uncurated.tsv'),sep='\t',row.names=FALSE,quote=FALSE,na='')

report <- c('PF22 STAGE 8 - PRIMARY PILOT ROBUSTNESS AUDIT',
'All 22 genes retained, 6,320 annotated sites (not all can support pilot models).',
'Full analysis register and VCF are unchanged.',
paste('Primary recorded-GT pure-genotype fitted models:',nrow(fits)),
paste('Leave-one-year/region refits:',nrow(loo)),
paste('Refit status counts:',paste(names(table(loo$refit_status)),as.integer(table(loo$refit_status)),collapse='; ')),
paste('Reproduction mismatches:',mismatch),
paste('Fitted primary models with Pearson dispersion >2:',sum(fits$pearson_dispersion>2,na.rm=TRUE)),
'Hold-out success does NOT prove causal evolution. Models remain exploratory.',
'No confirmed resistance/selection claim. Mutations require literature and phenotype evidence.',
'Other genotype/depth scenarios remain documented in the all-22-gene summary.')
writeLines(report,file.path(out,'STAGE8_AUDIT_REPORT.txt'))

# Restrained publication palette, include zero-model genes.
base <- base[order(base$gene_symbol),]
x <- summary[summary$scenario=='GT_recorded' & summary$genotype_definition=='PURE_GT',]
x <- x[match(base$gene_id,x$gene_id),]
cols <- c('#294258','#BB8068')
for(ext in c('png','pdf')) {
  outfile <- file.path(out,paste0('figure_01_all22_primary_pilot_model_status.',ext))
  if(ext=='png')png(outfile,width=1700,height=1250,res=170) else pdf(outfile,width=11.5,height=8.5)
  op<-par(mar=c(4.5,9,3,1),cex.axis=0.78,cex.lab=0.85); o <- order(x$gene_symbol,decreasing=TRUE)
  v <- t(as.matrix(x[o,c('modern_fitted','modern_boundary_or_unfitted')]))
  barplot(v,horiz=TRUE,beside=FALSE,col=cols,las=1,names.arg=x$gene_symbol[o],
          xlab='Attempted pilot site models (recorded GT; pure genotypes)',
          main='22-gene pilot modelling: fitted versus flagged',border=NA,space=0.4)
  legend('bottomright',legend=c('Fitted','Flagged / insufficient'),fill=cols,bty='n',cex=0.7)
  par(op);dev.off()
}
cat('Stage 8 completed. Results:',out,'\n')
if(mismatch>0L)warning('Full model coefficient mismatch detected; inspect warnings before interpretation')
