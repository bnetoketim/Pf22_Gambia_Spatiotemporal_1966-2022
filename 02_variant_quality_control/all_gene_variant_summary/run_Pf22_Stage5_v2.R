#!/usr/bin/env Rscript
# Replaces marker-focused Pf22 Stage 5 v1. Base R + Python 3 standard library only.
argv <- commandArgs(trailingOnly=FALSE)
filearg <- grep('^--file=',argv,value=TRUE)
if(length(filearg)!=1L) stop('Use: Rscript Pf22_Stage5_22Gene_v2/run_Pf22_Stage5_v2.R')
scriptdir <- dirname(normalizePath(sub('^--file=','',filearg[1]),mustWork=TRUE))
root <- normalizePath(file.path(scriptdir,'..'),mustWork=TRUE)
findfile <- function(...) {
  p <- file.path(root,...)
  if(!file.exists(p))stop('Missing input: ',p)
  normalizePath(p,mustWork=TRUE)
}
vcf <- findfile('Pf22_results_v2','Pf22_TARGETS_1969.vcf.gz')
metadata <- findfile('Pf22_Stage1_QC_Metadata_v1','results','metadata_linked_1969.tsv')
targets <- findfile('Pf22_results_v2','Pf22_target_intervals.tsv')
stage4 <- file.path(root,'Pf22_Stage4_DP_Sensitivity_v1','results')
site4 <- findfile('Pf22_Stage4_DP_Sensitivity_v1','results','site_scenario_comparability.tsv.gz')
strata4 <- findfile('Pf22_Stage4_DP_Sensitivity_v1','results','candidate_site_year_region_descriptive.tsv.gz')
genes4 <- findfile('Pf22_Stage4_DP_Sensitivity_v1','results','gene_scenario_comparability.tsv')
out <- file.path(scriptdir,'results')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
python <- Sys.which('python3')
if(!nzchar(python))stop('python3 is needed. Check python3 --version in Mac Terminal.')
args <- c(file.path(scriptdir,'compute_stage5_all22.py'),
 '--vcf',vcf,'--metadata',metadata,'--targets',targets,
 '--stage4-sites',site4,'--stage4-candidate-strata',strata4,
 '--stage4-genes',genes4,'--outdir',out)
cat('Stage 5 v2: scanning all 6,320 annotated sites across ALL 22 genes...\n')
status <- system2(python,args=vapply(args,shQuote,character(1)),stdout='',stderr='')
if(!identical(as.integer(status),0L))stop('Python analytical audit failed. Exit: ',status)
cat('Stage 5 v2 Python audit passed; generating 22-gene publication-style figures...\n')

palette <- list(ink='#24384B',navy='#2D465B',teal='#426F6B',clay='#A18069',slate='#718089',
                verylight='#F0F3F2',gray='#C4CECD',grid='#E5EBE9',white='#FFFFFF')
# Reusable no-package figure saver. R base PDF and PNG.
savefigure <- function(stem,width,height,plotfun) {
  f1 <- file.path(out,paste0(stem,'.png'))
  f2 <- file.path(out,paste0(stem,'.pdf'))
  png(f1,width=round(width*190),height=round(height*190),res=190,bg='white')
  tryCatch(plotfun(),finally=dev.off())
  pdf(f2,width=width,height=height,family='Helvetica',bg='white')
  tryCatch(plotfun(),finally=dev.off())
}
readtsv <- function(n)read.delim(file.path(out,n),sep='\t',check.names=FALSE,stringsAsFactors=FALSE)
manifest <- read.delim(targets,sep='\t',stringsAsFactors=FALSE)
ids <- manifest$gene_id
symbols <- manifest$symbol
G <- readtsv('gene_scenario_readiness_all22.tsv')
C <- readtsv('gene_consequence_study_ALT_seen_all22.tsv')
Y <- readtsv('gene_year_GT_completeness_all22.tsv')
S <- readtsv('sampling_year_region_all22.tsv')
if(length(ids)!=22 || nrow(G)!=66L || length(unique(G$gene_id))!=22L)stop('Expected 22 genes and three scenarios')
ord <- match(ids,G$gene_id[G$scenario=='GT_recorded'])
if(anyNA(ord)) stop('Missing gene in overview')

fig_sampling <- function(){
  old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  yy <- sort(unique(S$year));reg <- c('Western','North Bank','Lower River','Upper River','Central River')
  if(!setequal(reg,unique(S$region)))reg <- sort(unique(S$region))
  counts <- matrix(0L,nrow=length(reg),ncol=length(yy),dimnames=list(reg,as.character(yy)))
  for(i in seq_len(nrow(S)))counts[S$region[i],as.character(S$year[i])] <- S$n_samples[i]
  heat <- colorRampPalette(c('#EFF2F0','#C8D8D4','#8BADA7','#3E6968','#283F54'))(101)
  par(mar=c(7.5,10.7,3.8,2.1),family='sans',fg=palette$ink,col.axis=palette$ink)
  plot(0,type='n',xlim=c(.5,length(yy)+.5),ylim=c(.5,length(reg)+.5),axes=FALSE,xlab='',ylab='',main='Isolate sampling by collection year and region',cex.main=1.03)
  axis(1,at=seq_along(yy),labels=yy,las=2,cex.axis=.77,tick=FALSE)
  axis(2,at=seq_along(reg),labels=reg,las=1,cex.axis=.85,tick=FALSE)
  mx <- max(counts)
  for(j in seq_along(yy))for(i in seq_along(reg)){
    n <- counts[i,j];cl <- if(n==0) '#ECEFF0' else heat[1+round(100*sqrt(n/mx))]
    rect(j-.48,i-.46,j+.48,i+.46,col=cl,border='white',lwd=1.1)
    if(n>0)text(j,i,n,cex=.7,col=if(n>mx*.36)'white' else palette$ink,font=if(n<10)2 else 1)
  }
  mtext('Cell labels = number of isolates; blank grey cells were not sampled',side=1,line=6.4,cex=.76,col=palette$slate)
}
fig_comparability <- function(){
  old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  sc <- c('GT_recorded','GT_DP5','GT_DP10');cols <- c(palette$navy,palette$teal,palette$clay)
  z <- sapply(sc,function(k){a <- G[G$scenario==k,];100*a$n_both_eras_callrate90_and_ge5[match(ids,a$gene_id)]/a$n_gene_sites[match(ids,a$gene_id)]})
  par(mar=c(5.7,11.2,4.6,2.8),family='sans',fg=palette$ink,col.axis=palette$ink)
  y <- rev(seq_len(length(ids)))
  plot(NA,xlim=c(0,max(z)*1.18),ylim=c(.3,22.7),xaxt='n',yaxt='n',axes=FALSE,xlab='',ylab='',main='Cross-era comparable variant candidates across all 22 genes',cex.main=1)
  axis(1,at=pretty(c(0,max(z))),labels=paste0(pretty(c(0,max(z))),'%'),cex.axis=.83)
  axis(2,at=y,labels=symbols,las=1,tick=FALSE,cex.axis=.83)
  abline(v=pretty(c(0,max(z))),col=palette$grid,lty=1)
  for(i in seq_len(22)){
    yy <- y[i];segments(min(z[i,]),yy,max(z[i,]),yy,col=palette$gray,lwd=1.2)
    for(j in 1:3)points(z[i,j],yy+(j-2)*.22,pch=16,col=cols[j],cex=.93)
  }
  legend('topright',legend=c('Recorded GT','DP >=5','DP >=10'),col=cols,pch=16,pt.cex=1,bty='n',cex=.79)
  mtext('% of each gene\'s annotated sites with >=90% calls in BOTH eras AND >=5 ALT carriers',side=1,line=3.4,cex=.79,col=palette$slate)
  mtext('Exploratory sensitivity criteria, not final eligibility rules',side=3,line=.3,cex=.8,col=palette$slate)
}
fig_geneyear <- function(){
  old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  use <- Y[Y$scenario=='GT_recorded',]
  yy <- sort(unique(use$year))
  mat <- matrix(NA_real_,nrow=22,ncol=length(yy),dimnames=list(symbols,as.character(yy)))
  for(i in seq_len(nrow(use))){gi <- match(use$gene_id[i],ids);yj <- match(use$year[i],yy);mat[gi,yj] <- use$aggregate_GT_completeness[i]}
  if(anyNA(mat))stop('Missing gene-year row in Stage 5 output')
  ramp <- colorRampPalette(c('#EDF1F0','#C0D1CD','#7FACA6','#467C79','#2D4A61'))(101)
  par(mar=c(8.5,11.4,4.3,3),family='sans',fg=palette$ink,col.axis=palette$ink)
  plot(NA,xlim=c(.5,length(yy)+.5),ylim=c(.5,22.5),axes=FALSE,xlab='',ylab='',main='Recorded genotype completeness by gene and collection year',cex.main=1.0)
  axis(1,at=seq_along(yy),labels=yy,las=2,cex.axis=.74,tick=FALSE)
  axis(2,at=22:1,labels=symbols,las=1,cex.axis=.80,tick=FALSE)
  for(i in 1:22)for(j in seq_along(yy)){
    v<-mat[i,j];zz<-22-i+1
    rect(j-.49,zz-.48,j+.49,zz+.48,col=ramp[1+round(100*v)],border='white',lwd=.65)
  }
  mtext('Recorded GT call rate: 0% (pale) to 100% (dark); each cell is a gene-year mean',side=1,line=7,cex=.77,col=palette$slate)
  mtext('Aggregate over gene-annotated site x sample observations; not read depth',side=3,line=.2,cex=.79,col=palette$slate)
}
fig_effects <- function(){
  old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  groups <- c('Nonsynonymous','Synonymous','Other gene-supported')
  mx <- matrix(0,nrow=3,ncol=22,dimnames=list(groups,symbols))
  for(i in seq_len(nrow(C))){j <- match(C$gene_id[i],ids);e <- toupper(C$effect[i]);idx <- if(grepl('NON_SYNONYMOUS',e))1L else if(grepl('SYNONYMOUS',e))2L else 3L;mx[idx,j]<-mx[idx,j]+C$n_sites[i]}
  mx <- sweep(mx,2,colSums(mx),'/')*100
  par(mar=c(5.2,11.5,5.2,2),family='sans',fg=palette$ink,col.axis=palette$ink)
  barplot(mx[,22:1],horiz=TRUE,col=c(palette$navy,palette$teal,palette$clay),border=NA,
          space=.27,axes=FALSE,main='Functional consequences of cohort-observed variants across 22 genes',
          names.arg=rev(symbols),las=1,cex.names=.84,xlim=c(0,103))
  axis(1,at=seq(0,100,20),labels=paste0(seq(0,100,20),'%'),cex.axis=.83)
  abline(v=seq(0,100,20),col=palette$grid,lty=3)
  legend('top',legend=groups,fill=c(palette$navy,palette$teal,palette$clay),horiz=TRUE,bty='n',cex=.84,inset=-.015,xpd=TRUE)
  mtext('Share of gene-annotated sites with >=1 ALT carrier in the study cohort (not resistance prevalence)',side=1,line=3.9,cex=.79,col=palette$slate)
}
savefigure('figure_01_sampling_year_region',12.2,6.2,fig_sampling)
savefigure('figure_02_candidate_comparability_all22',11.5,10.4,fig_comparability)
savefigure('figure_03_gene_year_callability_all22',14.5,10.2,fig_geneyear)
savefigure('figure_04_variant_consequence_all22',11.2,9.8,fig_effects)
cat('STAGE 5 v2 COMPLETED. Summary:',file.path(out,'STAGE5_V2_ALL22_REPORT.txt'),'\n')
