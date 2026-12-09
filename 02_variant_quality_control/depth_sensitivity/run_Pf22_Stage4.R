#!/usr/bin/env Rscript
# Pf22 Stage 4: descriptive GT/DP sensitivity, no irreversible filtering.
# Base R and Python 3 standard library. Original VCF remains read-only.
argv <- commandArgs(trailingOnly = FALSE)
f <- grep('^--file=', argv, value=TRUE)
if(length(f) != 1) stop('Run: Rscript Pf22_Stage4_DP_Sensitivity_v1/run_Pf22_Stage4.R')
script_dir <- dirname(normalizePath(sub('^--file=', '', f[1]), mustWork=TRUE))
root <- normalizePath(file.path(script_dir, '..'), mustWork=TRUE)
out <- file.path(script_dir,'results')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
paths <- c(
 file.path(root,'Pf22_results_v2','Pf22_TARGETS_1969.vcf.gz'),
 file.path(root,'Pf22_Stage1_QC_Metadata_v1','results','metadata_linked_1969.tsv'),
 file.path(root,'Pf22_Stage3_TechnicalQC_v1','results','all_gene_sites_ascertainment_classes.tsv'),
 file.path(root,'Pf22_Stage3_TechnicalQC_v1','results','candidate_site_era_genotype_quality.tsv')
)
missing <- paths[!file.exists(paths)]
if(length(missing)) stop('Missing required files:\n',paste(missing,collapse='\n'))
py <- Sys.which('python3')
if(!nzchar(py)) stop('Python3 is not on PATH. Confirm: python3 --version')
args <- c(file.path(script_dir,'compute_pf22_stage4.py'),
  '--vcf', paths[1], '--metadata',paths[2], '--stage3-sites',paths[3],
  '--stage3-era',paths[4], '--outdir',out)
cat('Stage 4: computing non-destructive genotype/DP sensitivity across all 6,320 gene-supported sites...\n')
exitcode <- system2(py, args=vapply(args,shQuote,character(1)),stdout='',stderr='')
if(!identical(as.integer(exitcode),0L)) stop('Stage 4 Python failed; exit: ',exitcode)

# Muted, publication-appropriate colours; the three scenarios also have distinct symbols.
navy <- '#26394B';teal <- '#537C76';clay <- '#9A6E5D'
slate <- '#657782'; gridc <- '#E3E7E8'; ink <- '#27333F'
g <- read.delim(file.path(out,'gene_scenario_comparability.tsv'),stringsAsFactors=FALSE,check.names=FALSE)
x <- split(g,g$gene_symbol)
scenarios <- c('GT_recorded','GT_DP5','GT_DP10')
names <- names(x)
initial <- vapply(x,function(z)z$n_ge5_carriers[z$scenario=='GT_recorded'],numeric(1))
raw <- vapply(x,function(z)z$n_ge5_both90[z$scenario=='GT_recorded'],numeric(1))
dp5 <- vapply(x,function(z)z$n_ge5_both90[z$scenario=='GT_DP5'],numeric(1))
dp10 <- vapply(x,function(z)z$n_ge5_both90[z$scenario=='GT_DP10'],numeric(1))
ord <- order(raw/initial, names)
names <- names[ord]; initial <- initial[ord];raw <- raw[ord];dp5 <- dp5[ord];dp10 <- dp10[ord]
pos <- seq_along(names)
plot_genes <- function(){
 old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
 par(mar=c(5.6,10.9,3.6,2),family='sans',fg=ink,col.axis=ink,col.lab=ink,bty='l')
 plot(NA,xlim=c(0,104),ylim=c(.5,length(pos)+.5),xaxt='n',yaxt='n',
      xlab='Sites meeting both illustrative criteria (% of original >=5-carrier candidate sites)',ylab='',
      main='Cross-period comparability under depth sensitivity',cex.main=1.08,cex.lab=.91)
 axis(1,at=seq(0,100,by=20));axis(2,at=pos,labels=names,las=1,cex.axis=.76,tck=0)
 abline(v=seq(0,100,by=20),lty='dotted',col=gridc)
 segments(100*dp10/initial,pos,100*raw/initial,pos,col=slate,lwd=1.25)
 points(100*raw/initial,pos,col=navy,pch=16,cex=1.05)
 points(100*dp5/initial,pos,col=teal,pch=17,cex=.98)
 points(100*dp10/initial,pos,col=clay,pch=15,cex=.96)
 legend('bottomright',legend=c('Recorded GT','GT with DP >=5','GT with DP >=10'),
        col=c(navy,teal,clay),pch=c(16,17,15),pt.cex=1.25,bty='n',cex=.77)
 mtext('Exploratory: >=90% called in both eras and >=5 ALT carriers; not a final variant filter',
       side=1,line=4.1,cex=.73,col=slate)
}
plot_overview <- function(){
 d <- read.delim(file.path(out,'scenario_overview.tsv'),stringsAsFactors=FALSE)
 d <- d[match(scenarios,d$scenario),]
 old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
 par(mar=c(6,5.5,3.8,1.2),family='sans',fg=ink,col.axis=ink,col.lab=ink,bty='l')
 vals <- d$n_ge5_both90
 bp <- barplot(vals, names.arg=c('Recorded GT','DP >=5','DP >=10'),
               ylim=c(0,ceiling(max(vals)*1.2)), col=c(navy,teal,clay),border=NA,cex.names=.9,
               ylab='Sites satisfying both illustrative conditions',main='Depth requirement changes candidate set')
 abline(h=seq(0,400,by=50),lty='dotted',col=gridc)
 # Redraw bars so grid stays behind them.
 barplot(vals,add=TRUE,axes=FALSE,col=c(navy,teal,clay),border=NA)
 text(bp, vals+8,labels=vals,cex=.95,col=ink)
 mtext('All 22 nuclear genes, 1,969 isolates; criteria are sensitivity checks only',
       side=1,line=4.3,cex=.8,col=slate)
}
make_plots <- function(prefix,fn,w,h){
 png(file.path(out,paste0(prefix,'.png')),width=round(w*190),height=round(h*190),res=190,bg='white')
 tryCatch(fn(),finally=dev.off())
 pdf(file.path(out,paste0(prefix,'.pdf')),width=w,height=h,family='Helvetica',bg='white')
 tryCatch(fn(),finally=dev.off())
}
make_plots('figure_DP_sensitivity_by_gene_mature',plot_genes,10.8,10.4)
make_plots('figure_candidate_site_retention_mature',plot_overview,8.8,5.7)
cat('STAGE 4 COMPLETE:', normalizePath(out), '\n')
