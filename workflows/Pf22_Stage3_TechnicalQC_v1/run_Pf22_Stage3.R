#!/usr/bin/env Rscript
# Pf22 Stage 3: candidate-site technical diagnostics and mature-colour figures.
# Requires only base R + Python 3 standard library. Never modifies input VCF.
args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- grep('^--file=', args_full, value = TRUE)
if (length(file_arg) != 1L) stop('Run with Rscript run_Pf22_Stage3.R')
script_dir <- dirname(normalizePath(sub('^--file=', '', file_arg[1]), mustWork = TRUE))
root <- normalizePath(file.path(script_dir, '..'), mustWork = TRUE)
stage1 <- file.path(root, 'Pf22_Stage1_QC_Metadata_v1', 'results')
stage2 <- file.path(root, 'Pf22_Stage2_Audit_v1', 'results')
out <- file.path(script_dir, 'results')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
vcf <- file.path(root, 'Pf22_results_v2', 'Pf22_TARGETS_1969.vcf.gz')
paths <- c(
  vcf,
  file.path(stage1, 'metadata_linked_1969.tsv'),
  file.path(stage2, 'gene_site_era_sensitivity.tsv'),
  file.path(stage2, 'polymorphic_candidate_technical_QC.tsv'),
  file.path(stage2, 'year_weighted_GT_completeness.tsv')
)
miss <- paths[!file.exists(paths)]
if (length(miss)) stop('Missing required inputs:\n', paste(miss, collapse='\n'))
py <- Sys.which('python3')
if (!nzchar(py)) stop('Python 3 is not available in this terminal (command -v python3).')
argv <- c(
  file.path(script_dir, 'audit_pf22_stage3.py'),
  '--vcf', paths[1], '--metadata', paths[2],
  '--stage2-era', paths[3], '--stage2-technical', paths[4],
  '--outdir', out
)
cat('Stage 3: auditing original VCF and cross-validating Stage 2.\n')
status <- system2(py, args = vapply(argv, shQuote, character(1L)), stdout = '', stderr = '')
if (!identical(as.integer(status), 0L)) stop('Stage 3 Python diagnostic failed, exit status: ', status)

# Publication-style muted colours, legible in monochrome too.
navy <- '#25394B'; teal <- '#507C78'; clay <- '#9A685D'
slate <- '#8998A0'; gridc <- '#E0E5E6'; ink <- '#25313B'

d <- read.delim(paths[5], check.names = FALSE)
d$year <- as.integer(d$time_value)
plot_completeness <- function() {
  old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  par(mar=c(5,5.4,4,1.3), family='sans', fg=ink, col.axis=ink, col.lab=ink, bty='l')
  yy <- 100*d$overall_gt_rate
  yg <- 100*d$gene_annotated_gt_rate
  plot(d$year,yy,type='n',ylim=c(40,101),xlab='Sample collection year',ylab='Genotype observation completeness (%)',
       main='GT completeness by collection year',cex.main=1.3,cex.lab=1.1,xaxt='n')
  axis(1,at=c(1966,1970,1980,1990,2000,2010,2020,2022),las=1)
  abline(h=seq(40,100,by=10),col=gridc,lty='dotted')
  lines(d$year,yy,lwd=2.5,col=navy,type='o',pch=16,cex=0.7)
  lines(d$year,yg,lwd=2.5,col=teal,type='o',pch=17,cex=0.8,lty=2)
  legend('bottomleft',legend=c('All 8,011 interval records','6,320 gene-ID-supported records'),
         col=c(navy,teal),lwd=2.3,pch=c(16,17),lty=c(1,2),bty='n',cex=0.85)
  mtext('Diagnostic GT availability only · unequal annual sample sizes · no quality filter',side=1,line=3.3,cex=0.8,col=slate)
}

cmp <- read.delim(file.path(out,'gene_ascertainment_decision_support.tsv'),check.names=FALSE)
cmp <- cmp[order(cmp$pct_ge5_alt_sites_both90),]
plot_comparability <- function() {
  old <- par(no.readonly=TRUE);on.exit(par(old),add=TRUE)
  par(mar=c(5.5,11.2,4,2),family='sans',fg=ink,col.axis=ink,col.lab=ink)
  values <- cmp$pct_ge5_alt_sites_both90
  cols <- ifelse(cmp$gene_symbol=='CLAG3.2',clay,navy)
  pos <- barplot(values,horiz=TRUE,names.arg=cmp$gene_symbol,las=1,col=cols,border=NA,
                 xlim=c(0,113),xlab='',main='Cross-period variant comparability (diagnostic)',
                 cex.names=0.78,cex.main=1.2,axes=FALSE)
  axis(1,at=seq(0,100,by=20))
  abline(v=seq(0,100,by=20),col=gridc,lty='dotted')
  # Draw bars again on top of the background grid
  rect(0,pos-0.35,values,pos+0.35,col=cols,border=NA)
  text(pmin(values+2.5,106),pos,labels=paste0(cmp$n_ge5alt_both90,'/',cmp$n_ge5_alt),
       pos=4,cex=0.68,col=ink,xpd=NA)
  mtext('Among gene-annotated sites with >=5 ALT carriers, % with >=90% GT calls in both eras',
        side=1,line=3,cex=0.82,col=ink)
  mtext('Exploratory QC threshold; ratios are retained/total candidate sites; not final SNP selection',
        side=1,line=4.2,cex=0.7,col=slate)
}

to_png_pdf <- function(prefix,fn,w,h) {
  png(file.path(out,paste0(prefix,'.png')),width=round(w*180),height=round(h*180),res=180,bg='white')
  fn();dev.off()
  pdf(file.path(out,paste0(prefix,'.pdf')),width=w,height=h,bg='white',family='Helvetica')
  fn();dev.off()
}
to_png_pdf('figure_GT_completeness_mature',plot_completeness,11.3,6.2)
to_png_pdf('figure_gene_comparability_mature',plot_comparability,10.2,10.4)
cat('Stage 3 complete. Results:\n',normalizePath(out),'\n',sep='')
