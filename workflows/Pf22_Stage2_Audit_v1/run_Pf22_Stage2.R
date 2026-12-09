#!/usr/bin/env Rscript
# Stage 2: diagnostic ascertainment audit, not final filtering or allele frequency estimation.
# Run from: ~/Documents/non_conventional_manuscript/plasmodium/
options(stringsAsFactors = FALSE)
root <- normalizePath(getwd(), mustWork = TRUE)
vcf <- file.path(root, 'Pf22_results_v2', 'Pf22_TARGETS_1969.vcf.gz')
meta <- file.path(root, 'Pf22_Stage1_QC_Metadata_v1', 'results', 'metadata_linked_1969.tsv')
cat_file <- file.path(root, 'Pf22_Stage1_QC_Metadata_v1', 'results', 'variant_qc_verified.tsv')
smpl <- file.path(root, 'Pf22_Stage1_QC_Metadata_v1', 'results', 'sample_qc_1969.tsv')
src <- file.path(root, 'Pf22_Stage2_Audit_v1', 'audit_pf22_stage2.py')
out <- file.path(root, 'Pf22_Stage2_Audit_v1', 'results')
required <- c(vcf,meta,cat_file,smpl,src)
if (any(!file.exists(required))) {
  stop('The required files are missing:\n', paste(required[!file.exists(required)],collapse='\n'))
}
dir.create(out, recursive=TRUE, showWarnings=FALSE)
py <- Sys.which('python3')
if (!nzchar(py)) stop('python3 not found. Please install or activate Python 3.')
cat('STAGE2 diagnostic: using ', root, '\n', sep='')
argv <- c(shQuote(src), '--vcf', shQuote(vcf), '--metadata', shQuote(meta),
          '--catalogue', shQuote(cat_file), '--sample-qc', shQuote(smpl),
          '--outdir', shQuote(out))
res <- system2(py, args=argv, stdout='', stderr='')
if (is.null(res) || as.integer(res)!=0L) stop('Python audit returned nonzero status: ',res)

read_tsv <- function(path) read.delim(path, sep='\t', check.names=FALSE,
                                      stringsAsFactors=FALSE, quote='"')
meta_st1 <- read_tsv(file.path(root,'Pf22_Stage1_QC_Metadata_v1','results',
                               'metadata_linked_1969.tsv'))
whole <- read_tsv(file.path(root,'Pf22_Stage1_QC_Metadata_v1','results',
                             'time_region_genotype_QC.tsv'))
bygene <- read_tsv(file.path(root,'Pf22_Stage1_QC_Metadata_v1','results',
                              'gene_time_region_genotype_QC.tsv'))
genes <- read_tsv(file.path(out,'gene_era_sensitivity_summary.tsv'))
targets <- read_tsv(file.path(root,'Pf22_results_v2','Pf22_target_intervals.tsv'))
stopifnot(nrow(meta_st1)==1969L, nrow(genes)==22L)

# Year counts preserve empty sampling cells as true zero, NOT sequencing data.
ct <- as.data.frame.matrix(table(meta_st1$year_exact, meta_st1$region))
ct <- data.frame(year=rownames(ct),ct,check.names=FALSE)
write.table(ct,file.path(out,'sample_counts_by_year_region.tsv'),sep='\t',
            row.names=FALSE,quote=FALSE)

# Weighted site-observation completeness (NOT proportion of callable genomic bases).
byyear <- aggregate(cbind(n_called,n_missing)~time_value,whole,sum)
byyear$overall_gt_rate <- byyear$n_called/(byyear$n_called+byyear$n_missing)
bygene_year <- aggregate(cbind(n_called,n_missing)~time_value,bygene,sum)
bygene_year$gene_annotated_gt_rate <- bygene_year$n_called/(bygene_year$n_called+bygene_year$n_missing)
byyear$gene_annotated_gt_rate <- bygene_year$gene_annotated_gt_rate[
                                   match(byyear$time_value,bygene_year$time_value)]
write.table(byyear,file.path(out,'year_weighted_GT_completeness.tsv'),sep='\t',
            row.names=FALSE,quote=FALSE)

png(file.path(out,'figure_GT_completeness_by_year.png'),width=1550,height=900,res=170)
par(mar=c(5.8,5.6,3.3,1))
plot(byyear$time_value,100*byyear$overall_gt_rate,type='b',pch=16,lwd=2,
     xlab='Sample collection year',ylab='Genotype observation completeness (%)',
     ylim=c(0,100),main='Pf22: GT completeness by sample collection year')
lines(byyear$time_value,100*byyear$gene_annotated_gt_rate,type='b',pch=17,lwd=2,lty=2)
grid();legend('bottomleft',legend=c('All 8,011 interval records',
                '6,320 gene-ID-supported records'),pch=c(16,17),lty=c(1,2),bty='n')
mtext('Annual rates weight all sample-by-site observations; no genotype quality filter applied',
      side=1,line=4.3,cex=.72)
dev.off()

# Show the consequences of an illustrative cross-era 90%-completeness rule.
genes$symbol <- targets$symbol[match(genes$gene_id,targets$gene_id)]
stopifnot(!anyNA(genes$symbol))
genes <- genes[order(genes$both_eras_90_ge5_alt, decreasing=FALSE),]
pct <- ifelse(genes$n_ge5_alt>0,100*genes$both_eras_90_ge5_alt/genes$n_ge5_alt,0)
png(file.path(out,'figure_gene_site_comparability.png'),width=1650,height=1450,res=170)
par(mar=c(5,11.5,3.5,2))
barplot(pct,horiz=TRUE,names.arg=genes$symbol,las=1,cex.names=.77,
        xlim=c(0,105),border=NA,
        xlab='Gene-annotated ALT-carrier sites satisfying 90% completeness in both eras (%)',
        main='Diagnostic sensitivity: comparability across collection periods')
mtext('Exploratory 90% threshold only; does not select or remove final variants',
      side=1,line=3.8,cex=.72)
dev.off()

capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
cat('STAGE 2 COMPLETE. Review ',file.path(out,'STAGE2_DIAGNOSTIC_REPORT.txt'),'\n',sep='')
cat('Results folder: ',out,'\n',sep='')
