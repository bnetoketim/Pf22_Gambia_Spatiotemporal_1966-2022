#!/usr/bin/env Rscript
# Lightweight R launcher for the Python3 (standard-library only) sparse-seek engine.
# No R packages required. Does NOT load the VCF into R.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || !(args[1] %in% c('probe','extract'))) {
  stop('Usage: Rscript run_local_PX1_NFS1.R probe|extract [path-to-plain-VCF]',call.=FALSE)
}
scriptarg <- grep('^--file=',commandArgs(FALSE),value=TRUE)
if (!length(scriptarg)) stop('Run this using Rscript')
self <- normalizePath(sub('^--file=','',scriptarg[1]),mustWork=TRUE)
scriptdir <- dirname(self)
vcf <- if (length(args)>=2L) args[2] else
    file.path(Sys.getenv('HOME'),'Downloads','plasmodium','pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf')
python <- Sys.which('python3')
if (!nzchar(python)) stop('python3 not found; install/activate Python 3. No extra packages needed.',call.=FALSE)
engine <- file.path(scriptdir,'local_pnx_probe_extract.py')
exit_code <- system2(python,c(shQuote(engine),args[1],shQuote(vcf)),stdout='',stderr='')
if (exit_code!=0L) stop(sprintf('Probe/extraction failed with exit status %d; inspect error above.',exit_code),call.=FALSE)
