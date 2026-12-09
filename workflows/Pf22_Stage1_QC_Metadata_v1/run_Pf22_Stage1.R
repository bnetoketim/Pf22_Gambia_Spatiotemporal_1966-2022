#!/usr/bin/env Rscript
# Stage 1: preserve original VCF, independently audit GT calls, and (when present)
# join existing study metadata. Base R + Python 3 standard library; readxl needed
# ONLY when metadata file is Excel. Does NOT alter the VCF or adopt SNP filters.

WORK_DIR <- path.expand('~/Documents/non_conventional_manuscript/plasmodium')
PACKAGE_DIR <- file.path(WORK_DIR, 'Pf22_Stage1_QC_Metadata_v1')
DATA_DIR <- file.path(WORK_DIR, 'Pf22_results_v2')
OUT_DIR <- file.path(PACKAGE_DIR, 'results')
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

vcf <- file.path(DATA_DIR, 'Pf22_TARGETS_1969.vcf.gz')
roster <- file.path(DATA_DIR, 'Pf22_study_samples_1969.txt')
catalog <- file.path(DATA_DIR, 'Pf22_variant_catalog_study_QC.tsv')
targets <- file.path(DATA_DIR, 'Pf22_target_intervals.tsv')
for (f in c(vcf, roster, catalog, targets)) {
  if (!file.exists(f)) stop('Missing input: ', f, '\nUnzip Pf22_results_v2.zip into ', WORK_DIR)
}

python3 <- Sys.which('python3')
if (!nzchar(python3)) stop('Python 3 not found. Install Python 3 or run the VCF audit on HPC.')
message('Step 1: independently verifying the full 8,011-site VCF genotype catalogue...')
cmdargs <- c(file.path(PACKAGE_DIR, 'audit_pf22_vcf.py'),
             '--vcf', vcf, '--roster', roster, '--catalog', catalog,
             '--targets', targets, '--outdir', OUT_DIR)
logpath <- file.path(OUT_DIR, 'VCF_scan_console.log')
status <- system2(python3, args=shQuote(cmdargs), stdout=logpath, stderr=logpath)
if (!identical(as.integer(status), 0L)) {
  stop('VCF audit failed. Read ', logpath, ' for details. Python exit code: ',status)
}
message(paste(readLines(logpath, warn=FALSE), collapse='\n'))

# Optional actual metadata join. Nothing about sampling time/region is inferred
# from VCF sample names. Do not reuse historical Appendix group labels as metadata.
md_env <- Sys.getenv('PF22_METADATA_FILE', unset='')
md_candidates <- c(md_env, file.path(WORK_DIR, c('metadata.xlsx','metadata.csv','metadata.tsv',
                                                'Metadata.xlsx','Metadata.csv','Metadata.tsv')))
md_candidates <- md_candidates[nzchar(md_candidates)]
md_path <- md_candidates[file.exists(md_candidates)][1]
if (length(md_path)==0L || is.na(md_path)) {
  msg <- paste0('VCF GENOTYPE AUDIT: COMPLETE\nMETADATA JOIN: PENDING\n',
    'No metadata.xlsx / metadata.csv / metadata.tsv found at ',WORK_DIR,'\n',
    'Put the original metadata workbook there (or set PF22_METADATA_FILE to its path), then rerun.\n',
    'Do NOT derive sample year/region from VCF IDs or assume an unknown group.\n')
  writeLines(msg, file.path(OUT_DIR, 'METADATA_JOIN_STATUS.txt'))
  message(msg)
  quit(save='no',status=0)
}
message('Step 2: reading metadata: ', md_path)
md_ext <- tolower(tools::file_ext(md_path))
if (md_ext %in% c('xls','xlsx')) {
  if (!requireNamespace('readxl',quietly=TRUE)) {
    stop('Excel metadata needs readxl. Run once in R: install.packages("readxl")')
  }
  sheetenv <- Sys.getenv('PF22_METADATA_SHEET',unset='1')
  sheetarg <- suppressWarnings(as.integer(sheetenv))
  if (is.na(sheetarg)) sheetarg <- sheetenv
  m <- as.data.frame(readxl::read_excel(md_path, sheet=sheetarg), stringsAsFactors=FALSE)
} else if (md_ext=='csv') {
  m <- read.csv(md_path, check.names=FALSE, stringsAsFactors=FALSE, fileEncoding='UTF-8-BOM')
} else if (md_ext=='tsv') {
  m <- read.delim(md_path, check.names=FALSE, stringsAsFactors=FALSE, fileEncoding='UTF-8-BOM')
} else stop('Unsupported metadata extension: ', md_ext)
writeLines(names(m), file.path(OUT_DIR, 'metadata_original_column_names.txt'))

normalize_name <- function(x) gsub('[^a-z0-9]','',tolower(x))
pick_column <- function(names_vec, env_var, aliases, label) {
  requested <- Sys.getenv(env_var,unset='')
  if (nzchar(requested)) {
    if (!(requested %in% names_vec)) stop('Metadata ',label,' column ',shQuote(requested),' not found. Available names: ',paste(names_vec,collapse=' | '))
    return(requested)
  }
  normalized <- normalize_name(names_vec)
  for (alias in aliases) {
    hits <- which(normalized==normalize_name(alias))
    if (length(hits)==1L) return(names_vec[hits])
    if (length(hits)>1L) stop('Ambiguous ',label,' column; explicitly set ',env_var)
  }
  stop('Could not safely identify metadata ',label,' column. Columns: ',paste(names_vec,collapse=' | '),
       '\nSpecify explicitly in the shell, e.g. export ',env_var,'="exact column header"')
}
id_col <- pick_column(names(m),'PF22_METADATA_SAMPLE_COLUMN',
                       c('sample_id','sampleid','sample name','sample','isolate_id','isolateid'), 'sample ID')
time_col <- pick_column(names(m),'PF22_METADATA_TIME_COLUMN',
                       c('year','collection_year','year_of_collection','yearcollected',
                         'sampling_year','year_of_sampling','collection period','sampling period'), 'collection year or period')
region_col <- pick_column(names(m),'PF22_METADATA_REGION_COLUMN',
                         c('region','region_name','sampling_region','administrative_region'), 'region')

# Basic metadata integrity: exact IDs and one row per study isolate.
m$.__sample_id <- trimws(as.character(m[[id_col]]))
m <- m[!is.na(m$.__sample_id) & nzchar(m$.__sample_id),,drop=FALSE]
study <- trimws(readLines(roster,warn=FALSE))
in_study <- m$.__sample_id %in% study
md_matched <- m[in_study,,drop=FALSE]
extra_ids <- m$.__sample_id[!in_study]
missing_ids <- setdiff(study,md_matched$.__sample_id)
dup_ids <- unique(md_matched$.__sample_id[duplicated(md_matched$.__sample_id)])
writeLines(missing_ids,file.path(OUT_DIR,'metadata_missing_study_IDs.txt'))
writeLines(dup_ids,file.path(OUT_DIR,'metadata_duplicate_study_IDs.txt'))
writeLines(extra_ids,file.path(OUT_DIR,'metadata_extra_IDs.txt'))
if (length(missing_ids) || length(dup_ids)) {
  stop('Metadata join NOT validated: missing IDs=',length(missing_ids),
       '; duplicate study IDs=',length(dup_ids),
       '. Inspect metadata_*_IDs.txt in ',OUT_DIR,
       '. No time/region analysis produced.')
}
md_matched <- md_matched[match(study,md_matched$.__sample_id),,drop=FALSE]
stopifnot(identical(md_matched$.__sample_id,study))

as_clean_char <- function(v) {
  x <- trimws(as.character(v))
  x[is.na(x) | x %in% c('','NA','N/A','na','n/a','NULL')] <- NA_character_
  x
}
raw_time <- as_clean_char(md_matched[[time_col]])
raw_region <- as_clean_char(md_matched[[region_col]])
# Preserve original periods exactly; only interpret year when explicitly 4 digits.
year_exact <- ifelse(grepl('^[0-9]{4}$',raw_time),as.integer(raw_time),NA_integer_)
valid_year <- is.na(year_exact) | (year_exact>=1966L & year_exact<=2022L)
if (!all(valid_year)) {
  stop('Year column contains numeric years outside the documented 1966-2022 cohort range. Verify metadata before analysis.')
}
md_std <- data.frame(sample_id=study, time_value=raw_time,
                     year_exact=year_exact,region=raw_region,
                     stringsAsFactors=FALSE)
write.table(md_std,file.path(OUT_DIR,'metadata_linked_1969.tsv'),sep='\t',quote=TRUE,row.names=FALSE,na='')

samp <- read.delim(file.path(OUT_DIR,'sample_qc_1969.tsv'), stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(identical(as.character(samp$sample_id),study))
joined <- cbind(md_std, samp[,-1,drop=FALSE])
write.table(joined,file.path(OUT_DIR,'sample_metadata_genotype_qc_1969.tsv'),
            sep='\t',quote=TRUE,row.names=FALSE,na='')

# Grouping is only a descriptive QC audit, not allele frequency estimation.
usable <- !is.na(joined$time_value) & !is.na(joined$region)
if (any(usable)) {
  subset <- joined[usable,,drop=FALSE]
  groups <- data.frame(time_value=subset$time_value,region=subset$region,stringsAsFactors=FALSE)
  sumcols <- c('n_variants_total','n_called','n_missing','n_mixed','n_nonref_carrier')
  agg <- aggregate(subset[sumcols],by=groups,FUN=sum)
  ns <- aggregate(rep(1L,nrow(groups)),by=groups,FUN=sum)
  names(ns)[3] <- 'n_samples'
  agg <- merge(ns,agg,by=c('time_value','region'),sort=TRUE)
  agg$GT_call_rate <- agg$n_called/agg$n_variants_total
  agg$mixed_fraction_of_called <- ifelse(agg$n_called>0,agg$n_mixed/agg$n_called,NA_real_)
  write.table(agg,file.path(OUT_DIR,'time_region_genotype_QC.tsv'),
              sep='\t',quote=FALSE,row.names=FALSE,na='')

  gq <- read.delim(file.path(OUT_DIR,'gene_sample_qc_annotated_sites.tsv'), stringsAsFactors=FALSE)
  k <- match(gq$sample_id,md_std$sample_id)
  gq$time_value <- md_std$time_value[k]
  gq$region <- md_std$region[k]
  gq <- gq[!is.na(gq$time_value) & !is.na(gq$region),,drop=FALSE]
  names_g <- c('time_value','region','gene_id','symbol')
  grouped <- gq[names_g]
  gs <- aggregate(gq[c('n_gene_annotated_sites','n_called','n_missing','n_mixed')],
                  by=grouped,FUN=sum)
  gn <- aggregate(rep(1L,nrow(grouped)),by=grouped,FUN=sum)
  names(gn)[length(names(gn))] <- 'n_samples'
  gs <- merge(gn,gs,by=names_g,sort=TRUE)
  gs$GT_call_rate <- ifelse(gs$n_gene_annotated_sites>0,
                            gs$n_called/gs$n_gene_annotated_sites,NA_real_)
  write.table(gs,file.path(OUT_DIR,'gene_time_region_genotype_QC.tsv'),
              sep='\t',quote=FALSE,row.names=FALSE,na='')
}

report <- c('PF22 STAGE 1 - METADATA LINK AUDIT',
            paste('Metadata file:',md_path),
            paste('Chosen ID column:',id_col),paste('Chosen time column:',time_col),
            paste('Chosen region column:',region_col),
            paste('Study isolates matched one-to-one:',nrow(md_std)),
            paste('Extra metadata rows (not in study):',length(extra_ids)),
            paste('Study samples without collection time:',sum(is.na(md_std$time_value))),
            paste('Study samples without region:',sum(is.na(md_std$region))),
            paste('Exact four-digit year values:',sum(!is.na(md_std$year_exact))),
            paste('Other time labels (kept as text, not assumed year):',sum(!is.na(md_std$time_value)&is.na(md_std$year_exact))),
            'Missing metadata observations are retained and flagged, not silently excluded.',
            'Time/region QC describes recorded GT completeness, not allele frequency.',
            'E1023G missing record remains unresolved and is not encoded as 0/0.')
writeLines(report,file.path(OUT_DIR,'METADATA_JOIN_STATUS.txt'))
message(paste(report,collapse='\n'))
message('STAGE 1 COMPLETE. Outputs in ', OUT_DIR)
