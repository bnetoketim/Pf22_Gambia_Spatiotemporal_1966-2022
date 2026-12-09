#!/usr/bin/env Rscript
# SAFE READ-ONLY PREFIX INSPECTION OF AN INTERRUPTED / VERY LARGE VCF.
# Only reads up to 64 MiB of decompressed text, max 10,000 variant rows.
# Never loads the complete VCF, builds an index, or validates the gzip tail.
# Intended for R 4.x; works with plain-text and gzip/BGZF VCF prefixes.

vcf_path <- path.expand("~/Downloads/plasmodium/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf")
if (length(commandArgs(trailingOnly=TRUE)) > 0L) {
  vcf_path <- path.expand(commandArgs(trailingOnly=TRUE)[1L])
}
output_dir <- file.path(dirname(vcf_path), "PX1_NFS1_partial_probe")
max_uncompressed_bytes <- 64 * 1024^2
max_variant_rows <- 10000L

if (!file.exists(vcf_path)) stop("File not found: ", vcf_path)
file_size <- file.info(vcf_path)$size
if (is.na(file_size) || file_size < 1) stop("Source file is empty or inaccessible")
dir.create(output_dir, showWarnings=FALSE, recursive=TRUE)

# First 18 raw bytes are enough to detect the standard gzip signature
# and the common BGZF 'BC' extra subfield (if at its usual offset).
raw_con <- file(vcf_path, open="rb")
first <- tryCatch(readBin(raw_con, what="raw", n=18L), error=function(e) raw())
close(raw_con)
hex <- paste(sprintf("%02x", as.integer(first)), collapse=" ")
gz <- length(first) >= 3L && identical(as.integer(first[1:3]), c(31L,139L,8L))
bgzf <- gz && length(first) >= 18L &&
  bitwAnd(as.integer(first[4L]), 4L) != 0L &&
  identical(as.integer(first[13:16]), c(66L, 67L, 2L, 0L))
format_name <- if (bgzf) "BGZF / block-gzip signature" else if (gz) "gzip signature" else "No gzip signature (likely uncompressed/plain text)"

report <- character(0)
add <- function(...) report <<- c(report, paste0(...))
add("PARTIAL PARENT VCF: PREFIX-ONLY INSPECTION")
add("Run timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
add("Path: ", vcf_path)
add("Current downloaded bytes: ", format(file_size, big.mark=",", scientific=FALSE),
    " (", sprintf("%.2f", file_size/1024^3), " GiB)")
add("First 18 bytes (hex): ", hex)
add("File encoding guess: ", format_name)
add("Read limit: ", max_uncompressed_bytes/1024^2,
    " MiB decompressed text OR ", max_variant_rows, " variant lines")
add("Note: The incomplete transfer cannot pass a whole-file integrity check.")
add("")

con <- if (gz) gzfile(vcf_path, open="rt") else file(vcf_path, open="rt")

first_record_fields <- function(s, n=8L) {
  # Obtain only the first 8 tab-separated fields (not the thousands of genotypes).
  a <- character(n)
  rest <- s
  for (i in seq_len(n - 1L)) {
    k <- regexpr("\t", rest, fixed=TRUE)[1L]
    if (k < 0L) return(NULL)
    a[i] <- substr(rest, 1L, k-1L)
    rest <- substring(rest, k+1L)
  }
  k <- regexpr("\t", rest, fixed=TRUE)[1L]
  a[n] <- if (k >= 0L) substr(rest, 1L, k-1L) else rest
  a
}

metadata_lines <- character(0)
contigs <- character(0)
info_defs <- character(0)
format_defs <- character(0)
header_seen <- FALSE
samples <- character(0)
header_gene_hits <- character(0)
rows_seen <- 0L
bytes_seen <- 0
scan_error <- NA_character_
first_rows <- list()
gene_rows <- list()
chrom_counts <- integer(0)
chrom_min <- numeric(0)
chrom_max <- numeric(0)
region_info <- data.frame(
    Gene=c("PX1", "NFS1"), GeneID=c("PF3D7_0720700", "PF3D7_0727200"),
    Chrom=c("Pf3D7_07_v3", "Pf3D7_07_v3"),
    Start=c(889883L, 1156175L), End=c(899213L, 1158838L),
    stringsAsFactors=FALSE)

repeat {
  if (bytes_seen >= max_uncompressed_bytes || rows_seen >= max_variant_rows) break
  ln <- tryCatch(suppressWarnings(readLines(con, n=1L, warn=FALSE)),
                 error=function(e) { scan_error <<- conditionMessage(e); character(0) })
  if (!length(ln)) break
  bytes_seen <- bytes_seen + nchar(ln, type="bytes") + 1L

  if (startsWith(ln, "##")) {
    if (grepl("^##(fileformat|reference|source|GATKCommandLine|bcftools|contig|INFO|FORMAT)=",ln)) {
      if (grepl("^##contig=", ln)) {
        cid <- sub("^##contig=<ID=([^,>]+).*", "\\1", ln)
        contigs <- c(contigs, cid)
      } else if (grepl("^##INFO=", ln)) {
        info_defs <- c(info_defs, sub("^##INFO=<ID=([^,>]+).*", "\\1", ln))
      } else if (grepl("^##FORMAT=", ln)) {
        format_defs <- c(format_defs, sub("^##FORMAT=<ID=([^,>]+).*", "\\1", ln))
      } else if (length(metadata_lines) < 25L) {
        metadata_lines <- c(metadata_lines, substr(ln, 1L, 500L))
      }
    }
    if (grepl("PF3D7_0720700|PF3D7_0727200", ln, fixed=FALSE)) {
      if(length(header_gene_hits) < 8) header_gene_hits <- c(header_gene_hits, substr(ln,1,350))
    }
    next
  }
  if (startsWith(ln, "#CHROM")) {
    hf <- strsplit(ln, "\t", fixed=TRUE)[[1L]]
    if (length(hf) >= 10L) samples <- hf[10:length(hf)]
    header_seen <- TRUE
    next
  }
  if (startsWith(ln, "#")) next
  if (!header_seen) {
    scan_error <- "Encountered a variant row before #CHROM header; not a standard VCF prefix"
    break
  }
  z <- first_record_fields(ln)
  if (is.null(z)) { scan_error <- "Found non-VCF row with fewer than eight columns"; break }
  rows_seen <- rows_seen + 1L
  chrom <- z[1L]
  pos <- suppressWarnings(as.integer(z[2L]))
  alen <- max(1L, nchar(z[4L], type="chars"))
  rec_end <- if (is.na(pos)) NA_integer_ else pos+alen-1L
  chrom_counts[chrom] <- if (is.na(chrom_counts[chrom])) 1L else chrom_counts[chrom]+1L
  if (!is.na(pos)) {
    chrom_min[chrom] <- if (is.na(chrom_min[chrom])) pos else min(chrom_min[chrom],pos)
    chrom_max[chrom] <- if (is.na(chrom_max[chrom])) pos else max(chrom_max[chrom],pos)
  }
  if (length(first_rows) < 20L) first_rows[[length(first_rows)+1L]] <- c(z[1:7],substr(z[8],1,140))
  hit_coord <- !is.na(pos) && chrom == "Pf3D7_07_v3" &&
    ((pos <= 899213L && rec_end >= 889883L) ||
     (pos <= 1158838L && rec_end >= 1156175L))
  hit_annotation <- grepl("PF3D7_0720700|PF3D7_0727200", z[8], fixed=FALSE)
  if ((hit_coord || hit_annotation) && length(gene_rows) < 2000L) {
    gene_rows[[length(gene_rows)+1L]] <- c(z[1:7],substr(z[8],1,800),
      if (hit_coord) "YES" else "NO", if (hit_annotation) "YES" else "NO")
  }
}
close(con)

add("VCF #CHROM header found: ", header_seen)
add("Number of sample columns: ", length(samples))
add("First eight sample IDs: ", paste(head(samples,8),collapse=", "))
add("Last eight sample IDs: ", paste(tail(samples,8),collapse=", "))
add("Any duplicated sample ID: ", anyDuplicated(samples)>0)
# Optional historical 1,969-ID study roster, bundled with this script.
script_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
script_dir <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1L]), mustWork=FALSE)) else getwd()
roster_candidates <- unique(c(file.path(script_dir,"study_samples.txt"),
                              file.path(dirname(vcf_path),"study_samples.txt")))
roster_paths <- roster_candidates[file.exists(roster_candidates)]
if (length(roster_paths) > 0L) {
  roster_path <- roster_paths[1L]
  study_ids <- unique(trimws(readLines(roster_path, warn=FALSE)))
  study_ids <- study_ids[nzchar(study_ids)]
  matched <- intersect(study_ids, samples)
  missing <- setdiff(study_ids, samples)
  add("Study roster file: ", roster_path)
  add("Historical study IDs in roster: ", length(study_ids))
  add("Study IDs matched exactly to VCF header: ", length(matched))
  add("Study IDs missing from VCF header: ", length(missing))
  add("VCF sample IDs beyond study roster: ", length(setdiff(samples, study_ids)))
  writeLines(matched, file.path(output_dir,"matched_study_sample_ids.txt"))
  writeLines(missing, file.path(output_dir,"missing_study_sample_ids.txt"))
} else {
  add("Study roster comparison: skipped (study_samples.txt not found beside R script or VCF).")
}
add("Contigs declared in header (first 30): ", paste(head(contigs,30),collapse=", "))
add("Chromosome 7 declared in header: ", "Pf3D7_07_v3" %in% contigs)
add("INFO IDs: ", paste(head(info_defs,70),collapse=", "))
add("FORMAT IDs: ", paste(head(format_defs,40),collapse=", "))
add("Header lines explicitly containing target gene IDs: ",length(header_gene_hits))
if(length(header_gene_hits)) for(x in header_gene_hits) add("  ",x)
add("")
add("Records scanned in prefix: ",format(rows_seen,big.mark=","))
add("Approx uncompressed bytes read: ",format(bytes_seen,big.mark=","),
    " (",sprintf("%.1f", bytes_seen/1024^2)," MiB)")
add("Records overlapping target intervals or containing target IDs in scanned prefix: ", length(gene_rows))
add("Read error (if any): ", ifelse(is.na(scan_error),"none",scan_error))
add("THIS IS NOT A FULL-VCF SCAN. Zero matches here does NOT imply absence from the complete HPC VCF.")
add("")
add("CHROMOSOMES SEEN IN PREFIX:")
if(length(chrom_counts)) for(ch in names(chrom_counts)) {
  add("  ", ch, ": rows=", chrom_counts[[ch]],
      ", POS minimum=", chrom_min[[ch]],
      ", POS maximum=", chrom_max[[ch]])
}
add("")
add("SELECTED SOURCE/PROVENANCE HEADER LINES:")
if(length(metadata_lines)) for(x in metadata_lines) add("  ", x)

writeLines(report, file.path(output_dir,"PARTIAL_VCF_PROBE_REPORT.txt"))
writeLines(samples, file.path(output_dir,"sample_ids_header.txt"))
utils::write.table(region_info,file.path(output_dir,"target_intervals.tsv"),
                   sep="\t",row.names=FALSE,quote=FALSE)
first_df <- as.data.frame(if(length(first_rows)) do.call(rbind,first_rows) else matrix(character(0),ncol=8))
colnames(first_df) <- c("CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO_excerpt")
utils::write.table(first_df,file.path(output_dir,"first_20_variant_records.tsv"),
                   sep="\t",row.names=FALSE,quote=TRUE)
gene_df <- as.data.frame(if(length(gene_rows)) do.call(rbind,gene_rows) else matrix(character(0),ncol=10))
colnames(gene_df) <- c("CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO_excerpt","Overlaps_region","Mentions_gene_ID")
utils::write.table(gene_df,file.path(output_dir,"target_gene_hits_IN_SCANNED_PREFIX.tsv"),
                   sep="\t",row.names=FALSE,quote=TRUE)

cat(paste(report,collapse="\n"),"\n")
cat("\nReports saved to: ",output_dir,"\n",sep="")
