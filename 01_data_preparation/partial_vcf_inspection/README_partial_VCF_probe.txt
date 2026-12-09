SAFE PROBE OF PARTIALLY DOWNLOADED PARENT VCF
================================================
TARGET: ~/Downloads/plasmodium/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf

What to do on your Mac:
1. Unzip the probe package (it contains inspect_partial_parent_vcf.R and study_samples.txt).
2. Open Terminal; run:
     Rscript "/path/to/unzipped/inspect_partial_parent_vcf.R"
   OR supply the large VCF path as the first argument:
     Rscript "/path/to/inspect_partial_parent_vcf.R" \
       "$HOME/Downloads/plasmodium/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf"
3. Upload only the small file created at:
     ~/Downloads/plasmodium/PX1_NFS1_partial_probe/PARTIAL_VCF_PROBE_REPORT.txt
   Also useful: first_20_variant_records.tsv, target_gene_hits_IN_SCANNED_PREFIX.tsv.

The script:
 - checks file size and detects plain-text vs gzip/BGZF by its first bytes;
 - reads a bounded prefix of the file, NOT 89 GB;
 - captures VCF header, sample count, references, annotation fields;
 - matches sample IDs to the historical 1,969-study-ID roster included;
 - lists the first 20 variants (without thousands of genotype calls);
 - checks whether gene coordinates/IDs are visible in the scanned prefix.

IMPORTANT LIMITS
 - This file is incomplete. No full-file integrity test is attempted.
 - Zero hits in the sampled beginning DOES NOT mean PX1/NFS1 are absent.
 - Do NOT run readVcf(), read.vcfR(), read.table() or gunzip() on 89 GB.
 - Use the complete original file on HPC for a definitive gene-region scan.
 - The 1,969-ID roster is from the earlier Appendix/source audit, not a new
   validation of per-sample year or region from metadata.xlsx.
