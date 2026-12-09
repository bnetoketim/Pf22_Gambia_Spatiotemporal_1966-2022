# Execution layout

The scientific folders in this repository are a source distribution layout, not an assertion that all original launchers work from these new paths. Original scripts retain their input and output path conventions. For validation, use an isolated execution workspace with authorised inputs and the original directory names expected by the scripts. Do not overwrite an existing analysis workspace. Preserve the relative locations of local modules and launchers.

| Repository source directory | Original execution directory |
|---|---|
| `01_data_preparation/targeted_variant_recovery` | `PX1_NFS1_Local_Recovery_v3` |
| `01_data_preparation/partial_vcf_inspection` | `PX1_NFS1_probe` |
| `01_data_preparation/candidate_gene_extraction` | `Pf23_HPC_Extraction` |
| `01_data_preparation/genomewide_variant_extraction` | `Pf22_Stage14_GenomewideRecovery_v1` |
| `02_variant_quality_control/genotype_and_metadata_qc` | `Pf22_Stage1_QC_Metadata_v1` |
| `02_variant_quality_control/variant_audit` | `Pf22_Stage2_Audit_v1` |
| `02_variant_quality_control/technical_qc` | `Pf22_Stage3_TechnicalQC_v1` |
| `02_variant_quality_control/depth_sensitivity` | `Pf22_Stage4_DP_Sensitivity_v1` |
| `02_variant_quality_control/all_gene_variant_summary` | `Pf22_Stage5_22Gene_v2` |
| `02_variant_quality_control/comparability_assessment` | `Pf22_Stage6_PanelReadiness_v1` |
| `02_variant_quality_control/source_provenance` | `Pf22_Stage10_Provenance_Audit_v1` |
| `02_variant_quality_control/ascertainment_assessment` | `Pf22_Stage11_Ascertainment_Provenance_v1` |
| `03_temporal_analyses/historical_robustness` | `Pf22_Stage9_Historical_Robustness_v1` |
| `03_temporal_analyses/treatment_era` | `Pf22_Stage18_TreatmentEra_v1` |
| `03_temporal_analyses/variant_frequency_contrasts` | `Pf22_Stage19_Synthesis_v1` |
| `04_spatial_analyses/matched_spatiotemporal` | `Pf22_Stage12_MatchedGeoTemporal_v1` |
| `05_population_structure/targeted_panel_diagnostics` | `Pf22_Stage13_StructureReadiness_v1` |
| `05_population_structure/shared_site_pca` | `Pf22_Stage15_SharedSitePCA_v1` |
| `06_genetic_relatedness/relatedness_estimation` | `Pf22_Stage16_Relatedness_v1` |
| `06_genetic_relatedness/relatedness_sensitivity` | `Pf22_Stage17_Relatedness_Integration_v1` |
| `08_statistical_validation/model_feasibility` | `Pf22_Stage7_AnalysisDesign_v1` |
| `08_statistical_validation/model_robustness` | `Pf22_Stage8_ModelRobustness_v1` |
| `09_figures_and_tables/pca_diagnostic_atlas` | `Pf22_Stage13b_PCA_DiagnosticAtlas_v1` |
| `09_figures_and_tables/genomewide_pca` | `Stage15_PCA_Complete_Review_and_Figures` |
| `09_figures_and_tables/structure_and_relatedness` | `reviews/Pf22_Stage15b_Stage16_Review` |
| `09_figures_and_tables/resistance_marker_figures` | `reviews/Pf22_Stage18B_Marker_Review_v1` |
| `07_resistance_marker_assessment/marker_genotype_audit` | `Pf22_Stage18_TreatmentEra_v1/hpc` |

The treatment-era module and marker audit should be restored to the same original execution directory if running the original scripts. The two review packages under `reviews/` may require additional inputs or companion scripts; consult their code and validate dependencies. Figure generation that is coupled to a workflow stays within that workflow. Source checksums identify unchanged files, not successful execution or scientific validity.
