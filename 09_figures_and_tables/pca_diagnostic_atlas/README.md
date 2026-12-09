# Stage 13b: Targeted-panel PCA diagnostic figure atlas

**Scope:** Figures recast the existing Stage 13 PCs by different metadata labels; these are **not independent PCAs or genome-wide ancestry estimates**. Every figure is marked `TECHNICAL DIAGNOSTIC`.

## Fixed manuscript working directory

```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
source .venv-pf22/bin/activate
python3 Pf22_Stage13b_PCA_DiagnosticAtlas_v1/render_stage13b_atlas.py
```

Reads the exact Stage 13 generated files from `Pf22_Stage13_StructureReadiness_v1/results`; output: `Pf22_Stage13b_PCA_DiagnosticAtlas_v1/results` with three formats per figure: vector PDF, vector SVG, and 400-dpi PNG. Requires `numpy pandas matplotlib` only.

No new PCA was fitted here, so the PC axes do **not** change across year-only/region-only/facet displays of the *same* input fit. Different fits (2019 vs 2019+2022; thinned vs unthinned) have independent PCA spaces and must not be directly compared coordinate-for-coordinate.

### Scientifically important caveats

- The SNPs come from 22 selected antimalarial candidate genes. They are not independent genome-wide neutral markers.
- The Stage 13 `5kb_thinned` models apply physical distance thinning, **not empirical LD pruning**. They contain only 20 or 21 sites.
- Stage 13 PC1 strongly correlates with missing genotype calls, even after thinning.
- Callability is among selected eligible *variable* sites, not whole-genome completeness.
- The study's 2019–2022 matched-cohort PCA displays represent only the 843 retained isolates for the 108-site model (or 852 isolates in 21-site thinned model), not all 1,969 study isolates.
- Pf7/Pf8 exact ID matches establish only membership in releases, not that the merged VCF genotypes originated in those releases.
- Comparisons across collection years must account for source/release batch and uneven coverage; colour overlays alone cannot establish such independence.
- The gene × year images are **genotype-callability heatmaps, not PCAs**, including the full 1966–2022 series from Stage 5. The 18-year heatmaps are produced when the Stage 5 gene-year table exists in the project folder; they do not attempt a cross-year PCA under unequal callability.

### Main manuscript versus supplementary

All 22 figures are QC/diagnostics for now. Do not promote any of these to biological structure figures. Future publication-quality population structure figures should be computed from harmonized, neutral, empirically LD-pruned *genome-wide* SNPs, ideally paired with Fws/clone assessment and relatedness diagnostics. See `FIGURE_SELECTION_GUIDE.md`.
