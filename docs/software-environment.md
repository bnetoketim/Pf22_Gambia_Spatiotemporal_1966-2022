# Software environment

The selected Python scripts import NumPy, pandas, SciPy, matplotlib, openpyxl and statsmodels, in addition to standard-library and local modules. The root requirements file lists these direct external imports; it is not a version-locked environment.

The manuscript reports BCFtools 1.19 for variant processing and PLINK 2 v2.00a6LM for pruning and PCA. The recorded Topato runtime includes Python 3.9.18, BCFtools 1.19 (linked HTSlib 1.19), standalone bgzip/tabix from HTSlib 1.19.1, and PLINK v2.00a6LM AVX2 Intel (2 March 2024). R and shell/Slurm tools are required for the corresponding launchers. Exact R and Python package versions and a compatible installation environment remain to be confirmed from execution records.

Install dependencies in an isolated environment compatible with the intended Python version. Confirm package versions and run the relevant checks before reproducing the manuscript results. The requirements file alone does not establish reproducibility.
