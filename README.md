# Multi-organ Aging Imbalance

Analysis code accompanying the manuscript:

> **Beyond accelerated aging: Multi-organ aging imbalance predicts adverse health outcomes**  
> Yucan Li, Yanfei Guo, Xinming Xu, Xinyi He, Yi Zheng, Chen Suo, Zhenqiu Liu, Ziyu Yuan, Yanfeng Jiang, Kelin Xu\*, Xingdong Chen\*  
> Preprint: https://doi.org/10.21203/rs.3.rs-11629199/v1

## Overview

This repository provides the core R scripts for quantifying **multi-organ aging imbalance** (the within-person standard deviation of standardized organ-specific biological-age deviations) and reproducing the downstream association analyses across UK Biobank, five external cohorts (ELSA, NHANES, CHARLS, SSACB, and TZL), and the UK Biobank plasma proteomic subcohort.

Upstream sex-specific operational equations for the six phenotype-derived organ biological ages and overall biological age are reported in full in **Supplementary Table 2** of the manuscript.

## Requirements

- **R** version `4.4.1` (or compatible R 4.x)
- Core R packages used in these scripts:
  - `data.table`
  - `survival`
  - `geepack`
  - `metafor`
  - `sandwich`
  - `haven`
  - `ggplot2`

## Repository Structure

```text
.
├── README.md
├── LICENSE
└── scripts/
    ├── 00_setup.R                    # Portable workspace and directory configuration
    ├── 01_compute_imbalance.R        # Compute standardized organ AgeDev, mean AgeDev, and imbalance
    ├── 02_build_transitions.R        # Construct incident organ disease and multimorbidity transitions
    ├── 03_ukb_continuous_models.R    # UK Biobank Cox models and adjustment sensitivity analyses
    ├── 04_external_mortality.R       # External-cohort all-cause mortality models and meta-analysis
    ├── 05_external_disease.R         # External-cohort incident organ disease models
    ├── 06_external_frailty.R         # Frailty burden (GEE) and incident frailty (landmark Cox) in ELSA/CHARLS
    ├── 07_exposure_associations.R    # Lifestyle, psychosocial, and socioeconomic correlates in UKB
    ├── 08_protein_associations.R     # Plasma proteomic associations with phenotype-derived imbalance
    ├── 09_protein_age_imbalance.R    # 11-organ ProAge imbalance derivation and outcome associations
    └── 10_plot_summary_adapter.R     # Utility script for summary plots from model output tables
```

## Usage

1. Set the environment variable `BALANCE_CODE_ROOT` to the root directory of this repository (defaults to `.` when run from the repository root).
2. Place the cohort-derived preprocessed input objects (obtained under approved data-access agreements) into the expected `work/05_Results/analysis_v3/objects/` and `work/05_Results/analysis_v4/objects/` directories configured in `scripts/00_setup.R`.
3. Run scripts sequentially from `01_compute_imbalance.R` through `09_protein_age_imbalance.R`, for example:

```bash
Rscript scripts/01_compute_imbalance.R
Rscript scripts/02_build_transitions.R phenotype
Rscript scripts/03_ukb_continuous_models.R
```

## Data Availability

Individual-level cohort data are **not** included in this repository due to data-use agreements and participant privacy protections:

- **UK Biobank**: Available to approved researchers via https://www.ukbiobank.ac.uk/use-our-data/apply-for-access/
- **CHARLS**: Available upon registration at https://charls.pku.edu.cn/en/
- **ELSA**: Available via the UK Data Service (https://www.elsa-project.ac.uk/accessing-elsa-data)
- **NHANES**: Public-use data and linked mortality files are available via the US CDC/NCHS (https://www.cdc.gov/nchs/nhanes/)
- **SSACB & TZL**: Available from the corresponding authors upon reasonable request, subject to cohort data-access requirements.

## License

This project is released under the MIT License. See [LICENSE](LICENSE) for details.
