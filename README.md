# Community Prevalence Survey with Paired-Eye Data: Analysis Pipeline (R)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25097501.svg)](https://doi.org/10.5281/zenodo.25097501)

A reproducible R workflow for a **cross-sectional community prevalence survey** (`n = 430` adults aged 40 years or older) with participant-level questionnaire data and **paired eye-level measurements**. It is demonstrated on glaucoma prevalence, risk factors and awareness.

> **Data notice:** Synthetic data modelled on a real clinical research project; original data withheld for confidentiality.
>
> `R/00_generate_synthetic_data.R` draws all variables from a Gaussian copula built only from aggregate parameters (quantiles, category proportions and latent correlations), so the two eyes of each participant stay correlated. Cup-to-disc ratio and visual acuity are snapped to their clinical measurement grids.

---

## Statistical methods demonstrated

| Step | Methods |
| :--- | :--- |
| Prevalence | Participant- and eye-level prevalence with exact Clopper-Pearson 95% CIs; age-stratified prevalence; Cochran-Armitage test for trend |
| Group comparison | Wilcoxon rank-sum and Fisher's exact tests (Monte Carlo for multi-level factors) by disease status |
| Case profile | Previously known versus newly detected cases; subtype distribution with exact CIs |
| Clustered (paired-eye) data | Generalised estimating equations (`geepack`) with an exchangeable working correlation for eye-level outcomes; inter-eye ICC(1) |
| Rare-outcome regression | Firth penalised logistic regression (`logistf`) for participant-level risk factors |
| Awareness | Proportions with exact CIs, comparison by disease status and trend across age groups |
| Figures | 300-dpi prevalence chart with CIs, eye-level boxplots, forest plot, awareness chart |

---

## Repository structure

```text
population-prevalence-survey-pipeline/
├── run_all.R                         # Runs the full pipeline
├── R/
│   ├── 00_install_packages.R
│   ├── 00_generate_synthetic_data.R  # data/synthetic_eye_survey_n430.csv
│   ├── 01_statistical_analysis.R     # Tables 1-6
│   ├── 02_generate_figures.R         # Figures 1-4
│   ├── utils_synthetic.R             # Gaussian-copula simulator
│   └── utils_stats.R                 # Formatting helpers
├── data/
└── output/ (tables/, figures/)
```

## Quick start

```r
source("R/00_install_packages.R")  # first time only
source("run_all.R")
```

Tested with R 4.6. Required packages: `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scales`, `logistf`, `geepack`.

---

## Sample outputs (synthetic data)

### Prevalence by age group
![Prevalence by age group](output/figures/Figure1_prevalence_by_age.png)

### Eye-level measurements by diagnosis
![Eye-level measures](output/figures/Figure2_eye_measures_by_diagnosis.png)

---

## Author

**Islam Elsayed Elnemr**, MBBCh, M.Sc., FCCS
- ORCID: [0000-0002-4415-7304](https://orcid.org/0000-0002-4415-7304)
- GitHub: [github.com/IslamElnemr](https://github.com/IslamElnemr)

## How to cite

See [`CITATION.cff`](CITATION.cff).

## License

MIT License. See [LICENSE](LICENSE).
