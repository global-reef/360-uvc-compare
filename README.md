# 🐠 360° Video vs. Underwater Visual Census

Comparative assessment of 360° underwater video viewing methods and conventional underwater visual census (UVC) for monitoring coral reef fish assemblages around Koh Tao, Thailand.

This repository contains the reproducible analytical workflow for Global Reef project **S08**.

---

## 🌊 Overview

Underwater video offers an alternative to diver-based fish surveys, allowing observations to be reviewed, archived and independently annotated. However, differences in viewing coverage, image quality and fish detectability may influence recorded abundance and assemblage composition.

This study compares three viewing configurations derived from the same 360° footage against simultaneous UVC observations:

- **UVC:** Independent underwater visual censuses conducted by two divers.
- **360 View:** Panoramic representation of the full 360° footage.
- **Pan:** Automated rotating perspective.
- **Interactive 360:** Manual navigation through the 360° footage during annotation.

The analytical dataset comprises 40 matched surveys conducted across seven reef sites around Koh Tao between June and July 2026.

---

## 🎯 Research questions

1. How does recorded fish abundance differ between UVC and 360° video viewing methods?
2. How does survey method influence recorded fish assemblage composition and taxonomic richness?
3. Do detection and abundance discrepancies vary among fish taxonomic groups?
4. To what extent are abundance discrepancies attributable to missed detections versus differences in counting?

---

## 📊 Analytical framework

- **Overall abundance:** Negative binomial generalised linear mixed models (GLMMs) and paired abundance agreement metrics.
- **Assemblage composition:** Zero-adjusted Bray-Curtis dissimilarities, PERMANOVA, PERMDISP and NMDS ordination.
- **Taxon-specific abundance:** Poisson and negative binomial GLMMs, with false discovery rate correction across taxon-specific comparisons.
- **Detection and abundance discrepancies:** Paired detection frequencies and decomposition of abundance differences into missed detections, lower counts, higher counts and video-only detections.
- **Pomacentridae:** Separate abundance modelling using a zero-inflated negative binomial GLMM to accommodate the distinct counting protocol.
- **Sensitivity analyses:** Assessment of alternative model specifications, abundance transformations and taxonomic coverage.

---

## 📁 Repository structure

The analysis is organised into sequential R scripts, with dated analysis outputs generated during execution.

| Script | Description |
|---|---|
| `00_SETUP.R` | Package loading, analysis settings, directory creation and shared functions |
| `01_CLEAN.R` | MASTER dataset import, cleaning, survey matching and preparation |
| `02_EXPLORE.R` | Exploratory analyses, descriptive summaries and taxonomic eligibility |
| `03_MODEL.R` | Statistical models, model selection, diagnostics and sensitivity analyses |
| `04_RESULTS.R` | Model estimates, contrasts, agreement metrics and manuscript tables |
| `05_PLOTS.R` | Publication-ready figures |
| `SCRATCH.R` | Temporary exploratory work outside the primary analytical workflow |

---

## ⚙️ Running the analysis

1. Clone the repository:

   ```bash
   git clone https://github.com/global-reef/360-uvc-compare.git
   ```

   Alternatively, use **File → New Project → Version Control → Git** in RStudio, or download the repository as a ZIP file from GitHub if you have access.

2. Open the R project in RStudio. Ensure the working directory is the repository root.
3. Install the required packages if necessary.
4. Specify the analysis date and MASTER dataset date in `00_SETUP.R`.
5. Run scripts `00_SETUP.R` through `05_PLOTS.R` sequentially within the same R session.

All data preparation is conducted programmatically from the MASTER dataset. Downstream scripts depend on objects created earlier in the workflow. If a script fails, resolve the error before continuing.

---

## 📦 Main dependencies

Analyses were conducted in R version 4.6.1.

- Data handling: `tidyverse`, `janitor`, `lubridate`
- Statistical modelling: `glmmTMB`, `vegan`, `permute`
- Inference and diagnostics: `emmeans`, `performance`, `DHARMa`
- Figures: `ggplot2` (via `tidyverse`), `patchwork`

Package versions and citations are documented in the analysis outputs.

---

## 📈 Main outputs

- Survey completeness and exploratory summaries
- Statistical model fits and residual diagnostics
- Estimated marginal means and abundance ratios
- Paired abundance and assemblage agreement metrics
- Taxon-specific detection and abundance discrepancies
- Model sensitivity analyses
- Publication-ready figures and manuscript tables
- R session information and package citations

---

## License

This repository and its data are not licensed for redistribution. For collaboration inquiries, contact [scarlett@global-reef.com](mailto:scarlett@global-reef.com).

**Affiliation:** [Global Reef](https://global-reef.com), Koh Tao, Thailand
