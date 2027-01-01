# Multi-Omics Prognostic Marker Discovery and Survival Modelling: A Pan-Cancer Analysis of Women’s Specific Tumours

**Researcher:** Kholoud Tafesh  
**Project type:** Academic research and professional portfolio  
**Cancer cohorts:** BRCA, CESC, OV, and UCEC  
**Integration framework:** MOFA2

## Project overview

This project explores multi-omics integration and survival-associated molecular factors across four women's cancer cohorts using The Cancer Genome Atlas (TCGA) data and the Multi-Omics Factor Analysis framework (MOFA2).

The source materials describe four molecular data layers:
- **GE:** mRNA gene expression
- **ME:** miRNA expression
- **DM:** DNA methylation
- **CNV:** copy-number variation

The workflow includes TCGA data acquisition and preparation, multi-omics integration, latent-factor exploration, survival analysis, biological interpretation, and development of a 20-gene proxy signature and clinical nomogram.

The repository preserves the supplied analysis script and presentation. Reported findings should be interpreted alongside the methodological review notes; inclusion in the presentation does not establish independent validation.

## Cohorts

- **BRCA:** Breast invasive carcinoma
- **CESC:** Cervical squamous cell carcinoma and endocervical adenocarcinoma
- **OV:** Ovarian serous cystadenocarcinoma
- **UCEC:** Uterine corpus endometrial carcinoma

## Repository contents

```text
.
├── README.md
├── .gitignore
├── source_files/
│   ├── R_Script Women's Specific Tumors Pipeline.R
│   ├── README-women's specific tumors Pipeline.md
│   └── PPT-women's specific tumors Pipeline.pptx
├── documentation/
│   ├── project_overview.md
│   ├── methodology.md
│   ├── data_sources.md
│   ├── software_and_dependencies.md
│   └── limitations_and_reproducibility.md
├── results/
│   ├── figures/
│   │   ├── README.md
│   │   └── project figure files (.png)
│   └── tables/
│       └── README.md
└── references/
    └── references.md
```

## Key materials

- **R analysis script:** `source_files/R_Script Women's Specific Tumors Pipeline.R`
- **Original-format script copy:** `source_files/README-women's specific tumors Pipeline.md`. This file contains R code despite its `.md` extension; the `.R` file is the convenient script entry point.
- **Project presentation:** `source_files/PPT-women's specific tumors Pipeline.pptx`
- **Figures:** 11 PNG files are currently stored in `results/figures/`.

The source script and presentation were checked against the supplied originals using Git blob SHA-1 values. The `.md` copy preserves the original CRLF line endings; the `.R` copy uses the equivalent LF-normalized text. The presentation binary matches the supplied PPTX.

## Data availability and privacy

Raw TCGA data and patient-level datasets are not bundled in this repository. The R script contains data-acquisition and data-processing steps. Do not commit restricted or identifiable patient-level data, credentials, tokens, or private keys.

## Reproducibility and interpretation

The original script contains machine-specific Windows paths that need to be adapted before execution in another environment. Additional points requiring verification—including a sample-count discrepancy, methylation feature-reference choices, the scope of the proxy-signature assessment, and a provisional Pan-Gyn classification assignment—are documented in [Limitations and reproducibility](documentation/limitations_and_reproducibility.md).

The 20-gene proxy signature is scored and correlated with Factor 13 within the TCGA analysis context in the supplied script. This is an internal proxy-score assessment, not independent external-cohort validation.


## Citation

The project script identifies the following related study; see [References](references/references.md) for the citation recorded in the source materials:

Nguyen and Vafaee, *Scientific Reports* (2025), DOI: 10.1038/s41598-025-20572-y.
