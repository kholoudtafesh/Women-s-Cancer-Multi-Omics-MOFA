# Women’s Cancer Multi-Omics Integration and MOFA2

**Researcher:** Kholoud Tafesh  
**Project type:** Academic research and professional portfolio  
**Cancer cohorts:** Breast invasive carcinoma (BRCA), cervical squamous cell carcinoma and endocervical adenocarcinoma (CESC), ovarian serous cystadenocarcinoma (OV), and uterine corpus endometrial carcinoma (UCEC).

## Project overview

This project explores multi-omics integration across four women's cancer cohorts using The Cancer Genome Atlas (TCGA) data and the Multi-Omics Factor Analysis framework (MOFA2). The project materials describe an analysis workflow involving molecular data integration, latent-factor exploration, survival analysis, biological interpretation, and development of a 20-gene proxy signature.

The repository is intended to document the research workflow and preserve the original project materials. Interpretations and numerical results should be read in the context of the source script and presentation included with the project.

## Omics and analysis scope

The source materials cover integration of multiple molecular data layers, including:
- mRNA expression
- miRNA expression
- lncRNA expression
- DNA methylation

The analyses presented in the project materials include:
- TCGA data acquisition and preparation
- Multi-omics integration using MOFA2
- Latent-factor exploration and interpretation
- Survival analysis
- A 20-gene proxy signature and nomogram-related analysis

## Repository structure

```text
.
├── README.md
├── .gitignore
├── source_files/
│   ├── DAV-R_GraduationProject.R
│   ├── Kholoud_Tafesh_dav-r-ss2026_GraduationProject.md
│   └── Kholoud_Tafesh_dav-r-ss2026_GraduationProject.pptx
├── documentation/
│   ├── project_overview.md
│   ├── methodology.md
│   ├── data_sources.md
│   ├── software_and_dependencies.md
│   └── limitations_and_reproducibility.md
├── results/
│   ├── figures/README.md
│   └── tables/README.md
└── references/
    └── references.md
```

## Source materials

The original R script and project presentation are intended to be preserved without changing their scientific content. The Markdown-extension source file is an R script; a copy with the conventional `.R` extension is provided for easier identification and use.

## Data availability and privacy

TCGA data are not bundled in this repository. The analysis script retrieves or processes data through its documented workflow. Do not commit patient-level data, credentials, tokens, private keys, local workspace files, or other restricted material.

## Reproducibility

The original script contains machine-specific Windows paths. These paths may need to be adapted before the workflow can run in another environment. The source materials also contain points requiring verification, documented in [Limitations and reproducibility](documentation/limitations_and_reproducibility.md). Those points are recorded as review notes and have not been silently corrected.

## Research integrity

This repository distinguishes source-reported analyses from independently reproduced results. The inclusion of a result or analysis description does not by itself imply independent validation. No missing values, undocumented methods, or unsupported results are inferred or added.

## Citation

If you use or refer to this project, cite the project author and the specific version or commit used. Add formal publication details here if a manuscript or publication becomes available.
