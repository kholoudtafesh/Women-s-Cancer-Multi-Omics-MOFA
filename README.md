# Multi-Omics Prognostic Marker Discovery and Survival Modelling: A Pan-Cancer Analysis of Women’s Specific Tumours

**Researcher:** Kholoud Tafesh  
**Project type:** Academic research and professional portfolio  
**Cancer cohorts:** Breast invasive carcinoma (BRCA), cervical squamous cell carcinoma and endocervical adenocarcinoma (CESC), ovarian serous cystadenocarcinoma (OV), and uterine corpus endometrial carcinoma (UCEC).

## Project overview

This project explores multi-omics integration across four women's cancer cohorts using The Cancer Genome Atlas (TCGA) data and the Multi-Omics Factor Analysis framework (MOFA2). The project materials describe an analysis workflow involving molecular data integration, latent-factor exploration, survival analysis, biological interpretation, and development of a 20-gene proxy signature.

The repository is intended to document the research workflow and preserve the original project materials. Interpretations and numerical results should be read in the context of the source script and presentation included with the project.

## Omics and analysis scope

The source materials cover integration of multiple molecular data layers, including:
1. Gene Expression (GE): mRNA expression levels (how active genes are). 
2. miRNA Expression (ME): Small non-coding RNAs that regulate genes. 
3. Copy Number Variation (CNV): Structural duplications or deletions in the genome. 
4. DNA Methylation (DM): Chemical tags on DNA that typically turn genes off. 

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


## Data availability and privacy

TCGA data are not bundled in this repository. The analysis script retrieves or processes data through its documented workflow.


## Reproducibility

The original script contains machine-specific Windows paths. These paths may need to be adapted before the workflow can run in another environment.


## Citation


