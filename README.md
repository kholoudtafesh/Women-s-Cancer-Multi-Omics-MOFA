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
│   ├── limitations_and_reproducibility.md
│   └── leishmania_major_project.md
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

---

## Additional research project: *Leishmania major* target prioritization and auditable molecular docking

**Title:** *Transparent target prioritization in Leishmania major and a fully auditable AutoDock Vina workflow for the platelet-activating factor acetylhydrolase LmjF.35.3020 (UniProt E9AFC6)*

**Researcher:** Kholoud Tafesh  
**Role:** First Author and Work Package Leader  
**Contribution:** Independently conducted the computational analyses and wrote the manuscript.  
**Supervisor:** Dr. Nourhan Hassan  
**Research output:** Zenodo preprint/research record (October 2026)  
**DOI:** [10.5281/zenodo.23642605](https://doi.org/10.5281/zenodo.23642605) · [Zenodo record](https://zenodo.org/records/23642605)

This project presents an auditable computational framework for prioritizing putative drug targets in *Leishmania major*, followed by a detailed sequence, structural, and molecular-docking case study of LmjF.35.3020, annotated as a platelet-activating factor acetylhydrolase (PAF-AH; UniProt E9AFC6).

### Scope and reported outputs

- Audited a master set of **6,457 parasite proteins**, with functional annotation coverage reported as **54.11% InterPro**, **29.72% Gene Ontology**, and **2.85% KEGG**.
- Recovered and regenerated composite scores for **6,266 proteins (97.04%)**.
- Documented a **52-protein candidate export** and a nested **40-protein shortlist**.
- Examined LmjF.35.3020 in the context of the PAF-AH family and alpha/beta-hydrolase fold; the record reports a complete **Ser266–His390–Asp299 catalytic triad** and predicted binding-pocket geometry.
- Documented a compound-selection cascade of **1,514 compounds**, followed by an **AutoDock Vina 1.2.5** screen of **77 ligands**.
- Reported best-pose scores ranging from **−10.390 to −4.604 kcal/mol**, with a median of **−7.18 kcal/mol**.

### Interpretation and limitations

The Zenodo record documents important qualifications to the prioritization framework: the composite score is an unweighted sum of five components; two component labels mean InterPro annotation is counted twice; and the predicted-essentiality component is based on an upper-quartile ortholog-count threshold rather than direct genetic evidence. The record also reports that overall rank order is robust to reweighting, while the leading ten proteins are not, and that exported tiers are curated rather than strictly score-ranked.

The docking outputs are computational pose-ranking predictions, not experimental evidence of binding or inhibitory activity. The record notes that decoy screening and counter-docking were not performed. Accordingly, this work is presented as computational target prioritization, structural assessment, and reproducible workflow development—not experimental target validation.

For the full project description and contribution statement, see [the dedicated project page](documentation/leishmania_major_project.md).

## Reference

Tafesh K, et al. *Transparent target prioritization in Leishmania major and a fully auditable AutoDock Vina workflow for the platelet-activating factor acetylhydrolase LmjF.35.3020 (UniProt E9AFC6).* Zenodo. October 2026. [https://doi.org/10.5281/zenodo.23642605](https://doi.org/10.5281/zenodo.23642605)

## Citation for the multi-omics project

The project script identifies the following related study; see [References](references/references.md) for the citation recorded in the source materials:

Nguyen and Vafaee, *Scientific Reports* (2025), DOI: 10.1038/s41598-025-20572-y.
