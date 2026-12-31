# Limitations and reproducibility review

This document records issues identified by inspecting the repository's R script and 16-slide presentation. These are review findings, not silent corrections to the scientific source files.

## 1. Cohort sample-count discrepancy

The script's MOFA sample metadata summary reports:
- BRCA: 612
- CESC: 289
- OV: 288
- UCEC: 168

These values sum to **1,357**, whereas slide 2 of the presentation reports **1,354 primary solid-tumor samples**. Reconcile the final sample inclusion, matching, and filtering steps, then use one traceable cohort count consistently in the presentation and manuscript.

## 2. Methylation feature-reference choices

The script calls:
- `CESC_DM_clean <- filter_omics_DM_matrix(BRCA_DM27, CESC_DM)`
- `OV_DM_clean <- filter_omics_DM_OV_UCEC_matrix(BRCA_DM27, OV_DM)`

Both CESC and OV processing use `BRCA_DM27` as the first argument that defines the feature reference set. This may be intentional, but it needs to be confirmed against the intended probe/feature harmonization strategy and the source datasets. Do not change these calls without verifying the design and downstream consequences.

## 3. Proxy-signature assessment is internal, not independent external validation

The script selects the top 20 gene-expression weights from `GE_top50`, calculates signature scores using `mofa_data$GE`, and correlates those scores with `factor13_scores`. The calculation therefore uses the TCGA analysis data and Factor 13 scores from the same project context.

The presentation labels this section “External Signature Validation” and reports a correlation. Based on the supplied code, this is an **internal proxy-signature concordance assessment**. It does not demonstrate performance in an independent GEO, ICGC, or other external cohort. Independent external validation remains future work, as also stated on slide 14.

## 4. Pan-Gyn molecular classification is provisionally assigned

In the final classification block, the script sets `Molecular_PanGyn = TRUE` and comments that this is being assumed because the variance table was for views. Consequently, the “Strong Pan-Gyn Prognostic Candidate” label is not supported by an independently calculated molecular-Pan-Gyn criterion in that block. The classification logic should be revised or its provisional nature made explicit before making a strong pan-cancer claim.

## 5. Age and Stage comment conflicts with the implemented data path

A comment in the nomogram section says Age and Stage will be simulated for demonstration. However, earlier code in `prepare_clinical()` attempts to extract Age and Stage from the TCGA phenotype data, and the later `factor13_clinical` join carries Age and Stage from `surv_data` into the nomogram dataset. The nomogram section then filters for non-missing values and fits a Cox model using these variables.

The visible implementation therefore appears to use phenotype-derived clinical fields rather than generating simulated values in that section. The comment is stale or inconsistent with the code path and should be corrected only after confirming the provenance and completeness of the actual Age and Stage columns used in the model.

## 6. Clinical nomogram claims

The script constructs a nomogram using Factor 13, Age, Stage group, and Cancer. The supplied materials do not document independent validation of this model. Avoid describing it as a clinically validated or ready-to-use clinical tool. Report it as a model developed within the current analysis until external validation and calibration are demonstrated.

## 7. Machine-specific paths

The R script contains Windows absolute paths rooted at `G:/New_R_Pro/`. These paths are environment-specific and need to be parameterized or adapted for another machine. Preserve the original script and document any reproducible, portable revision separately.

## 8. Figures and tables

The repository currently contains 11 PNG figures in `results/figures/`. A tables directory is reserved, but no result tables are currently committed there. Add tables only when their values and provenance have been checked against the analysis outputs.

## 9. Software and execution provenance

The repository does not currently include a verified environment lockfile, complete package-version record, or full execution log. Record the R version, package versions, Python environment details (where relevant to MOFA2/reticulate), data retrieval date, and execution details for any reproduced run.

## 10. Data availability

Raw TCGA datasets and patient-level data are not included in this repository. Reproduction requires obtaining the relevant source data and confirming the exact sample and feature filters used.

## Preservation policy

The supplied R script and PowerPoint presentation are retained as source materials. Any future methodological or code corrections should be made in a clearly identified revision, with the original files preserved for traceability.
