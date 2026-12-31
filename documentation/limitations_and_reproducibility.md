# Limitations and reproducibility notes

The following items were identified during an initial review of the supplied script and presentation. They are recorded for transparent follow-up and have not been silently corrected.

## Machine-specific file paths

The R script contains Windows absolute paths rooted at `G:/New_R_Pro/`. These paths are environment-specific and will require adaptation before execution on another machine.

## Sample-count discrepancy

The script's cohort summary appears to total 1,357 samples (BRCA 612, CESC 289, UCEC 168, and OV 288), whereas the presentation reports 1,354 primary solid tumor samples. The discrepancy should be reconciled against the actual sample inclusion and filtering steps before publication.

## Methylation input references

The methylation preparation calls for CESC and OV appear to use `BRCA_DM27` as the first input. Confirm whether this is intentional or a copy/paste issue by tracing the relevant objects and upstream preparation. No correction has been made here.

## Clinical variables

A script comment around the clinical-variable section states that Age and Stage will be simulated for demonstration. The exact implementation and whether these variables enter any reported analysis should be checked. Simulated variables must not be represented as observed clinical measurements.

## External validation terminology

The presentation uses the phrase “External Validation” for the 20-gene proxy signature. The script appears to calculate signature scores and correlations within the same TCGA context. Independent external validation should not be claimed unless a separate external cohort and its analysis are documented.

## Data and execution records

The reviewed project materials did not include raw TCGA data, a complete execution log, or a verified environment lockfile. Therefore, the reported outputs have not been independently regenerated as part of this repository setup.

## Preservation policy

The original R script and PowerPoint presentation are to be retained without changes to their scientific content. Any future code corrections should be made in a clearly documented, version-controlled revision, with the original preserved for traceability.
