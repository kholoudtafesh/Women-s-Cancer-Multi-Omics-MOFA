# *Leishmania major* target prioritization and auditable molecular docking

## Research output

**Full title:** *Transparent target prioritization in Leishmania major and a fully auditable AutoDock Vina workflow for the platelet-activating factor acetylhydrolase LmjF.35.3020 (UniProt E9AFC6)*

**First author and Work Package Leader:** Kholoud Tafesh  
**Contribution:** Independently performed the computational analyses and wrote the manuscript.  
**Supervisor:** Dr. Nourhan Hassan  
**Other contributors:** The full author/contributor list is retained in the official Zenodo record.  
**Output type:** Preprint / research record  
**Publication date shown in the record:** October 2026  
**DOI:** [10.5281/zenodo.23642605](https://doi.org/10.5281/zenodo.23642605)  
**Record:** [https://zenodo.org/records/23642605](https://zenodo.org/records/23642605)

## Project overview

This work describes a transparent computational framework for prioritizing putative drug targets in *Leishmania major*, followed by a detailed structural and molecular-docking case study of LmjF.35.3020, a platelet-activating factor acetylhydrolase (PAF-AH; UniProt E9AFC6).

The project combines parasite-proteome assessment, functional annotation and multi-criterion prioritization with sequence/structure interpretation and a documented AutoDock Vina workflow. The emphasis is on traceability, reproducibility, and explicit reporting of methodological limitations.

## Scope and reported outputs

The Zenodo record reports:

- A master table containing **6,457 parasite proteins**.
- Functional annotation coverage of **54.11% for InterPro**, **29.72% for Gene Ontology**, and **2.85% for KEGG**.
- Recovered and regenerated composite scores for **6,266 proteins (97.04%)**.
- A **52-protein candidate export**, with a nested **40-protein shortlist**.
- Re-annotation of LmjF.35.3020 to the PAF-AH family (InterPro IPR016715) and alpha/beta-hydrolase fold (IPR029058).
- Structural assessment reporting the **Ser266–His390–Asp299 catalytic triad** and the predicted pocket geometry.
- A documented cascade of **1,514 compounds**, followed by a **77-ligand AutoDock Vina v1.2.5** screen.
- Predicted best-pose scores from **−10.390 to −4.604 kcal/mol**, with a median of **−7.18 kcal/mol**.

## Research contribution

Kholoud Tafesh's stated role in this project is **First Author and Work Package Leader**. She independently carried out the computational analyses and manuscript writing. The project was supervised by **Dr. Nourhan Hassan**.

The work involved other researchers, whose authorship/contributor credit remains as recorded in the official Zenodo metadata. The individual analytical contribution described above should not be interpreted as removing or replacing the contributions of the other listed researchers.

## Methodological transparency and limitations

The record explicitly documents the following qualifications:

1. The composite score was recovered as an unweighted sum of five components. Two component labels are misleading, resulting in InterPro annotation being counted twice.
2. The predicted-essentiality component is an upper-quartile ortholog-count threshold, not direct genetic evidence of essentiality.
3. Although rank order is robust to reweighting (reported Spearman rho ≥ 0.979), the leading ten proteins are not stable under the tested alternatives.
4. The exported tiers are curated and are not simply the top proteins in score-ranked order.
5. The target passes the predeclared host-homology rule, but the record notes a conserved catalytic serine in human PLA2G7 that a global sequence-homology filter does not capture.
6. The docking screen provides predicted pose rankings. In the absence of decoy screening and counter-docking, these scores do not establish experimental binding, inhibition, selectivity, or therapeutic efficacy.

The project should therefore be described as computational target prioritization, structural assessment, and auditable docking workflow development—not experimental target validation.

## Citation

Tafesh K, et al. *Transparent target prioritization in Leishmania major and a fully auditable AutoDock Vina workflow for the platelet-activating factor acetylhydrolase LmjF.35.3020 (UniProt E9AFC6).* Zenodo. October 2026. [https://doi.org/10.5281/zenodo.23642605](https://doi.org/10.5281/zenodo.23642605).

## Source and verification note

This summary uses the public record description indexed by the NLM Dataset Catalog and the contribution details supplied by the first author. The Zenodo record page itself was not fully retrievable during this repository update; therefore, the complete deposited file inventory, full contributor metadata, and any supplementary-file contents have not been independently inspected here. The official Zenodo record remains the authoritative source for the complete metadata and deposited files.
