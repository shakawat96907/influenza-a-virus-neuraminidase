# Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025

[![DOI](https://zenodo.org)](https://doi.org)
[![License: MIT](https://shields.io)](https://opensource.org)

## Authors & Affiliation

**Md. Shakawat Hossain**¹, **Rubaiya Tasnim**¹, and **Farjana Islam**¹\*

¹ *Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh*  
\* **Corresponding Author:** Farjana Islam

---

## Overview

This repository provides the complete, reproducible bioinformatics pipeline, curated sequence alignments, rooted maximum-likelihood phylogenies, main and supplementary datasets, and high-resolution publication figures supporting the study **"Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025."**

### Key Dataset & Analytical Highlights
- **Global Curated Dataset:** *N* = 1,449 complete human influenza A(H1N1)pdm09 neuraminidase (NA) coding sequences collected between 2015 and 2025.
- **Balanced Regional Cohorts:** *n* = 750 Asian sequences paired with *n* = 699 year-matched non-Asian control sequences across 24 countries (North America, Europe, Africa, Oceania, and South America).
- **Standardized Coordinate System:** Canonical N1 numbering (469 amino acids) mapped 1:1 to the biological homotetramer crystal structure of human A(H1N1)pdm09 NA (**PDB ID: 4B7R**, Chain A, head domain residues 83–469).
- **Reproducible Prioritization:** Integrates codon-aware phylogenetics (`IQ-TREE` v3.1.4), molecular-clock and ancestral state reconstruction (`TreeTime` v0.12.1), phylogeny-aware regional enrichment, Shannon entropy, equal-size rarefaction, predicted N-linked glycosylation sequon tracking, site-wise natural selection (`HyPhy` FEL, MEME, FUBAR), quaternary homotetramer solvent accessibility (`Biopython` Shrake–Rupley RSA), season-matched WHO vaccine divergence (2015–2025), NAI resistance screening, multi-strain haplotype set-cover modeling, and deterministic 10-point antigenic hotspot scoring.

---

## Repository Structure

```text
influenza-a-virus-neuraminidase/
├── scripts/               # Reproducible analysis pipeline (01–22, fix_supp_fig1.py, run_all.sh)
├── data_and_trees/        # Curated protein/codon alignments (N = 1,449), metadata, & rooted ML tree
├── main_tables/           # Final Main Tables 1–5
├── supplementary_tables/  # Final Supplementary Tables 1–13
├── figures/               # High-resolution publication figures (Figures 1–13 & Supplementary Figures 1–2)
├── 4b7r.pdb1              # Reference biological homotetramer structure (PDB ID: 4B7R)
├── environment.yml        # Conda environment specification
├── CITATION.cff           # Machine-readable citation metadata
└── README.md              # Project documentation
```

---

## Reproducibility & Pipeline Execution (`scripts/`)

1. **Create and activate the Conda environment:**
   ```bash
   conda env create -f environment.yml
   conda activate na
   ```
2. **Execute the master workflow:**
   ```bash
   bash scripts/run_all.sh
   ```

---

## Data & Code Availability

- **GitHub Repository:** [https://github.com](https://github.com)
- **Permanent Zenodo Archive:** [https://doi.org](https://doi.org)

---

## Citation

If you use this code, curated alignments, or processed datasets in your research, please cite:

> Hossain, M. S., Tasnim, R., & Islam, F. (2026). *Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025*. Zenodo. https://doi.org
