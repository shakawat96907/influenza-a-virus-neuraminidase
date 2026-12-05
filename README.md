# Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025

**Authors:** Md. Shakawat Hossain, Rubaiya Tasnim, Farjana Islam*  
**Affiliation:** Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh  
*\*Corresponding Author: Farjana Islam*

---

## Summary
This repository provides the curated datasets, phylogenetic trees, analysis scripts, tables, and figures supporting the study *"Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025."*

- **Dataset:** 1,449 human A(H1N1)pdm09 neuraminidase coding sequences (750 Asian and 699 year-matched non-Asian controls, 2015–2025).
- **Reference Structure:** PDB ID: 4B7R (canonical N1 numbering, 469 aa).

## Contents
- `scripts/` — Data curation and analysis scripts (`01–22`, `fix_supp_fig1.py`, `run_all.sh`).
- `data_and_trees/` — Curated protein/nucleotide alignments, metadata (`final_clean_meta.csv`), and rooted maximum-likelihood tree (`tree_nuc_clean_rooted.treefile`).
- `main_tables/` — Main Tables 1–5.
- `supplementary_tables/` — Supplementary Tables 1–13.
- `figures/` — Figures 1–13 and Supplementary Figures 1–2.

## Usage
```bash
conda env create -f environment.yml
conda activate na
bash scripts/run_all.sh
```

## Archive & Citation
- **Zenodo Archive:** https://doi.org **Citation:** Hossain, M. S., Tasnim, R., & Islam, F. (2026). *Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025*. Zenodo. https://doi.org