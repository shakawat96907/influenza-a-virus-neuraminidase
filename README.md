# Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025

**Authors:** Md. Shakawat Hossain, Rubaiya Tasnim, Farjana Islam*  
**Affiliation:** Department of Biochemistry and Molecular Biology, Shahjalal University of Science and Technology (SUST), Sylhet-3114, Bangladesh  
*\*Corresponding Author: Farjana Islam*

---

## Overview
This repository contains the reproducible bioinformatics pipeline, curated sequence alignments (*N* = 1,449; 750 Asian and 699 year-matched non-Asian controls, 2015–2025), rooted maximum-likelihood phylogenies, main tables (**Tables 1–5**), supplementary datasets (**Supplementary Tables 1–13**), and publication figures (**Figures 1–13** and **Supplementary Figures 1–2**) supporting the revised manuscript.

---

## Analysis Summary & Aligned Outputs

1. **Dataset Curation, Quality Control & Coordinate Audit** (`scripts/01_mafft_and_consensus.sh`, `scripts/02_numbering_audit_4B7R.py`)  
   - Curated 1,449 human A(H1N1)pdm09 neuraminidase sequences (2015–2025; ≤20 sequences/country/year) and standardized coordinates to canonical N1 numbering (469 aa) mapped 1:1 to **PDB ID: 4B7R** (Chain A, head domain residues 83–469).  
   - **Outputs:** Table 1; Supplementary Tables 1 and 3.

2. **Codon-Aware Phylogenetic Reconstruction & Molecular-Clock Validation** (`scripts/03_codon_alignment.py` – `scripts/09_finalize_trees_and_fig1.py`, `scripts/fix_supp_fig1.py`)  
   - Reconstructed rooted maximum-likelihood trees (`IQ-TREE` v3.1.4; `GTR+F+I+R3` nucleotide and `HIVW+I+R3` amino-acid models; 1,000 UFBoot / SH-aLRT), screened for recombination (`HyPhy GARD`), and validated temporal clock coherence (`TreeTime` v0.12.1).  
   - **Outputs:** Figure 1A–B; Supplementary Figure 1.

3. **Ancestral State Reconstruction & Variant Recurrence (Homoplasy)** (`scripts/10_treetime_mugration.py`, `scripts/11_ancestral_and_fig2.py`, `scripts/11b_clean_fig2_and_tables56.py`)  
   - Quantified parent-to-child branch substitution events and descendant clade expansion across the rooted global phylogeny (`TreeTime ancestral`), separating clade-sweeping polymorphisms from parallel recurrence.  
   - **Outputs:** Figure 2A–C; Table 2; Supplementary Table 2.

4. **Phylogeny-Aware & Year-Stratified Regional Enrichment** (`scripts/12_phylogeny_aware_enrichment.py`, `scripts/12b_render_fig3_1000dpi.py`)  
   - Evaluated regional enrichment (Asian vs. non-Asian) using Fisher's exact tests (BH FDR < 0.05), year-stratified Cochran–Mantel–Haenszel (CMH) tests, protein deduplication (*n* = 718), and clade declustering (*n* = 538).  
   - **Outputs:** Figure 3A–B; Table 3.

5. **Site-Wise Sequence Variability, Shannon Entropy & Threshold Sensitivity** (`scripts/13_shannon_entropy_and_fig4.py`)  
   - Quantified multi-allelic diversity using Shannon entropy (*H*, bits) alongside `1 − consensus frequency` (Spearman's ρ = 0.9991) and verified hotspot stability across lenient, baseline, and stringent cut-offs.  
   - **Outputs:** Figure 4A–C; Supplementary Table 4.

6. **Temporal Diversity Trajectory & Equal-Size Rarefaction** (`scripts/14_temporal_rarefaction_and_fig5.py`)  
   - Assessed temporal evolutionary dynamics across 3-period, 4-period (isolating the 2021–2022 COVID-19 bottleneck), and annual (2015–2025) windows using 1,000-iteration equal-size rarefaction (*n* = 225, 36, and 20).  
   - **Outputs:** Figure 5A–C; Table 4.

7. **Predicted N-Linked Glycosylation Sequon Dynamics** (`scripts/15_glycosylation_sequons_and_fig6.py`, `scripts/15b_clean_fig6_table10.py`)  
   - Tracked canonical `N-X-S/T` (X ≠ P) sequon prevalence across periods, distinguishing seven persistent core sequons (≥80%) from the declining stalk N50 (`NQS → NQN`, driven by S52N) sequon.  
   - **Outputs:** Figure 6A–B; Supplementary Table 5.

8. **Codon-Level Natural Selection Analysis** (`scripts/16_codon_selection_hyphy_fig7.py`)  
   - Evaluated pervasive and episodic selection across all 469 N1 codons using `HyPhy` FEL, MEME, and FUBAR (global mean ω = 0.2684), identifying concordant positive selection at S74, G454, and K469.  
   - **Outputs:** Figure 7A–B; Supplementary Table 6.

9. **Quaternary Homotetramer Solvent Accessibility (SASA/RSA) & 3D Structure** (`scripts/17_tetramer_sasa_and_fig8.py`)  
   - Contrasted isolated monomer (Chain A) vs. intact biological homotetramer (**PDB ID: 4B7R**) solvent accessibility (`Biopython` Shrake–Rupley RSA), identifying 59 interfacial residues (ΔSASA ≥ 10.0 Å²) and mapping exterior variants in `PyMOL`.  
   - **Outputs:** Figure 8A–C; Supplementary Table 7.

10. **Season-Matched WHO Vaccine Virus Divergence (2015–2025)** (`scripts/18_season_matched_vaccine_fig9_fig10.py`, `scripts/18b_render_fig9_fig10_1000dpi.py`)  
    - Replaced the legacy historical reference (QFQ15359.1) with contemporaneous season-matched WHO A(H1N1)pdm09 vaccine virus NA sequences across 2015–2025 and mapped the 16 top divergent head residues (≥15.0%) onto the 4B7R tetramer.  
    - **Outputs:** Figures 9A–B and 10; Supplementary Table 8.

11. **Neuraminidase Inhibitor (NAI) Resistance Screening & Phylogenetic Audit** (`scripts/19_nai_resistance_and_fig11.py`)  
    - Screened all 16 canonical N1 resistance markers, separating detected low-prevalence variants (H275Y [0.966%], S247N [0.552%], I223V [0.552%], Y155H [0.345%]) from 12 absent markers and auditing independent phylogenetic origins.  
    - **Outputs:** Figure 11A–B; Table 5; Supplementary Table 9.

12. **Multi-Variant Haplotype Co-Occurrence & Greedy Set-Cover Modeling** (`scripts/20_haplotype_cooccurrence_fig12.py`)  
    - Quantified pairwise variant linkage (Phi φ and Jaccard) and minimum strain coverage across the 750 Asian isolates, showing mutually exclusive temporal clade blocks and multi-strain vaccine coverage requirements.  
    - **Outputs:** Figure 12A–B; Supplementary Table 10.

13. **Deterministic Antigenic Hotspot Prioritization, Weight Sensitivity & Active-Site Conservation** (`scripts/21_epitope_hotspot_scoring_fig13.py`, `scripts/22_weight_sensitivity_catalytic_final.py`)  
    - Ranked all 469 positions via a reproducible 10-point composite score integrating experimentally resolved PDB mAb footprints (PDB 4QNP, 6Q23, 6N6B, 6PZW, 7U4E, 8G3O) and IEDB records, tetramer RSA, WHO vaccine divergence, Shannon entropy, and selection, validated against equal weighting (ρ = 0.9346) alongside catalytic triad conservation (99.03%–100.00%).  
    - **Outputs:** Figure 13A–B; Supplementary Figure 2; Supplementary Tables 11, 12, and 13.

---

## Repository Structure
- `scripts/` — Reproducible analysis scripts (`01–22`, `fix_supp_fig1.py`, `run_all.sh`).
- `data_and_trees/` — Curated protein/nucleotide alignments, metadata (`final_clean_meta.csv`), and rooted ML phylogeny (`tree_nuc_clean_rooted.treefile`).
- `main_tables/` — Final Main Tables 1–5.
- `supplementary_tables/` — Final Supplementary Tables 1–13.
- `figures/` — High-resolution Figures 1–13 and Supplementary Figures 1–2.

## Usage
```bash
conda env create -f environment.yml
conda activate na
bash scripts/run_all.sh
```

## Permanent Archive & Citation
- **Zenodo DOI:** https://doi.org
- **Citation:** Hossain, M. S., Tasnim, R., & Islam, F. (2026). *Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025*. Zenodo. https://doi.org
