# Molecular Evolution and Antigenic Variation of Influenza A(H1N1) Neuraminidase in Asia, 2015–2025

This archive contains the complete reproducible computational pipeline, curated sequence alignments, rooted maximum-likelihood phylogenies, main tables (Tables 1–5), supplementary datasets (Supplementary Tables 1–13), and publication figures (Figures 1–13 and Supplementary Figures 1–2) supporting the revised manuscript.

## Pipeline Execution Order (`scripts/`)
Master workflow script: `run_all.sh`
1. `01_mafft_and_consensus.sh`
2. `02_numbering_audit_4B7R.py`
3. `03_codon_alignment.py`
4. `04_build_ml_trees.sh`
5. `05_tree_audit_and_rooting.py`
6. `06_clock_and_recombination.py`
7. `07_clean_outliers_and_gard.py`
8. `09_finalize_trees_and_fig1.py`
9. `10_treetime_mugration.py`
10. `11_ancestral_and_fig2.py`
11. `11b_clean_fig2_and_tables56.py`
12. `12_phylogeny_aware_enrichment.py`
13. `12b_fix_fig3.py`
14. `13_shannon_entropy_and_fig4.py`
15. `15_glycosylation_and_fig6.py`
16. `16_selection_and_fig7.py`
17. `17_tetramer_sasa_and_fig8.py`
18. `17b_compile_figure8_abc.py`
19. `18_season_matched_vaccine_fig9.py`
20. `18b_render_fig9_fig10_1000dpi.py`
21. `19_nai_resistance_and_fig11.py`
22. `20_haplotype_cooccurrence_fig12.py`
23. `21_epitope_hotspot_scoring_fig13.py`
24. `22_weight_sensitivity_catalytic_final.py`
25. `14_temporal_rarefaction_and_fig5.py`
26. `15b_clean_fig6_table10.py`
27. `fix_supp_fig1.py`

## Archive Contents
- `scripts/`: Core reproducible pipeline scripts in execution order.
- `data_and_trees/`: Curated protein/codon alignments (N = 1,449) and IQ-TREE rooted phylogenies (`tree_nuc_clean_rooted.treefile`).
- `main_tables/`: Final Main Tables 1–5.
- `supplementary_tables/`: Final Supplementary Tables 1–13.
- `figures/`: Publication figures (Figures 1–13 and Supplementary Figures 1–2).
