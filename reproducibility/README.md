## MISTy structural CCI benchmarks

The HGSC and human tonsil comparisons use one-hot cell-type indicators as MISTy targets and a spatial paraview with `l=200`. These fits must use `bypass.intra = TRUE`: otherwise a target's cell identity can be recovered from the remaining intraview indicators, altering the meta-model weighting of paraview importances. The expression-based exploratory fit in the HGSC script is a different analysis and retains its original configuration.

The corrected benchmark comprises all 27 untreated adnexal HGSC samples and the tonsil sample. It was rerun with R 4.4.3, `mistyR` 1.14.0 and `ranger` 0.18.0, seed 42, 10 folds, 100 trees, impurity importance, one thread per forest, and fitted-model caching disabled. Keep the original inputs, cell-type labels, feature order, coordinates, and paraview distance when comparing configurations. R factor ordering can vary across platforms, so the bypass setting alone does not guarantee bitwise-identical replay across operating systems.

To refresh a local data bundle:

1. Adjust the existing machine-specific input/output paths in the two `cmp/cci_misty.R` scripts. Run each complete one-hot benchmark into fresh raw-result directories with `bypass.intra = TRUE`, `seed = 42`, and `cached = FALSE`. Collect results from those corrected fits only. Before export, check that the intraview coefficient is zero and its P-value is one for every target.
2. Replace all 27 HGSC exports in `data/Ex1_hgsc/cmp/misty/`, retaining the names `misty_cci_hgsc_<sample>.csv` and the existing CSV schema. `Ex1_hgsc/run.py` reads these paths unchanged. For tonsil, retain the export name `misty_cci_tonsil_200.csv`; the corresponding data-bundle location is `data/Ex5_slide_tags_human_tonsil/cmp/misty/`.
3. Recompute downstream correlations and plots from the corrected exports, including Fig. S1f,g and Fig. S16d,e. Preserve the original evaluation definitions: HGSC uses the median of eligible per-sample correlations after pairwise positive-score filtering, while tonsil compares directed flattened matrices. HGSC eligibility can change with the corrected scores; report the eligible sample counts. Recompute the curated GCB partner ranks as well, even when their mean rank is unchanged.

Updating these scripts does not replace previously downloaded data. The raw fits, CSV exports, and generated figures remain outside Git under the existing data/output exclusions. Any distributed data bundle must be updated separately; historical CSVs should not be described as corrected merely because the fitting code has changed. Fitting correction changes some MISTy agreement values and individual partner ranks; cross-method correlation measures agreement, not accuracy against ground truth.

## Catalog

| Study (directory) | Figure | Description | Tutorial (if available) | Code |
|---|---|---|---|---|
| Ex1_hgsc | Fig 3 | Main results | Ex1_hgsc.ipynb | train.py, run.py |
| Ex1_hgsc | Fig S1 | Additional results |  | run.py |
| Ex1_hgsc | Fig S8 | Spatial domains |  | run.py |
| Ex1_hgsc | Fig S9 | Fine spatial domains |  | fine_domains.ipynb |
| Ex1_hgsc | Fig S10 | CellChat inference |  | cmp/cci_cellchat.R |
| Ex1_hgsc | Fig S15 | Perturbation |  | perturbation_emt.ipynb, perturbation_inflam... |
| Ex1_hgsc |   | Comparisons |  | cmp/ |
| Ex2_mouse_brain | Fig 4 | Main results | Ex2_mouse_brain_interpretation.ipynb | run.py |
| Ex2_mouse_brain | Fig 5 | Spatial perturbation | Ex2_mouse_brain_spatial_perturbation.ipynb | run.py |
| Ex2_mouse_brain | Fig S2 | Additional results |  | clustering.py |
| Ex2_mouse_brain | Fig S3 | Spatial domains |  | segmentation.py |
| Ex2_mouse_brain | Fig S4 | Oligodendrocytes |  | run.py |
| Ex2_mouse_brain | Fig S6 | Number of heads |  | determine_h.ipynb |
| Ex2_mouse_brain | Fig S7 | Ligand-receptor |  | run.py |
| Ex2_mouse_brain | Fig S13 | Distance analysis |  | distance_analysis.ipynb |
| Ex2_mouse_brain | Fig S20 | Robustness to number of neighbors |  | ablation.ipynb |
| Ex2_mouse_brain |   | Comparisons |  | cmp/ |
| Ex4_pertrub_fish | Fig 5 | Spatial perturbation |  | run_steamboat.py, run_celcomen.py |
| Ex4_pertrub_fish | Fig S14 | Robustness to mislabeling |  | check_robustness.py |
| Ex3_crc | Fig 6 | Main results | Ex3_crc.ipynb | train.py, run.py |
| Ex3_crc | Fig S5 | Additional results |  | run.py |
| Ex3_crc | Fig S11 | Comparison with PCA and NMF |  | run.py |
| Ex5_slide_tags_human_tonsil | Fig S16 | Main results | Ex5_slidetags_human_tonsil.ipynb | main_results.ipynb, proxy_eval.ipynb |
| Ex5_slide_tags_human_tonsil | Fig S17 | Fine spatial domains |  | fine_domains.ipynb |
| Ex5_slide_tags_human_tonsil | Fig S6 | Number of heads | Ex5_slidetags_human_tonsil_select_h.ipynb | select_h.ipynb |
| Ex5_slide_tags_human_tonsil | Fig S7 | Ligand-receptor |  | main_results.ipynb |
| Ex5_slide_tags_human_tonsil | Fig S10 | CellChat inference |  | cmp/slidetags_cellchat.R, main_results.ipynb |
| Ex5_slide_tags_human_tonsil | Fig S13 | Distance analysis |  | distance_analysis.ipynb |
| Ex5_slide_tags_human_tonsil | Fig S18 | Context dependent tissue regions |  | context_dependence.ipynb |
| Ex5_slide_tags_human_tonsil |   | Comparisons |  | cmp/ |
| Ex6_visium_breast_cancer | Fig S19 | Main results |  | run.ipynb |
| Misc | Fig S12 | Contribution scores |  | contributions_score.ipynb |
| Misc | Fig S21  | Contribution scores additional analysis |  | contribution_scores_additional_analysis.ipynb |
