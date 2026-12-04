# Manuscript ↔ repository figure map

Cross-reference between the published figure panels and the script outputs under `figs/`. Panel labels follow the published figures; [`script_to_figure_map.md`](script_to_figure_map.md#submitted--published-numbering) maps them to the submitted numbering used in file names.

**Important:** the published panels were assembled and styled in Adobe Illustrator. Expect the same analysis and a similar layout, not pixel-identical matches to the raw script PDFs/JPGs: colours, panel order, cropping and multi-panel composites often differ from the `ggsave()` output. The plotted values themselves are in the Source Data (`data/source_data/Source Data <figure>.xlsx`, one tab per panel).

Paths below are relative to `figs/breast_cancer/` unless stated otherwise.

---

## Figure 1

| Panel | Content | Closest script output |
|-------|---------|----------------------|
| **a, b** | Workflow schematic; datasets and platforms | Illustration (not in repo) |
| **c** | Integrated UMAP of SIMPlex BC nuclei, major cell types | `analysis_majorLevel/` |
| **d** | Population composition: histopathology vs BC atlas vs SIMPlex snRNA vs deconvolution | `analysis_majorLevel/final_plots/data_prop_comparison.pdf` |
| **e** | Spatial deconvolution proportion maps | `analysis_majorLevel/map/simplex_major_map.jpg` (+ garvan, patspec, control) |
| **f** | CTA compartment cell counts + whole-tissue compartment composition (CTA vs SIMPlex vs BC atlas) | `analysis_majorLevel/map_autoAnnotation/` · `analysis_majorLevel/autoAnnotation/compartment_composition_CTA_vs_snRNA.pdf` (uses `data/other/CTA/`) |
| **g** | Deconvolution vs UCell marker-module heatmap | `analysis_majorLevel/correlation_marker_modules/UCell_*` |
| **h** | T cell / endothelial correlation comparisons (Wilcoxon) | `analysis_majorLevel/correlation_celltypes/` |
| **i** | Visium HD (16 µm) vs consecutive Xenium | `analysis_majorLevel/HD_decon_comparison/` |
| **j** | Gene imputation of EPCAM and COL1A1 (Visium HD, 8 µm) | `figs/spaGE/spatial_maps_measured_vs_imputed.pdf` |

## Figure 2

| Panel | Content | Closest script output |
|-------|---------|----------------------|
| **a** | Epithelial subcluster UMAP | `analysis_cellStateLevel/subtype_annotation/Epithelial/renamed_umap_post_integration_clusters.pdf` |
| **b** | CAF subcluster UMAP | `analysis_cellStateLevel/subtype_annotation/CAFs/renamed_umap_post_integration_clusters.pdf` |
| **c** | Immune subcluster UMAP | `analysis_cellStateLevel/subtype_annotation/Immune/renamed_umap_post_integration_clusters.pdf` |
| **d** | Spatial maps of cell states | `analysis_cellStateLevel/final_subpopulations/map_decon/` |
| **e** | Niche network graph | `analysis_cellStateLevel/final_subpopulations/niche_analysis/networkFinal_subtype_*.pdf` |
| **f** | Niche + histopathology maps | `analysis_cellStateLevel/final_subpopulations/niche_analysis/map_individual/` |
| **g** | Composition across DCIS/invasive borders | `analysis_cellStateLevel/pat4_invasive_dcis_composition/` |
| **h** | Ligand–receptor circos | `analysis_cellStateLevel/ligand_receptor/pat4_celltalker_circos_cor0.15_2interactions.pdf` |
| **i** | Visium + Xenium validation (iCAF axis) | `analysis_cellStateLevel/fdc/`, `analysis_cellStateLevel/fdc_frc_analysis/` + Xenium data |

## Extended Data Figure 1

| Panel | Content | Closest script output |
|-------|---------|----------------------|
| **a** | Workflow schematic | Illustration (not in repo) |
| **b** | DAPI⁺ nuclei (microscopy) | Experimental image |
| **c, d** | nFeature/nCount violins; gene–gene scatter (MB vs MFB) | `mouse_brain/sn_analysis.ipynb` (knitted HTML; `figs/mouse_brain/`) |
| **e** | Matched Visium QC | `mouse_brain/qc_metrics.ipynb` (knitted HTML) |
| **f, g** | Flow cytometry profile; Countess count | Experimental images |
| **h** | snRNA UMAP + deconvolution of the matched section (incl. ependymal and choroid epithelial maps) | `mouse_brain/sn_analysis.ipynb` + `spatial_analysis.ipynb` |
| **i, j** | Fine-grained and cortex-layer annotation; dot plots; deconvolution | same |

## Extended Data Figures 2–10

| EDF | Content | `figs/` folder |
|-----|---------|----------------|
| **2** | BC snRNA QC (FFPE + FF; cross-cohort comparison) | `breast_cancer/qc_doubletRemoval/` · `technical/metrics_comparison/` |
| **3** | Nuclei integrity across FFPE section thicknesses (FANS + confocal) | `figs/FANS/` (FlowJo; data in `data/other/FANS/`); **3c** `figs/FANS/EDF3c.pdf` (`scripts/extra/plot_fans_edf3c.R`) |
| **4** | Prostate Visium HD SIMPlex profiling | `prostate_cancer/` |
| **5** | Cross-patient BC integration, marker dot plot, major-lineage spatial maps | `breast_cancer/analysis_majorLevel/` |
| **6** | Histopathology / CTA vs deconvolution; **6b** cell-type proportions within histopathology labels (`analysis_majorLevel/map_pathAnnotation/heatmap_histopath_decon.pdf`) | `breast_cancer/analysis_majorLevel/` |
| **7** | UCell marker modules vs deconvolution; patient 5 Xenium + HD maps; **7g** major cell types across HD bin sizes (`analysis_majorLevel/HD_decon_comparison/`) | `breast_cancer/analysis_majorLevel/` |
| **8** | Fine-grained state annotation; **8c** cluster stability (`figs/review/cluster_stability/subpopulation_jaccard_stability.pdf`) | `breast_cancer/analysis_cellStateLevel/` |
| **9** | Fine-grained co-localization; **9c** patient 4 co-localization heatmap (`analysis_cellStateLevel/final_subpopulations/correlation/correlation_finalSubpopulations.pdf`); **9d** threshold sensitivity (`figs/review/correlation_threshold_sensitivity/correlation_threshold_sensitivity.pdf`) | `breast_cancer/analysis_cellStateLevel/` |
| **10** | Patient 4 DEG volcanoes, ligand–receptor analysis, Xenium validation; **10g,h** key cell-state maps and iCAF volcano (`analysis_cellStateLevel/deg_interesting_celltypes/`, `final_subpopulations/map_decon/`) | `breast_cancer/analysis_cellStateLevel/` |

Per-sample nuclei annotation (`annotation_majorLevel.ipynb` → `figs/breast_cancer/annotation/`) is available but not part of a numbered figure.

---

## `figs/` folders

| Folder | Published figures | Status |
|--------|-------------------|--------|
| `breast_cancer/analysis_majorLevel/` | Fig. 1c–i, Extended Data Fig. 5–7 | In the Zenodo deposit, or regenerate from the notebook |
| `breast_cancer/analysis_cellStateLevel/` | Fig. 2, Extended Data Fig. 8–10 | In the Zenodo deposit, or regenerate from the notebook |
| `breast_cancer/qc_doubletRemoval/` | Extended Data Fig. 2 | Complete |
| `breast_cancer/annotation/` | — (optional per-sample QC) | Regenerate from the notebook |
| `prostate_cancer/` | Extended Data Fig. 4 | Complete |
| `mouse_brain/` | Extended Data Fig. 1 | From notebook runs (mostly knitted HTML) |
| `technical/` | Extended Data Fig. 2h (cross-cohort QC) | From `metrics_comparison.ipynb` + `qc_doubletRemoval.ipynb` |
| `review/cluster_stability/` | Extended Data Fig. 8c | From `extra_exploration.ipynb` |
| `review/correlation_threshold_sensitivity/` | Extended Data Fig. 9d | From `extra_exploration.ipynb` |
| `review/` (other) | — (reviewer-response robustness checks) | From `extra_exploration.ipynb` |
| `spaGE/` | Fig. 1j | From `spaGE.ipynb` |
| `FANS/` | Extended Data Fig. 3 | FlowJo exports; `EDF3c.pdf` from `scripts/extra/plot_fans_edf3c.R` |
