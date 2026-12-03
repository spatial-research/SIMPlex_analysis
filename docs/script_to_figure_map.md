# Script → Figure map

Mapping of analysis notebook outputs to the published figures. Run notebooks in the order listed in the [README](../README.md#5-run-the-pipeline). All script paths are relative to `scripts/jupyter/`. Panel labels follow the published figures; the last section maps them to the numbering of the submitted manuscript, which the analysis file names still use.

Source Data: tabs of `data/source_data/Source Data <figure>.xlsx`, written by `scripts/extra/` (see the [README](../README.md#source-data)).

## Figure 1 — SIMPlex and mapping of the BC tumor microenvironment

| Panel | Content | Script | Source Data |
|-------|---------|--------|-------------|
| 1a | Workflow schematic | — (illustration) | — |
| 1b | Datasets and profiling platforms | — (illustration) | — |
| 1c | Integrated UMAP of all SIMPlex BC nuclei (8 patients), major cell types | `breast_cancer/analysis_majorLevel.ipynb` (Harmony, `theta = 0`) | — |
| 1d | Population composition: histopathology, sc/snRNA labels, deconvolution | `breast_cancer/analysis_majorLevel.ipynb` | ✓ |
| 1e | Spatial deconvolution proportions, major cell types | `breast_cancer/analysis_majorLevel.ipynb` | — (maps) |
| 1f | CTA cell counts per compartment + whole-tissue compartment composition (CTA vs SIMPlex vs BC atlas) | `breast_cancer/analysis_majorLevel.ipynb` (reads `data/other/CTA/`) | ✓ |
| 1g | Deconvolution vs UCell marker-module correlation heatmap | `breast_cancer/analysis_majorLevel.ipynb` | ✓ |
| 1h | T cell and endothelial correlation coefficients per section (Wilcoxon) | `breast_cancer/analysis_majorLevel.ipynb` | ✓ |
| 1i | Visium HD 16 µm dominant cell types vs consecutive Xenium | `breast_cancer/analysis_majorLevel.ipynb` | — (maps) |
| 1j | Gene imputation of EPCAM and COL1A1 on Visium HD (8 µm) | `breast_cancer/spaGE.ipynb` | — (maps) |

## Figure 2 — High-granularity cell states and patient-specific niches

| Panel | Content | Script | Source Data |
|-------|---------|--------|-------------|
| 2a | Epithelial subclustering | `breast_cancer/analysis_cellStateLevel.ipynb` | — (UMAP) |
| 2b | Fibroblast (CAF) subclustering | `breast_cancer/analysis_cellStateLevel.ipynb` | — (UMAP) |
| 2c | Immune subclustering | `breast_cancer/analysis_cellStateLevel.ipynb` | — (UMAP) |
| 2d | Spatial mapping of SIMPlex cell states (one per section) | `breast_cancer/analysis_cellStateLevel.ipynb` | — (maps) |
| 2e | Niche network (Louvain on SCC > 0.15) | `breast_cancer/analysis_cellStateLevel.ipynb` | ✓ |
| 2f | Niche maps + histopathology | `breast_cancer/analysis_cellStateLevel.ipynb` | — (maps) |
| 2g | Cell-state composition across DCIS and invasive borders | `breast_cancer/analysis_cellStateLevel.ipynb` | ✓ |
| 2h | Spatially informed ligand–receptor circos | `breast_cancer/analysis_cellStateLevel.ipynb` | ✓ |
| 2i | Visium and Xenium validation of the iCAF C3/CXCL12 axis | `breast_cancer/analysis_cellStateLevel.ipynb` | — (maps) |

## Extended Data Figure 1 — SIMPlex workflow and mouse brain validation

| Panel | Content | Script | Source Data |
|-------|---------|--------|-------------|
| 1a | Workflow schematic | — (illustration) | — |
| 1b | DAPI⁺ nuclei after sorting (mouse brain) | — (microscopy) | — |
| 1c | nFeature / nCount per nucleus (MB SIMPlex vs MFB 10x) | `mouse_brain/sn_analysis.ipynb` (`VlnPlot()`) | ✓ |
| 1d | Gene–gene scatter, log10 UMI and detection rate | `mouse_brain/sn_analysis.ipynb` (`ggpubr::stat_cor()`) | ✓ |
| 1e | Matched Visium QC (MB 1.1, MB 1.2) | `mouse_brain/qc_metrics.ipynb` | ✓ |
| 1f | Flow cytometry profile | — (FACS) | — |
| 1g | Countess nuclei count | — (instrument output) | — |
| 1h | Mouse brain snRNA UMAP + deconvolution of the matched section | `mouse_brain/sn_analysis.ipynb` + `mouse_brain/spatial_analysis.ipynb` (semla `RunNNLS()`) | — (UMAP, maps) |
| 1i | Major cell types: UMAP, marker dot plot, deconvolution | `mouse_brain/sn_analysis.ipynb` + `mouse_brain/spatial_analysis.ipynb` | ✓ (dot plot) |
| 1j | Fine-grained cell types: dot plot, deconvolution | same | ✓ (dot plot) |
| 1k | Allen cortex layers: UMAP, laminar deconvolution, dot plot | same | ✓ (dot plot) |

## Extended Data Figures 2–10

| EDF | Content | Script |
|-----|---------|--------|
| 2 | BC nuclei and transcriptomic QC (FF + FFPE; cross-cohort, 2h). 2a–c, f, g are flow cytometry and nuclei counting | `qc_doubletRemoval.ipynb` · `technical/metrics_comparison.ipynb` (2h) |
| 3 | Nuclei integrity across FFPE section thicknesses (FANS + confocal). 3c is drawn from its Source Data | — (FlowJo; data `data/other/FANS/`; Source Data `scripts/extra/source_data_fans.R`); 3c: `scripts/extra/plot_fans_edf3c.R` → `figs/FANS/EDF3c.pdf` |
| 4 | Prostate Visium HD SIMPlex profiling | `qc_doubletRemoval.ipynb` + `prostate_cancer/integrative_prostate.ipynb` |
| 5 | Cross-patient BC integration; marker dot plot; major-lineage spatial maps | `breast_cancer/analysis_majorLevel.ipynb` |
| 6 | Histopathology / CTA vs deconvolution. 6b: cell-type proportions within histopathology labels | `breast_cancer/analysis_majorLevel.ipynb` |
| 7 | UCell marker modules vs deconvolution; patient 5 Xenium + Visium HD maps. 7g: major cell types across HD bin sizes (48 → 2 µm) | `breast_cancer/analysis_majorLevel.ipynb` |
| 8 | Fine-grained state annotation; 8c cluster stability (Jaccard subsampling) | `breast_cancer/analysis_cellStateLevel.ipynb` · `breast_cancer/extra_exploration.ipynb` (8c) → `figs/review/cluster_stability/` |
| 9 | Fine-grained co-localization (9a,b); 9c patient 4 co-localization heatmap; 9d Spearman threshold sensitivity (ARI vs *r* = 0.15); 9e–g patient 4 histopathology, mCAF maps, SIMPlex vs atlas | `breast_cancer/analysis_cellStateLevel.ipynb` · `breast_cancer/extra_exploration.ipynb` (9d) → `figs/review/correlation_threshold_sensitivity/` |
| 10 | Patient 4 DEG volcanoes, ligand–receptor analysis, Xenium validation; 10g key cell-state maps; 10h iCAF volcano + maps | `breast_cancer/analysis_cellStateLevel.ipynb` |

## Additional analyses

| Script | Outputs | Purpose |
|--------|---------|---------|
| `breast_cancer/annotation_majorLevel.ipynb` | `figs/breast_cancer/annotation/` | Per-sample nuclei annotation (optional; not in a numbered figure) |
| `technical/metrics_comparison.ipynb` | `figs/technical/metrics_comparison/` | Cross-cohort snRNA QC (Extended Data Fig. 2h) |
| `breast_cancer/extra_exploration.ipynb` | `figs/review/` (other subfolders) | Reviewer-response robustness: LR sanity check, CAF/mast/neutrophil validation, snRNA vs scRNA deconvolution |
| `breast_cancer/spaGE.ipynb` | `figs/spaGE/` | Visium HD SpaGE imputation across SIMPlex and BC atlas references (Fig. 1j) |

## Intermediate file flow

Notebooks share intermediate `.rds` files under `data/single_nuclei/r_objects/` and `data/spatial/r_objects/`:

```
qc_doubletRemoval.ipynb
  → single_nuclei/r_objects/breast_cancer/per_sample/<patient>/<sample>_noDoublets.rds

annotation_majorLevel.ipynb
  → single_nuclei/r_objects/breast_cancer/per_sample/<sample>/<sample>_seuratAnnotation.rds

analysis_majorLevel.ipynb
  → single_nuclei/r_objects/breast_cancer/cross_patient/SIMPlex_breast_allSamples.rds
  → spatial/r_objects/breast_cancer/55um/<sample>/<sample>_3decon.rds
  → spatial/r_objects/breast_cancer/cross_patient/VISIUM_breast_allSamples.rds

analysis_cellStateLevel.ipynb
  → single_nuclei/r_objects/breast_cancer/cross_patient/integrated_all_subpopulations.rds
  → spatial/r_objects/breast_cancer/cross_patient/merged_visium_deconSubpopulations_simplex.rds
  → single_nuclei/r_objects/breast_cancer/cross_patient/caf_subpop_analysis.rds
  → resources/pat4_celltalker_interactions.csv

technical/metrics_comparison.ipynb
  → figs/technical/metrics_comparison/qc_cohort_comparison.pdf
  → figs/technical/metrics_comparison/qc_cohort_summary.csv
  → resources/sample_metadata_metrics.csv (specimen-level metrics table)

extra_exploration.ipynb
  → figs/review/cluster_stability/ (Extended Data Fig. 8c)
  → figs/review/correlation_threshold_sensitivity/ (Extended Data Fig. 9d)
```

Cross-patient files are part of the Zenodo deposit and can be used without re-running upstream steps. `extra_exploration.ipynb` and `spaGE.ipynb` start from deposited objects.

## Submitted → published numbering

Notebook comments, figure output names and the Source Data CSV names in `data/source_data/panels/` use the numbering of the submitted manuscript. `resources/source_data_panel_map.csv` maps the Source Data labels.

| Submitted | Published |
|-----------|-----------|
| Fig. 1a, b | Fig. 1a, b |
| Fig. 1c, d, e | Extended Data Fig. 1b, c, d |
| Fig. 1f | Extended Data Fig. 1h |
| Fig. 1g | Fig. 1c |
| Fig. 2a, b | Fig. 1d, e |
| Fig. 2c | Extended Data Fig. 6b |
| Fig. 2d–g | Fig. 1f–i |
| Fig. 2h | Extended Data Fig. 7g |
| Fig. 2i | Fig. 1j |
| Fig. 2j–l | Fig. 2a–c |
| Fig. 3a | Fig. 2d |
| Fig. 3b | Extended Data Fig. 9c |
| Fig. 3c–e | Fig. 2e–g |
| Fig. 3f, g | Extended Data Fig. 10g, h |
| Fig. 3h, i | Fig. 2h, i |
| Extended Data Fig. 1a | Extended Data Fig. 1a |
| Extended Data Fig. 1b–d | Extended Data Fig. 1e–g |
| Extended Data Fig. 1e–g | Extended Data Fig. 1i–k |
| Extended Data Fig. 6a | Extended Data Fig. 6a |
| Extended Data Fig. 6b–d | Extended Data Fig. 6c–e |
| Extended Data Fig. 9a, b | Extended Data Fig. 9a, b |
| Extended Data Fig. 9c–f | Extended Data Fig. 9d–g |
| Extended Data Fig. 2–5, 7, 8, 10 | unchanged |

## Manuscript crosswalk

For the figure output file behind each panel (including Illustrator layout caveats), see [`manuscript_figure_map.md`](manuscript_figure_map.md).
