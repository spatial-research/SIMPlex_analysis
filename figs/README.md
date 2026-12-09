# `figs/` — Generated figures

Script outputs from the SIMPlex pipeline. Figure files (PDF, PNG, HTML, …) are gitignored; **directory structure** and this README are tracked.

## Get the figures

**Zenodo:** [DOI 10.5281/zenodo.25015898](https://doi.org/10.5281/zenodo.25015898)

Run `bash scripts/fetch_data.sh figs.tar` from the repo root (or download `figs.tar` from the record and extract it in the repo root), or regenerate by running notebooks ([pipeline order](../README.md#5-run-the-pipeline)).

## Layout

Folders mirror `FIGS_ROOT` in [`config.R`](../config.R) and map to notebooks under `scripts/jupyter/`:

```
figs/
├── breast_cancer/
│   ├── qc_doubletRemoval/           ← qc_doubletRemoval.ipynb
│   ├── analysis_majorLevel/         ← breast_cancer/analysis_majorLevel.ipynb
│   ├── analysis_cellStateLevel/     ← breast_cancer/analysis_cellStateLevel.ipynb
│   ├── annotation/                  ← breast_cancer/annotation_majorLevel.ipynb
│   └── suppl/                       ← analysis_majorLevel.ipynb (supplementary QC panels)
├── prostate_cancer/                 ← prostate_cancer/integrative_prostate.ipynb
├── mouse_brain/                     ← mouse_brain/*.ipynb
├── technical/
│   ├── qc_doubletRemoval/           ← qc_doubletRemoval.ipynb (technical experiments)
│   └── metrics_comparison/          ← technical/metrics_comparison.ipynb
├── review/                          ← breast_cancer/extra_exploration.ipynb (+ reviewer-response figures)
│   ├── LR_sanity_check/
│   ├── CAF_validation/
│   ├── caf_vs_histopath/            ← Reviewer Figure C1 (CTA/histopath vs SIMPlex/BC atlas)
│   ├── correlation_threshold_sensitivity/
│   ├── cluster_stability/
│   └── sn_vs_sc_deconv/
├── spaGE/                           ← breast_cancer/spaGE.ipynb
└── FANS/                            ← EDF 3: FlowJo figures; EDF3c.pdf from scripts/extra/plot_fans_edf3c.R
```

`annotation_majorLevel.ipynb` writes under `breast_cancer/annotation/<sample>/` (e.g. `patient9_55um/`). That tree is optional in the Zenodo deposit; regenerate locally if needed (not panelized in current extended data figures).

## Manuscript mapping

| Folder | Figures |
|--------|---------|
| `breast_cancer/qc_doubletRemoval/` | Extended Data Fig. 2 |
| `technical/metrics_comparison/` | Supports Extended Data Fig. 2 (cross-cohort QC) |
| `prostate_cancer/` | Extended Data Fig. 4 |
| `breast_cancer/analysis_majorLevel/` | Fig. 1c–i · Extended Data Fig. 5–7 |
| `breast_cancer/analysis_cellStateLevel/` | Fig. 2 · Extended Data Fig. 8–10 |
| `review/cluster_stability/` | Extended Data Fig. 8c |
| `review/correlation_threshold_sensitivity/` | Extended Data Fig. 9d |
| `mouse_brain/` | Extended Data Fig. 1 |
| `spaGE/` | Fig. 1j |

Extended Data Fig. 3 (nuclei integrity across section thicknesses) is experimental flow cytometry and microscopy, made in FlowJo; the figure files are in `FANS/` and the data in `data/other/FANS/`. Panel c (`FANS/EDF3c.pdf`) is drawn from its Source Data by `scripts/extra/plot_fans_edf3c.R`.

**Additional outputs** (technical benchmarks and reviewer-response analyses):

| Folder | Script |
|--------|--------|
| `technical/metrics_comparison/` | `technical/metrics_comparison.ipynb` |
| `technical/qc_doubletRemoval/` | `qc_doubletRemoval.ipynb` (SIMPlex Rev001 controls) |
| `review/` (other subfolders) | `breast_cancer/extra_exploration.ipynb` |
| `spaGE/` | `breast_cancer/spaGE.ipynb` |
| `breast_cancer/annotation/` | `breast_cancer/annotation_majorLevel.ipynb` (optional) |

Panel-level crosswalk: [`docs/manuscript_figure_map.md`](../docs/manuscript_figure_map.md). Per-script notes: [`docs/script_to_figure_map.md`](../docs/script_to_figure_map.md).

## Deposit status

| Folder | Status |
|--------|--------|
| `breast_cancer/analysis_majorLevel/` | In Zenodo deposit (`figs.tar`) / regenerate from notebook |
| `breast_cancer/analysis_cellStateLevel/` | In Zenodo deposit (`figs.tar`) / regenerate from notebook |
| `breast_cancer/qc_doubletRemoval/` | In Zenodo deposit (`figs.tar`) / regenerate from notebook |
| `breast_cancer/annotation/` | Optional — regenerate if needed |
| `prostate_cancer/` | In Zenodo deposit (`figs.tar`) or from notebook run |
| `mouse_brain/` | From notebook run (mostly knitted HTML) |
| `technical/` | From notebook run |
| `review/` | From notebook run (reviewer-response analyses) |
| `spaGE/` | From notebook run |

Published figures were composited in Illustrator; script PDFs are source material, not pixel-identical finals.
