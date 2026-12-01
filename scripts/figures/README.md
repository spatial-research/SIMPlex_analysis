# Figure pipeline

Regenerates every single-nucleus and Visium figure panel of the paper from the deposited Zenodo data, together with its Source Data and statistics, in one run.

```bash
bash scripts/fetch_data.sh
Rscript scripts/figures/run_all.R
```

| Step | Module | Panels |
|---|---|---|
| 1 | `01_mouse_brain.R` | Fig. 1d–f; Extended Data Fig. 1 |
| 2 | `02_qc_prostate.R` | Extended Data Figs. 2 and 4 |
| 3 | `03_bc_major.R` | Figs. 1g, 2a–f, 2h; Extended Data Figs. 5–7 |
| 4 | `04_bc_states.R` | Figs. 2j–l, 3; Extended Data Figs. 8–10 |
| 5 | `05_assemble.R` | One Source Data file per figure and a statistics summary |

Outputs:
- `figs/reproduced/<figure>/` — one PDF per panel (final layout was done in Illustrator).
- `data/source_data/panels/` — one CSV per graph panel, with `_n` (what each n counts) and `_stats` (test, sidedness, correction, statistic, CI, exact P) files.
- `data/source_data/Source Data <figure>.zip`, `statistics_summary.csv`, `file_sizes.csv`.

The pipeline starts from the deposited processed objects (QC'd, integrated, annotated and deconvolved). How those objects were produced is documented in the original analysis notebooks, `scripts/analysis/`. Not covered here: flow cytometry, Xenium, histology/microscopy images and schematics.

Run time and memory: the two merged breast cancer objects need about 18 GB and 14 GB of RAM and are loaded one at a time.
