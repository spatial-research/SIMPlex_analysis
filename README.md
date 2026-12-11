# SIMPlex Analysis

> **Highly resolved tumor architecture via matched spatial and nucleus transcriptomics from a single tissue section**
> Machado MT, He M, Alonso Galicia L, *et al.*
> Corresponding author: Joakim Lundeberg (KTH Royal Institute of Technology / SciLifeLab)

SIMPlex (**S**ingle-section **I**ntegrated **M**ulti-layer **P**rofiling) generates paired Visium spatial transcriptomics and Chromium snRNA-seq from the **same tissue section**. This repository holds the analysis code and small metadata files needed to reproduce the paper figures from the deposited data ([Zenodo DOI 10.5281/zenodo.25015898](https://doi.org/10.5281/zenodo.25015898)).

---



## Quick start

1. **Clone** this repository.
2. **Install** the analysis environment: `bash environment/setup.sh` (see [Setup](#setup)).
3. **Download** the deposited data into place: `bash scripts/fetch_data.sh` (see `[data/README.md](data/README.md)`).
4. **Run** notebooks cell-by-cell in Jupyter (kernel **R (simplex renv)**) or VS Code with the R extension.

> **Note:** The git checkout tracks directory structure and README files only. Heavy data and figure files are gitignored. The Zenodo deposit is the canonical source for a complete copy.

---



## Repository layout

```
SIMPlex_analysis/
├── README.md
├── config.R                       # paths, HDF5 library, shared palettes
├── environment/                   # environment.yml, renv.lock, setup.sh, renv/library/
├── scripts/
│   ├── fetch_data.sh              # downloads and unpacks the Zenodo deposit
│   ├── extra/                     # Source Data and statistics extraction scripts
│   └── jupyter/                   # canonical analysis (11 notebooks)
├── resources/                     # small git-tracked metadata
│   ├── sample_metadata.csv        # specimen IDs, subtypes, assay notes
│   ├── sample_metadata_metrics.csv  # clinical metadata + snRNA QC metrics (supplementary table)
│   ├── cellbender_summary.csv
│   ├── source_data_panel_map.csv  # analysis panel labels → manuscript figure panels
│   └── pat4_celltalker_interactions.csv
├── data/                          # heavy data — structure tracked, files gitignored
│   ├── raw_data/                  # FASTQs + microscopy (separate sequence deposit; optional locally)
│   ├── single_nuclei/             # CellRanger, CellBender, snRNA RDS  ← main deposit
│   ├── spatial/                   # SpaceRanger, Xenium, Visium/HD Seurat objects
│   ├── other/                     # external references, CTA, histopathology, FANS
│   └── source_data/               # Source Data (one .xlsx per figure) and statistics, from scripts/extra/
├── figs/                          # script outputs — structure tracked, files gitignored
└── docs/
    ├── script_to_figure_map.md
    └── data_availability.md
```

---



## Script → Figure mapping


| Script                                                        | Manuscript figures                                                                                                                         |
| ------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| `scripts/jupyter/qc_doubletRemoval.ipynb`                     | Extended Data Fig. 2 (BC QC) · prostate QC inputs for Extended Data Fig. 4                                                                 |
| `scripts/jupyter/mouse_brain/qc_metrics.ipynb`                | Extended Data Fig. 1e                                                                                                                      |
| `scripts/jupyter/mouse_brain/sn_analysis.ipynb`               | Extended Data Fig. 1c, 1d, 1h–j                                                                                                            |
| `scripts/jupyter/mouse_brain/spatial_analysis.ipynb`          | Extended Data Fig. 1h–j (deconvolution of the matched sections)                                                                            |
| `scripts/jupyter/breast_cancer/annotation_majorLevel.ipynb`   | Per-sample nuclei annotation (optional; not panelized in current EDFs)                                                                     |
| `scripts/jupyter/breast_cancer/analysis_majorLevel.ipynb`     | Fig. 1c–i · Extended Data Fig. 5–7                                                                                                         |
| `scripts/jupyter/breast_cancer/analysis_cellStateLevel.ipynb` | Fig. 2 · Extended Data Fig. 8–10                                                                                                           |
| `scripts/jupyter/prostate_cancer/integrative_prostate.ipynb`  | Extended Data Fig. 4                                                                                                                       |
| `scripts/jupyter/breast_cancer/extra_exploration.ipynb`       | Extended Data Fig. 8c (cluster stability) · Extended Data Fig. 9d (co-localization threshold sensitivity) · other outputs → `figs/review/` |


**Additional analyses** (technical benchmarks; not all appear in numbered figures):


| Script                                               | Outputs                                                                                                 |
| ---------------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| `scripts/jupyter/technical/metrics_comparison.ipynb` | Cross-cohort snRNA QC comparison → `figs/technical/metrics_comparison/` (supports Extended Data Fig. 2) |
| `scripts/jupyter/breast_cancer/spaGE.ipynb`          | Visium HD SpaGE gene imputation → `figs/spaGE/` (Fig. 1j)                                               |


Extended Data Fig. 3 (nuclei integrity across FFPE section thicknesses) is experimental flow cytometry (FANS) and microscopy, analysed in FlowJo, not in the notebooks. Its data are in `data/other/FANS/`; `scripts/extra/source_data_fans.R` writes its Source Data, and `scripts/extra/plot_fans_edf3c.R` draws panel c from that Source Data (`figs/FANS/EDF3c.pdf`).

See `[docs/script_to_figure_map.md](docs/script_to_figure_map.md)` for a per-panel narrative.

### Source Data

1. `Rscript scripts/extra/source_data_<topic>.R` (five scripts: `mouse_brain`, `qc_prostate`, `fans`, `bc_major`, `bc_states`) recompute the plotted values and statistics from the deposited data and write one CSV per table to `data/source_data/panels/`. File names carry the panel labels used during the analysis (e.g. `Fig2_e_…`).
   Extended Data Fig. 3c is then drawn from its Source Data: `Rscript scripts/extra/plot_fans_edf3c.R` → `figs/FANS/EDF3c.pdf`.
2. `python3 scripts/extra/package_source_data.py` writes the files submitted with the paper: `data/source_data/Source Data Fig. 1.xlsx` … `Source Data Extended Data Fig. 10.xlsx`, one sheet per panel named by its manuscript label. `[resources/source_data_panel_map.csv](resources/source_data_panel_map.csv)` maps the analysis labels to the manuscript panels (e.g. `Fig2_e` → Fig. 1g). It also writes `statistics_summary.csv` (every test with its manuscript panel) and `source_data_manifest.csv` (file sizes; each file must stay under 30 MB). Python standard library only.

---



## Cohort


| sample         | patient_ID | assays                     | subtype         | notes                                                                    |
| -------------- | ---------- | -------------------------- | --------------- | ------------------------------------------------------------------------ |
| patient1_55um  | patient1   | Visium 55 µm               | LuminalA        |                                                                          |
| patient2_55um  | patient2   | Visium 55 µm               | LuminalB(ER)    |                                                                          |
| patient4_55um  | patient4   | Visium 55 µm               | **TNBC**        |                                                                          |
| patient4_HD    | patient4   | Visium HD + snRNA          | **TNBC**        | consecutive section                                                      |
| patient5_55um  | patient5   | Visium 55 µm               | **TNBC**        |                                                                          |
| patient5_HD    | patient5   | Visium HD + snRNA + Xenium | **TNBC**        | consecutive section                                                      |
| patient6_55um  | patient6   | Visium 55 µm               | TNBC            |                                                                          |
| patient7_55um  | patient7   | Visium 55 µm               | LuminalB(ER)    |                                                                          |
| patient8_55um  | patient8   | Visium 55 µm               | LuminalA        |                                                                          |
| patient9_55um  | patient9   | Visium 55 µm               | LuminalB(ER)    |                                                                          |
| patient10_55um | patient10  | Visium 55 µm + snRNA       | unknown         | fresh-frozen specimen (std Visium); not in the FFPE integrative analysis |
| pt10_HD        | pt10       | Visium HD + snRNA          | Prostate cancer |                                                                          |
| pt20_HD        | pt20       | Visium HD + snRNA          | Prostate cancer |                                                                          |
| MB_2           | MB_2       | Visium + snRNA             | Mouse brain     | snRNA from CellBender `sample_2`                                         |


Patients 4 and 5 are the deeply multimodal TNBC cases. Specimen metadata: `[resources/sample_metadata.csv](resources/sample_metadata.csv)`. Per-sample clinical fields and snRNA QC metrics (CellBender nuclei, final nuclei, median genes/UMIs, preservation method): `[resources/sample_metadata_metrics.csv](resources/sample_metadata_metrics.csv)`. Patient 3 has CTA and histopathology annotations in `data/other/` but is not in the integrative snRNA analysis.

---



## Deconvolution reference strategies (Fig. 1, Extended Data Fig. 5–7)

Four deconvolution references are stored as named assays on each Visium Seurat object:


| Strategy                      | Assay name          | Reference nuclei used                           |
| ----------------------------- | ------------------- | ----------------------------------------------- |
| **SIMPlex** (section-matched) | `patspec_major_map` | Patient's own snRNA-seq from the *same* section |
| **Pooled SIMPlex**            | `simplex_major_map` | All SIMPlex nuclei pooled across patients       |
| **Technical Control**         | `control_major_map` | Pooled nuclei from all *other* patients         |
| **BC Atlas**                  | `garvan_major_map`  | Wu et al. 2021 public breast cancer atlas       |


Computational Tissue Annotation (**CTA**, Li et al. 2025) provides image-based ground truth via QuPath on H&E (`data/other/CTA/`).

---



## Setup



### 1. Clone

```bash
git clone https://github.com/spatial-research/SIMPlex_analysis.git
cd SIMPlex_analysis
```



### 2. Install environment

```bash
bash environment/setup.sh
conda activate simplex
```

Creates the `simplex` conda env (from `[environment/environment.yml](environment/environment.yml)`), installs **SpaGE** at a pinned git commit, restores R packages from `[environment/renv.lock](environment/renv.lock)` into `environment/renv/library/`, writes `.Rprofile`, and registers the Jupyter kernel **R (simplex renv)**. First run can take 30–60+ minutes.


| File                          | Role                                                                                                        |
| ----------------------------- | ----------------------------------------------------------------------------------------------------------- |
| `environment/environment.yml` | Conda: R 4.3.3, Python 3.12, numpy/pandas/scipy/scikit-learn, system libraries                              |
| `environment/renv.lock`       | Pinned CRAN / Bioconductor / GitHub R packages (Seurat 5.2.1, DoubletFinder 2.0.6, …)                       |
| `environment/spage.lock.json` | Pinned SpaGE git commit ([tabdelaal/SpaGE](https://github.com/tabdelaal/SpaGE)) for spatial gene imputation |
| `environment/setup.sh`        | Single entry point for install + restore                                                                    |


See `[environment/README.md](environment/README.md)` for the full environment layout.

**Other envs:** CellBender v0.3 only — `[environment/cellbender.yml](environment/cellbender.yml)`. All R analysis notebooks (including doublet removal) use the `simplex` env with Seurat 5.2.1 and DoubletFinder 2.0.6 from `[environment/renv.lock](environment/renv.lock)`. The deposited mouse brain snRNA-seq object was built with Seurat 4.1.4. `spaGE.ipynb` uses the `simplex` conda Python (SpaGE installed via `install_spage.sh`).

### 3. Configure paths

Edit `[config.R](config.R)` if needed — especially `HDF5_LIB` for your system:

```r
DATA_ROOT <- here::here("data")
FIGS_ROOT <- here::here("figs")
HDF5_LIB  <- "/path/to/libhdf5_hl.so.200"   # or NULL to skip
```



### 4. Populate `data/` and `figs/`

Run `bash scripts/fetch_data.sh` from the repo root. It downloads the [Zenodo](https://doi.org/10.5281/zenodo.25015898) archives, checks their MD5 sums, unpacks them into `data/` and `figs/`, and removes the archives (`--list` shows the files; named archives can be fetched on their own). Raw FASTQs are deposited **separately** (see `[docs/data_availability.md](docs/data_availability.md)`).

**Before mouse brain analysis:** download `l5_all.loom` (~18 GB) from [mousebrain.org/adolescent](http://mousebrain.org/adolescent/) and place it at `data/other/external_references/mouse_brain_atlas/l5_all.loom` (not bundled in the Zenodo archive). See `[docs/data_availability.md](docs/data_availability.md#mouse-brain-atlas--zeisel-et-al-2018)`.

Details: `[data/README.md](data/README.md)`, `[figs/README.md](figs/README.md)`.

**Deposit status:** Processed data (`single_nuclei/`, `spatial/`, `other/`, `figs/`) is in the Zenodo archive and barcode-verified. Raw FASTQs and H&E/CytAssist images are deposited in GEO under accession [GSE359140](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE359140). See `[data/README.md](data/README.md)`.

### 5. Run the pipeline

Open the repo in **Jupyter** or **VS Code** with kernel **R (simplex renv)**. With `conda activate simplex`, `.Rprofile` loads the renv library automatically. `spaGE.ipynb` uses the `simplex` conda Python kernel.

Run cell-by-cell. Recommended order:


| #   | Script                                                        | Environment        |
| --- | ------------------------------------------------------------- | ------------------ |
| 1   | `scripts/jupyter/qc_doubletRemoval.ipynb`                     | `simplex` (R)      |
| 2   | `scripts/jupyter/technical/metrics_comparison.ipynb`          | `simplex` (R)      |
| 3   | `scripts/jupyter/breast_cancer/annotation_majorLevel.ipynb`   | `simplex` (R)      |
| 4   | `scripts/jupyter/breast_cancer/analysis_majorLevel.ipynb`     | `simplex` (R)      |
| 5   | `scripts/jupyter/breast_cancer/analysis_cellStateLevel.ipynb` | `simplex` (R)      |
| 6   | `scripts/jupyter/prostate_cancer/integrative_prostate.ipynb`  | `simplex` (R)      |
| 7   | `scripts/jupyter/mouse_brain/qc_metrics.ipynb`                | `simplex` (R)      |
| 8   | `scripts/jupyter/mouse_brain/sn_analysis.ipynb`               | `simplex` (R)      |
| 9   | `scripts/jupyter/mouse_brain/spatial_analysis.ipynb`          | `simplex` (R)      |
| 10  | `scripts/jupyter/breast_cancer/extra_exploration.ipynb`       | `simplex` (R)      |
| 11  | `scripts/jupyter/breast_cancer/spaGE.ipynb`                   | `simplex` (Python) |


Steps 1–9 reproduce the core manuscript figures. Step 10 (`extra_exploration.ipynb`) generates Extended Data Fig. 8c and 9d plus additional robustness checks under `figs/review/`. Step 11 (`spaGE.ipynb`) is an optional imputation benchmark.

Every R notebook starts with `source(here::here("config.R"))`.

---



## Data and code availability

- **Processed data** (matrices, SpaceRanger/Xenium outputs, R objects, annotations) — [Zenodo](https://doi.org/10.5281/zenodo.25015898) (DOI [10.5281/zenodo.25015898](https://doi.org/10.5281/zenodo.25015898))
- **Raw sequencing data and images** — GEO [GSE359140](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE359140); raw Visium data for six breast cancer sections are also at EGA (EGAD00001016794)
- **Public references** — see `[docs/data_availability.md](docs/data_availability.md)`

For questions about reproducing specific figures, see `docs/script_to_figure_map.md`, `[docs/manuscript_figure_map.md](docs/manuscript_figure_map.md)`, and section headers in each notebook.

---



## AI disclosure

During the revision of this work, the authors used Claude (Anthropic), through Claude Code, as a coding and checking assistant: to make this repository portable and reproducible (paths, environment setup, the data download script and notebook fixes) and audit its code coverage, file paths and software versions against the paper; assist with documentation; and to assist with figure formatting. Claude was not used to generate, modify or exclude experimental data, to make analytical choices or interpret results, or to write the scientific content of the manuscript. All AI-assisted output was reviewed, run and verified by the authors, who take full responsibility for the code, data and manuscript.