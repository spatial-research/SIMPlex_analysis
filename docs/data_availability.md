# Data availability and external references

Mirrors the manuscript "Code and Data availability" section. Use alongside [`data/README.md`](../data/README.md) to verify your local copy.

**Reproduce the analysis environment:** `bash environment/setup.sh` then `conda activate simplex` (see [README](../README.md#2-install-environment)). This installs R packages from `environment/renv.lock` and SpaGE (spatial gene imputation) from `environment/spage.lock.json`; details in [`environment/README.md`](../environment/README.md).

## Deposited processed data

**Zenodo** — [DOI 10.5281/zenodo.25015898](https://doi.org/10.5281/zenodo.25015898)

Contains: `single_nuclei.tar`, `spatial_spaceranger.tar`, `spatial_r_objects.tar`, `spatial_xenium.tar`, `other.tar`, `figs.tar`, and `sample_metadata.csv` — R objects (`.rds`), CTA and histopathology CSVs, Xenium outputs (patients 4, 5), SpaceRanger outputs, CellRanger / CellBender matrices, prostate and mouse brain processed data, and external reference files under `data/other/`.

The git repository additionally tracks extended specimen metadata and snRNA QC metrics in [`resources/sample_metadata_metrics.csv`](../resources/sample_metadata_metrics.csv) (clinical fields, preservation method, CellBender/final nuclei counts, median genes/UMIs per nucleus).

After download, extract the `.tar` archives into the repo root:

- `data/single_nuclei/` — CellRanger, CellBender, snRNA RDS
- `data/spatial/` — SpaceRanger, Xenium, Visium Seurat objects
- `data/other/` — external references, CTA, histopathology, FANS flow cytometry (`other/FANS/`, EDF 3)

Processed layers are present and barcode-verified. The analysis notebooks do **not** require raw FASTQs.

## Raw sequencing data (GEO)

Raw FASTQs and H&E/CytAssist images are **not** bundled in the Zenodo processed archive. They are deposited in GEO under accession [GSE359140](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE359140). File names on GEO carry a `SIMPlex_` prefix; the table below shows where each set sits in this project's `data/raw_data/` layout (documented in [`data/README.md`](../data/README.md)).

| Cohort | Modality | Notes |
|--------|----------|--------|
| Breast cancer (patients 1–10) | Visium 55 µm FASTQs | `raw_data/spatial/breast_cancer/55um/` |
| Breast cancer (patients 4, 5) | Visium HD FASTQs | `raw_data/spatial/breast_cancer/HD/patient4/`, `patient5/` |
| Breast cancer (patient10) | H&E + CytAssist source TIFFs | `raw_data/spatial/breast_cancer/55um/patient10/patient10_{1,2}/images/` |
| Breast cancer (patients 1–10) | Chromium snRNA-seq FASTQs (55 µm) | Pool-level files under `raw_data/single_nuclei/breast_cancer/*.fastq.gz` |
| Breast cancer (patients 4, 5 HD section snRNA) | Chromium snRNA-seq FASTQs | `visHD_BC_rep1_*` and `visHD_BC_rep2_*` in `raw_data/single_nuclei/breast_cancer/` (multiplex library; flat, same layout as other pools) |
| Breast cancer (patients 4, 5) | Xenium | Processed Analyzer output in main Zenodo deposit (`data/spatial/xenium/`) |
| Prostate cancer (pt10, pt20) | Visium HD + snRNA-seq FASTQs | `raw_data/spatial/` and `raw_data/single_nuclei/prostate_cancer/` |
| Mouse brain (A, B Visium; snRNA `sample_2`) | Visium + snRNA-seq FASTQs | `raw_data/spatial/mouse_brain/`, `raw_data/single_nuclei/mouse_brain/` |

## Public reference datasets used

### Breast cancer single-cell atlas — Wu et al. 2021
> Wu SZ *et al.* *Nat. Genet.* 53, 1334–1347 (2021).
- Download: https://singlecell.broadinstitute.org/single_cell/study/SCP1039
- Location: `data/other/external_references/BC_atlas/miniatlas.rds`
- Used by: `breast_cancer/analysis_majorLevel.ipynb`, `breast_cancer/analysis_cellStateLevel.ipynb`

### CAF reference — Cords et al. 2023
> Cords L *et al.* *Nat. Commun.* 14, 4294 (2023).
- Download: https://doi.org/10.1038/s41467-023-39762-1
- Location: `data/other/external_references/CAF_Cords2023/BREAST_fibro_tumour.rds`
- Used by: `breast_cancer/analysis_cellStateLevel.ipynb`

### snPATHO-seq breast reference — Wang et al. 2024
- Location: `data/other/external_references/snPATHO/`
  - `4066_integrated_seuarat_object.rds`
  - `4399_integrated_seuarat_object.rds`
  - `4411_integrated_seuarat_object.rds`
- Samples (`sample_id` in object metadata):
  - **4066:** `4066FFPE`, `4066SNAPFix`, `4066GEX`
  - **4399:** `4399FFPE_run1`, `4399SNAPFix`, `4399GEX`
  - **4411:** `4411FFPE`, `4411SNAPFix`, `4411GEX`
- Used by:
  - `breast_cancer/analysis_majorLevel.ipynb` (Extended Data Fig. 2; reads this file as `4066_snPatho.rds`, so rename or link `4066_integrated_seuarat_object.rds` to that name; subsets `4066FFPE` as `snPatho_FFPE`)
  - `scripts/jupyter/technical/metrics_comparison.ipynb` (FFPE samples only: `4066FFPE`, `4399FFPE_run1`, `4411FFPE`; labelled `snPatho_<sample_id>`)

### Mouse brain atlas — Zeisel et al. 2018
> Zeisel A *et al.* adolescent mouse brain scRNA-seq (Linnarsson lab).

- **Download:** [mousebrain.org/adolescent](http://mousebrain.org/adolescent/) (GEO [SRP135960](https://www.ncbi.nlm.nih.gov/sra/?term=SRP135960)) — file **`l5_all.loom`** (~18 GB)
- **Not in the Zenodo deposit** — fetch manually and place at:
  `data/other/external_references/mouse_brain_atlas/l5_all.loom`
- **`l5_all.agg.loom` is not used** by this repo (aggregated cluster-level file; optional).
- Used by: `mouse_brain/sn_analysis.ipynb` (Zeisel label transfer via `loom::connect` → Seurat)

### Allen Mouse Cortex — Tasic et al. 2016
- Download: https://portal.brain-map.org/atlases-and-data/rnaseq/mouse-whole-cortex-and-hippocampus-10x
- Location: `data/other/external_references/mouse_brain_atlas/allen_cortex.rds`
- Used by: `mouse_brain/sn_analysis.ipynb`

### 10x Genomics public mouse forebrain FFPE (10k cells)
- Download: https://www.10xgenomics.com/datasets/10k-mouse-forebrain-ffpe-tissue-dissociated-using-gentlemacs-dissociator-singleplex-sample-1-standard
- Location: `data/other/external_references/mouse_forebrain_10x/10k_mouse_forebrain_scFFPE_singleplex_count_sample_filtered_feature_bc_matrix.h5`
- Used by: `mouse_brain/qc_metrics.ipynb`

### 10x Genomics public BC FFPE (320k cells, GEM-X FLEX)
- Download: https://www.10xgenomics.com/datasets/320k_scFFPE_16-plex_GEM-X_FLEX
- Location: `data/other/external_references/10x_BC_FFPE/320k_scFFPE_16-plex_GEM-X_FLEX_BreastCancer1_BC7-8_count_sample_filtered_feature_bc_matrix.h5`
- Used by: `breast_cancer/analysis_majorLevel.ipynb`

### PCa scRNA-seq atlas (Erickson lab, Oct 2023)
- Location: `data/other/external_references/PCa_atlas/PCa_atlas_annotated_Oct23_update.rds`
- Used by: `prostate_cancer/integrative_prostate.ipynb`

## Software versions

- CellRanger 7.1.0 — GRCh38-2020-A / mm10-2020-A; Chromium Human/Mouse Transcriptome Probe Sets v1.0.1 (Visium Human Transcriptome Probe Set v2.0 for the patient 5 HD and prostate snRNA-seq)
- SpaceRanger 2.0.1 (BC patients 1, 2, 4, 10; mouse brain), 2.1.0 (BC patients 3, 5, 6, 7, 9), 2.1.1 (BC patient 8), 3.0.0 (Visium HD)
- Xenium Onboard Analysis 1.4.0.6 (panel hBreast_100g: 280 predesigned + 100 custom genes)
- CellBender 0.3.0 — separate conda env: [`environment/cellbender.yml`](../environment/cellbender.yml)
- **R analysis environment** — R 4.3.3, Seurat 5.2.1 (mouse brain snRNA-seq object built with Seurat 4.1.4), DoubletFinder 2.0.6, semla, harmony, singlet, … pinned in [`environment/renv.lock`](../environment/renv.lock); conda system libraries in [`environment/environment.yml`](../environment/environment.yml). One-step install: `bash environment/setup.sh`
- QuPath v5.0.1 (CTA generation)
- Scanpy v1.9 — Xenium annotation (Python; outside this R repo)
