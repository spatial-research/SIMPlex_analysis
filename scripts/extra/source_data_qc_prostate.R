suppressMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
})
source(here::here("config.R"))

# Source Data for EDF 2d, 2e, 2h and EDF 4a, 4b, 4e (current numbering).
# Run from the repo root on the deposited data. Writes CSVs to data/source_data/panels/.

OUT <- file.path(DATA_ROOT, "source_data", "panels")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out <- function(df, name) {
  write.csv(df, file.path(OUT, name), row.names = FALSE)
  cat("wrote", name, nrow(df), "rows\n")
}

# Pearson correlation as drawn by ggpubr::stat_cor() (default method = "pearson",
# which calls cor.test(); two-sided).
cor_stats <- function(x, y, comparison, n_counts) {
  ct <- cor.test(x, y, method = "pearson")
  p <- ct$p.value
  data.frame(
    comparison = comparison,
    n = length(x), n_counts = n_counts,
    test = "Pearson correlation (cor.test, as ggpubr::stat_cor)",
    sidedness = "two-sided", multiple_comparison_correction = "none",
    statistic = "t", t = unname(ct$statistic), df = unname(ct$parameter),
    effect_size = "Pearson r", r = unname(ct$estimate),
    r_ci95_low = ct$conf.int[1], r_ci95_high = ct$conf.int[2],
    ci_method = "Fisher z (cor.test)",
    p_value = if (p == 0) "< 2.2e-16 (underflows to 0 in double precision)" else format(p, digits = 17),
    stringsAsFactors = FALSE
  )
}

# Gene-level log10 UMI and detection rate per sample.
# Mirrors mouse_brain/qc_metrics.ipynb cell 12/20 and
# incoming/.../SIMPlex_BC_1_cellbender.Rmd chunk "qcplot" (gene_attr block), verbatim.
gene_attr_tables <- function(obj, group, assay) {
  gene_attr <- do.call(rbind, lapply(unique(obj[[group, drop = TRUE]]), function(i) {
    umis <- GetAssayData(obj, slot = "counts", assay = assay)[, obj[[group, drop = TRUE]] %in% i]
    gene_attr <- data.frame(gene = rownames(umis),
                            counts = Matrix::rowSums(umis),
                            det_rate = Matrix::rowMeans(umis > 0),
                            dataset = i)
  }))
  gene_attr$log10_count <- log10(gene_attr$counts + 1)
  gene_attr
}

# Plot definitions recorded in the <FIG>_<panel>_n.csv files
VLN_SEURAT <- paste("Seurat::VlnPlot(pt.size = 0): geom_violin(scale = 'width', adjust = 1, trim = TRUE),",
                    "no box, no clipping, no value labels")
SCATTER_DEF <- paste("one point per gene; x = BC 1.1, y = BC 1.2; geom_smooth(method = lm);",
                     "ggpubr::stat_cor (Pearson, r to 0.01, P to 0.001)")

# =============================================================================
# Pipeline versions recorded in the deposited outputs behind these panels
# (Cell Ranger / Space Ranger: "Pipeline Version" in web_summary.html; CellBender: *_cellbender.log)
# =============================================================================
version_rows <- function(files, tool, pattern) {
  do.call(rbind, lapply(files, function(f) {
    txt <- readLines(f, warn = FALSE)
    m <- regmatches(txt, regexpr(pattern, txt))
    data.frame(tool = tool, version = if (length(m)) sub(pattern, "\\1", m[1]) else NA,
               sample = basename(dirname(f)), source_file = sub(paste0(here::here(), "/"), "", f))
  }))
}
sn_dirs <- c("breast_cancer", "prostate_cancer", "technical_experiments")
versions <- rbind(
  version_rows(list.files(file.path(CELLRANGER, sn_dirs), "^web_summary\\.html$", recursive = TRUE, full.names = TRUE),
               "Cell Ranger", '"Pipeline Version"[:,]"cellranger-([0-9.]+)"'),
  version_rows(list.files(file.path(CELLBENDER, sn_dirs), "_cellbender\\.log$", recursive = TRUE, full.names = TRUE),
               "CellBender", "CellBender ([0-9][0-9.]*[0-9])"),
  version_rows(list.files(file.path(SPACERANGER, "breast_cancer", "55um", "patient10_55um"), "^web_summary\\.html$",
                          recursive = TRUE, full.names = TRUE),
               "Space Ranger", '"Pipeline Version"[:,]"spaceranger-([0-9.]+)"')
)
out(versions, "tool_versions_qc.csv")

# =============================================================================
# EDF 2d: Visium QC, FF-BC sections BC 1.1 vs BC 1.2 (patient 10)
# No repo notebook; logic mirrors mouse_brain/qc_metrics.ipynb cells 10 and 12
# (EDF 1b, same plot type) applied to the deposited filtered FF-BC Visium object.
# =============================================================================
se <- readRDS(file.path(SPATIAL_RDS, "breast_cancer", "spatial_bc_FreshFixed_filtered.rds"))
cat("EDF2d object:", ncol(se), "spots;", format(object.size(se), units = "GB"), "\n")

# qc_metrics.ipynb cell 10: VlnPlot(nFeature_Spatial / nCount_Spatial, group.by = "sample_id")
out(data.frame(spot = colnames(se), sample_id = se$sample_id,
               nFeature_Spatial = se$nFeature_Spatial, nCount_Spatial = se$nCount_Spatial),
    "EDF2_d_nfeature_ncount_per_spot.csv")

# qc_metrics.ipynb cell 12: gene_attr, log10(counts + 1) and detection rate scatter
ga <- gene_attr_tables(se, "sample_id", "Spatial")
Log10counts <- spread(data = ga[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = ga[, c(1, 3, 4)], key = "dataset", value = "det_rate")
out(ga %>% select(gene, sample_id = dataset, umi_counts = counts, log10_umi_counts = log10_count,
                  detection_rate = det_rate),
    "EDF2_d_gene_log10umi_detection_rate.csv")
out(rbind(
  cor_stats(Log10counts$`BC 1.1`, Log10counts$`BC 1.2`, "Log10(UMI counts + 1) per gene, BC 1.1 vs BC 1.2 (Visium)", "genes"),
  cor_stats(DetRate$`BC 1.1`, DetRate$`BC 1.2`, "Detection rate (fraction of spots with UMI > 0) per gene, BC 1.1 vs BC 1.2 (Visium)", "genes")
), "EDF2_d_stats.csv")
out(rbind(
  data.frame(subplot = c("nFeature Visium", "nCount Visium"), group = rep(names(table(se$sample_id)), each = 2),
             n = rep(as.integer(table(se$sample_id)), each = 2), n_counts = "spots under tissue",
             plot_definition = VLN_SEURAT),
  data.frame(subplot = c("Log10(UMI counts)", "Detection rate"), group = "BC 1.1 vs BC 1.2",
             n = nrow(Log10counts), n_counts = "genes (all genes in the Spatial assay)",
             plot_definition = SCATTER_DEF)
), "EDF2_d_n.csv")
rm(se, ga, Log10counts, DetRate); gc()

# =============================================================================
# EDF 2e: snRNA QC, BC_1.1 vs BC_1.2 (patient 10, FF)
# Mirrors incoming/.../SIMPlex_BC_1_cellbender.Rmd chunk "qcplot" (VlnPlot nFeature/nCount,
# gene_attr scatter). That chunk's gene_attr uses `snBC`, which in the Rmd only exists after
# filtering (nFeature > 250), doublet removal and merge; the deposited patient10_seuratAnnotation.rds
# is that filtered, merged object (48,464 nuclei), so it is used here.
# =============================================================================
p10_ff <- readRDS(file.path(SN_RDS, "breast_cancer", "other", "patient10_seuratAnnotation.rds"))
cat("EDF2e object:", ncol(p10_ff), "nuclei;", format(object.size(p10_ff), units = "GB"), "\n")
cat("EDF2e nFeature_RNA range:", range(p10_ff$nFeature_RNA), " nCount_RNA range:", range(p10_ff$nCount_RNA), "\n")

out(data.frame(nucleus = colnames(p10_ff), sample = p10_ff$sample,
               nFeature_RNA = p10_ff$nFeature_RNA, nCount_RNA = p10_ff$nCount_RNA),
    "EDF2_e_nfeature_ncount_per_nucleus.csv")

ga <- gene_attr_tables(p10_ff, "sample", "RNA")
Log10counts <- spread(data = ga[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = ga[, c(1, 3, 4)], key = "dataset", value = "det_rate")
out(ga %>% select(gene, sample = dataset, umi_counts = counts, log10_umi_counts = log10_count,
                  detection_rate = det_rate),
    "EDF2_e_gene_log10umi_detection_rate.csv")
out(rbind(
  cor_stats(Log10counts$BC_1.1, Log10counts$BC_1.2, "Log10(UMI counts + 1) per gene, BC_1.1 vs BC_1.2 (snRNA)", "genes"),
  cor_stats(DetRate$BC_1.1, DetRate$BC_1.2, "Detection rate (fraction of nuclei with UMI > 0) per gene, BC_1.1 vs BC_1.2 (snRNA)", "genes")
), "EDF2_e_stats.csv")
out(rbind(
  data.frame(subplot = c("nFeature single nuclei", "nCount single nuclei"), group = rep(names(table(p10_ff$sample)), each = 2),
             n = rep(as.integer(table(p10_ff$sample)), each = 2), n_counts = "nuclei (post-QC, singlets)",
             plot_definition = VLN_SEURAT),
  data.frame(subplot = c("Log10(UMI counts)", "Detection rate"), group = "BC_1.1 vs BC_1.2",
             n = nrow(Log10counts), n_counts = "genes (all genes in the RNA assay)",
             plot_definition = SCATTER_DEF)
), "EDF2_e_n.csv")
rm(ga, Log10counts, DetRate); gc()

# =============================================================================
# EDF 2h: per-nucleus nFeature/nCount across breast cohorts
# Mirrors technical/metrics_comparison.ipynb cells 6, 10 and 11 (build_qc_figure on
# qc_meta_breast, x = sample_id). Prostate, mouse and 10X mouse are loaded in the notebook
# but excluded by BREAST_FIGURE_COHORTS, so they are skipped here.
# =============================================================================
TECH_SAMPLE_LABELS <- c(
  patient6_technical_3x = "patient6_Ctrl_3x",
  patient4_technical = "patient4_Ctrl",
  patient10_technical1 = "patient10_rep1_Ctrl",
  patient10_technical2 = "patient10_rep2_Ctrl"
)
TECH_SAMPLE_COHORTS <- c(
  patient6_technical_3x = "SIMPlex Ctrl FFPE",
  patient4_technical = "SIMPlex Ctrl FFPE",
  patient10_technical1 = "SIMPlex Ctrl FF",
  patient10_technical2 = "SIMPlex Ctrl FF"
)
TECH_SAMPLES <- names(TECH_SAMPLE_LABELS)

extract_qc_df <- function(obj) {
  md <- obj[[]]
  stopifnot(all(c("cohort", "sample_id", "nFeature_RNA", "nCount_RNA") %in% colnames(md)))
  data.frame(
    cohort = as.character(md$cohort),
    sample_id = as.character(md$sample_id),
    nFeature_RNA = as.numeric(md$nFeature_RNA),
    nCount_RNA = as.numeric(md$nCount_RNA),
    stringsAsFactors = FALSE
  )
}
qc_frames <- list()

# metrics_comparison.ipynb cell 10, INCLUDE_BREAST (patient 10 object already loaded above)
p10_ff$cohort <- "SIMPlex BC FF"
p10_ff$sample_id <- "patient10_FF_18um"
qc_frames$patient10_ff <- extract_qc_df(p10_ff)
rm(p10_ff); gc()

qc <- readRDS(file.path(SN_RDS, "breast_cancer/cross_patient/SIMPlex_breast_allSamples.rds"))
cat("EDF2h SIMPlex_breast_allSamples:", ncol(qc), "nuclei;", format(object.size(qc), units = "GB"), "\n")
qc$cohort <- "SIMPlex BC FFPE"
qc$sample_id <- paste0("BC_", qc$sample)
qc_frames$breast <- extract_qc_df(qc)
rm(qc); gc()

# metrics_comparison.ipynb cell 10, INCLUDE_TECHNICAL
qc_frames$technical <- dplyr::bind_rows(lapply(TECH_SAMPLES, function(s) {
  obj <- readRDS(file.path(SN_RDS, "technical_experiments", paste0(s, "_noDoublets.rds")))
  obj$cohort <- unname(TECH_SAMPLE_COHORTS[s])
  obj$sample_id <- unname(TECH_SAMPLE_LABELS[s])
  extract_qc_df(obj)
}))
gc()

# metrics_comparison.ipynb cell 10, INCLUDE_SNPATHO (deposited files: <id>_integrated_seuarat_object.rds)
snpatho_files <- sort(list.files(file.path(EXT_REFS, "snPATHO"),
                                 pattern = "_integrated_seuarat_object\\.rds$", full.names = TRUE))
qc_frames$snpatho <- dplyr::bind_rows(lapply(snpatho_files, function(f) {
  obj <- readRDS(f)
  obj <- subset(obj, subset = processing_method == "FFPE_snPATHO")
  obj$cohort <- "snPatho FFPE"
  obj$sample_id <- as.character(obj$sample_id)
  extract_qc_df(obj)
}))
gc()

# metrics_comparison.ipynb cell 10, INCLUDE_10X_BC
tenx <- Read10X_h5(file.path(
  EXT_REFS,
  "10x_BC_FFPE/320k_scFFPE_16-plex_GEM-X_FLEX_BreastCancer1_BC7-8_count_sample_filtered_feature_bc_matrix.h5"
))
tenx <- CreateSeuratObject(counts = tenx)
tenx$cohort <- "10X FFPE"
tenx$sample_id <- "10X FFPE BC"
qc_frames$tenx_bc <- extract_qc_df(tenx)
rm(tenx); gc()

qc_meta_breast <- dplyr::bind_rows(qc_frames)
rm(qc_frames)

# metrics_comparison.ipynb cell 11: order_x_levels (x = sample_id: ascending median genes),
# truncate_violin (violins drawn from values <= 99th percentile per sample, per metric),
# median labels above violins computed on all nuclei.
VIOLIN_PCTL_CAP <- 0.99
x_levels <- qc_meta_breast %>%
  group_by(sample_id) %>%
  summarise(median_genes = median(nFeature_RNA), .groups = "drop") %>%
  arrange(median_genes) %>% pull(sample_id)

qc_meta_breast <- qc_meta_breast %>%
  group_by(sample_id) %>%
  mutate(
    in_violin_nFeature = nFeature_RNA <= stats::quantile(nFeature_RNA, VIOLIN_PCTL_CAP),
    in_violin_nCount = nCount_RNA <= stats::quantile(nCount_RNA, VIOLIN_PCTL_CAP)
  ) %>% ungroup() %>%
  mutate(x_order = match(sample_id, x_levels)) %>%
  arrange(x_order)
out(qc_meta_breast %>% select(x_order, sample_id, cohort, nFeature_RNA, nCount_RNA,
                              in_violin_nFeature, in_violin_nCount),
    "EDF2_h_nfeature_ncount_per_nucleus.csv")
out(qc_meta_breast %>%
      group_by(x_order, sample_id, cohort) %>%
      summarise(n_nuclei = n(),
                median_genes = median(nFeature_RNA),
                median_UMIs = median(nCount_RNA),
                p99_genes = unname(stats::quantile(nFeature_RNA, VIOLIN_PCTL_CAP)),
                p99_UMIs = unname(stats::quantile(nCount_RNA, VIOLIN_PCTL_CAP)),
                .groups = "drop"),
    "EDF2_h_per_sample_summary.csv")
out(qc_meta_breast %>% count(x_order, sample_id, cohort, name = "n") %>%
      mutate(n_counts = "nuclei (post-QC object; all used for medians, counts and ECDF)",
             plot_definition = paste(
               "geom_violin(scale = 'width', trim = TRUE) + geom_boxplot(width = 0.07, outlier.shape = NA),",
               "both drawn from nuclei <= 99th percentile of that metric within the sample;",
               "number above each violin = median over ALL nuclei of the sample (rounded);",
               "UMI panel on log10 y axis; x ordered by ascending median genes")),
    "EDF2_h_n.csv")
rm(qc_meta_breast); gc()

# =============================================================================
# EDF 4a, 4b: prostate nuclei per patient and nFeature/nCount per nucleus
# No repo notebook draws these; values computed from the deposited per-patient objects
# (identity labels Prostate_HD_pat10 / Prostate_HD_pat20).
# EDF 4e: mirrors prostate_cancer/integrative_prostate.ipynb cells 6, 8 (DefaultAssay), 39,
# 40, 42, 45, 49 and 65. integrated_all_epithelial.rds is not deposited, so the epithelial
# integration is re-run here.
# =============================================================================
# integrative_prostate.ipynb cell 6
spl_paths <- list(
  "pt10" = list(path = paste0(SN_RDS, "/prostate_cancer/pt10_HD_seuratAnnotation.rds"), subtype = "NA"),
  "pt20" = list(path = paste0(SN_RDS, "/prostate_cancer/pt20_HD_seuratAnnotation.rds"), subtype = "NA")
)
spls <- list()
for (splname in names(spl_paths)) {
  spl <- readRDS(spl_paths[[splname]]$path)
  spl@meta.data$sample <- splname
  spl@meta.data$subtype <- spl_paths[[splname]]$subtype
  spls[[splname]] <- spl
}

pc_meta <- dplyr::bind_rows(lapply(names(spls), function(s) {
  data.frame(nucleus = colnames(spls[[s]]), patient = s,
             identity = c(pt10 = "Prostate_HD_pat10", pt20 = "Prostate_HD_pat20")[[s]],
             nFeature_RNA = spls[[s]]$nFeature_RNA, nCount_RNA = spls[[s]]$nCount_RNA)
}))
# Panels use nuclei with nFeature_RNA > 200 (flag below); summaries given for all nuclei and that subset.
pc_meta$nFeature_gt200 <- pc_meta$nFeature_RNA > 200
out(pc_meta %>% group_by(patient, identity) %>%
      summarise(n_nuclei_deposited = n(), n_nuclei_nFeature_gt200 = sum(nFeature_gt200), .groups = "drop"),
    "EDF4_a_nuclei_per_patient.csv")
out(pc_meta, "EDF4_b_nfeature_ncount_per_nucleus.csv")
summ <- function(d, set) d %>% group_by(patient, identity) %>%
  summarise(nuclei_set = set, n_nuclei = n(),
            mean_nFeature_RNA = mean(nFeature_RNA), median_nFeature_RNA = median(nFeature_RNA),
            mean_nCount_RNA = mean(nCount_RNA), median_nCount_RNA = median(nCount_RNA), .groups = "drop")
out(rbind(summ(pc_meta, "all deposited nuclei"),
          summ(filter(pc_meta, nFeature_gt200), "nuclei with nFeature_RNA > 200")),
    "EDF4_b_per_patient_summary.csv")
out(pc_meta %>% group_by(patient, identity) %>%
      summarise(n_deposited = n(), n_nFeature_gt200 = sum(nFeature_gt200), .groups = "drop") %>%
      mutate(n_counts = "nuclei; n_nFeature_gt200 = nuclei with nFeature_RNA > 200",
             plot_definition = paste("violins of nFeature_RNA / nCount_RNA (Seurat::VlnPlot style, pt.size = 0) for nuclei with nFeature_RNA > 200;",
                                     "value label above each violin = median per patient")),
    "EDF4_b_n.csv")

merged <- merge(x = spls[[1]], y = spls[-1])
rm(spls, spl); gc()
DefaultAssay(merged) <- "RNA"  # cell 8

# cell 39
merged.epi <- subset(merged, subset = seuratAnnotation_major == "Epithelial")
rm(merged); gc()

# cell 40 (RunUMAP and RunHarmony omitted: they only feed plots; clustering in cell 42
# uses FindNeighbors' default reduction "pca", and cell 42 resets the seed)
set.seed(1)
merged.epi <- merged.epi %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()
int <- merged.epi

# cell 42
set.seed(1)
int <- FindNeighbors(int, dims = 1:30)
for (res in c(0.1, 0.25, .5, 0.8, 1, 1.25)) {
  int <- FindClusters(int, resolution = res, algorithm = 1, verbose = FALSE)
}
# cells 45, 49 (renamed = FALSE)
int@meta.data$seurat_clusters <- int@meta.data$RNA_snn_res.0.5
int$renamed_clusters <- paste0("Epithelial_", int$seurat_clusters)

# cell 65 (all nuclei of int are Epithelial, so seuratAnnotation_major_epiInt == renamed_clusters)
plot_data <- int@meta.data %>%
  dplyr::count(renamed_clusters, sample) %>%
  dplyr::group_by(renamed_clusters) %>%
  dplyr::mutate(percentage = n / sum(n) * 100) %>%
  dplyr::ungroup() %>%
  dplyr::rename(subpopulation = renamed_clusters, patient = sample, n_nuclei = n)
out(plot_data, "EDF4_e_epithelial_cluster_patient_percentage.csv")
print(as.data.frame(plot_data))
out(int@meta.data %>% count(sample, name = "n") %>% rename(patient = sample) %>%
      mutate(n_counts = "epithelial nuclei (seuratAnnotation_major == 'Epithelial') in the re-run integration",
             plot_definition = "stacked geom_bar(stat = 'identity'); percentage = n(cluster, patient) / n(cluster) * 100; per-cluster n in the percentage CSV"),
    "EDF4_e_n.csv")
rm(int, merged.epi); gc()


writeLines(capture.output(sessionInfo()), "data/source_data/panels/sessionInfo_source_data_qc_prostate.txt")
