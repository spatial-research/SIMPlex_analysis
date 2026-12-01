source(here::here("scripts", "figures", "helpers.R"))
suppressMessages({
  library(Matrix)
  library(ggpubr)
  library(harmony)
  library(RcppML)   # integrative_prostate.ipynb cell 2; attaching it sets the RcppML.threads option that semla::RunNNLS needs
})

# Module 02: nuclei / spot QC (EDF 2d, 2e, 2h) and prostate SIMPlex (EDF 4a-4f), current numbering.
# Reads only deposited objects under data/. Large objects are loaded one at a time and removed after use.

# Gene-level UMI sum and detection rate per sample; verbatim from mouse_brain/qc_metrics.ipynb cell 12
# and the patient 10 FF snRNA QC Rmd (chunk "qcplot", gene_attr block).
gene_attr_tables <- function(obj, group, assay) {
  gene_attr <- do.call(rbind, lapply(unique(obj[[group, drop = TRUE]]), function(i) {
    umis <- GetAssayData(obj, slot = "counts", assay = assay)[, obj[[group, drop = TRUE]] %in% i]
    data.frame(gene = rownames(umis),
               counts = Matrix::rowSums(umis),
               det_rate = Matrix::rowMeans(umis > 0),
               dataset = i)
  }))
  gene_attr$log10_count <- log10(gene_attr$counts + 1)
  gene_attr
}

VLN_SEURAT <- "Seurat::VlnPlot(pt.size = 0): geom_violin(scale = 'width', adjust = 1, trim = TRUE), no box"
SCATTER_DEF <- "one point per gene; geom_smooth(method = lm); ggpubr::stat_cor (Pearson, r to 0.01, P to 0.001)"

# QC violin: Seurat::VlnPlot as in qc_metrics.ipynb cell 10 / Rmd chunk "qcplot", one feature per plot
qc_vln <- function(obj, feature, group, fills, title) {
  VlnPlot(obj, features = feature, group.by = group, pt.size = 0) + NoLegend() +
    scale_fill_manual(values = fills) +
    labs(title = title, x = NULL, y = NULL) +
    theme(plot.title = element_text(hjust = 0, face = "plain"))
}
# Gene-gene scatter: qc_metrics.ipynb cell 12 / Rmd chunk "qcplot" (no identity line in these panels)
qc_scatter <- function(df, x, y, title, xlab, ylab) {
  ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point() +
    geom_smooth(method = lm) +
    stat_cor(p.accuracy = 0.001, r.accuracy = 0.01) +
    labs(title = title, x = xlab, y = ylab) +
    theme_minimal() +
    theme(axis.line = element_line(colour = "black"))
}

# =============================================================================
# EDF 2d: Visium QC of the two FF-BC sections (BC 1.1, BC 1.2; patient 10)
# Same plots as mouse_brain/qc_metrics.ipynb cells 10 and 12, on the filtered FF-BC Visium object.
# =============================================================================
se <- readRDS(file.path(SPATIAL_RDS, "breast_cancer", "spatial_bc_FreshFixed_filtered.rds"))
FILL_VISIUM <- c("BC 1.1" = "#6E3966", "BC 1.2" = "#4180BE")

ga <- gene_attr_tables(se, "sample_id", "Spatial")
Log10counts <- spread(data = ga[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = ga[, c(1, 3, 4)], key = "dataset", value = "det_rate")

p <- qc_vln(se, "nFeature_Spatial", "sample_id", FILL_VISIUM, "nFeature Visium\nFF-BC") |
  qc_vln(se, "nCount_Spatial", "sample_id", FILL_VISIUM, "nCount Visium\nFF-BC") |
  qc_scatter(Log10counts, "BC 1.1", "BC 1.2", "Log10(UMI counts)\nFF-BC", "BC 1.1", "BC 1.2") |
  qc_scatter(DetRate, "BC 1.1", "BC 1.2", "Detection rate\nFF-BC", "BC 1.1", "BC 1.2")
save_panel(p, "EDF2", "d", "visium_qc", width = 12, height = 3.5)

write_sd(data.frame(spot = colnames(se), sample_id = se$sample_id,
                    nFeature_Spatial = se$nFeature_Spatial, nCount_Spatial = se$nCount_Spatial),
         "EDF2", "d", "nfeature_ncount_per_spot")
write_sd(ga %>% select(gene, sample_id = dataset, umi_counts = counts, log10_umi_counts = log10_count,
                       detection_rate = det_rate),
         "EDF2", "d", "gene_log10umi_detection_rate")
write_stats(rbind(
  cor_stats(Log10counts$`BC 1.1`, Log10counts$`BC 1.2`, "Log10(UMI counts + 1) per gene, BC 1.1 vs BC 1.2 (Visium)", "genes"),
  cor_stats(DetRate$`BC 1.1`, DetRate$`BC 1.2`, "Detection rate (fraction of spots with UMI > 0) per gene, BC 1.1 vs BC 1.2 (Visium)", "genes")
), "EDF2", "d")
write_n(rbind(
  data.frame(subplot = rep(c("nFeature Visium", "nCount Visium"), each = 2), group = names(table(se$sample_id)),
             n = as.integer(table(se$sample_id)), n_counts = "spots under tissue", plot_definition = VLN_SEURAT),
  data.frame(subplot = c("Log10(UMI counts)", "Detection rate"), group = "BC 1.1 vs BC 1.2",
             n = nrow(Log10counts), n_counts = "genes (all genes in the Spatial assay)", plot_definition = SCATTER_DEF)
), "EDF2", "d")
rm(se, ga, Log10counts, DetRate); gc()

# =============================================================================
# EDF 2e: snRNA QC of the same two sections (BC_1.1, BC_1.2; patient 10 FF)
# Mirrors the patient 10 FF snRNA QC Rmd, chunk "qcplot" (VlnPlot nFeature/nCount; gene_attr scatter).
# The chunk's gene_attr runs on the filtered (nFeature > 250), doublet-removed, merged object, which is
# the deposited patient10_seuratAnnotation.rds; the violins use the same object.
# =============================================================================
p10_ff <- readRDS(file.path(SN_RDS, "breast_cancer", "other", "patient10_seuratAnnotation.rds"))
FILL_SN <- c("BC_1.1" = "#DFB8D7", "BC_1.2" = "#AED6E2")

ga <- gene_attr_tables(p10_ff, "sample", "RNA")
Log10counts <- spread(data = ga[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = ga[, c(1, 3, 4)], key = "dataset", value = "det_rate")

p <- qc_vln(p10_ff, "nFeature_RNA", "sample", FILL_SN, "nFeature single nuclei\nFF-BC") |
  qc_vln(p10_ff, "nCount_RNA", "sample", FILL_SN, "nCount single nuclei\nFF-BC") |
  qc_scatter(Log10counts, "BC_1.1", "BC_1.2", "Log10(UMI counts)\nFF-BC", "BC 1.1", "BC 1.2") |
  qc_scatter(DetRate, "BC_1.1", "BC_1.2", "Detection rate\nFF-BC", "BC 1.1", "BC 1.2")
save_panel(p, "EDF2", "e", "snrna_qc", width = 12, height = 3.5)

write_sd(data.frame(nucleus = colnames(p10_ff), sample = p10_ff$sample,
                    nFeature_RNA = p10_ff$nFeature_RNA, nCount_RNA = p10_ff$nCount_RNA),
         "EDF2", "e", "nfeature_ncount_per_nucleus")
write_sd(ga %>% select(gene, sample = dataset, umi_counts = counts, log10_umi_counts = log10_count,
                       detection_rate = det_rate),
         "EDF2", "e", "gene_log10umi_detection_rate")
write_stats(rbind(
  cor_stats(Log10counts$BC_1.1, Log10counts$BC_1.2, "Log10(UMI counts + 1) per gene, BC_1.1 vs BC_1.2 (snRNA)", "genes"),
  cor_stats(DetRate$BC_1.1, DetRate$BC_1.2, "Detection rate (fraction of nuclei with UMI > 0) per gene, BC_1.1 vs BC_1.2 (snRNA)", "genes")
), "EDF2", "e")
write_n(rbind(
  data.frame(subplot = rep(c("nFeature single nuclei", "nCount single nuclei"), each = 2), group = names(table(p10_ff$sample)),
             n = as.integer(table(p10_ff$sample)), n_counts = "nuclei (post-QC, singlets)", plot_definition = VLN_SEURAT),
  data.frame(subplot = c("Log10(UMI counts)", "Detection rate"), group = "BC_1.1 vs BC_1.2",
             n = nrow(Log10counts), n_counts = "genes (all genes in the RNA assay)", plot_definition = SCATTER_DEF)
), "EDF2", "e")
rm(ga, Log10counts, DetRate); gc()

# =============================================================================
# EDF 2h: genes and UMIs per nucleus across 19 breast / control / reference samples
# Mirrors technical/metrics_comparison.ipynb cells 6, 10 and 11 (build_qc_figure on qc_meta_breast,
# x = sample_id). Prostate, mouse and 10X mouse cohorts are loaded in the notebook but excluded from
# this figure by BREAST_FIGURE_COHORTS, so they are not loaded here.
# Control cohorts are labelled "snRNA Ctrl FFPE" / "snRNA Ctrl FF" (the notebook names them "SIMPlex Ctrl ...").
# =============================================================================
# cell 6 (control cohorts relabelled as above)
COHORT_LEVELS <- c("SIMPlex BC FFPE", "SIMPlex BC FF", "SIMPlex PC FFPE", "SIMPlex Mouse FF",
                   "snRNA Ctrl FFPE", "snRNA Ctrl FF", "snPatho FFPE", "10X FFPE")
COHORT_COLORS <- c(
  "SIMPlex BC FFPE" = "#5B4B8A", "SIMPlex BC FF" = "#7B6BA8", "SIMPlex PC FFPE" = "#7B68EE",
  "SIMPlex Mouse FF" = "#9370DB", "snRNA Ctrl FFPE" = "#E8923A", "snRNA Ctrl FF" = "#F4A460",
  "snPatho FFPE" = "#3A7CA5", "10X FFPE" = "#2E7D6E"
)
TECH_SAMPLE_LABELS <- c(patient6_technical_3x = "patient6_Ctrl_3x", patient4_technical = "patient4_Ctrl",
                        patient10_technical1 = "patient10_rep1_Ctrl", patient10_technical2 = "patient10_rep2_Ctrl")
TECH_SAMPLE_COHORTS <- c(patient6_technical_3x = "snRNA Ctrl FFPE", patient4_technical = "snRNA Ctrl FFPE",
                         patient10_technical1 = "snRNA Ctrl FF", patient10_technical2 = "snRNA Ctrl FF")
TECH_SAMPLES <- names(TECH_SAMPLE_LABELS)

# cell 10
extract_qc_df <- function(obj) {
  md <- obj[[]]
  stopifnot(all(c("cohort", "sample_id", "nFeature_RNA", "nCount_RNA") %in% colnames(md)))
  data.frame(cohort = as.character(md$cohort), sample_id = as.character(md$sample_id),
             nFeature_RNA = as.numeric(md$nFeature_RNA), nCount_RNA = as.numeric(md$nCount_RNA),
             stringsAsFactors = FALSE)
}
qc_frames <- list()

qc <- readRDS(file.path(SN_RDS, "breast_cancer/cross_patient/SIMPlex_breast_allSamples.rds"))
qc$cohort <- "SIMPlex BC FFPE"
qc$sample_id <- paste0("BC_", qc$sample)
qc_frames$breast <- extract_qc_df(qc)
rm(qc); gc()

p10_ff$cohort <- "SIMPlex BC FF"   # object already loaded for EDF 2e
p10_ff$sample_id <- "patient10_FF_18um"
qc_frames$patient10_ff <- extract_qc_df(p10_ff)
rm(p10_ff); gc()

qc_frames$technical <- dplyr::bind_rows(lapply(TECH_SAMPLES, function(s) {
  obj <- readRDS(file.path(SN_RDS, "technical_experiments", paste0(s, "_noDoublets.rds")))
  obj$cohort <- unname(TECH_SAMPLE_COHORTS[s])
  obj$sample_id <- unname(TECH_SAMPLE_LABELS[s])
  extract_qc_df(obj)
}))
gc()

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

tenx <- Read10X_h5(file.path(
  EXT_REFS, "10x_BC_FFPE/320k_scFFPE_16-plex_GEM-X_FLEX_BreastCancer1_BC7-8_count_sample_filtered_feature_bc_matrix.h5"))
tenx <- CreateSeuratObject(counts = tenx)
tenx$cohort <- "10X FFPE"
tenx$sample_id <- "10X FFPE BC"
qc_frames$tenx_bc <- extract_qc_df(tenx)
rm(tenx); gc()

qc_meta_breast <- dplyr::bind_rows(qc_frames)
rm(qc_frames)
qc_meta_breast$cohort <- factor(qc_meta_breast$cohort, levels = COHORT_LEVELS)

# cell 11: theme, ordering, 99th-percentile violin truncation, median labels (functions as in the notebook)
theme_pub <- function() {
  theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          strip.background = element_rect(fill = "grey95", color = NA), strip.text = element_text(face = "bold"),
          legend.position = "bottom", plot.title = element_text(face = "bold", size = 10),
          axis.title = element_text(size = 10))
}
legend_theme_side <- function() {
  theme(legend.position = "right", legend.box = "vertical",
        legend.background = element_rect(fill = "white", color = NA), legend.key.size = grid::unit(0.35, "cm"),
        legend.text = element_text(size = 7.5), legend.title = element_text(size = 8.5, face = "bold"),
        plot.margin = margin(5, 6, 5, 5, "pt"))
}
VIOLIN_PCTL_CAP <- 0.99
truncate_violin <- function(df, metric, x_col, p = VIOLIN_PCTL_CAP) {
  df %>% group_by(.data[[x_col]]) %>%
    filter(.data[[metric]] <= stats::quantile(.data[[metric]], p, na.rm = TRUE)) %>% ungroup()
}
plot_qc_violin <- function(df, metric, ylab, x_levels, log_y = FALSE, show_legend = FALSE) {
  d <- df %>% mutate(x = factor(sample_id, levels = x_levels))
  d_plot <- truncate_violin(d, metric, "x")
  stats <- d %>% group_by(x, cohort) %>% summarise(median = median(.data[[metric]], na.rm = TRUE), .groups = "drop") %>%
    left_join(summarise(group_by(d_plot, x), y_top = max(.data[[metric]], na.rm = TRUE), .groups = "drop"), by = "x") %>%
    mutate(label = format(round(median), big.mark = ","))
  p <- ggplot(d_plot, aes(x = x, y = .data[[metric]], fill = cohort)) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.2, color = "grey40", alpha = 0.88) +
    geom_boxplot(width = 0.07, outlier.shape = NA, fill = "white", color = "grey20", linewidth = 0.3) +
    scale_fill_manual(values = COHORT_COLORS, name = "Cohort") +
    labs(x = NULL, y = ylab) +
    coord_cartesian(clip = "off") +
    theme_pub() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7))
  p <- if (log_y) {
    p + scale_y_log10(labels = function(x) format(x, scientific = FALSE, big.mark = ","),
                      expand = expansion(mult = c(0.02, 0.06)))
  } else {
    p + scale_y_continuous(expand = expansion(mult = c(0.02, 0.06)))
  }
  p <- p + geom_text(data = stats, aes(x = x, y = y_top, label = label), inherit.aes = FALSE,
                     size = 2.6, color = "grey10", lineheight = 0.75, vjust = -0.12)
  if (show_legend) p + legend_theme_side() else p + guides(fill = "none")
}

# build_qc_figure(x_var = "sample_id"): x ordered by ascending median genes per sample
x_levels <- qc_meta_breast %>% group_by(sample_id) %>%
  summarise(median_genes = median(nFeature_RNA, na.rm = TRUE), .groups = "drop") %>%
  arrange(median_genes) %>% pull(sample_id) %>% as.character()
qc_meta_breast$x <- factor(qc_meta_breast$sample_id, levels = x_levels)

p_violins <- plot_qc_violin(qc_meta_breast, "nFeature_RNA", "Genes per nucleus", x_levels) |
  plot_qc_violin(qc_meta_breast, "nCount_RNA", "UMI counts per nucleus", x_levels, log_y = TRUE, show_legend = TRUE)
save_panel(p_violins, "EDF2", "h", "genes_umis_per_nucleus", width = 14, height = 5)

# build_qc_figure: nuclei per sample bars and cumulative distributions (drawn as separate panels)
counts_df <- qc_meta_breast %>% count(x, cohort, name = "N")
p_counts <- ggplot(counts_df, aes(x = x, y = N, fill = cohort)) +
  geom_col(color = "grey25", linewidth = 0.25, width = 0.85) +
  geom_text(aes(label = format(N, big.mark = ",")), vjust = -0.35, size = 2.8) +
  scale_fill_manual(values = COHORT_COLORS, name = "Cohort") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Nuclei per sample") +
  coord_cartesian(clip = "off") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7)) +
  legend_theme_side()
save_panel(p_counts, "EDF2", "h", "nuclei_per_sample", width = 14, height = 4)

p_ecdf <- (ggplot(qc_meta_breast, aes(x = nFeature_RNA, color = cohort)) +
             stat_ecdf(linewidth = 0.65) +
             scale_color_manual(values = COHORT_COLORS, name = "Cohort") +
             labs(x = "Genes per nucleus", y = "Cumulative proportion") +
             theme_pub() + legend_theme_side()) |
  (ggplot(qc_meta_breast, aes(x = nCount_RNA, color = cohort)) +
     stat_ecdf(linewidth = 0.65) +
     scale_color_manual(values = COHORT_COLORS, guide = "none") +
     scale_x_log10(labels = function(x) format(x, scientific = FALSE, big.mark = ",")) +
     labs(x = "UMI counts per nucleus", y = "Cumulative proportion") +
     theme_pub())
save_panel(p_ecdf, "EDF2", "h", "cumulative_genes_umis", width = 14, height = 3.5)

qc_meta_breast <- qc_meta_breast %>% group_by(sample_id) %>%
  mutate(in_violin_nFeature = nFeature_RNA <= stats::quantile(nFeature_RNA, VIOLIN_PCTL_CAP),
         in_violin_nCount = nCount_RNA <= stats::quantile(nCount_RNA, VIOLIN_PCTL_CAP)) %>%
  ungroup() %>% mutate(x_order = as.integer(x)) %>% arrange(x_order)
write_sd(qc_meta_breast %>% select(x_order, sample_id, cohort, nFeature_RNA, nCount_RNA, in_violin_nFeature, in_violin_nCount),
         "EDF2", "h", "nfeature_ncount_per_nucleus")
write_sd(qc_meta_breast %>% group_by(x_order, sample_id, cohort) %>%
           summarise(n_nuclei = n(), median_genes = median(nFeature_RNA), median_UMIs = median(nCount_RNA),
                     p99_genes = unname(stats::quantile(nFeature_RNA, VIOLIN_PCTL_CAP)),
                     p99_UMIs = unname(stats::quantile(nCount_RNA, VIOLIN_PCTL_CAP)), .groups = "drop"),
         "EDF2", "h", "per_sample_summary")
write_n(qc_meta_breast %>% count(x_order, sample_id, cohort, name = "n") %>%
          mutate(n_counts = "nuclei (post-QC object; all used for medians, nuclei counts and cumulative distributions)",
                 plot_definition = paste(
                   "violins: geom_violin(scale = 'width', trim = TRUE) + geom_boxplot(width = 0.07, outlier.shape = NA),",
                   "both drawn from nuclei <= 99th percentile of that metric within the sample; number above each violin =",
                   "median over all nuclei of the sample (rounded); UMI axis log10; x ordered by ascending median genes.",
                   "nuclei_per_sample: n per sample (per_sample_summary.csv). cumulative_genes_umis: stat_ecdf per cohort",
                   "over all nuclei (per-nucleus CSV), UMI axis log10")),
        "EDF2", "h")
rm(qc_meta_breast, counts_df, p_violins, p_counts, p_ecdf); gc()

# =============================================================================
# EDF 4: prostate SIMPlex, patients 10 and 20 (Visium HD sections)
# integrative_prostate.ipynb cell 6: load the per-patient annotated objects
# =============================================================================
spl_paths <- list(
  "pt10" = list(path = paste0(SN_RDS, "/prostate_cancer/pt10_HD_seuratAnnotation.rds"), subtype = "NA"),
  "pt20" = list(path = paste0(SN_RDS, "/prostate_cancer/pt20_HD_seuratAnnotation.rds"), subtype = "NA")
)
IDENTITY <- c(pt10 = "Prostate_HD_pat10", pt20 = "Prostate_HD_pat20")
PATIENT_TITLE <- c(pt10 = "Prostate Patient 10", pt20 = "Prostate Patient 20")
spls <- list()
for (splname in names(spl_paths)) {
  spl <- readRDS(spl_paths[[splname]]$path)
  spl@meta.data$sample <- splname
  spl@meta.data$subtype <- spl_paths[[splname]]$subtype
  DefaultAssay(spl) <- "RNA"
  spl[["SCT"]] <- NULL   # not used by any step below (all steps run on the RNA assay)
  spls[[splname]] <- spl
}
rm(spl)

# ---- EDF 4a, 4b: nuclei per patient and genes / UMIs per nucleus -----------
# Nuclei filter for these two panels: nFeature_RNA > 200. The deposited objects keep nuclei with
# nFeature_RNA > 50 (qc_doubletRemoval.ipynb); this stricter cut is applied here explicitly.
# Source data give counts and summaries for both sets (all deposited nuclei, nFeature_RNA > 200).
MIN_FEATURES_EDF4AB <- 200
pc_meta <- dplyr::bind_rows(lapply(names(spls), function(s) {
  data.frame(nucleus = colnames(spls[[s]]), patient = s, identity = IDENTITY[[s]],
             nFeature_RNA = spls[[s]]$nFeature_RNA, nCount_RNA = spls[[s]]$nCount_RNA)
}))
pc_meta$nFeature_gt200 <- pc_meta$nFeature_RNA > MIN_FEATURES_EDF4AB
pc_filt <- filter(pc_meta, nFeature_gt200)

n_per_patient <- pc_meta %>% group_by(patient, identity) %>%
  summarise(n_nuclei_deposited = n(), n_nuclei_nFeature_gt200 = sum(nFeature_gt200), .groups = "drop")
p <- ggplot(n_per_patient, aes(x = identity, y = n_nuclei_nFeature_gt200)) +
  geom_col(fill = COLS_ASSAYS[1], colour = "black", linewidth = 0.8, width = 0.7) +
  geom_text(aes(label = n_nuclei_nFeature_gt200), vjust = -0.3) +
  labs(x = NULL, y = "Number of analyzed nuclei") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_panel(p, "EDF4", "a", "nuclei_per_patient", width = 2.5, height = 4)
write_sd(n_per_patient, "EDF4", "a", "nuclei_per_patient")
write_n(n_per_patient %>% transmute(identity, n = n_nuclei_nFeature_gt200,
                                    n_counts = "nuclei with nFeature_RNA > 200 (bar height)",
                                    n_deposited = n_nuclei_deposited,
                                    plot_definition = "geom_col; label = number of nuclei"),
        "EDF4", "a")

# Violins: Seurat::VlnPlot (pt.size = 0) by patient identity; number above each violin = median per patient
pc_obj <- merge(x = spls[[1]], y = spls[-1])
pc_obj <- subset(pc_obj, subset = nFeature_RNA > MIN_FEATURES_EDF4AB)
Idents(pc_obj) <- factor(unname(IDENTITY[pc_obj$sample]), levels = unname(IDENTITY))
med_labels <- pc_filt %>% group_by(identity) %>%
  summarise(nFeature_RNA_median = median(nFeature_RNA), nFeature_RNA_max = max(nFeature_RNA),
            nCount_RNA_median = median(nCount_RNA), nCount_RNA_max = max(nCount_RNA), .groups = "drop")
vln_median <- function(feature) {
  lab <- data.frame(identity = med_labels$identity,
                    y = med_labels[[paste0(feature, "_max")]],
                    label = round(med_labels[[paste0(feature, "_median")]]))
  VlnPlot(pc_obj, features = feature, pt.size = 0) + NoLegend() +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    geom_text(data = lab, aes(x = identity, y = y, label = label), inherit.aes = FALSE, vjust = -1, size = 2.5)
}
p <- vln_median("nFeature_RNA") | vln_median("nCount_RNA")
save_panel(p, "EDF4", "b", "genes_umis_per_nucleus", width = 6, height = 4)
rm(pc_obj); gc()

write_sd(pc_meta, "EDF4", "b", "nfeature_ncount_per_nucleus")
summ <- function(d, set) d %>% group_by(patient, identity) %>%
  summarise(nuclei_set = set, n_nuclei = n(),
            mean_nFeature_RNA = mean(nFeature_RNA), median_nFeature_RNA = median(nFeature_RNA),
            mean_nCount_RNA = mean(nCount_RNA), median_nCount_RNA = median(nCount_RNA), .groups = "drop")
write_sd(rbind(summ(pc_meta, "all deposited nuclei"), summ(pc_filt, "nuclei with nFeature_RNA > 200")),
         "EDF4", "b", "per_patient_summary")
write_n(n_per_patient %>% transmute(identity, n = n_nuclei_nFeature_gt200,
                                    n_counts = "nuclei with nFeature_RNA > 200 (drawn)",
                                    n_deposited = n_nuclei_deposited,
                                    plot_definition = paste(VLN_SEURAT, "; number above each violin = median per patient",
                                                            "(nuclei with nFeature_RNA > 200); means in per_patient_summary.csv")),
        "EDF4", "b")
rm(pc_meta, pc_filt, n_per_patient, med_labels); gc()

# ---- EDF 4c: per-patient UMAPs of the deposited objects, coloured by predicted.id ----
# Stored umap reduction and predicted.id labels of each deposited object (all deposited nuclei).
PRED_LEVELS <- c("B-cells", "CAFs", "Cancer Epithelial", "Endothelial", "Myeloid", "Normal Epithelial",
                 "Plasmablasts", "PVL", "T-cells")   # alphabetical, case-insensitive
umap_c <- lapply(names(spls), function(s) {
  o <- spls[[s]]
  o$predicted.id <- factor(o$predicted.id, levels = PRED_LEVELS)
  DimPlot(o, reduction = "umap", group.by = "predicted.id", label = TRUE, label.size = 2.5) +
    labs(subtitle = PATIENT_TITLE[[s]])
})
save_panel(wrap_plots(umap_c, ncol = 2), "EDF4", "c", "umap_per_patient", width = 13, height = 5.5)
umap_c_df <- dplyr::bind_rows(lapply(names(spls), function(s) {
  e <- Embeddings(spls[[s]], "umap")
  data.frame(nucleus = rownames(e), patient = s, UMAP_1 = e[, 1], UMAP_2 = e[, 2],
             predicted.id = spls[[s]]$predicted.id)
}))
write_sd(umap_c_df, "EDF4", "c", "umap_per_patient")
write_n(umap_c_df %>% count(patient, predicted.id, name = "n") %>%
          mutate(n_counts = "nuclei (all deposited nuclei)", plot_definition = "Seurat::DimPlot of the stored umap reduction"),
        "EDF4", "c")
rm(umap_c, umap_c_df); gc()

# ---- EDF 4d, 4e: epithelial integration and subclustering ------------------
# integrative_prostate.ipynb cells 6 (merge) and 8 (DefaultAssay; normalisation of all nuclei)
merged <- merge(x = spls[[1]], y = spls[-1])
rm(spls); gc()
DefaultAssay(merged) <- "RNA"
merged <- NormalizeData(merged)   # cell 8 (its HVG/PCA/UMAP/Harmony of all nuclei only feed plots not shown here)

# cell 39
merged.epi <- subset(merged, subset = seuratAnnotation_major == "Epithelial")

# cell 40 (the pre-integration RunUMAP is kept: it resets the RNG state that RunHarmony then uses)
set.seed(1)
merged.epi <- merged.epi %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA() %>%
  RunUMAP(dims = 1:30)
int <- merged.epi %>%
  RunHarmony("sample", plot_convergence = FALSE, theta = 0)
int <- RunUMAP(int, dims = 1:30, reduction = "harmony")
rm(merged.epi); gc()

# cell 42 (clustering uses FindNeighbors' default reduction, "pca")
set.seed(1)
int <- FindNeighbors(int, dims = 1:30)
for (res in c(0.1, 0.25, .5, 0.8, 1, 1.25)) {
  int <- FindClusters(int, resolution = res, algorithm = 1, verbose = FALSE)
}
# cells 44, 45 (renamed = FALSE): clusters at resolution 0.5
int@meta.data$seurat_clusters <- int@meta.data$RNA_snn_res.0.5
Idents(int) <- "seurat_clusters"

# EDF 4d: cell 45 DimPlot, sample and cluster views
p <- DimPlot(int, reduction = "umap", group.by = c("sample", "seurat_clusters"), ncol = 1, label = TRUE, raster = FALSE)
save_panel(p, "EDF4", "d", "epithelial_integration_umap", width = 5.5, height = 9)
e <- Embeddings(int, "umap")
write_sd(data.frame(nucleus = rownames(e), patient = int$sample, seurat_cluster = int$seurat_clusters,
                    umap_1 = e[, 1], umap_2 = e[, 2]),
         "EDF4", "d", "epithelial_integration_umap")
write_n(int@meta.data %>% count(sample, seurat_clusters, name = "n") %>% rename(patient = sample) %>%
          mutate(n_counts = "epithelial nuclei (seuratAnnotation_major == 'Epithelial', all deposited nuclei)",
                 plot_definition = "Seurat::DimPlot of the Harmony-based UMAP; clusters: Louvain, resolution 0.5"),
        "EDF4", "d")
rm(e)

# cell 49: cluster labels back onto all nuclei
int$renamed_clusters <- paste0("Epithelial_", int$seurat_clusters)
renamed_clusters <- int$renamed_clusters
names(renamed_clusters) <- Cells(int)
merged$epi_clusters_integrated <- NA
merged$epi_clusters_integrated[names(renamed_clusters)] <- renamed_clusters
merged$seuratAnnotation_major_epiInt <- as.character(merged$seuratAnnotation_major)
merged$seuratAnnotation_major_epiInt[merged$seuratAnnotation_major == "Epithelial"] <-
  merged$epi_clusters_integrated[merged$seuratAnnotation_major == "Epithelial"]
merged$seuratAnnotation_major_epiInt <- factor(merged$seuratAnnotation_major_epiInt)

# EDF 4e: cell 65, patient composition of each epithelial cluster
obj_meta <- merged@meta.data %>% filter(seuratAnnotation_major %in% c("Epithelial"))
plot_data <- obj_meta %>%
  dplyr::count(seuratAnnotation_major_epiInt, sample) %>%
  dplyr::group_by(seuratAnnotation_major_epiInt) %>%
  dplyr::mutate(percentage = n / sum(n) * 100)
p <- ggplot(plot_data, aes(x = seuratAnnotation_major_epiInt, y = percentage, fill = sample)) +
  geom_bar(stat = "identity") +
  labs(x = "Subpopulations", y = "Percentage", fill = "Patient") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_panel(p, "EDF4", "e", "epithelial_cluster_patient_percentage", width = 5, height = 5)
write_sd(plot_data %>% ungroup() %>%
           rename(subpopulation = seuratAnnotation_major_epiInt, patient = sample, n_nuclei = n),
         "EDF4", "e", "epithelial_cluster_patient_percentage")
write_n(obj_meta %>% count(sample, name = "n") %>% rename(patient = sample) %>%
          mutate(n_counts = "epithelial nuclei (all deposited nuclei)",
                 plot_definition = "stacked geom_bar(stat = 'identity'); percentage = n(cluster, patient) / n(cluster) * 100; per-cluster n in the percentage CSV"),
        "EDF4", "e")
rm(int, obj_meta, plot_data, renamed_clusters); gc()

# ---- EDF 4f: NNLS deconvolution of the epithelial clusters onto Visium HD --------
# integrative_prostate.ipynb cell 51: semla RunNNLS per section on the 16 um bins, single-nucleus
# reference = all nuclei labelled by seuratAnnotation_major_epiInt. ScaleData() of the HD object
# (all genes x all bins, dense) is skipped: RunNNLS reads only the "data" slot, so it does not change
# the result. Only the deconvolution assay is kept before merging the sections.
HD_RESOLUTION <- "016um"
EPI_FEATURES_4F <- c("Epithelial-8", "Epithelial-4", "Epithelial-2")
DefaultAssay(merged) <- "RNA"
merged <- FindVariableFeatures(merged, nfeatures = 5000)
vis_list <- list()
for (sample in unique(merged$sample)) {
  vis <- readRDS(paste0(SPATIAL_RDS, "/prostate_cancer/", sample, "_visHD.rds"))
  vis <- SubsetSTData(vis, expression = resolution == HD_RESOLUTION)
  gc()
  DefaultAssay(vis) <- "Spatial"
  vis <- vis |>
    NormalizeData() |>
    FindVariableFeatures(nfeatures = nrow(vis))
  vis <- RunNNLS(vis, singlecell_object = merged, spatial_assay = "Spatial", singlecell_assay = "RNA",
                 groups = "seuratAnnotation_major_epiInt", slot = "data", assay_name = "major_integrated_Epithelial")
  DefaultAssay(vis) <- "major_integrated_Epithelial"
  vis[["Spatial"]] <- NULL
  vis_list[[sample]] <- vis
  rm(vis); gc()
}
rm(merged); gc()
mergedVis <- MergeSTData(vis_list[[1]], vis_list[-1])
rm(vis_list); gc()
DefaultAssay(mergedVis) <- "major_integrated_Epithelial"

p <- MapFeatures(mergedVis, features = EPI_FEATURES_4F, colors = viridis::turbo(11), label_by = "sample_id",
                 pt_size = 0.35, override_plot_dims = TRUE, scale = "shared")
save_panel(p, "EDF4", "f", "epithelial_cluster_deconvolution_hd", width = 12, height = 8)

props <- t(as.matrix(GetAssayData(mergedVis, assay = "major_integrated_Epithelial", slot = "data")[EPI_FEATURES_4F, ]))
coords <- GetStaffli(mergedVis)@meta_data
write_sd(data.frame(bin = rownames(props), sample_id = mergedVis$sample_id, resolution = HD_RESOLUTION,
                    pxl_col = coords$pxl_col_in_fullres, pxl_row = coords$pxl_row_in_fullres,
                    props, check.names = FALSE),
         "EDF4", "f", "epithelial_cluster_proportions_per_bin")
write_n(mergedVis@meta.data %>% count(sample_id, name = "n") %>%
          mutate(n_counts = "Visium HD 16 um bins",
                 plot_definition = paste("semla::RunNNLS proportions (reference: all prostate nuclei, labels =",
                                         "major type with epithelial clusters); semla::MapFeatures, turbo colours,",
                                         "colour scale shared between sections")),
        "EDF4", "f")
rm(mergedVis, props, coords); gc()

session_info("02_qc_prostate")
