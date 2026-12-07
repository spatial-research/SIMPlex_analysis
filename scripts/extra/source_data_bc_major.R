# Source Data for the breast cancer major-level analyses
# (published Fig. 1d, 1f, 1g, 1h; Extended Data Fig. 5c, 6b, 6c, 6d, 7b, 7c, 7d).
# Output file names and comments below use the analysis labels; resources/source_data_panel_map.csv maps them to the published panels.
# Mirrors scripts/jupyter/breast_cancer/analysis_majorLevel.ipynb (cell numbers = 0-based
# positions in the notebook JSON) and runs from the deposited data only.
# Run from the repo root: Rscript scripts/extra/source_data_bc_major.R
# Not graphs (no source data): published Fig. 1e, 1f maps, 1i, Extended Data Fig. 5d, 6a, 6e, 7a, 7e, 7f, 7g (HD bin-size maps).
suppressMessages({library(Seurat); library(semla); library(dplyr); library(tidyr)})
source(here::here("config.R"))

out_dir <- here::here("data/source_data/panels")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
wcsv <- function(df, name) write.csv(df, file.path(out_dir, name), row.names = FALSE)
# Heatmap panels (published Fig. 1g, Extended Data Fig. 6c, 7b) show Spearman coefficients only and report no test:
# their tables keep the descriptive columns (no test, P or correction; spots are not independent observations).
descr <- function(d) d %>% select(panel, assay, reference, comparison, n, n_counts, rho) %>%
  mutate(note = "Spearman correlation coefficient, descriptive (the figure reports no test)")

# Box plot definition used by the notebook (ggplot2::geom_boxplot defaults; cells 61, 67, 106)
box_def <- paste("geom_boxplot defaults: centre line = median, hinges = 25th/75th percentiles,",
                 "whiskers to the most extreme value within 1.5 x IQR of the hinges;",
                 "outlier.shape = NA (outliers not drawn as such; every value is drawn as a jittered point)")

# ---------------------------------------------------------------------------------------
# 1. Visium (standard 55 um) merged object -> small spot-level tables
# The notebook builds `mergedVis` with MergeSTData() from per-section `<sample>_3decon.rds`
# (cells 39/49). Those per-section objects are not deposited; the deposited merged object
# VISIUM_breast_allSamples.rds is that `mergedVis` (8 sections, cell 69 saveRDS) and is used
# directly. Barcode suffix "-N" = section index; per-section barcodes end in "-1".
# ---------------------------------------------------------------------------------------
mergedVis <- readRDS(file.path(SPATIAL_RDS, "breast_cancer/cross_patient/VISIUM_breast_allSamples.rds"))
assays <- c("patspec_major_map", "control_major_map", "garvan_major_map")
# FetchData(mergedVis, rownames(mergedVis)) with DefaultAssay = assay returns the "data" layer (cells 59, 63, 104)
decon <- lapply(setNames(assays, assays), function(a) t(as.matrix(GetAssayData(mergedVis, assay = a, layer = "data"))))
module_mat <- t(as.matrix(GetAssayData(mergedVis, assay = "celltype_modules_UCell", layer = "data")))
colnames(module_mat) <- gsub("-markers-UCell$", "", colnames(module_mat))
meta <- data.frame(spot = colnames(mergedVis), sample_id = mergedVis$sample_id,
                   barcode = sub("-[0-9]+$", "-1", colnames(mergedVis)))
rm(mergedVis); invisible(gc())

assay_labels <- c(control_major_map = "Technical Control", garvan_major_map = "BC Atlas", patspec_major_map = "SIMPlex")

# Spearman matrix + per-pair cor.test (asymptotic t approximation; n = spots)
cor_with_stats <- function(d1, d2, assay, panel) {
  m <- cor(d1, d2, method = "spearman")
  st <- expand.grid(deconvolved_celltype = colnames(d1), reference_label = colnames(d2), stringsAsFactors = FALSE)
  st <- bind_rows(lapply(seq_len(nrow(st)), function(i) {
    ct <- suppressWarnings(cor.test(d1[, st$deconvolved_celltype[i]], d2[, st$reference_label[i]], method = "spearman", exact = FALSE))
    data.frame(panel = panel, assay = assay, reference = assay_labels[[assay]],
               comparison = paste(st$deconvolved_celltype[i], "vs", st$reference_label[i]),
               n = nrow(d1), n_counts = "Visium spots (whole cohort, pooled)",
               test = "Spearman correlation (cor.test, exact = FALSE: t approximation)", sidedness = "two-sided",
               multiple_comparison_correction = "none",
               rho = unname(ct$estimate), statistic_S = unname(ct$statistic), df = NA, ci95 = "not available for Spearman in cor.test",
               p_raw = ct$p.value, p_adjusted = NA)
  }))
  list(mat = m, stats = st)
}

# ---------------------------------------------------------------------------------------
# Fig. 2e / EDF 7b: whole-cohort SCC deconvolution vs UCell marker modules (cell 59)
# ---------------------------------------------------------------------------------------
custom_order_data1 <- c("B-cells", "T-cells", "Plasmablasts", "Myeloid", "Epithelial", "CAFs", "Endothelial", "PVL")
custom_order_data2 <- c("bcell", "tcell", "plasmablast", "myeloid", "epithelial", "fibroblast", "endothelial", "pvl")
cors_ucell <- list(); stats_ucell <- list()
for (assay in assays) {
  data1 <- decon[[assay]]
  data2 <- module_mat
  # Exclude adipocytes
  data1 <- data1[, !grepl("Adipocyte", colnames(data1))]
  data2 <- data2[, !grepl("Adipocyte", colnames(data2))]
  data1 <- data1[, custom_order_data1, drop = FALSE]
  data2 <- data2[, custom_order_data2, drop = FALSE]
  r <- cor_with_stats(data1, data2, assay, "UCell")
  cors_ucell[[assay]] <- r$mat; stats_ucell[[assay]] <- r$stats
}
heat_long <- function(m, assay_id) {
  as.data.frame(as.table(m), stringsAsFactors = FALSE) %>%
    setNames(c("deconvolved_celltype", "reference_label", "spearman_rho")) %>%
    mutate(assay = assay_id, reference = assay_labels[[assay_id]], n_spots = nrow(meta), .before = 1)
}
# Cell 59 draws these with heatmap3(symm = TRUE, scale = "none"); heatmap3 only transposes the
# matrix before image() when (!symm || scale != "none"), so the drawn heatmap is t(SCC):
# rows are marker modules and columns are deconvolved cell types. The published figures (Fig. 1g,
# Extended Data Fig. 7b) label the axes and tick labels accordingly.
# plot_row_label / plot_column_label give each value's position in the heatmap.
ucell_long <- function(m, assay_id) {
  heat_long(m, assay_id) %>% rename(marker_module = reference_label) %>%
    mutate(plot_row_label = marker_module, plot_column_label = deconvolved_celltype)
}
correspondences <- list("B-cells" = "bcell", "T-cells" = "tcell", "Plasmablasts" = "plasmablast", "Myeloid" = "myeloid",
                        "Epithelial" = "epithelial", "CAFs" = "fibroblast", "Endothelial" = "endothelial", "PVL" = "pvl")
# Fig. 2e = SIMPlex (patient-specific, patspec_major_map)
wcsv(ucell_long(cors_ucell$patspec_major_map, "patspec_major_map"), "Fig2_e_scc_decon_vs_UCell.csv")
wcsv(descr(mutate(stats_ucell$patspec_major_map, panel = "Fig2_e")), "Fig2_e_stats.csv")
# EDF 7b = Technical SIMPlex (pooled, excluding matching patient = control_major_map) and BC Atlas
wcsv(bind_rows(ucell_long(cors_ucell$control_major_map, "control_major_map"),
               ucell_long(cors_ucell$garvan_major_map, "garvan_major_map")),
     "EDF7_b_scc_decon_vs_UCell.csv")
wcsv(descr(bind_rows(stats_ucell$control_major_map, stats_ucell$garvan_major_map) %>% mutate(panel = "EDF7_b")), "EDF7_b_stats.csv")

# EDF 7c: summary = SCC of each cell type with its matching module (cell 61)
summ_df <- function(cors, correspondences, label_col) {
  bind_rows(lapply(names(cors), function(assay) {
    cor_matrix <- cors[[assay]]
    vals <- sapply(names(correspondences), function(celltype) {
      modules <- correspondences[[celltype]]
      valid_modules <- modules[modules %in% colnames(cor_matrix)]
      mean(cor_matrix[celltype, valid_modules], na.rm = TRUE)
    })
    data.frame(assay = assay, reference = assay_labels[[assay]], CellType = names(correspondences),
               matched_label = sapply(correspondences, paste, collapse = " + "), Correlation = unname(vals),
               n_spots_per_SCC = nrow(meta))
  }))
}
edf7c <- summ_df(cors_ucell, correspondences)
wcsv(edf7c, "EDF7_c_summary_scc_decon_vs_UCell.csv")
wcsv(data.frame(panel = "EDF7_c", n_points_per_box = 8, n_points_counts = "cell types (one whole-cohort SCC each; Adipocytes excluded)",
                n_spots_per_SCC = nrow(meta), n_sections = length(unique(meta$sample_id)), box_definition = box_def),
     "EDF7_c_n.csv")

# ---------------------------------------------------------------------------------------
# Fig. 2f / EDF 7d: per-section SCC of each cell type with its module (cell 63),
# paired Wilcoxon signed-rank + BH (cell 65), significance symbols (cell 67)
# ---------------------------------------------------------------------------------------
celltypes <- names(correspondences)
cor_list <- list()
for (assay in c("control_major_map", "garvan_major_map", "patspec_major_map")) {
  deconv_mat <- decon[[assay]]
  sample_ids <- meta$sample_id
  for (sid in unique(sample_ids)) {
    idx <- which(sample_ids == sid)
    cor_mat <- suppressWarnings(cor(deconv_mat[idx, , drop = FALSE], module_mat[idx, , drop = FALSE],
                                    method = "spearman", use = "pairwise.complete.obs"))
    vals <- sapply(celltypes, function(ct) {
      mod <- correspondences[[ct]]
      if (ct %in% rownames(cor_mat) && mod %in% colnames(cor_mat)) cor_mat[ct, mod] else NA_real_
    })
    cor_list[[length(cor_list) + 1]] <- data.frame(sample_id = sid, Assay = assay, CellType = celltypes,
                                                   Correlation = as.numeric(vals), n_spots = length(idx))
  }
}
correlation_df <- bind_rows(cor_list)

# cell 65 with conf.int = TRUE added (does not change P; adds V, pseudomedian and its 95% CI)
pairs <- list(SIMPlex_vs_Ref = c("patspec_major_map", "garvan_major_map"),
              SIMPlex_vs_Ctrl = c("patspec_major_map", "control_major_map"),
              Ref_vs_Ctrl = c("garvan_major_map", "control_major_map"))
wide <- correlation_df %>% select(-n_spots) %>% pivot_wider(names_from = Assay, values_from = Correlation)
wil <- bind_rows(lapply(names(pairs), function(cmp) {
  bind_rows(lapply(celltypes, function(ct) {
    w <- wide[wide$CellType == ct, ]
    x <- w[[pairs[[cmp]][1]]]; y <- w[[pairs[[cmp]][2]]]
    t <- wilcox.test(x, y, paired = TRUE, conf.int = TRUE)
    data.frame(CellType = ct, comparison_id = cmp,
               comparison = paste(assay_labels[[pairs[[cmp]][1]]], "vs", assay_labels[[pairs[[cmp]][2]]]),
               n = sum(!is.na(x) & !is.na(y)), n_counts = "Visium sections (paired SCCs, one per section)",
               test = "Wilcoxon signed-rank, paired (wilcox.test, exact)", sidedness = "two-sided",
               statistic_V = unname(t$statistic), df = NA,
               effect_size_pseudomedian_difference = unname(t$estimate),
               ci95_low = t$conf.int[1], ci95_high = t$conf.int[2], p_raw = t$p.value)
  })) %>% mutate(p_BH = p.adjust(p_raw, method = "BH"))   # BH within each comparison across the 8 cell types (cell 65)
})) %>% mutate(
  multiple_comparison_correction = "Benjamini-Hochberg across the 8 cell types, separately for each of the 3 reference pairs",
  symbol = case_when(p_BH < 0.001 ~ "***", p_BH < 0.01 ~ "**", p_BH < 0.05 ~ "*", p_BH < 0.10 ~ "·", TRUE ~ "ns"),
  symbol_thresholds = "on BH-adjusted P: *** < 0.001, ** < 0.01, * < 0.05, · < 0.10, ns not drawn",
  box_definition = box_def)

per_section <- correlation_df %>% mutate(reference = assay_labels[Assay], .after = Assay) %>%
  rename(assay = Assay, spearman_rho = Correlation)
wcsv(filter(per_section, CellType %in% c("T-cells", "Endothelial")), "Fig2_f_scc_per_section.csv")
wcsv(filter(wil, CellType %in% c("T-cells", "Endothelial")), "Fig2_f_stats.csv")
wcsv(per_section, "EDF7_d_scc_per_section.csv")
wcsv(wil, "EDF7_d_stats.csv")

# ---------------------------------------------------------------------------------------
# Histopathology annotation (cells 81, 85, 87, 92): the per-section CSVs in HISTO_DIR are
# added as metadata columns epithelial/immune/stroma/additional (AddMetaData matches by
# barcode; missing barcodes and "" become NA). Done here on a data.frame per section.
# The deposited object's own annotation columns (two naming schemes) are NOT used: the
# notebook overwrites them with these CSVs.
# ---------------------------------------------------------------------------------------
samples_pathAnno <- setdiff(unique(meta$sample_id), "patient2_55um")
types <- c("epithelial", "immune", "stroma", "additional")
for (type in types) meta[[type]] <- NA_character_
for (sample in samples_pathAnno) {
  idx <- which(meta$sample_id == sample)
  for (type in types) {
    annot <- read.csv(file.path(HISTO_DIR, sample, paste0(type, ".csv")))
    annot[annot == ""] <- NA
    meta[[type]][idx] <- as.character(annot[[type]][match(meta$barcode[idx], annot$Barcode)])
  }
}
for (type in types) meta[[paste0(type, "_simplified")]] <- ifelse(!is.na(meta[[type]]), type, NA)
meta$stroma_simplified_filtered <- ifelse(!is.na(meta$stroma_simplified) & is.na(meta$epithelial), meta$stroma_simplified, NA)
meta$immune_simplified_filtered <- ifelse(!is.na(meta$immune_simplified) & is.na(meta$stroma_simplified), meta$immune_simplified, NA)
meta$annot_reworked_simplified <- ifelse(!is.na(meta$epithelial_simplified), "Epithelial",
                                   ifelse(!is.na(meta$stroma_simplified_filtered), "Stroma",
                                   ifelse(!is.na(meta$immune_simplified_filtered), "Immune", NA)))
keep <- !is.na(meta$annot_reworked_simplified)   # mergedVis_pathAnno (cell 92)

# ---------------------------------------------------------------------------------------
# Fig. 2c: mean deconvolved proportion per histopathology label (cell 98, AverageExpression)
# ---------------------------------------------------------------------------------------
pa <- CreateSeuratObject(counts = CreateAssayObject(data = t(decon$patspec_major_map[keep, ])), assay = "patspec_major_map",
                         meta.data = data.frame(annot_reworked_simplified = meta$annot_reworked_simplified[keep], row.names = meta$spot[keep]))
for (a in c("garvan_major_map", "control_major_map")) pa[[a]] <- CreateAssayObject(data = t(decon[[a]][keep, ]))
features <- c("Epithelial", "CAFs", "T-cells", "B-cells", "Plasmablasts", "Myeloid", "Endothelial", "PVL", "Adipocytes")
avg <- suppressWarnings(AverageExpression(pa, features = features, group.by = "annot_reworked_simplified", slot = "data",
                                          assays = c("patspec_major_map", "garvan_major_map", "control_major_map")))
n_lab <- table(meta$annot_reworked_simplified[keep])
fig2c <- bind_rows(lapply(names(avg), function(assay) {
  df <- as.data.frame(as.matrix(avg[[assay]])); df$celltype <- rownames(df)
  pivot_longer(df, -celltype, names_to = "histopathology_label", values_to = "value") %>% mutate(assay = assay)
})) %>% mutate(reference = c(patspec_major_map = "SIMPlex", garvan_major_map = "BC atlas", control_major_map = "Technical Control")[assay],
               value_label_2dp = sprintf("%.2f", value),
               value_definition = "Seurat 5 AverageExpression(slot = 'data') = mean(expm1(proportion)) over spots",
               n_spots_in_label = as.integer(n_lab[histopathology_label]))
# plain mean deconvolved proportion per label, for reference (the heatmap uses `value`)
fig2c$mean_proportion <- mapply(function(a, ct, lab) {
  if (!ct %in% colnames(decon[[a]])) return(NA_real_)
  mean(decon[[a]][keep, ct][meta$annot_reworked_simplified[keep] == lab])
}, fig2c$assay, fig2c$celltype, fig2c$histopathology_label)
wcsv(fig2c %>% select(assay, reference, histopathology_label, celltype, value, value_label_2dp, value_definition,
                      mean_proportion, n_spots_in_label),
     "Fig2_c_decon_by_histopathology.csv")
rm(pa); invisible(gc())

# Fig. 2a (spatial part, cell 94 C/D): deconvolution sums and histopathology label counts
path_counts <- table(meta$annot_reworked_simplified[keep])
fig2a_sp <- data.frame(Dataset = "Histopathology", CellType = names(path_counts), Count = as.numeric(path_counts),
                       Proportion = as.numeric(path_counts) / sum(path_counts), n = sum(keep), n_counts = "annotated Visium spots (7 sections)")
for (a in c("garvan_major_map", "patspec_major_map")) {
  s <- colSums(decon[[a]][keep, ])
  fig2a_sp <- bind_rows(fig2a_sp, data.frame(Dataset = c(garvan_major_map = "Deconv. BC Atlas", patspec_major_map = "Deconv. SIMPlex")[[a]],
                                             CellType = names(s), Count = unname(s), Proportion = unname(s / sum(s)), n = sum(keep),
                                             n_counts = "annotated Visium spots (7 sections); Count = summed deconvolved proportions"))
}

# ---------------------------------------------------------------------------------------
# EDF 6b/6c: SCC deconvolution vs CTA per-spot cell counts (cells 100, 104, 106).
# samples_autoAnno = patients 4-9 (patients 1, 2 excluded as in cell 100).
# CreateAssayObject renames Normal_gland -> Normal-gland (hence "autoanno_Normal-gland").
# Note: cell 104 contains a stray "ghu" after `data2[shared_cells, , drop = FALSE]` (syntax error
# as saved); the intended code (intersect spots, reorder, Spearman) is reproduced here.
# ---------------------------------------------------------------------------------------
samples_autoAnno <- paste0("patient", 4:9, "_55um")
cta <- bind_rows(lapply(samples_autoAnno, function(sample) {
  annot <- read.csv(file.path(CTA_DIR, paste0(sample, ".csv")))
  idx <- which(meta$sample_id == sample)
  annot <- annot[annot$cellid %in% meta$barcode[idx], ]
  data.frame(spot = meta$spot[idx][match(annot$cellid, meta$barcode[idx])],
             `autoanno_Immune` = annot$Immune, `autoanno_Normal-gland` = annot$Normal_gland,
             `autoanno_Tumor` = annot$Tumor, `autoanno_Stroma` = annot$Stroma, check.names = FALSE)
}))
cat("CTA spots matched per section:\n"); print(table(meta$sample_id[meta$spot %in% cta$spot]))
cat("Visium spots per section:\n"); print(table(meta$sample_id[meta$sample_id %in% samples_autoAnno]))
rownames(cta) <- cta$spot
cors_cta <- list(); stats_cta <- list()
for (assay in assays) {
  data1 <- decon[[assay]]
  data2 <- as.matrix(cta[, -1])
  custom_order_data1 <- c("PVL", "Endothelial", "CAFs", "Epithelial", "Myeloid", "Plasmablasts", "T-cells", "B-cells")
  custom_order_data2 <- paste0("autoanno_", c("Immune", "Normal-gland", "Tumor", "Stroma"))
  shared_cells <- intersect(rownames(data1), rownames(data2))
  data1 <- data1[shared_cells, custom_order_data1, drop = FALSE]
  data2 <- data2[shared_cells, custom_order_data2, drop = FALSE]
  r <- cor_with_stats(data1, data2, assay, "EDF6_b")
  cors_cta[[assay]] <- r$mat; stats_cta[[assay]] <- mutate(r$stats, n_counts = "Visium spots with CTA counts (patients 4-9, pooled)")
}
# Cell 104 calls heatmap3 without `scale`, so its default scale = "row" applies: the colours are
# row-wise z-scores of the SCCs (per deconvolved cell type), given in row_zscore_heatmap_colour.
wcsv(bind_rows(lapply(assays, function(a) heat_long(cors_cta[[a]], a))) %>%
       rename(cta_label = reference_label) %>% mutate(n_spots = length(shared_cells)) %>%
       group_by(assay, deconvolved_celltype) %>% mutate(row_zscore_heatmap_colour = (spearman_rho - mean(spearman_rho)) / sd(spearman_rho)) %>% ungroup(),
     "EDF6_b_scc_decon_vs_CTA.csv")
wcsv(descr(bind_rows(stats_cta)), "EDF6_b_stats.csv")
correspondences_cta <- list("B-cells" = "autoanno_Immune", "T-cells" = "autoanno_Immune", "Plasmablasts" = "autoanno_Immune",
                            "Myeloid" = "autoanno_Immune", "Epithelial" = c("autoanno_Tumor", "autoanno_Normal-gland"),
                            "CAFs" = "autoanno_Stroma", "Endothelial" = "autoanno_Stroma", "PVL" = "autoanno_Stroma")
edf6c <- summ_df(cors_cta, correspondences_cta) %>% mutate(n_spots_per_SCC = length(shared_cells))
wcsv(edf6c, "EDF6_c_summary_scc_decon_vs_CTA.csv")
wcsv(data.frame(panel = "EDF6_c", n_points_per_box = 8,
                n_points_counts = "cell types (one whole-cohort SCC each; Epithelial = mean of Tumor and Normal-gland SCCs)",
                n_spots_per_SCC = length(shared_cells), n_sections = length(samples_autoAnno), box_definition = box_def),
     "EDF6_c_n.csv")
rm(decon, module_mat); invisible(gc())

# ---------------------------------------------------------------------------------------
# 2. SIMPlex single-nuclei object. Deposited object has `population` (= notebook
# seuratAnnotation_major / major_celltypes) and assays RNA/SCT (no "Spatial" assay).
# ---------------------------------------------------------------------------------------
int.all <- readRDS(file.path(SN_RDS, "breast_cancer/cross_patient/SIMPlex_breast_allSamples.rds"))

# EDF 5c: marker dot plot (cells 135, 137). Cell 137 selects the genes with FindAllMarkers (top 4
# per cell type by avg_log2FC); that marker table is not deposited and FindAllMarkers is not re-run
# here, so the 36 genes and the cell-type order are listed as shown in Extended Data Fig. 5c.
# Assay: RNA (the deposited object has no "Spatial" assay; RNA holds the log-normalised counts).
genes <- c("AZGP1", "KRT15", "AGR2", "SCGB2A2", "COL1A2", "COL1A1", "THBS2", "POSTN", "VWF", "PLVAP", "EMCN", "ECSCR",
           "LYZ", "CD163", "STAB1", "CSF1R", "TRAC", "IL7R", "TRBC2", "CD2", "IGKC", "IGHG1", "JCHAIN", "IGHA1",
           "MYH11", "ITGA7", "CNN1", "ACTG2", "MS4A1", "CD79A", "CD22", "NIBAN3", "PLIN4", "PLIN1", "ADIPOQ", "GPD1")
ident_order <- c("Epithelial", "CAFs", "Endothelial", "Myeloid", "T-cells", "Plasmablasts", "PVL", "B-cells", "Adipocytes")
int.all$major_celltypes <- factor(int.all$population, levels = ident_order)
Idents(int.all) <- "major_celltypes"
DefaultAssay(int.all) <- "RNA"
# (the notebook's subset() to drop NA idents is skipped: population has no NA)
dp <- DotPlot(int.all, features = genes)$data
n_pop <- table(int.all$population)
wcsv(dp %>% transmute(gene = as.character(features.plot), celltype = as.character(id),
                      avg_expression = avg.exp, avg_expression_scaled = avg.exp.scaled, percent_expressed = pct.exp,
                      n_nuclei = as.integer(n_pop[as.character(id)])),
     "EDF5_c_marker_dotplot.csv")

sn_population <- as.character(int.all$population)

# EDF 5a: nuclei per sample and per epithelial status (cells 23, 135; "Benign" = non-epithelial,
# labelled Stromal/Immune)
status <- ifelse(int.all$malignancy == "Benign", "Stromal/Immune", as.character(int.all$malignancy))
edf5a <- bind_rows(
  as.data.frame(table(group = as.character(int.all$sample)), responseName = "n_nuclei") %>% mutate(bar = "sample"),
  as.data.frame(table(group = status), responseName = "n_nuclei") %>% mutate(bar = "epithelial_status")) %>%
  group_by(bar) %>% mutate(proportion = n_nuclei / sum(n_nuclei), n_total = sum(n_nuclei)) %>% ungroup() %>%
  select(bar, group, n_nuclei, proportion, n_total)
wcsv(edf5a, "EDF5_a_nuclei_per_sample_and_status.csv")
wcsv(data.frame(panel = "EDF5_a", n_nuclei = ncol(int.all), n_samples = length(unique(int.all$sample)),
                n_counts = "nuclei in the integrated SIMPlex breast cancer object"), "EDF5_a_n.csv")
rm(int.all, dp, status); invisible(gc())

# BC atlas (cells 20/27)
bc_atlas <- readRDS(paste0(EXT_REFS, "/BC_atlas/miniatlas.rds"))
bc_atlas@meta.data$celltype_major <- ifelse(
  bc_atlas@meta.data$celltype_major %in% c("Normal Epithelial", "Cancer Epithelial"), "Epithelial", bc_atlas@meta.data$celltype_major)
bc_major <- bc_atlas$celltype_major
rm(bc_atlas); invisible(gc())

# Fig. 2a (cell 94 A/B + spatial part above; dataset labels and order as cell 96)
bc_atlas_counts <- table(bc_major)
sn_count <- table(sn_population)
fig2a <- bind_rows(
  fig2a_sp,
  data.frame(Dataset = "BC Atlas", CellType = names(bc_atlas_counts), Count = as.numeric(bc_atlas_counts),
             Proportion = as.numeric(bc_atlas_counts) / sum(bc_atlas_counts), n = sum(bc_atlas_counts), n_counts = "BC atlas cells"),
  data.frame(Dataset = "SIMPlex", CellType = names(sn_count), Count = as.numeric(sn_count),
             Proportion = as.numeric(sn_count) / sum(sn_count), n = sum(sn_count), n_counts = "SIMPlex nuclei (all 10 samples)")) %>%
  mutate(Dataset = factor(Dataset, levels = c("Histopathology", "BC Atlas", "SIMPlex", "Deconv. BC Atlas", "Deconv. SIMPlex"))) %>%
  arrange(Dataset, CellType)
wcsv(fig2a, "Fig2_a_population_composition.csv")

# Fig. 2d: compartment composition CTA vs SIMPlex vs BC atlas (cell 108, verbatim)
to_compartment <- function(x) dplyr::case_when(
  x %in% c("Epithelial", "Normal Epithelial", "Cancer Epithelial") ~ "Epithelial",
  x %in% c("CAFs", "Stroma", "Endothelial", "PVL", "Adipocytes")   ~ "Stroma",
  x %in% c("Myeloid", "T-cells", "B-cells", "Plasmablasts", "Immune") ~ "Immune",
  TRUE ~ NA_character_
)
sim_comp <- data.frame(compartment = to_compartment(sn_population)) %>%
  filter(!is.na(compartment)) %>% count(compartment) %>% mutate(dataset = "SIMPlex", proportion = n / sum(n))
bc_comp <- data.frame(compartment = to_compartment(as.character(bc_major))) %>%
  filter(!is.na(compartment)) %>% count(compartment) %>% mutate(dataset = "BC atlas", proportion = n / sum(n))
# Note: this pattern also picks up patient3_55um.csv (a section not among the 8 Visium sections).
cta_files <- list.files(CTA_DIR, pattern = "_55um\\.csv$", full.names = TRUE)
cta_tot <- c(Epithelial = 0, Stroma = 0, Immune = 0)
for (f in cta_files) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  if ("in_tissue" %in% colnames(d)) d <- d[!is.na(d$in_tissue) & d$in_tissue == 1, ]
  cta_tot["Epithelial"] <- cta_tot["Epithelial"] + sum(d$Tumor, na.rm = TRUE) + sum(d$Normal_gland, na.rm = TRUE)
  cta_tot["Stroma"]     <- cta_tot["Stroma"]     + sum(d$Stroma, na.rm = TRUE)
  cta_tot["Immune"]     <- cta_tot["Immune"]     + sum(d$Immune, na.rm = TRUE)
}
cta_comp <- data.frame(compartment = names(cta_tot), n = as.numeric(cta_tot), dataset = "CTA", proportion = as.numeric(cta_tot) / sum(cta_tot))
comp_df <- bind_rows(cta_comp, sim_comp, bc_comp) %>%
  group_by(dataset) %>% mutate(n_total = sum(n)) %>% ungroup() %>%
  mutate(n_counts = c(CTA = paste("CTA-segmented cells, in-tissue spots of", paste(basename(cta_files), collapse = ", ")),
                      SIMPlex = "SIMPlex nuclei (all 10 samples)", `BC atlas` = "BC atlas cells")[dataset],
         percent_label = scales::percent(proportion, accuracy = 1)) %>%
  select(dataset, compartment, n, n_total, proportion, percent_label, n_counts)
wcsv(comp_df, "Fig2_d_compartment_composition.csv")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_source_data_bc_major.txt"))
