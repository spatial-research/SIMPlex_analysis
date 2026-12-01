source(here::here("scripts", "figures", "helpers.R"))
# Breast cancer, major cell types: integrated SIMPlex snRNA-seq, deconvolution of standard Visium
# (patient-matched SIMPlex, BC atlas and Technical Control references), histopathology and CTA
# comparisons, marker-module correlations and Visium HD maps.
# Panels: Fig. 1g; Fig. 2a-f, 2g (Visium HD part), 2h; Extended Data Fig. 5a-d, 6a-d, 7a-d, 7f.
# Mirrors scripts/analysis/breast_cancer/analysis_majorLevel.ipynb (cell numbers = 0-based positions
# in the notebook JSON). Run from the repo root: Rscript scripts/figures/03_bc_major.R
#
# Inputs (deposited data only):
#   VISIUM_breast_allSamples.rds  merged standard Visium (8 sections) with the three deconvolution
#                                 assays and the UCell marker modules (notebook `mergedVis`, cell 69)
#   SIMPlex_breast_allSamples.rds integrated SIMPlex snRNA-seq (notebook `int.all`, cell 18)
#   BC_atlas/miniatlas.rds        BC atlas reference
#   data/other/CTA/, data/other/histpathology_visium/
#   patient5_HD_spatial.rds + patient5_HD_<reference>_major_map.csv (Visium HD 8/16 um deconvolution, cell 37)
#   spaceranger binned outputs of patient5_HD (48 um and 2 um bins, Fig. 2h)
# Large objects are loaded one at a time and unused assays are dropped right after loading.
#
# Changes with respect to the notebook plots (see comments at each panel):
#   Fig. 2c  plotted values are mean deconvolved proportions per histopathology label
#            (the notebook used AverageExpression, i.e. mean(expm1(proportion)); both are in the CSV).
#   Fig. 2d  CTA bar restricted to the sections with Visium deconvolution and CTA (patients 4-9).
#   Fig. 2e, EDF 7b  heatmaps drawn with rows = deconvolved cell types, columns = marker modules.
#   EDF 6b   colours are the Spearman correlation coefficients (scale = "none").
#   Fig. 2f, EDF 7d  significance symbols from helpers.R (sig_symbol on BH-adjusted P) with SIG_KEY.

suppressMessages({library(heatmap3)})

REF_LABELS <- c(control_major_map = "Technical Control", garvan_major_map = "BC Atlas", patspec_major_map = "SIMPlex")
COLS_REF <- setNames(COLS_ASSAYS, REF_LABELS)          # notebook colsAssays (cells 61, 67, 106)
COLS_SAMPLE <- as.character(paletteer::paletteer_c("grDevices::Dark 3", 10))   # notebook colsSample (cell 4)
BOX_DEF <- paste("geom_boxplot defaults: centre line = median, hinges = 25th/75th percentiles,",
                 "whiskers to the most extreme value within 1.5 x IQR of the hinges;",
                 "outlier.shape = NA (every value is drawn as a jittered point)")
section_label <- function(s) sub("^patient([0-9]+)_.*$", "Patient \\1", s)
pt_size_for <- function(n_spots) if (n_spots > 5000) 1 else 1.6     # cells 29-35

# Deconvolution maps of one assay, one row per section (cells 29-35: shared 0-1 turbo scale)
decon_maps <- function(obj, assay, sections, features) {
  DefaultAssay(obj) <- assay
  wrap_plots(lapply(sections, function(s) {
    v <- SubsetSTData(obj, expression = sample_id == s)
    MapFeatures(v, features = features, colors = viridis::turbo(11), label_by = "section",
                pt_size = pt_size_for(ncol(v)), override_plot_dims = TRUE, scale = "shared", ncol = length(features)) &
      scale_fill_viridis_c(limits = c(0, 1), option = "H")
  }), ncol = 1)
}

# =======================================================================================
# 1. Standard Visium (VISIUM_breast_allSamples.rds)
# =======================================================================================
vis <- readRDS(file.path(SPATIAL_RDS, "breast_cancer/cross_patient/VISIUM_breast_allSamples.rds"))
DefaultAssay(vis) <- "patspec_major_map"
for (a in setdiff(Assays(vis), c(names(REF_LABELS), "celltype_modules_UCell"))) vis[[a]] <- NULL
invisible(gc())
vis$section <- section_label(vis$sample_id)
sections <- unique(vis$sample_id)                     # patients 1, 2, 4-9

assays <- names(REF_LABELS)
# FetchData(<assay>) in cells 59/63/104 returns the "data" layer: spots x cell types
decon <- lapply(setNames(assays, assays), function(a) t(as.matrix(GetAssayData(vis, assay = a, layer = "data"))))
module_mat <- t(as.matrix(GetAssayData(vis, assay = "celltype_modules_UCell", layer = "data")))
colnames(module_mat) <- gsub("-markers-UCell$", "", colnames(module_mat))
meta <- data.frame(spot = colnames(vis), sample_id = vis$sample_id, barcode = sub("-[0-9]+$", "-1", colnames(vis)))

# ---- Histopathology labels (cells 81, 85, 87, 92) ------------------------------------
# The per-section CSVs are added as metadata (missing barcodes and "" -> NA) and reduced to
# Epithelial > Stroma (not epithelial) > Immune (not stroma); patient 2 has no annotation.
samples_pathAnno <- setdiff(sections, "patient2_55um")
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
vis$annot_reworked_simplified <- meta$annot_reworked_simplified
keep <- !is.na(meta$annot_reworked_simplified)        # mergedVis_pathAnno (cell 92)

# ---- CTA per-spot cell counts (cell 100; patients 4-9) --------------------------------
samples_autoAnno <- paste0("patient", 4:9, "_55um")
cta <- bind_rows(lapply(samples_autoAnno, function(sample) {
  annot <- read.csv(file.path(CTA_DIR, paste0(sample, ".csv")))
  idx <- which(meta$sample_id == sample)
  annot <- annot[annot$cellid %in% meta$barcode[idx], ]
  data.frame(spot = meta$spot[idx][match(annot$cellid, meta$barcode[idx])],
             Immune = annot$Immune, `Normal-gland` = annot$Normal_gland, Tumor = annot$Tumor, Stroma = annot$Stroma,
             tumor_per = annot$tumor_per, immune_per = annot$immune_per, stroma_per = annot$stroma_per,
             normal_gland_per = annot$normal_gland_per, check.names = FALSE)
}))
for (col in setdiff(colnames(cta), "spot")) vis@meta.data[[paste0("cta_", col)]] <- cta[[col]][match(colnames(vis), cta$spot)]

# ---- Fig. 2a (spatial part, cell 94 C/D) ----------------------------------------------
path_counts <- table(meta$annot_reworked_simplified[keep])
fig2a_sp <- data.frame(Dataset = "Histopathology", CellType = names(path_counts), Count = as.numeric(path_counts),
                       Proportion = as.numeric(path_counts) / sum(path_counts), n = sum(keep),
                       n_counts = "histopathology-annotated Visium spots (7 sections)")
for (a in c("garvan_major_map", "patspec_major_map")) {
  s <- colSums(decon[[a]][keep, ])
  fig2a_sp <- bind_rows(fig2a_sp, data.frame(
    Dataset = c(garvan_major_map = "Deconv. BC Atlas", patspec_major_map = "Deconv. SIMPlex")[[a]],
    CellType = names(s), Count = unname(s), Proportion = unname(s / sum(s)), n = sum(keep),
    n_counts = "histopathology-annotated Visium spots (7 sections); Count = summed deconvolved proportions"))
}

# ---- Fig. 2b: deconvolution maps, patient 5 section (cells 29-33 plotting) -------------
p <- decon_maps(vis, "patspec_major_map", "patient5_55um", c("Epithelial", "CAFs", "T-cells", "Adipocytes")) /
  decon_maps(vis, "garvan_major_map", "patient5_55um", c("Epithelial", "CAFs", "T-cells"))
save_panel(p, "Fig2", "b", "decon_maps_patient5", 16, 9)

# ---- Fig. 2c: deconvolved proportion per histopathology label (cell 98) ----------------
# Plotted value: plain mean of the per-spot proportions in each label. The notebook used
# AverageExpression(slot = "data"), which averages expm1(proportion); kept as a second column.
cell_order <- c("Epithelial", "CAFs", "T-cells", "B-cells", "Plasmablasts", "Myeloid", "Endothelial", "PVL", "Adipocytes")
lab <- meta$annot_reworked_simplified[keep]
fig2c <- bind_rows(lapply(c("patspec_major_map", "garvan_major_map", "control_major_map"), function(a) {
  m <- decon[[a]][keep, intersect(cell_order, colnames(decon[[a]])), drop = FALSE]
  bind_rows(lapply(c("Epithelial", "Stroma", "Immune"), function(l) {
    sub <- m[lab == l, , drop = FALSE]
    data.frame(assay = a, reference = REF_LABELS[[a]], histopathology_label = l, celltype = colnames(m),
               mean_proportion = colMeans(sub), mean_expm1_proportion = colMeans(expm1(sub)),
               n_spots_in_label = nrow(sub))
  }))
}))
fig2c$reference[fig2c$assay == "garvan_major_map"] <- "BC atlas"
write_sd(fig2c %>% mutate(value_label_2dp = sprintf("%.2f", mean_proportion), .after = mean_proportion),
         "Fig2", "c", "decon_by_histopathology")
write_n(data.frame(panel = "Fig2_c", histopathology_label = names(path_counts), n_spots = as.integer(path_counts),
                   n_counts = "Visium spots with that histopathology label (7 sections, patients 1, 4-9)",
                   n_sections = length(samples_pathAnno)), "Fig2", "c")
p <- ggplot(fig2c %>% mutate(celltype = factor(celltype, levels = cell_order),
                             label = factor(histopathology_label, levels = c("Epithelial", "Stroma", "Immune")),
                             assay = factor(reference, levels = c("SIMPlex", "BC atlas", "Technical Control"))),
            aes(x = label, y = celltype, fill = mean_proportion)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", mean_proportion)), size = 3) +
  facet_wrap(~ assay, nrow = 1) +
  scale_fill_gradientn(colors = colorRampPalette(c("white", "#ef9a38ff", "firebrick3"))(666)) +
  theme_minimal(base_size = 14) +
  theme(axis.title = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 8),
        panel.grid = element_blank()) +
  labs(fill = "Proportion")
save_panel(p, "Fig2", "c", "decon_by_histopathology", 5.7, 4)

# ---- Fig. 2d (maps): CTA cell counts, patient 5 section (cell 102; H&E background not drawn)
v5 <- SubsetSTData(vis, expression = sample_id == "patient5_55um")
p <- wrap_plots(lapply(c(Tumour = "cta_Tumor", Stroma = "cta_Stroma", Immune = "cta_Immune"), function(f) {
  MapFeatures(v5, features = f, colors = viridis::turbo(11), pt_size = pt_size_for(ncol(v5)),
              override_plot_dims = TRUE, drop_na = TRUE) & labs(fill = "Cell\ncount")
}), nrow = 1) + plot_annotation(subtitle = "Tumour, Stroma, Immune")
save_panel(p, "Fig2", "d", "CTA_maps_patient5", 12, 4)
rm(v5)

# ---- Fig. 2e / EDF 7b / 7c: whole-cohort SCC deconvolution vs UCell modules (cells 59, 61)
order_decon <- c("B-cells", "T-cells", "Plasmablasts", "Myeloid", "Epithelial", "CAFs", "Endothelial", "PVL")
order_module <- c("bcell", "tcell", "plasmablast", "myeloid", "epithelial", "fibroblast", "endothelial", "pvl")
correspondences <- setNames(as.list(order_module), order_decon)
spearman_stats <- function(d1, d2, assay, n_counts) {
  g <- expand.grid(i = colnames(d1), j = colnames(d2), stringsAsFactors = FALSE)
  bind_rows(lapply(seq_len(nrow(g)), function(k) {
    ct <- suppressWarnings(cor.test(d1[, g$i[k]], d2[, g$j[k]], method = "spearman", exact = FALSE))
    data.frame(reference = REF_LABELS[[assay]], assay = assay, deconvolved_celltype = g$i[k], compared_to = g$j[k],
               n = nrow(d1), n_counts = n_counts,
               test = "Spearman correlation (cor.test, exact = FALSE: t approximation)", sidedness = "two-sided",
               multiple_comparison_correction = "none", rho = unname(ct$estimate), statistic_S = unname(ct$statistic),
               p_value = ifelse(ct$p.value == 0, "< 2.2e-16", format(ct$p.value, digits = 17)))
  }))
}
cors_ucell <- list(); stats_ucell <- list()
for (a in assays) {
  d1 <- decon[[a]][, order_decon, drop = FALSE]
  d2 <- module_mat[, order_module, drop = FALSE]
  cors_ucell[[a]] <- cor(d1, d2, method = "spearman")
  stats_ucell[[a]] <- spearman_stats(d1, d2, a, "Visium spots, 8 sections pooled")
}
long_cor <- function(m, a, colname, n) {
  as.data.frame(as.table(m), stringsAsFactors = FALSE) %>%
    setNames(c("deconvolved_celltype", colname, "spearman_rho")) %>%
    mutate(reference = REF_LABELS[[a]], assay = a, n_spots = n, .before = 1)
}
# heatmap3 as in cell 59, with symm = FALSE so that rows are the deconvolved cell types and
# columns the marker modules (row 1 = B-cells is drawn at the bottom)
ucell_heatmap <- function(m, title) {
  heatmap3(m, margins = c(12, 12), symm = FALSE, scale = "none", Rowv = NA, Colv = NA, na.rm = TRUE,
           main = title, xlab = "Marker modules", ylab = "Deconvolved cell types")
}
write_sd(long_cor(cors_ucell$patspec_major_map, "patspec_major_map", "marker_module", nrow(meta)), "Fig2", "e", "scc_decon_vs_UCell")
write_stats(stats_ucell$patspec_major_map, "Fig2", "e")
write_n(data.frame(panel = "Fig2_e", n_spots = nrow(meta), n_counts = "Visium spots per SCC (8 sections pooled)",
                   n_sections = length(sections)), "Fig2", "e")
save_panel_base("Fig2", "e", "scc_decon_vs_UCell", 10, 10, ucell_heatmap(cors_ucell$patspec_major_map, "SIMPlex"))

write_sd(bind_rows(long_cor(cors_ucell$control_major_map, "control_major_map", "marker_module", nrow(meta)),
                   long_cor(cors_ucell$garvan_major_map, "garvan_major_map", "marker_module", nrow(meta))),
         "EDF7", "b", "scc_decon_vs_UCell")
write_stats(bind_rows(stats_ucell$control_major_map, stats_ucell$garvan_major_map), "EDF7", "b")
write_n(data.frame(panel = "EDF7_b", n_spots = nrow(meta), n_counts = "Visium spots per SCC (8 sections pooled)",
                   n_sections = length(sections)), "EDF7", "b")
save_panel_base("EDF7", "b", "scc_decon_vs_UCell_TechnicalControl", 10, 10,
                ucell_heatmap(cors_ucell$control_major_map, "Technical SIMPlex"))
save_panel_base("EDF7", "b", "scc_decon_vs_UCell_BCAtlas", 10, 10, ucell_heatmap(cors_ucell$garvan_major_map, "BC Atlas"))

# Summary of matching cell type / label SCCs (cells 61, 106)
summary_scc <- function(cors, corr) {
  bind_rows(lapply(names(cors), function(a) {
    data.frame(assay = a, reference = REF_LABELS[[a]], CellType = names(corr),
               matched_label = sapply(corr, paste, collapse = " + "),
               Correlation = sapply(names(corr), function(ct) mean(cors[[a]][ct, corr[[ct]]], na.rm = TRUE)))
  }))
}
summary_plot <- function(df, title) {      # cells 61 / 106
  df$Assay <- factor(df$reference, levels = REF_LABELS)
  ggplot(df, aes(x = Assay, y = Correlation)) +
    geom_boxplot(aes(fill = Assay), alpha = 0.25, color = "black", outlier.shape = NA) +
    geom_jitter(aes(color = CellType), width = 0.2, height = 0, size = 2) +
    ggrepel::geom_text_repel(aes(label = CellType, color = CellType), size = 2, box.padding = 0.2,
                             point.padding = 0.1, max.overlaps = 5) +
    scale_color_manual(values = COLS_CELLTYPE[-1]) +
    scale_fill_manual(values = COLS_REF) +
    labs(title = title, x = "Assay", y = "Spearman Correlation Coeff.") +
    theme_minimal() +
    theme(legend.title = element_blank(), panel.grid = element_blank(),
          axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"))
}
edf7c <- summary_scc(cors_ucell, correspondences) %>% mutate(n_spots_per_SCC = nrow(meta))
write_sd(edf7c, "EDF7", "c", "summary_scc_decon_vs_UCell")
write_n(data.frame(panel = "EDF7_c", n_points_per_box = length(correspondences),
                   n_points_counts = "cell types (one whole-cohort SCC each; Adipocytes excluded)",
                   n_spots_per_SCC = nrow(meta), n_sections = length(sections), box_definition = BOX_DEF), "EDF7", "c")
save_panel(summary_plot(edf7c, "Deconv. correlation to marker genes"), "EDF7", "c", "summary_scc_decon_vs_UCell", 4, 4)

# ---- Fig. 2f / EDF 7d: per-section SCC with the matching module (cell 63), paired
# Wilcoxon signed-rank + BH across the 8 cell types per reference pair (cell 65), plot (cell 67)
celltypes <- names(correspondences)
per_section <- bind_rows(lapply(assays, function(a) bind_rows(lapply(sections, function(sid) {
  idx <- which(meta$sample_id == sid)
  cm <- suppressWarnings(cor(decon[[a]][idx, , drop = FALSE], module_mat[idx, , drop = FALSE],
                             method = "spearman", use = "pairwise.complete.obs"))
  data.frame(sample_id = sid, assay = a, reference = REF_LABELS[[a]], CellType = celltypes,
             spearman_rho = sapply(celltypes, function(ct) cm[ct, correspondences[[ct]]]), n_spots = length(idx))
}))))
pairs <- list(`SIMPlex vs BC Atlas` = c("patspec_major_map", "garvan_major_map"),
              `SIMPlex vs Technical Control` = c("patspec_major_map", "control_major_map"),
              `BC Atlas vs Technical Control` = c("garvan_major_map", "control_major_map"))
wide <- per_section %>% select(sample_id, assay, CellType, spearman_rho) %>% pivot_wider(names_from = assay, values_from = spearman_rho)
wil <- bind_rows(lapply(names(pairs), function(cmp) {
  bind_rows(lapply(celltypes, function(ct) {
    w <- wide[wide$CellType == ct, ]
    x <- w[[pairs[[cmp]][1]]]; y <- w[[pairs[[cmp]][2]]]
    t <- wilcox.test(x, y, paired = TRUE, conf.int = TRUE)
    data.frame(CellType = ct, comparison = cmp, group1 = REF_LABELS[[pairs[[cmp]][1]]], group2 = REF_LABELS[[pairs[[cmp]][2]]],
               n = sum(!is.na(x) & !is.na(y)), n_counts = "Visium sections (paired SCCs, one per section)",
               test = "Wilcoxon signed-rank, paired (wilcox.test, exact)", sidedness = "two-sided",
               statistic_V = unname(t$statistic), effect_size_pseudomedian_difference = unname(t$estimate),
               ci95_low = t$conf.int[1], ci95_high = t$conf.int[2], p_value = t$p.value)
  })) %>% mutate(p_BH = p.adjust(p_value, method = "BH"))
})) %>% mutate(multiple_comparison_correction = "Benjamini-Hochberg across the 8 cell types, separately for each reference pair",
               symbol = sig_symbol(p_BH), symbol_key = SIG_KEY)

box_stats_plot <- function(df, st, ncol) {
  df <- df %>% mutate(Assay = factor(reference, levels = REF_LABELS,
                                     labels = c("Technical\nControl", "BC\nAtlas", "SIMPlex")))
  lv <- levels(df$Assay)
  lab_of <- setNames(lv, REF_LABELS)
  y0 <- df %>% group_by(CellType) %>% summarise(y0 = max(spearman_rho, na.rm = TRUE) + 0.03, .groups = "drop")
  sig <- st %>% filter(symbol != "") %>% left_join(y0, by = "CellType") %>%
    mutate(y = y0 + c(`SIMPlex vs BC Atlas` = 0, `SIMPlex vs Technical Control` = 0.07, `BC Atlas vs Technical Control` = 0.14)[comparison],
           x1 = match(lab_of[group1], lv), x2 = match(lab_of[group2], lv), x_mid = (x1 + x2) / 2)
  ggplot(df, aes(x = Assay, y = spearman_rho)) +
    geom_boxplot(aes(fill = Assay), alpha = 0.4, outlier.shape = NA, width = 0.6, color = "black") +
    geom_jitter(aes(group = Assay), width = 0.15, size = 1.6, alpha = 0.7) +
    facet_wrap(~ CellType, ncol = ncol) +
    geom_segment(data = sig, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.4) +
    geom_text(data = sig, aes(x = x_mid, y = y + 0.01, label = symbol), inherit.aes = FALSE, size = 5) +
    scale_fill_manual(values = setNames(COLS_ASSAYS, lv)) +
    labs(title = "Per-patient deconvolution vs marker correlation", x = "Deconvolution reference",
         y = "Spearman Correlation Coefficient", caption = paste0("Paired Wilcoxon signed-rank, BH-adjusted: ", SIG_KEY)) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", legend.title = element_blank(),
          strip.background = element_rect(fill = "grey90", colour = NA), panel.grid = element_blank())
}
n_box <- function(panel) data.frame(panel = panel, n_points_per_box = length(sections),
                                    n_points_counts = "Visium sections (one SCC per section; patients 1, 2, 4-9)",
                                    n_spots_per_section = paste(sprintf("%s: %d", sections, as.integer(table(meta$sample_id)[sections])), collapse = "; "),
                                    box_definition = BOX_DEF)
f2f_types <- c("T-cells", "Endothelial")
write_sd(filter(per_section, CellType %in% f2f_types), "Fig2", "f", "scc_per_section")
write_stats(filter(wil, CellType %in% f2f_types), "Fig2", "f")
write_n(n_box("Fig2_f"), "Fig2", "f")
save_panel(box_stats_plot(filter(per_section, CellType %in% f2f_types) %>% mutate(CellType = factor(CellType, levels = f2f_types)),
                          filter(wil, CellType %in% f2f_types), 2), "Fig2", "f", "scc_per_section", 4.5, 4)
write_sd(per_section, "EDF7", "d", "scc_per_section")
write_stats(wil, "EDF7", "d")
write_n(n_box("EDF7_d"), "EDF7", "d")
save_panel(box_stats_plot(per_section, wil, 4), "EDF7", "d", "scc_per_section", 7.5, 5)

# ---- EDF 6b / 6c: SCC deconvolution vs CTA cell counts (cells 104, 106) ----------------
order_decon_cta <- c("PVL", "Endothelial", "CAFs", "Epithelial", "Myeloid", "Plasmablasts", "T-cells", "B-cells")
order_cta <- c("Immune", "Normal-gland", "Tumor", "Stroma")
cta_mat <- as.matrix(cta[, order_cta]); rownames(cta_mat) <- cta$spot
colnames(cta_mat) <- paste0("autoanno_", colnames(cta_mat))
cors_cta <- list(); stats_cta <- list()
for (a in assays) {
  d1 <- decon[[a]][cta$spot, order_decon_cta, drop = FALSE]
  cors_cta[[a]] <- cor(d1, cta_mat, method = "spearman")
  stats_cta[[a]] <- spearman_stats(d1, cta_mat, a, "Visium spots with CTA counts (patients 4-9 pooled)")
}
write_sd(bind_rows(lapply(assays, function(a) long_cor(cors_cta[[a]], a, "cta_label", nrow(cta)))), "EDF6", "b", "scc_decon_vs_CTA")
write_stats(bind_rows(stats_cta), "EDF6", "b")
write_n(data.frame(panel = "EDF6_b", n_spots = nrow(cta), n_counts = "Visium spots with CTA counts per SCC (pooled)",
                   n_sections = length(samples_autoAnno),
                   spots_per_section = paste(sprintf("%s: %d", samples_autoAnno, as.integer(table(meta$sample_id[meta$spot %in% cta$spot])[samples_autoAnno])), collapse = "; ")),
        "EDF6", "b")
# heatmap3 as in cell 104 with scale = "none": colours are the Spearman coefficients
for (a in c("patspec_major_map", "garvan_major_map", "control_major_map")) {
  save_panel_base("EDF6", "b", paste0("scc_decon_vs_CTA_", gsub(" ", "", REF_LABELS[[a]])), 10, 10,
                  heatmap3(cors_cta[[a]], margins = c(20, 12), symm = FALSE, scale = "none", Rowv = NA, Colv = NA,
                           main = REF_LABELS[[a]]))
}
corr_cta <- list("B-cells" = "autoanno_Immune", "T-cells" = "autoanno_Immune", "Plasmablasts" = "autoanno_Immune",
                 "Myeloid" = "autoanno_Immune", "Epithelial" = c("autoanno_Tumor", "autoanno_Normal-gland"),
                 "CAFs" = "autoanno_Stroma", "Endothelial" = "autoanno_Stroma", "PVL" = "autoanno_Stroma")
edf6c <- summary_scc(cors_cta, corr_cta) %>% mutate(n_spots_per_SCC = nrow(cta))
write_sd(edf6c, "EDF6", "c", "summary_scc_decon_vs_CTA")
write_n(data.frame(panel = "EDF6_c", n_points_per_box = length(corr_cta),
                   n_points_counts = "cell types (one whole-cohort SCC each; Epithelial = mean of Tumor and Normal-gland SCCs)",
                   n_spots_per_SCC = nrow(cta), n_sections = length(samples_autoAnno), box_definition = BOX_DEF), "EDF6", "c")
save_panel(summary_plot(edf6c, "Deconv. correlation to CTA annotation"), "EDF6", "c", "summary_scc_decon_vs_CTA", 4, 5)

# ---- Maps: EDF 5d (deconvolution), 6a (histopathology), 6d (CTA %), 7a (UCell) ----------
for (a in c("patspec_major_map", "control_major_map", "garvan_major_map")) {
  feats <- sort(rownames(vis[[a]]))
  save_panel(decon_maps(vis, a, sections, feats), "EDF5", "d", paste0("decon_maps_", gsub(" ", "", REF_LABELS[[a]])),
             2.2 * length(feats), 2.2 * length(sections))
}
p <- wrap_plots(lapply(samples_pathAnno, function(s) {             # cells 87 (annot_reworked_simplified)
  v <- SubsetSTData(vis, expression = sample_id == s)
  MapLabels(v, column_name = "annot_reworked_simplified", ncol = 1, label_by = "section",
            override_plot_dims = TRUE, drop_na = TRUE, pt_size = pt_size_for(ncol(v)))
}), nrow = 1, guides = "collect") & guides(fill = guide_legend(override.aes = list(size = 6), ncol = 1)) & theme(legend.position = "right")
save_panel(p, "EDF6", "a", "histopathology_maps", 3 * length(samples_pathAnno), 3.5)
cta_per <- c(`Tumor %` = "cta_tumor_per", `Immune %` = "cta_immune_per", `Stroma %` = "cta_stroma_per", `Normal gland %` = "cta_normal_gland_per")
p <- wrap_plots(lapply(samples_autoAnno, function(s) {
  v <- SubsetSTData(vis, expression = sample_id == s)
  wrap_plots(lapply(names(cta_per), function(nm) {
    MapFeatures(v, features = cta_per[[nm]], colors = viridis::turbo(11), pt_size = pt_size_for(ncol(v)),
                override_plot_dims = TRUE, drop_na = TRUE) &
      scale_fill_viridis_c(limits = c(0, 1), option = "H", labels = scales::percent) &
      labs(title = if (nm == names(cta_per)[1]) section_label(s) else NULL, subtitle = nm, fill = "CTA proportion")
  }), ncol = 1)
}), nrow = 1) + plot_layout(guides = "collect")
save_panel(p, "EDF6", "d", "CTA_proportion_maps", 3 * length(samples_autoAnno), 12)
ucell_cols <- paste0(sort(order_module), "_markers_UCell")
p <- wrap_plots(lapply(sections, function(s) {                    # cell 55 (one scale per map)
  v <- SubsetSTData(vis, expression = sample_id == s)
  MapFeatures(v, features = ucell_cols, colors = viridis::turbo(11), ncol = length(ucell_cols), label_by = "section",
              override_plot_dims = TRUE, drop_na = TRUE, pt_size = if (ncol(v) > 5000) 1 else 1.7)
}), ncol = 1)
save_panel(p, "EDF7", "a", "UCell_module_maps", 2.4 * length(ucell_cols), 2.6 * length(sections))

rm(vis, decon, module_mat, cta, cta_mat); invisible(gc())

# =======================================================================================
# 2. SIMPlex snRNA-seq (SIMPlex_breast_allSamples.rds)
# `population` = notebook seuratAnnotation_major / major_celltypes
# =======================================================================================
int.all <- readRDS(file.path(SN_RDS, "breast_cancer/cross_patient/SIMPlex_breast_allSamples.rds"))
DefaultAssay(int.all) <- "RNA"
for (a in setdiff(Assays(int.all), "RNA")) int.all[[a]] <- NULL
invisible(gc())

# ---- Fig. 1g: integrated UMAP by major cell type (cell 153) ----------------------------
p <- DimPlot(int.all, reduction = "umap", group.by = "population", label = TRUE, alpha = 1, pt.size = 0.001,
             cols = COLS_CELLTYPE) + theme(legend.position = "right")
save_panel(p, "Fig1", "g", "umap_major_celltypes", 6, 5)

# ---- EDF 5a: sample and epithelial status, stacked bar + UMAP (cell 140) --------------
int.all$epithelial_status <- ifelse(int.all$malignancy == "Benign", "Stromal/Immune", int.all$malignancy)  # cell 135 ("Non-epithelial" there)
cols_epi_status <- c(COLS_MALIGNANCY[2], COLS_MALIGNANCY[1], COLS_MALIGNANCY[-c(1, 2)])
bar_umap <- function(dataname, cols, label) {
  tab <- table(int.all@meta.data[[dataname]])
  data <- data.frame(Category = dataname, Group = names(tab), Nuclei = as.numeric(tab), Proportion = as.numeric(tab) / sum(tab))
  p1 <- ggplot(data) + aes(x = Category, y = Proportion, fill = Group) +
    geom_bar(stat = "identity", position = "stack") + ylab("Proportions") +
    geom_text(aes(label = Nuclei), position = position_stack(vjust = 0.5), size = 3) +
    ggtitle("") + theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    annotate("text", x = 1, y = 1.05, label = paste0("N=", length(unique(int.all$sample)), "\nNnuclei=", sum(tab)), size = 3) +
    scale_fill_manual(values = cols)
  umap <- DimPlot(int.all, reduction = "umap", group.by = dataname, label = label, alpha = 0.2, pt.size = 0.001, cols = cols) +
    theme(legend.position = "none")
  list(plot = p1 + umap + plot_layout(widths = c(0.2, 0.8)), data = data)
}
ba_sample <- bar_umap("sample", COLS_SAMPLE, FALSE)
ba_epi <- bar_umap("epithelial_status", cols_epi_status, TRUE)
save_panel(ba_sample$plot / ba_epi$plot, "EDF5", "a", "sample_epithelial_status", 8, 12)
write_sd(bind_rows(ba_sample$data, ba_epi$data) %>% rename(variable = Category, group = Group, n_nuclei = Nuclei, proportion = Proportion),
         "EDF5", "a", "sample_epithelial_status")
write_n(data.frame(panel = "EDF5_a", n_nuclei = ncol(int.all), n_samples = length(unique(int.all$sample)),
                   n_counts = "SIMPlex nuclei (all 10 samples: 8 standard Visium-matched and 2 Visium HD-matched sections)"),
        "EDF5", "a")

# ---- EDF 5b: UMAPs pre- and post-Harmony (cell 12) ----------------------------------------
# Post-Harmony: stored `umap` reduction (RunUMAP on harmony). Pre-Harmony: RunUMAP(dims = 1:30) on the
# stored `pca` reduction (the PCA that Harmony was run on).
p_post <- DimPlot(int.all, reduction = "umap", group.by = c("sample", "population", "subtype"), ncol = 3)
int.all <- RunUMAP(int.all, reduction = "pca", dims = 1:30, reduction.name = "umap_pre", verbose = FALSE)
p_pre <- DimPlot(int.all, reduction = "umap_pre", group.by = c("sample", "population", "subtype"), ncol = 3)
save_panel(p_pre / p_post, "EDF5", "b", "umap_pre_post_harmony", 30, 20)

# ---- EDF 5c: marker dot plot (cell 137): top 4 FindAllMarkers genes per cell type by avg_log2FC.
# Assay RNA (the notebook's "Spatial" assay name does not exist in the deposited object).
ident_order <- c("Epithelial", "CAFs", "Endothelial", "Myeloid", "T-cells", "Plasmablasts", "PVL", "B-cells", "Adipocytes")
int.all$major_celltypes <- factor(int.all$population, levels = ident_order)
Idents(int.all) <- "major_celltypes"
markers <- FindAllMarkers(int.all, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
top_markers <- markers %>% group_by(cluster) %>% top_n(n = 4, wt = avg_log2FC)
marker_genes <- unique(top_markers$gene)
dp <- DotPlot(int.all, features = marker_genes) + coord_flip() +
  scale_color_gradientn(colors = c("blue", "white", "darkred")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
save_panel(dp, "EDF5", "c", "marker_dotplot", 6, 8)
n_pop <- table(int.all$population)
write_sd(dp$data %>% transmute(gene = as.character(features.plot), celltype = as.character(id),
                               avg_expression = avg.exp, avg_expression_scaled = avg.exp.scaled, percent_expressed = pct.exp,
                               n_nuclei = as.integer(n_pop[as.character(id)])),
         "EDF5", "c", "marker_dotplot")
write_stats(top_markers %>% ungroup() %>%
              transmute(panel = "EDF5_c", celltype = as.character(cluster), gene,
                        n_nuclei_in_celltype = as.integer(n_pop[as.character(cluster)]), n_nuclei_other = ncol(int.all) - n_nuclei_in_celltype,
                        test = "Wilcoxon rank-sum, one cell type vs all other nuclei (Seurat FindAllMarkers, only.pos, min.pct 0.25, logfc.threshold 0.25)",
                        sidedness = "two-sided", avg_log2FC, pct.1, pct.2,
                        p_value = ifelse(p_val == 0, "< 2.2e-308 (numerically 0)", format(p_val, digits = 17)),
                        multiple_comparison_correction = "Bonferroni over all genes (p_val_adj)",
                        p_adjusted = ifelse(p_val_adj == 0, "< 2.2e-308 (numerically 0)", format(p_val_adj, digits = 17)),
                        selection = "top 4 genes per cell type by avg_log2FC"), "EDF5", "c")
write_n(data.frame(panel = "EDF5_c", celltype = names(n_pop), n_nuclei = as.integer(n_pop),
                   n_counts = "SIMPlex nuclei per major cell type (all 10 samples)"), "EDF5", "c")

sn_population <- as.character(int.all$population)
# patient 5 nuclei for the Visium HD deconvolution at 48 and 2 um (Fig. 2h, cell 128: `simp`)
simp <- subset(int.all, subset = sample %in% c("patient5_55um", "patient5_HD"))
simp$major_celltypes <- as.character(simp$population)
rm(int.all, dp); invisible(gc())

# =======================================================================================
# 3. BC atlas (cells 20/27) and Fig. 2a, 2d (bars)
# =======================================================================================
bc_atlas <- readRDS(file.path(EXT_REFS, "BC_atlas/miniatlas.rds"))
bc_atlas$celltype_major <- ifelse(bc_atlas$celltype_major %in% c("Normal Epithelial", "Cancer Epithelial"), "Epithelial", bc_atlas$celltype_major)
bc_major <- bc_atlas$celltype_major

bc_atlas_counts <- table(bc_major); sn_count <- table(sn_population)
fig2a <- bind_rows(
  fig2a_sp,
  data.frame(Dataset = "BC Atlas", CellType = names(bc_atlas_counts), Count = as.numeric(bc_atlas_counts),
             Proportion = as.numeric(bc_atlas_counts) / sum(bc_atlas_counts), n = sum(bc_atlas_counts), n_counts = "BC atlas cells"),
  data.frame(Dataset = "SIMPlex", CellType = names(sn_count), Count = as.numeric(sn_count),
             Proportion = as.numeric(sn_count) / sum(sn_count), n = sum(sn_count), n_counts = "SIMPlex nuclei (all 10 samples)")) %>%
  mutate(Dataset = factor(Dataset, levels = c("Histopathology", "BC Atlas", "SIMPlex", "Deconv. BC Atlas", "Deconv. SIMPlex"))) %>%
  arrange(Dataset, CellType)
write_sd(fig2a, "Fig2", "a", "population_composition")
write_n(fig2a %>% distinct(Dataset, n, n_counts) %>% mutate(panel = "Fig2_a", .before = 1), "Fig2", "a")
# cell 96
celltype_colors <- c("Adipocytes" = "#ED968C", "B-cells" = "#2F8AC4", "CAFs" = "#C49A50", "Endothelial" = "#66A61E",
                     "T-cells" = "#1B9E77", "Immune" = "#80B1D3", "Myeloid" = "#386CB0", "Plasmablasts" = "#7FC97F",
                     "PVL" = "#BEAED4", "Stroma" = "#CC79A7", "Epithelial" = "#a90f11ff")
pos <- c("Histopathology" = 1, "BC Atlas" = 1.75, "SIMPlex" = 2.25, "Deconv. BC Atlas" = 3, "Deconv. SIMPlex" = 3.5)
p <- ggplot(fig2a %>% mutate(DatasetPos = pos[as.character(Dataset)],
                             CellType = factor(CellType, levels = c("Epithelial", "Stroma", "CAFs", "Myeloid", "T-cells", "B-cells",
                                                                    "Plasmablasts", "Endothelial", "Adipocytes", "Immune", "PVL"))),
            aes(x = DatasetPos, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity", width = 0.45, color = "black", linewidth = 0.23) +
  scale_x_continuous(breaks = unname(pos), labels = names(pos)) +
  scale_fill_manual(values = celltype_colors) +
  ylab("Proportion") + xlab("") +
  theme_classic(base_size = 14) + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12))
save_panel(p, "Fig2", "a", "population_composition", 7, 5)

# ---- Fig. 2d (bars): compartment composition, CTA vs SIMPlex vs BC atlas (cell 108) -----
# CTA: in-tissue spots of the sections with Visium deconvolution and CTA (patients 4-9).
to_compartment <- function(x) dplyr::case_when(
  x %in% c("Epithelial", "Normal Epithelial", "Cancer Epithelial") ~ "Epithelial",
  x %in% c("CAFs", "Stroma", "Endothelial", "PVL", "Adipocytes")   ~ "Stroma",
  x %in% c("Myeloid", "T-cells", "B-cells", "Plasmablasts", "Immune") ~ "Immune",
  TRUE ~ NA_character_)
sim_comp <- data.frame(compartment = to_compartment(sn_population)) %>% filter(!is.na(compartment)) %>%
  count(compartment) %>% mutate(dataset = "SIMPlex", proportion = n / sum(n))
bc_comp <- data.frame(compartment = to_compartment(bc_major)) %>% filter(!is.na(compartment)) %>%
  count(compartment) %>% mutate(dataset = "BC atlas", proportion = n / sum(n))
cta_files <- file.path(CTA_DIR, paste0(samples_autoAnno, ".csv"))
cta_tot <- c(Epithelial = 0, Stroma = 0, Immune = 0)
for (f in cta_files) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[!is.na(d$in_tissue) & d$in_tissue == 1, ]
  cta_tot["Epithelial"] <- cta_tot["Epithelial"] + sum(d$Tumor, na.rm = TRUE) + sum(d$Normal_gland, na.rm = TRUE)
  cta_tot["Stroma"]     <- cta_tot["Stroma"] + sum(d$Stroma, na.rm = TRUE)
  cta_tot["Immune"]     <- cta_tot["Immune"] + sum(d$Immune, na.rm = TRUE)
}
cta_comp <- data.frame(compartment = names(cta_tot), n = as.numeric(cta_tot), dataset = "CTA", proportion = as.numeric(cta_tot) / sum(cta_tot))
comp_df <- bind_rows(cta_comp, sim_comp, bc_comp) %>% group_by(dataset) %>% mutate(n_total = sum(n)) %>% ungroup() %>%
  mutate(n_counts = c(CTA = "CTA-segmented cells in in-tissue spots, patients 4-9 (6 sections)",
                      SIMPlex = "SIMPlex nuclei (all 10 samples)", `BC atlas` = "BC atlas cells")[dataset],
         percent_label = scales::percent(proportion, accuracy = 1))
write_sd(comp_df %>% select(dataset, compartment, n, n_total, proportion, percent_label, n_counts), "Fig2", "d", "compartment_composition")
write_n(comp_df %>% distinct(dataset, n_total, n_counts) %>% mutate(panel = "Fig2_d", .before = 1), "Fig2", "d")
p <- ggplot(comp_df %>% mutate(dataset = factor(dataset, levels = c("CTA", "SIMPlex", "BC atlas")),
                               compartment = factor(compartment, levels = c("Immune", "Stroma", "Epithelial"))),
            aes(x = dataset, y = proportion, fill = compartment)) +
  geom_col(width = 0.72, colour = "black", linewidth = 0.25) +
  geom_text(aes(label = scales::percent(proportion, accuracy = 1)), position = position_stack(vjust = 0.5),
            colour = "white", fontface = "bold", size = 2.7) +
  scale_fill_manual(values = c(Epithelial = "#a90f11ff", Stroma = "#C49A50", Immune = "#2F8AC4"), breaks = c("Epithelial", "Stroma", "Immune")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Fraction of cells/nuclei", fill = NULL) +
  theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8), axis.title.y = element_text(size = 8),
        legend.key.size = unit(0.32, "cm"), legend.text = element_text(size = 7), legend.position = "right",
        plot.margin = margin(2, 2, 2, 2))
save_panel(p, "Fig2", "d", "compartment_composition", 3, 2.5)

# =======================================================================================
# 4. Visium HD, patient 5
# =======================================================================================
# 8 and 16 um: deconvolution stored next to the HD object (cells 29-37; SIMPlex = patspec_major_map)
hd <- readRDS(file.path(SPATIAL_RDS, "breast_cancer/HD/patient5_HD/patient5_HD_spatial.rds"))
hd_dir <- file.path(SPATIAL_RDS, "breast_cancer/HD/patient5_HD")
for (a in assays) {
  m <- as.matrix(read.csv(file.path(hd_dir, paste0("patient5_HD_", a, ".csv")), row.names = 1, check.names = FALSE))
  m <- m[colnames(hd), , drop = FALSE]
  hd[[a]] <- CreateAssayObject(data = t(m))
}
hd_res <- function(res) SubsetSTData(hd, spots = grep(paste0("^", res), colnames(hd), value = TRUE))

# ---- EDF 7f: 8 um maps, three references (cells 29-35, HD branch) ------------------------
hd8 <- hd_res("s_008um")
p <- wrap_plots(lapply(c("patspec_major_map", "garvan_major_map", "control_major_map"), function(a) {
  DefaultAssay(hd8) <- a
  MapFeatures(hd8, features = sort(rownames(hd8[[a]])), colors = viridis::turbo(11), override_plot_dims = TRUE,
              scale = "shared", ncol = 9, shape = "tile") &
    scale_fill_viridis_c(limits = c(0, 1), option = "H") & labs(subtitle = REF_LABELS[[a]])
}), ncol = 1)
save_panel(p, "EDF7", "f", "HD_8um_decon_maps", 27, 10)

# ---- Fig. 2g (Visium HD part): top cell type per 16 um bin (cell 130, whole section) -----
hd16 <- hd_res("s_016um")
p <- wrap_plots(lapply(c("garvan_major_map", "patspec_major_map"), function(a) {
  mtx <- GetAssayData(hd16, assay = a, layer = "data")
  hd16$top_celltype <- apply(mtx, 2, function(x) if (all(is.na(x))) NA else rownames(mtx)[which.max(x)])
  cols <- if ("Adipocytes" %in% hd16$top_celltype) COLS_CELLTYPE else COLS_CELLTYPE[-1]
  MapLabels(hd16, column_name = "top_celltype", colors = cols, override_plot_dims = TRUE, shape = "tile", drop_na = TRUE) +
    labs(subtitle = REF_LABELS[[a]])
}), nrow = 1)
save_panel(p, "Fig2", "g", "HD_16um_top_celltype", 14, 7)

# ---- Fig. 2h: Epithelial and T cells at 48, 16, 8 and 2 um (cell 128) ---------------------
# 16 and 8 um from the stored deconvolution; 48 um (whole section) and 2 um (central crop, as
# cell 128) recomputed from the Space Ranger bins with the BC atlas and the patient 5 nuclei.
hd_map <- function(obj, a, feature, label) {      # cell 128: scale shared over all cell types of a reference
  DefaultAssay(obj) <- a
  lim <- c(0, max(GetAssayData(obj, assay = a, layer = "data"), na.rm = TRUE))
  MapFeatures(obj, features = feature, colors = viridis::turbo(11), override_plot_dims = TRUE,
              shape = "tile", drop_na = TRUE) &
    scale_fill_gradientn(colours = viridis::turbo(11), limits = lim) & labs(title = feature, subtitle = label)
}
read_bins <- function(res) {
  st.dir <- file.path(SPACERANGER, "breast_cancer/HD/patient5_HD/binned_outputs", paste0("square_", res))
  ReadVisiumData(data.frame(samples = file.path(st.dir, "filtered_feature_bc_matrix.h5"),
                            spotfiles = file.path(st.dir, "spatial/tissue_positions.parquet"),
                            imgs = file.path(st.dir, "spatial/tissue_hires_image.png"),
                            json = file.path(st.dir, "spatial/scalefactors_json.json"),
                            resolution = res, sample_id = "patient5_HD"))
}
refs <- list(`BC Atlas` = bc_atlas, SIMPlex = simp)
refs$`BC Atlas`$major_celltypes <- refs$`BC Atlas`$celltype_major
rm(bc_atlas); invisible(gc())
nnls_bins <- function(obj, var.features) {
  DefaultAssay(obj) <- "Spatial"
  obj <- obj |> NormalizeData(verbose = FALSE) |> ScaleData(features = var.features, verbose = FALSE)
  VariableFeatures(obj) <- var.features
  for (r in names(refs)) {
    DefaultAssay(refs[[r]]) <- "RNA"
    obj <- RunNNLS(obj, singlecell_object = refs[[r]], spatial_assay = "Spatial", singlecell_assay = "RNA",
                   groups = "major_celltypes", slot = "data", assay_name = paste0("nnls_", gsub(" ", "", r)))
  }
  obj
}
b48 <- read_bins("048um")
DefaultAssay(b48) <- "Spatial"
b48 <- b48 |> NormalizeData(verbose = FALSE) |> FindVariableFeatures(nfeatures = 2000, verbose = FALSE)
var48 <- VariableFeatures(b48)                       # bin 48's variable features are used for all bin sizes
b48 <- nnls_bins(b48, var48)
b2 <- read_bins("002um")
crd <- GetStaffli(b2)@meta_data
crop <- crd$barcode[crd$pxl_col_in_fullres >= max(crd$pxl_col_in_fullres * 0.4) & crd$pxl_col_in_fullres <= max(crd$pxl_col_in_fullres * 0.6) &
                    crd$pxl_row_in_fullres >= max(crd$pxl_row_in_fullres * 0.45) & crd$pxl_row_in_fullres <= max(crd$pxl_row_in_fullres * 0.65)]
b2 <- nnls_bins(SubsetSTData(b2, spots = crop), var48)
rows <- list(`48um` = list(b48, "nnls_BCAtlas", "nnls_SIMPlex"),
             `16um` = list(hd16, "garvan_major_map", "patspec_major_map"),
             `8um`  = list(hd8, "garvan_major_map", "patspec_major_map"),
             `2um`  = list(b2, "nnls_BCAtlas", "nnls_SIMPlex"))
p <- wrap_plots(unlist(lapply(names(rows), function(r) {
  x <- rows[[r]]
  list(hd_map(x[[1]], x[[2]], "Epithelial", paste(r, "BC Atlas")), hd_map(x[[1]], x[[3]], "Epithelial", paste(r, "SIMPlex")),
       hd_map(x[[1]], x[[2]], "T-cells", paste(r, "BC Atlas")), hd_map(x[[1]], x[[3]], "T-cells", paste(r, "SIMPlex")))
}), recursive = FALSE), ncol = 4)
save_panel(p, "Fig2", "h", "HD_multiresolution_maps", 14, 16)

session_info("03_bc_major")
