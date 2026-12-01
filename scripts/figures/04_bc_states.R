## 04_bc_states: breast cancer fine-grained cell states (snRNA lineages, Visium co-localization, niches,
## ligand-receptor). Panels: Fig. 2j-l, Fig. 3a-h (+ Visium gene maps of Fig. 3i), EDF 8a-f, EDF 9a-f, EDF 10a-e.
## Run from the repo root:  Rscript scripts/figures/04_bc_states.R
##
## Code mirrors scripts/analysis/breast_cancer/analysis_cellStateLevel.ipynb ("CSL") and
## extra_exploration.ipynb ("EXTRA"); cell numbers are 0-based notebook cell indices.
## Deposited inputs replace the notebook's intermediate objects:
##   - VISIUM_breast_allSamples.rds replaces merged_visium_deconSubpopulations(_simplex).rds and the per-section
##     objects (subset by sample_id). Its `subpopulation` (55) and `subpopulation_collapsed` (44) assays are the
##     SIMPlex NNLS deconvolutions (CSL cells 102, 113). There is no `garvan_subpopulation` assay (BC-atlas
##     state deconvolution, CSL cell 154): EDF 9b uses the co-localization matrix saved by the notebook in figs/.
##   - SIMPlex_breast_allSamples.rds replaces integrated_all_subpopulations.rds and the per-lineage
##     sub-integrations (caf/epithelial/immune_subpop_analysis.rds, not deposited). Lineage objects are rebuilt
##     by subsetting the nuclei carrying that lineage's state labels; the lineage UMAPs are recomputed with the
##     notebook's integration steps (CSL cells 11, 39, 67).
## Memory: the two merged objects (~18 GB and ~14 GB in RAM) are never held at the same time.

source(here::here("scripts", "figures", "helpers.R"))
suppressMessages({
  library(igraph); library(heatmap3); library(ggrepel); library(CCPlotR); library(harmony)
})
t_start <- Sys.time()
rootObj <- file.path(SN_RDS, "breast_cancer", "cross_patient")

# CSL cell 109: lineage ("celltype") and patient specificity of each cell state; names use dashes as in the assays
categories <- list(
  "apCAF_classical" = c("shared", "stromal"), "apCAF_TcellMimicry" = c("shared", "stromal"),
  "iCAF_classical" = c("shared", "stromal"), "iCAF_secretory" = c("shared", "stromal"),
  "iCAF_lipid-associated" = c("shared", "stromal"), "mCAF_plastic" = c("shared", "stromal"),
  "mCAF_classical" = c("shared", "stromal"), "mCAF_remodeling" = c("shared", "stromal"),
  "ifnCAF_interferon" = c("shared", "stromal"), "mCAF_patient4-specific" = c("patient4", "stromal"),
  "vCAF" = c("shared", "stromal"), "Adipocytes" = c("shared", "stromal"), "PVL" = c("shared", "stromal"),
  "Endothelial" = c("shared", "stromal"),
  "LumProgenitors_shared" = c("shared", "epithelial"), "Myoepithelial" = c("shared", "epithelial"),
  "LumProgenitors_transitional_pat4" = c("patient4", "epithelial"), "LumProgenitors_Cycl_pat4" = c("patient4", "epithelial"),
  "Cancer_Basal/Cycl_pat4" = c("patient4", "epithelial"), "Cancer_Basal/Plastic_pat4" = c("patient4", "epithelial"),
  "Cancer_Transitional_pat4" = c("patient4", "epithelial"), "Cancer_Cycl_pat2" = c("patient2", "epithelial"),
  "Cancer_LumB_pat2" = c("patient2", "epithelial"), "Cancer_Basal/LumB_pat2" = c("patient2", "epithelial"),
  "Cancer_Basal_pat9" = c("patient9", "epithelial"), "Cancer_Basal/LumA_pat1" = c("patient1", "epithelial"),
  "Cancer_Lum_pat7" = c("patient7", "epithelial"), "Cancer_LumA_pat1" = c("patient1", "epithelial"),
  "Cancer_LumA_pat8" = c("patient8", "epithelial"), "Cancer_Her2_pat9" = c("patient9", "epithelial"),
  "Cancer_Basal_stem-like_pat6" = c("patient6", "epithelial"), "Cancer_Basal_stress_pat6" = c("patient6", "epithelial"),
  "Cancer_Plastic_pat9" = c("patient9", "epithelial"), "Cancer_Basal_EMT_pat5" = c("patient5", "epithelial"),
  "Cancer_Basal_AntigPres_pat5" = c("patient5", "epithelial"), "Cancer_Basal_metabolic_pat5" = c("patient5", "epithelial"),
  "T-cells_atypical" = c("shared", "immune"), "T-cells_CD8_effector" = c("shared", "immune"),
  "T-cells_CD4_naive" = c("shared", "immune"), "T-cells_CD4_Treg" = c("shared", "immune"),
  "B-cells_activated" = c("shared", "immune"), "B/T-mixed_patient4" = c("patient4", "immune"),
  "immune_undefined" = c("shared", "immune"), "T-cells_cycling" = c("shared", "immune"),
  "Myeloid_atypical_patient6" = c("patient6", "immune"), "cDC2-like" = c("shared", "immune"),
  "cDC1-like" = c("shared", "immune"), "Neutrophils" = c("shared", "immune"),
  "Macrophages_monocyte_derived" = c("shared", "immune"), "pDCs" = c("shared", "immune"),
  "Mast_cells" = c("shared", "immune"), "Macrophages_inflammatory" = c("shared", "immune"),
  "Macrophages_interferon" = c("shared", "immune"), "Macrophages_immunoregulatory" = c("shared", "immune"),
  "Macrophages_tissue_resident" = c("shared", "immune"), "Plasma_cells" = c("shared", "immune")
)
names(categories) <- gsub("_", "-", names(categories))
# CSL cell 109: lineage of the collapsed states (subpopulation_collapsed assay)
collapsed_lineage <- c(
  "apCAF-classical", "apCAF-TcellMimicry", "iCAF-classical", "iCAF-secretory", "iCAF-lipid-associated",
  "mCAF-plastic", "mCAF-classical", "mCAF-remodeling", "ifnCAF-interferon", "mCAF-patient4-specific", "vCAF",
  "Adipocytes", "PVL", "Endothelial")
collapsed_lineage <- c(setNames(rep("stromal", length(collapsed_lineage)), collapsed_lineage),
  setNames(rep("epithelial", 11), c("Cancer-Basal", "Cancer-Transitional", "Cancer-Cycling", "Cancer-LumB",
    "Cancer-LumA", "Cancer-Lum", "Cancer-Her2", "Cancer-Other", "LumProgenitors", "LumProgenitors-transitional",
    "Myoepithelial")))
imm <- names(categories)[sapply(categories, `[`, 2) == "immune"]
collapsed_lineage <- c(collapsed_lineage, setNames(rep("immune", length(imm)), imm))
category_colors <- list(
  specificity = c("shared" = "#27AE60", "patient1" = "#F1C40F", "patient2" = "#1ABC9C", "patient4" = "#E67E22",
                  "patient5" = "#F39C12", "patient6" = "#C0392B", "patient7" = "#16A085", "patient8" = "#34495E",
                  "patient9" = "#6C3483"),
  celltype = c("immune" = "#3498DB", "stromal" = "#2ECC71", "epithelial" = "#E74C3C"))

# CSL cell 111 / EXTRA cell 18 (get_cor_matrix): per-spot Spearman correlation of deconvolution proportions
spot_cor <- function(spl, assay) {
  DefaultAssay(spl) <- assay
  data <- FetchData(spl, rownames(spl)) %>% as.data.frame() %>% select(where(~ sum(., na.rm = TRUE) > 0))
  cor_matrix <- cor(data, method = "spearman", use = "pairwise.complete.obs")
  diag(cor_matrix) <- NA
  cor_matrix
}

# CSL cell 104 (plot_individual_maps): one deconvolution map, turbo colours, fixed 0-1 scale unless autoscale
pt_size_for <- function(spl) if (ncol(spl) > 5000) 0.7 else 1.2
state_map <- function(spl, feature, autoscale = FALSE) {
  p <- MapFeatures(spl, features = feature, colors = viridis::turbo(11), label_by = "sample_id",
                   pt_size = pt_size_for(spl), override_plot_dims = TRUE, scale = "shared", ncol = 1)
  if (!autoscale) p <- p & scale_fill_viridis_c(limits = c(0, 1), option = "H")
  p
}
map_n <- function(spls_used, fig, panel, features, note) {
  write_n(data.frame(panel = paste0(fig, "_", panel), section = names(spls_used),
                     n_spots = sapply(spls_used, ncol), features = paste(features, collapse = "; "), value = note),
          fig, panel)
}

############################################################################################
## PART 1: Visium (VISIUM_breast_allSamples.rds)
############################################################################################
mergedVis <- readRDS(file.path(SPATIAL_RDS, "breast_cancer", "cross_patient", "VISIUM_breast_allSamples.rds"))
# Gene maps (Fig. 3i, EDF 10e) need only four genes: keep their log-normalised values, then drop every
# assay except the two cell-state deconvolutions.
map_genes <- c("CXCL12", "C3", "CXCR4", "ITGAX")
gene_data <- LayerData(mergedVis, assay = "Spatial", layer = "data", features = map_genes)
DefaultAssay(mergedVis) <- "subpopulation"
for (a in setdiff(Assays(mergedVis), c("subpopulation", "subpopulation_collapsed"))) mergedVis[[a]] <- NULL
mergedVis[["genes"]] <- CreateAssayObject(data = gene_data)
rm(gene_data); gc()
samples <- sort(unique(mergedVis$sample_id))
spls <- list()
for (sample in samples) spls[[sample]] <- SubsetSTData(mergedVis, expression = sample_id == !!sample)
pat4_id <- "patient4_55um"

## ---- Fig. 3a: one patient-specific cancer state per patient mapped on every section (CSL cell 104, scale 0-1) ----
fig3a_states <- c("Cancer-LumA-pat1", "Cancer-LumB-pat2", "Cancer-Basal/Cycl-pat4", "Cancer-Basal-EMT-pat5",
                  "Cancer-Basal-stress-pat6", "Cancer-Lum-pat7", "Cancer-LumA-pat8", "Cancer-Her2-pat9")
rows_3a <- lapply(samples, function(s) {
  wrap_plots(lapply(fig3a_states, function(f) state_map(spls[[s]], f) & theme(legend.position = "none") &
                      labs(title = NULL, subtitle = NULL)), nrow = 1)
})
save_panel(wrap_plots(rows_3a, ncol = 1) + plot_annotation(caption = paste("columns:", paste(fig3a_states, collapse = ", "),
           "| rows:", paste(samples, collapse = ", "), "| turbo scale 0-1")),
           "Fig3", "a", "patient_state_maps", width = 16, height = 16)
map_n(spls, "Fig3", "a", fig3a_states, "NNLS proportion (subpopulation assay), colour scale fixed 0-1")

## ---- Fig. 3b: patient 4 co-localization heatmap (CSL cell 111) ----
cor_p4 <- spot_cor(spls[[pat4_id]], "subpopulation")
stopifnot(all(rownames(cor_p4) %in% names(categories)))
spec_p4 <- do.call(rbind, lapply(categories[rownames(cor_p4)], function(x)
  c(category_colors$specificity[x[1]], category_colors$celltype[x[2]])))
save_panel_base("Fig3", "b", "colocalization_patient4", 11, 8, {
  heatmap3(cor_p4, margins = c(16, 16), symm = TRUE, RowSideColors = spec_p4[, 2:1], ColSideColors = spec_p4,
           col = colorRampPalette(c("blue", "white", "red"))(20), balanceColor = TRUE,
           RowSideLabs = c("CellType", "Specificity"), ColSideLabs = c("Specificity", "CellType"))
  legend("topright", legend = names(category_colors$specificity), fill = category_colors$specificity,
         title = "Specificity", inset = c(0, 0))
  legend("topright", legend = names(category_colors$celltype), fill = category_colors$celltype,
         title = "CellType", inset = c(0, 0.4))
})
write_sd_matrix(cor_p4, "Fig3", "b", "colocalization_patient4", first_col = "cell_state")
write_n(data.frame(panel = "Fig3_b", correlation = "Spearman, per spot, pairwise.complete.obs",
                   n_spots = ncol(spls[[pat4_id]]), n_sections = 1, n_cell_states = nrow(cor_p4),
                   input = "subpopulation assay (NNLS proportions, patient-specific SIMPlex reference), states with total proportion > 0"),
        "Fig3", "b")

## ---- Fig. 3c: patient 4 niche network (CSL cells 134, 138, 146) ----
set.seed(1)
corMat_network <- cor_p4 |> t()
corMat_network[corMat_network < 0.15] <- 0
network <- graph_from_adjacency_matrix(corMat_network, weighted = TRUE, mode = "undirected", diag = FALSE)
deg <- degree(network, mode = "all")
# CSL cell 138: Louvain at resolution 1.7 (the notebook sets no seed; seed 1 is used here)
set.seed(1)
memb <- membership(cluster_louvain(network, resolution = 1.7))
# CSL cell 140: a niche is a Louvain cluster with > 1 member
niche_ids <- as.integer(names(which(table(memb) > 1)))
# CSL cell 146: manual niche colours and lineage shapes
manual_colors_patient4 <- c("patient4-55um-niche2" = "#3cab17ff", "patient4-55um-niche4" = "#98c9feff",
                            "patient4-55um-niche5" = "#e9124fd3", "patient4-55um-niche8" = "#a146bfff",
                            "patient4-55um-niche7" = "#eb8416ff")
cluster_colors <- sapply(names(memb), function(n) {
  col <- manual_colors_patient4[paste0("patient4-55um-niche", memb[n])]
  if (is.na(col)) "#BDC3C7" else unname(col)
})
node_shapes <- sapply(names(memb), function(n) switch(categories[[n]][2], immune = "circle", stromal = "square", epithelial = "sphere"))
save_panel_base("Fig3", "c", "niche_network_patient4", 4, 4, {
  set.seed(1)
  layout <- layout_with_fr(network)
  par(mar = c(2, 2, 2, 2))
  plot(network, layout = layout, vertex.size = pmax(degree(network, mode = "all") * 2.7, 4),
       vertex.color = cluster_colors, vertex.shape = node_shapes, vertex.frame.color = "white",
       vertex.label.cex = 0.5, vertex.label.family = "Helvetica", vertex.label.color = "black",
       edge.width = pmin(E(network)$weight * 3, 5), edge.color = rgb(0.6, 0.6, 0.6, 0.3),
       main = paste(pat4_id, "- Spatial Niches"))
})
write_sd(igraph::as_data_frame(network, what = "edges") |> rename(state1 = from, state2 = to, spearman_rho = weight),
         "Fig3", "c", "network_edges")
nodes_3c <- data.frame(cell_state = V(network)$name, degree = as.integer(deg[V(network)$name]),
                       lineage = sapply(categories[V(network)$name], `[`, 2),
                       louvain_cluster = as.integer(memb[V(network)$name])) |>
  mutate(niche = ifelse(louvain_cluster %in% niche_ids, paste0("Niche", louvain_cluster), NA))
write_sd(nodes_3c, "Fig3", "c", "network_nodes")
write_n(data.frame(panel = "Fig3_c", n_nodes_cell_states = vcount(network), n_edges = ecount(network),
                   edge_rule = "Spearman rho >= 0.15 (values < 0.15 set to 0), undirected, from the Fig3_b matrix",
                   n_spots = ncol(spls[[pat4_id]]),
                   community = "igraph::cluster_louvain(resolution = 1.7), edge weight = rho, set.seed(1)",
                   n_louvain_clusters = max(memb), n_niches_size_gt1 = length(niche_ids),
                   igraph_version = as.character(packageVersion("igraph"))), "Fig3", "c")

## ---- Fig. 3d: niche labels (CSL cells 140, 144, 146) and histopathology annotation, patient 4 ----
pat4 <- spls[[pat4_id]]
subpop_df <- as.data.frame(t(as.matrix(GetAssayData(pat4, assay = "subpopulation", layer = "data"))))
niche_scores <- sapply(niche_ids, function(id) rowSums(subpop_df[, names(memb)[memb == id], drop = FALSE]))
colnames(niche_scores) <- paste0("patient4-55um-niche", niche_ids)
niche_scores <- scale(niche_scores)  # CSL cell 140: z-score of each niche score across spots
pat4$top_niche <- colnames(niche_scores)[apply(niche_scores, 1, which.max)]
# Histopathology annotation (CSL cell 183): one column per annotation layer
types <- c("epithelial", "immune", "stroma", "additional")
for (type in types) {
  annot <- read.csv(file.path(HISTO_DIR, pat4_id, paste0(type, ".csv")))
  rownames(annot) <- annot$Barcode
  annot <- annot[rownames(annot) %in% colnames(pat4), ]
  annot[annot == ""] <- NA
  pat4 <- AddMetaData(pat4, metadata = annot, col.name = colnames(annot)[2])
}
# Combined label for the map (the notebook has no code for this combination; epithelial > immune > stroma):
pat4$histopathology <- dplyr::case_when(
  pat4$epithelial %in% c("invasive_dense", "invasive_sparse") ~ "Invasive",
  pat4$epithelial == "in_situ_dcis" ~ "DCIS",
  !is.na(pat4$immune) ~ "Immune",
  trimws(pat4$stroma) == "adipose" ~ "Adipose",
  !is.na(pat4$stroma) ~ "Stroma")
p_niche <- MapLabels(pat4, column_name = "top_niche", label_by = "sample_id", colors = manual_colors_patient4,
                     pt_size = 1.4, override_plot_dims = TRUE, drop_na = TRUE) &
  theme(legend.position = "right") & guides(fill = guide_legend(override.aes = list(size = 4)))
p_histo <- MapLabels(pat4, column_name = "histopathology", label_by = "sample_id", pt_size = 1.4,
                     override_plot_dims = TRUE, drop_na = TRUE) &
  theme(legend.position = "right") & guides(fill = guide_legend(override.aes = list(size = 4)))
save_panel(p_niche | p_histo, "Fig3", "d", "niches_histopathology_patient4", width = 14, height = 5)
write_sd(data.frame(spot = colnames(pat4), top_niche = sub("patient4-55um-niche", "Niche", pat4$top_niche),
                    setNames(as.data.frame(niche_scores), sub("patient4-55um-niche", "zscore_Niche", colnames(niche_scores))),
                    histopathology = pat4$histopathology, epithelial = pat4$epithelial, immune = pat4$immune,
                    stroma = trimws(pat4$stroma), check.names = FALSE),
         "Fig3", "d", "spot_niche_histopathology")
write_n(data.frame(panel = "Fig3_d", sample = pat4_id, n_spots = ncol(pat4), n_niches = length(niche_ids),
                   niche_score = "sum of member-state proportions per spot, z-scored across spots; label = highest z-score",
                   histopathology_label = "Invasive (invasive_dense/sparse) > DCIS (in_situ_dcis) > Immune (any immune annotation) > Adipose > Stroma; spots without these annotations not drawn",
                   n_spots_labelled_histopathology = sum(!is.na(pat4$histopathology))), "Fig3", "d")

## ---- Fig. 3e: radial composition around DCIS / invasive borders, patient 4 (CSL cells 185-190) ----
pat4$epithelial[pat4$epithelial %in% c("invasive_dense", "invasive_sparse")] <- "invasive"
pat4$epithelial[pat4$epithelial == "in_situ_dcis"] <- "dcis"
pat4 <- RadialDistance(pat4, column_name = "epithelial", selected_groups = c("invasive", "dcis"), convert_to_microns = TRUE)
color_map <- c(  # CSL cell 189
  "Adipocytes" = "#A9A9A9", "Cancer-Basal/Plastic-pat4" = "#FF9900", "Cancer-Transitional-pat4" = "#FF6347",
  "Cancer-Basal/Cycl-pat4" = "#B20000", "LumProgenitors-Cycl-pat4" = "#27AE60",
  "LumProgenitors-transitional-pat4" = "#82E0AA", "apCAF-classical" = "#8E44AD", "iCAF-classical" = "#FFE066",
  "iCAF-lipid-associated" = "#e4cf7bff", "iCAF-secretory" = "#c4a310ff", "mCAF-classical" = "#800000",
  "mCAF-patient4-specific" = "#A93226", "Macrophages-immunoregulatory" = "#6BAED6",
  "Macrophages-inflammatory" = "#2171B5", "B/T-mixed-pat4" = "#9ECAE1", "pDCs" = "#08519C",
  "B/T-mixed-patient4" = "#C6DBEF")
DefaultAssay(pat4) <- "subpopulation"
sel_genes <- rownames(pat4)
radial_long <- list(); radial_top <- list(); radial_n <- list(); radial_plots <- list()
for (radial_distance_col in c("r_dist_dcis", "r_dist_invasive")) {
  pdat <- FetchData(pat4, vars = c(sel_genes, radial_distance_col))
  bin_width <- 100
  pdat$bin_r_dist <- round(pdat[[radial_distance_col]] / bin_width) * bin_width
  pdat_long <- pdat %>%
    filter(.data[[radial_distance_col]] > -1000 & .data[[radial_distance_col]] < 2000) %>%
    pivot_longer(all_of(sel_genes), names_to = "variable", values_to = "value") %>%
    filter(!grepl("^Plasma[_-]?cells$", variable, ignore.case = TRUE))
  diff_df <- pdat_long %>%
    mutate(region = ifelse(.data[[radial_distance_col]] >= 0, "positive", "negative")) %>%
    group_by(variable, region) %>%
    summarise(mean_value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = region, values_from = mean_value, values_fill = 0) %>%
    mutate(diff = abs(positive - negative))
  top_vars <- diff_df %>% arrange(desc(diff)) %>% slice_head(n = 10) %>% pull(variable)
  pdat_long_top <- pdat_long %>%
    filter(variable %in% top_vars) %>%
    group_by(bin_r_dist, variable) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop")
  border <- sub("r_dist_", "", radial_distance_col)
  radial_plots[[border]] <- ggplot(pdat_long_top, aes(x = bin_r_dist, y = value, fill = variable)) +
    geom_area(position = "fill") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#787171", linewidth = 1) +
    scale_fill_manual(values = color_map, drop = TRUE) +
    annotate("text", x = 20, y = 1.02, label = ifelse(border == "invasive", "  Invasive border", "  DCIS border"),
             vjust = 0, hjust = 0, size = 4) +
    scale_x_continuous(name = "Distance (µm)") + scale_y_continuous(name = "Proportion") +
    theme_classic()
  # geom_area(position = "fill") rescales each bin to 1: proportion_of_top10 is the plotted height
  radial_long[[border]] <- pdat_long_top |>
    group_by(bin_r_dist) |> mutate(proportion_of_top10 = value / sum(value)) |> ungroup() |>
    transmute(border, distance_bin_um = bin_r_dist, cell_state = variable, mean_spot_proportion = value, proportion_of_top10)
  radial_top[[border]] <- diff_df |> arrange(desc(diff)) |> mutate(border = border, rank = row_number(), in_top10 = rank <= 10)
  radial_n[[border]] <- pdat %>%
    filter(.data[[radial_distance_col]] > -1000 & .data[[radial_distance_col]] < 2000) %>%
    count(bin_r_dist, name = "n_spots") |> transmute(border, distance_bin_um = bin_r_dist, n_spots)
}
save_panel(radial_plots$dcis | radial_plots$invasive, "Fig3", "e", "radial_composition_patient4", width = 20, height = 5)
write_sd(left_join(bind_rows(radial_long), bind_rows(radial_n), by = c("border", "distance_bin_um")),
         "Fig3", "e", "radial_composition")
write_sd(bind_rows(radial_top) |> select(border, rank, cell_state = variable, mean_inside = negative,
                                         mean_outside = positive, abs_diff = diff, in_top10),
         "Fig3", "e", "top10_selection")
write_n(data.frame(panel = "Fig3_e", n_sections = 1, sample = pat4_id,
                   n_spots_dcis_window = sum(pat4$r_dist_dcis > -1000 & pat4$r_dist_dcis < 2000, na.rm = TRUE),
                   n_spots_invasive_window = sum(pat4$r_dist_invasive > -1000 & pat4$r_dist_invasive < 2000, na.rm = TRUE),
                   n_cell_states_shown = 10, bin_width_um = 100,
                   note = "per-bin spot counts in the n_spots column of Fig3_e_radial_composition.csv; distances in microns (semla RadialDistance), negative = inside the region"),
        "Fig3", "e")

## ---- Fig. 3f, 3g (maps), EDF 9f (SIMPlex row): patient 4 state maps, scale 0-1 (CSL cell 104) ----
maps_fixed <- list(
  list("Fig3", "f", "state_maps_patient4", c("LumProgenitors-transitional-pat4", "Cancer-Basal/Plastic-pat4", "mCAF-classical", "apCAF-classical")),
  list("Fig3", "g", "iCAF_maps_patient4", c("iCAF-secretory", "iCAF-classical")),
  list("EDF9", "f", "simplex_state_maps_patient4", c("LumProgenitors-transitional-pat4", "LumProgenitors-Cycl-pat4", "iCAF-secretory",
                                                     "iCAF-classical", "Cancer-Basal/Plastic-pat4", "Cancer-Basal/Cycl-pat4", "B-cells-activated")))
for (m in maps_fixed) {
  p <- wrap_plots(lapply(m[[4]], function(f) state_map(pat4, f)), nrow = 1)
  save_panel(p, m[[1]], m[[2]], m[[3]], width = 4 * length(m[[4]]), height = 4)
}
map_n(list(patient4_55um = pat4), "Fig3", "f", maps_fixed[[1]][[4]], "NNLS proportion, colour scale fixed 0-1")
map_n(list(patient4_55um = pat4), "EDF9", "f", maps_fixed[[3]][[4]], "NNLS proportion, colour scale fixed 0-1 (SIMPlex row only)")

## ---- EDF 9e: mCAF state maps, patient 4, autoscaled (CSL cell 104 with autoscale = TRUE) ----
edf9e_states <- c("mCAF-classical", "mCAF-patient4-specific", "mCAF-plastic", "mCAF-remodeling")
save_panel(wrap_plots(lapply(edf9e_states, function(f) state_map(pat4, f, autoscale = TRUE)), ncol = 2),
           "EDF9", "e", "mCAF_maps_patient4", width = 8, height = 8)
map_n(list(patient4_55um = pat4), "EDF9", "e", edf9e_states, "NNLS proportion, colour scale per map")

## ---- EDF 9d: histopathology annotation layers, patient 4 (CSL cell 183) ----
pat4_annot <- spls[[pat4_id]]
for (type in c("epithelial", "stroma", "immune")) {
  annot <- read.csv(file.path(HISTO_DIR, pat4_id, paste0(type, ".csv")))
  rownames(annot) <- annot$Barcode
  annot <- annot[rownames(annot) %in% colnames(pat4_annot), ]
  annot[annot == ""] <- NA
  pat4_annot <- AddMetaData(pat4_annot, metadata = annot, col.name = colnames(annot)[2])
}
p_list <- lapply(c("epithelial", "stroma", "immune"), function(type)
  MapLabels(pat4_annot, column_name = type, ncol = 1, label_by = "sample_id", override_plot_dims = TRUE,
            drop_na = TRUE, pt_size = 0.9))
save_panel(wrap_plots(p_list, ncol = 3) & guides(fill = guide_legend(override.aes = list(size = 6), ncol = 1)) &
             theme(legend.position = "right"), "EDF9", "d", "histopathology_annotation_patient4", width = 15, height = 5)
rm(pat4_annot)

## ---- Fig. 3i (Visium gene maps) and EDF 10e: genes and sender/receiver states, patient 4 (CSL cell 220) ----
gene_map <- function(obj, genes, assay) {
  DefaultAssay(obj) <- assay
  MapFeatures(obj, features = genes, pt_size = 1, ncol = length(genes), drop_na = TRUE, label_by = "sample_id",
              colors = viridis::turbo(11), override_plot_dims = TRUE)
}
save_panel(gene_map(pat4, c("CXCR4", "CXCL12", "C3"), "genes"), "Fig3", "i", "visium_gene_maps_patient4", width = 15, height = 5)
save_panel(gene_map(pat4, c("CXCL12", "C3", "CXCR4", "ITGAX"), "genes") / gene_map(pat4, c("iCAF-classical", "B-cells-activated"), "subpopulation"),
           "EDF10", "e", "gene_state_maps_patient4", width = 20, height = 10)
map_n(list(patient4_55um = pat4), "Fig3", "i", c("CXCR4", "CXCL12", "C3"), "log-normalised Visium expression (Spatial data layer)")
map_n(list(patient4_55um = pat4), "EDF10", "e", c("CXCL12", "C3", "CXCR4", "ITGAX", "iCAF-classical", "B-cells-activated"),
      "genes: log-normalised Visium expression; states: NNLS proportion; shared colour scale within genes and within states")

## ---- EDF 9a: collapsed states, all sections pooled (CSL cells 113, 118) ----
cor_all <- spot_cor(mergedVis, "subpopulation_collapsed")
stopifnot(all(rownames(cor_all) %in% names(collapsed_lineage)))
ct_all <- category_colors$celltype[collapsed_lineage[rownames(cor_all)]]
save_panel_base("EDF9", "a", "colocalization_simplex_all_sections", 12, 8, {
  heatmap3(cor_all, margins = c(12, 12), symm = TRUE, RowSideColors = ct_all, ColSideColors = ct_all,
           col = colorRampPalette(c("blue", "white", "red"))(100), balanceColor = TRUE,
           RowSideLabs = c("CellType"), ColSideLabs = c("CellType"))
  legend("topright", legend = names(category_colors$celltype), fill = category_colors$celltype, title = "CellType",
         inset = c(0, 0), bty = "n", cex = 1)
})
write_sd_matrix(cor_all, "EDF9", "a", "colocalization_simplex_all_sections", first_col = "cell_state")
write_n(data.frame(panel = "EDF9_a", correlation = "Spearman, per spot, pairwise.complete.obs, all sections pooled",
                   n_spots = ncol(mergedVis), n_sections = length(samples), n_cell_states = nrow(cor_all),
                   input = "subpopulation_collapsed assay (patient-specific states summed into shared categories)"),
        "EDF9", "a")

## ---- EDF 9c: Spearman threshold sensitivity (EXTRA cells 18-19) ----
cor_thr <- 0.15
thr_grid <- seq(0, 0.4, by = 0.005)
network_at_thr <- function(cor_mat, thr) {
  nodes <- colnames(cor_mat)
  cor_net <- t(cor_mat)
  cor_net[cor_net < thr] <- 0
  net <- graph_from_adjacency_matrix(cor_net, weighted = TRUE, mode = "undirected", diag = FALSE)
  set.seed(1)
  memb <- as.integer(membership(cluster_louvain(net)))
  names(memb) <- nodes
  cluster_sizes <- as.integer(table(memb))
  list(membership = memb, n_edges = ecount(net), n_clusters = length(cluster_sizes),
       mean_cluster_size = mean(cluster_sizes), median_cluster_size = median(cluster_sizes))
}
partition_ari <- function(x, y) {  # EXTRA cell 18 fallback ARI (used when mclust is not installed)
  if (requireNamespace("mclust", quietly = TRUE)) return(mclust::adjustedRandIndex(as.integer(x), as.integer(y)))
  x <- as.integer(factor(x)); y <- as.integer(factor(y))
  tab <- table(x, y)
  comb2 <- function(n) { n <- as.numeric(n); ifelse(n < 2, 0, n * (n - 1) / 2) }
  a <- sum(comb2(tab)); b <- sum(comb2(rowSums(tab))); c <- sum(comb2(colSums(tab))); d <- comb2(sum(tab))
  denom <- (b + c) / 2 - b * c / d
  if (!is.finite(denom) || denom == 0) return(as.numeric(length(unique(x)) == 1L && length(unique(y)) == 1L))
  (a - b * c / d) / denom
}
cor_mats <- lapply(spls, spot_cor, assay = "subpopulation")
sens_df <- do.call(rbind, lapply(names(cor_mats), function(sample) {
  cor_mat <- cor_mats[[sample]]
  nodes <- colnames(cor_mat)
  ref_memb <- network_at_thr(cor_mat, cor_thr)$membership
  do.call(rbind, lapply(thr_grid, function(thr) {
    net_info <- network_at_thr(cor_mat, thr)
    data.frame(sample = sample, threshold = thr, ari = partition_ari(ref_memb[nodes], net_info$membership[nodes]),
               n_edges = net_info$n_edges, n_clusters = net_info$n_clusters,
               mean_cluster_size = net_info$mean_cluster_size, median_cluster_size = net_info$median_cluster_size)
  }))
}))
sens_summary <- sens_df %>% group_by(threshold) %>%
  summarise(mean_ari = mean(ari), sd_ari = sd(ari), mean_n_edges = mean(n_edges), sd_n_edges = sd(n_edges),
            mean_n_clusters = mean(n_clusters), sd_n_clusters = sd(n_clusters),
            mean_mean_cluster_size = mean(mean_cluster_size), sd_mean_cluster_size = sd(mean_cluster_size),
            mean_median_cluster_size = mean(median_cluster_size), sd_median_cluster_size = sd(median_cluster_size),
            .groups = "drop") |> mutate(n_sections = length(cor_mats))
theme_compact <- theme_bw(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 9, margin = margin(b = 2)), plot.margin = margin(2, 2, 2, 2),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 6.5), legend.title = element_text(size = 7.5),
        legend.box.spacing = unit(0.15, "cm"))
thr_vline <- geom_vline(xintercept = cor_thr, linetype = "dashed", colour = "#E74C3C", linewidth = 0.5)
p_ari <- ggplot(sens_df, aes(threshold, ari, colour = sample, group = sample)) +
  geom_line(alpha = 0.35, linewidth = 0.5) +
  geom_ribbon(data = sens_summary, aes(x = threshold, ymin = mean_ari - sd_ari, ymax = mean_ari + sd_ari),
              inherit.aes = FALSE, fill = "#3498DB", alpha = 0.25) +
  geom_line(data = sens_summary, aes(x = threshold, y = mean_ari), inherit.aes = FALSE, colour = "#2C3E50", linewidth = 1) +
  thr_vline +
  annotate("text", x = cor_thr, y = 0.04, hjust = -0.05, vjust = 0, label = "reference\n(r = 0.15)",
           colour = "#E74C3C", size = 2.6, lineheight = 0.9) +
  scale_x_continuous(limits = c(0, 0.4), breaks = seq(0, 0.4, 0.1)) + scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Threshold under test (T)", y = "ARI (Adjusted Rand Index)", title = "Cluster composition vs r = 0.15 reference") +
  theme_compact + theme(legend.position = "none")
right_max <- max(c(sens_summary$mean_n_clusters, sens_summary$mean_median_cluster_size), na.rm = TRUE)
edge_scale <- max(sens_summary$mean_n_edges, na.rm = TRUE) / right_max
size_plot <- rbind(
  data.frame(threshold = sens_summary$threshold, metric = "Edges", y = sens_summary$mean_n_edges),
  data.frame(threshold = sens_summary$threshold, metric = "Clusters", y = sens_summary$mean_n_clusters * edge_scale),
  data.frame(threshold = sens_summary$threshold, metric = "Median cluster size", y = sens_summary$mean_median_cluster_size * edge_scale))
p_size <- ggplot(size_plot, aes(x = threshold, y = y, colour = metric)) +
  geom_line(linewidth = 1) + thr_vline +
  scale_x_continuous(limits = c(0, 0.4), breaks = seq(0, 0.4, 0.1)) +
  scale_colour_manual(values = c("Edges" = "#8E44AD", "Clusters" = "#E67E22", "Median cluster size" = "#16A085")) +
  labs(x = "Correlation threshold", y = "Mean # edges", colour = NULL, title = "Network size (cohort mean)") +
  scale_y_continuous(sec.axis = sec_axis(~ . / edge_scale, name = "Clusters / median cluster size")) +
  theme_compact +
  theme(axis.title.y = element_text(colour = "#8E44AD"), axis.title.y.right = element_text(colour = "grey30"),
        legend.position = "bottom", legend.key.width = unit(0.5, "cm"), legend.text = element_text(size = 6.5))
save_panel(p_ari / p_size, "EDF9", "c", "threshold_sensitivity", width = 4, height = 7)
write_sd(sens_df, "EDF9", "c", "threshold_sensitivity_per_section")
write_sd(sens_summary, "EDF9", "c", "threshold_sensitivity_summary")
write_n(data.frame(panel = "EDF9_c", n_sections = length(cor_mats), sample = names(cor_mats),
                   n_spots = sapply(spls, ncol), n_cell_states_nodes = sapply(cor_mats, nrow),
                   thresholds = "0 to 0.4 by 0.005 (81)", reference_threshold = cor_thr,
                   community = "igraph::cluster_louvain(net), default resolution 1, set.seed(1) before each call",
                   ari = if (requireNamespace("mclust", quietly = TRUE)) "mclust::adjustedRandIndex" else "adjusted Rand index (pair-counting formula; mclust not installed)",
                   right_axis_scale_factor = edge_scale),
        "EDF9", "c")

n_spots_by_section <- sapply(spls, ncol)
rm(mergedVis, spls, pat4); gc()

############################################################################################
## PART 2: single-nucleus (SIMPlex_breast_allSamples.rds)
############################################################################################
int.all <- readRDS(file.path(rootObj, "SIMPlex_breast_allSamples.rds"))
int.all$patient_ID <- sub("_.*$", "", as.character(int.all$sample))  # EXTRA cell 22: not stored in the deposit
int.all[["SCT"]] <- NULL
gc()

## ---- EDF 8a,b: patient and subtype distribution per cell state (CSL cells 24, 99, 128) ----
# CSL cell 99 removes low-confidence labels with subset(subpopulation != x), which also drops NA labels;
# done on the metadata only. In the deposited object these labels are already NA (52 final states).
meta <- int.all@meta.data
meta <- meta[which(!meta$subpopulation %in% c("B-cells", "CAFs", "T-cells", "Myeloid", "Plasmablasts",
                                              "immune_undefined", "CAF_unassigned", "apCAF_TNBC-enriched")), ]
distribution_data <- function(meta, metadata_column, fill) {
  plot_data <- meta %>%
    dplyr::count(!!rlang::sym(metadata_column), !!rlang::sym(fill)) %>%
    dplyr::group_by(!!rlang::sym(metadata_column)) %>%
    dplyr::mutate(percentage = n / sum(n) * 100)
  entropy <- plot_data %>%
    dplyr::group_by(!!rlang::sym(metadata_column)) %>%
    dplyr::summarize(entropy = -sum(percentage / 100 * log2(percentage / 100)))
  plot_data %>% dplyr::left_join(entropy, by = metadata_column) %>% dplyr::arrange(entropy)
}
plot_distribution <- function(plot_data, metadata_column, fill) {  # CSL cell 24 (plotting part)
  ggplot(plot_data, aes(x = reorder(!!rlang::sym(metadata_column), entropy), y = percentage, fill = !!rlang::sym(fill))) +
    geom_bar(stat = "identity") +
    labs(x = "Subpopulations", y = "Percentage", fill = "Metadata") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 55, hjust = 1), plot.margin = margin(t = 10, r = 10, b = 10, l = 30))
}
for (p in c("a", "b")) {
  fill <- if (p == "a") "patient_ID" else "subtype"
  d <- distribution_data(meta, "subpopulation", fill)
  save_panel(plot_distribution(d, "subpopulation", fill), "EDF8", p, paste0(fill, "_distribution"), width = 10, height = 4.5)
  write_sd(d |> group_by(subpopulation) |> mutate(n_nuclei_in_state = sum(n)) |> ungroup() |>
             rename(cell_state = subpopulation, n_nuclei = n),
           "EDF8", p, paste0(fill, "_distribution"))
  write_n(data.frame(panel = paste0("EDF8_", p), n_nuclei = nrow(meta), n_cell_states = length(unique(meta$subpopulation)),
                     n_samples = length(unique(meta$sample)), n_patients = length(unique(meta$patient_ID)),
                     note = "bars ordered by Shannon entropy (log2) of the distribution; per-state nuclei in n_nuclei_in_state"),
          "EDF8", p)
}

## ---- Fig. 2j,k,l: lineage UMAPs (CSL cells 11, 39, 67 integration; DimPlot by state) ----
## ---- and lineage average profiles for EDF 8d,e,f (CSL cells 18, 44, 72) ----
lin_states <- list(
  epithelial = sort(unique(int.all$subpopulation[which(int.all$lineage == "epithelial")])),
  caf = c("apCAF_classical", "apCAF_TcellMimicry", "iCAF_classical", "iCAF_secretory", "iCAF_lipid-associated", "vCAF",
          "mCAF_plastic", "mCAF_classical", "mCAF_remodeling", "ifnCAF_interferon", "mCAF_patient4-specific"),
  immune = sort(unique(int.all$subpopulation[which(int.all$lineage == "immune")])))
umap_panels <- c(epithelial = "j", caf = "k", immune = "l")
umap_titles <- c(epithelial = "Epithelial", caf = "Fibroblasts", immune = "Immune")
lin_avg <- list(); lin_n <- list()
for (lin in names(lin_states)) {
  int <- subset(int.all, cells = colnames(int.all)[which(int.all$subpopulation %in% lin_states[[lin]])])
  DefaultAssay(int) <- "RNA"
  int$seurat_clusters <- int$subpopulation
  # CSL cells 11 / 39 / 67: lineage integration (Harmony on patient_ID, theta = 0) and UMAP
  set.seed(1)
  int <- int %>% NormalizeData() %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose = FALSE)
  int <- RunHarmony(int, "patient_ID", theta = 0, verbose = FALSE)
  int <- RunUMAP(int, dims = 1:30, reduction = "harmony", verbose = FALSE)
  p_umap <- DimPlot(int, reduction = "umap", group.by = "seurat_clusters", label = FALSE, raster = FALSE) +
    ggtitle(umap_titles[[lin]])
  save_panel(p_umap, "Fig2", umap_panels[[lin]], paste0(lin, "_state_UMAP"), width = 8, height = 6)
  write_n(data.frame(panel = paste0("Fig2_", umap_panels[[lin]]), lineage = lin, n_nuclei = ncol(int),
                     n_cell_states = length(unique(int$seurat_clusters)), n_patients = length(unique(int$patient_ID)),
                     embedding = "recomputed: NormalizeData, FindVariableFeatures (2000), ScaleData, RunPCA, RunHarmony(patient_ID, theta = 0), RunUMAP(harmony dims 1:30), set.seed(1)"),
          "Fig2", umap_panels[[lin]])
  # CSL cells 18 / 44 / 72: scaled average profiles over the lineage's 3,000 variable genes
  Idents(int) <- "seurat_clusters"
  int <- FindVariableFeatures(int, selection.method = "vst", nfeatures = 3000)
  int <- ScaleData(int)
  genesSub <- VariableFeatures(int)
  subAvg <- AverageExpression(int, group.by = "seurat_clusters", return.seurat = TRUE, assays = "RNA")
  subAvg <- ScaleData(subAvg)
  lin_avg[[lin]] <- FetchData(object = subAvg, vars = genesSub, layer = "scale.data")
  lin_n[[lin]] <- as.data.frame(table(cell_state = as.character(int$seurat_clusters)), responseName = "n_nuclei")
  rm(int, subAvg); gc()
}

## ---- Fig. 3g, EDF 10a,b: volcano plots (CSL cells 193-196) ----
volcano_compare <- function(seurat_obj, meta_col, group1, group2, logfc.threshold = 0.25, min.pct = 0.1, top_n = 10) {
  genes <- rownames(seurat_obj)
  seurat_obj <- subset(seurat_obj, features = genes[!grepl("^DEPRECATED-", genes)])
  Idents(seurat_obj) <- seurat_obj@meta.data[[meta_col]]
  degs <- FindMarkers(seurat_obj, ident.1 = group1, ident.2 = group2, logfc.threshold = logfc.threshold,
                      min.pct = min.pct, test.use = "wilcox")
  degs$gene <- rownames(degs)
  top_genes <- bind_rows(degs %>% arrange(p_val_adj) %>% head(top_n),
                         degs %>% arrange(desc(abs(avg_log2FC))) %>% head(top_n)) %>% distinct(gene, .keep_all = TRUE)
  p <- ggplot(degs, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
    geom_point(aes(color = avg_log2FC > 0), alpha = 0.7) +
    scale_color_manual(values = c("TRUE" = "firebrick", "FALSE" = "royalblue"), labels = c(group2, group1)) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
    geom_text_repel(data = top_genes, aes(label = gene), size = 3.5, max.overlaps = Inf, box.padding = 0.5,
                    point.padding = 0.3, segment.color = "gray50", seed = 1) +
    theme_classic(base_size = 14) +
    labs(title = paste("Differential expression:", group1, "vs", group2), x = "Average log2 fold change",
         y = "-log10(adj. p-value)", color = "Enriched in")
  list(DEGs = degs, plot = p, top_genes = top_genes$gene, n1 = sum(Idents(seurat_obj) == group1),
       n2 = sum(Idents(seurat_obj) == group2), n_genes_assay = nrow(seurat_obj[[DefaultAssay(seurat_obj)]]),
       assay = DefaultAssay(seurat_obj))
}
volcanoes <- list(
  list("Fig3", "g", "volcano_iCAF_secretory_vs_classical", "iCAF_secretory", "iCAF_classical"),
  list("EDF10", "a", "volcano_LumProg_pat4_vs_shared", "LumProgenitors_transitional_pat4", "LumProgenitors_shared"),
  list("EDF10", "b", "volcano_mCAF_pat4_vs_classical", "mCAF_patient4-specific", "mCAF_classical"))
for (v in volcanoes) {
  # restricted to the two compared groups first (memory); FindMarkers uses only these nuclei and the
  # Bonferroni n (genes in the assay) is unchanged
  two <- subset(int.all, cells = colnames(int.all)[which(int.all$subpopulation %in% c(v[[4]], v[[5]]))])
  res <- volcano_compare(two, "subpopulation", group1 = v[[4]], group2 = v[[5]])
  rm(two)
  save_panel(res$plot, v[[1]], v[[2]], v[[3]], width = 8, height = 4)
  degs <- res$DEGs
  write_sd(data.frame(gene = degs$gene, avg_log2FC = degs$avg_log2FC, pct.1 = degs$pct.1, pct.2 = degs$pct.2,
                      p_val = degs$p_val, p_val_adj = degs$p_val_adj, neg_log10_p_val_adj = -log10(degs$p_val_adj),
                      labelled = degs$gene %in% res$top_genes),
           v[[1]], v[[2]], v[[3]])
  write_n(data.frame(panel = paste0(v[[1]], "_", v[[2]]), group1 = v[[4]], group2 = v[[5]], n_group1 = res$n1,
                     n_group2 = res$n2, n_unit = "nuclei (all samples, incl. Visium HD-matched snRNA)",
                     n_genes_tested_returned = nrow(degs)), v[[1]], v[[2]])
  write_stats(data.frame(
    panel = paste0(v[[1]], "_", v[[2]]), comparison = paste(v[[4]], "vs", v[[5]]), n_group1 = res$n1, n_group2 = res$n2,
    test = "Wilcoxon rank-sum (Seurat FindMarkers, test.use = 'wilcox')", sidedness = "two-sided",
    correction = "Bonferroni (p_val_adj = p_val x number of genes in assay, capped at 1)",
    n_genes_in_assay_for_bonferroni = res$n_genes_assay, assay = res$assay, layer = "data (log-normalised)",
    logfc.threshold = 0.25, min.pct = 0.1,
    other_filters = "genes starting 'DEPRECATED-' removed before testing; y-axis = -log10(p_val_adj); dashed lines |log2FC| = 1, p_val_adj = 0.05",
    n_genes_p_val_adj_lt_0.05 = sum(degs$p_val_adj < 0.05), n_genes_p_val_adj_zero = sum(degs$p_val_adj == 0),
    min_nonzero_p_val = min(degs$p_val[degs$p_val > 0]), seurat_version = as.character(packageVersion("Seurat"))),
    v[[1]], v[[2]])
}
rm(int.all); gc()

############################################################################################
## PART 3: ligand-receptor (Fig. 3h, EDF 10c,d) (CSL cells 200-216)
############################################################################################
# celltalker (scramble_times = 10, permutation based) was run on patient 4 nuclei (CSL cells 200-202) and the
# FDR-filtered result saved to resources/pat4_celltalker_interactions.csv; that table is the input here.
# CSL cell 204: spatial filter with the patient 4 co-localization matrix (Fig3_b, computed above).
interactions <- read.csv(file.path(RESOURCES, "pat4_celltalker_interactions.csv"))
mtx <- pmax(cor_p4, t(cor_p4))
spatial_long <- as.data.frame(as.table(as.matrix(mtx))) %>%
  setNames(c("cell_type1", "cell_type2", "spatial_corr")) %>% mutate(across(c(cell_type1, cell_type2), as.character))
top_stats <- interactions %>%
  left_join(spatial_long, by = c("cell_type1", "cell_type2")) %>%
  filter(!is.na(spatial_corr), spatial_corr > 0.15) %>%
  filter(p_val_adj < 0.05, value > 0)
# CSL cells 207, 210
cc <- top_stats %>% select(source = cell_type1, target = cell_type2, interaction, score = value) %>%
  separate(interaction, into = c("ligand", "receptor"), sep = "_") %>% select(source, target, ligand, receptor, score)
cell_cols <- c(
  "T-cells-CD8-effector" = "#4682B4", "T-cells-CD4-Treg" = "#1E90FF", "T-cells-atypical" = "#003366",
  "B-cells-activated" = "#6bd6d4ff", "B/T-mixed-patient4" = "#C6DBEF", "Plasma-cells" = "#1CA9C9", "pDCs" = "#08519C",
  "Macrophages-monocyte-derived" = "#003780ff", "mCAF-remodeling" = "#990F02", "mCAF-plastic" = "#B22222",
  "mCAF-patient4-specific" = "#A93226", "mCAF-classical" = "#800000", "iCAF-classical" = "#f6d46cff",
  "iCAF-secretory" = "#c4a310ff", "apCAF-classical" = "#8E44AD", "Myoepithelial" = "#27AE60",
  "LumProgenitors-transitional-pat4" = "#82E0AA", "LumProgenitors-Cycl-pat4" = "#145A32",
  "Cancer-Transitional-pat4" = "#FF6347", "Cancer-Basal/Plastic-pat4" = "#FF9900", "Cancer-Basal/Cycl-pat4" = "#B20000",
  "Endothelial" = "#de88a9ff")
stopifnot(all(c(cc$source, cc$target) %in% names(cell_cols)))
cc$source <- factor(cc$source, levels = names(cell_cols))
cc$target <- factor(cc$target, levels = names(cell_cols))
# CSL cell 212: heatmap of the number of interactions per sender/receiver pair
save_panel(cc_heatmap(cc) + theme(axis.text.x = element_text(angle = 270, vjust = 0.5, hjust = 0)),
           "EDF10", "c", "interaction_count_heatmap", width = 8, height = 8)
# CSL cell 214: dot plot of the top 100 interactions by score
save_panel(cc_dotplot(cc, option = "B", n_top_ints = 100), "EDF10", "d", "LR_dotplot_top100", width = 8, height = 12)
# CSL cell 216: circos of the top 100 interactions (option B does not use exp_df)
save_panel_base("Fig3", "h", "LR_circos_top100", 15, 15, {
  print(cc_circos(cc, cell_cols = cell_cols, option = "B", n_top_ints = 100))
})
cc_chr <- cc |> mutate(source = as.character(source), target = as.character(target))
write_sd(top_stats |> separate(interaction, into = c("ligand", "receptor"), sep = "_") |>
           select(sender = cell_type1, receiver = cell_type2, ligand, receptor, score = value, scram_mean, scram_sd,
                  p_val, p_val_adj_fdr = p_val_adj, interact_ratio, spatial_spearman_rho = spatial_corr),
         "EDF10", "c", "all_filtered_interactions")
write_sd(cc |> group_by(source, target, .drop = FALSE) |> tally(name = "n_interactions") |> ungroup() |>
           mutate(across(c(source, target), as.character)) |> rename(sender = source, receiver = target),
         "EDF10", "c", "interaction_counts")
top100 <- cc_chr |> slice_max(order_by = score, n = 100) |> arrange(desc(score)) |>
  rename(sender = source, receiver = target)
write_sd(top100, "EDF10", "d", "LR_dotplot_top100")
write_sd(top100, "Fig3", "h", "circos_top100")
n_lr <- data.frame(
  n_interactions_after_filters = nrow(cc), n_top_shown = nrow(top100),
  n_lr_pairs_top = nrow(distinct(top100, ligand, receptor)), n_cell_pairs_top = nrow(distinct(top100, sender, receiver)),
  n_cell_states = length(unique(c(cc_chr$source, cc_chr$target))),
  n_nuclei = "patient 4 snRNA nuclei (patient4_55um + patient4_HD)",
  filters = "celltalker FDR (BH over all tested interactions) < 0.05, score > 0, spatial Spearman rho (patient 4 Visium, max of both directions) > 0.15; number_cells_required = 30, min_expression = 200, max_expression = 20000, scramble_times = 10, ramilowski_pairs",
  input = "resources/pat4_celltalker_interactions.csv (celltalker output)")
for (p in list(c("Fig3", "h"), c("EDF10", "c"), c("EDF10", "d"))) write_n(cbind(panel = paste0(p[1], "_", p[2]), n_lr), p[1], p[2])

############################################################################################
## PART 4: reference atlases (EDF 8d,e,f; CSL cells 18, 44, 72) and EDF 9b
############################################################################################
atlas_panel <- function(natData, subData, fig, panel, desc, ref_name, n_ref_cells, lin, margins) {
  common_genes <- Reduce(intersect, list(colnames(natData), colnames(subData)))
  correlation <- cor(t(natData[, common_genes]), t(subData[, common_genes]))
  save_panel_base(fig, panel, desc, 10, 8, heatmap3(correlation, margins = margins, scale = "none"))
  write_sd_matrix(correlation, fig, panel, desc, first_col = paste0(ref_name, "_type"))
  write_n(data.frame(panel = paste0(fig, "_", panel), correlation = "Pearson", n_shared_variable_genes = length(common_genes),
                     n_reference_types = nrow(correlation), n_simplex_states = ncol(correlation),
                     n_nuclei_simplex = sum(lin_n[[lin]]$n_nuclei), n_cells_reference = n_ref_cells,
                     nuclei_per_state = paste(paste0(lin_n[[lin]]$cell_state, "=", lin_n[[lin]]$n_nuclei), collapse = "; ")),
          fig, panel)
}
ref_avg <- function(nat, group) {
  Idents(nat) <- group
  genesNat <- VariableFeatures(nat)
  natAvg <- ScaleData(AverageExpression(nat, group.by = group, return.seurat = TRUE, assays = "RNA"))
  FetchData(object = natAvg, vars = genesNat, layer = "scale.data")
}
## EDF 8e: CAF states vs Cords et al. 2023 (CSL cell 18)
nat <- readRDS(file.path(EXT_REFS, "CAF_Cords2023", "BREAST_fibro_tumour.rds"))
atlas_panel(ref_avg(nat, "CAFtype"), lin_avg$caf, "EDF8", "e", "CAF_vs_Cords2023_pearson", "Cords2023", ncol(nat), "caf", c(13, 10))
rm(nat); gc()
## EDF 8d,f: epithelial and immune states vs Wu et al. 2021 (CSL cells 44, 72)
bc_atlas <- readRDS(file.path(EXT_REFS, "BC_atlas", "miniatlas.rds"))
nat <- subset(bc_atlas, subset = celltype_major %in% c("Normal Epithelial", "Cancer Epithelial"))
atlas_panel(ref_avg(nat, "celltype_minor"), lin_avg$epithelial, "EDF8", "d", "epithelial_vs_Wu2021_pearson", "Wu2021", ncol(nat), "epithelial", c(13, 10))
nat <- subset(bc_atlas, subset = celltype_major %in% c("T-cells", "B-cells", "Myeloid", "Plasmablasts"))
atlas_panel(ref_avg(nat, "celltype_minor"), lin_avg$immune, "EDF8", "f", "immune_vs_Wu2021_pearson", "Wu2021", ncol(nat), "immune", c(16, 10))
rm(nat, bc_atlas); gc()

## ---- EDF 9b: BC-atlas-mapped states, all sections (CSL cell 156) ----
# The garvan_subpopulation deconvolution is not in the deposited Visium object; the co-localization matrix the
# notebook computed from it is deposited in figs/ and drawn here.
cor_garvan <- as.matrix(read.csv(file.path(FIGS_ROOT, "breast_cancer", "analysis_cellStateLevel", "ref_atlas_comparisons",
                                           "correlation", "correlation_matrix.csv"), row.names = 1, check.names = FALSE))
save_panel_base("EDF9", "b", "colocalization_bc_atlas_all_sections", 13, 10, {
  heatmap3(cor_garvan, margins = c(14, 14), symm = TRUE, col = colorRampPalette(c("blue", "white", "red"))(20))
})
write_sd_matrix(cor_garvan, "EDF9", "b", "colocalization_bc_atlas_all_sections", first_col = "cell_state")
write_n(data.frame(panel = "EDF9_b", correlation = "Spearman, per spot, pairwise.complete.obs, all sections pooled",
                   n_spots = sum(n_spots_by_section), n_sections = length(n_spots_by_section), n_cell_states = nrow(cor_garvan),
                   input = "semla RunNNLS of each section against the Wu et al. 2021 atlas states (celltype_subset); matrix stored in figs/breast_cancer/analysis_cellStateLevel/ref_atlas_comparisons/correlation/correlation_matrix.csv"),
        "EDF9", "b")

## ---- EDF 8c: cluster stability (EXTRA cells 21-25; subsampling table stored in figs/review) ----
stab <- read.csv(file.path(FIGS_ROOT, "review", "cluster_stability", "subpopulation_stability_summary.csv"))
n_total <- nrow(stab); n_stable <- sum(stab$stable, na.rm = TRUE); n_high <- sum(stab$highly_stable, na.rm = TRUE)
p_stab <- ggplot(stab, aes(x = reorder(subpopulation, median_jaccard), y = median_jaccard, fill = lineage)) +
  geom_col(width = 0.8) +
  geom_hline(yintercept = 0.6, linetype = "dashed", linewidth = 0.4) +
  geom_hline(yintercept = 0.85, linetype = "dotted", linewidth = 0.4) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Subpopulation cluster stability (Jaccard subsampling)",
       subtitle = sprintf("%d/%d stable (Jaccard >= 0.6); %d/%d highly stable (>= 0.85)", n_stable, n_total, n_high, n_total),
       x = NULL, y = "Median Jaccard index (20 subsamples, 80% cells)") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
save_panel(p_stab, "EDF8", "c", "cluster_stability", width = 10, height = max(6, 0.22 * n_total))
write_sd(stab |> rename(cell_state = subpopulation, n_nuclei = n_cells), "EDF8", "c", "cluster_stability")
write_n(data.frame(panel = "EDF8_c", n_cell_states = n_total, n_subsamples = 20, subsample_fraction = 0.8,
                   n_stable_ge_0.6 = n_stable, n_highly_stable_ge_0.85 = n_high,
                   input = "figs/review/cluster_stability/subpopulation_stability_summary.csv (scclusteval subsampling, 20 x 80% per lineage)"),
        "EDF8", "c")

cat("04_bc_states run time:", format(Sys.time() - t_start), "\n")
session_info("04_bc_states")
