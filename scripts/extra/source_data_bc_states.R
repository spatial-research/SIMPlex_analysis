## Source Data for the breast cancer cell-state panels (published Fig. 2e, 2g, 2h; Extended Data Fig. 8a-f, 9a-d, 10a-d, 10h).
## Output file names and comments below use the analysis labels; resources/source_data_panel_map.csv maps them to the published panels.
## Run from the repo root (simplex env):  Rscript scripts/extra/source_data_bc_states.R
## Writes one CSV per graph panel to data/source_data/panels/ (plus *_stats.csv / *_n.csv).
##
## Code mirrors scripts/jupyter/breast_cancer/analysis_cellStateLevel.ipynb ("CSL") and
## extra_exploration.ipynb ("EXTRA"); cell numbers are 0-based notebook cell indices.
## The notebooks read objects that are not deposited; this script uses the deposited merged objects:
##   - VISIUM_breast_allSamples.rds replaces merged_visium_deconSubpopulations(_simplex).rds and the
##     per-section <sample>_spatial.rds (subset by sample_id). Its `subpopulation` (55) and
##     `subpopulation_collapsed` (44) assays are the SIMPlex NNLS deconvolutions used in the notebook.
##     It has no `garvan_subpopulation` assay, so EDF 9b uses the co-localization matrix the notebook
##     saved at analysis time (deposited in figs/).
##   - SIMPlex_breast_allSamples.rds replaces integrated_all_subpopulations.rds and the per-lineage
##     sub-integrations (caf/epithelial/immune_subpop_analysis.rds). Its `seurat_clusters` and
##     `subpopulation` columns hold the final cell-state labels; lineage objects are rebuilt by subsetting.
## Memory: the two merged objects (~18 GB and ~14 GB in RAM) are never held at the same time.

suppressMessages({
  library(Seurat); library(semla); library(dplyr); library(tidyr); library(igraph)
})
source(here::here("config.R"))

OUT <- here::here("data", "source_data", "panels")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wcsv <- function(x, name, row.names = FALSE) write.csv(x, file.path(OUT, name), row.names = row.names)
# P values that underflow to 0 in double precision are written as "< 1e-300", never as 0.
no_zero_p <- function(d, cols) mutate(d, across(all_of(cols), ~ ifelse(.x == 0, "< 1e-300", as.character(.x))))
# matrix -> CSV with the row names as first column
wmat <- function(m, name, first_col = "cell_state") {
  df <- data.frame(rownames(m), as.data.frame(m, check.names = FALSE), check.names = FALSE)
  colnames(df)[1] <- first_col
  wcsv(df, name)
}
# n file: what each n counts
wn <- function(df, name) wcsv(df, name)
t_start <- Sys.time()
rootObj <- paste0(SN_RDS, "/breast_cancer/cross_patient/")

# CSL cell 109: cell-state lineage categories (names converted to dashes, as in the notebook)
categories_lineage <- c(
  "apCAF_classical" = "stromal", "apCAF_TcellMimicry" = "stromal", "iCAF_classical" = "stromal",
  "iCAF_secretory" = "stromal", "iCAF_lipid-associated" = "stromal", "mCAF_plastic" = "stromal",
  "mCAF_classical" = "stromal", "mCAF_remodeling" = "stromal", "ifnCAF_interferon" = "stromal",
  "mCAF_patient4-specific" = "stromal", "vCAF" = "stromal", "Adipocytes" = "stromal", "PVL" = "stromal",
  "Endothelial" = "stromal", "LumProgenitors_shared" = "epithelial", "Myoepithelial" = "epithelial",
  "LumProgenitors_transitional_pat4" = "epithelial", "LumProgenitors_Cycl_pat4" = "epithelial",
  "Cancer_Basal/Cycl_pat4" = "epithelial", "Cancer_Basal/Plastic_pat4" = "epithelial",
  "Cancer_Transitional_pat4" = "epithelial", "Cancer_Cycl_pat2" = "epithelial", "Cancer_LumB_pat2" = "epithelial",
  "Cancer_Basal/LumB_pat2" = "epithelial", "Cancer_Basal_pat9" = "epithelial", "Cancer_Basal/LumA_pat1" = "epithelial",
  "Cancer_Lum_pat7" = "epithelial", "Cancer_LumA_pat1" = "epithelial", "Cancer_LumA_pat8" = "epithelial",
  "Cancer_Her2_pat9" = "epithelial", "Cancer_Basal_stem-like_pat6" = "epithelial",
  "Cancer_Basal_stress_pat6" = "epithelial", "Cancer_Plastic_pat9" = "epithelial", "Cancer_Basal_EMT_pat5" = "epithelial",
  "Cancer_Basal_AntigPres_pat5" = "epithelial", "Cancer_Basal_metabolic_pat5" = "epithelial",
  "T-cells_atypical" = "immune", "T-cells_CD8_effector" = "immune", "T-cells_CD4_naive" = "immune",
  "T-cells_CD4_Treg" = "immune", "B-cells_activated" = "immune", "B/T-mixed_patient4" = "immune",
  "immune_undefined" = "immune", "T-cells_cycling" = "immune", "Myeloid_atypical_patient6" = "immune",
  "cDC2-like" = "immune", "cDC1-like" = "immune", "Neutrophils" = "immune", "Macrophages_monocyte_derived" = "immune",
  "pDCs" = "immune", "Mast_cells" = "immune", "Macrophages_inflammatory" = "immune", "Macrophages_interferon" = "immune",
  "Macrophages_immunoregulatory" = "immune", "Macrophages_tissue_resident" = "immune", "Plasma_cells" = "immune"
)
names(categories_lineage) <- gsub("_", "-", names(categories_lineage))

# CSL cell 111 / EXTRA cell 18 (get_cor_matrix): per-spot Spearman correlation of deconvolution proportions
spot_cor <- function(spl, assay) {
  DefaultAssay(spl) <- assay
  data <- FetchData(spl, rownames(spl)) %>%
    as.data.frame() %>%
    select(where(~ sum(., na.rm = TRUE) > 0))
  cor_matrix <- cor(data, method = "spearman", use = "pairwise.complete.obs")
  diag(cor_matrix) <- NA
  cor_matrix
}

############################################################################################
## PART 1: Visium (VISIUM_breast_allSamples.rds)
############################################################################################
mergedVis <- readRDS(file.path(SPATIAL_RDS, "breast_cancer/cross_patient/VISIUM_breast_allSamples.rds"))
cat("VISIUM loaded:", format(object.size(mergedVis), units = "GB"), "\n")
# Only the cell-state deconvolution assays, metadata and spot coordinates are used below;
# dropping the gene expression and other assays keeps the per-section copies small.
DefaultAssay(mergedVis) <- "subpopulation"
for (a in setdiff(Assays(mergedVis), c("subpopulation", "subpopulation_collapsed"))) mergedVis[[a]] <- NULL
gc()
samples <- sort(unique(mergedVis$sample_id))
spls <- list()
for (sample in samples) {
  spls[[sample]] <- SubsetSTData(mergedVis, expression = sample_id == !!sample)
}

## ---- Fig. 3b: patient 4 co-localization heatmap (CSL cell 111, sample patient4_55um) ----
cor_p4 <- spot_cor(spls[["patient4_55um"]], "subpopulation")
wmat(cor_p4, "Fig3_b_colocalization_patient4.csv")
wn(data.frame(panel = "Fig3_b", correlation = "Spearman, per spot, pairwise.complete.obs",
              n_spots = ncol(spls[["patient4_55um"]]), n_sections = 1, n_cell_states = nrow(cor_p4),
              input = "VISIUM subpopulation assay (NNLS proportions, patient-specific SIMPlex reference), states with total proportion > 0"),
   "Fig3_b_n.csv")

## ---- Fig. 3c: patient 4 niche network (CSL cells 134, 138, 140) ----
# CSL cell 134: edges where SCC >= 0.15 (values < 0.15 set to 0)
set.seed(1)
corMat_network <- cor_p4 |> t()
corMat_network[corMat_network < 0.15] <- 0
network <- graph_from_adjacency_matrix(corMat_network, weighted = T, mode = "undirected", diag = F)
deg <- degree(network, mode = "all")
# CSL cell 138: Louvain, resolution 1.7 (randomised algorithm; the notebook sets no seed, seed 1 is used here)
set.seed(1)
cl <- cluster_louvain(network, resolution = 1.7)
memb <- membership(cl)
# CSL cell 140: a niche is a Louvain cluster with > 1 member
niche_ids <- as.integer(names(which(table(memb) > 1)))
edges_3c <- igraph::as_data_frame(network, what = "edges") |> rename(state1 = from, state2 = to, spearman_rho = weight)
wcsv(edges_3c, "Fig3_c_network_edges.csv")
nodes_3c <- data.frame(cell_state = V(network)$name, degree = as.integer(deg[V(network)$name]),
                       lineage = unname(categories_lineage[V(network)$name]),
                       louvain_cluster = as.integer(memb[V(network)$name])) |>
  mutate(niche = ifelse(louvain_cluster %in% niche_ids, paste0("patient4_55um-niche", louvain_cluster), NA))
wcsv(nodes_3c, "Fig3_c_network_nodes.csv")
wn(data.frame(panel = "Fig3_c", n_nodes_cell_states = vcount(network), n_edges = ecount(network),
              edge_rule = "Spearman rho >= 0.15 (cor < 0.15 set to 0), undirected, from Fig3_b matrix",
              n_spots = ncol(spls[["patient4_55um"]]),
              community = "igraph::cluster_louvain(network, resolution = 1.7), edge weight = rho; set.seed(1)",
              n_louvain_clusters = max(memb), n_niches_size_gt1 = length(niche_ids),
              igraph_version = as.character(packageVersion("igraph"))),
   "Fig3_c_n.csv")

## ---- Fig. 3e: radial composition around DCIS / invasive borders, patient 4 (CSL cells 181-190) ----
sample <- "patient4_55um"
pat4 <- spls[[sample]]
types <- c("epithelial", "immune", "stroma", "additional")
annot <- list()
for (type in types) {
  csv_path <- file.path(HISTO_DIR, sample, paste0(type, ".csv"))
  annot[[type]] <- read.csv(csv_path)
  rownames(annot[[type]]) <- annot[[type]]$Barcode
  annot[[type]] <- annot[[type]][rownames(annot[[type]]) %in% rownames(pat4@meta.data), ]
  annot[[type]][annot[[type]] == ""] <- NA
  pat4 <- AddMetaData(pat4, metadata = annot[[type]], col.name = colnames(annot[[type]])[2])
}
cat("patient4 spots with epithelial annotation:\n"); print(table(pat4$epithelial, useNA = "ifany"))
pat4$epithelial[pat4$epithelial %in% c("invasive_dense", "invasive_sparse")] <- "invasive"
pat4$epithelial[pat4$epithelial == "in_situ_dcis"] <- "dcis"
groups <- c("invasive", "dcis")
pat4 <- RadialDistance(pat4, column_name = "epithelial", selected_groups = groups, convert_to_microns = TRUE)
DefaultAssay(pat4) <- "subpopulation"
sel_genes <- rownames(pat4)
radial_long <- list(); radial_top <- list(); radial_n <- list()
for (radial_distance_col in c("r_dist_dcis", "r_dist_invasive")) {
  pdat <- FetchData(pat4, vars = c(sel_genes, radial_distance_col))
  bin_width <- 100
  pdat$bin_r_dist <- round(pdat[[radial_distance_col]] / bin_width) * bin_width
  pdat_long <- pdat %>%
    filter(.data[[radial_distance_col]] > -1000 & .data[[radial_distance_col]] < 2000) %>%
    pivot_longer(all_of(sel_genes), names_to = "variable", values_to = "value")
  pdat_long <- pdat_long %>%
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
  # geom_area(position = "fill") rescales each bin to 1: proportion_of_top10 is the plotted height
  radial_long[[border]] <- pdat_long_top |>
    group_by(bin_r_dist) |> mutate(proportion_of_top10 = value / sum(value)) |> ungroup() |>
    transmute(border, distance_bin_um = bin_r_dist, cell_state = variable,
              mean_spot_proportion = value, proportion_of_top10)
  radial_top[[border]] <- diff_df |> arrange(desc(diff)) |> mutate(border = border, rank = row_number(), in_top10 = rank <= 10)
  radial_n[[border]] <- pdat %>%
    filter(.data[[radial_distance_col]] > -1000 & .data[[radial_distance_col]] < 2000) %>%
    count(bin_r_dist, name = "n_spots") |> transmute(border, distance_bin_um = bin_r_dist, n_spots)
}
wcsv(left_join(bind_rows(radial_long), bind_rows(radial_n), by = c("border", "distance_bin_um")),
     "Fig3_e_radial_composition.csv")
wcsv(bind_rows(radial_top) |> select(border, rank, cell_state = variable, mean_inside = negative,
                                     mean_outside = positive, abs_diff = diff, in_top10),
     "Fig3_e_top10_selection.csv")
wn(data.frame(panel = "Fig3_e", n_sections = 1, sample = sample,
              n_spots_dcis_window = nrow(subset(pat4@meta.data, r_dist_dcis > -1000 & r_dist_dcis < 2000)),
              n_spots_invasive_window = nrow(subset(pat4@meta.data, r_dist_invasive > -1000 & r_dist_invasive < 2000)),
              n_cell_states_shown = 10, bin_width_um = 100,
              note = "per-bin spot counts are in the n_spots column of Fig3_e_radial_composition.csv; distances in microns (semla RadialDistance), negative = inside the region"),
   "Fig3_e_n.csv")
rm(pat4); gc()

## ---- EDF 9a: SIMPlex collapsed states, all sections (CSL cell 118) ----
DefaultAssay(mergedVis) <- "subpopulation_collapsed"
cor_all <- spot_cor(mergedVis, "subpopulation_collapsed")
wmat(cor_all, "EDF9_a_colocalization_simplex_all_sections.csv")
wn(data.frame(panel = "EDF9_a", correlation = "Spearman, per spot, pairwise.complete.obs, all sections pooled",
              n_spots = ncol(mergedVis), n_sections = length(samples), n_cell_states = nrow(cor_all),
              input = "VISIUM subpopulation_collapsed assay (patient-specific states summed per CSL cell 113)"),
   "EDF9_a_n.csv")

## ---- EDF 9c: Spearman threshold sensitivity (EXTRA cell 18, verbatim functions) ----
cor_thr <- 0.15
thr_grid <- seq(0, 0.4, by = 0.005)
get_cor_matrix <- function(spl) {
  stopifnot(length(unique(spl$sample_id)) == 1L)
  DefaultAssay(spl) <- "subpopulation"
  data <- FetchData(spl, rownames(spl)) %>%
    as.data.frame() %>%
    select(where(~ sum(., na.rm = TRUE) > 0))
  nodes <- colnames(data)
  cor_mat <- cor(data, method = "spearman", use = "pairwise.complete.obs")
  diag(cor_mat) <- NA
  rownames(cor_mat) <- colnames(cor_mat) <- nodes
  cor_mat
}
network_at_thr <- function(cor_mat, thr) {
  nodes <- colnames(cor_mat)
  cor_net <- t(cor_mat)
  cor_net[cor_net < thr] <- 0
  net <- graph_from_adjacency_matrix(cor_net, weighted = TRUE, mode = "undirected", diag = FALSE)
  set.seed(1)
  cl <- cluster_louvain(net)
  memb <- as.integer(membership(cl))
  names(memb) <- nodes
  cluster_sizes <- as.integer(table(memb))
  list(membership = memb, n_edges = ecount(net), n_clusters = length(cluster_sizes),
       mean_cluster_size = mean(cluster_sizes), median_cluster_size = median(cluster_sizes))
}
partition_ari <- function(x, y) {
  if (requireNamespace("mclust", quietly = TRUE)) {
    return(mclust::adjustedRandIndex(as.integer(x), as.integer(y)))
  }
  x <- as.integer(factor(x))
  y <- as.integer(factor(y))
  tab <- table(x, y)
  comb2 <- function(n) {
    n <- as.numeric(n)
    ifelse(n < 2, 0, n * (n - 1) / 2)
  }
  a <- sum(comb2(tab))
  b <- sum(comb2(rowSums(tab)))
  c <- sum(comb2(colSums(tab)))
  n <- sum(tab)
  d <- comb2(n)
  denom <- (b + c) / 2 - b * c / d
  if (!is.finite(denom) || denom == 0) {
    return(as.numeric(length(unique(x)) == 1L && length(unique(y)) == 1L))
  }
  (a - b * c / d) / denom
}
cor_mats <- lapply(spls, get_cor_matrix)
ref_by_sample <- lapply(cor_mats, function(cor_mat) network_at_thr(cor_mat, cor_thr))
sens_df <- do.call(rbind, lapply(names(cor_mats), function(sample) {
  cor_mat <- cor_mats[[sample]]
  nodes <- colnames(cor_mat)
  ref_memb <- ref_by_sample[[sample]]$membership
  do.call(rbind, lapply(thr_grid, function(thr) {
    net_info <- network_at_thr(cor_mat, thr)
    data.frame(sample = sample, threshold = thr,
               ari = partition_ari(ref_memb[nodes], net_info$membership[nodes]),
               n_edges = net_info$n_edges, n_clusters = net_info$n_clusters,
               mean_cluster_size = net_info$mean_cluster_size,
               median_cluster_size = net_info$median_cluster_size)
  }))
}))
sens_summary <- sens_df %>%
  group_by(threshold) %>%
  summarise(
    mean_ari = mean(ari), sd_ari = sd(ari),
    mean_n_edges = mean(n_edges), sd_n_edges = sd(n_edges),
    mean_n_clusters = mean(n_clusters), sd_n_clusters = sd(n_clusters),
    mean_mean_cluster_size = mean(mean_cluster_size), sd_mean_cluster_size = sd(mean_cluster_size),
    mean_median_cluster_size = mean(median_cluster_size), sd_median_cluster_size = sd(median_cluster_size),
    .groups = "drop"
  ) |> mutate(n_sections = length(cor_mats))
wcsv(sens_df, "EDF9_c_threshold_sensitivity_per_section.csv")
wcsv(sens_summary, "EDF9_c_threshold_sensitivity_summary.csv")
wn(data.frame(panel = "EDF9_c", n_sections = length(cor_mats), sample = names(cor_mats),
              n_spots = sapply(spls, ncol), n_cell_states_nodes = sapply(cor_mats, nrow),
              thresholds = "0 to 0.4 by 0.005 (81)", reference_threshold = cor_thr,
              community = "igraph::cluster_louvain(net) default resolution 1, set.seed(1) before each call",
              ari = if (requireNamespace("mclust", quietly = TRUE)) "mclust::adjustedRandIndex" else "notebook fallback ARI formula (mclust not installed)"),
   "EDF9_c_n.csv")

n_spots_by_section <- sapply(spls, ncol)
rm(mergedVis, spls); gc()

############################################################################################
## PART 2: single-nucleus (SIMPlex_breast_allSamples.rds)
############################################################################################
int.all <- readRDS(paste0(rootObj, "SIMPlex_breast_allSamples.rds"))
cat("SN loaded:", format(object.size(int.all), units = "GB"), "; DefaultAssay:", DefaultAssay(int.all), "\n")
# EXTRA cell 22: patient_ID is derived from `sample` (not stored in the deposited object)
int.all$patient_ID <- sub("_.*$", "", as.character(int.all$sample))

## ---- Lineage averages for EDF 8d,e,f (CSL cells 18, 44, 72) ----
# The lineage objects (`int`) are rebuilt by subsetting the nuclei carrying that lineage's state labels
# (seurat_clusters in the deposited object holds the renamed state labels; CSL cells 29, 57, 89).
# NOTE: the deposited object has no nuclei labelled CAF_unassigned, apCAF_TNBC-enriched or immune_undefined
# (set to NA, together with nuclei removed by the CAF/immune contaminant filters), so these states are not
# included in EDF 8e,f and the variable genes are computed on the labelled nuclei only.
caf_states <- c("apCAF_classical", "apCAF_TcellMimicry", "apCAF_TNBC-enriched", "iCAF_classical", "iCAF_secretory",
                "iCAF_lipid-associated", "vCAF", "mCAF_plastic", "mCAF_classical", "mCAF_remodeling",
                "ifnCAF_interferon", "CAF_unassigned", "mCAF_patient4-specific")  # CSL cell 29 caf.renames
lin_states <- list(
  caf = caf_states,
  epithelial = sort(unique(int.all$subpopulation[which(int.all$lineage == "epithelial")])),
  immune = sort(unique(int.all$subpopulation[which(int.all$lineage == "immune")]))
)
print(lengths(lin_states))
lin_avg <- list(); lin_n <- list()
for (lin in names(lin_states)) {
  int <- subset(int.all, cells = colnames(int.all)[which(int.all$subpopulation %in% lin_states[[lin]])])
  DefaultAssay(int) <- "RNA"
  int <- NormalizeData(int)  # as in CSL cells 11 / 39 / 66 before integration
  Idents(int) <- "seurat_clusters"
  int <- FindVariableFeatures(int, selection.method = "vst", nfeatures = 3000)
  int <- ScaleData(int)
  genesSub <- VariableFeatures(int)
  subAvg <- AverageExpression(int, group.by = "seurat_clusters", return.seurat = TRUE, assays = "RNA")
  subAvg <- ScaleData(subAvg)
  lin_avg[[lin]] <- FetchData(object = subAvg, vars = genesSub, layer = "scale.data")
  lin_n[[lin]] <- as.data.frame(table(cell_state = int$seurat_clusters), responseName = "n_nuclei")
  rm(int, subAvg); gc()
}

## ---- EDF 8a,b: patient and subtype distribution per cell state (CSL cells 99, 128; plot_distribution CSL cell 24) ----
# CSL cell 99 removes low-confidence labels with subset(subpopulation != x), which also drops NA labels.
# Done on the metadata only (same nuclei, avoids copying the 14 GB object); in the deposited object
# these labels are already NA, leaving the 52 final states.
meta <- int.all@meta.data
meta <- meta[which(!is.na(meta$subpopulation) &
                   !meta$subpopulation %in% c("B-cells", "CAFs", "T-cells", "Myeloid", "Plasmablasts",
                                              "immune_undefined", "CAF_unassigned", "apCAF_TNBC-enriched")), ]
distribution_data <- function(meta, metadata_column, fill) {
  plot_data <- meta %>%
    dplyr::count(!!rlang::sym(metadata_column), !!rlang::sym(fill)) %>%
    dplyr::group_by(!!rlang::sym(metadata_column)) %>%
    dplyr::mutate(percentage = n / sum(n) * 100)
  entropy <- plot_data %>%
    dplyr::group_by(!!rlang::sym(metadata_column)) %>%
    dplyr::summarize(entropy = -sum(percentage / 100 * log2(percentage / 100)))
  plot_data %>%
    dplyr::left_join(entropy, by = metadata_column) %>%
    dplyr::arrange(entropy) %>%
    dplyr::group_by(!!rlang::sym(metadata_column)) %>%
    dplyr::mutate(n_nuclei_in_state = sum(n)) %>% dplyr::ungroup()
}
d8a <- distribution_data(meta, "subpopulation", "patient_ID") |> rename(cell_state = subpopulation, n_nuclei = n)
d8b <- distribution_data(meta, "subpopulation", "subtype") |> rename(cell_state = subpopulation, n_nuclei = n)
wcsv(d8a, "EDF8_a_patient_distribution.csv")
wcsv(d8b, "EDF8_b_subtype_distribution.csv")
for (p in c("a", "b")) {
  wn(data.frame(panel = paste0("EDF8_", p), n_nuclei = nrow(meta), n_cell_states = length(unique(meta$subpopulation)),
                n_samples = length(unique(meta$sample)), n_patients = length(unique(meta$patient_ID)),
                note = "bars ordered by Shannon entropy (log2) of the distribution; per-state nuclei in n_nuclei_in_state"),
     paste0("EDF8_", p, "_n.csv"))
}

## ---- Fig. 3g, EDF 10a,b: volcano plots (CSL cells 193-196, volcano_compare without plotting) ----
volcano_degs <- function(seurat_obj, meta_col, group1, group2, logfc.threshold = 0.25, min.pct = 0.1) {
  genes <- rownames(seurat_obj)
  keep_genes <- !grepl("^DEPRECATED-", genes)
  seurat_obj <- subset(seurat_obj, features = genes[keep_genes])
  Idents(seurat_obj) <- seurat_obj@meta.data[[meta_col]]
  degs <- FindMarkers(seurat_obj, ident.1 = group1, ident.2 = group2,
                      logfc.threshold = logfc.threshold, min.pct = min.pct, test.use = "wilcox")
  degs$gene <- rownames(degs)
  list(DEGs = degs, n1 = sum(Idents(seurat_obj) == group1), n2 = sum(Idents(seurat_obj) == group2),
       n_genes_assay = nrow(seurat_obj[[DefaultAssay(seurat_obj)]]), assay = DefaultAssay(seurat_obj))
}
volcanoes <- list(
  Fig3_g = c(group1 = "iCAF_secretory", group2 = "iCAF_classical", file = "Fig3_g_volcano_iCAF_secretory_vs_classical"),
  EDF10_a = c(group1 = "LumProgenitors_transitional_pat4", group2 = "LumProgenitors_shared", file = "EDF10_a_volcano_LumProg_pat4_vs_shared"),
  EDF10_b = c(group1 = "mCAF_patient4-specific", group2 = "mCAF_classical", file = "EDF10_b_volcano_mCAF_pat4_vs_classical")
)
for (panel in names(volcanoes)) {
  v <- volcanoes[[panel]]
  # adaptation (memory): restrict to the two compared groups before volcano_compare's feature subset;
  # FindMarkers only uses these nuclei and the Bonferroni n (genes in assay) is unchanged
  two <- subset(int.all, cells = colnames(int.all)[which(int.all$subpopulation %in% v[c("group1", "group2")])])
  res <- volcano_degs(two, "subpopulation", group1 = v[["group1"]], group2 = v[["group2"]])
  rm(two)
  degs <- res$DEGs
  wcsv(data.frame(gene = degs$gene, avg_log2FC = degs$avg_log2FC, pct.1 = degs$pct.1, pct.2 = degs$pct.2,
                  p_val = degs$p_val, p_val_adj = degs$p_val_adj, neg_log10_p_val_adj = -log10(degs$p_val_adj)),
       paste0(v[["file"]], ".csv"))
  wcsv(data.frame(
    panel = panel, comparison = paste(v[["group1"]], "vs", v[["group2"]]),
    group1 = v[["group1"]], group2 = v[["group2"]], n_group1 = res$n1, n_group2 = res$n2,
    n_unit = "nuclei (all samples, incl. Visium HD-matched snRNA)",
    test = "Wilcoxon rank-sum (Seurat FindMarkers, test.use = 'wilcox')", sidedness = "two-sided",
    correction = "Bonferroni (p_val_adj = p_val x number of genes in assay, capped at 1)",
    n_genes_in_assay_for_bonferroni = res$n_genes_assay, n_genes_tested_returned = nrow(degs),
    assay = res$assay, layer = "data (log-normalised)", logfc.threshold = 0.25, min.pct = 0.1,
    other_filters = "genes starting 'DEPRECATED-' removed before testing; y-axis = -log10(p_val_adj); dashed lines |log2FC| = 1, p_val_adj = 0.05",
    n_genes_p_val_adj_lt_0.05 = sum(degs$p_val_adj < 0.05),
    n_genes_p_val_adj_zero = sum(degs$p_val_adj == 0),
    min_nonzero_p_val = min(degs$p_val[degs$p_val > 0]),
    seurat_version = as.character(packageVersion("Seurat"))
  ), paste0(panel, "_stats.csv"))
}
rm(int.all); gc()

############################################################################################
## PART 3: ligand-receptor (Fig. 3h, EDF 10c,d) from the celltalker result in resources/
############################################################################################
# CSL cells 200-202: celltalker (scramble_times = 10, permutation based, no seed) was run on patient 4
# nuclei and the FDR-filtered result saved to resources/pat4_celltalker_interactions.csv.
# That table is the input here (celltalker p-values are permutation based).
# CSL cell 204: spatial filter with the patient 4 co-localization matrix (Fig3_b, recomputed above).
interactions <- read.csv(file.path(RESOURCES, "pat4_celltalker_interactions.csv"))
mtx <- cor_p4
mtx <- pmax(mtx, t(mtx))
spatial_long <- as.data.frame(as.table(as.matrix(mtx))) %>%
  setNames(c("cell_type1", "cell_type2", "spatial_corr")) %>%
  mutate(across(c(cell_type1, cell_type2), as.character))
top_stats <- interactions %>%
  left_join(spatial_long, by = c("cell_type1", "cell_type2")) %>%
  filter(!is.na(spatial_corr), spatial_corr > 0.15) %>%
  filter(p_val_adj < 0.05, value > 0)
# CSL cell 207
cc <- top_stats %>%
  select(source = cell_type1, target = cell_type2, interaction, score = value) %>%
  separate(interaction, into = c("ligand", "receptor"), sep = "_")
cc_full <- top_stats %>% separate(interaction, into = c("ligand", "receptor"), sep = "_", remove = FALSE)
wcsv(cc_full |> select(sender = cell_type1, receiver = cell_type2, ligand, receptor, score = value, scram_mean, scram_sd,
                       p_val, p_val_adj_fdr = p_val_adj, interact_ratio, spatial_spearman_rho = spatial_corr) |>
       no_zero_p(c("p_val", "p_val_adj_fdr")),
     "EDF10_c_d_Fig3_h_all_filtered_interactions.csv")
# EDF 10c: CCPlotR::cc_heatmap(cc) option "A" = number of interactions per sender/receiver pair
heat_10c <- cc %>%
  mutate(source = factor(source), target = factor(target)) %>%
  group_by(source, target, .drop = FALSE) %>%
  tally(name = "n_interactions") %>% ungroup() %>% rename(sender = source, receiver = target)
wcsv(heat_10c, "EDF10_c_interaction_counts.csv")
# EDF 10d (cc_dotplot option "B") and Fig. 3h (cc_circos option "B"): top 100 interactions by score
top100 <- cc %>% slice_max(order_by = score, n = 100) %>%
  mutate(lr_pair = paste0(ligand, "|", receptor), cell_pair = paste0(source, "->", target)) %>%
  arrange(desc(score))
wcsv(top100 |> rename(sender = source, receiver = target), "EDF10_d_LR_dotplot_top100.csv")
wcsv(top100 |> select(sender = source, receiver = target, ligand, receptor, score), "Fig3_h_circos_top100.csv")
n_lr <- data.frame(
  n_interactions_after_filters = nrow(cc), n_top_shown = nrow(top100),
  n_lr_pairs_top = length(unique(top100$lr_pair)), n_cell_pairs_top = length(unique(top100$cell_pair)),
  n_cell_states = length(unique(c(cc$source, cc$target))),
  n_nuclei = "patient 4 snRNA nuclei (patient4_55um + patient4_HD), see celltalker input in CSL cell 200",
  filters = "celltalker FDR (BH over all tested interactions) < 0.05, score > 0, spatial Spearman rho (patient 4 Visium, max of both directions) > 0.15; number_cells_required = 30, min_expression = 200, max_expression = 20000, scramble_times = 10, ramilowski_pairs",
  source = "resources/pat4_celltalker_interactions.csv (celltalker output, CSL cell 202)")
for (p in c("Fig3_h", "EDF10_c", "EDF10_d")) wn(cbind(panel = p, n_lr), paste0(p, "_n.csv"))

############################################################################################
## PART 4: reference atlases (EDF 8d,e,f and EDF 9b)
############################################################################################
atlas_cor <- function(natData, subData) {
  # CSL cells 18 / 44 / 72: Pearson correlation over shared variable genes of scaled average profiles
  common_genes <- Reduce(intersect, list(colnames(natData), colnames(subData)))
  list(cor = cor(t(natData[, common_genes]), t(subData[, common_genes])), n_genes = length(common_genes))
}
write_atlas <- function(res, panel, file, ref_name, n_states) {
  wmat(res$cor, paste0(panel, "_", file, ".csv"), first_col = paste0(ref_name, "_type"))
  wn(cbind(data.frame(panel = panel, correlation = "Pearson", n_shared_variable_genes = res$n_genes,
                      n_reference_types = nrow(res$cor), n_simplex_states = ncol(res$cor)),
           n_states), paste0(panel, "_n.csv"))
}
nuc_counts <- function(lin) paste(paste0(lin_n[[lin]]$cell_state, "=", lin_n[[lin]]$n_nuclei), collapse = "; ")

## ---- EDF 8e: CAF states vs Cords et al. 2023 (CSL cell 18) ----
nat <- readRDS(paste0(EXT_REFS, "/CAF_Cords2023/BREAST_fibro_tumour.rds"))
Idents(nat) <- "CAFtype"
genesNat <- VariableFeatures(nat)
natAvg <- AverageExpression(nat, group.by = "CAFtype", return.seurat = TRUE, assays = "RNA")
natAvg <- ScaleData(natAvg)
natData <- FetchData(object = natAvg, vars = genesNat, layer = "scale.data")
write_atlas(atlas_cor(natData, lin_avg$caf), "EDF8_e", "CAF_vs_Cords2023_pearson", "Cords2023",
            data.frame(n_nuclei_simplex = sum(lin_n$caf$n_nuclei), n_cells_reference = ncol(nat),
                       nuclei_per_state = nuc_counts("caf")))
rm(nat, natAvg); gc()

## ---- EDF 8d,f: epithelial and immune states vs Wu et al. 2021 (CSL cells 44, 72) ----
bc_atlas <- readRDS(paste0(EXT_REFS, "/BC_atlas/miniatlas.rds"))
for (lin in c("epithelial", "immune")) {
  keep <- if (lin == "epithelial") c("Normal Epithelial", "Cancer Epithelial") else c("T-cells", "B-cells", "Myeloid", "Plasmablasts")
  nat <- subset(bc_atlas, subset = celltype_major %in% keep)
  Idents(nat) <- "celltype_minor"
  genesNat <- VariableFeatures(nat)
  natAvg <- AverageExpression(nat, group.by = "celltype_minor", return.seurat = TRUE, assays = "RNA")
  natAvg <- ScaleData(natAvg)
  natData <- FetchData(object = natAvg, vars = genesNat, layer = "scale.data")
  panel <- if (lin == "epithelial") "EDF8_d" else "EDF8_f"
  write_atlas(atlas_cor(natData, lin_avg[[lin]]), panel, paste0(lin, "_vs_Wu2021_pearson"), "Wu2021",
              data.frame(n_nuclei_simplex = sum(lin_n[[lin]]$n_nuclei), n_cells_reference = ncol(nat),
                         nuclei_per_state = nuc_counts(lin)))
  rm(nat, natAvg); gc()
}

rm(bc_atlas); gc()

## ---- EDF 9b: BC-atlas-mapped states, all sections (CSL cells 150, 154, 156) ----
# The garvan_subpopulation deconvolution is not in the deposited Visium object; the notebook wrote the
# resulting co-localization matrix to figs/ (deposited), which is reformatted here.
cor_garvan <- as.matrix(read.csv(file.path(FIGS_ROOT, "breast_cancer", "analysis_cellStateLevel", "ref_atlas_comparisons",
                                           "correlation", "correlation_matrix.csv"), row.names = 1, check.names = FALSE))
wmat(cor_garvan, "EDF9_b_colocalization_bc_atlas_all_sections.csv")
wn(data.frame(panel = "EDF9_b", correlation = "Spearman, per spot, pairwise.complete.obs, all sections pooled",
              n_spots = sum(n_spots_by_section), n_sections = length(n_spots_by_section), n_cell_states = nrow(cor_garvan),
              input = "semla RunNNLS of each section against the Wu et al. 2021 miniatlas (celltype_subset); matrix saved by analysis_cellStateLevel.ipynb (figs/breast_cancer/analysis_cellStateLevel/ref_atlas_comparisons/correlation/correlation_matrix.csv)"),
   "EDF9_b_n.csv")

############################################################################################
## EDF 8c: cluster stability (EXTRA cells 21-30): table written by extra_exploration.ipynb
## (20 subsample re-clusterings per lineage with scclusteval), reformatted here.
############################################################################################
stab <- read.csv(file.path(FIGS_ROOT, "review", "cluster_stability", "subpopulation_stability_summary.csv"))
wcsv(stab |> rename(cell_state = subpopulation, n_nuclei = n_cells), "EDF8_c_cluster_stability.csv")
wn(data.frame(panel = "EDF8_c", n_cell_states = nrow(stab), n_subsamples = 20, subsample_fraction = 0.8,
              n_stable_ge_0.6 = sum(stab$stable), n_highly_stable_ge_0.85 = sum(stab$highly_stable),
              source = "figs/review/cluster_stability/subpopulation_stability_summary.csv (output of extra_exploration.ipynb)"),
   "EDF8_c_n.csv")

cat("Total run time:", format(Sys.time() - t_start), "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_source_data_bc_states.txt"))
