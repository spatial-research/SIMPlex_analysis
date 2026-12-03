# Source Data for the mouse brain graph panels: published Extended Data Fig. 1c, 1d, 1e, 1i, 1j, 1k.
# Output file names and comments below use the analysis labels; resources/source_data_panel_map.csv maps them to the published panels.
# Run from the repo root with the deposited data in data/. Writes CSVs to data/source_data/panels/.
# Note: the notebooks call require(tidyverse), which is not in environment/renv.lock; tidyr and dplyr
# (the parts they use) are loaded instead.
suppressMessages({library(Seurat); library(semla); library(Matrix); library(tidyr); library(dplyr); library(tibble)})
source(here::here("config.R"))

out_dir <- here::here("data/source_data/panels")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
w <- function(df, name) write.csv(df, file.path(out_dir, name), row.names = FALSE)

# Pearson correlation as drawn by ggpubr::stat_cor (cor.test, method = "pearson", two-sided).
# P underflows to 0 in double precision for these n, so it is reported as "< 2.2e-16" and the exact
# log10(P) is computed from the t distribution on the log scale.
pearson_row <- function(x, y, comparison, subplot, n_counts) {
  ct <- cor.test(x, y, method = "pearson", alternative = "two.sided")
  log10p <- (log(2) + pt(abs(ct$statistic), ct$parameter, lower.tail = FALSE, log.p = TRUE)) / log(10)
  data.frame(comparison = comparison, subplot = subplot, n = length(x), n_counts = n_counts,
             test = "Pearson correlation (cor.test, as in ggpubr::stat_cor)", sidedness = "two-sided",
             multiple_comparison_correction = "none (single test per subplot)",
             effect_size = "Pearson r", r = unname(ct$estimate), statistic = "t", t = unname(ct$statistic),
             df = unname(ct$parameter), ci95_low = ct$conf.int[1], ci95_high = ct$conf.int[2],
             p_value = ifelse(ct$p.value == 0, "< 2.2e-16 (underflows to 0 in double precision)",
                              format(ct$p.value, digits = 17)),
             p_value_log10_exact = unname(log10p), p_value_adjusted = "not applicable",
             stat_cor_label = sprintf("R = %.2f, p < 0.001", ct$estimate))
}

# Gene-level summary used by qc_metrics.ipynb cells 12 and 20 (verbatim logic).
gene_attr_fun <- function(counts, groups) {
  ga <- do.call(rbind, lapply(unique(groups), function(i) {
    umis <- counts[, groups %in% i]
    data.frame(gene = rownames(umis), counts = Matrix::rowSums(umis),
               det_rate = Matrix::rowMeans(umis > 0), dataset = i)
  }))
  ga$log10_count <- log10(ga$counts + 1)
  ga
}

violin_note <- "Seurat::VlnPlot(pt.size = 0): geom_violin(scale = 'width', adjust = 1, trim = TRUE); no box plot"

# =====================================================================================
# Fig. 1d, 1e: SIMPlex snRNA mouse brain (Cell Ranger) vs public 10x mouse forebrain
# =====================================================================================
# Mirrors qc_metrics.ipynb cell 16. The notebook reads CELLRANGER/mouse_brain/sample_filtered_feature_bc_matrix.h5,
# which is not at that path in the deposit. The deposit has three Cell Ranger runs; sn_MOB_chromium_flex is the
# run behind the deposited snRNA.rds (it shares 8,684 of its 11,129 barcodes; the other runs share ~100).
SIMPlex_snMB.data <- Seurat::Read10X_h5(
  filename = paste0(CELLRANGER, "/mouse_brain/sn_MOB_chromium_flex/count/sample_filtered_feature_bc_matrix.h5"),
  use.names = T)
MB_SIMPlex <- CreateSeuratObject(SIMPlex_snMB.data,  project = "SIMPlex")
MB_SIMPlex$sample <- "MB_2"

MFB_10x.data <- Seurat::Read10X_h5(
  filename = paste0(EXT_REFS, "/mouse_forebrain_10x/10k_mouse_forebrain_scFFPE_singleplex_count_sample_filtered_feature_bc_matrix.h5"),
  use.names = T)
MFB_10x <- CreateSeuratObject(MFB_10x.data,  project = "SIMPlex")
MFB_10x$sample <- "MFB_10x"

snMB <- merge(MB_SIMPlex, MFB_10x, add.cell.ids = c("MB_SIMPlex", "MFB_10x"), project = "multi_mod")
# Not in the notebook: Seurat 5 keeps one counts layer per object after merge and GetAssayData() errors on
# split layers, so they are joined (genes missing from one object become zeros, as in a Seurat 4 merge).
snMB <- JoinLayers(snMB)
rm(SIMPlex_snMB.data, MFB_10x.data, MB_SIMPlex, MFB_10x)

labels_sn <- c(MB_2 = "MB SIMPlex", MFB_10x = "MFB 10x Genomics")

# Fig. 1d: mirrors qc_metrics.ipynb cell 18 (VlnPlot nFeature_RNA; nCount_RNA with y.max = 100000)
d1 <- data.frame(dataset = unname(labels_sn[snMB$sample]), nucleus = colnames(snMB),
                 nFeature_RNA = snMB$nFeature_RNA, nCount_RNA = snMB$nCount_RNA,
                 nCount_above_plot_ymax_100000 = snMB$nCount_RNA > 100000)
w(d1, "Fig1_d_nfeature_ncount_per_nucleus.csv")
w(d1 %>% group_by(dataset) %>%
    summarise(n_nuclei = n(), median_nFeature_RNA = median(nFeature_RNA), median_nCount_RNA = median(nCount_RNA),
              n_nuclei_nCount_above_100000_not_drawn = sum(nCount_above_plot_ymax_100000)) %>%
    mutate(n_counts = "nuclei (Cell Ranger filtered barcodes, no further filtering)", plot = violin_note),
  "Fig1_d_n.csv")

# Fig. 1e: mirrors qc_metrics.ipynb cell 20
gene_attr <- gene_attr_fun(GetAssayData(snMB, slot = "counts", assay = "RNA"), snMB$sample)
Log10counts <- spread(data = gene_attr[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = gene_attr[, c(1, 3, 4)], key = "dataset", value = "det_rate")
Counts <- spread(data = gene_attr[, c(1, 2, 4)], key = "dataset", value = "counts")
w(data.frame(gene = Log10counts$gene, total_umi_MB_SIMPlex = Counts$MB_2, total_umi_MFB_10x = Counts$MFB_10x,
             log10_umi_MB_SIMPlex = Log10counts$MB_2, log10_umi_MFB_10x = Log10counts$MFB_10x),
  "Fig1_e_log10_umi.csv")
w(data.frame(gene = DetRate$gene, detection_rate_MB_SIMPlex = DetRate$MB_2, detection_rate_MFB_10x = DetRate$MFB_10x),
  "Fig1_e_detection_rate.csv")
n_genes_txt <- "genes (all genes in the merged count matrix, including genes with zero counts in both datasets)"
w(rbind(pearson_row(Log10counts$MB_2, Log10counts$MFB_10x, "MB SIMPlex (x) vs MFB 10x Genomics (y)",
                    "log10(total UMI per gene + 1)", n_genes_txt),
        pearson_row(DetRate$MB_2, DetRate$MFB_10x, "MB SIMPlex (x) vs MFB 10x Genomics (y)",
                    "detection rate (fraction of nuclei with >=1 UMI)", n_genes_txt)),
  "Fig1_e_stats.csv")
w(data.frame(dataset = unname(labels_sn[names(table(snMB$sample))]), n_nuclei = as.integer(table(snMB$sample)),
             n_genes_plotted = nrow(Log10counts), n_counts = "points = genes; per-gene values computed over n_nuclei"),
  "Fig1_e_n.csv")
rm(snMB, gene_attr, Log10counts, DetRate, Counts); gc()

# =====================================================================================
# EDF 1b: matched Visium QC, MB 1.1 vs MB 1.2
# =====================================================================================
# Mirrors qc_metrics.ipynb cell 6 (load Space Ranger outputs A and B with semla)
visium.dir <- paste0(SPACERANGER, "/mouse_brain")
samples <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = 'filtered_feature_bc_matrix.h5')
imgs <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = 'tissue_hires_image.png')
spotfiles <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = 'tissue_positions.csv')
json <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = 'scalefactors_json.json')
section.name <- samples
section.name <- gsub(paste0(visium.dir, "/"),"", gsub("/filtered_feature_bc_matrix.h5", "", section.name))
infoTable <- tibble(section.name, samples, imgs, spotfiles, json, # Add required columns
                    sample_id = c("MB 1.1", "MB 1.2")) # Add additional column
se <- ReadVisiumData(infoTable, verbose = FALSE)

# Mirrors qc_metrics.ipynb cell 10 (VlnPlot nFeature_Spatial / nCount_Spatial by sample_id; unfiltered spots)
b1 <- data.frame(sample_id = se$sample_id, spaceranger_folder = infoTable$section.name[match(se$sample_id, infoTable$sample_id)],
                 spot = colnames(se), nFeature_Spatial = se$nFeature_Spatial, nCount_Spatial = se$nCount_Spatial)
w(b1, "EDF1_b_nfeature_ncount_per_spot.csv")

# Mirrors qc_metrics.ipynb cell 12
gene_attr <- gene_attr_fun(GetAssayData(se, slot = "counts", assay = "Spatial"), se$sample_id)
Log10counts <- spread(data = gene_attr[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = gene_attr[, c(1, 3, 4)], key = "dataset", value = "det_rate")
Counts <- spread(data = gene_attr[, c(1, 2, 4)], key = "dataset", value = "counts")
w(data.frame(gene = Log10counts$gene, total_umi_MB_1.1 = Counts$`MB 1.1`, total_umi_MB_1.2 = Counts$`MB 1.2`,
             log10_umi_MB_1.1 = Log10counts$`MB 1.1`, log10_umi_MB_1.2 = Log10counts$`MB 1.2`),
  "EDF1_b_log10_umi.csv")
w(data.frame(gene = DetRate$gene, detection_rate_MB_1.1 = DetRate$`MB 1.1`, detection_rate_MB_1.2 = DetRate$`MB 1.2`),
  "EDF1_b_detection_rate.csv")
n_genes_txt <- "genes (all probe-set genes in the Space Ranger matrix, including genes with zero counts in both sections)"
w(rbind(pearson_row(Log10counts$`MB 1.1`, Log10counts$`MB 1.2`, "MB 1.1 (x) vs MB 1.2 (y)",
                    "log10(total UMI per gene + 1)", n_genes_txt),
        pearson_row(DetRate$`MB 1.1`, DetRate$`MB 1.2`, "MB 1.1 (x) vs MB 1.2 (y)",
                    "detection rate (fraction of spots with >=1 UMI)", n_genes_txt)),
  "EDF1_b_stats.csv")
w(b1 %>% group_by(sample_id) %>%
    summarise(n_spots = n(), median_nFeature_Spatial = median(nFeature_Spatial), median_nCount_Spatial = median(nCount_Spatial)) %>%
    mutate(n_genes_in_scatter = nrow(Log10counts),
           n_counts = "violins: spots under tissue (Space Ranger filtered matrix, no further filtering); scatters: points = genes",
           plot = violin_note),
  "EDF1_b_n.csv")
rm(se, gene_attr, Log10counts, DetRate, Counts); gc()

# =====================================================================================
# EDF 1e, 1f, 1g: marker dot plots on the deposited SIMPlex snRNA object
# =====================================================================================
# Mirrors sn_analysis.ipynb cells 34 and 38 (the notebook's write.csv of the full marker tables into SN_RDS is
# not repeated here). The object is the deposited snRNA.rds (saved by cell 40); default assay as saved.
snMB <- readRDS(paste0(SN_RDS, "/mouse_brain/snRNA.rds"))
# Not in the notebook: FindAllMarkers runs through `future`, whose 500 MiB globals limit makes every test fail
# here ("No DE genes identified"); run sequentially without the limit (results are unaffected).
future::plan("sequential")
options(future.globals.maxSize = Inf)

dot_source <- function(object, top5CL, group_by, idents_keep = NULL) {
  if (!is.null(idents_keep)) object <- subset(object, idents = idents_keep)
  p <- DotPlot(object, features = unique(top5CL$gene), col.min = 0, dot.min = 0, group.by = group_by)
  first_cluster <- top5CL$cluster[match(as.character(p$data$features.plot), top5CL$gene)]
  list(dot = data.frame(gene = p$data$features.plot, cell_type = p$data$id, marker_of = first_cluster,
                        avg_expression = p$data$avg.exp, avg_expression_scaled_plotted = p$data$avg.exp.scaled,
                        pct_expressing = p$data$pct.exp, assay = DefaultAssay(object)),
       n = as.data.frame(table(cell_type = object@meta.data[[group_by]]), responseName = "n_nuclei"))
}
dot_note <- paste("DotPlot(col.min = 0, dot.min = 0): avg_expression = mean of expm1(data) per cell type;",
                  "colour = avg_expression_scaled_plotted (z-score of log1p(avg_expression) across the plotted cell types,",
                  "clipped to [0, 2.5]); dot size = pct_expressing. Genes = top 5 by avg_log2FC per cell type among",
                  "FindAllMarkers(only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25) hits with p_val_adj < 0.01;",
                  "marker_of = first cell type the gene was selected for")
# The deposited object was built with Seurat 4.1.4 (snMB@version). Marker genes are ranked with Seurat 4's
# fold change, log2(mean(expm1(data)) + 1) per group (Seurat >= 5 computes avg_log2FC differently), and the
# table is put in Seurat 4 order (labels, then p_val, then decreasing avg_log2FC) before the top-5 selection.
find_markers_v4 <- function(object) {
  FindAllMarkers(object, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE,
                 mean.fxn = function(x) log2(rowMeans(expm1(x)) + 1)) %>%
    arrange(cluster, p_val, desc(avg_log2FC))
}

# EDF 1e: subclass (cell 34, first half)
Idents(snMB) <- factor(snMB$subclass)  # labels sorted alphabetically, as Seurat 4 set them
sn.markers.subclass <- find_markers_v4(snMB)
AllMarkers.F <- sn.markers.subclass %>%
  filter(p_val_adj < 0.01)
top5CL <- AllMarkers.F %>%
  group_by(cluster) %>%
  arrange(as.numeric(cluster)) %>%
  top_n(wt = avg_log2FC, n = 5)
res <- dot_source(snMB, top5CL, "subclass")
w(res$dot, "EDF1_e_dotplot_subclass.csv")
w(top5CL, "EDF1_e_top5_markers.csv")
w(mutate(res$n, n_counts = "nuclei per cell type (deposited snRNA.rds)", plot = dot_note), "EDF1_e_n.csv")

# EDF 1f: tax4 (cell 34, second half; the notebook's DotPlot has group.by = "", taken to mean "tax4")
Idents(snMB) <- factor(snMB$tax4)  # labels sorted alphabetically, as Seurat 4 set them
sn.markers.tax4 <- find_markers_v4(snMB)
AllMarkers.F <- sn.markers.tax4 %>%
  filter(p_val_adj < 0.01)
top5CL <- AllMarkers.F %>%
  group_by(cluster) %>%
  arrange(as.numeric(cluster)) %>%
  top_n(wt = avg_log2FC, n = 5)
res <- dot_source(snMB, top5CL, "tax4")
w(res$dot, "EDF1_f_dotplot_tax4.csv")
w(top5CL, "EDF1_f_top5_markers.csv")
w(mutate(res$n, n_counts = "nuclei per cell type (deposited snRNA.rds)", plot = dot_note), "EDF1_f_n.csv")

# EDF 1g: Allen cortex labels, cortical layer subset (cell 38)
layers <- c("L2/3 IT", "L4", "L5 IT", "L5 PT", "L6 CT", "L6 IT", "L6b")
Idents(snMB) <- factor(snMB$allen_cortex)  # labels sorted alphabetically, as Seurat 4 set them
sn.markers.allen <- find_markers_v4(snMB)
AllMarkers.F <- sn.markers.allen %>%
  filter(p_val_adj < 0.01)
top5CL <- AllMarkers.F %>%
  group_by(cluster) %>%
  arrange(as.numeric(cluster)) %>%
  top_n(wt = avg_log2FC, n = 5)
top5CL <- subset(top5CL, cluster %in% layers)
res <- dot_source(snMB, top5CL, "allen_cortex", idents_keep = layers)
w(res$dot, "EDF1_g_dotplot_allen_cortex_layers.csv")
w(top5CL, "EDF1_g_top5_markers.csv")
w(mutate(res$n, n_counts = "nuclei per cortical layer label (deposited snRNA.rds, subset to 7 layers)",
         plot = paste(dot_note, "(markers found across all 21 Allen labels, then subset to the 7 layers)")),
  "EDF1_g_n.csv")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_source_data_mouse_brain.txt"))
