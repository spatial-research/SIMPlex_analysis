source(here::here("scripts", "figures", "helpers.R"))
# Mouse brain panels: Fig. 1d, 1e, 1f and Extended Data Fig. 1b, 1e, 1f, 1g.
# Inputs (deposit): Cell Ranger run sn_MOB_chromium_flex, the public 10x mouse forebrain matrix,
# Space Ranger mouse brain sections A and B, and the processed snRNA object snRNA.rds.
# Notebooks mirrored: scripts/analysis/mouse_brain/{qc_metrics,sn_analysis,spatial_analysis}.ipynb
# (cell numbers below refer to those notebooks).
# The notebooks call require(tidyverse), which is not in environment/renv.lock; tidyr and dplyr are loaded instead.
suppressMessages({library(Matrix); library(tibble); library(ggpubr); library(scCustomize)})

# ---- Local helpers --------------------------------------------------------------------------------
# Gene-level summary used by qc_metrics.ipynb cells 12 and 20 (same logic)
gene_attr_fun <- function(counts, groups) {
  ga <- do.call(rbind, lapply(unique(groups), function(i) {
    umis <- counts[, groups %in% i]
    data.frame(gene = rownames(umis), counts = Matrix::rowSums(umis),
               det_rate = Matrix::rowMeans(umis > 0), dataset = i)
  }))
  ga$log10_count <- log10(ga$counts + 1)
  ga
}
# Pearson statistics (helpers.R cor_stats) plus the exact log10(P), since P underflows to 0 for these n
cor_row <- function(x, y, comparison, quantity, n_counts) {
  ct <- cor.test(x, y, method = "pearson")
  log10p <- (log(2) + pt(abs(ct$statistic), ct$parameter, lower.tail = FALSE, log.p = TRUE)) / log(10)
  cbind(quantity = quantity, cor_stats(x, y, comparison, n_counts), p_value_log10_exact = unname(log10p))
}
# Gene-gene scatter as in qc_metrics.ipynb cells 12 and 20
gene_scatter <- function(df, x, y, title) {
  ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point() +
    geom_smooth(method = lm, formula = y ~ x) +
    stat_cor(p.accuracy = 0.001, r.accuracy = 0.01) +
    geom_abline(intercept = 0, slope = 1, color = "red") +
    labs(title = title)
}
VIOLIN_NOTE <- "Seurat::VlnPlot(pt.size = 0): geom_violin(scale = 'width', adjust = 1, trim = TRUE); no box plot"

# =====================================================================================================
# Fig. 1d, 1e: SIMPlex snRNA mouse brain (Cell Ranger) vs public 10x mouse forebrain (scFFPE)
# =====================================================================================================
# qc_metrics.ipynb cell 16
SIMPlex_snMB.data <- Seurat::Read10X_h5(
  filename = file.path(CELLRANGER, "mouse_brain/sn_MOB_chromium_flex/count/sample_filtered_feature_bc_matrix.h5"),
  use.names = TRUE)
MB_SIMPlex <- CreateSeuratObject(SIMPlex_snMB.data, project = "SIMPlex")
MB_SIMPlex$sample <- "MB_2"
MFB_10x.data <- Seurat::Read10X_h5(
  filename = file.path(EXT_REFS, "mouse_forebrain_10x/10k_mouse_forebrain_scFFPE_singleplex_count_sample_filtered_feature_bc_matrix.h5"),
  use.names = TRUE)
MFB_10x <- CreateSeuratObject(MFB_10x.data, project = "SIMPlex")
MFB_10x$sample <- "MFB_10x"
snMB <- merge(MB_SIMPlex, MFB_10x, add.cell.ids = c("MB_SIMPlex", "MFB_10x"), project = "multi_mod")
# Seurat 5 keeps one counts layer per merged object; join them (genes missing from one object become zeros)
snMB <- JoinLayers(snMB)
rm(SIMPlex_snMB.data, MFB_10x.data, MB_SIMPlex, MFB_10x)
labels_sn <- c(MB_2 = "MB SIMPlex", MFB_10x = "MFB 10x Genomics")
snMB$dataset <- factor(unname(labels_sn[snMB$sample]), levels = unname(labels_sn))

# Fig. 1d: qc_metrics.ipynb cell 18
x <- VlnPlot(snMB, features = "nFeature_RNA", pt.size = 0, group.by = "dataset") + NoLegend() +
  ggtitle("nFeature single nuclei") + xlab(NULL)
y <- VlnPlot(snMB, features = "nCount_RNA", pt.size = 0, group.by = "dataset", y.max = 100000) + NoLegend() +
  ggtitle("nCount single nuclei") + xlab(NULL)
save_panel(x | y, "Fig1", "d", "violin_nfeature_ncount", 6, 4)
d1 <- data.frame(dataset = snMB$dataset, nucleus = colnames(snMB),
                 nFeature_RNA = snMB$nFeature_RNA, nCount_RNA = snMB$nCount_RNA,
                 nCount_above_plot_ymax_100000 = snMB$nCount_RNA > 100000)
write_sd(d1, "Fig1", "d", "nfeature_ncount_per_nucleus")
write_n(d1 %>% group_by(dataset) %>%
          summarise(n_nuclei = n(), median_nFeature_RNA = median(nFeature_RNA), median_nCount_RNA = median(nCount_RNA),
                    n_nuclei_nCount_above_100000_not_drawn = sum(nCount_above_plot_ymax_100000)) %>%
          mutate(n_counts = "nuclei (Cell Ranger filtered barcodes, no further filtering)", plot = VIOLIN_NOTE),
        "Fig1", "d")

# Fig. 1e: qc_metrics.ipynb cell 20
gene_attr <- gene_attr_fun(LayerData(snMB, assay = "RNA", layer = "counts"), snMB$sample)
Log10counts <- spread(data = gene_attr[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = gene_attr[, c(1, 3, 4)], key = "dataset", value = "det_rate")
Counts <- spread(data = gene_attr[, c(1, 2, 4)], key = "dataset", value = "counts")
p1 <- gene_scatter(Log10counts, "MB_2", "MFB_10x", "Log10(UMI counts)") + labs(x = "MB SIMPlex", y = "MFB 10x Genomics")
p2 <- gene_scatter(DetRate, "MB_2", "MFB_10x", "Detection rate") + labs(x = "MB SIMPlex", y = "MFB 10x Genomics")
save_panel(p1 - p2, "Fig1", "e", "scatter_log10umi_detection_rate", 8, 4)
write_sd(data.frame(gene = Log10counts$gene, total_umi_MB_SIMPlex = Counts$MB_2, total_umi_MFB_10x = Counts$MFB_10x,
                    log10_umi_MB_SIMPlex = Log10counts$MB_2, log10_umi_MFB_10x = Log10counts$MFB_10x,
                    detection_rate_MB_SIMPlex = DetRate$MB_2, detection_rate_MFB_10x = DetRate$MFB_10x),
         "Fig1", "e", "log10umi_detection_rate_per_gene")
n_genes_txt <- "genes (all genes in the merged count matrix, including genes with zero counts in both datasets)"
write_stats(rbind(cor_row(Log10counts$MB_2, Log10counts$MFB_10x, "MB SIMPlex (x) vs MFB 10x Genomics (y)",
                          "log10(total UMI per gene + 1)", n_genes_txt),
                  cor_row(DetRate$MB_2, DetRate$MFB_10x, "MB SIMPlex (x) vs MFB 10x Genomics (y)",
                          "detection rate (fraction of nuclei with >=1 UMI)", n_genes_txt)),
            "Fig1", "e")
write_n(data.frame(dataset = unname(labels_sn[names(table(snMB$sample))]), n_nuclei = as.integer(table(snMB$sample)),
                   n_genes_plotted = nrow(Log10counts), n_counts = "points = genes; per-gene values computed over n_nuclei"),
        "Fig1", "e")
rm(snMB, gene_attr, Log10counts, DetRate, Counts, d1); gc()

# =====================================================================================================
# EDF 1b: matched Visium QC, MB 1.1 vs MB 1.2
# =====================================================================================================
# qc_metrics.ipynb cell 6 (identical load in spatial_analysis.ipynb cell 6)
visium.dir <- file.path(SPACERANGER, "mouse_brain")
samples <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = "filtered_feature_bc_matrix.h5")
imgs <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = "tissue_hires_image.png")
spotfiles <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = "tissue_positions.csv")
json <- list.files(visium.dir, recursive = TRUE, full.names = TRUE, pattern = "scalefactors_json.json")
section.name <- gsub(paste0(visium.dir, "/"), "", gsub("/filtered_feature_bc_matrix.h5", "", samples))
infoTable <- tibble(section.name, samples, imgs, spotfiles, json, sample_id = c("MB 1.1", "MB 1.2"))
se <- ReadVisiumData(infoTable, verbose = FALSE)

# qc_metrics.ipynb cell 10
v1 <- VlnPlot(se, features = "nFeature_Spatial", group.by = "sample_id", pt.size = 0) + NoLegend() + xlab(NULL)
v2 <- VlnPlot(se, features = "nCount_Spatial", group.by = "sample_id", pt.size = 0) + NoLegend() + xlab(NULL)
# qc_metrics.ipynb cell 12
gene_attr <- gene_attr_fun(LayerData(se, assay = "Spatial", layer = "counts"), se$sample_id)
Log10counts <- spread(data = gene_attr[, c(1, 4, 5)], key = "dataset", value = "log10_count")
DetRate <- spread(data = gene_attr[, c(1, 3, 4)], key = "dataset", value = "det_rate")
Counts <- spread(data = gene_attr[, c(1, 2, 4)], key = "dataset", value = "counts")
p1 <- gene_scatter(Log10counts, "MB 1.1", "MB 1.2", "Log10(UMI counts)")
p2 <- gene_scatter(DetRate, "MB 1.1", "MB 1.2", "Detection rate")
save_panel((v1 | v2 | p1 | p2), "EDF1", "b", "violin_scatter_visium_qc", 14, 4)

b1 <- data.frame(sample_id = se$sample_id, spot = colnames(se),
                 nFeature_Spatial = se$nFeature_Spatial, nCount_Spatial = se$nCount_Spatial)
write_sd(b1, "EDF1", "b", "nfeature_ncount_per_spot")
write_sd(data.frame(gene = Log10counts$gene, total_umi_MB_1.1 = Counts$`MB 1.1`, total_umi_MB_1.2 = Counts$`MB 1.2`,
                    log10_umi_MB_1.1 = Log10counts$`MB 1.1`, log10_umi_MB_1.2 = Log10counts$`MB 1.2`,
                    detection_rate_MB_1.1 = DetRate$`MB 1.1`, detection_rate_MB_1.2 = DetRate$`MB 1.2`),
         "EDF1", "b", "log10umi_detection_rate_per_gene")
n_genes_txt <- "genes (all probe-set genes in the Space Ranger matrix, including genes with zero counts in both sections)"
write_stats(rbind(cor_row(Log10counts$`MB 1.1`, Log10counts$`MB 1.2`, "MB 1.1 (x) vs MB 1.2 (y)",
                          "log10(total UMI per gene + 1)", n_genes_txt),
                  cor_row(DetRate$`MB 1.1`, DetRate$`MB 1.2`, "MB 1.1 (x) vs MB 1.2 (y)",
                          "detection rate (fraction of spots with >=1 UMI)", n_genes_txt)),
            "EDF1", "b")
write_n(b1 %>% group_by(sample_id) %>%
          summarise(n_spots = n(), median_nFeature_Spatial = median(nFeature_Spatial),
                    median_nCount_Spatial = median(nCount_Spatial)) %>%
          mutate(n_genes_in_scatter = nrow(Log10counts),
                 n_counts = "violins: spots under tissue (Space Ranger filtered matrix, no further filtering); scatters: points = genes",
                 plot = VIOLIN_NOTE),
        "EDF1", "b")
rm(gene_attr, Log10counts, DetRate, Counts, b1); gc()

# Visium preprocessing for the deconvolution maps: spatial_analysis.ipynb cells 8, 12, 14
# (spot filter nFeature_Spatial > 400; genes with >= 300 UMIs in >= 5 spots; counts = data before normalisation)
nCount.UMI <- Matrix::rowSums(LayerData(se, assay = "Spatial", layer = "counts"))
spatial.genes <- Matrix::rowSums(LayerData(se, assay = "Spatial", layer = "counts") > 0)
keep.genes <- rownames(se)[nCount.UMI >= 300 & spatial.genes >= 5]
se_filtered <- SubsetSTData(se, features = keep.genes, expression = nFeature_Spatial > 400)
rm(se); gc()
se_filtered <- LoadImages(se_filtered, image_height = 2000, verbose = FALSE)
transforms <- generate_rigid_transform(sampleID = 2, angle = -90)
se_filtered <- RigidTransformImages(se_filtered, transforms = transforms, verbose = FALSE)
se_filtered <- se_filtered |>
  NormalizeData(verbose = FALSE) |>
  FindVariableFeatures(nfeatures = 10000, verbose = FALSE)
DefaultAssay(se_filtered) <- "Spatial"

# =====================================================================================================
# Processed SIMPlex snRNA object (deposited snRNA.rds; saved by sn_analysis.ipynb cell 40)
# =====================================================================================================
snMB <- readRDS(file.path(SN_RDS, "mouse_brain/snRNA.rds"))
# FindAllMarkers runs through `future`, whose 500 MiB globals limit makes every test fail on this object;
# run sequentially without the limit (results are unaffected).
future::plan("sequential")
options(future.globals.maxSize = Inf)

umap_sd <- function(label) {
  data.frame(nucleus = colnames(snMB), Embeddings(snMB, "umap"), label = snMB@meta.data[[label]], check.names = FALSE)
}
# Subclass colours: ggplot default hues for the 8 subclass labels, as drawn by DimPlot; the deconvolution
# maps use the same hues for the 7 subclasses deconvolved (spatial_analysis.ipynb cell 24)
SUBCLASS_COLS <- setNames(scales::hue_pal()(8), sort(unique(snMB$subclass)))

# ---- Fig. 1f / EDF 1e UMAP: subclass (sn_analysis.ipynb cell 32; drawn without on-plot labels and title)
p_sub <- DimPlot(snMB, reduction = "umap", group.by = "subclass", pt.size = 1, cols = SUBCLASS_COLS) +
  ggtitle(NULL) + guides(color = guide_legend(ncol = 1, override.aes = list(size = 3)))
save_panel(p_sub, "Fig1", "f", "umap_subclass", 6, 5)
save_panel(p_sub, "EDF1", "e", "umap_subclass", 6, 5)
write_sd(umap_sd("subclass"), "Fig1", "f", "umap_subclass")
write_sd(umap_sd("subclass"), "EDF1", "e", "umap_subclass")

# ---- Fig. 1f: one UMAP per major subclass, the subclass highlighted in its colour on grey
highlight <- c(Neurons = "Neurons", Astrocytes = "Astrocyte", Oligodendrocytes = "Oligos")
p_hl <- lapply(names(highlight), function(nm) {
  DimPlot(snMB, reduction = "umap", cells.highlight = WhichCells(snMB, expression = subclass == highlight[[nm]]),
          cols.highlight = SUBCLASS_COLS[[highlight[[nm]]]], cols = "grey", sizes.highlight = 0.5, pt.size = 0.5) +
    NoLegend() + ggtitle(nm)
})
save_panel(wrap_plots(p_hl, nrow = 1), "Fig1", "f", "umap_subclass_highlight", 12, 4)
write_n(data.frame(as.data.frame(table(subclass = snMB$subclass), responseName = "n_nuclei"),
                   n_counts = "nuclei per subclass label (deposited snRNA.rds); UMAP points = nuclei"),
        "Fig1", "f")

# ---- EDF 1f UMAP: tax4 (sn_analysis.ipynb cell 32)
p_tax4 <- DimPlot(snMB, reduction = "umap", group.by = "tax4", pt.size = 1) + ggtitle(NULL) +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 3)))
save_panel(p_tax4, "EDF1", "f", "umap_tax4", 9, 6)
write_sd(umap_sd("tax4"), "EDF1", "f", "umap_tax4")

# ---- EDF 1g UMAP: cortical layer labels highlighted (sn_analysis.ipynb cell 36)
LAYERS <- c("L2/3 IT", "L4", "L5 IT", "L5 PT", "L6 CT", "L6 IT", "L6b")
LAYER_COLS <- c("#332288", "#88CCEE", "#44AA99", "#117733", "#DDCC77", "#CC6677", "#AA4499")
Idents(snMB) <- snMB$allen_cortex
cells <- setNames(lapply(LAYERS, function(l) WhichCells(snMB, idents = l)), LAYERS)
p_layers <- Cell_Highlight_Plot(seurat_object = snMB, cells_highlight = cells, highlight_color = LAYER_COLS)
save_panel(p_layers, "EDF1", "g", "umap_cortex_layers", 7, 5)
write_sd(umap_sd("allen_cortex") %>% mutate(highlighted = label %in% LAYERS), "EDF1", "g", "umap_cortex_layers")

# ---- EDF 1e, 1f, 1g dot plots (sn_analysis.ipynb cells 34 and 38) --------------------------------
# Marker selection as in the notebook: FindAllMarkers(only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25),
# p_val_adj < 0.01, top 5 per label by avg_log2FC. The object was built with Seurat 4.1.4, whose avg_log2FC is
# log2(mean(expm1(data)) + 1) per group; Seurat >= 5 adds the pseudocount before dividing by the number of cells,
# which changes the ranking. The Seurat 4 fold change is passed explicitly (mean.fxn) so the same genes are selected,
# and the table is put in Seurat 4 order (labels alphabetical, then p_val, then decreasing avg_log2FC), which sets
# the gene order on the x axis.
FC_SEURAT4 <- function(x) log(Matrix::rowMeans(expm1(x)) + 1, base = 2)
top5_markers <- function(label) {
  Idents(snMB) <- factor(snMB@meta.data[[label]])
  mk <- FindAllMarkers(snMB, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE,
                       mean.fxn = FC_SEURAT4)
  mk <- mk %>% mutate(cluster = factor(as.character(cluster), levels = levels(Idents(snMB)))) %>%
    arrange(cluster, p_val, desc(avg_log2FC))
  mk %>% filter(p_val_adj < 0.01) %>% group_by(cluster) %>% arrange(as.numeric(cluster)) %>%
    top_n(wt = avg_log2FC, n = 5)
}
dot_plot <- function(object, genes, group_by, dot_scale, y_size) {
  DotPlot(object, features = genes, col.min = 0, dot.min = 0, dot.scale = dot_scale, group.by = group_by) +
    RotatedAxis() + xlab("Marker genes") + ylab("Samples") +
    scale_y_discrete(limits = rev) + scale_x_discrete(position = "top") +
    theme(text = element_text(size = 10), axis.text.x = element_text(size = 14),
          axis.text.x.top = element_text(margin = margin(b = 1), hjust = 0),
          axis.text.y = element_text(size = y_size), legend.direction = "horizontal", legend.position = "top")
}
dot_sd <- function(p, top5CL, object) {
  data.frame(gene = p$data$features.plot, cell_type = p$data$id,
             marker_of = top5CL$cluster[match(as.character(p$data$features.plot), top5CL$gene)],
             avg_expression = p$data$avg.exp, avg_expression_scaled_plotted = p$data$avg.exp.scaled,
             pct_expressing = p$data$pct.exp, assay = DefaultAssay(object))
}
DOT_NOTE <- paste("DotPlot(col.min = 0, dot.min = 0) on the SCT assay: avg_expression = mean of expm1(data) per cell type;",
                  "colour = avg_expression_scaled_plotted (z-score of log1p(avg_expression) across the plotted cell types,",
                  "clipped to [0, 2.5]); dot size = pct_expressing. Genes = top 5 by avg_log2FC per cell type among",
                  "FindAllMarkers(only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, Wilcoxon) hits with p_val_adj < 0.01",
                  "(Bonferroni); avg_log2FC = log2(mean(expm1(data)) + 1) difference; marker_of = first cell type the gene was selected for")

# EDF 1e: subclass (cell 34, first half)
top5CL <- top5_markers("subclass")
p <- dot_plot(snMB, unique(top5CL$gene), "subclass", 5, 12)
save_panel(p, "EDF1", "e", "dotplot_subclass_markers", 14, 4.5)
write_sd(dot_sd(p, top5CL, snMB), "EDF1", "e", "dotplot_subclass_markers")
write_sd(top5CL, "EDF1", "e", "top5_markers_subclass")
write_n(data.frame(as.data.frame(table(cell_type = snMB$subclass), responseName = "n_nuclei"),
                   n_genes_plotted = length(unique(top5CL$gene)),
                   n_counts = "nuclei per subclass label (deposited snRNA.rds); UMAP points = nuclei", plot = DOT_NOTE),
        "EDF1", "e")

# EDF 1f: tax4 (cell 34, second half)
top5CL <- top5_markers("tax4")
p <- dot_plot(snMB, unique(top5CL$gene), "tax4", 8, 14)
save_panel(p, "EDF1", "f", "dotplot_tax4_markers", 30, 9)
write_sd(dot_sd(p, top5CL, snMB), "EDF1", "f", "dotplot_tax4_markers")
write_sd(top5CL, "EDF1", "f", "top5_markers_tax4")
write_n(data.frame(as.data.frame(table(cell_type = snMB$tax4), responseName = "n_nuclei"),
                   n_genes_plotted = length(unique(top5CL$gene)),
                   n_counts = "nuclei per tax4 label (deposited snRNA.rds); UMAP points = nuclei", plot = DOT_NOTE),
        "EDF1", "f")

# EDF 1g: Allen cortex labels, markers over all 21 labels, plotted for the 7 cortical layers (cell 38)
top5CL <- subset(top5_markers("allen_cortex"), cluster %in% LAYERS)
Idents(snMB) <- snMB$allen_cortex
snMB_subset <- subset(snMB, idents = LAYERS)
p <- dot_plot(snMB_subset, unique(top5CL$gene), "allen_cortex", 8, 12)
save_panel(p, "EDF1", "g", "dotplot_cortex_layer_markers", 14, 4.5)
write_sd(dot_sd(p, top5CL, snMB_subset), "EDF1", "g", "dotplot_cortex_layer_markers")
write_sd(top5CL, "EDF1", "g", "top5_markers_cortex_layers")
write_n(data.frame(as.data.frame(table(cell_type = snMB$allen_cortex), responseName = "n_nuclei") %>%
                     mutate(in_dotplot = cell_type %in% LAYERS),
                   n_genes_plotted = length(unique(top5CL$gene)),
                   n_counts = "nuclei per Allen cortex label (deposited snRNA.rds); dot plot uses the 7 layer labels; UMAP points = nuclei",
                   plot = paste(DOT_NOTE, "(markers found across all 21 Allen labels, then subset to the 7 layers)")),
        "EDF1", "g")
rm(snMB_subset); gc()

# =====================================================================================================
# Deconvolution of the Visium sections with the SIMPlex snRNA reference (spatial_analysis.ipynb cells 18-36)
# =====================================================================================================
# cell 18: more variable features before deconvolution
snMB <- snMB |> FindVariableFeatures(nfeatures = 10000, verbose = FALSE)
# cells 20 and 30 (RunNNLS subsamples nuclei per label with its fixed default seed, so the result is reproducible)
se_sub <- RunNNLS(object = se_filtered, singlecell_object = snMB, groups = "subclass", nCells_per_group = 8000)
se_tax4 <- RunNNLS(object = se_filtered, singlecell_object = snMB, groups = "tax4", nCells_per_group = 4000)
se_allen <- RunNNLS(object = se_filtered, singlecell_object = snMB, groups = "allen_cortex", nCells_per_group = 2000)
rm(snMB, se_filtered); gc()
for (o in c("se_sub", "se_tax4", "se_allen")) { obj <- get(o); DefaultAssay(obj) <- "celltypeprops"; assign(o, obj) }

CROP <- c(0.18, 0.48, 0.82, 0.88)
BLUES <- RColorBrewer::brewer.pal(n = 9, name = "Blues")
# Spot-level proportions (section MB 1.2, the section drawn) with spot coordinates
map_sd <- function(obj, features) {
  st <- GetStaffli(obj)@meta_data
  props <- as.matrix(t(LayerData(obj, assay = "celltypeprops", layer = "data")[features, , drop = FALSE]))
  df <- data.frame(spot = colnames(obj), sample_id = obj$sample_id,
                   pxl_col_in_fullres = st$pxl_col_in_fullres, pxl_row_in_fullres = st$pxl_row_in_fullres,
                   props, check.names = FALSE)
  df[st$sampleID == 2, ]
}
map_n <- function(obj, fig, panel, note) {
  write_n(data.frame(sample_id = "MB 1.2", n_spots = sum(GetStaffli(obj)@meta_data$sampleID == 2),
                     n_spots_both_sections = ncol(obj), n_genes_used = nrow(obj[["Spatial"]]),
                     n_counts = "spots under tissue with > 400 genes; proportions per spot from NNLS (semla RunNNLS)",
                     plot = note), fig, panel)
}

# Fig. 1f map: all subclasses (cell 24)
sub_types <- c("Astrocyte", "Ependymal", "Immune", "Neurons", "Oligos", "Ttr", "Vascular")
p <- MapMultipleFeatures(se_sub, section_number = 2, image_use = "transformed", pt_size = 1, max_cutoff = 0.99,
                         colors = unname(SUBCLASS_COLS[sub_types]), features = sub_types, crop_area = CROP) &
  theme(plot.title = element_blank())
save_panel(p, "Fig1", "f", "map_deconvolution_subclass", 7, 6)
write_sd(map_sd(se_sub, sub_types), "Fig1", "f", "map_deconvolution_subclass")

# EDF 1e maps: Ependymal and Ttr (choroid epithelium) proportions (cell 22 call; white-to-blue scale)
p <- MapFeatures(se_sub, pt_size = 2, section_number = 2, ncol = 2, image_use = "transformed",
                 features = c("Ependymal", "Ttr"), colors = BLUES, scale_alpha = TRUE, crop_area = CROP) &
  theme(legend.position = "right", legend.text = element_text(angle = 0))
save_panel(p, "EDF1", "e", "map_deconvolution_ependymal_ttr", 9, 4)
write_sd(map_sd(se_sub, c("Ependymal", "Ttr")), "EDF1", "e", "map_deconvolution_ependymal_ttr")
map_n(se_sub, "EDF1", "e_maps", "deconvolution with the subclass labels; nCells_per_group = 8000")

# EDF 1f maps: all tax4 types (cell 28) and single tax4 types (cell 26 call; white-to-blue scale)
tax4_all <- c("Astrocytes", "Choroid epithelial cells", "Dentate gyrus granule neurons", "Di- and mesencephalon excitatory neurons",
              "Di- and mesencephalon inhibitory neurons", "Ependymal cells", "Hindbrain neurons", "Non-glutamatergic neuroblasts",
              "Oligodendrocytes", "Peptidergic neurons", "Pericytes", "Telencephalon inhibitory interneurons",
              "Telencephalon projecting excitatory neurons", "Telencephalon projecting inhibitory neurons")
p <- MapMultipleFeatures(se_tax4, section_number = 2, image_use = "transformed", pt_size = 1, max_cutoff = 0.99,
                         colors = c("#F8766D", "#D89000", "#C09B00", "#A3A500", "#7CAE00", "#39B600", "#00BB4E", "#00C1A3",
                                    "#00BAE0", "#00B0F6", "#35A2FF", "#9590FF", "#C77CFF", "#E76BF3"),
                         features = tax4_all, crop_area = CROP) & theme(plot.title = element_blank())
save_panel(p, "EDF1", "f", "map_deconvolution_tax4_all", 7, 6)
write_sd(map_sd(se_tax4, tax4_all), "EDF1", "f", "map_deconvolution_tax4_all")
tax4_single <- c("Dentate gyrus granule neurons", "Di- and mesencephalon excitatory neurons",
                 "Telencephalon projecting excitatory neurons", "Di- and mesencephalon inhibitory neurons",
                 "Telencephalon projecting inhibitory neurons", "Peptidergic neurons", "Hindbrain neurons",
                 "Telencephalon inhibitory interneurons", "Microglia")
p <- MapFeatures(se_tax4, pt_size = 1.5, section_number = 2, ncol = 5, image_use = "transformed",
                 features = tax4_single, colors = BLUES, scale_alpha = TRUE, crop_area = CROP) &
  theme(legend.position = "right", legend.text = element_text(angle = 0))
save_panel(p, "EDF1", "f", "map_deconvolution_tax4_single", 20, 8)
write_sd(map_sd(se_tax4, tax4_single), "EDF1", "f", "map_deconvolution_tax4_single")
map_n(se_tax4, "EDF1", "f_maps", "deconvolution with the tax4 labels; nCells_per_group = 4000")

# EDF 1g map: cortical layers, cortex crop (cell 36)
p <- MapMultipleFeatures(se_allen, section_number = 2, image_use = "transformed", max_cutoff = 0.99, pt_size = 1.5,
                         colors = LAYER_COLS, features = LAYERS, crop_area = c(0.2, 0.5, 0.8, 0.6)) &
  theme(plot.title = element_blank())
save_panel(p, "EDF1", "g", "map_deconvolution_cortex_layers", 8, 3)
write_sd(map_sd(se_allen, LAYERS), "EDF1", "g", "map_deconvolution_cortex_layers")
map_n(se_allen, "EDF1", "g_maps", "deconvolution with the Allen cortex labels; nCells_per_group = 2000")

session_info("01_mouse_brain")
