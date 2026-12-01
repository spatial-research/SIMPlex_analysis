# Shared helpers for the figure pipeline (scripts/figures).
# Every module sources this file; it loads config.R and defines where plots, source data and statistics go.

suppressMessages({
  library(Seurat); library(semla); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
source(here::here("config.R"))
set.seed(1)

PLOTS_DIR <- file.path(FIGS_ROOT, "reproduced")                  # one PDF per panel: figs/reproduced/<FIG>/
PANELS_DIR <- here::here("data", "source_data", "panels")          # one CSV per panel (+ _n / _stats)
dir.create(PANELS_DIR, recursive = TRUE, showWarnings = FALSE)

# FIG is "Fig1" … "Fig3" or "EDF1" … "EDF10" (current manuscript numbering); panel is a lowercase letter.
panel_name <- function(fig, panel, desc) paste0(fig, "_", panel, "_", desc)

save_panel <- function(plot, fig, panel, desc, width, height) {
  dir <- file.path(PLOTS_DIR, fig)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(dir, paste0(panel_name(fig, panel, desc), ".pdf"))
  ggsave(file, plot, width = width, height = height, limitsize = FALSE)
  invisible(file)
}

# Base-graphics plots (e.g. heatmaps): save_panel_base(fig, panel, desc, w, h, { ...plotting code... })
save_panel_base <- function(fig, panel, desc, width, height, expr) {
  dir <- file.path(PLOTS_DIR, fig)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(dir, paste0(panel_name(fig, panel, desc), ".pdf"))
  pdf(file, width = width, height = height); on.exit(dev.off())
  force(expr)
  invisible(file)
}

write_sd <- function(df, fig, panel, desc) {
  write.csv(df, file.path(PANELS_DIR, paste0(panel_name(fig, panel, desc), ".csv")), row.names = FALSE)
}
# Matrix (e.g. correlation heatmap) with row names as the first column
write_sd_matrix <- function(m, fig, panel, desc, first_col = "row") {
  df <- data.frame(rownames(m), as.data.frame(m, check.names = FALSE), check.names = FALSE)
  colnames(df)[1] <- first_col
  write_sd(df, fig, panel, desc)
}
write_n <- function(df, fig, panel) write_sd(df, fig, panel, "n")
write_stats <- function(df, fig, panel) write_sd(df, fig, panel, "stats")

# Pearson correlation as in ggpubr::stat_cor, with everything the legend needs
cor_stats <- function(x, y, comparison, n_counts) {
  ct <- cor.test(x, y, method = "pearson")
  data.frame(comparison = comparison, n = length(x), n_counts = n_counts,
             test = "Pearson correlation", sidedness = "two-sided", correction = "none",
             r = unname(ct$estimate), ci95_low = ct$conf.int[1], ci95_high = ct$conf.int[2],
             t = unname(ct$statistic), df = unname(ct$parameter),
             p_value = ifelse(ct$p.value == 0, "< 2.2e-16", format(ct$p.value, digits = 17)))
}

# Significance symbols drawn in the plots (defined once so figure and legend agree)
SIG_LEVELS <- c(0.001, 0.01, 0.05, 0.1)
SIG_SYMBOLS <- c("***", "**", "*", "·")
sig_symbol <- function(p) {
  out <- rep("", length(p))
  for (i in rev(seq_along(SIG_LEVELS))) out[!is.na(p) & p < SIG_LEVELS[i]] <- SIG_SYMBOLS[i]
  out
}
SIG_KEY <- "*** FDR < 0.001; ** FDR < 0.01; * FDR < 0.05; · FDR < 0.1"

session_info <- function(module) {
  writeLines(capture.output(sessionInfo()), file.path(PANELS_DIR, paste0("sessionInfo_", module, ".txt")))
}
