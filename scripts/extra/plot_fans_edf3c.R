source(here::here("config.R"))

# Extended Data Fig. 3c (FANS nuclei integrity across FFPE section thicknesses), drawn directly from its
# Source Data (data/source_data/panels/EDF3_c_*.csv, written by scripts/extra/source_data_fans.R).
# Run from the repo root after source_data_fans.R:  Rscript scripts/extra/plot_fans_edf3c.R
# Output: figs/FANS/EDF3c.pdf, vector, at the size it is printed in the figure (177 x 48.4 mm), text 6-7 pt.
# One section per thickness (no replicates): every summary is descriptive (median, unscaled MAD).
suppressMessages({library(ggplot2); library(patchwork)})

SD <- file.path(DATA_ROOT, "source_data", "panels")
OUT <- file.path(FIGS_ROOT, "FANS", "EDF3c.pdf")
rd <- function(name) read.csv(file.path(SD, name), check.names = FALSE, encoding = "UTF-8")

sections <- paste(c(30, 20, 10, 5), "\u00b5m")   # escapes keep the script independent of the locale
pops <- c("fragmented", "2n", "4n")
pop_lab <- c(fragmented = "Fragmented nuclei", `2n` = "2n nuclei", `4n` = "4n nuclei")
pop_col <- c(fragmented = "#30B830", `2n` = "#3078B8", `4n` = "#F8C098")  # colours of the original panel
violin_col <- "#808000"; singlet_col <- "#00B9B9"

med <- rd("EDF3_c_dapi_median_per_population.csv")
frq <- rd("EDF3_c_population_frequencies.csv")
nuc <- rd("EDF3_c_fragmented_P10_per_nucleus.csv")
smy <- rd("EDF3_c_fragmented_P10_summary.csv")
sgl <- rd("EDF3_c_singlets.csv")
for (d in c("med", "frq", "nuc", "smy", "sgl")) {
  x <- get(d); x$section <- factor(x$section, levels = sections); assign(d, x)
}
med$population <- factor(med$population, levels = pops)
frq$population <- factor(frq$population, levels = rev(pops))   # fragmented at the bottom of the stack

base <- theme_classic(base_size = 6, base_family = "Helvetica") +
  theme(axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 6.5),
        plot.title = element_text(size = 6.5, hjust = 0.5), axis.line = element_line(linewidth = 0.3),
        axis.ticks = element_line(linewidth = 0.3), legend.text = element_text(size = 6),
        legend.title = element_blank(), legend.key.size = unit(2.6, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 3, 1, 2))

# Left: median DAPI signal per population (normalized to the 2n control median), median ± MAD.
p1 <- ggplot(med, aes(section, normalized_median, fill = population)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.25, colour = "grey55") +
  geom_errorbar(aes(ymin = normalized_median - normalized_MAD, ymax = normalized_median + normalized_MAD),
                position = position_dodge(0.6), width = 0.25, linewidth = 0.3) +
  geom_point(position = position_dodge(0.6), shape = 21, size = 1.6, stroke = 0.25) +
  scale_fill_manual(values = pop_col, labels = pop_lab, breaks = pops) +
  scale_y_continuous(limits = c(0, 2.4), breaks = seq(0, 2.4, 0.4), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "DAPI signal per population", x = "Section thickness",
       y = "Normalized DAPI signal\n(median \u00b1 MAD)") + base +
  guides(fill = "none")   # one population key, shown under the middle plot

# Middle: population frequencies, % of the sample DAPI+ parent gate (remainder: events outside the three gates).
p2 <- ggplot(frq, aes(section, percent_of_sample_DAPI, fill = population)) +
  geom_col(width = 0.65, colour = "black", linewidth = 0.2) +
  scale_fill_manual(values = pop_col, labels = pop_lab, breaks = pops) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Population frequencies", x = "Section thickness", y = expression("% of sample DAPI"^"+"*" events")) + base

# Right: per-nucleus DAPI of the lowest-10% fragmented-nuclei gate (violins), median ± MAD, singlets (right axis).
sec_lo <- 70; sec_hi <- 100; y_hi <- 0.4
MEDMAD <- "Median \u00b1 MAD"
to_y <- function(s) (s - sec_lo) / (sec_hi - sec_lo) * y_hi
smy$label <- paste0(as.character(smy$section), "\n(n = ", format(smy$n_nuclei, big.mark = ","), ")")
p3 <- ggplot() +
  geom_violin(data = nuc, aes(section, normalized_DAPI, fill = "Per-nucleus values"), colour = "black",
              linewidth = 0.2, trim = TRUE, scale = "width", width = 0.75) +
  geom_line(data = sgl, aes(section, to_y(singlets_percent), group = 1, colour = "Singlets (%)"), linewidth = 0.35) +
  geom_point(data = sgl, aes(section, to_y(singlets_percent), colour = "Singlets (%)"),
             shape = 23, fill = "white", size = 1.3, stroke = 0.4) +
  geom_errorbar(data = smy, aes(section, ymin = median - MAD, ymax = median + MAD, colour = MEDMAD),
                width = 0.18, linewidth = 0.3) +
  geom_point(data = smy, aes(section, median, colour = MEDMAD), shape = 21, fill = "white", size = 1.3, stroke = 0.35) +
  scale_fill_manual(values = c("Per-nucleus values" = violin_col)) +
  scale_colour_manual(values = setNames(c("black", singlet_col), c(MEDMAD, "Singlets (%)")),
                      guide = guide_legend(override.aes = list(shape = c(21, 23), linetype = c(1, 1)))) +
  scale_x_discrete(labels = setNames(smy$label, as.character(smy$section))) +
  scale_y_continuous(limits = c(0, y_hi), breaks = seq(0, y_hi, 0.1), expand = expansion(mult = c(0, 0.02)),
                     sec.axis = sec_axis(~ . / y_hi * (sec_hi - sec_lo) + sec_lo, name = "Singlets (%)",
                                         breaks = seq(sec_lo, sec_hi, 10))) +
  labs(title = "Fragmented nuclei, lowest 10th percentile", x = "Section thickness", y = "Normalized DAPI signal") +
  base + theme(axis.title.y.right = element_text(colour = singlet_col), axis.text.y.right = element_text(colour = singlet_col),
               axis.line.y.right = element_line(colour = singlet_col), axis.ticks.y.right = element_line(colour = singlet_col),
               legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(1, "mm"))

fig <- ((p1 | p2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")) | p3
fig <- fig + plot_layout(widths = c(1, 0.8, 1.25))

dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
pdf(OUT, width = 177 / 25.4, height = 48.4 / 25.4, family = "Helvetica", useDingbats = FALSE)
print(fig)
invisible(dev.off())

# Check: the plotted summaries are the Source Data values (printed for the record).
cat("wrote", OUT, "\n")
print(smy[, c("section", "n_nuclei", "median", "MAD")], row.names = FALSE)
