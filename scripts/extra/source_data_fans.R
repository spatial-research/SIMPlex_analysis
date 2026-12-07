source(here::here("config.R"))

# Source Data for Extended Data Fig. 3c (FANS nuclei integrity across FFPE section thicknesses).
# Inputs in data/other/FANS/ (see its README): FlowJo gate statistics and per-nucleus DAPI-A exports
# of the lowest-10% fragmented-nuclei gate. Writes CSVs to data/source_data/panels/.
# One section per thickness; no technical or biological replicates. MAD = unscaled median absolute deviation.

FANS <- file.path(DATA_ROOT, "other", "FANS")
OUT <- file.path(DATA_ROOT, "source_data", "panels")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
out <- function(df, name) {
  write.csv(df, file.path(OUT, name), row.names = FALSE)
  cat("wrote", name, nrow(df), "rows\n")
}
mad_raw <- function(x) median(abs(x - median(x)))
thick <- c(30, 20, 10, 5)

gs <- read.csv(file.path(FANS, "FANS_gate_statistics.csv"))
gs$section <- paste(gs$section_thickness_um, "µm")
ctrl <- setNames(gs$control_2n_median_DAPI_A_raw, gs$section_thickness_um)

# c, left: median DAPI per population, normalized to the 2n control median; error bars = MAD.
c1 <- data.frame(
  section = gs$section, population = gs$population,
  median_DAPI_A_raw = gs$median_DAPI_A_raw, MAD_DAPI_A_raw = gs$MAD_DAPI_A_raw,
  control_2n_median_DAPI_A_raw = gs$control_2n_median_DAPI_A_raw,
  normalized_median = gs$median_DAPI_A_raw / gs$control_2n_median_DAPI_A_raw,
  normalized_MAD = gs$MAD_DAPI_A_raw / gs$control_2n_median_DAPI_A_raw,
  error_bar = "median ± MAD (unscaled), FlowJo gate statistics"
)
out(c1, "EDF3_c_dapi_median_per_population.csv")

# c, middle: population frequencies, % of the Sample-DAPI parent gate (remainder: events outside the three gates).
out(data.frame(section = gs$section, population = gs$population,
               percent_of_sample_DAPI = gs$percent_of_sample_DAPI),
    "EDF3_c_population_frequencies.csv")

# c, right: per-nucleus DAPI of the lowest-10% fragmented-nuclei gate (violins) and singlet frequency (line).
p10 <- do.call(rbind, lapply(thick, function(t) {
  x <- read.csv(file.path(FANS, sprintf("fragmented_P10_DAPI_%dum.csv", t)), check.names = FALSE)[["DAPI-A"]]
  data.frame(section = paste(t, "µm"), nucleus = seq_along(x), DAPI_A_raw = x,
             control_2n_median_DAPI_A_raw = ctrl[[as.character(t)]],
             normalized_DAPI = x / ctrl[[as.character(t)]])
}))
out(p10, "EDF3_c_fragmented_P10_per_nucleus.csv")

summ <- do.call(rbind, lapply(split(p10, factor(p10$section, levels = paste(thick, "µm"))), function(d) {
  data.frame(section = d$section[1], n_nuclei = nrow(d),
             median = median(d$normalized_DAPI), MAD = mad_raw(d$normalized_DAPI),
             min = min(d$normalized_DAPI), max = max(d$normalized_DAPI))
}))
summ$plot_definition <- "violin = per-nucleus normalized DAPI (trimmed to data range); white line = median; error bar = median ± MAD (unscaled)"
out(summ, "EDF3_c_fragmented_P10_summary.csv")

sg <- unique(gs[, c("section", "singlets_percent")])
out(data.frame(section = sg$section, singlets_percent = sg$singlets_percent,
               definition = "singlets (FSC-A vs FSC-H) as % of the nuclei gate"),
    "EDF3_c_singlets.csv")

n <- merge(unique(gs[, c("section", "n_sample_DAPI_positive")]),
           summ[, c("section", "n_nuclei")], by = "section")
names(n)[3] <- "n_fragmented_P10_nuclei"
n$replicates <- "one section per thickness; no technical or biological replicates"
n$statistics <- "descriptive only (median, unscaled MAD); no statistical tests"
out(n[order(-as.numeric(sub(" µm", "", n$section))), ], "EDF3_c_n.csv")
