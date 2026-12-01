# Groups the per-panel tables into one Source Data file per figure and one statistics summary.
# Input: data/source_data/panels/<FIG>_<panel>_<desc>.csv (written by modules 01-04).
# Output: data/source_data/Source Data <Figure>.zip, data/source_data/statistics_summary.csv,
#         data/source_data/file_sizes.csv (journal limit ~30 MB per file; larger files go to Zenodo).
source(here::here("scripts", "figures", "helpers.R"))

OUT <- here::here("data", "source_data")
files <- list.files(PANELS_DIR, pattern = "^(Fig|EDF)[0-9]+_[a-z]_.*\\.csv$")
fig_id <- sub("_.*", "", files)
fig_label <- ifelse(startsWith(fig_id, "EDF"),
                    paste("Extended Data Fig.", sub("EDF", "", fig_id)),
                    paste("Fig.", sub("Fig", "", fig_id)))

sizes <- list()
for (lab in unique(fig_label)) {
  zipfile <- file.path(OUT, paste0("Source Data ", lab, ".zip"))
  unlink(zipfile)
  zip(zipfile, files = file.path(PANELS_DIR, files[fig_label == lab]), flags = "-j -q")
  sizes[[lab]] <- data.frame(file = basename(zipfile), size_mb = round(file.size(zipfile) / 1e6, 2))
}
sizes <- bind_rows(sizes) |> mutate(over_30mb = size_mb > 30)
write.csv(sizes, file.path(OUT, "file_sizes.csv"), row.names = FALSE)

stats_files <- grep("_stats\\.csv$", files, value = TRUE)
stats <- bind_rows(lapply(stats_files, function(f) {
  read.csv(file.path(PANELS_DIR, f), check.names = FALSE, colClasses = "character") |>
    mutate(figure = sub("_.*", "", f), panel = sub("^[^_]+_([a-z])_.*", "\\1", f), .before = 1)
}))
write.csv(stats, file.path(OUT, "statistics_summary.csv"), row.names = FALSE)

print(sizes)
session_info("05_assemble")
