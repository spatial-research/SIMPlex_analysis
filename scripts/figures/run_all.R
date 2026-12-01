# One-shot run: deposited Zenodo data -> every single-nucleus/Visium figure panel, its Source Data and statistics.
# Run from the repo root in the simplex environment:  Rscript scripts/figures/run_all.R
# Modules can also be run on their own (each sources helpers.R). They load the large objects one at a time.

modules <- c("01_mouse_brain.R", "02_qc_prostate.R", "03_bc_major.R", "04_bc_states.R", "05_assemble.R")
for (m in modules) {
  message("== ", m, " (", format(Sys.time(), "%H:%M:%S"), ")")
  local(source(here::here("scripts", "figures", m), local = TRUE))
  gc()
}
message("== done (", format(Sys.time(), "%H:%M:%S"), ")")
