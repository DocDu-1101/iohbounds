# Runs the R reference implementation of the first author's study (module M in R/U28_lib_m.R of
# https://github.com/DocDu-1101/ioh-indicator-computation, Zenodo 10.5281/zenodo.25007104) on the
# synthetic cases written by crosscheck_r.py, for every rule configuration, and writes the counts.
# Usage: Rscript run_reference.R <reference repo root> <cases.csv> <windows.csv> <out.csv>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
old <- setwd(a[1]); source("R_exposure_engine.R"); source("U_moduleA_engine.R"); source("R/U28_lib_m.R"); setwd(old)
rd <- fread(a[2], colClasses = list(character = "LOG_ID"))[, .(LOG_ID, t, map, is_map = as.logical(is_map), src)]
wn <- fread(a[3], colClasses = list(character = "LOG_ID"))
W <- m_windows(rd, wn[, .(LOG_ID, eng_ws = ws, eng_we = we, spec_lo = ws, spec_we = we)])
cfg <- list(
  list(id = "eng15", src = "eng", carry = 15, res = "full", sep = FALSE, fl = FALSE),
  list(id = "spec5", src = "spec", carry = 5, res = "full", sep = FALSE, fl = FALSE),
  list(id = "spec5_floor", src = "spec", carry = 5, res = "full", sep = FALSE, fl = TRUE),
  list(id = "spec5_sep", src = "spec", carry = 5, res = "full", sep = TRUE, fl = FALSE),
  list(id = "spec15", src = "spec", carry = 15, res = "full", sep = FALSE, fl = FALSE),
  list(id = "eng5", src = "eng", carry = 5, res = "full", sep = FALSE, fl = FALSE))
for (ph in 0:4) {
  cfg[[length(cfg) + 1]] <- list(id = paste0("spec5_d3_", ph), src = "spec", carry = 5, res = ph, sep = FALSE, fl = FALSE)
  cfg[[length(cfg) + 1]] <- list(id = paste0("eng15_d3_", ph), src = "eng", carry = 15, res = ph, sep = FALSE, fl = FALSE)
  cfg[[length(cfg) + 1]] <- list(id = paste0("spec5_d3_floor_", ph), src = "spec", carry = 5, res = ph, sep = FALSE, fl = TRUE) }
out <- rbindlist(lapply(cfg, function(k) {
  r <- m_run(rd, W, "eng", k$src, k$carry, k$res, k$sep, k$fl)
  r[, .(cfg = k$id, LOG_ID, H, U, H55, n_ep, longest, min_map)] }))
fwrite(out, a[4])
cat("reference rows:", nrow(out), "\n")
