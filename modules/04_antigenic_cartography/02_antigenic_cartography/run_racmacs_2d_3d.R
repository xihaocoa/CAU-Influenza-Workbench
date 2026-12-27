#!/usr/bin/env Rscript
# run_racmacs_2d_3d.R -- Standardized Smith et al. (2004) / Racmacs 2D & 3D Antigenic Cartography
# Usage:
#   Rscript run_racmacs_2d_3d.R <hi_clean.csv> <outdir> [dims_mode: both|2d|3d] [n_opt: 500] [min_col_basis: none] [run_dim_test: true|false] [seed: 20261210]

suppressPackageStartupMessages({
  library(Racmacs)
  library(ape)
})

args <- commandArgs(trailingOnly = TRUE)
hi_csv        <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "data/demo/demo_HI_14x8.csv"
outdir        <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "results/04_antigenic"
dims_mode     <- if (length(args) >= 3 && nzchar(args[3])) tolower(args[3]) else "both"
n_opt         <- if (length(args) >= 4 && nzchar(args[4])) as.integer(args[4]) else 500L
min_col_basis <- if (length(args) >= 5 && nzchar(args[5])) args[5] else "none"
run_dim_test  <- if (length(args) >= 6 && nzchar(args[6])) tolower(args[6]) %in% c("true", "1", "yes") else TRUE
seed_val      <- if (length(args) >= 7 && nzchar(args[7])) as.integer(args[7]) else 20261210L

if (is.na(n_opt) || n_opt < 10L) n_opt <- 100L
if (is.na(seed_val)) seed_val <- 20261210L

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Load HI table (first col = Strain names, remaining cols = Sera)
df <- read.csv(hi_csv, check.names = FALSE, stringsAsFactors = FALSE)
ag_names <- trimws(as.character(df[[1]]))
titer_mat <- as.matrix(df[, -1, drop = FALSE])
rownames(titer_mat) <- ag_names
# Convert numeric strings cleanly while preserving "<" censored titers and "*" missing entries
titer_char <- apply(titer_mat, c(1, 2), function(x) {
  s <- trimws(as.character(x))
  if (is.na(s) || s == "" || tolower(s) == "na") "*" else s
})

cat(sprintf("Loaded HI matrix: %d antigens x %d sera | mode=%s | restarts=%d | min_col_basis=%s\n",
            nrow(titer_char), ncol(titer_char), dims_mode, n_opt, min_col_basis))

set.seed(seed_val)
map_raw <- make.acmap(titer_table = titer_char)

stress_2d <- NA_real_
stress_3d <- NA_real_

# 1. Optimize 2D Antigenic Map
if (dims_mode %in% c("both", "2d")) {
  cat(sprintf("Running Racmacs 2D optimization (%d restarts)...\n", n_opt))
  map_2d <- optimizeMap(
    map = map_raw,
    number_of_dimensions = 2,
    number_of_optimizations = n_opt,
    minimum_column_basis = min_col_basis
  )
  map_2d <- realignMap(map_2d, map_2d)
  save.acmap(map_2d, file.path(outdir, "H5_antigenic_map_2D.ace"))

  ag2 <- as.data.frame(agCoords(map_2d))
  colnames(ag2) <- c("X", "Y")
  ag2$Name <- agNames(map_2d)
  ag2$Type <- "Antigen"

  sr2 <- as.data.frame(srCoords(map_2d))
  colnames(sr2) <- c("X", "Y")
  sr2$Name <- srNames(map_2d)
  sr2$Type <- "Serum"

  coords_2d <- rbind(ag2[, c("Name", "Type", "X", "Y")], sr2[, c("Name", "Type", "X", "Y")])
  write.csv(coords_2d, file.path(outdir, "racmacs_coords_2d.csv"), row.names = FALSE)

  ag_dist_2d <- as.matrix(dist(agCoords(map_2d)))
  write.csv(round(ag_dist_2d, 3), file.path(outdir, "antigenic_dist_ag_ag_2d.csv"))

  ag_sr_2d <- mapDistances(map_2d)
  write.csv(round(ag_sr_2d, 3), file.path(outdir, "antigenic_dist_ag_sr_2d.csv"))
  stress_2d <- round(mapStress(map_2d), 4)
}

# 2. Optimize 3D Antigenic Map
if (dims_mode %in% c("both", "3d")) {
  cat(sprintf("Running Racmacs 3D optimization (%d restarts)...\n", n_opt))
  map_3d <- optimizeMap(
    map = map_raw,
    number_of_dimensions = 3,
    number_of_optimizations = n_opt,
    minimum_column_basis = min_col_basis
  )
  save.acmap(map_3d, file.path(outdir, "H5_antigenic_map_3D.ace"))

  ag3 <- as.data.frame(agCoords(map_3d))
  colnames(ag3) <- c("X", "Y", "Z")
  ag3$Name <- agNames(map_3d)
  ag3$Type <- "Antigen"

  sr3 <- as.data.frame(srCoords(map_3d))
  colnames(sr3) <- c("X", "Y", "Z")
  sr3$Name <- srNames(map_3d)
  sr3$Type <- "Serum"

  coords_3d <- rbind(ag3[, c("Name", "Type", "X", "Y", "Z")], sr3[, c("Name", "Type", "X", "Y", "Z")])
  write.csv(coords_3d, file.path(outdir, "racmacs_coords_3d.csv"), row.names = FALSE)

  ag_dist_3d <- as.matrix(dist(agCoords(map_3d)))
  write.csv(round(ag_dist_3d, 3), file.path(outdir, "antigenic_dist_ag_ag_3d.csv"))

  ag_sr_3d <- mapDistances(map_3d)
  write.csv(round(ag_sr_3d, 3), file.path(outdir, "antigenic_dist_ag_sr_3d.csv"))
  stress_3d <- round(mapStress(map_3d), 4)
}

# 3. Optional Dimension test (1D..4D)
if (run_dim_test && nrow(titer_char) >= 5 && ncol(titer_char) >= 3) {
  cat("Running Racmacs dimension test (1D..4D)...\n")
  n_dt_opt <- min(100L, max(25L, as.integer(n_opt / 5L)))
  n_dt_rep <- if (n_opt >= 300L) 50L else 20L
  dim_test <- dimensionTestMap(
    map = map_raw,
    dimensions_to_test = 1:4,
    test_proportion = 0.1,
    minimum_column_basis = min_col_basis,
    fixed_column_bases = rep(NA, numSera(map_raw)),
    number_of_optimizations = n_dt_opt,
    replicates_per_dimension = n_dt_rep
  )
  write.csv(dim_test, file.path(outdir, "racmacs_dimension_test.csv"), row.names = FALSE)
  print(dim_test)
}

# Export summary metrics
metrics <- data.frame(
  Metric = c("Stress_2D", "Stress_3D", "Num_Antigens", "Num_Sera", "Dims_Mode", "Num_Optimizations", "Min_Col_Basis"),
  Value = c(
    ifelse(is.na(stress_2d), "NA", as.character(stress_2d)),
    ifelse(is.na(stress_3d), "NA", as.character(stress_3d)),
    as.character(numAntigens(map_raw)),
    as.character(numSera(map_raw)),
    dims_mode,
    as.character(n_opt),
    min_col_basis
  ),
  stringsAsFactors = FALSE
)
write.csv(metrics, file.path(outdir, "racmacs_metrics.csv"), row.names = FALSE)

cat(sprintf("DONE! 2D Stress = %s | 3D Stress = %s\n",
            ifelse(is.na(stress_2d), "skipped", sprintf("%.4f", stress_2d)),
            ifelse(is.na(stress_3d), "skipped", sprintf("%.4f", stress_3d))))
