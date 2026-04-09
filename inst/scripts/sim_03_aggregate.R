# -------------------------------------------------------------------------
# Simulation study: collect and aggregate analysis results
#
# Purpose:
#   Read all analysis result files from `sim_analysis/`, extract metadata,
#   estimator summaries, distance-discrepancy diagnostics, and weight
#   diagnostics, and save a combined aggregated object for downstream
#   plotting and summary scripts.
#
# Inputs:
#   - Analysis result files in `sim_analysis/`
#
# Outputs:
#   - Aggregated object written to `sim_aggregated/analysis_aggregated.rds`
#   - Component tables written to `sim_aggregated/` as .rds files
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - No CSV files are written; all outputs are stored as RDS objects.
# -------------------------------------------------------------------------

devtools::load_all()

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

analysis_dir <- "sim_analysis"
output_dir <- "sim_aggregated"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

analysis_files <- sort(list.files(
  analysis_dir,
  pattern = "\\.rds$",
  full.names = TRUE
))

if (length(analysis_files) == 0) {
  stop("No analysis files found in '", analysis_dir, "'.", call. = FALSE)
}

# Exclude batch-run summary files if present
analysis_files <- analysis_files[!grepl("analysis_run_summary\\.rds$", basename(analysis_files))]

if (length(analysis_files) == 0) {
  stop("No individual analysis result files found in '", analysis_dir, "'.", call. = FALSE)
}

# -------------------------------------------------------------------------
# Helper
# -------------------------------------------------------------------------

bind_rows_fill_safe <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  if (length(x) == 0) {
    return(NULL)
  }
  dplyr::bind_rows(x)
}

# -------------------------------------------------------------------------
# Collect tables from analysis files
# -------------------------------------------------------------------------

meta_rows <- vector("list", length(analysis_files))
distance_rows <- vector("list", length(analysis_files))
estimator_rows <- vector("list", length(analysis_files))
weight_rows <- vector("list", length(analysis_files))
weight_row_rows <- vector("list", length(analysis_files))
case_weight_rows <- vector("list", length(analysis_files))

for (i in seq_along(analysis_files)) {
  f <- analysis_files[i]

  if ((i %% 100 == 0) || (i == length(analysis_files))) {
    message(sprintf("[%d/%d] %s", i, length(analysis_files), basename(f)))
  }

  res <- readRDS(f)

  meta_rows[[i]] <- extract_meta_row(res, f)
  distance_rows[[i]] <- extract_distance_table(res, f)
  estimator_rows[[i]] <- extract_estimator_rows(res, f)
  weight_rows[[i]] <- extract_weight_rows(res, f)
  weight_row_rows[[i]] <- extract_weight_row_rows(res, f)
  case_weight_rows[[i]] <- extract_case_weight_rows(res, f)
}

meta_tbl <- bind_rows_fill_safe(meta_rows)
distance_tbl <- bind_rows_fill_safe(distance_rows)
estimator_tbl <- bind_rows_fill_safe(estimator_rows)
weight_tbl <- bind_rows_fill_safe(weight_rows)
weight_row_tbl <- bind_rows_fill_safe(weight_row_rows)
case_weight_tbl <- bind_rows_fill_safe(case_weight_rows)

# -------------------------------------------------------------------------
# Save aggregated outputs
# -------------------------------------------------------------------------

aggregated <- list(
  meta = meta_tbl,
  distance = distance_tbl,
  estimators = estimator_tbl,
  weights = weight_tbl,
  weight_rows = weight_row_tbl,
  case_weights = case_weight_tbl
)

saveRDS(
  aggregated,
  file.path(output_dir, "analysis_aggregated.rds")
)

saveRDS(
  meta_tbl,
  file.path(output_dir, "analysis_meta.rds")
)

saveRDS(
  distance_tbl,
  file.path(output_dir, "analysis_distance.rds")
)

saveRDS(
  estimator_tbl,
  file.path(output_dir, "analysis_estimators.rds")
)

saveRDS(
  weight_tbl,
  file.path(output_dir, "analysis_weight_diagnostics.rds")
)

saveRDS(
  weight_row_tbl,
  file.path(output_dir, "analysis_weight_rows.rds")
)

saveRDS(
  case_weight_tbl,
  file.path(output_dir, "analysis_case_weights.rds")
)

message("Aggregation complete.")
