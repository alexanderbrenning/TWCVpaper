
#' Construct analysis specification bundle
#'
#' Derives a consistent set of predictor variables, environmental variables,
#' and TWCV specifications from a simulation object. This bundle is used to
#' ensure consistent configuration across models and validation schemes.
#'
#' @param sim_obj Simulation object containing `data$sample` and `data$grid`.
#'
#' @return A list containing:
#'   \describe{
#'     \item{predictor_vars}{Predictor variables used for model fitting}
#'     \item{env_vars}{Environmental variables used for task descriptors}
#'     \item{predictor_vars_knndm_feature}{Predictors for feature-space kNNDM}
#'     \item{predictor_vars_knndm_feature_extended}{Extended predictor set}
#'     \item{twcv_specs_all}{Full TWCV specification set}
#'     \item{twcv_specs_standard}{Standard TWCV specification}
#'     \item{twcv_specs_extended}{Extended TWCV specification}
#'   }
make_analysis_spec_bundle <- function(sim_obj) {
  sample_dat <- sim_obj$data$sample
  grid_dat   <- sim_obj$data$grid

  predictor_vars <- intersect(c("x1", "x2"), intersect(names(sample_dat), names(grid_dat)))
  env_vars <- intersect(c("x1", "x2", "x3", "x4"), intersect(names(sample_dat), names(grid_dat)))

  twcv_specs_all <- make_twcv_spec_set_full(
    predictor_vars = predictor_vars,
    env_vars = env_vars
  )

  list(
    predictor_vars = predictor_vars,
    env_vars = env_vars,
    predictor_vars_knndm_feature = predictor_vars,
    predictor_vars_knndm_feature_extended = env_vars,
    twcv_specs_all = twcv_specs_all,
    twcv_specs_standard = twcv_specs_all["twcv"],
    twcv_specs_extended = twcv_specs_all["twcv_extended"]
  )
}



#' Flatten a nested TWCV specification set
#'
#' Converts a named list of TWCV specification sets into a flat list.
#'
#' @param spec_set Nested list of TWCV specifications.
#'
#' @return Flat named list of TWCV specifications.
flatten_twcv_spec_set <- function(spec_set) {
  unlist(spec_set, recursive = FALSE)
}


#' Run a single simulation replicate
#'
#' Convenience wrapper that simulates a dataset and immediately analyzes it.
#'
#' @param ... Arguments passed to `simulate_dataset()` and `analyze_sim()`.
#' @param model Model identifier (`"rf"` or `"ked"`).
#'
#' @return Result object returned by [analyze_sim()].
run_single_replicate <- function(..., model = c("rf", "ked")) {
  model <- match.arg(model)
  sim_obj <- simulate_dataset(...)
  analyze_sim(sim_obj, model = model, ...)
}


#' Run analysis for a single simulation file (safe version)
#'
#' Loads a simulation from disk, runs analysis for both RF and KED models,
#' and saves results to disk. Errors are caught and returned in a structured
#' status object.
#'
#' This function is designed for batch execution across many simulation files.
#'
#' @param f Path to simulation file.
#' @param analysis_dir Output directory.
#' @param cv_seed_offset Integer offset for deterministic seeding.
#' @param verbose Verbosity level.
#'
#' @return A list with status information:
#'   \describe{
#'     \item{file}{Simulation identifier}
#'     \item{rf_status}{Status for RF model ("saved", "skipped", "error")}
#'     \item{ked_status}{Status for KED model}
#'     \item{error}{Error message if applicable}
#'   }
#' @note Seeds are generated deterministically from the simulation file name for reproducibility.
run_one_analysis_file <- function(f,
                                  analysis_dir = "analysis",
                                  cv_seed_offset = 500000,
                                  verbose = 0) {
  tryCatch({
    sim_name <- tools::file_path_sans_ext(basename(f))

    rf_file  <- file.path(analysis_dir, paste0(sim_name, "_rf.rds"))
    ked_file <- file.path(analysis_dir, paste0(sim_name, "_ked.rds"))

    if (!dir.exists(analysis_dir)) {
      dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
    }

    sim_obj <- load_simulation(f)
    spec <- make_analysis_spec_bundle(sim_obj)
    iwcv_vars <- spec$env_vars
    if (!"d" %in% iwcv_vars) {
      iwcv_vars <- c(iwcv_vars, "d")
    }

    out <- list(
      file = sim_name,
      rf_status = NA_character_,
      ked_status = NA_character_,
      error = NA_character_
    )

    base_int <- sum(utf8ToInt(sim_name))

    # --------------------------------------------------
    # RF
    # --------------------------------------------------
    if (file.exists(rf_file)) {
      out$rf_status <- "skipped"
    } else {
      set.seed(cv_seed_offset + base_int + 1L)

      res_rf <- analyze_sim(
        sim_obj = sim_obj,
        model = "rf",
        predictor_vars = spec$predictor_vars,
        env_vars = spec$env_vars,
        iwcv_vars = iwcv_vars,
        predictor_vars_knndm_feature = spec$predictor_vars_knndm_feature,
        predictor_vars_knndm_feature_extended = spec$predictor_vars_knndm_feature_extended,
        twcv_specs = spec$twcv_specs_all,
        twcv_specs_knndm_geo = c(spec$twcv_specs_standard, spec$twcv_specs_extended),
        twcv_specs_knndm_feature = spec$twcv_specs_standard,
        twcv_specs_knndm_feature_extended = spec$twcv_specs_extended,
        run_knndm_geo = TRUE,
        run_knndm_feature = TRUE,
        run_knndm_feature_extended = TRUE,
        random_cv_seed = cv_seed_offset + base_int + 11L,
        spatial_cv_seed = cv_seed_offset + base_int + 12L,
        knndm_seed = cv_seed_offset + base_int + 13L,
        verbose = verbose
      )

      saveRDS(res_rf, rf_file)
      out$rf_status <- "saved"
    }

    # --------------------------------------------------
    # KED
    # --------------------------------------------------
    if (file.exists(ked_file)) {
      out$ked_status <- "skipped"
    } else {
      set.seed(cv_seed_offset + base_int + 2L)

      res_ked <- analyze_sim(
        sim_obj = sim_obj,
        model = "ked",
        predictor_vars = spec$predictor_vars,
        env_vars = spec$env_vars,
        iwcv_vars = iwcv_vars,
        predictor_vars_knndm_feature = spec$predictor_vars_knndm_feature,
        predictor_vars_knndm_feature_extended = spec$predictor_vars_knndm_feature_extended,
        twcv_specs = spec$twcv_specs_all,
        twcv_specs_knndm_geo = c(spec$twcv_specs_standard, spec$twcv_specs_extended),
        twcv_specs_knndm_feature = spec$twcv_specs_standard,
        twcv_specs_knndm_feature_extended = spec$twcv_specs_extended,
        run_knndm_geo = TRUE,
        run_knndm_feature = TRUE,
        run_knndm_feature_extended = TRUE,
        random_cv_seed = cv_seed_offset + base_int + 21L,
        spatial_cv_seed = cv_seed_offset + base_int + 22L,
        knndm_seed = cv_seed_offset + base_int + 23L,
        verbose = verbose
      )

      saveRDS(res_ked, ked_file)
      out$ked_status <- "saved"
    }

    out
  }, error = function(e) {
    list(
      file = basename(f),
      rf_status = "error",
      ked_status = "error",
      error = conditionMessage(e)
    )
  })
}


#' Run analysis for a single simulation file (unsafe/debug version)
#'
#' Identical to [run_one_analysis_file()] but without error handling. This
#' function is intended for debugging and should not be used in large-scale
#' batch processing.
#'
#' @inheritParams run_one_analysis_file
#'
#' @return Same structure as [run_one_analysis_file()], but errors are not caught.
run_one_analysis_file_unsafe <- function(f,
                                         analysis_dir = "analysis",
                                         cv_seed_offset = 500000,
                                         verbose = 0) {
  sim_name <- tools::file_path_sans_ext(basename(f))

  rf_file  <- file.path(analysis_dir, paste0(sim_name, "_rf.rds"))
  ked_file <- file.path(analysis_dir, paste0(sim_name, "_ked.rds"))

  if (!dir.exists(analysis_dir)) {
    dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
  }

  sim_obj <- load_simulation(f)
  spec <- make_analysis_spec_bundle(sim_obj)
  iwcv_vars <- unique(c(spec$env_vars, "d"))

  out <- list(
    file = sim_name,
    rf_status = NA_character_,
    ked_status = NA_character_,
    error = NA_character_
  )

  base_int <- sum(utf8ToInt(sim_name))

  # --------------------------------------------------
  # RF
  # --------------------------------------------------
  if (file.exists(rf_file)) {
    out$rf_status <- "skipped"
  } else {
    set.seed(cv_seed_offset + base_int + 1L)

    res_rf <- analyze_sim(
      sim_obj = sim_obj,
      model = "rf",
      predictor_vars = spec$predictor_vars,
      env_vars = spec$env_vars,
      iwcv_vars = iwcv_vars,
      run_iwcv = TRUE,
      predictor_vars_knndm_feature = spec$predictor_vars_knndm_feature,
      predictor_vars_knndm_feature_extended = spec$predictor_vars_knndm_feature_extended,
      twcv_specs = spec$twcv_specs_all,
      twcv_specs_knndm_geo = c(spec$twcv_specs_standard, spec$twcv_specs_extended),
      twcv_specs_knndm_feature = spec$twcv_specs_standard,
      twcv_specs_knndm_feature_extended = spec$twcv_specs_extended,
      run_knndm_geo = TRUE,
      run_knndm_feature = TRUE,
      run_knndm_feature_extended = TRUE,
      random_cv_seed = cv_seed_offset + base_int + 11L,
      spatial_cv_seed = cv_seed_offset + base_int + 12L,
      knndm_seed = cv_seed_offset + base_int + 13L,
      verbose = verbose
    )

    saveRDS(res_rf, rf_file)
    out$rf_status <- "saved"
  }

  # --------------------------------------------------
  # KED
  # --------------------------------------------------
  if (file.exists(ked_file)) {
    out$ked_status <- "skipped"
  } else {
    set.seed(cv_seed_offset + base_int + 2L)

    res_ked <- analyze_sim(
      sim_obj = sim_obj,
      model = "ked",
      predictor_vars = spec$predictor_vars,
      env_vars = spec$env_vars,
      iwcv_vars = iwcv_vars,
      run_iwcv = TRUE,
      predictor_vars_knndm_feature = spec$predictor_vars_knndm_feature,
      predictor_vars_knndm_feature_extended = spec$predictor_vars_knndm_feature_extended,
      twcv_specs = spec$twcv_specs_all,
      twcv_specs_knndm_geo = c(spec$twcv_specs_standard, spec$twcv_specs_extended),
      twcv_specs_knndm_feature = spec$twcv_specs_standard,
      twcv_specs_knndm_feature_extended = spec$twcv_specs_extended,
      run_knndm_geo = TRUE,
      run_knndm_feature = TRUE,
      run_knndm_feature_extended = TRUE,
      random_cv_seed = cv_seed_offset + base_int + 21L,
      spatial_cv_seed = cv_seed_offset + base_int + 22L,
      knndm_seed = cv_seed_offset + base_int + 23L,
      verbose = verbose
    )

    saveRDS(res_ked, ked_file)
    out$ked_status <- "saved"
  }

  out
}


#' Safely analyze a simulation object
#'
#' Wrapper around [analyze_sim()] that catches errors and returns `NULL`
#' on failure while printing a diagnostic message.
#'
#' @param sim_obj Simulation object.
#' @param model Model identifier.
#'
#' @return Analysis result or `NULL` if an error occurred.
safe_analyze <- function(sim_obj, model) {
  tryCatch(
    analyze_sim(sim_obj = sim_obj, model = model, verbose = 1),
    error = function(e) {
      message("  ERROR: ", conditionMessage(e))
      NULL
    }
  )
}
