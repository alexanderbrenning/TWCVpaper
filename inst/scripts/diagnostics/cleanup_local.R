# Dry run by default. Move, never delete. Run from repository root.
local({
  apply <- FALSE # change only after inspecting dry run and independent backup
  stopifnot(file.exists("DESCRIPTION"))
  paths <- c("sim_analysis_pre_rk_robust", "sim_analysis_rk_robust",
    "inst/scripts/sim_02b_repair_rk.R", "inst/scripts/sim_02c_publish_rk.R",
    "audit_saved_validation.R", "audit_shrinkage_coverage.R", "plot_publication_diagnostics.R", "README_v5-14.md",
    "sim_analysis/old_prediction_audit.csv", "sim_analysis/repair_status.csv")
  paths <- paths[file.exists(paths)]
  backup <- file.path(dirname(normalizePath(".")),paste0("TWCVpaper-historical-",format(Sys.time(),"%Y%m%d-%H%M%S")))
  print(data.frame(from=paths,to=file.path(backup,paths)))
  if (!apply) {
    message("Dry run only. No files moved.")
  } else {
  stopifnot(!dir.exists("sim_analysis_publish_tmp"), !file.exists(backup))
  source("inst/scripts/diagnostics/check_final_results.R",local=new.env())
  replacements <- c("inst/scripts/diagnostics/audit_saved_validation.R","inst/scripts/diagnostics/audit_shrinkage_coverage.R","inst/scripts/publication/plot_publication_diagnostics.R","README.md")
  stopifnot(all(file.exists(replacements)))
  if (dir.exists("sim_analysis_rk_robust")) {
    staged <- sort(list.files("sim_analysis_rk_robust", "_ked[.]rds$"))
    final <- sort(list.files("sim_analysis", "_ked[.]rds$"))
    stopifnot(length(staged)==600L, identical(staged,final),
      identical(unname(tools::md5sum(file.path("sim_analysis_rk_robust",staged))),unname(tools::md5sum(file.path("sim_analysis",final)))))
  }
  for (p in paths) {
    dest <- file.path(backup,p); dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
    if (!file.rename(p,dest)) stop("Move failed: ",p,". Earlier moves remain in ",backup)
  }
  message("Historical files moved to ",backup)
  }
})
