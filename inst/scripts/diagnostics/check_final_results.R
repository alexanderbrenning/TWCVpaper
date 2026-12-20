# Read-only verification of results; run from repository root.
local({
  fail <- function(...) stop(..., call. = FALSE)
  check <- function(ok, msg) if (!isTRUE(ok)) fail(msg)
  finite <- function(x) is.numeric(x) && length(x) > 0L && all(is.finite(x))
  check(file.exists("DESCRIPTION"), "Run from repository root")
  sim <- sort(list.files("sim_simulations", "^sim_.*[.]rds$", full.names=TRUE))
  rf <- sort(list.files("sim_analysis", "_rf[.]rds$", full.names=TRUE))
  rk <- sort(list.files("sim_analysis", "_ked[.]rds$", full.names=TRUE))
  vs <- sort(list.files("vs_results", "^vsim_iter_.*[.]rds$", full.names=TRUE))
  check(length(sim)==600L && length(rf)==600L && length(rk)==600L && length(vs)==100L, "Unexpected number of saved results")
  check(setequal(sub("_rf[.]rds$", ".rds", basename(rf)), basename(sim)) &&
        setequal(sub("_ked[.]rds$", ".rds", basename(rk)), basename(sim)), "Simulation/analysis names differ")
  blocks <- c("loocv", "cv_random", "cv_spatial", "cv_knndm_geo", "cv_knndm_feature", "buffered_loo")
  check_block <- function(b, label) {
    l <- b$losses
    check(is.data.frame(l) && finite(l$pred) && finite(l$se) && all(l$se >= 0), paste("Invalid losses:", label))
    for (w in b$weights) {
      if (is.null(w)) next
      x <- w$weights
      check(finite(x) && length(x)==nrow(l) && all(x>=0) && sum(x)>0, paste("Invalid weights:", label))
    }
  }
  for (f in c(rf,rk)) {
    a <- readRDS(f)
    check(finite(a$deployment$deployment_risk) && finite(a$deployment$predictions), paste("Invalid deployment:", f))
    if (grepl("_ked[.]rds$", f)) check(finite(a$deployment$prediction_variance) && all(a$deployment$prediction_variance>=0), paste("Invalid HRK variance:",f))
    for (nm in setdiff(c(blocks,"cv_knndm_feature_extended"),"buffered_loo")) check_block(a[[nm]], paste(f,nm))
    check_block(a$buffered_loo$results, paste(f,"buffered_loo"))
  }
  for (f in vs) {
    a <- readRDS(f)
    check(setequal(names(a$results), c("random","clustered","biased")), paste("Missing design:",f))
    for (d in names(a$results)) {
      check(setequal(names(a$results[[d]]),c("rf","lm")),paste("Missing model:",f,d))
      for (m in names(a$results[[d]])) {
        b <- a$results[[d]][[m]]
        check(finite(b$deployment$deployment_risk), paste("Invalid VS deployment:",f,d,m))
        for (nm in blocks) check_block(b[[nm]],paste(f,d,m,nm))
      }
    }
  }
  a <- readRDS("no2_results/res_no2.rds")
  check(setequal(names(a$results),c("rf","ked")),"Missing NO2 model")
  for (m in names(a$results)) {
    for (nm in setdiff(blocks,"buffered_loo")) check_block(a$results[[m]][[nm]],paste("NO2",m,nm))
    check_block(a$results[[m]]$buffered_loo$results,paste("NO2",m,"buffered_loo"))
  }
  p <- "validation_audit/shrinkage_coverage"
  issues <- read.csv(file.path(p,"diagnostic_issues.csv"))
  check(nrow(issues)==0L,"Audit issues present; rerun audits if stale")
  inv <- read.csv(file.path(p,"shrinkage_inventory.csv"))
  check(nrow(inv)>0L && all(inv$complete_rmse_curve %in% TRUE) && all(inv$complete_ess_curve %in% TRUE) && all(inv$mse_method=="direct_losses"),"Incomplete audit inventory")
  principal <- subset(inv, estimator==ifelse(study=="virtual_species","twcv_extended","twcv"))
  expected <- c(geostatistical=6000L,virtual_species=3000L,no2=10L)
  actual <- tapply(principal$n_blocks, principal$study,sum)
  check(setequal(names(actual),names(expected)) && all(actual[names(expected)]==expected),"Wrong principal audit block counts")
  figures <- readLines("inst/scripts/diagnostics/publication_figures.txt")
  check(all(file.exists(figures)) && all(file.info(figures)$size>0),paste("Missing figures:",paste(figures[!file.exists(figures)],collapse=", ")))
  message("PASS: saved analyses, audit completeness and publication figure presence. No files altered.")
})
