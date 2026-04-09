devtools::load_all()

sim_iter <- make_virtual_species_simulation_iteration(
  wgrid = wgrid,
  spoly = spoly,
  n = 200,
  designs = "clustered"
)

res <- analyze_vs(
  sim_obj = sim_iter[["clustered"]],
  model = "rf",
  run_deployment = TRUE,
  run_loocv = TRUE,
  run_random_cv = TRUE,
  run_spatial_cv = FALSE,
  run_buffered_loo = TRUE,
  run_knndm_geo = TRUE,
  run_knndm_feature = TRUE,
  run_iwcv = TRUE,
  verbose = 2
)

names(res)
names(res$cv_random$estimators)
names(res$cv_random$weights)
names(res$buffered_loo$estimators)
res$buffered_loo$twcv_specs$twcv_extended$balancing_vars
res$buffered_loo$weights$twcv_extended$balancing_vars
res$buffered_loo$weights$iwcv$iwcv_vars
res$buffered_loo$weights$iwcv$selected_vars
names(res$buffered_loo$weights)
head(res$cv_random$losses)
head(res$buffered_loo$losses)
res$distance_discrepancy_table
