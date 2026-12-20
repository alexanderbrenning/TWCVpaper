# Publication figures from current audit CSVs only; no model fits or RDS reads.
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})
local({
  input_dir <- "validation_audit/shrinkage_coverage"
  output_dir <- "figures"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dpi <- 300; verbose <- TRUE; reference_lambda <- 0.2
  scheme_labels <- c(buffered_loo = "Target-buffered LOO", cv_random = "Random", cv_spatial = "LOBO", cv_knndm_geo = "Spatial kNNDM", cv_knndm_feature = "Feature kNNDM")
  scheme_levels <- unname(scheme_labels)
  scheme_colours <- setNames(c("#009E73", "#0072B2", "#D55E00", "#E69F00", "#56B4E9"), scheme_levels)
  read_audit <- function(f) read.csv(file.path(input_dir, f), stringsAsFactors = FALSE)
  shrink <- read_audit("shrinkage_summary_principal.csv")
  ranges <- read_audit("range_coverage_summary.csv")
  margins <- read_audit("no2_shrinkage_margins.csv")
  stopifnot(all(shrink$n_complete_rmse == shrink$n_blocks), all(shrink$n_complete_ess == shrink$n_blocks))
  key <- c("study", "model", "design", "trend", "residual_range", "scheme", "lambda")
  stopifnot(!anyDuplicated(shrink[key]))
  range_key <- c("study", "model", "design", "trend", "residual_range", "scheme", "descriptor")
  stopifnot(!anyDuplicated(ranges[range_key]))
  model_label <- function(x) {
    out <- c(rf = "RF", ked = "RK", lm = "LM")[x]
    ifelse(is.na(out), x, unname(out))
  }
  design_label <- function(x) {
    out <- c(random = "Random", clustered = "Clustered", biased = "Biased", NO2 = "NO2")[x]
    ifelse(is.na(out), x, unname(out))
  }
  design_order <- function(x) {
    match(x, c("random", "clustered", "biased", "NO2"))
  }
  safe_file <- function(x) gsub("[^A-Za-z0-9_-]", "_", x)
  save_plot <- function(p, name, width, height) {
    if (verbose) message("Writing ", name, ".png")
    ggsave(file.path(output_dir, paste0(name, ".png")), p, width = width,
           height = height, units = "in", dpi = dpi, bg = "white", limitsize = FALSE)
  }
  # Do not silently average incompatible recorded weighting configurations.
  # A separate line would be required if the principal specification changed
  # between saved replicates. Omit those groups from the figure and keep CSVs.
  plot_ready <- function(d) {
    if (!nrow(d)) return(d)
    key <- c("study", "model", "design", "trend", "residual_range", "scheme", "lambda")
    dup <- duplicated(d[key]) | duplicated(d[key], fromLast = TRUE)
    if (any(dup)) {
      warning("Mixed saved principal configurations; omitted overlapping plot groups. See configuration CSV.",
              call. = FALSE)
      d <- d[!dup, , drop = FALSE]
    }
    d
  }
  add_scenario <- function(d, study) {
    d <- d[order(match(d$model, c("rf", "ked", "lm")), design_order(d$design),
                 suppressWarnings(as.numeric(d$residual_range)), na.last = TRUE), , drop = FALSE]
    d$scenario <- if (study == "geostatistical") {
      design_label(d$design)
    } else if (study == "virtual_species") {
      design_label(d$design)
    } else {
      model_label(d$model)
    }
    d$scenario <- factor(d$scenario, levels = unique(d$scenario))
    d$generator <- factor(unname(scheme_labels[d$scheme]), levels = scheme_levels)
    d
  }
  shrink_figure <- function(d, study, file, title) {
    if (!nrow(d)) return(invisible(NULL))
    d <- add_scenario(d, study)
    fields <- if (study == "no2") {
      c("mean_rmse", "mean_ess_fraction", "max_marginal_discrepancy")
    } else {
      c("rmsee", "mean_ess_fraction")
    }
    fields <- fields[fields %in% names(d)]
    fields <- fields[vapply(fields, function(v) any(is.finite(d[[v]])), logical(1))]
    if (!length(fields)) return(invisible(NULL))
    metric_names <- c(rmsee = "RMSEE", mean_ess_fraction = "Case ESS / n",
                      bias = "Bias of RMSE estimate", sd_error = "SD of RMSE error",
                      mean_rmse = "Estimated RMSE (µg/m³)",
                      max_marginal_discrepancy = "Max marginal discrepancy (pp)")
    long <- dplyr::bind_rows(lapply(fields, function(v) {
      data.frame(scenario = as.character(d$scenario), generator = d$generator,
                 lambda = d$lambda, metric = v,
                 value = d[[v]] * (if (v == "max_marginal_discrepancy") 100 else 1))
    }))
    panels <- as.vector(t(outer(levels(d$scenario), unname(metric_names[fields]),
                               paste, sep = "\n")))
    long$panel <- factor(paste(long$scenario, metric_names[long$metric], sep = "\n"),
                         levels = panels)
    # Include the common per-metric bounds in every panel. This avoids visual
    # exaggeration of small differences by independent facet scaling.
    bounds <- dplyr::bind_rows(lapply(fields, function(v) {
      vals <- long$value[long$metric == v & is.finite(long$value)]
      if (v == "mean_ess_fraction") {
        lim <- c(0, 1)
      } else if (v == "bias") {
        lim <- c(-1, 1) * max(abs(vals), 1e-8)
      } else if (v == "mean_rmse") {
        lim <- range(vals)
      } else {
        lim <- c(0, max(vals, 1e-8))
      }
      data.frame(panel = rep(paste(levels(d$scenario), metric_names[v], sep = "\n"), each = 2L),
                 lambda = 0, value = rep(lim, times = nlevels(d$scenario)))
    }))
    bounds$panel <- factor(bounds$panel, levels = panels)
    zeros <- unique(long[long$metric == "bias", "panel", drop = FALSE])
    p <- ggplot(long, aes(lambda, value, colour = generator, group = generator)) +
      geom_blank(data = bounds, aes(lambda, value), inherit.aes = FALSE) +
      geom_vline(xintercept = reference_lambda, linetype = "dashed", colour = "grey55", linewidth = 0.35) +
      geom_line(linewidth = 0.65, na.rm = TRUE) +
      geom_point(data = long[long$lambda %in% c(0, reference_lambda, 1), ], size = 1.15, na.rm = TRUE) +
      facet_wrap(~panel, ncol = length(fields), scales = "free_y", drop = FALSE) +
      scale_x_continuous(breaks = c(0, 0.2, 0.5, 1), limits = c(0, 1)) +
      scale_colour_manual(values = scheme_colours, breaks = scheme_levels, drop = TRUE) +
      labs(title = title, x = "Shrinkage towards task-uniform weights", y = NULL,
           colour = NULL, caption = if (study == "virtual_species") {
             "Dashed line: lambda = 0.2. Complete replicate curves use saved individual losses; ESS uses the original sample size."
           } else if (study == "no2") {
             "Dashed line: lambda = 0.2. Deployment RMSE is unknown. Marginal discrepancy is in percentage points (pp)."
           } else {
             "Dashed line: lambda = 0.2. Simulation summaries use complete replicate curves; ESS uses the original sample size."
           }) +
      theme_bw(base_size = 10) +
      theme(legend.position = "bottom", panel.grid.minor = element_blank(),
            strip.text = element_text(size = 9), plot.caption = element_text(hjust = 0, size = 8),
            plot.title = element_text(size = 12), panel.spacing = grid::unit(0.65, "lines"))
    if (nrow(zeros)) {
      zeros$zero <- 0
      p <- p + geom_hline(data = zeros, aes(yintercept = zero), colour = "grey70", linewidth = 0.3)
    }
    p <- p + labs(title = NULL, caption = NULL, x = "Shrinkage towards task-uniform weights (λ)")
    save_plot(p, file, width = max(8, 3.05 * length(fields)),
              height = max(4.4, 1.8 * nlevels(d$scenario) + 1.4))
    invisible(NULL)
  }

  coverage_figure <- function(d, study, file, title) {
    if (!nrow(d)) return(invisible(NULL))
    d <- add_scenario(d, study)
    d$descriptor_label <- d$descriptor
    pretty <- c(d = "Prediction distance", elevation = "Elevation", distcoast = "Coast distance",
                pop_dens_local = "Population count", TRI = "TRI", TPI = "TPI")
    k <- d$descriptor %in% names(pretty)
    d$descriptor_label[k] <- unname(pretty[d$descriptor[k]])
    # Show the union(s) first, then prediction distance and remaining variables.
    desired <- c("Any descriptor", "Any balancing descriptor", "Prediction distance",
                 "Elevation", "Coast distance", "Population count", "TRI", "TPI")
    order_desc <- c(intersect(desired, unique(d$descriptor_label)),
                    sort(setdiff(unique(d$descriptor_label), desired)))
    d$descriptor_label <- factor(d$descriptor_label, levels = rev(order_desc))
    d$cell_label <- ifelse(!is.finite(d$mean_fraction_outside), "NA",
                           ifelse(d$mean_fraction_outside > 0 & d$mean_fraction_outside < 0.001,
                                  "<0.1", sprintf("%.1f", 100 * d$mean_fraction_outside)))
    d$text_light <- is.finite(d$mean_fraction_outside) & d$mean_fraction_outside > 0.40
    p <- ggplot(d, aes(generator, descriptor_label, fill = mean_fraction_outside)) +
      geom_tile(colour = "white", linewidth = 0.5) +
      geom_text(aes(label = cell_label, colour = text_light), size = 3, show.legend = FALSE) +
      facet_wrap(~scenario, ncol = if (study == "no2") 2L else 1L) +
      scale_fill_gradient(low = "#f7fbff", high = "#08519c", limits = c(0, 1),
                          trans = "sqrt", breaks = c(0, .1, .5, 1),
                          labels = function(x) paste0(100 * x, "%"), na.value = "grey85") +
      scale_colour_manual(values = c(`FALSE` = "#222222", `TRUE` = "white")) +
      scale_x_discrete(drop = FALSE) +
      labs(title = title, x = NULL, y = NULL, fill = "Outside range",
           caption = "Cells: mean percentage of evaluable deployment tasks outside empirical validation ranges.\nAny descriptor is a union of marginal violations, not a joint extrapolation diagnostic.") +
      theme_bw(base_size = 10) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom",
            panel.grid = element_blank(), strip.text = element_text(size = 9),
            plot.caption = element_text(hjust = 0, size = 8))
    p <- p + labs(title = NULL, caption = NULL) + guides(fill = guide_colourbar(barwidth = grid::unit(65, "mm")))
    save_plot(p, file, width = 10.5,
              height = max(4.8, ceiling(nlevels(d$scenario) / if (study == "no2") 2 else 1) * (1.25 + .28 * length(order_desc)) + 1.4))
    invisible(NULL)
  }

  # Equal averages of setting-specific statistics, not pooled errors.
  for (st in c("geostatistical", "virtual_species")) {
    prefix <- if (st == "geostatistical") "sfig" else "vsfig"
    expected <- if (st == "geostatistical") 8L else 2L
    d <- shrink |> filter(study == st) |>
      group_by(design, scheme, lambda) |>
      summarise(rmsee = mean(rmsee), mean_ess_fraction = mean(mean_ess_fraction), n_settings = n(), .groups = "drop")
    stopifnot(nrow(d) > 0, all(d$n_settings == expected), all(is.finite(d$rmsee)), all(is.finite(d$mean_ess_fraction)))
    d$model <- "all"; d$trend <- "all"; d$residual_range <- "all"
    shrink_figure(d, st, paste0(prefix, "_shrinkage_compact"), NULL)
    gr <- ranges |> filter(study == st, descriptor %in% c("Any descriptor", "Any balancing descriptor", "d")) |>
      group_by(design, scheme, descriptor, member_descriptors) |>
      summarise(mean_fraction_outside = mean(mean_fraction_outside), n_settings = n(), .groups = "drop")
    stopifnot(nrow(gr) > 0, all(gr$n_settings == expected), all(is.finite(gr$mean_fraction_outside)))
    gr$model <- "all"; gr$trend <- "all"; gr$residual_range <- "all"
    coverage_figure(gr, st, paste0(prefix, "_range_coverage_compact"), NULL)
  }
  stopifnot(!anyDuplicated(margins[c("model", "scheme", "estimator", "lambda")]))
  no2 <- filter(shrink, study == "no2") |> left_join(margins, by = c("model", "scheme", "estimator", "lambda"))
  stopifnot(all(is.finite(no2$max_marginal_discrepancy)))
  shrink_figure(no2, "no2", "aqsfig_shrinkage", NULL)
  coverage_figure(filter(ranges, study == "no2"), "no2", "aqsfig_range_coverage", NULL)
})
