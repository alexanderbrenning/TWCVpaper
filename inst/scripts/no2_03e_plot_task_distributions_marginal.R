# -------------------------------------------------------------------------
# NO2 case study: marginal task distributions before and after weighting
# Run from the repository root, using existing no2_results/res_no2.rds.
# No model fitting, weight estimation or modification of saved results.
# -------------------------------------------------------------------------

library(ggplot2)
library(patchwork)

results_dir <- "no2_results"
fig_dir <- "no2_figures"
model <- "rf"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Same designs as aqfig2 and aqsfig_full_tasks, respectively.
design_names <- c(
  deployment = "Deployment",
  buffered_loo = "Target-buffered LOO",
  cv_random = "Random",
  cv_spatial = "LOBO",
  cv_knndm_geo = "Spatial kNNDM",
  cv_knndm_feature = "Feature kNNDM",
  loocv = "LOO"
)
main_designs <- setdiff(names(design_names), "loocv")
full_designs <- names(design_names)

# Consistent colors across all panels and both figures.
task_colors <- c(
  "Deployment" = "#222222",
  "Random" = "#0072B2",
  "Spatial kNNDM" = "#E69F00",
  "Target-buffered LOO" = "#009E73",
  "LOO" = "#CC79A7",
  "LOBO" = "#D55E00",
  "Feature kNNDM" = "#56B4E9"
)
methods <- c(unweighted = "Unweighted", twcv = "Target-weighted",
             iwcv = "Importance-weighted")

res_no2 <- readRDS(file.path(results_dir, "res_no2.rds"))
res <- res_no2$results[[model]]
if (is.null(res)) {
  stop("No saved results for model: ", model)
}

get_block <- function(design) {
  if (design == "deployment") {
    return(list(losses = res$tasks$grid_tasks))
  } else if (design == "buffered_loo") {
    return(res$buffered_loo$results)
  } else {
    return(res[[design]])
  }
}

# Attach saved weights to their original rows BEFORE filtering descriptors.
# A missing weighting scheme is omitted, never replaced with equal weights.
extract_tasks <- function(design, method) {
  block <- get_block(design)
  dat <- block$losses
  if (is.null(dat) || nrow(dat) == 0L) {
    message("Skipping missing task data: ", design)
    return(NULL)
  }
  if (!all(c("d", "pop_dens_local") %in% names(dat))) {
    stop("Missing task descriptors for: ", design)
  }

  if (design == "deployment" || method == "unweighted") {
    w <- rep(1, nrow(dat))
  } else {
    w <- block$weights[[method]]$weights
    if (is.null(w)) {
      message("Skipping unavailable weights: ", design, " / ", method)
      return(NULL)
    }
    if (!is.numeric(w) || length(w) != nrow(dat) ||
        any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) {
      stop("Invalid or misaligned weights: ", design, " / ", method)
    }
  }

  # Keep a common set of valid task rows for both marginal descriptors.
  keep <- is.finite(dat$d) & dat$d >= 0 &
    is.finite(dat$pop_dens_local) & dat$pop_dens_local >= 0
  if (any(!keep)) {
    warning("Dropping ", sum(!keep), " invalid task rows: ", design,
            " / ", method, call. = FALSE)
  }
  w <- as.numeric(w[keep])
  if (length(w) < 2L || sum(w) <= 0) {
    stop("Insufficient valid task data or positive weight: ", design,
         " / ", method)
  }
  data.frame(
    design = design,
    task_type = unname(design_names[design]),
    method = unname(methods[method]),
    sqrt_distance_km = sqrt(dat$d[keep] / 1000),
    log_population = log1p(dat$pop_dens_local[keep]),
    weight = w / sum(w)
  )
}

# All tasks are used; no random subsampling of weighted distributions.
parts <- list()
for (method in names(methods)) {
  for (design in full_designs) {
    tasks <- extract_tasks(design, method)
    if (!is.null(tasks)) {
      parts[[length(parts) + 1L]] <- tasks
    }
  }
}
task_df <- do.call(rbind, parts)
if (is.null(task_df) || !any(task_df$design == "deployment")) {
  stop("Deployment tasks are required for the reference distribution.")
}

# Use one common bandwidth per descriptor, estimated from the pooled
# unweighted tasks, and one common evaluation grid for every curve.
# Reflection at zero avoids placing probability mass below the natural lower
# bounds of the transformed descriptors. Each curve integrates to one
# (up to numerical approximation).
make_densities <- function(variable) {
  x <- task_df[[variable]][task_df$method == methods[["unweighted"]]]
  bw <- stats::bw.nrd0(x)
  if (!is.finite(bw) || bw <= 0) {
    stop("Cannot determine a positive bandwidth for: ", variable)
  }
  upper <- max(x) + 4 * bw
  groups <- split(task_df, interaction(task_df$design, task_df$method,
                                      drop = TRUE))
  curves <- lapply(groups, function(g) {
    v <- g[[variable]]
    w <- g$weight / sum(g$weight)
    den <- stats::density(c(v, -v), weights = rep(w / 2, 2),
                          bw = bw, from = 0, to = upper, n = 1024)
    data.frame(design = g$design[1], task_type = g$task_type[1],
               method = g$method[1], x = den$x,
               density = 2 * pmax(den$y, 0))
  })
  out <- do.call(rbind, curves)
  out$method <- factor(out$method, levels = unname(methods))
  out$task_type <- factor(out$task_type, levels = unname(design_names))
  out
}

distance_density <- make_densities("sqrt_distance_km")
population_density <- make_densities("log_population")

make_distance_scale <- function(xmax) {
  km_breaks <- pretty(c(0, xmax^2), n = 5)
  km_breaks <- km_breaks[km_breaks >= 0]
  scale_x_continuous(
    limits = c(0, xmax),
    breaks = sqrt(km_breaks),
    labels = function(x) format(round(x^2, 2), trim = TRUE),
    expand = expansion(mult = c(0, 0.02))
  )
}

plot_column <- function(density_df, designs, xlab, show_rows = TRUE,
                        show_legend = TRUE, distance_scale = FALSE) {
  designs <- designs[designs %in% density_df$design]
  dat <- density_df[density_df$design %in% designs, , drop = FALSE]

  # Draw order: other designs first, then Target-buffered LOO, then Deployment.
  is_deployment <- dat$design == "deployment"
  is_buffered <- dat$design == "buffered_loo"

  p <- ggplot(dat, aes(x = x, y = density, color = task_type)) +
    geom_line(data = dat[!is_deployment & !is_buffered & dat$design != "cv_random", , drop = FALSE],
              linewidth = 0.8) +
    geom_line(data = dat[dat$design == "cv_random", , drop = FALSE],
              linewidth = 0.8) +
    geom_line(data = dat[is_buffered, , drop = FALSE],
              linewidth = 0.95) +
    geom_line(data = dat[is_deployment, , drop = FALSE],
              linewidth = 1.15, linetype = "dashed") +
    facet_grid(method ~ ., drop = FALSE) +
    scale_color_manual(values = task_colors,
                       breaks = unname(design_names[designs]),
                       limits = unname(design_names[designs]), drop = FALSE) +
    scale_y_continuous(limits = c(0, max(density_df$density) * 1.02),
                       expand = expansion(mult = c(0, 0.02))) +
    labs(x = xlab, y = "Density", color = NULL) +
    guides(color = guide_legend(
      nrow = 2, byrow = TRUE,
      override.aes = list(
        linewidth = c(1.1, rep(0.9, length(designs) - 1L)),
        linetype = ifelse(designs == "deployment", 2, 1)
      )
    )) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95"),
          strip.text.y = element_text(angle = -90),
          legend.position = if (show_legend) "bottom" else "none")

  if (distance_scale) {
    p <- p + make_distance_scale(max(density_df$x))
  } else {
    p <- p + scale_x_continuous(limits = range(density_df$x),
                                expand = expansion(mult = c(0, 0.02)))
  }

  if (!show_rows) {
    p <- p + theme(strip.text.y = element_blank(),
                   strip.background.y = element_blank())
  }
  p
}

make_figure <- function(designs) {
  p_distance <- plot_column(
    distance_density,
    designs,
    "Prediction distance (km; sqrt-transformed scale)",
    show_rows = FALSE,
    show_legend = TRUE,
    distance_scale = TRUE
  )
  p_population <- plot_column(
    population_density,
    designs,
    "log(1 + population count)",
    show_legend = TRUE
  )
  (p_distance + p_population + plot_layout(ncol = 2, guides = "collect")) &
    theme(legend.position = "bottom")
}

p_main <- make_figure(main_designs)
p_full <- make_figure(full_designs)

print(p_main)
print(p_full)

ggsave(file.path(fig_dir, "aqfig2_marginal.png"), p_main,
       width = 9, height = 8, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "aqsfig_full_tasks_marginal.png"), p_full,
       width = 9, height = 8, dpi = 300, bg = "white")
