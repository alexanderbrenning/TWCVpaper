# ------------------------------------------------------------
# QQ plot of deployment vs realized task prediction distances
# for one saved analysis result
# ------------------------------------------------------------

# analysis_file <- "analysis/sim_sd-clustered_trend-weak_rho-0p05_rep-0040_ked.rds"
analysis_file <- "analysis/sim_sd-random_trend-strong_rho-0p10_rep-0004_ked.rds"
res <- readRDS(analysis_file)


d_est <- res$buffered_loo$results$losses$d
w_est <- res$buffered_loo$results$weights$dwcv
d_dep <- res$tasks$grid_tasks$d

par(mfrow=c(1,2))
qqplot(d_est, d_dep); abline(c(0,1))
plot(d_est, w_est$weights)


par(mfrow=c(2,1))
hist(d_est, br = 100, col = "lightgrey", main = NULL)
hist(d_dep, br = 100, col = "lightgrey", main = NULL)



sim_file <- "simulations/sim_sd-random_trend-weak_rho-0p10_rep-0021.rds"
d <- readRDS(sim_file)$data$sample
fit <- lm(z~x1+x2, data = d)
summary(fit)
