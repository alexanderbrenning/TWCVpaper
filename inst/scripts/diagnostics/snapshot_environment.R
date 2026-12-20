# Optional explicit snapshot of the actual local R library. Does not install packages or activate renv.
stopifnot(file.exists("DESCRIPTION"),requireNamespace("renv",quietly=TRUE))
renv::snapshot(
  project = ".",
  type = "implicit",
  exclude = "gstlearn",
  lockfile = "renv.lock",
  prompt = FALSE
)
