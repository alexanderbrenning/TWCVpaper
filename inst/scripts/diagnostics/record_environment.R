# Capture the current environment, not a reconstruction of past runs.
local({
  stopifnot(file.exists("DESCRIPTION"))
  d <- "reproducibility"; dir.create(d,showWarnings=FALSE)
  capture.output({print(Sys.time()); print(sessionInfo()); print(RNGkind()); print(extSoftVersion());
    if(requireNamespace("sf",quietly=TRUE)) print(sf::sf_extSoftVersion());
    if(requireNamespace("terra",quietly=TRUE)) print(try(terra::gdal(lib="all"),silent=TRUE));
    print(Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS")))
  },file=file.path(d,"environment.txt"))
  fields <- c("Package", "Version", "Built", "Repository")
  ip <- as.data.frame(utils::installed.packages(fields = "Repository", noCache = TRUE),
                      stringsAsFactors = FALSE)
  for (field in setdiff(fields, names(ip))) ip[[field]] <- rep(NA_character_, nrow(ip))
  ip <- ip[, fields, drop = FALSE]
  write.csv(ip,file.path(d,"installed_packages.csv"),row.names=FALSE)
  inputs <- list.files("inst/extdata",recursive=TRUE,full.names=TRUE)
  inputs <- inputs[!file.info(inputs)$isdir]
  write.csv(data.frame(file=inputs,md5=unname(tools::md5sum(inputs))),file.path(d,"input_checksums.csv"),row.names=FALSE)
  message("Recorded current environment and input checksums in ",d)
})
