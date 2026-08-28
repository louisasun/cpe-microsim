# =============================================================================
# CPE microsimulation: load the model
# =============================================================================
#
# Sources every component in dependency order. Call this once, from the package
# root directory, before using anything else:
#
#   setwd("<path to>/cpe-microsim")
#   source("R/00_load.R")
#
# Only the base and parallel packages are required.
# =============================================================================

CPE_MODEL_FILES <- c(
  "01_parameters.R",
  "02_simulation.R",
  "03_detection.R",
  "04_psa_parameters.R",
  "05_calibration.R",
  "06_cost_cea.R",
  "07_psa.R",
  "08_dsa.R"
)

local({
  root <- if (dir.exists("R") && file.exists(file.path("R", "01_parameters.R"))) {
    "R"
  } else if (file.exists("01_parameters.R")) {
    "."
  } else {
    stop("Cannot find the model files.\n",
         "Set the working directory to the cpe-microsim folder first, for example:\n",
         '  setwd("<path to>/cpe-microsim")\n',
         "Current working directory: ", getwd())
  }

  missing <- CPE_MODEL_FILES[!file.exists(file.path(root, CPE_MODEL_FILES))]
  if (length(missing) > 0L) {
    stop("These model files are missing from ", normalizePath(root), ":\n  ",
         paste(missing, collapse = "\n  "))
  }

  # local = FALSE puts the definitions in the global environment, so they remain
  # available after this block returns.
  for (f in CPE_MODEL_FILES) source(file.path(root, f), local = FALSE)
})

suppressWarnings(suppressMessages(library(parallel)))

invisible(TRUE)
