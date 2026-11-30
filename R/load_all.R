# Load every file in R/ (except this one) into the global environment.
#
# Usage (from the project root):
#   source("R/load_all.R"); load_project(".")
# From app/app.R the root is "..", see that file.

load_project <- function(root = ".") {
  files <- list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE)
  files <- files[basename(files) != "load_all.R"]
  for (f in sort(files)) sys.source(f, envir = globalenv())
  invisible(files)
}
