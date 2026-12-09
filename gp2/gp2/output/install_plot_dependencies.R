# Install only required plotting packages and their runtime dependencies locally.
# From the project root: Rscript "output test 2/install_plot_dependencies.R"
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[1L]) else NULL
output <- if (length(args)) args[1L] else if (!is.null(script_path)) dirname(script_path) else "output test 2"
library_path <- file.path(output, ".r-library")
if (!dir.exists(library_path) && !dir.create(library_path, recursive = TRUE)) stop("Cannot create local R library.")
# Keep installed binaries out of version control without changing repository settings.
ignore_file <- file.path(library_path, ".gitignore")
if (!file.exists(ignore_file)) writeLines("*", ignore_file)
.libPaths(c(normalizePath(library_path, winslash = "/"), .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 300)
packages <- c("ggplot2", "ggpubr")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  utils::install.packages(missing, lib = library_path, dependencies = NA, type = "win.binary")
}
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Packages still unavailable: ", paste(missing, collapse = ", "))
cat("Installed library:", normalizePath(library_path, winslash = "/"), "\n")
for (package in packages) cat(package, as.character(utils::packageVersion(package)), "\n")
