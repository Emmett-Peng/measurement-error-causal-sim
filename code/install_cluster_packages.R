# Install the study packages into an R-version-specific project library.

args <- commandArgs(trailingOnly = TRUE)
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else
  "install_cluster_packages.R"
project_dir <- normalizePath(dirname(script), winslash = "/", mustWork = TRUE)
r_series <- paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = ".")
library_dir <- if (length(args)) args[[1L]] else
  file.path(project_dir, "library", r_series)

dir.create(library_dir, recursive = TRUE, showWarnings = FALSE)
library_dir <- normalizePath(library_dir, winslash = "/", mustWork = TRUE)
.libPaths(c(library_dir, .libPaths()))

minimum <- c(gbm = "2.2.2", dbarts = "0.9-34")
needs_install <- vapply(names(minimum), function(package) {
  !requireNamespace(package, quietly = TRUE) ||
    packageVersion(package) < package_version(minimum[[package]])
}, logical(1))

if (any(needs_install)) {
  install.packages(names(minimum)[needs_install], repos = "https://cloud.r-project.org",
                   lib = library_dir, dependencies = NA)
}

bad <- vapply(names(minimum), function(package) {
  !requireNamespace(package, quietly = TRUE) ||
    packageVersion(package) < package_version(minimum[[package]])
}, logical(1))
if (any(bad)) {
  stop("Required package versions were not installed: ",
       paste(names(minimum)[bad], minimum[bad], sep = ">=", collapse = ", "))
}

message("Cluster library ready: ", library_dir)
print(vapply(names(minimum), function(package)
  as.character(packageVersion(package)), character(1)))
