# One entry point for the complete study, checks, resume, and reporting.
# RStudio: source("run.R"); run_study(action = "check"); run_study()
# Command line: Rscript run.R check | run | summarize [--option value]

.study_entry_path <- local({
  source_paths <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1L]
  }, character(1))
  source_paths <- source_paths[nzchar(source_paths)]
  if (length(source_paths)) {
    normalizePath(tail(source_paths, 1L), winslash = "/", mustWork = TRUE)
  } else {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(file_arg) != 1L) stop("Source run.R or use Rscript run.R.")
    normalizePath(sub("^--file=", "", file_arg), winslash = "/", mustWork = TRUE)
  }
})
.study_engine <- new.env(parent = globalenv())
.study_engine$study_root <- dirname(.study_entry_path)
.study_modules <- c("settings.R", "data.R", "curves.R", "gps.R", "bart.R",
                    "analysis.R", "performance.R", "study.R", "checks.R")
for (.study_module in .study_modules) {
  .study_path <- file.path(.study_engine$study_root, .study_module)
  if (file.exists(.study_path)) sys.source(.study_path, envir = .study_engine)
  else if (.study_module != "checks.R") stop("Missing study module: ", .study_path)
}
.study_engine$loaded_source_md5 <- tools::md5sum(c(.study_entry_path,
  .study_engine$study_source_files(.study_engine$study_root)))

run_study <- local({
  engine <- .study_engine
  function(config = NULL, action = c("run", "check", "summarize"), overrides = list()) {
    action <- match.arg(action)
    current_hashes <- tools::md5sum(c(file.path(engine$study_root, "run.R"),
                                     engine$study_source_files(engine$study_root)))
    if (!identical(current_hashes, engine$loaded_source_md5))
      stop("Study source files changed after loading. Source run.R again before running; no work was started.")
    configuration <- engine$study_load_config(engine$study_root, config, overrides)
    engine$study_dispatch(engine$study_root, configuration, action)
  }
})

if (sys.nframe() == 0L) {
  tryCatch(.study_engine$study_cli(run_study), error = function(e) {
    message("ERROR: ", conditionMessage(e))
    quit(save = "no", status = 1L, runLast = FALSE)
  })
}
