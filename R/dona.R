#' Find the installed DONA pipeline
#'
#' Returns the folder containing the pipeline scripts included with DONA.
#'
#' @return A character string containing the pipeline folder.
#' @export
dona_pipeline_path <- function() {
  path <- system.file("pipeline", package = "DONA")
  if (!nzchar(path)) stop("The DONA pipeline files could not be found.")
  path
}

#' Copy the DONA pipeline to a working folder
#'
#' Copies the editable configuration and analysis scripts to a folder chosen by the user.
#' This is the easiest way to start a new analysis without editing the installed package.
#'
#' @param path Folder where the pipeline should be copied.
#' @param overwrite Whether existing files may be replaced.
#'
#' @return The copied pipeline folder, invisibly.
#' @export
dona_copy_pipeline <- function(path = "DONA_analysis", overwrite = FALSE) {
  source_path <- dona_pipeline_path()
  if (dir.exists(path) && length(list.files(path, all.files = TRUE, no.. = TRUE)) > 0 && !overwrite) stop("The destination is not empty. Use overwrite = TRUE to replace matching files.")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(source_path, recursive = TRUE, all.files = TRUE, full.names = TRUE, no.. = TRUE)
  relative <- substring(files, nchar(source_path) + 2)
  for (i in seq_along(files)) {
    destination <- file.path(path, relative[i])
    if (dir.exists(files[i])) {
      dir.create(destination, recursive = TRUE, showWarnings = FALSE)
    } else {
      dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
      file.copy(files[i], destination, overwrite = overwrite)
    }
  }
  message("DONA pipeline copied to: ", normalizePath(path, mustWork = FALSE))
  invisible(normalizePath(path, mustWork = FALSE))
}

.run_dona_script <- function(project_folder, script) {
  project_folder <- normalizePath(project_folder, mustWork = TRUE)
  script_path <- file.path(project_folder, script)
  if (!file.exists(script_path)) stop("Could not find: ", script_path)
  old <- getwd()
  on.exit(setwd(old), add = TRUE)
  setwd(project_folder)
  sys.source(script_path, envir = new.env(parent = globalenv()))
  invisible(TRUE)
}

#' Run DONA inference
#'
#' Runs the main R inference workflow using the config.R file inside the selected project folder.
#' CellPhoneDB is run separately because it uses Python.
#'
#' @param project_folder Folder created by [dona_copy_pipeline()].
#'
#' @return TRUE invisibly after completion.
#' @export
dona_run <- function(project_folder = ".") {
  .run_dona_script(project_folder, "run_pipeline.R")
}

#' Run DONA downstream analysis
#'
#' Runs ranking, plotting, expression checks and cross-tool consensus. Condition-change
#' comparisons are only performed when exactly two conditions are available.
#'
#' @param project_folder Folder created by [dona_copy_pipeline()].
#'
#' @return TRUE invisibly after completion.
#' @export
dona_run_downstream <- function(project_folder = ".") {
  .run_dona_script(project_folder, "downstream_results.R")
}

#' Run CellPhoneDB from DONA
#'
#' Runs the included CellPhoneDB script for every condition exported by
#' [dona_run()]. This needs Bash and a Python environment with CellPhoneDB
#' installed (`pip install cellphonedb`). The results folder and database are
#' read from `config.R`, so usually only `venv` needs to be given.
#'
#' @param project_folder Folder created by [dona_copy_pipeline()].
#' @param venv Path to the Python virtual environment folder that has
#'   CellPhoneDB installed (the folder containing `bin/activate`).
#' @param threads Number of CPU threads CellPhoneDB may use.
#' @param env Optional named character vector of extra settings for the
#'   script, such as `RESULTS_FOLDER`, `CPDB_ZIP`, `VENV_ACTIVATE` or `SEED`.
#'   Values given here take priority over `config.R`.
#'
#' @return The shell command exit status, invisibly.
#' @export
dona_run_cellphonedb <- function(project_folder = ".", venv = NULL, threads = 4, env = character()) {
  project_folder <- normalizePath(project_folder, mustWork = TRUE)
  script <- file.path(project_folder, "cellphonedb", "run_cellphonedb.sh")
  if (!file.exists(script)) stop("Could not find: ", script)
  if (.Platform$OS.type == "windows") stop("CellPhoneDB must be run through Bash, WSL or a Linux system.")

  settings <- .read_dona_config(project_folder)
  defaults <- c(PROJECT_FOLDER = project_folder, THREADS = as.character(threads))
  if (!is.null(settings$results_folder)) defaults["RESULTS_FOLDER"] <- file.path(settings$results_folder, "cellphonedb")
  if (!is.null(settings$cellphonedb_database)) {
    database <- settings$cellphonedb_database
    if (!grepl("^(/|~)", database)) database <- file.path(project_folder, database)
    defaults["CPDB_ZIP"] <- path.expand(database)
  }
  if (!is.null(settings$pipeline_seed)) defaults["SEED"] <- as.character(settings$pipeline_seed)
  if (!is.null(venv)) defaults["VENV_ACTIVATE"] <- file.path(path.expand(venv), "bin", "activate")
  env <- c(env, defaults[setdiff(names(defaults), names(env))])

  old <- Sys.getenv(names(env), unset = NA_character_)
  on.exit({
    for (name in names(env)) if (is.na(old[[name]])) Sys.unsetenv(name) else do.call(Sys.setenv, stats::setNames(list(old[[name]]), name))
  }, add = TRUE)
  for (name in names(env)) do.call(Sys.setenv, stats::setNames(list(env[[name]]), name))
  status <- system2("bash", shQuote(script), stdout = "", stderr = "")
  if (!identical(status, 0L)) stop("CellPhoneDB ended with exit status ", status, ".")
  invisible(status)
}

# read the plain settings from a project's config.R without running the pipeline
.read_dona_config <- function(project_folder) {
  config_file <- file.path(project_folder, "config.R")
  if (!file.exists(config_file)) return(list())
  settings <- new.env(parent = baseenv())
  old <- getwd()
  on.exit(setwd(old), add = TRUE)
  setwd(project_folder)
  ok <- tryCatch({
    exprs <- parse(config_file)
    for (e in exprs) {
      if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && !is.call(e[[3]]) ||
          is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && is.call(e[[3]]) && as.character(e[[3]][[1]]) %in% c("c", "file.path")) {
        eval(e, settings)
      }
    }
    TRUE
  }, error = function(err) FALSE)
  if (!ok) return(list())
  as.list(settings)
}

#' Run the whole DONA pipeline
#'
#' Runs [dona_run()], [dona_run_cellphonedb()] and [dona_run_downstream()] one
#' after the other.
#'
#' @inheritParams dona_run_cellphonedb
#' @param skip_cellphonedb Set to `TRUE` to reuse CellPhoneDB results that are
#'   already in the results folder.
#'
#' @return TRUE invisibly after completion.
#' @export
dona_run_all <- function(project_folder = ".", venv = NULL, threads = 4, skip_cellphonedb = FALSE) {
  dona_run(project_folder)
  if (!skip_cellphonedb) {
    if (is.null(venv)) stop("Give venv, the Python environment with CellPhoneDB, or set skip_cellphonedb = TRUE.")
    dona_run_cellphonedb(project_folder, venv = venv, threads = threads)
  }
  dona_run_downstream(project_folder)
}

#' Check which packages the DONA pipeline needs
#'
#' The pipeline scripts use several large packages that are not installed with
#' DONA itself. This function lists which of them are missing and shows how to
#' install them.
#'
#' @param quiet When `FALSE`, prints a short report.
#'
#' @return A data frame with one row per package, invisibly.
#' @export
dona_check_dependencies <- function(quiet = FALSE) {
  packages <- data.frame(
    package = c("dplyr", "tidyr", "ggplot2", "viridis", "patchwork", "Matrix", "Seurat", "SeuratObject",
                "SingleCellExperiment", "SingleCellSignalR", "BulkSignalR", "sparseMatrixStats", "DelayedMatrixStats",
                "CellChat", "liana"),
    source = c(rep("CRAN", 8), rep("Bioconductor", 5), "GitHub: jinworks/CellChat", "GitHub: saezlab/liana"),
    stringsAsFactors = FALSE
  )
  packages$installed <- vapply(packages$package, requireNamespace, logical(1), quietly = TRUE)
  if (!quiet) {
    missing <- packages[!packages$installed, , drop = FALSE]
    if (nrow(missing) == 0) {
      message("All packages used by the DONA pipeline are installed.")
    } else {
      message("Missing packages: ", paste(missing$package, collapse = ", "))
      cran <- missing$package[missing$source == "CRAN"]
      bioc <- missing$package[missing$source == "Bioconductor"]
      github <- sub("^GitHub: ", "", missing$source[grepl("^GitHub", missing$source)])
      if (length(cran)) message('install.packages(c("', paste(cran, collapse = '", "'), '"))')
      if (length(bioc)) message('BiocManager::install(c("', paste(bioc, collapse = '", "'), '"))')
      if (length(github)) message('remotes::install_github(c("', paste(github, collapse = '", "'), '"))')
      message("CellPhoneDB runs in Python and is installed separately (pip install cellphonedb).")
    }
  }
  invisible(packages)
}
