test_that("config settings are read without running the pipeline", {
  project <- dona_copy_pipeline(tempfile("dona-"))
  cfg <- file.path(project, "config.R")
  x <- readLines(cfg)
  x <- sub("^results_folder <- .*", 'results_folder <- "/tmp/dona-results"', x)
  writeLines(x, cfg)
  settings <- DONA:::.read_dona_config(project)
  expect_equal(settings$results_folder, "/tmp/dona-results")
  expect_equal(settings$cellphonedb_database, "resources/cellphonedb.zip")
  expect_equal(settings$pvalue_cutoff, 0.05)
})

test_that("CellPhoneDB is run from a script file with settings from config.R", {
  skip_on_os("windows")
  skip_if(Sys.which("bash") == "")
  project <- dona_copy_pipeline(tempfile("dona-"))
  results <- tempfile("results-")
  input <- file.path(results, "cellphonedb", "single_condition", "input")
  dir.create(input, recursive = TRUE)
  cfg <- file.path(project, "config.R")
  x <- readLines(cfg)
  x <- sub("^results_folder <- .*", paste0('results_folder <- "', results, '"'), x)
  writeLines(x, cfg)

  # a fake Python environment that records how it was called
  venv <- tempfile("venv-")
  dir.create(file.path(venv, "bin"), recursive = TRUE)
  log_file <- file.path(venv, "calls.txt")
  writeLines(c(paste0('python() { echo "$@" >> "', log_file, '"; }')), file.path(venv, "bin", "activate"))

  dona_run_cellphonedb(project, venv = venv, threads = 2)
  call <- strsplit(readLines(log_file), " ")[[1]]
  expect_match(call[1], "run_cellphonedb.py$")
  expect_true(file.exists(call[1]))
  expect_match(call[2], "resources/cellphonedb.zip$")
  expect_equal(normalizePath(call[3]), normalizePath(input))
  expect_equal(call[5:6], c("2", "123"))
  expect_true(dir.exists(file.path(results, "cellphonedb", "single_condition", "output")))
})

test_that("a missing Python environment gives a clear error", {
  skip_on_os("windows")
  skip_if(Sys.which("bash") == "")
  project <- dona_copy_pipeline(tempfile("dona-"))
  expect_error(dona_run_cellphonedb(project, venv = tempfile("nothing-")), "exit status")
})
