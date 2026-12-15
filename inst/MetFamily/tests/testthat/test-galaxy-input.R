galaxyJob <- function(directory){
  dir.create(file.path(directory, "home"))
  working <- file.path(directory, "working")
  dir.create(working)
  for(name in c("height.dat", "spectra.dat", "annotation.dat", "project.dat"))
    writeLines("test input", file.path(working, name))
  list(
    home = file.path(directory, "home"),
    working = working,
    config = function(inputs){
      jsonlite::write_json(
        list(input_mode = inputs),
        file.path(working, "metfamily-gxit-inputs.json"),
        auto_unbox = TRUE, null = "null"
      )
    }
  )
}

test_that("Galaxy paths are resolved without changing the app directory", {
  source(test_path("../../app_files/server_functionsGalaxyInput.R"), local = TRUE)
  job <- galaxyJob(withr::local_tempdir())
  originalDirectory <- getwd()
  job$config(list(
    mode = "raw", height_file = "height.dat",
    msp_file = file.path(job$working, "spectra.dat"), sirius_file = NULL,
    siriusFileColumnName = "NPC class"
  ))
  files <- readGalaxyInputs(job$home)
  expect_identical(files$ms1, file.path(job$working, "height.dat"))
  expect_identical(files$ms2, file.path(job$working, "spectra.dat"))
  expect_null(files$annotation)
  expect_identical(files$siriusFileColumnName, "NPC class")
  expect_identical(getwd(), originalDirectory)

  for(annotation in list(NULL, "")){
    job$config(list(
      mode = "raw", height_file = "height.dat",
      msp_file = "spectra.dat", sirius_file = annotation
    ))
    expect_null(readGalaxyInputs(job$home)$annotation)
  }
  job$config(list(mode = "raw", height_file = "height.dat", msp_file = "spectra.dat"))
  expect_null(readGalaxyInputs(job$home)$annotation)

  job$config(list(mode = "raw", height_file = "missing.dat", msp_file = "spectra.dat"))
  expect_error(readGalaxyInputs(job$home), "not a readable file: height_file")
  job$config(list(mode = "unknown"))
  expect_error(readGalaxyInputs(job$home), "Unsupported Galaxy input mode")
  expect_error(readGalaxyInputs(""), "not configured")
})

test_that("Galaxy modes and browser uploads share the import task", {
  withr::local_dir(test_path("../.."))
  job <- galaxyJob(withr::local_tempdir())
  withr::local_envvar(c("_GALAXY_JOB_HOME_DIR" = job$home))
  originalDirectory <- getwd()

  shiny::testServer(function(input, output, session){
    records <- new.env()
    records$taskArguments <- NULL
    records$projectPath <- NULL
    records$errors <- character()
    records$buttonsEnabled <- TRUE
    isGalaxyIE <- TRUE
    toolName <- "MetFamily"
    toolVersion <- "test"
    resetWorkspaceFunctions <- suspendOnExitFunctions <- list()
    ExtendedTask <- list(new = function(fun){
      list(
        status = function() "initial",
        invoke = function(...) records$taskArguments <- list(...)
      )
    })
    source("app_files/server_guiTabInput.R", local = TRUE)
    enableLoadButtons <- function() records$buttonsEnabled <- TRUE
    disableLoadButtons <- function() records$buttonsEnabled <- FALSE
    showErrorDialog <- function(msg) records$errors <- c(records$errors, msg)
    loadProjectFile <- function(filePath) records$projectPath <- filePath
  }, {
    session$setInputs(
      fileInputSelection = "Galaxy History",
      projectName = "Galaxy project", projectDescription = "",
      minimumIntensityOfMaximalMS2peak = "2000", minimumNumbersOfFragments = "2",
      minimumAbsoluteMS2peaks = "500", minimumProportionOfMS2peaks = "0.05",
      mzDeviationAbsolute_grouping = "0.01", mzDeviationInPPM_grouping = "10",
      doPrecursorDeisotoping = FALSE, maximumRtDifference = "0.05",
      doMs2PeakGroupDeisotoping = FALSE,
      neutralLossesPrecursorToFragments = TRUE, neutralLossesFragmentsToFragments = FALSE,
      siriusFileColumnName = "ClassyFire superclass"
    )
    job$config(list(
      mode = "raw", height_file = "height.dat", msp_file = "spectra.dat",
      sirius_file = "annotation.dat", siriusFileColumnName = "NPC class"
    ))
    session$setInputs(loadGalaxyData = 1)
    expect_identical(records$taskArguments$fileMs1Path, file.path(job$working, "height.dat"))
    expect_identical(records$taskArguments$fileMs2Path, file.path(job$working, "spectra.dat"))
    expect_identical(records$taskArguments$fileAnnotPath, file.path(job$working, "annotation.dat"))
    expect_identical(records$taskArguments$siriusFileColumnName, "NPC class")
    expect_identical(state_tabInput$fileMs1Name, "height.dat")
    expect_identical(records$taskArguments$parameterSet$projectName, "Galaxy project")
    expect_false(records$buttonsEnabled)

    job$config(list(
      mode = "MSI", mztabm_file = "height.dat", msp_file = "spectra.dat",
      sirius_file = NULL
    ))
    session$setInputs(loadGalaxyData = 2)
    expect_identical(records$taskArguments$fileMs1Path, file.path(job$working, "height.dat"))
    expect_null(records$taskArguments$fileAnnotPath)
    expect_identical(records$taskArguments$siriusFileColumnName, "ClassyFire superclass")

    job$config(list(mode = "project", project_file = "project.dat"))
    session$setInputs(loadGalaxyData = 3)
    expect_identical(records$projectPath, file.path(job$working, "project.dat"))
    expect_true(records$buttonsEnabled)
    expect_identical(getwd(), originalDirectory)

    job$config(list(mode = "raw", height_file = "missing.dat", msp_file = "spectra.dat"))
    session$setInputs(loadGalaxyData = 4)
    expect_match(tail(records$errors, 1), "Unable to load Galaxy inputs:.*height_file")
    expect_match(output$fileInfo, "Unable to load Galaxy inputs:")
    expect_true(records$buttonsEnabled)

    job$config(list(mode = "raw", height_file = "height.dat", msp_file = "spectra.dat"))
    session$setInputs(minimumNumbersOfFragments = "", loadGalaxyData = 5)
    expect_true(records$buttonsEnabled)
    expect_match(output$fileInfo, "invalid parameter values")
    expect_match(output$fileInfo, "Load Galaxy data")

    session$setInputs(
      minimumNumbersOfFragments = "2", fileInputSelection = "Import data",
      ms1DataFile = list(datapath = "browser-ms1", name = "height.txt"),
      ms2DataFile = list(datapath = "browser-ms2", name = "spectra.msp"),
      annotationFile = list(datapath = "browser-annotation", name = "annotation.tsv")
    )
    importData(TRUE)
    expect_identical(records$taskArguments$fileMs1Path, "browser-ms1")
    expect_identical(records$taskArguments$fileMs2Path, "browser-ms2")
    expect_identical(records$taskArguments$fileAnnotPath, "browser-annotation")
    importData(FALSE)
    expect_null(records$taskArguments$fileMs1Path)
    expect_identical(records$taskArguments$fileMs2Path, "browser-ms2")
  })
})
library(shiny)

