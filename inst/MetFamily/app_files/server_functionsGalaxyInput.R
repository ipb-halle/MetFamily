readGalaxyInputs <- function(jobHome = Sys.getenv("_GALAXY_JOB_HOME_DIR")){
  if(!nzchar(jobHome))
    stop("The Galaxy job directory is not configured.")

  workingDirectory <- normalizePath(file.path(jobHome, "../working"), mustWork = TRUE)
  config <- jsonlite::fromJSON(file.path(workingDirectory, "metfamily-gxit-inputs.json"))$input_mode
  if(!is.character(config$mode) || length(config$mode) != 1L ||
     is.na(config$mode) || !config$mode %in% c("raw", "MSI", "project"))
    stop("Unsupported Galaxy input mode.")

  resolveFile <- function(name, optional = FALSE){
    path <- config[[name]]
    if(is.null(path) || identical(path, "")){
      if(optional)
        return(NULL)
      stop(paste("Missing Galaxy input:", name))
    }
    if(!is.character(path) || length(path) != 1L || is.na(path))
      stop(paste("Invalid Galaxy input path:", name))
    if(!startsWith(path, "/"))
      path <- file.path(workingDirectory, path)
    if(!file.exists(path) || dir.exists(path) || file.access(path, 4) != 0)
      stop(paste("Galaxy input is not a readable file:", name, path))
    normalizePath(path, mustWork = TRUE)
  }
  if(config$mode == "project")
    return(list(mode = config$mode, project = resolveFile("project_file")))

  list(
    mode = config$mode,
    ms1 = resolveFile(if(config$mode == "raw") "height_file" else "mztabm_file"),
    ms2 = resolveFile("msp_file"),
    annotation = resolveFile("sirius_file", optional = TRUE),
    siriusFileColumnName = config$siriusFileColumnName
  )
}

