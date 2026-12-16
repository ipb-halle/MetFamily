#' Convert mzTab-M file to QFeatures object
#'
#' Reads an mzTab-M file with the Bioconductor package RmzTabM and converts
#' it to a QFeatures object with the same structure as the output of
#' [readMSDial()].
#'
#' @param file character(1) Path to the mzTab-M file.
#'
#' @return QFeatures object with one set based on SML, `exampleAssay`, holding an assay
#'   `counts` (features x samples), like [readMSDial()]:
#'   \itemize{
#'     \item Column names are the MS run file names without extension.
#'     \item `colData`: `Class`, `Type`, `Injection order` (not available in
#'       mzTab-M, so `NA`).
#'     \item `rowData`: `Alignment ID`, `Average Rt(min)`, `Average Mz`,
#'       `Metabolite name`, `Adduct ion name`, `Fill %`, `MS/MS included`,
#'       `INCHIKEY`, `SMILES`, `LINK`, `Dot product`, `Reverse dot product`,
#'       `Fragment presence %`, `Spectrum reference file name`.
#'   }
#'   The complete MTD section and the sample metadata created by RmzTabM are
#'   kept in `S4Vectors::metadata(qf)$mzTabM`.
#'
#' @details
#' Requires the optional package `RmzTabM` (Bioconductor >= 3.24, R >= 4.5. Use 
#' `BiocManager::install("RmzTabM")` to install it).
#' 
#' The SML table is used as main data source. The output is tailored to match 
#' [readMSDial()].
#'
#' `Class` (used for PCA/HCA grouping) is the label of the first study variable
#' that groups the assays. Without study variables, `Class` is "Unknown".
#'
#' @seealso [readMSDial()]
#'
#' @examples
#' \dontrun{
#' qf <- readMzTabM2qf("path/to/file.mzTab")
#' SummarizedExperiment::colData(qf)
#' }
#'
#' @export
readMzTabM2qf <- function(file) {
  
  if (!requireNamespace("RmzTabM", quietly = TRUE)) {
    stop("Reading mzTab-M files requires the 'RmzTabM' package ",
    "(Bioconductor >= 3.24, R >= 4.5). Install it with ",
    "BiocManager::install(\"RmzTabM\").", call. = FALSE)
  }
  
  mztab0 <- RmzTabM::readMzTabM(normalizePath(file), validate = F)
  
  # reformat SML table to match MetFamily format
  feat_tab0 <- RmzTabM::sml(mztab0)
  
  ids <- feat_tab0[,"SML_ID"] %>% trimws()
  
  
  ## colData
  mz_se <- RmzTabM::makeSummarizedExperimentFromMzTabM(mztab0)
  col_data0 <- SummarizedExperiment::colData(mz_se)
  
  # RmzTabM sorts assays by their id as string ("assay[1]", "assay[10]", ...),
  # which depends on the locale. Order numerically by assay index instead.
  assay_idx <- function(x) as.integer(gsub("\\D", "", x))
  col_data0 <- col_data0[order(assay_idx(col_data0$id)), ]
  
  # Only consider first sample class
  # retrieve sample class name from metadata
  metadat <- RmzTabM::mtd(mztab0)

  samp_class <- if ("study_variable_group[1]" %in% metadat[,1]) {
    samp_class_name <- metadat[metadat[,1] == "study_variable_group[1]",2] %>% 
      stringr::str_split(",") %>% 
      unlist %>% .[3] %>% 
      make.names
    as.character(col_data0[[samp_class_name]])
  } else {
    rep("Unknown", nrow(col_data0))
  }
  
  
  col_data <- data.frame(
    Class = samp_class,
    "File type" = "Sample",
    "Injection order" = NA,
    "Batch ID" = NA,
    row.names = col_data0$sample
  )
  
  
  ## rowData
  assay_colnames <- colnames(feat_tab0) %>% 
    .[stringr::str_starts(., "abundance_assay\\[")]

  row_data0 <- feat_tab0[, -which(colnames(feat_tab0) %in% assay_colnames)] %>% 
    as.data.frame()
  
  rd <- row_data0
  
  if_present <- function(col) {
    if (col %in% names(rd)) {
      rd[[col]]
    } else {
      NA
    }
  }
  
  # mimic MS-Dial column names
  row_data <- data.frame(
    "Alignment ID" = as.numeric(rd$SML_ID),
    "Average Rt(min)" = as.numeric(rd$opt_global_retention_time)/60, # given in seconds in example files
    "Average Mz" = as.numeric(rd$opt_global_mass_to_charge),
    "Metabolite name" = rd$opt_global_metabolite_identification, #chemical_name
    "Adduct ion name" = rd$adduct_ions,
    "Fill %" = NA,
    "MS/MS included" = NA,
    "INCHI" = if_present("inchi"),
    "INCHIKEY" = if_present("inchikey"),
    "SMILES" = if_present("smiles"),
    "LINK" = "No record",
    "Dot product" = NA,
    "Reverse dot product" = NA,
    "Fragment presence %" = "-1",
    "Spectrum reference file name" = NA,
    row.names = ids,
    check.names = FALSE
  )
  
  
  ## intensity matrix
  # select abundance columns by assay index, in the same order as col_data
  counts <- feat_tab0[, paste0("abundance_assay[", assay_idx(col_data0$id), "]")]
  
  # null becomes NA and then replaced with 0
  counts[counts == "null"] <- NA
  class(counts) <- "numeric"
  counts[is.na(counts)] <- 0
  
  rownames(counts) <- ids
  colnames(counts) <- rownames(col_data)
  
  sumExp <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = counts),
    rowData = row_data,
    colData = col_data
  )
  
  # Create QFeatures object
  qf <- QFeatures::QFeatures(
    list(exampleAssay = sumExp), 
    colData = SummarizedExperiment::colData(sumExp)
  )
  qf
}
