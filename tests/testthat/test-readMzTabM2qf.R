skip_if_not_installed("RmzTabM")

# fixtures: first 10 SML rows of MTBLS3109 (53 assays); the "no_group" variant
# has no study_variable_group in MTD
fx_small <- test_path("fixtures", "mztabm_small.mztab")
fx_nogroup <- test_path("fixtures", "mztabm_no_group.mztab")

qf <- readMzTabM2qf(fx_small)
se <- qf[[1]]

test_that("returns a QFeatures object with one set holding a counts assay", {
  expect_s4_class(qf, "QFeatures")
  expect_equal(names(qf), "exampleAssay")
  expect_equal(names(SummarizedExperiment::assays(se)), "counts")
})

test_that("dimensions are features x samples", {
  expect_equal(dim(se), c(10L, 53L))
  expect_equal(rownames(se), as.character(1:10))
  expect_equal(nrow(SummarizedExperiment::colData(qf)), 53L)
})

test_that("column names are sample names in assay order", {
  expect_equal(colnames(se)[1:3],
               c("BAL037_C_10-min_A", "BAL037_C_10-min_B", "BAL037_C_10-min_C"))
  expect_equal(colnames(se), rownames(SummarizedExperiment::colData(se)))
})

test_that("sample order does not depend on the collation locale", {
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old))
  Sys.setlocale("LC_COLLATE", "C")
  qf_c <- readMzTabM2qf(fx_small)
  expect_equal(colnames(qf_c[[1]]), colnames(se))
  expect_equal(SummarizedExperiment::assay(qf_c[[1]]),
               SummarizedExperiment::assay(se))
  expect_equal(qf_c$Class, qf$Class)
})

test_that("counts are numeric, without NA, and values match the file", {
  m <- SummarizedExperiment::assay(se)
  expect_true(is.numeric(m))
  expect_false(anyNA(m))
  expect_equal(unname(m[1, 1:3]), c(1142, 1698, 1236))
  expect_equal(unname(m[2, 1:3]), c(3299, 3366, 4159))
  expect_equal(sum(m), 2432864)
  # "null" abundances are replaced by 0
  expect_equal(sum(m == 0), 98)
})

test_that("colData uses the first study variable group as Class", {
  cd <- SummarizedExperiment::colData(se)
  expect_true(all(c("Class", "Injection.order") %in% colnames(cd)))
  expect_equal(as.vector(table(cd$Class)[c("130", "1330")]), c(27L, 26L))
  expect_true(all(is.na(cd$Injection.order)))
})

test_that("Class is 'Unknown' without study variable groups", {
  qf2 <- readMzTabM2qf(fx_nogroup)
  expect_equal(unique(qf2$Class), "Unknown")
  expect_length(qf2$Class, 53L)
  expect_equal(dim(qf2[[1]]), c(10L, 53L))
})

test_that("rowData has MS-Dial style columns", {
  rd <- SummarizedExperiment::rowData(se)
  expect_equal(
    colnames(rd),
    c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name",
      "Adduct ion name", "Fill %", "MS/MS included", "INCHI", "INCHIKEY",
      "SMILES", "LINK", "Dot product", "Reverse dot product",
      "Fragment presence %", "Spectrum reference file name"))
  expect_equal(rd[["Alignment ID"]], 1:10)
  expect_true(is.numeric(rd[["Average Mz"]]))
  expect_true(is.numeric(rd[["Average Rt(min)"]]))
  expect_equal(rd[["Average Mz"]][1:2], c(71.01187, 77.03782), tolerance = 1e-6)
  # retention time converted from seconds to minutes
  expect_equal(rd[["Average Rt(min)"]][1], 4.829513, tolerance = 1e-6)
  expect_true(all(rd[["LINK"]] == "No record"))
})

test_that("accepts paths that need normalization", {
  qf3 <- readMzTabM2qf(file.path(dirname(fx_small), "..", "fixtures",
                                 basename(fx_small)))
  expect_equal(dim(qf3[[1]]), dim(se))
})

test_that("errors for a missing file", {
  suppressWarnings(
    expect_error(readMzTabM2qf(test_path("fixtures", "does_not_exist.mztab")))
  )
})
