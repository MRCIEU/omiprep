# Regression: read_olink() failed on Olink Explore HT parquet exports with
# "duplicate 'row.names' are not allowed". The HT long format carries many
# sample x assay columns (Count, ExtNPX, ...), so the old fixed drop-list left
# several rows per OlinkID in the feature table. HT files also repeat control
# SampleIDs on every plate and use control types the old filter ignored
# (NEGATIVE_CONTROL, PLATE_CONTROL).
#
# The fixture mimics that layout with no real data and no randomness, and
# OlinkAnalyze::read_NPX() is mocked to return it.

make_ht_fixture <- function() {
  wells <- data.frame(
    SampleID   = c("S1", "S2", "S3", "S4", "SC1", "NC1", "PC1", "SC1", "NC1", "PC1"),
    SampleType = c(rep("SAMPLE", 4), "SAMPLE_CONTROL", "NEGATIVE_CONTROL", "PLATE_CONTROL",
                   "SAMPLE_CONTROL", "NEGATIVE_CONTROL", "PLATE_CONTROL"),
    PlateID    = c("Plate1", "Plate1", "Plate2", "Plate2", "Plate1", "Plate1", "Plate1",
                   "Plate2", "Plate2", "Plate2"),
    WellID     = paste0("A", 1:10),
    OSICategory = c("1", "2", "1", "3", rep("0", 6)),
    stringsAsFactors = FALSE
  )
  assays <- data.frame(
    OlinkID   = c("OID01", "OID02", "OID03", "OID04", "OID99"),
    UniProt   = c("P1", "P2", "P3", "P4", "NA"),          # literal "NA" string, as read_NPX returns
    Assay     = c("A1", "A2", "A3", "A4", "ExtCtrl"),
    AssayType = c("assay", "assay", "assay", "assay", "ext_ctrl"),
    Block     = c("1", "1", "2", "2", "1"),
    AssayQC   = c("PASS", "PASS", "PASS", "WARN", "PASS"),
    stringsAsFactors = FALSE
  )
  df <- merge(wells, assays, by = NULL)
  df <- df[order(df$WellID, df$OlinkID), ]
  n  <- nrow(df)

  df$Panel           <- "Explore_HT"
  df$SoftwareVersion <- "1.0"
  df$NPX             <- seq_len(n) / 10
  df$ExtNPX          <- seq_len(n) / 10 + 100
  df$Count           <- seq_len(n) * 7L
  df$IntraCV         <- as.numeric(factor(paste(df$OlinkID, df$PlateID)))  # assay x plate
  # SampleQC: literal "NA" on OID01 (no call), FAIL for S2 in block 2, else PASS
  df$SampleQC <- ifelse(df$OlinkID == "OID01", "NA",
                        ifelse(df$SampleID == "S2" & df$Block == "2", "FAIL", "PASS"))
  rownames(df) <- NULL
  tibble::as_tibble(df)
}

read_ht <- function(df, ...) {
  testthat::local_mocked_bindings(read_NPX = function(...) df, .package = "OlinkAnalyze")
  suppressMessages(read_olink("fake_explore_ht.parquet", ...))
}

test_that("Explore HT layout reads without error and pivots samples cleanly", {
  skip_if_not_installed("OlinkAnalyze")
  r <- expect_no_warning(read_ht(make_ht_fixture()))

  expect_identical(sort(rownames(r$data)), c("S1", "S2", "S3", "S4"))
  # internal control assay (ext_ctrl) removed by default
  expect_identical(sort(colnames(r$data)), c("OID01", "OID02", "OID03", "OID04"))
  expect_equal(r$data["S1", "OID01"], make_ht_fixture()$NPX[1])
})

test_that("feature table has one row per assay with assay-level columns", {
  skip_if_not_installed("OlinkAnalyze")
  r <- read_ht(make_ht_fixture())

  expect_identical(nrow(r$features), ncol(r$data))
  expect_false(anyDuplicated(r$features$feature_id) > 0)
  expect_true(all(c("UniProt", "Assay", "Block", "AssayQC", "Panel") %in% names(r$features)))
  expect_identical(r$features["OID04", "AssayQC"], "WARN")
  expect_identical(r$features["OID04", "AssayQC_n_warn"], 4L)
  expect_identical(r$features["OID01", "AssayQC_n_fail"], 0L)
  # sample x assay columns and sample-level columns stay out of features
  expect_false(any(c("Count", "ExtNPX", "NPX", "IntraCV", "WellID", "SampleQC") %in% names(r$features)))
})

test_that("sample table has sample-level columns and a SampleQC summary", {
  skip_if_not_installed("OlinkAnalyze")
  r <- read_ht(make_ht_fixture())

  expect_identical(nrow(r$samples), nrow(r$data))
  expect_true(all(c("WellID", "PlateID", "OSICategory", "Panel", "SoftwareVersion") %in% names(r$samples)))
  expect_false("SampleQC" %in% names(r$samples))
  # S2 failed block 2 (OID03, OID04); the literal "NA" on OID01 is not counted
  expect_identical(r$samples["S2", "SampleQC_n_fail"], 2L)
  expect_identical(r$samples["S1", "SampleQC_n_fail"], 0L)
  expect_true(r$samples["S2", "SampleQC_any_fail"])
  expect_identical(sum(r$samples$SampleQC_n_warn), 0L)
})

test_that("true sample x assay columns are returned as measurement_metadata", {
  skip_if_not_installed("OlinkAnalyze")
  r <- read_ht(make_ht_fixture())

  mm <- r$measurement_metadata
  expect_s3_class(mm, "data.frame")
  expect_true(all(c("sample_id", "feature_id", "Count", "ExtNPX", "IntraCV") %in% names(mm)))
  expect_false("NPX" %in% names(mm))           # already in $data
  expect_identical(nrow(mm), length(r$data))   # one row per matrix cell
})

test_that("controls repeated across plates get unique, plate-tagged ids", {
  skip_if_not_installed("OlinkAnalyze")
  r <- read_ht(make_ht_fixture())

  expect_identical(nrow(r$controls), 6L)
  expect_false(anyDuplicated(rownames(r$controls)) > 0)
  expect_true(all(c("SC1_plate1", "NC1_plate2", "PC1_plate1") %in% rownames(r$controls)))
  expect_length(intersect(rownames(r$data), rownames(r$controls)), 0)
  cm <- r$control_metadata
  expect_identical(cm["NC1_plate2", "original_sample_id"], "NC1")
  expect_identical(cm["NC1_plate2", "SampleType"], "NEGATIVE_CONTROL")
})

test_that("literal 'NA' strings become real NA", {
  skip_if_not_installed("OlinkAnalyze")
  r <- read_ht(make_ht_fixture(), keep_internal_controls = TRUE)
  expect_true("OID99" %in% colnames(r$data))
  expect_true(is.na(r$features["OID99", "UniProt"]))
})

test_that("value_col selects the matrix values", {
  skip_if_not_installed("OlinkAnalyze")
  df <- make_ht_fixture()
  r  <- read_ht(df, value_col = "ExtNPX")
  expect_equal(r$data["S1", "OID01"], df$ExtNPX[1])
  expect_error(read_ht(df, value_col = "not_a_column"), "value_col")
})

test_that("a real sample measured twice for one assay is an error, not a count", {
  skip_if_not_installed("OlinkAnalyze")
  df <- make_ht_fixture()
  df$SampleID[df$SampleID == "S3"] <- "S1"   # S1 now on both plates
  expect_error(read_ht(df), "S1")
})

test_that("Explore HT result builds an Omiprep object", {
  skip_if_not_installed("OlinkAnalyze")
  r <- read_ht(make_ht_fixture())
  o <- Omiprep(r$data, r$samples, r$features)
  expect_s3_class(o, "omiprep::Omiprep")
  expect_identical(dim(o@data)[1:2], dim(r$data))
})

test_that("read_olink accepts an already-read Olink data frame", {
  skip_if_not_installed("OlinkAnalyze")
  df <- make_ht_fixture()
  from_df   <- suppressMessages(read_olink(df))
  from_file <- read_ht(df)
  expect_identical(from_df$data, from_file$data)
  expect_identical(from_df$features, from_file$features)

  # e.g. after setting below-LOD values to NA in the long table
  masked <- df
  masked$NPX[masked$SampleID == "S1" & masked$OlinkID == "OID02"] <- NA
  expect_true(is.na(suppressMessages(read_olink(masked))$data["S1", "OID02"]))
})

test_that("read_olink rejects input that is neither a path nor a data frame", {
  expect_error(read_olink(list(a = 1)), "filepath")
  expect_error(read_olink(c("a.txt", "b.txt")), "filepath")
})
