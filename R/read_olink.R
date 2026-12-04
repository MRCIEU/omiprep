
#' @title Read and Process Olink NPX Data File
#' @description
#'  This function reads and processes an Olink NPX file in long format. It supports `.csv`, `.xls`, `.xlsx`, `.txt`, `.zip`, and `.parquet` formats, using Olink's own OlinkAnalyze::read_NPX() function, and returns a omiprep object or a list of matrices and metadata frames for further analysis.
#'
#' @param filepath A string specifying the path to the Olink NPX file, or a data frame of Olink long-format data already in memory (e.g. from `OlinkAnalyze::read_NPX()`, `OlinkAnalyze::clean_npx()` or `OlinkAnalyze::olink_lod()`), which is then processed in the same way.
#' @param return_Omiprep logical, if TRUE return a Omiprep object, if FALSE (default) return a list.
#' @param value_col character, the column holding the values for the data matrix. Default `"NPX"`, Olink's final value, which is what most analyses should use. Explore exports also carry the intermediate steps: `"ExtNPX"` (extension-control normalized, not plate adjusted) and `"PCNormalizedNPX"` (plate-control normalized). The `Normalization` column (placed in `features`) records how `NPX` was derived: for `"Plate control"`, `NPX` equals `PCNormalizedNPX`; for `"Intensity"`, `NPX` has additionally been intensity normalized across plates, so it should not be batch-normalized by plate again (e.g. with \code{\link{batch_normalise}}). Assays with `Normalization == "EXCLUDED"` failed Olink's assay QC.
#' @param keep_internal_controls logical, if FALSE (default) and the file has an `AssayType` column, only `AssayType == "assay"` rows are kept, dropping Olink's internal control assays (incubation, extension, amplification controls).
#' @param verbose logical, if TRUE (default) report where each Olink column was placed.
#'
#' @returns Omiprep object or a named list with the following elements:
#' \describe{
#'   \item{data}{A matrix of `value_col` values with `SampleID` as rows and `OlinkID` as columns, containing only sample data.}
#'   \item{samples}{A `data.frame` of sample metadata, one row per sample (see Details).}
#'   \item{features}{A `data.frame` of assay metadata, one row per assay (see Details).}
#'   \item{controls}{A matrix of values for control samples (all non-`"SAMPLE"` sample types).}
#'   \item{control_metadata}{A `data.frame` containing metadata for control samples.}
#'   \item{measurement_metadata}{A long `data.frame` (`sample_id`, `feature_id`, ...) of the columns that vary by sample x assay and so cannot be stored in the sample or feature tables, e.g. `Count` or `ExtNPX` in Explore exports.}
#' }
#'
#' @details
#' The function checks whether the input data is in long format by verifying the presence of duplicate `SampleID` values. It accommodates two variants of Olink files:
#' \itemize{
#'   \item Files with a `Sample_Type`/`SampleType` column: `"SAMPLE"` rows are samples and every other type (`"SAMPLE_CONTROL"`, `"NEGATIVE_CONTROL"`, `"PLATE_CONTROL"`, ...) is a control.
#'   \item Files that use the `SampleID` column to label control samples (e.g., entries containing `"CONTROL"`).
#' }
#'
#' Columns are placed by how they vary across the real samples: columns constant within each assay go to `features`, columns constant within each sample go to `samples`, columns constant across the whole run go to both, and the remainder (true sample x assay values) go to `measurement_metadata`.
#'
#' Olink QC flags get fixed treatment. `QC_Warning` (older exports) is summarised per sample into `qc_n_warnings` and `qc_any_warning`. `SampleQC` is summarised per sample into `SampleQC_n_warn`, `SampleQC_n_fail` and `SampleQC_any_fail`. `AssayQC` is summarised per assay into `AssayQC_n_warn` and `AssayQC_n_fail` (and kept as-is in `features` when constant within assay). `NA` flags are not counted. The literal string `"NA"` that `read_NPX()` returns is converted to a real `NA`.
#'
#' Control samples whose `SampleID` repeats across plates (common in Explore exports) are given unique ids of the form `<SampleID>_plate<k>`; the original id is kept in `control_metadata$original_sample_id`. A real sample measured more than once for the same assay is an error.
#'
#' If neither file variant is detected, the function stops with an error indicating that the data is likely not from Olink.
#'
#' @examples
#' \dontrun{
#'   filepath <- system.file("extdata", "olink_v1_example.txt", package = "omiprep")
#'   olink_data <- read_olink(filepath)
#' }
#' @importFrom OlinkAnalyze read_NPX
#' @export

read_olink <- function(filepath, return_Omiprep = FALSE, value_col = "NPX",
                       keep_internal_controls = FALSE, verbose = TRUE) {

  # read data (a file path, or Olink long data already in memory) ====
  if (is.data.frame(filepath)) {
    df <- as.data.frame(filepath, stringsAsFactors = FALSE)
  } else {
    if (!is.character(filepath) || length(filepath) != 1L) {
      stop("`filepath` must be a single file path or a data frame of Olink long-format data.", call. = FALSE)
    }
    if (!grepl("(?i)\\.(csv|xls|xlsx|zip|txt|parquet)$", filepath)) {
      stop(paste0("Expected a commercial Olink file with extension .csv, .xls, .xlsx, .txt, .zip, or .parquet"), call. = FALSE)
    }
    df <- as.data.frame(OlinkAnalyze::read_NPX(filepath), stringsAsFactors = FALSE)
  }
  if (!"SampleID" %in% colnames(df)) {
    stop("Column 'SampleID' not found in the dataset. Either your data is not Olink or you have renamed your sample column for some reason. Suggest you use an alternative approach to reading in your data (see Vignette XXX).", call. = FALSE)
  }
  if (!is.character(value_col) || length(value_col) != 1L || !value_col %in% colnames(df)) {
    stop(sprintf("`value_col` ('%s') is not a column of the Olink file.", paste(value_col, collapse = ", ")), call. = FALSE)
  }

  # checks 2 ====
  if (!any(duplicated(df$SampleID))) {
    stop("The dataset does not appear to be in long format - no duplicate SampleID values found. Suggest you use an alternative approach to reading in your data (see Vignette XXX).", call. = FALSE)
  }

  # tidy ====
  df <- olink_na_strings(df)
  if (!keep_internal_controls && "AssayType" %in% colnames(df)) {
    df <- df[!is.na(df$AssayType) & df$AssayType == "assay", , drop = FALSE]
  }

  # split samples / controls ====
  is_sample   <- olink_is_sample(df)
  df_samples  <- df[is_sample, , drop = FALSE]
  df_controls <- olink_unique_control_ids(df[!is_sample, , drop = FALSE], df$PlateID)

  # data matrices ====
  data     <- olink_pivot(df_samples, value_col, error = TRUE)
  controls <- olink_pivot(df_controls, value_col, error = FALSE)

  # metadata ====
  meta <- olink_build_metadata(df_samples, df_controls, value_col, verbose)

  # return ====
  if (return_Omiprep) {
    return(Omiprep(data = data, samples = meta$samples, features = meta$features))
  }
  list(data                 = data,
       samples              = meta$samples,
       features             = meta$features,
       controls             = controls,
       control_metadata     = meta$control_metadata,
       measurement_metadata = meta$measurement_metadata)
}


# ---- internal helpers ------------------------------------------------------

# QC flag columns summarised rather than placed by variability
olink_sample_qc_cols <- c("QC_Warning", "SampleQC")
olink_assay_qc_cols  <- c("AssayQC")


#' Convert literal "NA" strings to NA in character columns
#' @noRd
olink_na_strings <- function(df) {
  for (cc in names(df)) {
    if (is.character(df[[cc]])) df[[cc]][df[[cc]] %in% "NA"] <- NA_character_
  }
  df
}


#' Logical vector: TRUE for real-sample rows, FALSE for controls / empty wells
#' @noRd
olink_is_sample <- function(df) {
  empty_well      <- grepl("empty well", df$SampleID, ignore.case = TRUE)
  sample_type_col <- intersect(c("Sample_Type", "SampleType"), colnames(df))

  if (length(sample_type_col) > 0) {
    st <- df[[sample_type_col[1]]]
    return(!is.na(st) & st == "SAMPLE" & !empty_well)
  }
  if (any(grepl("CONTROL", df$SampleID, ignore.case = TRUE))) {
    return(!grepl("CONTROL", df$SampleID, ignore.case = TRUE) & !empty_well)
  }
  stop("The dataset does not contain a 'Sample_Type' or 'SampleType' column or any 'CONTROL' entries in 'SampleID'. It is likely not an Olink file. Suggest you use an alternative approach to reading in your data (see Vignette XXX)", call. = FALSE)
}


#' Give controls that repeat across plates unique, plate-tagged ids
#'
#' @param df control rows.
#' @param all_plates PlateID vector of the full file, so plate numbering is
#'   stable whether or not a plate has controls.
#' @noRd
olink_unique_control_ids <- function(df, all_plates) {
  df$original_sample_id <- df$SampleID
  if (nrow(df) == 0 || !anyDuplicated(df[, c("SampleID", "OlinkID")])) return(df)
  if (!"PlateID" %in% names(df)) return(df)

  plates      <- sort(unique(all_plates))
  df$SampleID <- paste0(df$SampleID, "_plate", match(df$PlateID, plates))
  df
}


#' Pivot long Olink rows to a SampleID x OlinkID numeric matrix
#'
#' Duplicated SampleID x OlinkID pairs are never aggregated: for samples
#' (`error = TRUE`) they stop with the offending ids; for controls they warn
#' and return an empty matrix.
#' @noRd
olink_pivot <- function(df, value_col, error = TRUE) {
  dup <- duplicated(df[, c("SampleID", "OlinkID")])
  if (any(dup)) {
    ids <- unique(df$SampleID[dup])
    msg <- sprintf("%i %s measured more than once for the same assay, e.g. %s.",
                   length(ids), if (error) "sample id(s) are" else "control id(s) are",
                   paste(utils::head(ids, 5), collapse = ", "))
    if (error) stop(msg, " Resolve duplicates before reading.", call. = FALSE)
    warning(msg, " Controls were not returned.", call. = FALSE)
    df <- df[0, , drop = FALSE]
  }

  values <- df[[value_col]]
  if (!is.numeric(values)) values <- suppressWarnings(as.numeric(values))

  sids <- unique(as.character(df$SampleID))
  fids <- unique(as.character(df$OlinkID))
  m    <- matrix(NA_real_, nrow = length(sids), ncol = length(fids), dimnames = list(sids, fids))
  m[cbind(match(df$SampleID, sids), match(df$OlinkID, fids))] <- values
  m
}


#' TRUE if `x` takes a single value within every level of `by`
#' @noRd
olink_constant_within <- function(x, by) {
  # integer-code both vectors (match() treats NA as a value) and pair them
  g    <- match(by, unique(by))
  v    <- match(x, unique(x))
  keep <- !duplicated(g * (max(v, 0L) + 1) + v)
  !anyDuplicated(g[keep])
}


#' Place non-QC columns by how they vary across samples and assays
#' @returns list of character vectors: feature, sample, constant, sample_x_assay
#' @noRd
olink_classify_columns <- function(df, value_col) {
  skip <- c("SampleID", "OlinkID", "original_sample_id", value_col,
            olink_sample_qc_cols, olink_assay_qc_cols)
  cols <- setdiff(names(df), skip)

  by_feature <- vapply(cols, function(cc) olink_constant_within(df[[cc]], df$OlinkID),  logical(1))
  by_sample  <- vapply(cols, function(cc) olink_constant_within(df[[cc]], df$SampleID), logical(1))

  # AssayQC is also kept as-is when it is a clean assay-level column
  aqc <- intersect(olink_assay_qc_cols, names(df))
  aqc <- aqc[vapply(aqc, function(cc) olink_constant_within(df[[cc]], df$OlinkID), logical(1))]

  list(constant       = cols[by_feature & by_sample],
       feature        = c(cols[by_feature & !by_sample], aqc),
       sample         = cols[!by_feature & by_sample],
       sample_x_assay = cols[!by_feature & !by_sample])
}


#' One row per id, keeping only `cols` that are constant within id
#' @noRd
olink_collapse <- function(df, id_col, out_id, cols) {
  ids  <- as.character(df[[id_col]])
  keep <- !duplicated(ids)
  out  <- data.frame(id = ids[keep], stringsAsFactors = FALSE)
  names(out) <- out_id
  for (cc in cols) {
    if (olink_constant_within(df[[cc]], ids)) out[[cc]] <- df[[cc]][keep]
  }
  out
}


#' Count WARN / FAIL flags of a QC column per id (NA flags not counted)
#' @noRd
olink_qc_counts <- function(flags, ids, uid, prefix) {
  f      <- toupper(trimws(as.character(flags)))
  ids    <- factor(ids, levels = uid)
  n_warn <- as.integer(tapply(!is.na(f) & startsWith(f, "WARN"), ids, sum))
  n_fail <- as.integer(tapply(!is.na(f) & startsWith(f, "FAIL"), ids, sum))
  out    <- data.frame(n_warn, n_fail, n_fail > 0L)
  names(out) <- paste0(prefix, c("_n_warn", "_n_fail", "_any_fail"))
  out
}


#' Add per-sample QC flag summaries to a sample table
#' @noRd
olink_add_sample_qc <- function(meta, df) {
  if (nrow(df) == 0) return(meta)
  uid <- meta$sample_id
  if ("QC_Warning" %in% names(df)) {
    f <- df$QC_Warning
    is_warn <- !is.na(f) & toupper(trimws(as.character(f))) != "PASS"
    meta$qc_n_warnings  <- as.integer(tapply(is_warn, factor(df$SampleID, levels = uid), sum))
    meta$qc_any_warning <- meta$qc_n_warnings > 0L
  }
  if ("SampleQC" %in% names(df)) {
    meta <- cbind(meta, olink_qc_counts(df$SampleQC, df$SampleID, uid, "SampleQC"))
  }
  meta
}


#' Build sample, feature, control and measurement metadata tables
#' @noRd
olink_build_metadata <- function(df_samples, df_controls, value_col, verbose) {
  bins <- olink_classify_columns(df_samples, value_col)
  if (verbose) olink_report_bins(bins)

  samples  <- olink_collapse(df_samples, "SampleID", "sample_id", c(bins$sample, bins$constant))
  samples  <- olink_add_sample_qc(samples, df_samples)

  features <- olink_collapse(df_samples, "OlinkID", "feature_id", c(bins$feature, bins$constant))
  if ("AssayQC" %in% names(df_samples)) {
    aqc      <- olink_qc_counts(df_samples$AssayQC, df_samples$OlinkID, features$feature_id, "AssayQC")
    features <- cbind(features, aqc[, 1:2])
  }

  control_meta <- olink_collapse(df_controls, "SampleID", "sample_id",
                                 c("original_sample_id", bins$sample, bins$constant,
                                   intersect(c("Sample_Type", "SampleType"), names(df_controls))))
  control_meta <- olink_add_sample_qc(control_meta, df_controls)

  mm <- df_samples[, c("SampleID", "OlinkID", bins$sample_x_assay), drop = FALSE]
  names(mm)[1:2] <- c("sample_id", "feature_id")
  rownames(mm) <- NULL

  # base data.frames with ids as rownames (read_NPX hands back tibbles)
  list(samples              = as_meta_df(samples,      "sample_id"),
       features             = as_meta_df(features,     "feature_id"),
       control_metadata     = as_meta_df(control_meta, "sample_id"),
       measurement_metadata = mm)
}


#' Report where each Olink column was placed
#' @noRd
olink_report_bins <- function(bins) {
  fmt <- function(x) if (length(x)) paste(x, collapse = ", ") else "(none)"
  message("read_olink column placement:\n",
          "  features:              ", fmt(bins$feature), "\n",
          "  samples:               ", fmt(bins$sample), "\n",
          "  both (run constant):   ", fmt(bins$constant), "\n",
          "  measurement_metadata:  ", fmt(bins$sample_x_assay))
}
