#' @title Omics Quality Control
#' @description
#' This function is a wrapper function that performs the key quality controls steps on an 'omics data set.
#' Key principles:
#'  1. keep the source underlying data as it is
#'  2. copy the source data to a new data layer called qcing for processing
#'  3. build an exclusion list, accumulating codes for exclusion reasons
#'  4. make any adjustments needed in the destination copy of the data, flag these in the exclusion list
#'  5. copy the final result to a data layer called post_qc
#'  6. return the Omiprep object with the newly populated data layers
#'
#' @inheritParams feature_summary
#' @inheritParams sample_summary
#' @param sample_missingness numeric 0-1, percentage of data missingness which should prompt exclusion of a sample
#' @param feature_missingness numeric 0-1, percentage of data missingness which should prompt exclusion of a feature
#' @param feature_skewness_threshold numeric, optional skewness threshold to exclude features with skewed distributions. `NULL` by default, which disables the filter: no feature is excluded on the basis of skewness unless a threshold is supplied. Skewness is estimated by [feature_skewness()] on the values in the `qc` layer, after missingness filtering and on the scale as supplied (no transformation is applied). The cutoff is on the signed skewness statistic, not a p-value. See `vignette("skewness_qc")` before enabling it.
#' @param feature_skewness_direction character, direction of skewness to apply when `feature_skewness_threshold` is set. One of `"left"` (the default; excludes `skew <= -threshold`), `"right"` (excludes `skew >= threshold`), or `"both"` (excludes `abs(skew) >= threshold`). The `"left"` default targets upper-end truncation, the pattern expected from an upper limit of quantification; it deliberately does not act on the positive skew that is common and usually benign in untransformed abundance data.
#' @param total_sum_abundance_sd numeric or `NULL`, number of total sum abundance (TSA) SDs from the mean after which a sample is excluded. Default `NULL` (no TSA filtering). TSA is informed by the 'total peak area' statistic commonly used in mass spectrometry (MS) as an indicator of sample dilution errors, injection volume inconsistencies and instrument sensitivity drift, so this filter is recommended for MS-based data (e.g. Metabolon; a typical value is 5). It is not recommended for NMR-derived metabolomics (e.g. Nightingale), which returns absolute quantifications, or for affinity-based proteomics (e.g. Olink, SomaLogic), which operate on different biochemical and mathematical principles; leave it as `NULL` for these platforms.
#' @param outlier_treatment character, how to handle outlier data values - options 'leave_be', 'turn_NA', or 'winsorize'
#' @param winsorize_quantile numeric, must be between 0.5 and 1 inclusive. Defaulted to 1.0. Upper-tail quantile for two-sided symmetric winsorization. Right-tail outliers are clamped to this quantile and left-tail outliers to (1 - winsorize_quantile), with both estimated per feature from samples not flagged as outliers in that feature. Only relevant if 'outlier_treatment'='winsorize'.
#' @param pc_outlier_sd numeric, number of PCA SD after which a sample would be excluded
#' @param max_num_pcs numeric, the maximum number of PCs to use (look in) when filtering samples on PC outlier SD, default=10, set to NULL to use all informative PCs from the Scree analysis
#' @param sample_ids character, vector of sample ids to retain and work with, all others samples will be excluded
#' @param feature_ids character, vector of feature ids to retain and work with, all other features will be excluded
#' @param features_exclude_but_keep character, vector of feature ids indicating features to exclude from the sample and PCA quality control analysis but keep in the data, OR a name of a logical column in the features data indicating the same
#' 
#' @include class_omiprep.R
#' @importFrom stats quantile
#' @import cli
#' 
#' @export
quality_control <- new_generic("quality_control", c("omiprep"), function(omiprep, 
                                                                            source_layer="input", 
                                                                            sample_missingness = 0.2, 
                                                                            feature_missingness = 0.2, 
                                                                            feature_skewness_threshold = NULL,
                                                                            feature_skewness_direction = "left",
                                                                            total_sum_abundance_sd = NULL,
                                                                            outlier_udist = 5,
                                                                            outlier_treatment ="leave_be",
                                                                            winsorize_quantile = 1.0,
                                                                            tree_cut_height = 0.5,
                                                                            feature_selection = "max_var_exp",
                                                                            pc_outlier_sd = 5,
                                                                            max_num_pcs = 10,
                                                                            sample_ids = NULL,
                                                                            feature_ids = NULL,
                                                                            features_exclude_but_keep = NULL,
                                                                            cores = NULL,
                                                                            fast = FALSE) { S7_dispatch() })
#' @name quality_control
method(quality_control, Omiprep) <- function(omiprep, 
                                                source_layer="input", 
                                                sample_missingness = 0.2, 
                                                feature_missingness = 0.2, 
                                                feature_skewness_threshold = NULL,
                                                feature_skewness_direction = "left",
                                                total_sum_abundance_sd = NULL,
                                                outlier_udist = 5,
                                                outlier_treatment ="leave_be",
                                                winsorize_quantile = 1.0,
                                                tree_cut_height = 0.5,
                                                feature_selection = "max_var_exp",
                                                pc_outlier_sd = 5,
                                                max_num_pcs = 10,
                                                sample_ids = NULL,
                                                feature_ids = NULL,
                                                features_exclude_but_keep = NULL,
                                                cores = NULL,
                                                fast  = FALSE){

  cli::cli_h1("Starting Omics QC Process")
  t_total <- proc.time()
  .qc_timings <- list()

  # input validation
  cli::cli_progress_step("Validating input parameters")
  t_step <- proc.time()
  source_layer <- match.arg(source_layer, choices = dimnames(omiprep@data)[[3]])
  outlier_treatment <- match.arg(outlier_treatment, choices = c("leave_be", "turn_NA", "winsorize"))
  feature_skewness_direction <- match.arg(feature_skewness_direction, choices = c("left", "right", "both"))
  stopifnot("sample_ids must all be found in the data" = is.null(sample_ids) || all(sample_ids %in% omiprep@samples[["sample_id"]]))
  stopifnot("feature_ids must all be found in the data" = is.null(feature_ids) || all(feature_ids %in% omiprep@features[["feature_id"]]))  
  stopifnot("feature_skewness_threshold must be NULL or a non-negative numeric scalar" = is.null(feature_skewness_threshold) || (is.numeric(feature_skewness_threshold) && length(feature_skewness_threshold) == 1 && !is.na(feature_skewness_threshold) && feature_skewness_threshold >= 0))
  stopifnot("`features_exclude_but_keep` must be a logical column in the features data or a vector of feature ids all present in the data" = is.null(features_exclude_but_keep) || (all(features_exclude_but_keep %in% names(omiprep@features)) && all(is.logical(omiprep@features[[features_exclude_but_keep]]))) || all(features_exclude_but_keep %in% omiprep@features[["feature_id"]]) )
  cores <- .resolve_cores(cores)
  if (.start_cluster(cores)) on.exit(.stop_cluster(), add = TRUE)   # Windows: one socket cluster for the whole run
  cli::cli_progress_update()
  .qc_timings[["validation"]] <- (proc.time() - t_step)["elapsed"]
  

  # get ids & update exclusions if user has passed a predefined set of ids
  if (is.null(sample_ids)) {
    sample_ids   <- omiprep@samples[["sample_id"]] 
  } else {
    excl_samps <- c()
    cli::cli_progress_step("Assessing sample_id input - excluding {length(excl_samps)} sample(s)")
    excl_samps <- setdiff(omiprep@samples[["sample_id"]], sample_ids)
    cli::cli_progress_update()
    omiprep@exclusions$samples$user_excluded <- excl_samps
  }
  if (is.null(feature_ids)) {
    feature_ids <- omiprep@features[["feature_id"]]
  } else {
    excl_feats <- c()
    cli::cli_progress_step("Assessing feature_id input - excluding {length(excl_feats)} feature(s)")
    excl_feats <- setdiff(omiprep@features[["feature_id"]], feature_ids)
    cli::cli_progress_update()
    omiprep@exclusions$features$user_excluded <- excl_feats
  }


  # exclude from analysis but keep in data features
  exclude_but_keep_feats <- character()
  if (!is.null(features_exclude_but_keep)) {
    cli::cli_progress_step("Excluding {length(exclude_but_keep_feats)} features from sample summary analysis but keeping in output data")
    if (length(features_exclude_but_keep)==1 && features_exclude_but_keep %in% colnames(omiprep@features)) {
      exclude_but_keep_feats <- omiprep@features[omiprep@features[[features_exclude_but_keep]]==TRUE, "feature_id"]
    } else {
      exclude_but_keep_feats <- features_exclude_but_keep
    }
    cli::cli_progress_update()
  } 
  

  # run sample summary and feature summary on the raw data
  cli::cli_progress_step("Sample & Feature Summary Statistics for raw data")
  t_step <- proc.time()
  stopifnot("No remaining features" = length(setdiff(feature_ids, exclude_but_keep_feats)) > 0)
  stopifnot("No remaining samples"  = length(sample_ids) > 0)
  omiprep    <- summarise(omiprep,
                          source_layer     = source_layer,
                          outlier_udist    = outlier_udist,
                          tree_cut_height  = tree_cut_height,
                          feature_selection= feature_selection,
                          sample_ids       = sample_ids,
                          feature_ids      = feature_ids,
                          features_exclude = exclude_but_keep_feats,
                          output           = "object",
                          cores            = cores, 
                          fast             = fast)
  .qc_timings[["summarise_raw"]] <- (proc.time() - t_step)["elapsed"]


  # data to work from and add another layer - we now work with the 'destination data', plus any exclusions, from now on
  cli::cli_progress_step("Copying {source_layer} data to new 'qc' data layer")
  t_step <- proc.time()
  dat <- omiprep@data[, , source_layer]
  dat[!rownames(dat) %in% sample_ids, ]  <- NA_real_
  dat[, !colnames(dat) %in% feature_ids] <- NA_real_
  omiprep@data <- add_layer(current    = omiprep@data,
                               layer      = dat,
                               layer_name = "qc")
  .qc_timings[["copy_layer"]] <- (proc.time() - t_step)["elapsed"]


  # very bad sample missingness
  excl_samps <- c()
  cli::cli_progress_step("Assessing for extreme sample missingness >=80% - excluding {length(excl_samps)} sample(s)")
  t_step     <- proc.time()
  est_samps  <- sample_ids
  est_feats  <- setdiff(feature_ids, exclude_but_keep_feats)
  stopifnot("No remaining features" = length(est_feats) > 0)
  stopifnot("No remaining samples" = length(est_samps) > 0)
  dat        <- omiprep@data[est_samps, est_feats, "qc"]
  samplemis  <- missingness(dat, by="row")
  excl_samps <- samplemis[samplemis$missingness >= 0.8, "sample_id"]
  cli::cli_progress_update()
  omiprep@exclusions$samples$extreme_sample_missingness <- excl_samps
  sample_ids <- setdiff(sample_ids, excl_samps)
  .qc_timings[["extreme_sample_missingness"]] <- (proc.time() - t_step)["elapsed"]


  # very bad feature missingness
  excl_feats <- c()
  cli::cli_progress_step("Assessing for extreme feature missingness >=80% - excluding {length(excl_feats)} feature(s)")
  t_step     <- proc.time()
  est_samps  <- sample_ids
  est_feats  <- setdiff(feature_ids, exclude_but_keep_feats)
  stopifnot("No remaining features" = length(est_feats) > 0)
  stopifnot("No remaining samples" = length(est_samps) > 0)
  dat        <- omiprep@data[est_samps, est_feats, "qc"]
  featuremis <- missingness(dat, by="column")
  excl_feats <- featuremis[featuremis$missingness >= 0.8, "feature_id"]
  cli::cli_progress_update()
  omiprep@exclusions$features$extreme_feature_missingness <- excl_feats
  feature_ids <- setdiff(feature_ids, excl_feats)
  .qc_timings[["extreme_feature_missingness"]] <- (proc.time() - t_step)["elapsed"]


  # re-estimate sample missingness and exclude based on user-defined
  if (!is.null(sample_missingness) && !is.na(sample_missingness)) {
    excl_samps <- c()
    cli::cli_progress_step("Assessing for sample missingness at specified level of >={round(sample_missingness*100)}% - excluding {length(excl_samps)} sample(s)")
    t_step     <- proc.time()
    est_samps  <- sample_ids
    est_feats  <- setdiff(feature_ids, exclude_but_keep_feats)
    stopifnot("No remaining features" = length(est_feats) > 0)
    stopifnot("No remaining samples" = length(est_samps) > 0)
    dat        <- omiprep@data[est_samps, est_feats, "qc"]
    samplemis  <- missingness(dat, by="row")
    excl_samps <- samplemis[samplemis$missingness >= sample_missingness, "sample_id"]
    cli::cli_progress_update()
    omiprep@exclusions$samples$user_defined_sample_missingness <- excl_samps
    sample_ids <- setdiff(sample_ids, excl_samps)
    .qc_timings[["sample_missingness"]] <- (proc.time() - t_step)["elapsed"]
  }


  # re-estimate feature missingness
  if (!is.null(feature_missingness) && !is.na(feature_missingness)) {
    excl_feats <- c()
    cli::cli_progress_step("Assessing for feature missingness at specified level of >={round(feature_missingness*100)}% - excluding {length(excl_feats)} feature(s)")
    t_step     <- proc.time()
    est_samps  <- sample_ids
    est_feats  <- setdiff(feature_ids, exclude_but_keep_feats)
    stopifnot("No remaining features" = length(est_feats) > 0)
    stopifnot("No remaining samples" = length(est_samps) > 0)
    dat        <- omiprep@data[sample_ids, est_feats, "qc"]
    featuremis <- missingness(dat, by="column")
    excl_feats <- featuremis[featuremis$missingness >= feature_missingness, "feature_id"]
    cli::cli_progress_update()
    omiprep@exclusions$features$user_defined_feature_missingness <- excl_feats
    feature_ids <- setdiff(feature_ids, excl_feats)
  }

  # re-estimate feature skewness
  if (!is.null(feature_skewness_threshold) && !is.na(feature_skewness_threshold)) {
    excl_feats <- c()
    skew_cut_text <- switch(
      feature_skewness_direction,
      "left" = paste0("<= -", signif(feature_skewness_threshold, digits = 3)),
      "right" = paste0(">= ", signif(feature_skewness_threshold, digits = 3)),
      "both" = paste0("|skew| >= ", signif(feature_skewness_threshold, digits = 3))
    )
    cli::cli_progress_step("Assessing for feature skewness at threshold {skew_cut_text} - excluding {length(excl_feats)} feature(s)")
    est_samps <- sample_ids
    est_feats <- setdiff(feature_ids, exclude_but_keep_feats)
    stopifnot("No remaining features" = length(est_feats) > 0)
    stopifnot("No remaining samples" = length(est_samps) > 0)
    dat <- omiprep@data[est_samps, est_feats, "qc"]
    skew_df <- feature_skewness(dat, threshold = feature_skewness_threshold, direction = feature_skewness_direction)
    excl_feats <- skew_df[skew_df$exclude_by_skewness %in% TRUE, "feature_id"]
    cli::cli_progress_update()
    omiprep@exclusions$features$user_defined_feature_skewness <- excl_feats
    feature_ids <- setdiff(feature_ids, excl_feats)
    .qc_timings[["feature_missingness"]] <- (proc.time() - t_step)["elapsed"]
  }


  # total sum abundance
  if (!is.null(total_sum_abundance_sd) && !is.na(total_sum_abundance_sd)) {
    excl_samps <- c()
    cli::cli_progress_step("Calculating total sum abundance outliers at +/- {total_sum_abundance_sd} Sdev - excluding {length(excl_samps)} sample(s)")
    t_step        <- proc.time()
    est_samps     <- sample_ids
    est_feats     <- setdiff(feature_ids, exclude_but_keep_feats)
    stopifnot("No remaining features" = length(est_feats) > 0)
    stopifnot("No remaining samples" = length(est_samps) > 0)
    dat           <- omiprep@data[est_samps, est_feats, "qc"]
    tsa           <- total_sum_abundance(dat)
    tsa[["sdev"]] <- sd(tsa$tsa_total, na.rm = TRUE)
    tsa[["mean"]] <- mean(tsa$tsa_total, na.rm = TRUE)
    tsa[["UL"]]   <- tsa$mean + tsa$sdev * total_sum_abundance_sd
    tsa[["LL"]]   <- tsa$mean - tsa$sdev * total_sum_abundance_sd
    excl_samps    <- tsa$sample_id[!(tsa$tsa_total >= tsa$LL & tsa$tsa_total <= tsa$UL)]
    cli::cli_progress_update()
    omiprep@exclusions$samples$user_defined_sample_totalpeakarea <- excl_samps
    sample_ids    <- setdiff(sample_ids, excl_samps)
    .qc_timings[["total_sum_abundance"]] <- (proc.time() - t_step)["elapsed"]
  }


  # Sample PCA analysis - first deal with outlier data depending on option selected
  if (!is.null(outlier_udist) && !is.na(outlier_udist)) {
    cli::cli_progress_step("Running sample data PCA outlier analysis at +/- {outlier_udist} Sdev")
    est_samps     <- sample_ids
    est_feats     <- setdiff(feature_ids, exclude_but_keep_feats)
    stopifnot("No remaining features" = length(est_feats) > 0)
    stopifnot("No remaining samples" = length(est_samps) > 0)
    dat           <- omiprep@data[est_samps, est_feats, "qc"]
    if (outlier_treatment != "leave_be") {
  
      omat <- outlier_detection(dat, nsd = outlier_udist, meansd = FALSE, by="column")
  
      # which samples and features to set NA
      indices      <- which(omat == 1, arr.ind = TRUE)
      adjust_samps <- rownames(omat)[indices[,1]]
      adjust_feats <- colnames(omat)[indices[,2]]
  
      if(outlier_treatment == "turn_NA") {
  
        # turn NA in actual destination data
        omiprep@data[adjust_samps, adjust_feats, "qc"] <- NA_real_
        cli::cli_alert_info("All identified outliers were turned into NA...")
  
      } else if (outlier_treatment == "winsorize") {

        # winsorize_quantile is the upper bound; lower derives symmetrically
        stopifnot(
          "winsorize_quantile must be in [0.5, 1]" =
            is.numeric(winsorize_quantile) && length(winsorize_quantile) == 1 &&
            winsorize_quantile >= 0.5 && winsorize_quantile <= 1
        )
        upper_q <- winsorize_quantile
        lower_q <- 1 - winsorize_quantile

        for (fid in unique(adjust_feats)) {

          # outliers FOR THIS FEATURE only — not the global adjust_samps union
          feat_outlier_samps <- rownames(omat)[omat[, fid] == 1]

          ref_vals <- dat[!(rownames(dat) %in% feat_outlier_samps), fid]
          qs       <- stats::quantile(ref_vals, probs = c(lower_q, upper_q), na.rm = TRUE)
          ref_med  <- stats::median(ref_vals, na.rm = TRUE)

          raw_vals    <- dat[feat_outlier_samps, fid]
          upper_samps <- feat_outlier_samps[raw_vals >= ref_med]
          lower_samps <- feat_outlier_samps[raw_vals <  ref_med]

          omiprep@data[upper_samps, fid, "qc"] <- qs[2]
          omiprep@data[lower_samps, fid, "qc"] <- qs[1]
        }
        cli::cli_alert_info(
          "Outliers winsorized to the [{lower_q*100}%, {upper_q*100}%] quantile range of remaining (non-outlying) values."
        )
      }
    }#end dealing with adjustments pre PCA run
  }

  
  # perform exclusion on top PCs to ID outliers
  if (!is.null(pc_outlier_sd) && !is.na(pc_outlier_sd)) {
    excl_samps <- "..."
    num_pcs    <- "..."
    cli::cli_progress_step("Sample PCA outlier analysis - re-identify feature independence and PC outliers - excluding {length(excl_samps)} sample(s) over PCs 1:{num_pcs}")
    t_step      <- proc.time()
    omiprep  <- summarise(omiprep,  
                             source_layer     = "qc", 
                             outlier_udist    = outlier_udist, 
                             tree_cut_height  = tree_cut_height, 
                             feature_selection= feature_selection,
                             sample_ids       = sample_ids,
                             feature_ids      = feature_ids,
                             features_exclude = exclude_but_keep_feats,
                             output           = "object",
                             cores            = cores, 
                             fast             = fast)
    .qc_timings[["summarise_pca"]] <- (proc.time() - t_step)["elapsed"]

    if (is.null(max_num_pcs)) {
      num_pcs <- attr(omiprep@sample_summary, "qc_num_pcs_scree")
    } else if (max_num_pcs > attr(omiprep@sample_summary, "qc_num_pcs_scree")) {
      num_pcs <- attr(omiprep@sample_summary, "qc_num_pcs_scree")
      cli::cli_progress_update()
      cli::cli_alert_warning("The stated max PCs [max_num_pcs={max_num_pcs}] to use in PCA outlier assessment is greater than the number of available informative PCs [{num_pcs}]")
    } else {
      num_pcs <- max_num_pcs
    }
    pca_data   <- omiprep@sample_summary[sample_ids, grep("^pc[0-9]+$", colnames(omiprep@sample_summary), value=TRUE), "qc"]
    outliers   <- outlier_detection(pca_data[, 1:num_pcs], nsd = pc_outlier_sd, meansd = TRUE, by = "column")
    excl_samps <- names(which(apply(outliers, 1, function(x) sum(x) > 0)))
    cli::cli_progress_update()
    omiprep@exclusions$samples$user_defined_sample_pca_outlier <- excl_samps
    sample_ids <- setdiff(sample_ids, excl_samps)
  }
  

  # Make final QC dataset
  cli::cli_progress_step("Creating final QC dataset...")
  t_step     <- proc.time()
  omiprep <- summarise(omiprep, 
                          source_layer     = "qc", 
                          outlier_udist    = outlier_udist, 
                          tree_cut_height  = tree_cut_height, 
                          feature_selection= feature_selection,
                          sample_ids       = sample_ids,
                          feature_ids      = feature_ids,
                          features_exclude = exclude_but_keep_feats,
                          output           = "object", 
                          cores            = cores, 
                          fast             = fast)
  .qc_timings[["summarise_final"]] <- (proc.time() - t_step)["elapsed"]
  
  
  # set parameters used
  attr(omiprep@data, "qc_sample_missingness")        <- sample_missingness
  attr(omiprep@data, "qc_feature_missingness")       <- feature_missingness
  attr(omiprep@data, "qc_feature_skewness_threshold")<- feature_skewness_threshold
  attr(omiprep@data, "qc_feature_skewness_direction")<- feature_skewness_direction
  attr(omiprep@data, "qc_total_sum_abundance_sd")     <- total_sum_abundance_sd
  attr(omiprep@data, "qc_outlier_udist")             <- outlier_udist
  attr(omiprep@data, "qc_outlier_treatment")         <- outlier_treatment
  attr(omiprep@data, "qc_winsorize_quantile")        <- winsorize_quantile
  attr(omiprep@data, "qc_tree_cut_height")           <- tree_cut_height
  attr(omiprep@data, "qc_pc_outlier_sd")             <- pc_outlier_sd
  attr(omiprep@data, "qc_features_exclude_but_keep") <- exclude_but_keep_feats

  
  # set exclusion data to NA
  excl_samps <- unique(unlist(omiprep@exclusions$samples))
  excl_feats <- unique(unlist(omiprep@exclusions$features))
  omiprep@data[rownames(omiprep@data) %in% excl_samps, ,"qc"]  <- NA_real_
  omiprep@data[, colnames(omiprep@data) %in% excl_feats, "qc"] <- NA_real_
  
  # flag exclusions and reasons in feature and sample data
  samp_reason_df <- do.call(rbind, lapply(names(omiprep@exclusions$samples), function(reason) {
    ids <- omiprep@exclusions$samples[[reason]]
    if (length(ids) == 0) return(data.frame(sample_id = character(), reason_excluded = character()))
    data.frame(sample_id = ids, reason_excluded = reason)
  }))
  if (nrow(samp_reason_df) > 0) {
    samp_reason_df <- aggregate(reason_excluded ~ sample_id, samp_reason_df, FUN = function(x) paste(x, collapse = ";"))
    samp_reason_df$excluded <- TRUE
  } else {
    samp_reason_df$excluded <- logical()
  }
  
  feat_reason_df <- do.call(rbind, lapply(names(omiprep@exclusions$features), function(reason) {
    ids <- omiprep@exclusions$features[[reason]]
    if (length(ids) == 0) return(data.frame(feature_id = character(), reason_excluded = character()))
    data.frame(feature_id = ids, reason_excluded = reason)
  }))
  if (nrow(feat_reason_df) > 0) {
    feat_reason_df <- aggregate(reason_excluded ~ feature_id, feat_reason_df, FUN = function(x) paste(x, collapse = ";"))
    feat_reason_df$excluded <- TRUE
  } else {
    feat_reason_df$excluded <- logical()
  }
  
  s <- merge(omiprep@samples, samp_reason_df, by="sample_id", all = TRUE)
  f <- merge(omiprep@features, feat_reason_df, by="feature_id", all = TRUE)
  s <- s[order(match(s[["sample_id"]],  rownames(omiprep@data))), ]
  f <- f[order(match(f[["feature_id"]], colnames(omiprep@data))), ]
  rownames(s) <- s$sample_id
  rownames(f) <- f$feature_id
  s[is.na(s$excluded), "excluded"] <- FALSE
  f[is.na(f$excluded), "excluded"] <- FALSE
  omiprep@samples  <- s
  omiprep@features <- f
  
  .qc_timings[["total"]] <- (proc.time() - t_total)["elapsed"]

  # step timing summary
  timing_df <- data.frame(
    step    = names(.qc_timings),
    seconds = round(unlist(.qc_timings), 2)
  )
  timing_df$pct <- round(100 * timing_df$seconds / .qc_timings[["total"]], 1)
  cli::cli_h2("Step timings")
  print(timing_df, row.names = FALSE)

  # return the omiprep with underlying data (+/- adjustments) and exclusion matrix
  cli::cli_progress_step("'Omics QC Process Completed")
  return(omiprep)
}
