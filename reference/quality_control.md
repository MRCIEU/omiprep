# Omics Quality Control

This function is a wrapper function that performs the key quality
controls steps on an 'omics data set. Key principles: 1. keep the source
underlying data as it is 2. copy the source data to a new data layer
called qcing for processing 3. build an exclusion list, accumulating
codes for exclusion reasons 4. make any adjustments needed in the
destination copy of the data, flag these in the exclusion list 5. copy
the final result to a data layer called post_qc 6. return the Omiprep
object with the newly populated data layers

## Usage

``` r
quality_control(
  omiprep,
  source_layer = "input",
  sample_missingness = 0.2,
  feature_missingness = 0.2,
  feature_skewness_threshold = NULL,
  feature_skewness_direction = "left",
  total_sum_abundance_sd = NULL,
  outlier_udist = 5,
  outlier_treatment = "leave_be",
  winsorize_quantile = 1,
  tree_cut_height = 0.5,
  feature_selection = "max_var_exp",
  pc_outlier_sd = 5,
  max_num_pcs = 10,
  sample_ids = NULL,
  feature_ids = NULL,
  features_exclude_but_keep = NULL,
  cores = NULL,
  fast = FALSE
)

## S7 method for class <omiprep::Omiprep>
quality_control(
  omiprep,
  source_layer = "input",
  sample_missingness = 0.2,
  feature_missingness = 0.2,
  feature_skewness_threshold = NULL,
  feature_skewness_direction = "left",
  total_sum_abundance_sd = NULL,
  outlier_udist = 5,
  outlier_treatment = "leave_be",
  winsorize_quantile = 1,
  tree_cut_height = 0.5,
  feature_selection = "max_var_exp",
  pc_outlier_sd = 5,
  max_num_pcs = 10,
  sample_ids = NULL,
  feature_ids = NULL,
  features_exclude_but_keep = NULL,
  cores = NULL,
  fast = FALSE
)
```

## Arguments

- omiprep:

  an object of class Omiprep

- source_layer:

  character, the data layer to summarise

- sample_missingness:

  numeric 0-1, percentage of data missingness which should prompt
  exclusion of a sample

- feature_missingness:

  numeric 0-1, percentage of data missingness which should prompt
  exclusion of a feature

- feature_skewness_threshold:

  numeric, optional skewness threshold to exclude features with skewed
  distributions. \`NULL\` by default, which disables the filter: no
  feature is excluded on the basis of skewness unless a threshold is
  supplied. Skewness is estimated by \[feature_skewness()\] on the
  values in the \`qc\` layer, after missingness filtering and on the
  scale as supplied (no transformation is applied). The cutoff is on the
  signed skewness statistic, not a p-value. See
  \`vignette("skewness_qc")\` before enabling it.

- feature_skewness_direction:

  character, direction of skewness to apply when
  \`feature_skewness_threshold\` is set. One of \`"left"\` (the default;
  excludes \`skew \<= -threshold\`), \`"right"\` (excludes \`skew \>=
  threshold\`), or \`"both"\` (excludes \`abs(skew) \>= threshold\`).
  The \`"left"\` default targets upper-end truncation, the pattern
  expected from an upper limit of quantification; it deliberately does
  not act on the positive skew that is common and usually benign in
  untransformed abundance data.

- total_sum_abundance_sd:

  numeric or \`NULL\`, number of total sum abundance (TSA) SDs from the
  mean after which a sample is excluded. Default \`NULL\` (no TSA
  filtering). TSA is informed by the 'total peak area' statistic
  commonly used in mass spectrometry (MS) as an indicator of sample
  dilution errors, injection volume inconsistencies and instrument
  sensitivity drift, so this filter is recommended for MS-based data
  (e.g. Metabolon; a typical value is 5). It is not recommended for
  NMR-derived metabolomics (e.g. Nightingale), which returns absolute
  quantifications, or for affinity-based proteomics (e.g. Olink,
  SomaLogic), which operate on different biochemical and mathematical
  principles; leave it as \`NULL\` for these platforms.

- outlier_udist:

  the unit distance in SD or IQR from the mean or median estimate,
  respectively outliers are identified at. Default value is 5.

- outlier_treatment:

  character, how to handle outlier data values - options 'leave_be',
  'turn_NA', or 'winsorize'

- winsorize_quantile:

  numeric, must be between 0.5 and 1 inclusive. Defaulted to 1.0.
  Upper-tail quantile for two-sided symmetric winsorization. Right-tail
  outliers are clamped to this quantile and left-tail outliers to (1 -
  winsorize_quantile), with both estimated per feature from samples not
  flagged as outliers in that feature. Only relevant if
  'outlier_treatment'='winsorize'.

- tree_cut_height:

  numeric, the threshold for feature independence in hierarchical
  clustering. Default is 0.5.

- feature_selection:

  character, either 'max_var_exp' or 'least_missingness', how to select
  the independent feature within clusters

- pc_outlier_sd:

  numeric, number of PCA SD after which a sample would be excluded

- max_num_pcs:

  numeric, the maximum number of PCs to use (look in) when filtering
  samples on PC outlier SD, default=10, set to NULL to use all
  informative PCs from the Scree analysis

- sample_ids:

  character, vector of sample ids to retain and work with, all others
  samples will be excluded

- feature_ids:

  character, vector of feature ids to retain and work with, all other
  features will be excluded

- features_exclude_but_keep:

  character, vector of feature ids indicating features to exclude from
  the sample and PCA quality control analysis but keep in the data, OR a
  name of a logical column in the features data indicating the same

- cores:

  number of cores available for parallelism; the default null will try
  find the maximum available cores - 1; set to 1 for linear, but
  potentially slow, computation of the correlation matrix.

- fast:

  If `TRUE`, accelerates correlation computation by imputing missing
  values to the column minimum, pre-ranking all columns, and computing
  Pearson correlation on ranked data (approximating Spearman).
  Substantially faster than exact Spearman at large feature dimensions
  (\\p \> 5000\\) but assumes values are missing because they fall below
  a lower limit of detection: every missing value is treated as the
  lowest value of its feature. If values are missing for other reasons
  (e.g. at random) the correlations are weakened and fewer features are
  clustered, so use the exact method (`fast = FALSE`). Features with
  high missingness will have many tied ranks at the minimum (ensure
  these are filtered out appropriately with the missingness option).
  Default `FALSE`.
