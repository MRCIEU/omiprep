# Estimates total sum abundance

This function estimates total sum abundance for numeric data in a
matrix, for (1) all features and (2) all features with complete data.

Total sum abundance is informed by the 'total peak area' statistic
commonly evaluated in mass spectrometry (MS) as an indicator of sample
dilution errors, injection volume inconsistencies and instrument
sensitivity drift. It is therefore most relevant to MS-based data. It is
less relevant to NMR-derived metabolomics, which returns absolute
quantifications, and to affinity-based proteomics platforms (e.g. Olink,
SomaLogic), which operate on different biochemical and mathematical
principles. For these data types we recommend not filtering samples on
this metric (i.e. leave \`total_sum_abundance_sd = NULL\` in
\[quality_control()\]).

## Usage

``` r
total_sum_abundance(data, ztransform = TRUE)
```

## Arguments

- data:

  matrix, the 'omics data matrix. Samples in rows, features in columns

- ztransform:

  logical, should the feature data be z-transformed and absolute value
  minimum, mean shifted prior to summing the feature values. TRUE or
  FALSE.

## Value

a data frame of estimates for (1) total sum abundance and (2) total sum
abundance at complete features for each samples. The function also
returns the number of features that are not NA at each sample and the
number of features with complete data, across all sampmles, used to
estimate total sum abundance at complete features.
