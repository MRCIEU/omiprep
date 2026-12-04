# Import Olink Proteomic Data

This vignette walks through an Olink Explore HT export: importing it,
checking the limit of detection (LOD), and running omiprep’s quality
control. The example file is synthetic, generated to look like a real
Explore HT export: 100 samples and 150 assays on 5 plates, with sample,
negative and plate controls, Olink’s internal control assays and QC
flags, and a few planted problems for the QC to find.

## Import Olink data

[`read_olink()`](https://mrcieu.github.io/omiprep/reference/read_olink.md)
reads the file with Olink’s own
[`OlinkAnalyze::read_NPX()`](https://rdrr.io/pkg/OlinkAnalyze/man/read_npx.html),
so any format that function supports (`.parquet`, `.csv`, `.txt`,
`.xlsx`, `.zip`) can be used.

``` r

library(omiprep)

olink_file <- system.file("extdata", "olink_v2_example.txt", package = "omiprep")
dat <- read_olink(olink_file,
                  return_Omiprep = FALSE)
#> ℹ  More than one column names in `df` was associated with certain key. One was
#>   selected based on an ordered list:
#> * "quant": "NPX" was selected. Options were "NPX" or "PCNormalizedNPX".
#> Please use `preferred_names` to select a different column name.
#> duckdb keeps downloaded extensions and secrets in a temporary directory:
#> ℹ /tmp/Rtmpo6IK2A/duckdb
#> This is removed when the R session ends.
#> • Extensions are re-downloaded each session.
#> • Secrets are lost.
#> ℹ Run duckdb(shared_home = TRUE) (or create ~/.duckdb) to keep them (suitable for most users).
#> ℹ Run duckdb(shared_home = FALSE) to accept the temporary directory (and silence this message).
#> ℹ See ?duckdb_storage for details and alternatives.
#> Warning: "OID90011" and "OID90116" have "NPX" = NA for all samples.
#> ℹ Consider running `clean_npx()` next!
#> Warning: Duplicate SampleIDs detected: "PC1", "PC2", "PC3", "PC4", "PC5", "SC1", "SC2",
#> and "SC3"
#> ℹ Consider running `clean_npx()` next!
#> 3 assays exhibited assay QC warnings in column `AssayQC` of the dataset:
#> "OID90027", "OID90081", and "OID90098".
#> ℹ Consider running `clean_npx()` next!
#> read_olink column placement:
#>   features:              UniProt, Assay, Block, Normalization, InterCV, SampleBlockQCWarn, SampleBlockQCFail, AssayQCWarn, AssayQC
#>   samples:               WellID, PlateID, OSICategory, OSISummary, OSITimeToCentrifugation, OSIPreparationTemperature, IndexPlate
#>   both (run constant):   SampleType, DataAnalysisRefID, AssayType, Panel, SoftwareVersion, SoftwareName, PanelDataArchiveVersion, PreProcessingVersion, PreProcessingSoftware, InstrumentType, BlockQCFail, RunID, ExperimentName, RunIdentifier, InstrumentID, LibraryNumber, SampleIndexVersion, Reads, Included, PreProcessingRunTimestamp, AssayCategory, AssaySystematicEffect, BlockSystematicEffect, Log2CountFrac, MedianLog2CountFrac, ExtNormCountMedian, MedianExtNormCountMedian
#>   measurement_metadata:  Count, ExtNPX, PCNormalizedNPX, IntraCV, RunUnitID, MatchedCounts, NoQCExtValue, NoQCPCNormalizedValue, NoQCIntensityNormalizedValue
```

## A quick look to identify the types of data imported

Note that we would advocate that you read in olink data as a list object
first, as it will often have additional information that you may wish to
inspect prior to creating the Omiprep object.

``` r

names(dat)
#> [1] "data"                 "samples"              "features"            
#> [4] "controls"             "control_metadata"     "measurement_metadata"
```

### Dimensions of the imported data

``` r

dim(dat$data)
#> [1] 100 150
```

Olink exports are long (one row per sample and assay), and many columns
describe either the assay, the sample, or one measurement.
[`read_olink()`](https://mrcieu.github.io/omiprep/reference/read_olink.md)
checks how each column varies and reports where it put it:

- **features**: one row per assay (e.g. `UniProt`, `Block`, `AssayQC`,
  `Normalization`).
- **samples**: one row per sample (e.g. `PlateID`, `WellID`), plus
  run-level columns that are the same throughout.
- **measurement_metadata**: values that differ for every sample and
  assay (e.g. `Count`, `ExtNPX`), returned in the list but not stored in
  the `Omiprep` object.

It also:

- keeps the matrix to real samples (`SampleType == "SAMPLE"`) and
  returns the sample, negative and plate controls separately in
  `dat$controls`, naming repeated controls by plate (e.g. `SC1_plate1`);
- drops Olink’s internal control assays from the matrix (keep them with
  `keep_internal_controls = TRUE`);
- summarises Olink’s QC flags, e.g. `SampleQC_n_fail` per sample and
  `AssayQC_n_warn` per assay.

### The controls samples are exported to the list object

``` r

head(dat$controls[, 1:3])
#>             OID90001 OID90002 OID90003
#> NC01_plate1  -3.0611  -5.8557  -0.3897
#> NC02_plate1  -3.0153  -6.0506  -0.5278
#> SC1_plate1   -0.1613  -0.0017  -0.1281
#> SC2_plate1   -0.1312   0.0072  -0.2202
#> SC3_plate1    0.1923   0.1678  -0.1235
#> PC1_plate1   -0.1169  -0.4653  -0.0276
```

### Olink does report QC flags for samples

Here for example the sample QC can be found in the samples
`SampleQC_n_fail` column: two samples failed Olink’s sample QC in one
block, so each has 19 assays (that block’s assays) with a failing QC
call, and no NPX values for them.

``` r

dat$samples[dat$samples$SampleQC_n_fail > 0, c("sample_id", "PlateID", "SampleQC_n_fail")]
#>      sample_id  PlateID SampleQC_n_fail
#> S009      S009 Plate_02              19
#> S076      S076 Plate_04              19
```

### Olink does report QC flags for features

Here for example the feature QC is hidden in the features Normalization
column.

``` r

table(dat$features$Normalization)
#> 
#>  EXCLUDED Intensity 
#>         2       148
```

### NPX values

Normalized protein expression:

The `NPX` values in this file are intensity normalized by Olink
(`Normalization == "Intensity"`), so plate effects have already been
removed and no further plate correction is needed. Two assays were
“EXCLUDED” by Olink and have no values; omiprep’s missingness filter
removes them below.

## Limit of detection (OPTIONAL)

Values below an assay’s LOD are still reported as numbers, so omiprep’s
missingness filters do not see them. *Olink recommends keeping below-LOD
values* in downstream analyses, but excluding assays where a large share
of samples is below LOD, with the cutoff chosen for each study
([OlinkAnalyze LOD
vignette](https://cran.r-project.org/web/packages/OlinkAnalyzeVignettes/vignettes/lod.html)).

*omiprep therefore applies no LOD filter by default*; here is how to
make that choice.

[`OlinkAnalyze::olink_lod()`](https://rdrr.io/pkg/OlinkAnalyze/man/olink_lod.html)
works on the long data. With `lod_method = "NCLOD"` it estimates each
assay’s LOD from the study’s negative controls, which needs at least 10
distinctly named negative controls (this file has 10, `NC01` to `NC10`).
Studies with fewer can use Olink’s published fixed LOD file with
`lod_method = "FixedLOD"`.

### Read in the NPX data, keeping it in long format, and calculate LOD

``` r

npx <- OlinkAnalyze::read_NPX(olink_file)
#> Warning: "OID90011" and "OID90116" have "NPX" = NA for all samples.
#> ℹ Consider running `clean_npx()` next!
#> Warning: Duplicate SampleIDs detected: "PC1", "PC2", "PC3", "PC4", "PC5", "SC1", "SC2",
#> and "SC3"
#> ℹ Consider running `clean_npx()` next!
# check_npx() warns about the two excluded assays and the repeated control names
npx_lod <- suppressWarnings(OlinkAnalyze::olink_lod(npx, lod_method = "NCLOD"))
```

### Estimate the share of samples below LOD, per assay

``` r

# share of samples below LOD, per assay
s <- npx_lod[npx_lod$SampleType == "SAMPLE" & npx_lod$AssayType == "assay" & !is.na(npx_lod$NPX), ]
below_lod <- tapply(s$NPX < s$LOD, s$OlinkID, mean)

summary(below_lod)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.01000 0.03781 0.06061 0.10871 0.08081 0.81818
```

#### A histogram of the share of samples below LOD, per assay

``` r

hist(below_lod, breaks = 20, main = "Share of samples below LOD, per assay",
     xlab = "Fraction below LOD")
```

![](olink_files/figure-html/unnamed-chunk-7-1.png)

Most assays are well detected, but some have most samples below LOD.
There are two ways to act on this. Choose one; do not apply both to the
same data.

### Route 1: keep the values, exclude poorly detected assays

This follows Olink’s recommendation. Here we exclude assays with more
than half of samples below LOD (an example cutoff, not a
recommendation): drop them from the long table, then pass the table
straight to
[`read_olink()`](https://mrcieu.github.io/omiprep/reference/read_olink.md),
which accepts a data frame as well as a file path and returns the same
list as before. This is the route used in the QC section below.

#### Identify assays to exclude

``` r

low_detect <- names(below_lod)[below_lod > 0.5]
length(low_detect)   # assays excluded on LOD
#> [1] 9
```

#### Process the long table to keep only the assays above LOD, then build the Omiprep

``` r

## A npx data frame with only the assays above LOD, then build the Omiprep object
npx_keep <- npx_lod[!npx_lod$OlinkID %in% low_detect, ]

## process the npx_keep long format data frame with read_olink() returning 
## a list object
dat_keep <- read_olink(npx_keep, return_Omiprep = FALSE, verbose = FALSE)
names(dat_keep)
#> [1] "data"                 "samples"              "features"            
#> [4] "controls"             "control_metadata"     "measurement_metadata"
dim(dat_keep$data)
#> [1] 100 141
```

The excluded assays are then simply absent from the data. To keep them
in the object and have them listed as exclusions in the QC report
instead, build the object from `dat` and pass the assays to keep to
[`quality_control()`](https://mrcieu.github.io/omiprep/reference/quality_control.md)
with `feature_ids = setdiff(dat$features$feature_id, low_detect)`.

### Route 2: set below-LOD values to NA

Alternatively, treat values below LOD as missing. Set them to `NA` in
the long table, then pass it to
[`read_olink()`](https://mrcieu.github.io/omiprep/reference/read_olink.md)
as in Route 1.

``` r

## define a new long format object with the npx data
npx_masked <- npx_lod

## set NPX values below LOD to NA
npx_masked$NPX[!is.na(npx_masked$LOD) & npx_masked$NPX < npx_masked$LOD] <- NA

## process the npx_keep long format data frame with read_olink() returning 
## a list object
dat_lod <- read_olink(npx_masked, return_Omiprep = FALSE, verbose = FALSE)
cat("list object names:\n")
#> list object names:
names(dat_lod)
#> [1] "data"                 "samples"              "features"            
#> [4] "controls"             "control_metadata"     "measurement_metadata"

# share of missing values per assay, before and after masking
cat("\nMissingness in original data:\n")
#> 
#> Missingness in original data:
summary(colMeans(is.na(dat$data)))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0000  0.0000  0.0100  0.0208  0.0100  1.0000
cat("\nMissingness in masked data:\n")
#> 
#> Missingness in masked data:
summary(colMeans(is.na(dat_lod$data)))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0100  0.0400  0.0700  0.1273  0.0900  1.0000
```

`dat_lod` can be passed to
[`Omiprep()`](https://mrcieu.github.io/omiprep/reference/class_omiprep.md)
and
[`quality_control()`](https://mrcieu.github.io/omiprep/reference/quality_control.md)
exactly as below. Note that omiprep’s missingness thresholds then act as
LOD thresholds: with `feature_missingness = 0.2`, any assay with more
than 20% of samples below LOD is removed, and samples with many low
values may exceed `sample_missingness`. Choose those thresholds with
that in mind.

## Create the Omiprep object and run QC

Here we continue with the Route 1 data, `dat_keep`.

``` r

mydata <- Omiprep(data     = dat_keep$data,
                  features = dat_keep$features,
                  samples  = dat_keep$samples)
summary(mydata)
#> Omiprep Object Summary
#> --------------------------
#> Samples      : 100
#> Features     : 141
#> Data Layers  : 1
#> Layer Names  : input
#> 
#> Sample Summary Layers : none
#> Feature Summary Layers: none
#> 
#> Sample Annotation (metadata):
#>   Columns: 38
#>   Names  : sample_id, WellID, PlateID, OSICategory, OSISummary, OSITimeToCentrifugation, OSIPreparationTemperature, IndexPlate, SampleType, DataAnalysisRefID, AssayType, Panel, SoftwareVersion, SoftwareName, PanelDataArchiveVersion, PreProcessingVersion, PreProcessingSoftware, InstrumentType, BlockQCFail, RunID, ExperimentName, RunIdentifier, InstrumentID, LibraryNumber, SampleIndexVersion, Reads, Included, PreProcessingRunTimestamp, AssayCategory, AssaySystematicEffect, BlockSystematicEffect, Log2CountFrac, MedianLog2CountFrac, ExtNormCountMedian, MedianExtNormCountMedian, SampleQC_n_warn, SampleQC_n_fail, SampleQC_any_fail
#> 
#> Feature Annotation (metadata):
#>   Columns: 39
#>   Names  : feature_id, UniProt, Assay, Block, Normalization, InterCV, SampleBlockQCWarn, SampleBlockQCFail, AssayQCWarn, AssayQC, SampleType, DataAnalysisRefID, AssayType, Panel, SoftwareVersion, SoftwareName, PanelDataArchiveVersion, PreProcessingVersion, PreProcessingSoftware, InstrumentType, BlockQCFail, RunID, ExperimentName, RunIdentifier, InstrumentID, LibraryNumber, SampleIndexVersion, Reads, Included, PreProcessingRunTimestamp, AssayCategory, AssaySystematicEffect, BlockSystematicEffect, Log2CountFrac, MedianLog2CountFrac, ExtNormCountMedian, MedianExtNormCountMedian, AssayQC_n_warn, AssayQC_n_fail
#> 
#> Exclusion Codes Summary:
#> 
#>   Sample Exclusions:
#> Exclusion | Count
#> -----------------
#> user_excluded                     | 0
#> extreme_sample_missingness        | 0
#> user_defined_sample_missingness   | 0
#> user_defined_sample_totalpeakarea | 0
#> user_defined_sample_pca_outlier   | 0
#> 
#>   Feature Exclusions:
#> Exclusion | Count
#> -----------------
#> user_excluded                    | 0
#> extreme_feature_missingness      | 0
#> user_defined_feature_missingness | 0
#> user_defined_feature_skewness    | 0
```

``` r

mydata <- mydata |>
  quality_control(source_layer           = "input",
                  sample_missingness     = 0.2,
                  feature_missingness    = 0.2,
                  total_sum_abundance_sd = 5,
                  outlier_udist          = 5,
                  outlier_treatment      = "leave_be",
                  winsorize_quantile     = 1.0,
                  tree_cut_height        = 0.5,
                  pc_outlier_sd          = 5,
                  feature_selection      = "max_var_exp",
                  cores                  = 1)
#> 
#> ── Starting Omics QC Process ───────────────────────────────────────────────────
#> ℹ Validating input parameters
#> ✔ Validating input parameters [8ms]
#> 
#> ℹ Sample & Feature Summary Statistics for raw data
#> ℹ Number of informative PCs (Scree acceleration factor): 2
#> ℹ Sample & Feature Summary Statistics for raw data✔ Sample & Feature Summary Statistics for raw data [841ms]
#> 
#> ℹ Copying input data to new 'qc' data layer
#> ✔ Copying input data to new 'qc' data layer [34ms]
#> 
#> ℹ Assessing for extreme sample missingness >=80% - excluding 0 sample(s)
#> ✔ Assessing for extreme sample missingness >=80% - excluding 0 sample(s) [28ms]
#> 
#> ℹ Assessing for extreme feature missingness >=80% - excluding 0 feature(s)
#> ✔ Assessing for extreme feature missingness >=80% - excluding 2 feature(s) [18m…
#> 
#> ℹ Assessing for sample missingness at specified level of >=20% - excluding 0 sa…
#> ✔ Assessing for sample missingness at specified level of >=20% - excluding 0 sa…
#> 
#> ℹ Assessing for feature missingness at specified level of >=20% - excluding 0 f…
#> ✔ Assessing for feature missingness at specified level of >=20% - excluding 0 f…
#> 
#> ℹ Calculating total sum abundance outliers at +/- 5 Sdev - excluding 0 sample(s)
#> ✔ Calculating total sum abundance outliers at +/- 5 Sdev - excluding 0 sample(s…
#> 
#> ℹ Running sample data PCA outlier analysis at +/- 5 Sdev
#> ✔ Running sample data PCA outlier analysis at +/- 5 Sdev [17ms]
#> 
#> ℹ Sample PCA outlier analysis - re-identify feature independence and PC outlier…
#> ℹ Number of informative PCs (Scree acceleration factor): 2
#> ℹ Sample PCA outlier analysis - re-identify feature independence and PC outlier…! The stated max PCs [max_num_pcs=10] to use in PCA outlier assessment is greater than the number of available informative PCs [2]
#> ℹ Sample PCA outlier analysis - re-identify feature independence and PC outlier…✔ Sample PCA outlier analysis - re-identify feature independence and PC outlier…
#> 
#> ℹ Creating final QC dataset...
#> ℹ Number of informative PCs (Scree acceleration factor): 2
#> ℹ Creating final QC dataset...
#> ℹ Creating final QC dataset...── Step timings ──
#> ℹ Creating final QC dataset...
#> ℹ Creating final QC dataset...
#>                         step seconds   pct
#>                   validation    0.00   0.0
#>                summarise_raw    0.83  29.5
#>                   copy_layer    0.00   0.0
#>   extreme_sample_missingness    0.00   0.0
#>  extreme_feature_missingness    0.00   0.0
#>           sample_missingness    0.00   0.0
#>          total_sum_abundance    0.00   0.0
#>                summarise_pca    0.94  33.5
#>              summarise_final    0.80  28.5
#>                        total    2.81 100.0
#> ✔ Creating final QC dataset... [850ms]
#> 
#> ℹ 'Omics QC Process Completed
#> ✔ 'Omics QC Process Completed [17ms]
```

``` r

summary(mydata)
#> Omiprep Object Summary
#> --------------------------
#> Samples      : 100
#> Features     : 141
#> Data Layers  : 2
#> Layer Names  : input, qc
#> 
#> Sample Summary Layers : input, qc
#> Feature Summary Layers: input, qc
#> 
#> Sample Annotation (metadata):
#>   Columns: 40
#>   Names  : sample_id, WellID, PlateID, OSICategory, OSISummary, OSITimeToCentrifugation, OSIPreparationTemperature, IndexPlate, SampleType, DataAnalysisRefID, AssayType, Panel, SoftwareVersion, SoftwareName, PanelDataArchiveVersion, PreProcessingVersion, PreProcessingSoftware, InstrumentType, BlockQCFail, RunID, ExperimentName, RunIdentifier, InstrumentID, LibraryNumber, SampleIndexVersion, Reads, Included, PreProcessingRunTimestamp, AssayCategory, AssaySystematicEffect, BlockSystematicEffect, Log2CountFrac, MedianLog2CountFrac, ExtNormCountMedian, MedianExtNormCountMedian, SampleQC_n_warn, SampleQC_n_fail, SampleQC_any_fail, reason_excluded, excluded
#> 
#> Feature Annotation (metadata):
#>   Columns: 41
#>   Names  : feature_id, UniProt, Assay, Block, Normalization, InterCV, SampleBlockQCWarn, SampleBlockQCFail, AssayQCWarn, AssayQC, SampleType, DataAnalysisRefID, AssayType, Panel, SoftwareVersion, SoftwareName, PanelDataArchiveVersion, PreProcessingVersion, PreProcessingSoftware, InstrumentType, BlockQCFail, RunID, ExperimentName, RunIdentifier, InstrumentID, LibraryNumber, SampleIndexVersion, Reads, Included, PreProcessingRunTimestamp, AssayCategory, AssaySystematicEffect, BlockSystematicEffect, Log2CountFrac, MedianLog2CountFrac, ExtNormCountMedian, MedianExtNormCountMedian, AssayQC_n_warn, AssayQC_n_fail, reason_excluded, excluded
#> 
#> Exclusion Codes Summary:
#> 
#>   Sample Exclusions:
#> Exclusion | Count
#> -----------------
#> user_excluded                     | 0
#> extreme_sample_missingness        | 0
#> user_defined_sample_missingness   | 0
#> user_defined_sample_totalpeakarea | 0
#> user_defined_sample_pca_outlier   | 3
#> 
#>   Feature Exclusions:
#> Exclusion | Count
#> -----------------
#> user_excluded                    | 0
#> extreme_feature_missingness      | 2
#> user_defined_feature_missingness | 0
#> user_defined_feature_skewness    | 0
```

The exclusion summary shows the two assays Olink excluded (removed for
missingness) and the outlier samples found by PCA. The assays removed
for LOD are not listed, as they were dropped before the object was
built.
