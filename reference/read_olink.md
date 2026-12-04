# Read and Process Olink NPX Data File

This function reads and processes an Olink NPX file in long format. It
supports \`.csv\`, \`.xls\`, \`.xlsx\`, \`.txt\`, \`.zip\`, and
\`.parquet\` formats, using Olink's own OlinkAnalyze::read_NPX()
function, and returns a omiprep object or a list of matrices and
metadata frames for further analysis.

## Usage

``` r
read_olink(
  filepath,
  return_Omiprep = FALSE,
  value_col = "NPX",
  keep_internal_controls = FALSE,
  verbose = TRUE
)
```

## Arguments

- filepath:

  A string specifying the path to the Olink NPX file, or a data frame of
  Olink long-format data already in memory (e.g. from
  \`OlinkAnalyze::read_NPX()\`, \`OlinkAnalyze::clean_npx()\` or
  \`OlinkAnalyze::olink_lod()\`), which is then processed in the same
  way.

- return_Omiprep:

  logical, if TRUE return a Omiprep object, if FALSE (default) return a
  list.

- value_col:

  character, the column holding the values for the data matrix. Default
  \`"NPX"\`, Olink's final value, which is what most analyses should
  use. Explore exports also carry the intermediate steps: \`"ExtNPX"\`
  (extension-control normalized, not plate adjusted) and
  \`"PCNormalizedNPX"\` (plate-control normalized). The
  \`Normalization\` column (placed in \`features\`) records how \`NPX\`
  was derived: for \`"Plate control"\`, \`NPX\` equals
  \`PCNormalizedNPX\`; for \`"Intensity"\`, \`NPX\` has additionally
  been intensity normalized across plates, so it should not be
  batch-normalized by plate again (e.g. with
  [`batch_normalise`](https://mrcieu.github.io/omiprep/reference/batch_normalise.md)).
  Assays with \`Normalization == "EXCLUDED"\` failed Olink's assay QC.

- keep_internal_controls:

  logical, if FALSE (default) and the file has an \`AssayType\` column,
  only \`AssayType == "assay"\` rows are kept, dropping Olink's internal
  control assays (incubation, extension, amplification controls).

- verbose:

  logical, if TRUE (default) report where each Olink column was placed.

## Value

Omiprep object or a named list with the following elements:

- data:

  A matrix of \`value_col\` values with \`SampleID\` as rows and
  \`OlinkID\` as columns, containing only sample data.

- samples:

  A \`data.frame\` of sample metadata, one row per sample (see Details).

- features:

  A \`data.frame\` of assay metadata, one row per assay (see Details).

- controls:

  A matrix of values for control samples (all non-\`"SAMPLE"\` sample
  types).

- control_metadata:

  A \`data.frame\` containing metadata for control samples.

- measurement_metadata:

  A long \`data.frame\` (\`sample_id\`, \`feature_id\`, ...) of the
  columns that vary by sample x assay and so cannot be stored in the
  sample or feature tables, e.g. \`Count\` or \`ExtNPX\` in Explore
  exports.

## Details

The function checks whether the input data is in long format by
verifying the presence of duplicate \`SampleID\` values. It accommodates
two variants of Olink files:

- Files with a \`Sample_Type\`/\`SampleType\` column: \`"SAMPLE"\` rows
  are samples and every other type (\`"SAMPLE_CONTROL"\`,
  \`"NEGATIVE_CONTROL"\`, \`"PLATE_CONTROL"\`, ...) is a control.

- Files that use the \`SampleID\` column to label control samples (e.g.,
  entries containing \`"CONTROL"\`).

Columns are placed by how they vary across the real samples: columns
constant within each assay go to \`features\`, columns constant within
each sample go to \`samples\`, columns constant across the whole run go
to both, and the remainder (true sample x assay values) go to
\`measurement_metadata\`.

Olink QC flags get fixed treatment. \`QC_Warning\` (older exports) is
summarised per sample into \`qc_n_warnings\` and \`qc_any_warning\`.
\`SampleQC\` is summarised per sample into \`SampleQC_n_warn\`,
\`SampleQC_n_fail\` and \`SampleQC_any_fail\`. \`AssayQC\` is summarised
per assay into \`AssayQC_n_warn\` and \`AssayQC_n_fail\` (and kept as-is
in \`features\` when constant within assay). \`NA\` flags are not
counted. The literal string \`"NA"\` that \`read_NPX()\` returns is
converted to a real \`NA\`.

Control samples whose \`SampleID\` repeats across plates (common in
Explore exports) are given unique ids of the form
\`\<SampleID\>\_plate\<k\>\`; the original id is kept in
\`control_metadata\$original_sample_id\`. A real sample measured more
than once for the same assay is an error.

If neither file variant is detected, the function stops with an error
indicating that the data is likely not from Olink.

## Examples

``` r
if (FALSE) { # \dontrun{
  filepath <- system.file("extdata", "olink_v1_example.txt", package = "omiprep")
  olink_data <- read_olink(filepath)
} # }
```
