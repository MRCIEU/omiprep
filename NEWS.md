# omiprep 1.0.0

## New features

* `simulate_omics()` generates synthetic omics data sets with known structure,
  missingness and planted artefacts, for testing and benchmarking.

## Breaking changes

* `quality_control(total_sum_abundance_sd)` now defaults to `NULL`, so samples
  are no longer filtered on total sum abundance unless requested. This filter
  is designed for mass spectrometry data and is not recommended for NMR or
  affinity-based proteomics platforms. To restore the previous behaviour, set
  `total_sum_abundance_sd = 5`.

## Improvements

* Parallel processing reuses one socket cluster across a whole
  `quality_control()` run on Windows, and respects `SLURM_CPUS_PER_TASK`.
* `tree_and_independent_features(fast = TRUE)` documentation now states that
  it assumes values are missing because they fall below the limit of detection.
* `pc_and_outliers()` gives an informative error when too few samples or
  features remain after filtering.
* `feature_describe()` returns a stable set of columns regardless of data size.

## Bug fixes

* `total_sum_abundance()` no longer fails when only one complete feature remains.
* Report generation resolves file paths correctly and gives clearer errors for
  missing LaTeX dependencies.
* Fixed `Omiprep` class defaults that broke the pkgdown build.

# omiprep 0.9.0

First public, peer-review release. `omiprep` is the successor to **metaboprep**,
generalised from Nightingale/Metabolon metabolomics to mixed metabolomics and
proteomics platforms.

## Release

* 2026-06-26: Version 0.9.0 formally released as a pre-release on GitHub.
* Archived on Zenodo with a package DOI:
  [10.5281/zenodo.20941283](https://doi.org/10.5281/zenodo.20941283)
  (concept DOI, resolves to the latest version).

## Data import

* Unified readers into a single `Omiprep` object: `read_metabolon()` (v1.1, v1.2,
  and v2 multi-tab formats), `read_nightingale()` (single- and multi-sheet
  formats), `read_olink()`, and `read_somalogic()`.
* Synthetic example datasets bundled for the Metabolon and Nightingale formats.

## Quality control

* `quality_control()` orchestrates sample/feature missingness filtering,
  total-sum-abundance outliers, PC-based sample outliers, feature-tree reduction,
  and winsorisation, recording all exclusions on the object.
* Building blocks exported individually: `missingness()`, `outlier_detection()`,
  `pc_and_outliers()`, `total_sum_abundance()`, `tree_and_independent_features()`,
  `feature_summary()`, `sample_summary()`, `summarise()`.

## Normalisation & layers

* `batch_normalise()` for platform / run-mode batch normalisation.
* Multi-layer `Omiprep@data` array with `add_layer()`.

## Reporting & export

* `generate_report()` renders HTML/PDF QC reports
  (`available_report_templates()`).
* `export_omiprep()`, `export_metaboanalyst()`, and `export_comets()` for
  downstream tools.
* `shiny_app()` interactive explorer.

## Compatibility

* `run_metaboprep1()` preserves the original metaboprep workflow.

## Update log

Dated changes made since the 0.9.0 release.

* 2026-12-03: `read_olink()` now reads Olink Explore HT (parquet) exports.
  Columns are placed in the sample or feature tables by how they vary, with
  true sample x assay columns returned as `measurement_metadata`. `SampleQC` and
  `AssayQC` flags are summarised, and all non-`SAMPLE` types are treated as
  controls (with plate-tagged IDs when repeated across plates). Duplicated
  sample x assay pairs now raise an error. New arguments: `value_col`,
  `keep_internal_controls`, `verbose`.

* 2026-12-03: New example dataset `olink_v2_example.txt`, a synthetic Olink
  Explore HT export (100 samples, 150 assays, 5 plates, with sample, negative
  and plate controls, internal control assays, QC flags and planted QC
  problems). The Olink vignette now uses it to demonstrate import, a
  limit-of-detection check with `OlinkAnalyze::olink_lod()`, and QC.

* 2026-12-03: `read_olink()` also accepts Olink long-format data already in
  memory (e.g. from `OlinkAnalyze::read_NPX()` or `olink_lod()`), so values can
  be modified, such as setting below-LOD values to `NA`, before import. The
  Olink vignette shows this as an alternative LOD route.
