# Targeted MS1 peak detection from mz/rt windows

Build a centWave `roiList` from a table of `mz` and `rt` (seconds) and
run
[`xcmsProcessingMS1`](https://drruili.github.io/MSdev/reference/xcmsProcessingMS1.md).
Each ROI stores `mzmin`, `mzmax`, `rtmin`, and `rtmax`. xcms 4.12.1 maps
those retention times to scan indices inside each file.

This requires the local xcms 4.12.1 that accepts retention-time ROIs
(`lirui_r462`, commit `c92a6a8`). Stock xcms 4.8.0 rejects an ROI that
has no `scmin`/`scmax`.

An empty target table returns `xcms.xcms` unchanged. An empty `roiList`
would make centWave detect peaks without targets.

## Usage

``` r
xcmsProcessingMS1.targeted(
  xcms.xcms,
  mzrt,
  ppm = 10,
  rt_tol = 30,
  ion_mode = NA,
  xcms_param = list(findChromPeaks = xcms::CentWaveParam(), groupChromPeaks =
    xcms::PeakDensityParam(sampleGroups = "A")),
  adjustRT = TRUE,
  chromPeaks_fix_mz_ppm = NULL,
  mergeNeighboringPeaks = FALSE,
  BPPARAM = BiocParallel::SnowParam(workers = max(1L, floor(parallel::detectCores()/3)),
    progressbar = TRUE),
  ...
)
```

## Arguments

- xcms.xcms:

  `XcmsExperiment` (or another object accepted by `xcmsProcessingMS1`).

- mzrt:

  matrix or data.frame with columns `mz` and `rt`.

- ppm:

  numeric, ppm tolerance for the m/z window.

- rt_tol:

  numeric, retention-time tolerance in seconds.

- ion_mode:

  passed to `xcmsProcessingMS1`. `NA` asks that function to infer a
  single polarity.

- xcms_param:

  list with `findChromPeaks` (`CentWaveParam` or `CentWavePredIsoParam`)
  and `groupChromPeaks`. `roiList` on `findChromPeaks` is replaced.
  Other slots, including `maxIso`, are kept.

- adjustRT:

  logical, passed to `xcmsProcessingMS1`.

- chromPeaks_fix_mz_ppm:

  passed to `xcmsProcessingMS1`.

- mergeNeighboringPeaks:

  logical. Default `FALSE`: the ROI already bounds the search.

- BPPARAM:

  BiocParallel backend passed to `xcmsProcessingMS1`.

- ...:

  passed to `xcmsProcessingMS1`.

## Value

The object returned by `xcmsProcessingMS1`, or `xcms.xcms` when `mzrt`
has no finite targets.
