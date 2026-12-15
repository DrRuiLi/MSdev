# Interactive spectra stacked by collision energy

Plotly twin of `plot_Spectra_CE`. One stem trace per collision energy.
Hover shows m/z and intensity. Not exported, matching `plot_Spectra_CE`.

## Usage

``` r
plotly_Spectra_CE(sp, minProp = 0.3, ppm = 5)
```

## Arguments

- sp:

  A `Spectra` object.

- minProp:

  Passed to `combineSpectra_groupby_ce`.

- ppm:

  Passed to `combineSpectra_groupby_ce`.

## Value

A plotly object.
