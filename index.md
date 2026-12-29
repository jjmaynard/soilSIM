# soilSIM

![](reference/figures/soilSIM.png)

`soilSIM` is a data-source-agnostic framework for simulating soil
properties and fusing estimates from multiple soil data products under
uncertainty. Its core statistical machinery - percentile-triplet and
arbitrary-percentile distribution fitting, correlated Monte Carlo
simulation (including compositional texture handling via isometric
log-ratio transforms), Gaussian-process depth-trend modeling, and
Bayesian updating/fusion in both scalar and raster-native forms - is
designed to work on any low/representative/high triplet or
prior/likelihood pair, regardless of where the numbers came from.

`soilSIM` ships with two concrete data-source **adapters**, SSURGO and
SOLUS100, wired into the fusion pipeline as prior and likelihood sources
respectively. The architecture is deliberately split this way so future
data sources (e.g. HWSD, SoilGrids) can plug in as new adapters that
reuse the same simulation/fusion core rather than duplicating it. See
`vignette("architecture-overview")` for the full picture.

## Installation

`soilSIM` is not on CRAN. Install the development version from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("jjmaynard/soilSIM")
```

## Quick example

The core building block is a percentile-triplet fit: given a
low/representative/high estimate for a soil property (the shape SSURGO
tabular data ships in), fit a distribution and sample from it.

``` r

library(soilSIM)

clay_fit <- fit_percentile_triplet(l = 12, r = 22, h = 34, family = "normal")
quantile_from_fit(u = c(0.05, 0.5, 0.95), family = clay_fit$family, fit = clay_fit$fit)
#> [1] 11 22 33
```

That single fit is the unit
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
scales up into a full, cross-property-correlated Monte Carlo simulation
across every horizon in a real SSURGO dataset - see
[`vignette("getting-started-monte-carlo")`](https://jjmaynard.github.io/soilSIM/articles/getting-started-monte-carlo.md)
for the end-to-end pipeline against a real area of interest. Several
top-level orchestrators used by the vignettes (for example
[`run_fusion()`](https://jjmaynard.github.io/soilSIM/reference/run_fusion.md)
and
[`fetch_ssurgo_data()`](https://jjmaynard.github.io/soilSIM/reference/fetch_ssurgo_data.md))
are internal rather than exported; call them as
`soilSIM:::run_fusion()`.

## Learn more

- **Get Started**:
  [`vignette("getting-started-monte-carlo")`](https://jjmaynard.github.io/soilSIM/articles/getting-started-monte-carlo.md)
  walks through the full tabular pipeline (acquisition -\> infilling -\>
  Monte Carlo -\> statistics -\> GP depth trends) against real SSURGO
  data. Further vignettes cover profile and depth simulation, available
  water storage via Van Genuchten/ROSETTA, multi-source raster fusion
  (SSURGO x SOLUS100), per-pixel fused ensembles, and
  function-by-function tours of each subsystem.
- **Function reference**: grouped by pipeline area (data acquisition,
  statistics and diagnostics, distribution fitting, Monte Carlo, GP
  modeling, profile and depth simulation, available water storage,
  Bayesian and raster fusion, S3 result classes, and utilities) rather
  than a flat alphabetical list; helpers that are not exported are
  listed separately as internal.
- **Architecture articles**: a deeper dive into each functional area’s
  internal design, call graphs, and known limitations, for anyone
  extending the package (e.g. adding a new data-source adapter).

## License

MIT (c) Jonathan Maynard - see
[LICENSE.md](https://jjmaynard.github.io/soilSIM/LICENSE.md).
