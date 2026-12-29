# Monte Carlo Simulation Engine

Correlated Monte Carlo simulation of soil properties per horizon: each
property's `_l/_r/_h` triplet is fitted to a distribution family (via
`core-distributions.R`'s
[`fit_percentile_triplet()`](https://jjmaynard.github.io/soilSIM/reference/fit_percentile_triplet.md)),
properties are joined by a Gaussian (Cholesky) copula, and the
sand/silt/clay texture composition is handled through an ILR
reparameterization. Exported entry points:
[`simulate_monte_carlo()`](https://jjmaynard.github.io/soilSIM/reference/simulate_monte_carlo.md)
and
[`default_monte_carlo_config()`](https://jjmaynard.github.io/soilSIM/reference/default_monte_carlo_config.md);
every other function in this file is an internal step of that pipeline.
