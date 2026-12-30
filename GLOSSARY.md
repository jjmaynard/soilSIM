# soilSIM

Simulating soil properties and combining estimates from several soil
data products under uncertainty.

## Language

**Fusion run**: One request to combine a prior with a likelihood for one
or more soil properties, over one area and one or more depth windows.
*Avoid*: fusion workflow, pipeline run

**Data source**: A soil data product that can supply a prior or a
likelihood, such as SSURGO or SOLUS100. *Avoid*: provider, backend

**Prior**: The belief about a property before the likelihood is applied.
In raster fusion it comes from SSURGO. *Avoid*: SSURGO estimate (when
the source does not matter)

**Likelihood**: The independent evidence combined with the prior. In
raster fusion it comes from SOLUS100. *Avoid*: SOLUS estimate (when the
source does not matter)

**Posterior**: The belief about a property that results from combining a
prior with a likelihood. *Avoid*: fused result

**Raw draws**: The individual simulated values behind a prior, as
opposed to their percentile summary.

**Composition group**: Properties that must be fused together because
their values are parts of one whole, such as sand, silt and clay.
*Avoid*: texture group (for the general concept)

**Depth window**: The top and bottom depth, from the ground surface,
that a value summarizes. *Avoid*: depth slice, depth interval
