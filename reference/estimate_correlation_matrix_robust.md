# Estimate a correlation matrix robustly from data, with grouped and global fallbacks

Computes [`Hmisc::rcorr()`](https://rdrr.io/pkg/Hmisc/man/rcorr.html)
Pearson correlations per group when the group has more than
`min_group_n` complete observations, else falls back; forces symmetry;
repairs non-positive-definite matrices via
[`Matrix::nearPD()`](https://rdrr.io/pkg/Matrix/man/nearPD.html) (this
function has its own
[`chol()`](https://rdrr.io/r/base/chol.html)/`nearPD()` repair and does
not call
[`ensure_positive_definite_matrix()`](https://jjmaynard.github.io/soilSIM/reference/ensure_positive_definite_matrix.md)).
When `group_var` is supplied, each qualifying group's matrix is combined
into a single size-weighted average, so stratification information is
folded into the one correlation matrix used for the whole run.

## Usage

``` r
estimate_correlation_matrix_robust(
  data,
  group_var = NULL,
  min_group_n = 5,
  global_fallback = NULL,
  group_fallback_matrices = NULL,
  global_fallback_method = "global_fallback"
)
```

## Arguments

- data:

  A data frame of numeric property columns (one row per horizon),
  optionally with a grouping column named by `group_var`.

- group_var:

  Optional column name to stratify by (e.g. `"genhz"`).

- min_group_n:

  Minimum complete-observation count required to trust a group's (or the
  pooled data's) empirical correlation over the fallback.

- global_fallback:

  Optional fallback correlation matrix; defaults to the identity matrix
  over the numeric columns found in `data`.

- group_fallback_matrices:

  Optional named list of correlation matrices, keyed by `group_var`
  value, used in place of dropping a group that fails to meet
  `min_group_n` (when this is `NULL`, such a group is dropped). A
  substituted group contributes to the same sample-size-weighted
  combination as successfully-estimated groups, with nominal weight
  `n_obs = min_group_n` (these matrices carry no sample-size metadata,
  so `min_group_n` is used as a stand-in weight; any single successful
  empirical group outweighs one substituted group). A group with no
  empirical result AND no matching entry here is dropped.

- global_fallback_method:

  Label for the final-tier `method` when `global_fallback` is used
  because no group (empirical or substituted) and no pooled fit
  succeeded. Defaults to `"global_fallback"`; callers supplying a
  non-identity `global_fallback` (e.g. a KSSL-derived prior) override
  this so the returned `method` distinguishes "genuinely uninformative"
  from "a real borrowed prior" (the engine passes
  `"kssl_global_fallback"`).

## Value

`list(matrix=, method=, n_obs=)`. `method` is one of
`"empirical_grouped"`, `"kssl_fallback_grouped"`,
`"empirical_grouped_kssl_blended"` (grouped path; `n_obs` is then the
per-group weight vector), `"empirical_pooled"` (`n_obs` is the number of
complete rows), or `global_fallback_method`'s value (`"global_fallback"`
by default; `n_obs = 0`). The two `kssl_*`-named values are generic
outcomes of any `group_fallback_matrices` use, not KSSL-specific logic
in this function.
