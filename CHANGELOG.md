# AutoMaxent v2.0.3 (fork icldwr97/AutoMaxent)

This fork of [BioDivHealth/AutoMaxent](https://github.com/BioDivHealth/AutoMaxent) by Gonzalo Albaladejo keeps the original code and makes two kinds of change, each labelled where it occurs:

- `# FIX`: a minimal correction to the original code;
- `# NEW`: an added, optional section. With the new options left at their defaults, `Auto_maxent()` behaves as the original, apart from the fixes.

The analyses that use these additions (null tests on virtual and real species, figures and the manuscript) are kept in a separate repository, [icldwr97/automaxent-null-tests](https://github.com/icldwr97/automaxent-null-tests).

## Fixes (`# FIX`)

| Commit | File | Problem | Change |
|---|---|---|---|
| 89af069 | `auto_MaxEnt.R` (6.1.2) | `mod.dat[-c(obs_index_null==1),]` turned a logical vector into 0 and -1, so only the first row was removed and the null model's background contained its own presences | Select with `mod.dat[obs_index_null==0,]` |
| b079d4d | `auto_MaxEnt.R` (three places) | `raw_preds` was defined only when background predictions did not sum exactly to 1, so AICc could use a stale or undefined object | Always rescale `raw_preds` |
| c0075a3 | `auto_MaxEnt.R` | Model folders were built with `paste(..., sep = "\\")`, invalid on macOS and Linux | `file.path()` |
| b9e44a5 | `BackgroundPOINTS.R` | `install.packages()` was called on every run, which stops a script without a CRAN mirror | Install only missing packages |
| faebf7c | `auto_MaxEnt.R` (section 2) | Background points were drawn before `seed.r` was set, so identical calls gave different models | `set.seed(seed.r)` before background sampling |
| v2.0.1 | `Block_evaluation.R`, `Null_displacement.R` | With a single covariate, `x[train, ]` dropped the one-column table to a vector and `dismo::maxent()` stopped with an error | `drop = FALSE` in the five row selections |

A before-and-after comparison of the first four fixes on the same data and seed gave identical AICc for every model and a changed AICc for the null model only (analysis repository, `checks/bugfix_check/`).

## New optional sections (`# NEW`)

| File | What it adds | Used by `Auto_maxent()`? |
|---|---|---|
| `Block_evaluation.R` | Four spatial blocks (median latitude, then median longitude); each held out in turn; AUC, Boyce and TSS per block | Yes, with `block_eval = TRUE` (default `FALSE`) |
| `Block_environment.R` | Environmental similarity between blocks: overlap of background climate (env_D) and occupancy-corrected niche overlap of presences (niche_D) in the space of two principal components | Through `null_eval` (via `Null_tests.R`) |
| `Null_surrogates.R` | Fake covariates: multivariate IAAFT surrogates that keep each layer's distribution, spatial autocorrelation and cross-correlation; dissimilarity checks against the real layers | Through `null_eval` |
| `Null_displacement.R` | Rigid displacement, short shifts and jitter of the records; scoring of any point set with fixed MaxEnt settings; response curves | Through `null_eval` |
| `Null_location_effort.R` | Location-only covariates (longitude, latitude) and the target-group (recording-effort) model | Through `null_eval` |
| `Null_tests.R` | `null_tests()`: the whole ladder on the best model by AICc: fake layers (drawn until 19 usable sets are scored), location only, short moves (5, 25 and 100 km) and, if records of a target group are given, the target group; returns a summary table with one row per score | Yes, with `null_eval = TRUE` (default `FALSE`) and optionally `null_group` |
| `Null_tests.R` (v2.0.2) | `record_clustering()`: an optional check of how clustered the records are (median nearest-neighbour distance of the records over that of an equal number of background points). Below the cut-off the fake-layer result is flagged as uninformative, because clustered records let fake layers score almost as well as real ones. Provisional cut-off 0.27, from virtual species over Europe (analysis repository, `checks/clustering_check/`) | Yes, with `null_eval = TRUE` and `null_clustering = 0.27` (default `NULL`, no check) |
| `Geography_check.R` (v2.0.3) | `geography_check()`: the climate model against spatial interpolation of the records (the same MaxEnt settings on longitude and latitude only). Scores both on the same four spatial blocks, maps both, reports the rank correlation between the two maps, and prints a plain warning when climate does no better than interpolation. `plot_geography_check()` draws the two maps side by side with the records. A quick, routine version of the location-only null (a few MaxEnt fits). Against a European herp atlas, interpolation predicted unsampled cells about as well as climate, and climate helped only for some species beyond the records (analysis repository, design note section 8.7) | Yes, with `geo_check = TRUE` (default `FALSE`) |

All the new files must be sourced with the original ones. With `null_eval = TRUE`, `Auto_maxent()` also turns on `block_eval` and adds `null.tests` to its return object:

- `summary`: for each score (AUC and Boyce, random split and blocks), the real value, the 95th percentile over fake layers, the margin and its *p*-value, the location-only value and the difference, and the loss when the records are moved 100 km;
- `target_group`: the group model's AUC at the species' records against the species model's own AUC (if `null_group` is given);
- `scores`, `block_env`: every scoring, and the environmental overlap of the blocks.
- `clustering` (v2.0.2, if `null_clustering` is given): the clustering index, the cut-off, and `informative` (FALSE = do not act on the fake-layer result).

How to read the summary (analysis repository, design note sections 3.5–3.6): a model with environmental signal has a positive block-AUC margin, a positive `env_minus_loc` for block AUC, a species AUC above the group AUC, and loses block AUC when moved. The random-split Boyce index, on which `use.boyce` filters, is high for almost every model and is not informative here. The tests add about 50 MaxEnt fits, each also refitted on four blocks.

With `geo_check = TRUE` (v2.0.3), `Auto_maxent()` also turns on `block_eval` and adds `geography` to its return object: the median spatial-block AUC of the climate and interpolation models and their difference (`climate_gain`), the rank correlation between the two maps (`map_correlation`), `interpolation_as_good` (TRUE when the climate model does no better than interpolation), the warning text, and both maps. Spatial blocks hold out whole quarters of the study area, so interpolation must predict into areas without records; the check is therefore strict with interpolation, and a warning means the climate model could not beat it even there.

```r
fit <- Auto_maxent(presence_dat = records, predictors = layers, geo_check = TRUE)
plot_geography_check(fit$geography, file = "geography_check.png")
```

Example of the null tests:

```r
fit <- Auto_maxent(presence_dat = records, predictors = layers,
                   null_eval = TRUE, null_group = group_records)
fit$null.tests$summary
```
