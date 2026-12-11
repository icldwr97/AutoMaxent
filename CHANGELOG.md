# AutoMaxent v2.0 (fork icldwr97/AutoMaxent)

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

A before-and-after comparison of the first four fixes on the same data and seed gave identical AICc for every model and a changed AICc for the null model only (analysis repository, `checks/bugfix_check/`).

## New optional sections (`# NEW`)

| File | What it adds | Used by `Auto_maxent()`? |
|---|---|---|
| `Block_evaluation.R` | Four spatial blocks (median latitude, then median longitude); each held out in turn; AUC, Boyce and TSS per block | Yes, with `block_eval = TRUE` (default `FALSE`) |
| `Block_environment.R` | Environmental similarity between blocks: overlap of background climate (env_D) and occupancy-corrected niche overlap of presences (niche_D) in the space of two principal components | Not yet |
| `Null_surrogates.R` | Fake covariates: multivariate IAAFT surrogates that keep each layer's distribution, spatial autocorrelation and cross-correlation; dissimilarity checks against the real layers | Not yet |
| `Null_displacement.R` | Rigid displacement, short shifts and jitter of the records; scoring of any point set with fixed MaxEnt settings; response curves | Not yet |
| `Null_location_effort.R` | Location-only covariates (longitude, latitude) and the target-group (recording-effort) model | Not yet |

The functions marked "not yet" are standalone. They will be connected to `Auto_maxent()` as further optional arguments, off by default, before the `v2.0` tag.
