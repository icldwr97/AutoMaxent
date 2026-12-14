##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#  NEW: the null tests, run on one fitted model                 #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why: the pipeline's own scores (random-split AUC and Boyce index) are high
# even for models with no environmental signal. These tests ask four plainer
# questions of the best model that Auto_maxent() selected:
#
#   1. Fake layers (null A): does the model beat random covariates that keep
#      the real layers' spatial structure? (Null_surrogates.R)
#   2. Location only (null C): does the environment beat longitude and
#      latitude alone? (Null_location_effort.R)
#   3. Target group (null D): does the species model beat a model of where
#      related species are recorded? Needs records of the group.
#      (Null_location_effort.R)
#   4. Short moves (null B): does the score fall when the records are moved
#      a few kilometres? A flat curve means a model reading only broad
#      gradients. (Null_displacement.R)
#
# NEW (v2.0.2), optional: a record-clustering check. When the records sit in
# a few clusters, fake layers with the right spatial pattern score almost as
# well as the real ones, so the fake-layer test can no longer tell them apart
# (analysis repository, design note sections 3.7 and 3.8). The check reports
# a clustering index: the median distance from each record to its nearest
# neighbour, divided by the same for an equal number of background points
# (median of 20 draws). Near 1 = as spread as the background; low = clustered.
# Below the cut-off, the fake-layer result is flagged as uninformative.
# The suggested cut-off, 0.27, comes from virtual species over Europe
# (checks/clustering_check/ in the analysis repository); treat it as provisional.
#
# Every candidate is refitted with the same MaxEnt settings and scored in the
# same way (score_point_set()), so the scores are directly comparable.
#
# Called by Auto_maxent(null_tests = TRUE), or directly on its return object.
# Needs the other Functions/ files to be sourced, and coordinates in
# longitude / latitude (EPSG:4326).
#
# Tested in the analysis repository icldwr97/automaxent-null-tests
# (scripts 05-10, design note sections 3.5 and 3.6).


null_tests <- function(fit, # [list] the return object of Auto_maxent(..., block_eval = TRUE, return.all = TRUE)
                       predictors, # [SpatRaster] the predictor layers (at least the selected variables)
                       group_xy = NULL, # [matrix] optional: longitude / latitude of target-group records (the species excluded). NULL skips null D
                       n_fake = 19, # [NUMERIC] usable fake-layer sets to score (19 is the fewest that allow p = 0.05)
                       n_real = 3, # [NUMERIC] repeat scorings of the real and location-only layers
                       distances = c(5, 25, 100), # [NUMERIC] distances (km) for the short moves
                       n_shift = 3, # [NUMERIC] sets per distance and kind of move
                       mantel_cutoff = 0.3, # [NUMERIC] fake sets more similar to the real layers than this are not used
                       seed = 1, # [NUMERIC] seed for the fake layers, splits and moves
                       clustering_cutoff = NULL # [NUMERIC] NEW (v2.0.2): optional cut-off for the record-clustering check (e.g. 0.27). NULL skips the check
                       ){

  set.seed(seed)

  # 1. What the tests need from the fit ----
  if(is.null(fit$block.groups)) stop("null_tests() needs the fit to be run with block_eval = TRUE")

  # The settings of the best model by AICc (the first model if there was no selection)
  best_id   <- if(!is.null(fit$AICc)) fit$AICc$model.id[1] else names(fit$ARGS)[1]
  best_args <- fit$ARGS[[best_id]]

  real_layers <- predictors[[fit$variables]]

  is_p  <- fit$block.groups$presence == 1
  p_xy  <- as.matrix(fit$block.groups[is_p, c("X", "Y")])
  bg_xy <- as.matrix(fit$block.groups[!is_p, c("X", "Y")])

  values_at <- function(layers, xy) {
    terra::extract(layers, data.frame(x = xy[, 1], y = xy[, 2]))[, names(layers), drop = FALSE]
  }
  real_bg <- values_at(real_layers, bg_xy)
  real_p  <- values_at(real_layers, p_xy)

  blocks   <- spatial_blocks(xy = rbind(p_xy, bg_xy), presence = c(rep(1, nrow(p_xy)), rep(0, nrow(bg_xy))))
  p_block  <- blocks[1:nrow(p_xy)]
  bg_block <- blocks[-(1:nrow(p_xy))]

  work_dir <- file.path(tempdir(), paste0("null_tests_", sample(1e6, 1)))
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)

  scores <- list()
  add_scores <- function(s, test, set, distance = NA, mantel_r = NA) {
    scores[[length(scores) + 1]] <<- data.frame(t(s), test = test, set = set, distance = distance, mantel_r = mantel_r)
  }

  # 2. Real layers and location only (null C) ----
  loc_layers <- location_layers(real_layers[[1]])
  loc_bg     <- values_at(loc_layers, bg_xy)

  for(i in 1:n_real){
    add_scores(score_point_set(p_xy, bg_xy, real_bg, real_layers, best_args, work_dir), "real", i, distance = 0)
    add_scores(score_point_set(p_xy, bg_xy, loc_bg, loc_layers, best_args, work_dir), "location only", i)
  }
  print("Null tests: real and location-only scores done")

  # 3. Fake layers (null A), with the environment of each block ----
  block_env <- list(block_environment(real_p, real_bg, p_block, bg_block) %>% mutate(layers = "real", set = 0))

  # Sets too similar to the real layers (Mantel r above the cutoff) are not
  # used, so sets are drawn until n_fake usable ones are scored (at most 3 x n_fake draws)
  n_usable <- 0
  i <- 0
  while(n_usable < n_fake & i < 3 * n_fake){
    i <- i + 1
    fake_layers <- iaaft_surrogates(real_layers, n_iter = 30, aggregate_factor = 4, seed = seed * 1000 + i)
    checks      <- surrogate_checks(real_layers, fake_layers, p_xy)
    if(checks$mantel_r > mantel_cutoff) next
    n_usable    <- n_usable + 1
    fake_bg     <- values_at(fake_layers, bg_xy)

    add_scores(score_point_set(p_xy, bg_xy, fake_bg, fake_layers, best_args, work_dir), "fake layers", i,
               mantel_r = checks$mantel_r)
    block_env[[n_usable + 1]] <- block_environment(values_at(fake_layers, p_xy), fake_bg, p_block, bg_block) %>%
      mutate(layers = "fake", set = i)
  }
  print(paste("Null tests: fake layers done,", n_usable, "usable sets of", i, "drawn"))

  # 4. Short moves (null B) ----
  # A rigid shift of a coastal species may find no direction that keeps most
  # of its records on land; that set is skipped and counted
  valid <- real_layers[[1]]
  rigid_skipped <- 0

  for(d in distances){
    for(i in 1:n_shift){
      shifted  <- tryCatch(shift_points(p_xy, valid, distance_km = d), error = function(e) NULL)
      jittered <- jitter_points(p_xy, valid, distance_km = d)

      if(!is.null(shifted)){
        add_scores(score_point_set(shifted$xy, bg_xy, real_bg, real_layers, best_args, work_dir), "rigid shift", i, distance = d)
      }else{
        rigid_skipped <- rigid_skipped + 1
      }
      add_scores(score_point_set(jittered$xy, bg_xy, real_bg, real_layers, best_args, work_dir), "jitter", i, distance = d)
    }
  }
  print("Null tests: short moves done")

  # 5. Target group (null D), if its records were given ----
  group <- NULL
  if(!is.null(group_xy)){
    species_model <- fit_full_model(p_xy, real_bg, real_layers, best_args, work_dir)
    species_bg    <- dismo::predict(species_model, real_bg)
    group         <- group_scores(p_xy = p_xy, group_xy = as.matrix(group_xy), bg_env = real_bg, predictors = real_layers,
                                  args = best_args, path_root = work_dir, species_pred_bg = species_bg)$scores
    print("Null tests: target group done")
  }

  # 5b. NEW (v2.0.2): record-clustering check, if a cut-off was given ----
  clustering <- NULL
  if(!is.null(clustering_cutoff)){
    clustering <- record_clustering(p_xy, bg_xy, cutoff = clustering_cutoff)
    if(!clustering$informative){
      print(paste0("Null tests: records are clustered (index ", round(clustering$index, 2),
                   ", below ", clustering_cutoff, "); the fake-layer result is uninformative"))
    }
  }

  unlink(work_dir, recursive = TRUE, force = TRUE)

  # 6. Summary: one row per score ----
  scores    <- do.call(rbind, scores)
  block_env <- do.call(rbind, block_env)
  metrics   <- c("random.AUC", "block.AUC", "random.Boyce", "block.Boyce")

  real_s <- scores[scores$test == "real", ]
  fake_s <- scores[scores$test == "fake layers" & scores$mantel_r <= mantel_cutoff, ]
  loc_s  <- scores[scores$test == "location only", ]
  far_s  <- scores[scores$test %in% c("rigid shift", "jitter") & scores$distance == max(distances), ]

  summary <- data.frame(metric = metrics)
  summary$real          <- sapply(metrics, function(m) median(real_s[[m]], na.rm = TRUE))
  summary$fake_95       <- sapply(metrics, function(m) quantile(fake_s[[m]], 0.95, na.rm = TRUE))
  summary$margin        <- summary$real - summary$fake_95 # above 0: beats 95 % of the fake sets
  summary$p_fake        <- sapply(seq_along(metrics), function(k)
                             (sum(fake_s[[metrics[k]]] >= summary$real[k], na.rm = TRUE) + 1) / (nrow(fake_s) + 1))
  summary$location_only <- sapply(metrics, function(m) median(loc_s[[m]], na.rm = TRUE))
  summary$env_minus_loc <- summary$real - summary$location_only # above 0: environment beats location
  summary$loss_when_moved <- summary$real - sapply(metrics, function(m) median(far_s[[m]], na.rm = TRUE)) # at the largest distance
  rownames(summary) <- NULL

  # Group: the species model's random-split AUC against the group model's AUC at the species' records
  if(!is.null(group)){
    group <- c(group, species.AUC = summary$real[summary$metric == "random.AUC"])
  }

  return(list(summary       = summary, # [data.frame] one row per score
              target_group  = group, # [NUMERIC] group.AUC, group.Boyce, map_correlation, species.AUC (NULL if no group)
              scores        = scores, # [data.frame] every scoring
              block_env     = block_env, # [data.frame] env_D and niche_D for each block, real and fake
              n_fake_used   = nrow(fake_s),
              rigid_skipped = rigid_skipped,
              clustering    = clustering, # [list] NEW (v2.0.2): index, cutoff, informative (NULL if no cut-off was given)
              settings      = best_args))
}

# NEW (v2.0.2): how clustered are the records, compared with the background? ----
# The median nearest-neighbour distance of the records, divided by the same
# for an equal number of background points (median of n_draw draws, so the
# two are compared at the same sample size). Coordinates in longitude / latitude.
record_clustering <- function(p_xy, # [matrix] longitude / latitude of the records
                              bg_xy, # [matrix] longitude / latitude of the background points
                              cutoff = 0.27, # [NUMERIC] below this, the fake-layer test is flagged as uninformative
                              n_draw = 20 # [NUMERIC] background draws
                              ){

  nn_median <- function(xy){
    d <- terra::distance(as.matrix(xy), as.matrix(xy), lonlat = TRUE) # metres
    diag(d) <- Inf
    median(apply(d, 1, min)) / 1000 # km
  }

  n_p    <- min(nrow(p_xy), nrow(bg_xy))
  p_nn   <- nn_median(p_xy)
  bg_nn  <- median(replicate(n_draw, nn_median(bg_xy[sample(nrow(bg_xy), n_p), , drop = FALSE])))
  index  <- p_nn / bg_nn

  return(list(index       = index, # [NUMERIC] near 1 = as spread as the background; low = clustered
              records_nn_km = p_nn,
              background_nn_km = bg_nn,
              cutoff      = cutoff,
              informative = index >= cutoff)) # [LOGICAL] FALSE = treat the fake-layer result as uninformative
}

# End of the script
