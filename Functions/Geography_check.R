##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#  NEW (v2.0.3): climate against spatial interpolation          #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why: a distribution model can score well because the climate layers
# describe where the species can live, or simply because smooth layers let
# the model draw a surface around the records. Against a full European
# atlas of amphibians and reptiles (analysis repository, 15-16 December
# 2026), a model of longitude and latitude alone, or of distance to the
# nearest record, predicted unsampled cells about as well as the climate
# model, and often better. Climate helped only in some species when
# predicting beyond the records, and never when the records were clustered.
#
# This check fits the same MaxEnt settings to longitude and latitude only
# (spatial interpolation of the records, with no climate in it), and:
#   1. scores both models on the same four spatial blocks;
#   2. maps both, side by side, with the records, so the two predictions can
#      be compared by eye in the areas that were not sampled;
#   3. reports how similar the two maps are (rank correlation over cells);
#   4. prints a plain warning when the climate model does no better than
#      interpolation on the spatial blocks.
#
# It is a quicker, separate version of null C in Null_tests.R (a few MaxEnt
# fits instead of about 50), meant to be run routinely.
#
# Called by Auto_maxent(geo_check = TRUE), or directly on its return object.
# Needs Block_evaluation.R, Null_displacement.R (score_point_set) and
# Null_location_effort.R (location_layers, fit_full_model) to be sourced, and
# coordinates in longitude / latitude (EPSG:4326).


geography_check <- function(fit, # [list] the return object of Auto_maxent(..., block_eval = TRUE, return.all = TRUE)
                            predictors, # [SpatRaster] the predictor layers (at least the selected variables)
                            n_repeat = 3, # [NUMERIC] repeat scorings of each model (the random split varies; the blocks do not)
                            seed = 1 # [NUMERIC] seed for the random splits
                            ){

  set.seed(seed)

  # 1. What the check needs from the fit ----
  if(is.null(fit$block.groups)) stop("geography_check() needs the fit to be run with block_eval = TRUE")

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

  # The interpolation layers sit on the grid of the reported climate map
  climate_map <- fit$avr.preds
  loc_layers  <- location_layers(climate_map)

  real_bg <- values_at(real_layers, bg_xy)
  loc_bg  <- values_at(loc_layers, bg_xy)
  keep    <- complete.cases(real_bg) & complete.cases(loc_bg)
  real_bg <- real_bg[keep, , drop = FALSE]
  loc_bg  <- loc_bg[keep, , drop = FALSE]
  bg_xy   <- bg_xy[keep, , drop = FALSE]

  work_dir <- file.path(tempdir(), paste0("geography_check_", sample(1e6, 1)))
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)

  # 2. Scores: climate and interpolation, same settings, same blocks ----
  scores <- list()
  for(i in 1:n_repeat){
    s_real <- score_point_set(p_xy, bg_xy, real_bg, real_layers, best_args, work_dir)
    s_loc  <- score_point_set(p_xy, bg_xy, loc_bg, loc_layers, best_args, work_dir)
    scores[[length(scores) + 1]] <- data.frame(t(s_real), model = "climate", set = i)
    scores[[length(scores) + 1]] <- data.frame(t(s_loc), model = "interpolation", set = i)
  }
  scores <- do.call(rbind, scores)

  block_climate <- median(scores$block.AUC[scores$model == "climate"])
  block_interp  <- median(scores$block.AUC[scores$model == "interpolation"])
  gain          <- block_climate - block_interp

  # 3. The interpolation map, from all the records ----
  loc_model  <- fit_full_model(p_xy, loc_bg, loc_layers, best_args, work_dir)
  interp_map <- terra::predict(loc_layers, loc_model, na.rm = TRUE)
  names(interp_map) <- "interpolation"
  unlink(work_dir, recursive = TRUE, force = TRUE)

  # 4. How alike are the two maps? (rank correlation over cells, at most 100,000)
  both  <- terra::values(c(climate_map, interp_map), na.rm = TRUE)
  if(nrow(both) > 1e5) both <- both[sample(nrow(both), 1e5), ]
  map_r <- cor(both[, 1], both[, 2], method = "spearman")

  # 5. The warning ----
  interpolation_as_good <- gain <= 0

  message_text <- paste0(
    "Geography check: spatial-block AUC ", round(block_climate, 3), " with climate, ",
    round(block_interp, 3), " with interpolation alone (longitude + latitude); ",
    "the two maps have a rank correlation of ", round(map_r, 2), ".")

  if(interpolation_as_good){
    message_text <- paste0(message_text, "\n",
      "WARNING: the climate predictors do no better than spatial interpolation of your records. ",
      "The map may show where you have records rather than where the climate suits the species, ",
      "and its predictions in unsampled areas should not be read as a climate niche. ",
      "Consider reporting the interpolation map instead (geography$interpolation_map), ",
      "or collecting records in unsampled areas.")
  }
  message(message_text)

  return(list(scores = scores,
              block_auc_climate = block_climate,
              block_auc_interpolation = block_interp,
              climate_gain = gain,
              map_correlation = map_r,
              interpolation_as_good = interpolation_as_good,
              message = message_text,
              climate_map = climate_map,
              interpolation_map = interp_map,
              records = p_xy))
}


# Side-by-side maps: climate model and interpolation, with the records ----
plot_geography_check <- function(geo, # [list] the return object of geography_check() (Auto_maxent()$geography)
                                 file = NULL, # [CHARACTER] optional .png file; NULL draws on the current device
                                 width = 10, height = 5 # [NUMERIC] size of the .png, in inches
                                 ){

  if(!is.null(file)) grDevices::png(file, width = width, height = height, units = "in", res = 150)

  old_par <- graphics::par(mfrow = c(1, 2), mar = c(2, 2, 3, 5), oma = c(2, 0, 0, 0))

  terra::plot(geo$climate_map, range = c(0, 1),
              main = paste0("Climate model (block AUC ", round(geo$block_auc_climate, 2), ")"))
  graphics::points(geo$records, pch = 16, cex = 0.4)

  terra::plot(geo$interpolation_map, range = c(0, 1),
              main = paste0("Interpolation only (block AUC ", round(geo$block_auc_interpolation, 2), ")"))
  graphics::points(geo$records, pch = 16, cex = 0.4)

  graphics::mtext(paste0("Rank correlation between the maps: ", round(geo$map_correlation, 2),
                         if(geo$interpolation_as_good) "  |  climate no better than interpolation" else ""),
                  side = 1, outer = TRUE, line = 0.5, cex = 0.9)

  graphics::par(old_par)
  if(!is.null(file)) grDevices::dev.off()

  invisible(geo)
}
