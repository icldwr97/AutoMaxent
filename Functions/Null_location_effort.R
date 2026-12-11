##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                              #
#  Nulls C and D: location only, and recording effort          #
#                                                              #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why (design note, section 3.2):
#   C. Location only. If a model given nothing but longitude and latitude
#      scores as well as the environmental model, the environment adds
#      nothing beyond where the records lie (Bahn & McGill 2007).
#   D. Recording effort. A model fitted to all records of the species'
#      group (its "target group") describes where that group is recorded.
#      If that model predicts the species' own records as well as the
#      species model does, the species model is largely a map of effort.
#
# Not yet wired into Auto_maxent(); tested in the analysis repository icldwr97/automaxent-null-tests.


# a. Longitude and latitude as predictor layers ----
location_layers <- function(template # [SpatRaster] one layer; its NA cells (sea, outside the study area) are kept NA
                            ){
  lon <- terra::init(template, "x")
  lat <- terra::init(template, "y")

  layers <- c(lon, lat)
  layers <- terra::mask(layers, template)
  names(layers) <- c("lon", "lat")

  return(layers)
}


# b. Fit one MaxEnt model to all of a set of records ----
# Used for the species' full model and for the target-group model, so that
# both are fitted in the same way.
fit_full_model <- function(p_xy, # [matrix] record coordinates, longitude / latitude
                           bg_env, # [data.frame] environmental values at the background points
                           predictors, # [SpatRaster] the same variables as bg_env
                           args, # [CHARACTER] MaxEnt arguments
                           path_root # [CHARACTER] folder for MaxEnt's temporary files
                           ){

  p_env <- terra::extract(predictors[[names(bg_env)]], data.frame(x = p_xy[, 1], y = p_xy[, 2]))
  p_env <- p_env[complete.cases(p_env[, names(bg_env)]), names(bg_env), drop = FALSE]

  args_fixed <- c(args[!grepl("^randomtestpoints=", args)], "randomtestpoints=0")

  full_path <- file.path(path_root, paste0("full_", sample(1e6, 1)))
  dir.create(full_path, showWarnings = FALSE, recursive = TRUE)

  model <- dismo::maxent(x = rbind(p_env, bg_env), p = c(rep(1, nrow(p_env)), rep(0, nrow(bg_env))),
                         args = args_fixed, path = full_path)
  unlink(full_path, recursive = TRUE, force = TRUE)

  return(model)
}


# c. How well does the target-group model predict the species? ----
# The group model never sees the species' records, so its AUC at those
# records is an honest score of "recording effort alone". It is compared
# with the species model's own random-split AUC, and the two maps are
# compared at the background points.
group_scores <- function(p_xy, # [matrix] the species' records
                         group_xy, # [matrix] records of the rest of its group (species excluded)
                         bg_env, # [data.frame] environmental values at the background points
                         predictors, # [SpatRaster] the same variables
                         args, # [CHARACTER] MaxEnt arguments
                         path_root, # [CHARACTER] folder for MaxEnt's temporary files
                         species_pred_bg # [NUMERIC] the species model's prediction at the background points
                         ){

  group_model <- fit_full_model(group_xy, bg_env, predictors, args, path_root)

  p_env <- terra::extract(predictors[[names(bg_env)]], data.frame(x = p_xy[, 1], y = p_xy[, 2]))
  p_env <- p_env[complete.cases(p_env[, names(bg_env)]), names(bg_env), drop = FALSE]

  group_at_species <- dismo::predict(group_model, p_env)
  group_at_bg      <- dismo::predict(group_model, bg_env)

  return(list(model  = group_model,
              scores = c(group.AUC       = auc_values(group_at_species, group_at_bg),
                         group.Boyce     = boyce_values(group_at_species, group_at_bg),
                         map_correlation = cor(group_at_bg, species_pred_bg, method = "spearman"))))
}

# End of the script
