##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                              #
#  Null B: rigid displacement of the presence records          #
#                                                              #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why (design note, section 3.2, null B): occurrence records are clustered,
# and any smooth environmental surface can separate clustered presences
# from background points (Fourcade et al. 2018). Moving the whole set of
# records as one rigid body - a random rotation about its centre plus a
# random shift - keeps the clustering of the points and the environment
# exactly as they are, but breaks the alignment between the two.
# The score a model earns on displaced records is the score that the
# clustering alone can buy; the real score must clear it.
#
# Method:
#   1. Project the presences (EPSG:3035, Europe equal-area by default).
#   2. Rotate them by a random angle about their centre and shift them by a
#      random distance (up to max_shift metres in x and y).
#   3. Keep the placement only if at least min_keep of the points land on
#      valid cells (land inside the study area); the rest are dropped.
#      A rigid move of a range-wide set always pushes some points off land.
#   4. Fit the same MaxEnt settings to the displaced points and the real
#      background, and score them exactly as the real points are scored.
#
# Not yet wired into Auto_maxent(); tested in the analysis repository icldwr97/automaxent-null-tests.


# a. One random rigid displacement of a set of points ----
displace_points <- function(xy, # [matrix] presence coordinates, longitude / latitude (EPSG:4326)
                            valid, # [SpatRaster] one layer, non-NA where a point may land (land in the study area)
                            min_keep = 0.7, # [NUMERIC] smallest share of points that must land on valid cells
                            max_shift = 1e6, # [NUMERIC] largest shift in x and in y, in metres
                            crs_m = "EPSG:3035", # [CHARACTER] projected CRS in metres used for the move
                            max_tries = 1000 # [NUMERIC] give up after this many rejected placements
                            ){

  # 1. Project to metres
  points_m <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]), coords = c("x", "y"), crs = 4326)
  points_m <- sf::st_coordinates(sf::st_transform(points_m, crs_m))
  centre   <- colMeans(points_m)

  for(try in 1:max_tries){

    # 2. Random rotation about the centre and random shift
    angle    <- runif(1, 0, 2 * pi)
    shift    <- runif(2, -max_shift, max_shift)
    rotation <- matrix(c(cos(angle), sin(angle), -sin(angle), cos(angle)), nrow = 2)

    moved_m <- sweep(points_m, 2, centre) %*% rotation
    moved_m <- sweep(moved_m, 2, centre + shift, "+")

    # Back to longitude / latitude
    moved <- sf::st_as_sf(data.frame(x = moved_m[, 1], y = moved_m[, 2]), coords = c("x", "y"), crs = crs_m)
    moved <- sf::st_coordinates(sf::st_transform(moved, 4326))

    # 3. Which points landed on valid cells?
    landed  <- terra::extract(valid, data.frame(x = moved[, 1], y = moved[, 2]))[, names(valid)[1]]
    on_land <- !is.na(landed)

    if(mean(on_land) >= min_keep){
      return(list(xy        = moved[on_land, , drop = FALSE],
                  angle_deg = angle * 180 / pi,
                  shift_km  = shift / 1000,
                  kept      = mean(on_land),
                  tries     = try))
    }
  }

  stop("No placement kept min_keep of the points after max_tries; lower min_keep or max_shift")
}


# b. Score one set of presences with fixed MaxEnt settings ----
# Random split: a share of presences (test_share) is held out and tested
# against all background points. Blocks: as in Block_evaluation.R.
# Real and displaced presences go through this same function, so their
# scores are directly comparable.
score_point_set <- function(p_xy, # [matrix] presence coordinates, longitude / latitude
                            bg_xy, # [matrix] background coordinates, longitude / latitude
                            bg_env, # [data.frame] environmental values at the background points
                            predictors, # [SpatRaster] the same variables, to extract values at the presences
                            args, # [CHARACTER] MaxEnt arguments (e.g. one entry of Auto_maxent()$ARGS)
                            path_root, # [CHARACTER] folder for MaxEnt's temporary files
                            test_share = 0.3 # [NUMERIC] share of presences held out in the random split
                            ){

  # Environmental values at the presences, same columns as the background
  p_env <- terra::extract(predictors[[names(bg_env)]], data.frame(x = p_xy[, 1], y = p_xy[, 2]))
  p_env <- p_env[, names(bg_env), drop = FALSE]
  keep  <- complete.cases(p_env)
  p_env <- p_env[keep, , drop = FALSE]
  p_xy  <- p_xy[keep, , drop = FALSE]

  x <- rbind(p_env, bg_env)
  p <- c(rep(1, nrow(p_env)), rep(0, nrow(bg_env)))

  # MaxEnt does no hold-out of its own here
  args_fixed <- c(args[!grepl("^randomtestpoints=", args)], "randomtestpoints=0")

  # 1. Random split
  n_test  <- round(nrow(p_env) * test_share)
  test_p  <- sample(nrow(p_env), n_test)
  train   <- rep(TRUE, length(p))
  train[test_p] <- FALSE

  split_path <- file.path(path_root, "random_split")
  dir.create(split_path, showWarnings = FALSE, recursive = TRUE)

  split_model <- dismo::maxent(x = x[train, , drop = FALSE], p = p[train], args = args_fixed, path = split_path)   # FIX v2.0.1: keep a one-covariate table as a table

  pred_test <- dismo::predict(split_model, x[test_p, , drop = FALSE])   # FIX v2.0.1
  pred_bg   <- dismo::predict(split_model, x[p == 0, , drop = FALSE])   # FIX v2.0.1

  unlink(split_path, recursive = TRUE, force = TRUE)

  # 2. Spatial blocks
  blocks       <- spatial_blocks(xy = rbind(p_xy, bg_xy), presence = p)
  block_scores <- block_evaluate(x = x, p = p, blocks = blocks, args = args_fixed, path_root = path_root)

  return(c(n_presence   = nrow(p_env),
           random.AUC   = auc_values(pred_test, pred_bg),
           random.Boyce = boyce_values(pred_test, pred_bg),
           block.AUC    = unname(block_scores$mean["AUC"]),
           block.Boyce  = unname(block_scores$mean["Boyce"])))
}


##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#  Short displacements and jitter (design note, step 4e)       #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why: a move of several hundred kilometres puts the records in another
# climate, so the model will always change. The question that matters to
# anyone reading response curves is narrower: over what distance does the
# model depend on where the records exactly are? Two kinds of move, each at
# a fixed distance (e.g. 5, 10, 25, 50, 100 km):
#   - rigid shift: every record moves the same distance in the same direction,
#     so the clustering of the records is kept exactly;
#   - jitter: every record moves the same distance in its own random direction,
#     as location error would move it.
# Points that land off valid cells are dropped (shift) or redrawn (jitter).


# c. Rigid shift of all points by a fixed distance in one random direction ----
shift_points <- function(xy, # [matrix] presence coordinates, longitude / latitude
                         valid, # [SpatRaster] one layer, non-NA where a point may land
                         distance_km, # [NUMERIC] length of the shift
                         min_keep = 0.8, # [NUMERIC] smallest share of points that must stay on valid cells
                         crs_m = "EPSG:3035", # [CHARACTER] projected CRS in metres
                         max_tries = 200 # [NUMERIC] directions tried before giving up
                         ){

  points_m <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]), coords = c("x", "y"), crs = 4326)
  points_m <- sf::st_coordinates(sf::st_transform(points_m, crs_m))

  for(try in 1:max_tries){

    direction <- runif(1, 0, 2 * pi)
    moved_m   <- sweep(points_m, 2, distance_km * 1000 * c(cos(direction), sin(direction)), "+")

    moved <- sf::st_as_sf(data.frame(x = moved_m[, 1], y = moved_m[, 2]), coords = c("x", "y"), crs = crs_m)
    moved <- sf::st_coordinates(sf::st_transform(moved, 4326))

    landed  <- terra::extract(valid, data.frame(x = moved[, 1], y = moved[, 2]))[, names(valid)[1]]
    on_land <- !is.na(landed)

    if(mean(on_land) >= min_keep){
      return(list(xy = moved[on_land, , drop = FALSE], kept = mean(on_land),
                  direction_deg = direction * 180 / pi))
    }
  }

  stop("No direction kept min_keep of the points; lower min_keep or distance_km")
}


# d. Jitter: each point moved a fixed distance in its own random direction ----
jitter_points <- function(xy, # [matrix] presence coordinates, longitude / latitude
                          valid, # [SpatRaster] one layer, non-NA where a point may land
                          distance_km, # [NUMERIC] distance each point moves
                          crs_m = "EPSG:3035", # [CHARACTER] projected CRS in metres
                          max_redraws = 20 # [NUMERIC] new directions tried for a point that lands off valid cells
                          ){

  points_m <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]), coords = c("x", "y"), crs = 4326)
  points_m <- sf::st_coordinates(sf::st_transform(points_m, crs_m))

  moved   <- matrix(NA, nrow(points_m), 2)
  to_move <- 1:nrow(points_m)

  for(draw in 1:max_redraws){

    direction <- runif(length(to_move), 0, 2 * pi)
    new_m     <- points_m[to_move, , drop = FALSE] + distance_km * 1000 * cbind(cos(direction), sin(direction))

    new_ll <- sf::st_as_sf(data.frame(x = new_m[, 1], y = new_m[, 2]), coords = c("x", "y"), crs = crs_m)
    new_ll <- sf::st_coordinates(sf::st_transform(new_ll, 4326))

    landed  <- terra::extract(valid, data.frame(x = new_ll[, 1], y = new_ll[, 2]))[, names(valid)[1]]
    on_land <- !is.na(landed)

    moved[to_move[on_land], ] <- new_ll[on_land, ]
    to_move <- to_move[!on_land]
    if(length(to_move) == 0) break
  }

  kept <- !is.na(moved[, 1])
  return(list(xy = moved[kept, , drop = FALSE], kept = mean(kept)))
}


# e. Marginal response curves of a fitted model ----
# Each variable is varied over the 1st-99th percentile of the background,
# the others held at their background medians (as dismo::response does).
# Curves are scaled to a maximum of 1 so they compare with a true response.
response_curves <- function(model, # [MaxEnt] fitted dismo model
                            bg_env, # [data.frame] environmental values at the background points
                            variables, # [CHARACTER] variables to trace
                            n_steps = 50 # [NUMERIC] points along each curve
                            ){

  medians <- as.data.frame(lapply(bg_env, median, na.rm = TRUE))
  curves  <- list()

  for(v in variables){
    grid <- seq(quantile(bg_env[[v]], 0.01, na.rm = TRUE), quantile(bg_env[[v]], 0.99, na.rm = TRUE),
                length.out = n_steps)
    new_data      <- medians[rep(1, n_steps), , drop = FALSE]
    new_data[[v]] <- grid

    response <- dismo::predict(model, new_data)
    curves[[v]] <- data.frame(variable = v, value = grid, response = response / max(response))
  }

  return(do.call(rbind, curves))
}

# End of the script
