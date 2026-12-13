##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                 #
#  Spatial block evaluation for Auto_maxent()     #
#                                                 #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why: with a random test split, test points sit among training points, so
# a model can score well by reproducing spatial structure rather than the
# species' ecology (Fourcade et al. 2018). Testing each model on a block of
# the study area it was not trained on measures how well it transfers.
#
# Used by Auto_maxent() when block_eval = TRUE. The existing random-split
# evaluation is unchanged; the block scores are added as extra columns.
#
# Method (the "block" scheme of Muscarella et al. 2014 / ENMeval):
#   1. Split the presences at their median latitude (south / north).
#   2. Split each half at its own median longitude (west / east).
#   -> four blocks with about the same number of presences.
#   Background points are assigned to blocks with the same boundaries.
#   Each block is held out in turn: the model is refitted on the other three
#   and tested on the held-out block's presences against its background.


# a. Assign points to four spatial blocks ----
spatial_blocks <- function(xy, # [matrix/data.frame] coordinates (x = longitude, y = latitude), one row per point
                           presence # [NUMERIC] 1 = presence, 0 = background, same order as xy
                           ){
  x <- xy[, 1]
  y <- xy[, 2]
  is_p <- presence == 1

  # 1. South / north, split at the median latitude of the presences
  lat_cut <- median(y[is_p])
  north   <- y > lat_cut

  # 2. West / east, split at the median longitude of the presences in each half
  lon_cut_south <- median(x[is_p & !north])
  lon_cut_north <- median(x[is_p &  north])

  lon_cut <- ifelse(north, lon_cut_north, lon_cut_south)
  east    <- x > lon_cut

  # Blocks: 1 = south-west, 2 = south-east, 3 = north-west, 4 = north-east
  block <- 1 + east + 2 * north

  return(block)
}


# b. Evaluation statistics from predictions ----

# AUC: the probability that a presence outscores a background point
auc_values <- function(p_obs, p_bg){
  n_p   <- length(p_obs)
  n_b   <- length(p_bg)
  ranks <- rank(c(p_obs, p_bg))
  (sum(ranks[seq_len(n_p)]) - n_p * (n_p + 1) / 2) / (n_p * n_b)
}

# Boyce index: the moving-window method of boyce_index(), applied to
# predictions at presences against predictions at background points
boyce_values <- function(p_obs, p_bg, res = 100){
  mini <- min(p_bg, p_obs, na.rm = TRUE)
  maxi <- max(p_bg, p_obs, na.rm = TRUE)

  bin_width <- (max(p_bg) - min(p_bg)) / 10
  vec_mov   <- seq(from = mini, to = maxi - bin_width, by = (maxi - mini - bin_width) / res)
  vec_mov[res + 1] <- vec_mov[res + 1] + 1
  intervals <- cbind(vec_mov, vec_mov + bin_width)

  # Predicted / expected proportion of presences in each window
  pe_ratio <- apply(intervals, 1, function(b) {
    predicted <- mean(p_obs >= b[1] & p_obs <= b[2])
    expected  <- mean(p_bg  >= b[1] & p_bg  <= b[2])
    predicted / expected
  })

  keep <- which(!is.nan(pe_ratio))
  if(length(keep) < 2) return(NA)

  cor(pe_ratio[keep], vec_mov[keep], method = "spearman")
}

# Maximum TSS over thresholds 0.01-0.99
tss_values <- function(p_obs, p_bg){
  thresholds  <- seq(0.01, 0.99, by = 0.01)
  sensitivity <- sapply(thresholds, function(t) mean(p_obs >= t))
  specificity <- sapply(thresholds, function(t) mean(p_bg < t))
  max(sensitivity + specificity - 1)
}


# c. Refit a MaxEnt model on three blocks and test it on the fourth ----
block_evaluate <- function(x, # [data.frame] environmental values, one row per presence/background point (mod.dat)
                           p, # [NUMERIC] 1 = presence, 0 = background (obs_index)
                           blocks, # [NUMERIC] block of each row, from spatial_blocks()
                           args, # [CHARACTER] MaxEnt arguments used for the full model (argsMX)
                           path_root # [CHARACTER] folder for MaxEnt's temporary files
                           ){

  # No random test points inside the block fits: the held-out block is the test set
  args_block <- c(args[!grepl("^randomtestpoints=", args)], "randomtestpoints=0")

  fold_results <- list()

  for(k in sort(unique(blocks))){

    train <- blocks != k
    test  <- blocks == k

    fold_path <- file.path(path_root, paste0("block_", k))
    dir.create(fold_path, showWarnings = FALSE, recursive = TRUE)

    fold_model <- dismo::maxent(x = x[train, , drop = FALSE], p = p[train],   # FIX v2.0.1: keep a one-covariate table as a table
                                args = args_block, path = fold_path)

    pred_p  <- dismo::predict(fold_model, x[test & p == 1, , drop = FALSE])   # FIX v2.0.1
    pred_bg <- dismo::predict(fold_model, x[test & p == 0, , drop = FALSE])   # FIX v2.0.1

    fold_results[[k]] <- data.frame(block      = k,
                                    n_presence = sum(test & p == 1),
                                    n_bg       = sum(test & p == 0),
                                    AUC        = auc_values(pred_p, pred_bg),
                                    Boyce      = boyce_values(pred_p, pred_bg),
                                    TSS.max    = tss_values(pred_p, pred_bg))

    unlink(fold_path, recursive = TRUE, force = TRUE)
  }

  fold_results <- do.call(rbind, fold_results)

  return(list(folds = fold_results,
              mean  = colMeans(fold_results[, c("AUC","Boyce","TSS.max")], na.rm = TRUE)))
}

# End of the script
