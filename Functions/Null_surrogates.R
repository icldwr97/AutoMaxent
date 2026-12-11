##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                              #
#  Null A: spectrum-matched surrogate environmental layers     #
#                                                              #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why (design note, section 3, null A): Fourcade et al. (2018) showed that
# paintings, used as predictors, can score as well as real climate. Any
# smooth surface can separate clustered records from background points.
# The fair version of a painting is a fake layer with the same spatial
# smoothness, the same distribution of values and the same correlations
# between layers as the real ones, but no link to the species.
#
# Method: multivariate IAAFT (iterative amplitude-adjusted Fourier transform;
# Schreiber & Schmitz 1996, 2000).
#   1. Fill the sea (NA cells) so the grid is complete, and mirror it at the
#      edges so the Fourier transform sees no artificial jumps.
#   2. Give all layers the same random phases: this keeps each layer's
#      spatial smoothness (its power spectrum) and the correlations between
#      layers, while moving every feature to a new place.
#   3. Alternate two corrections until they agree: (a) restore each layer's
#      exact distribution of values by rank; (b) restore its exact spectrum,
#      keeping the phase differences between layers.
#   4. Crop the mirror and put the sea back.
#   Speed: the Fourier steps run on a coarser grid (aggregate_factor), and the
#   result is interpolated back to the original cells, where the exact
#   distribution of values over land is restored by rank. Climate layers are
#   very smooth at 2.5 arc-minutes (neighbouring cells correlate at > 0.97),
#   so little structure is lost; a full-resolution set took 33 minutes.
#
# Dissimilarity checks (design note, section 3.3) are in surrogate_checks().
#
# Not yet wired into Auto_maxent(); tested in the analysis repository icldwr97/automaxent-null-tests.


# a. Fill NA cells from coarser versions of the same layer ----
# Each gap takes the mean of the nearest coarser cell that has data.
# Only used so the Fourier transform has a complete grid; the filled cells
# are masked again at the end.
fill_gaps <- function(layer # [SpatRaster] one layer with NA cells
                      ){
  filled <- layer
  factor <- 2

  while(any(is.na(values(filled))) && factor < max(dim(layer)[1:2])){
    coarse <- terra::aggregate(layer, fact = factor, fun = "mean", na.rm = TRUE)
    coarse <- terra::resample(coarse, layer, method = "near")
    filled <- terra::cover(filled, coarse)
    factor <- factor * 2
  }

  # Anything still empty (no data at all nearby) takes the layer mean
  filled[is.na(filled)] <- terra::global(layer, "mean", na.rm = TRUE)[[1]]

  return(filled)
}


# b. Multivariate IAAFT surrogates for a stack of layers ----
iaaft_surrogates <- function(layers, # [SpatRaster] the real layers (NA = sea / outside the study area)
                             n_iter = 30, # [NUMERIC] number of IAAFT iterations
                             aggregate_factor = 4, # [NUMERIC] run the Fourier steps on a grid this many times coarser (1 = full resolution)
                             seed = NULL # [NUMERIC] optional seed for the random phases
                             ){
  if(!is.null(seed)) set.seed(seed)

  fine_layers <- layers
  if(aggregate_factor > 1){
    layers <- terra::aggregate(layers, fact = aggregate_factor, fun = "mean", na.rm = TRUE)
  }

  n_layers <- terra::nlyr(layers)
  n_row    <- nrow(layers)
  n_col    <- ncol(layers)
  is_sea   <- is.na(values(layers[[1]]))

  # 1. Fill and mirror each layer (rows and columns reflected: 2 x 2 tiles)
  mirror <- function(m) {
    top <- cbind(m, m[, n_col:1])
    rbind(top, top[n_row:1, ])
  }

  grids <- lapply(1:n_layers, function(k) {
    m <- matrix(values(fill_gaps(layers[[k]])), nrow = n_row, ncol = n_col, byrow = TRUE)
    mirror(m)
  })

  # Target spectrum (amplitudes), original phases and sorted values of each layer
  spectra   <- lapply(grids, fft)
  amplitude <- lapply(spectra, Mod)
  phase     <- lapply(spectra, Arg)
  sorted    <- lapply(grids, sort)

  # 2. One random phase field, shared by all layers (from the FFT of white noise,
  #    so it has the symmetry needed for a real-valued result)
  noise        <- matrix(rnorm(length(grids[[1]])), nrow = nrow(grids[[1]]))
  random_phase <- Arg(fft(noise))

  current <- lapply(1:n_layers, function(k) {
    Re(fft(amplitude[[k]] * exp(1i * (phase[[k]] + random_phase)), inverse = TRUE)) / length(grids[[k]])
  })

  # 3. Iterate: exact values by rank, then exact spectrum with shared phase shift
  for(it in 1:n_iter){

    # (a) restore each layer's distribution of values
    current <- lapply(1:n_layers, function(k) {
      out <- current[[k]]
      out[order(out)] <- sorted[[k]]
      out
    })

    # (b) restore each spectrum; the common rotation keeps cross-layer phase differences
    current_fft <- lapply(current, fft)
    sin_sum <- Reduce(`+`, lapply(1:n_layers, function(k) amplitude[[k]] * sin(Arg(current_fft[[k]]) - phase[[k]])))
    cos_sum <- Reduce(`+`, lapply(1:n_layers, function(k) amplitude[[k]] * cos(Arg(current_fft[[k]]) - phase[[k]])))
    rotation <- atan2(sin_sum, cos_sum)

    current <- lapply(1:n_layers, function(k) {
      Re(fft(amplitude[[k]] * exp(1i * (phase[[k]] + rotation)), inverse = TRUE)) / length(grids[[k]])
    })
  }

  # Finish on the value step, so each layer has exactly the real distribution
  current <- lapply(1:n_layers, function(k) {
    out <- current[[k]]
    out[order(out)] <- sorted[[k]]
    out
  })

  # 4. Crop the mirror, put the sea back
  surrogate <- layers
  for(k in 1:n_layers){
    m <- current[[k]][1:n_row, 1:n_col]
    v <- as.vector(t(m))
    v[is_sea] <- NA
    values(surrogate[[k]]) <- v
  }
  names(surrogate) <- names(layers)

  # 5. Back to the original grid: interpolate, then restore the exact
  #    distribution of values over land by rank, and mask the sea
  if(aggregate_factor > 1){
    coarse    <- surrogate
    surrogate <- fine_layers
    land      <- !is.na(values(fine_layers[[1]]))
    for(k in 1:n_layers){
      v <- values(terra::resample(fill_gaps(coarse[[k]]), fine_layers[[k]], method = "bilinear"))[, 1]
      real_sorted <- sort(values(fine_layers[[k]])[land, 1])
      v_land <- v[land]
      v_land[order(v_land)] <- real_sorted
      v[land]  <- v_land
      v[!land] <- NA
      values(surrogate[[k]]) <- v
    }
  }

  return(surrogate)
}


# c. Is a surrogate set different enough from the real layers? ----
# 1. Cell-by-cell correlation of each surrogate layer with its real layer.
# 2. Mantel correlation: distances among the presence records on the first
#    two principal components of the real layers, against the same distances
#    computed from the surrogates. A high value means the surrogates arrange
#    the records in environmental space much as the real climate does.
surrogate_checks <- function(real, # [SpatRaster] real layers
                             surrogate, # [SpatRaster] one surrogate set, same layers
                             p_xy, # [matrix] presence coordinates, longitude / latitude
                             n_cells = 20000 # [NUMERIC] cells sampled to fit each PCA
                             ){

  # 1. Cell-by-cell correlation, layer by layer
  real_values <- as.data.frame(real, na.rm = TRUE)
  surr_values <- as.data.frame(surrogate, na.rm = TRUE)
  cell_r <- sapply(names(real), function(v) cor(real_values[[v]], surr_values[[v]]))

  # 2. PCA of each set over the study area, scores at the presences
  pca_scores <- function(layers, values_all) {
    sample_rows <- sample(nrow(values_all), min(n_cells, nrow(values_all)))
    pca <- prcomp(values_all[sample_rows, ], center = TRUE, scale. = TRUE)
    at_points <- terra::extract(layers, data.frame(x = p_xy[, 1], y = p_xy[, 2]))[, names(layers)]
    predict(pca, at_points)[, 1:2]
  }

  real_pc <- pca_scores(real, real_values)
  surr_pc <- pca_scores(surrogate, surr_values)

  keep <- complete.cases(real_pc) & complete.cases(surr_pc)

  real_dist <- as.vector(dist(real_pc[keep, ]))
  surr_dist <- as.vector(dist(surr_pc[keep, ]))

  mantel_r <- cor(real_dist, surr_dist)

  return(list(cell_r = cell_r, mantel_r = mantel_r))
}

# End of the script
