##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                #
#  Environmental similarity between spatial blocks               #
#                                                                #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why (design note, section 2.3): a model can score badly on a held-out
# block for two different reasons. The block's climate may be new, so any
# model must extrapolate; or the model learnt spatial structure that does
# not carry over. Only the second is mechanical interpolation.
#
# Two numbers per block, both in the space of the first two principal
# components (PCs) of the covariates, so correlated covariates count once:
#
#   env_D   - how alike the held-out block's environment is to the training
#             blocks' environment (Schoener's D between the densities of
#             background points). Low = the block's climate is new.
#   niche_D - how alike the species' use of environment is in the held-out
#             block and in the training blocks (Schoener's D between
#             occupancy-corrected densities of presences: presence density
#             divided by background density; Broennimann et al. 2012).
#             High = the records sit in the same part of environmental
#             space wherever they are. If a model captures biology, niche_D
#             should be high, and block scores should fall only where
#             env_D is low.
#             niche_D is computed only within the climate both sides share
#             (cells where each side's background density is at least 1% of
#             its maximum; the "intersection" of Broennimann et al. 2012 /
#             ecospat). Without this, a held-out block with little shared
#             climate scores a low niche_D simply because its climate is
#             different (version 1: real and fake layers then scored alike).
#   shared  - share of the held-out block's presences that fall in the
#             shared climate, i.e. how much of the block niche_D describes.
#
# D runs from 0 (no overlap) to 1 (identical). No model fitting is needed.
# Not yet wired into Auto_maxent(); tested in the analysis repository icldwr97/automaxent-null-tests.


# a. First two PCs of the covariates, fitted on the background points ----
pca_two <- function(bg_env, # [data.frame] covariate values at the background points
                    p_env # [data.frame] covariate values at the presences, same columns
                    ){
  pca <- prcomp(bg_env, center = TRUE, scale. = TRUE)

  return(list(bg = predict(pca, bg_env)[, 1:2],
              p  = predict(pca, p_env)[, 1:2],
              variance_explained = sum(pca$sdev[1:2]^2) / sum(pca$sdev^2)))
}


# b. Smoothed density of points on a fixed grid in PC space ----
pc_density <- function(scores, # [matrix] PC1 and PC2 of the points
                       limits, # [NUMERIC] c(min PC1, max PC1, min PC2, max PC2), shared by every density
                       bandwidth, # [NUMERIC] smoothing bandwidth on PC1 and PC2, shared by every density
                       n_grid = 100 # [NUMERIC] grid cells per axis
                       ){
  # Same grid and same bandwidth for every density, so D compares like with like
  d <- MASS::kde2d(scores[, 1], scores[, 2], h = bandwidth, n = n_grid, lims = limits)
  d$z / sum(d$z)
}


# c. Schoener's D between two densities on the same grid ----
schoener_D <- function(a, b){
  a <- a / sum(a)
  b <- b / sum(b)
  1 - 0.5 * sum(abs(a - b))
}


# d. Occupancy-corrected density: presences relative to what was available ----
# Cells where the environment is very rare are set to 0, so a few points in
# almost-empty corners of PC space do not dominate.
occupancy <- function(p_density, bg_density, keep){
  ratio <- p_density / bg_density
  ratio[!keep | !is.finite(ratio)] <- 0
  ratio / sum(ratio)
}

# Cells of PC space where both sides have climate: each background density
# at least min_share of its own maximum
shared_climate <- function(bg_a, bg_b, min_share = 0.01){
  bg_a >= min_share * max(bg_a) & bg_b >= min_share * max(bg_b)
}


# e. env_D and niche_D for each block against the other three ----
block_environment <- function(p_env, # [data.frame] covariates at the presences
                              bg_env, # [data.frame] covariates at the background points, same columns
                              p_block, # [NUMERIC] block of each presence (from spatial_blocks())
                              bg_block, # [NUMERIC] block of each background point
                              n_grid = 100 # [NUMERIC] grid cells per PC axis
                              ){
  scores <- pca_two(bg_env, p_env)

  all_scores <- rbind(scores$bg, scores$p)
  limits <- c(range(all_scores[, 1]), range(all_scores[, 2]))

  # One bandwidth for all densities: the normal-reference bandwidth of the full background
  bandwidth <- c(MASS::bandwidth.nrd(scores$bg[, 1]), MASS::bandwidth.nrd(scores$bg[, 2]))

  results <- list()

  for(k in sort(unique(p_block))){

    bg_test  <- pc_density(scores$bg[bg_block == k, ], limits, bandwidth, n_grid)
    bg_train <- pc_density(scores$bg[bg_block != k, ], limits, bandwidth, n_grid)
    p_test   <- pc_density(scores$p[p_block == k, ],   limits, bandwidth, n_grid)
    p_train  <- pc_density(scores$p[p_block != k, ],   limits, bandwidth, n_grid)

    shared <- shared_climate(bg_test, bg_train)

    results[[k]] <- data.frame(block      = k,
                               n_presence = sum(p_block == k),
                               env_D      = schoener_D(bg_test, bg_train),
                               niche_D    = if(any(shared)) schoener_D(occupancy(p_test, bg_test, shared),
                                                                       occupancy(p_train, bg_train, shared)) else NA,
                               shared     = sum(p_test[shared]))
  }

  results <- do.call(rbind, results)
  attr(results, "variance_explained") <- scores$variance_explained

  return(results)
}

# End of the script
