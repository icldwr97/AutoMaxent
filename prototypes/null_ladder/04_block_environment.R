##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Null ladder, step 4d: environmental similarity between blocks             #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Design note, section 2.3. For each of the four spatial blocks:
#   env_D   - is the held-out block's climate like the training blocks'?
#   niche_D - do the records sit in the same part of environmental space in
#             the held-out block as in the training blocks?
# (Functions/Block_environment.R; both in the first two PCs of the covariates.)
#
# Two comparisons:
#   1. Real layers: the per-block AUC of the pipeline's chosen model against
#      env_D. A block score should fall only where the climate is new.
#   2. Real against fake layers (null A, 30 sets): with real layers the
#      records follow the true niche in every block, so niche_D should be
#      high; with fake layers there is no niche to follow, so niche_D should
#      be lower. If so, niche_D separates biology from interpolation without
#      fitting any model.
#
# Version 1 compared niches over the whole of PC space; real and fake layers
# then scored alike (niche_D about 0.25-0.30), because blocks with little
# shared climate were penalised for the climate difference itself. niche_D is
# now restricted to the shared climate (Functions/Block_environment.R).
#
# Outputs (in ./output):
#   block_environment_even.csv, block_environment_biased.csv
#   fig9_blocks_in_pca_space.png - records by block in PC space, real and one fake set
#   fig10_block_auc_vs_env.png   - per-block AUC against env_D (real layers)
#   fig11_niche_D_real_vs_fake.png - niche_D per block, real against fake layers
#
# Run from the repository root, one species per process (about 10 minutes each):
#   Rscript prototypes/null_ladder/04_block_environment.R even
#   Rscript prototypes/null_ladder/04_block_environment.R biased
# then with no argument to draw the figures:
#   Rscript prototypes/null_ladder/04_block_environment.R


# 0. Packages and AutoMaxent functions ------------------------------------------

library(dplyr)
library(tidyr)
library(sf)
library(terra)
library(dismo)
library(ggplot2)
library(patchwork)

source("Functions/auto_MaxEnt_complementary.R")
source("Functions/BackgroundPOINTS.R")
source("Functions/Environmental_weigthing_random_points.R")
source("Functions/Time_matchine.R")
source("Functions/Block_evaluation.R")
source("Functions/Null_surrogates.R")
source("Functions/Block_environment.R")
source("Functions/auto_MaxEnt.R")

sf_use_s2(FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

worldclim_file <- "/Users/david.redding/Documents/Documents/andes/Resample_rast.tif"

out_dir <- "prototypes/null_ladder/output"

n_sets <- 30   # fake layer sets (seeds 1-30, the same sets as in 03)

cmd_args <- commandArgs(trailingOnly = TRUE)


# 1. One species (when a scenario is given) --------------------------------------------

if (length(cmd_args) >= 1) {

  scenario <- cmd_args[1]

  # 1.a Predictors and study area, as in 01
  europe_box <- ext(-10, 35, 35, 60)
  world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

  local_stack <- rast(worldclim_file)
  bio_all     <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]
  bio_europe  <- crop(bio_all, europe_box)
  bio_europe  <- mask(bio_europe, vect(world_land))

  europe_polygon <- st_as_sf(as.polygons(europe_box, crs = "EPSG:4326"))

  # 1.b The pipeline's fit (same call as 01, so the same result)
  presence <- read.csv(file.path(out_dir, paste0("records_", scenario, ".csv")))

  fit <- Auto_maxent(presence_dat    = presence,
                     predictors      = bio_europe,
                     sp_range        = europe_polygon,
                     world_pol       = world_land,
                     random_features = TRUE,
                     beta.val        = c(1, 2, 4, 7),
                     n.m             = 8,
                     mod.select      = TRUE,
                     n.mods          = 3,
                     block_eval      = TRUE)

  best_model <- fit$AICc$model.id[1]
  best_args  <- fit$ARGS[[best_model]]
  used_vars  <- fit$variables

  is_bg   <- fit$block.groups$presence == 0
  bg_xy   <- as.matrix(fit$block.groups[is_bg, c("X", "Y")])
  p_xy    <- as.matrix(presence[, c("decimalLongitude", "decimalLatitude")])

  real_layers <- bio_europe[[used_vars]]

  values_at <- function(layers, xy) {
    terra::extract(layers, data.frame(x = xy[, 1], y = xy[, 2]))[, names(layers), drop = FALSE]
  }

  # Blocks, as in Block_evaluation.R
  blocks   <- spatial_blocks(xy = rbind(p_xy, bg_xy), presence = c(rep(1, nrow(p_xy)), rep(0, nrow(bg_xy))))
  p_block  <- blocks[1:nrow(p_xy)]
  bg_block <- blocks[-(1:nrow(p_xy))]

  # 1.c Real layers: env_D, niche_D and the model's AUC on each block
  real_p_env  <- values_at(real_layers, p_xy)
  real_bg_env <- values_at(real_layers, bg_xy)

  real_env <- block_environment(real_p_env, real_bg_env, p_block, bg_block)

  real_fit <- block_evaluate(x = rbind(real_p_env, real_bg_env),
                             p = c(rep(1, nrow(p_xy)), rep(0, nrow(bg_xy))),
                             blocks = blocks, args = best_args,
                             path_root = file.path(tempdir(), paste0("blockenv_", scenario)))

  real_env <- real_env %>%
    left_join(real_fit$folds %>% dplyr::select(block, AUC, Boyce), by = "block") %>%
    mutate(layers = "real", set = 0)

  # 1.d Fake layers: env_D and niche_D only (no model fitting)
  fake_env <- list()
  for (i in 1:n_sets) {
    fake_layers <- iaaft_surrogates(real_layers, n_iter = 30, aggregate_factor = 4, seed = i)
    fake_env[[i]] <- block_environment(values_at(fake_layers, p_xy), values_at(fake_layers, bg_xy),
                                       p_block, bg_block) %>%
      mutate(layers = "fake", set = i)
    cat("fake set", i, "of", n_sets, "- niche_D", paste(round(fake_env[[i]]$niche_D, 2), collapse = " "), "\n")
  }

  all_env <- bind_rows(real_env, do.call(rbind, fake_env)) %>% mutate(scenario = scenario)
  write.csv(all_env, file.path(out_dir, paste0("block_environment_", scenario, ".csv")), row.names = FALSE)

  # PC scores by block, real layers and fake set 1, for figure 9
  pca_real <- pca_two(real_bg_env, real_p_env)
  fake_1   <- iaaft_surrogates(real_layers, n_iter = 30, aggregate_factor = 4, seed = 1)
  pca_fake <- pca_two(values_at(fake_1, bg_xy), values_at(fake_1, p_xy))

  pc_points <- bind_rows(
    data.frame(pca_real$bg, block = bg_block, type = "background", layers = "real"),
    data.frame(pca_real$p,  block = p_block,  type = "presence",   layers = "real"),
    data.frame(pca_fake$bg, block = bg_block, type = "background", layers = "fake set 1"),
    data.frame(pca_fake$p,  block = p_block,  type = "presence",   layers = "fake set 1")
  ) %>% mutate(scenario = scenario)
  write.csv(pc_points, file.path(out_dir, paste0("block_pc_scores_", scenario, ".csv")), row.names = FALSE)

  quit(save = "no")
}


# 2. Combine and summarise ---------------------------------------------------------------

block_names <- c("1" = "south-west", "2" = "south-east", "3" = "north-west", "4" = "north-east")

env <- bind_rows(read.csv(file.path(out_dir, "block_environment_even.csv")),
                 read.csv(file.path(out_dir, "block_environment_biased.csv"))) %>%
  mutate(scenario = factor(scenario, levels = c("even", "biased")),
         block_name = block_names[as.character(block)])

cat("Real layers, per block:\n")
print(env %>% filter(layers == "real") %>% dplyr::select(scenario, block_name, n_presence, env_D, niche_D, shared, AUC, Boyce) %>% as.data.frame(), digits = 3)

niche_summary <- env %>%
  group_by(scenario, layers) %>%
  summarise(mean_niche_D = mean(niche_D, na.rm = TRUE), mean_env_D = mean(env_D), mean_shared = mean(shared), .groups = "drop")
cat("\nMean over blocks (fake: over all sets):\n")
print(as.data.frame(niche_summary), digits = 3)

# Share of fake sets whose mean niche_D reaches the real one
fake_means <- env %>% filter(layers == "fake") %>% group_by(scenario, set) %>% summarise(m = mean(niche_D, na.rm = TRUE), .groups = "drop")
real_means <- env %>% filter(layers == "real") %>% group_by(scenario) %>% summarise(real = mean(niche_D, na.rm = TRUE))
print(fake_means %>% left_join(real_means, by = "scenario") %>% group_by(scenario) %>%
        summarise(p_value = (sum(m >= real) + 1) / (n() + 1)) %>% as.data.frame())


# 3. Figures ----------------------------------------------------------------------------

# Figure 9: records by block in PC space
pc_points <- bind_rows(read.csv(file.path(out_dir, "block_pc_scores_even.csv")),
                       read.csv(file.path(out_dir, "block_pc_scores_biased.csv"))) %>%
  mutate(scenario = factor(scenario, levels = c("even", "biased")),
         layers   = factor(layers, levels = c("real", "fake set 1")),
         block    = factor(block_names[as.character(block)], levels = block_names))

fig9 <- ggplot() +
  geom_point(data = filter(pc_points, type == "background"), aes(PC1, PC2), colour = "grey85", size = 0.2) +
  geom_point(data = filter(pc_points, type == "presence"), aes(PC1, PC2, colour = block), size = 0.9) +
  scale_colour_brewer(palette = "Dark2", name = "Block") +
  facet_grid(scenario ~ layers) +
  labs(title = "Records by spatial block in environmental (PC) space",
       subtitle = "Grey: background. With real layers the records of every block should share one region (the niche); with fake layers they need not.",
       x = "PC1", y = "PC2") +
  theme_minimal()
ggsave(file.path(out_dir, "fig9_blocks_in_pca_space.png"), fig9, width = 11, height = 9, dpi = 150)

# Figure 10: per-block AUC against environmental similarity (real layers)
fig10 <- ggplot(filter(env, layers == "real"), aes(env_D, AUC, colour = niche_D)) +
  geom_point(size = 4) +
  geom_text(aes(label = block_name), vjust = -1.1, size = 3, colour = "grey20") +
  scale_colour_viridis_c(name = "niche_D", limits = c(0, 1)) +
  facet_wrap(~ scenario) +
  labs(title = "Does a block score fall only where its climate is new?",
       subtitle = "Per-block AUC of the chosen model (real layers) against env_D (1 = held-out climate like the training blocks')",
       x = "env_D: held-out environment against training environment", y = "AUC on the held-out block") +
  theme_minimal()
ggsave(file.path(out_dir, "fig10_block_auc_vs_env.png"), fig10, width = 10, height = 5, dpi = 150)

# Figure 11: niche_D per block, real against fake layers
fig11 <- ggplot(env, aes(block_name, niche_D)) +
  geom_boxplot(data = filter(env, layers == "fake"), fill = "grey85", outlier.size = 0.5) +
  geom_point(data = filter(env, layers == "real"), colour = "#c0392b", size = 3) +
  facet_wrap(~ scenario) +
  labs(title = "Do the records occupy the same environmental niche in every block?",
       subtitle = "niche_D of each held-out block against the other three. Grey: 30 fake-layer sets. Red: real layers.",
       x = "Held-out block", y = "niche_D (Schoener's D, occupancy-corrected)") +
  theme_minimal()
ggsave(file.path(out_dir, "fig11_niche_D_real_vs_fake.png"), fig11, width = 10, height = 5, dpi = 150)

cat("Figures written to", out_dir, "\n")

# End of the script
