##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Null ladder, step 4c: null A, spectrum-matched surrogate layers           #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# The closest analogue of the paintings of Fourcade et al. (2018). The real
# records stay where they are; the environmental layers are replaced by fake
# layers with the same spatial smoothness, distribution of values and
# correlations between layers, but no link to the species
# (Functions/Null_surrogates.R). The pipeline's chosen MaxEnt settings are
# fitted to the real records on each fake set and scored on a random split
# and on spatial blocks.
#
# Question: how much of the score can any environment with this spatial
# structure buy? The real score must clear the surrogate scores.
#
# Expectation (Fourcade et al.): fake layers score well under the random
# split, because test records sit among training records, and collapse under
# blocks. The gap between the two is the inflation due to autocorrelation.
#
# Dissimilarity (design note, section 3.3): smooth fake layers can resemble
# the real ones by chance. For each set, and each species, we record the
# largest cell-by-cell |r| with a real layer and the Mantel r between the
# records' distances in PCA space (real against fake). Sets with Mantel
# r > 0.3, fixed in advance, are flagged; results are given with and
# without them, and fig7 shows how null scores change with both measures.
#
# Outputs (in ./output):
#   surrogate_scores_even.csv, surrogate_scores_biased.csv - one row per fit
#   surrogate_summary.csv     - real median, null 95th percentile, margin, p
#   fig6_surrogate_example.png - real layers beside two fake sets
#   fig7_null_vs_similarity.png - null score against Mantel r and max |r|
#   fig8_surrogate_vs_real.png  - null distributions with real scores marked
#
# Run from the repository root, one species per process (about an hour each):
#   Rscript prototypes/null_ladder/03_null_surrogates.R even
#   Rscript prototypes/null_ladder/03_null_surrogates.R biased
# then with no argument to combine and draw the figures:
#   Rscript prototypes/null_ladder/03_null_surrogates.R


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
source("Functions/Null_displacement.R")   # score_point_set()
source("Functions/Null_surrogates.R")
source("Functions/auto_MaxEnt.R")

sf_use_s2(FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

worldclim_file <- "/Users/david.redding/Documents/Documents/andes/Resample_rast.tif"

out_dir <- "prototypes/null_ladder/output"

n_sets        <- 99    # fake layer sets (each set i is generated with seed i)
n_real        <- 10    # repeated scorings of the real records (random split varies)
mantel_cutoff <- 0.3   # fixed in advance (design note, section 3.3)

# Predictors and study area, as in 01
europe_box <- ext(-10, 35, 35, 60)
world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

local_stack <- rast(worldclim_file)
bio_all     <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]
bio_europe  <- crop(bio_all, europe_box)
bio_europe  <- mask(bio_europe, vect(world_land))

cmd_args <- commandArgs(trailingOnly = TRUE)


# 1. Fit and nulls for one species (when a scenario is given) ----------------------

if (length(cmd_args) >= 1) {

  scenario <- cmd_args[1]
  if (length(cmd_args) == 2) n_sets <- as.numeric(cmd_args[2])   # e.g. 2 for a quick test

  europe_polygon <- st_as_sf(as.polygons(europe_box, crs = "EPSG:4326"))

  # 1.a The pipeline's fit to the real records (same call as 01, so the same result)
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
  real_xy <- as.matrix(presence[, c("decimalLongitude", "decimalLatitude")])

  real_layers <- bio_europe[[used_vars]]

  work_dir <- file.path(tempdir(), paste0("surrogate_", scenario))

  # Background values on any set of layers
  bg_values <- function(layers) {
    terra::extract(layers, data.frame(x = bg_xy[, 1], y = bg_xy[, 2]))[, names(layers), drop = FALSE]
  }

  set.seed(2025)

  # 1.b Real layers, scored n_real times (the random split changes each time)
  real_bg     <- bg_values(real_layers)
  real_scores <- list()
  for (i in 1:n_real) {
    real_scores[[i]] <- score_point_set(p_xy = real_xy, bg_xy = bg_xy, bg_env = real_bg,
                                        predictors = real_layers, args = best_args, path_root = work_dir)
  }
  real_scores <- as.data.frame(do.call(rbind, real_scores)) %>%
    mutate(type = "real", set = 0, max_abs_r = 1, mantel_r = 1)

  # 1.c Fake layer sets
  null_scores <- list()

  for (i in 1:n_sets) {
    fake_layers <- iaaft_surrogates(real_layers, n_iter = 30, aggregate_factor = 4, seed = i)
    checks      <- surrogate_checks(real_layers, fake_layers, real_xy)

    scores <- score_point_set(p_xy = real_xy, bg_xy = bg_xy, bg_env = bg_values(fake_layers),
                              predictors = fake_layers, args = best_args, path_root = work_dir)

    null_scores[[i]] <- data.frame(t(scores), type = "null", set = i,
                                   max_abs_r = max(abs(checks$cell_r)),
                                   mantel_r  = checks$mantel_r)
    cat("set", i, "of", n_sets, "- Mantel", round(checks$mantel_r, 2),
        "- random AUC", round(scores["random.AUC"], 3), "- block AUC", round(scores["block.AUC"], 3), "\n")
  }
  null_scores <- do.call(rbind, null_scores)

  all_scores <- bind_rows(real_scores, null_scores) %>% mutate(scenario = scenario, model = best_model)
  write.csv(all_scores, file.path(out_dir, paste0("surrogate_scores_", scenario, ".csv")), row.names = FALSE)

  quit(save = "no")
}


# 2. Combine the two species ------------------------------------------------------------

scores <- bind_rows(read.csv(file.path(out_dir, "surrogate_scores_even.csv")),
                    read.csv(file.path(out_dir, "surrogate_scores_biased.csv"))) %>%
  mutate(scenario = factor(scenario, levels = c("even", "biased")),
         passes   = type == "real" | mantel_r <= mantel_cutoff)

scores_long <- scores %>%
  pivot_longer(c(random.AUC, random.Boyce, block.AUC, block.Boyce), names_to = "metric", values_to = "score") %>%
  mutate(metric = factor(metric, levels = c("random.AUC", "block.AUC", "random.Boyce", "block.Boyce")))

# Real median, null 95th percentile, margin and p-value: all sets, and passing sets only
summarise_nulls <- function(d, label) {
  d %>%
    group_by(scenario, metric) %>%
    summarise(null_sets   = label,
              n_null      = sum(type == "null"),
              real_median = median(score[type == "real"], na.rm = TRUE),
              null_median = median(score[type == "null"], na.rm = TRUE),
              null_95     = quantile(score[type == "null"], 0.95, na.rm = TRUE),
              margin      = real_median - null_95,
              p_value     = (sum(score[type == "null"] >= real_median, na.rm = TRUE) + 1) / (sum(type == "null") + 1),
              .groups = "drop")
}

summary_table <- bind_rows(summarise_nulls(scores_long, "all"),
                           summarise_nulls(filter(scores_long, passes), "Mantel r <= 0.3"))

print(as.data.frame(summary_table), digits = 3)
write.csv(summary_table, file.path(out_dir, "surrogate_summary.csv"), row.names = FALSE)

# Autocorrelation inflation: how far the fake layers fall from random split to blocks
inflation <- scores %>% filter(type == "null") %>%
  group_by(scenario) %>%
  summarise(random_AUC = median(random.AUC), block_AUC = median(block.AUC),
            random_Boyce = median(random.Boyce), block_Boyce = median(block.Boyce, na.rm = TRUE))
cat("\nMedian fake-layer scores, random split against blocks:\n")
print(as.data.frame(inflation), digits = 3)


# 3. Figures ----------------------------------------------------------------------------

used_vars   <- c("wc2.1_2.5m_bio_1", "wc2.1_2.5m_bio_15")
real_layers <- bio_europe[[used_vars]]

# Figure 6: two real layers beside the fake sets with the lowest and highest Mantel r
set_checks <- scores %>% filter(type == "null", scenario == "even") %>% arrange(mantel_r)
low_set    <- set_checks$set[1]
high_set   <- set_checks$set[nrow(set_checks)]

all_vars  <- unique(read.csv(file.path(out_dir, "recovery.csv"))$variables_kept)
all_vars  <- strsplit(all_vars[1], " ")[[1]]
fake_low  <- iaaft_surrogates(bio_europe[[all_vars]], n_iter = 30, aggregate_factor = 4, seed = low_set)[[used_vars]]
fake_high <- iaaft_surrogates(bio_europe[[all_vars]], n_iter = 30, aggregate_factor = 4, seed = high_set)[[used_vars]]

layer_df <- function(r, label) {
  as.data.frame(r, xy = TRUE, na.rm = TRUE) %>%
    pivot_longer(-c(x, y), names_to = "variable", values_to = "value") %>%
    group_by(variable) %>% mutate(value = scale(value)[, 1]) %>% ungroup() %>%
    mutate(set = label)
}

fig6_data <- bind_rows(
  layer_df(real_layers, "Real"),
  layer_df(fake_low,  paste0("Fake set ", low_set,  " (Mantel r = ", round(set_checks$mantel_r[1], 2), ")")),
  layer_df(fake_high, paste0("Fake set ", high_set, " (Mantel r = ", round(set_checks$mantel_r[nrow(set_checks)], 2), ")"))
) %>% mutate(set = factor(set, levels = unique(set)),
             variable = recode(variable, wc2.1_2.5m_bio_1 = "Annual mean temperature (bio1)",
                               wc2.1_2.5m_bio_15 = "Precipitation seasonality (bio15)"))

fig6 <- ggplot(fig6_data, aes(x, y, fill = value)) +
  geom_raster() +
  scale_fill_viridis_c(name = "Standardised\nvalue", option = "magma") +
  facet_grid(variable ~ set) +
  coord_equal() +
  labs(title = "Null A: fake layers with the real layers' smoothness and distribution, but no link to the species",
       subtitle = "Mantel r for the even-recording species: low = records arranged differently in environmental space; high = too like the real layers",
       x = NULL, y = NULL) +
  theme_minimal()
ggsave(file.path(out_dir, "fig6_surrogate_example.png"), fig6, width = 14, height = 7, dpi = 150)

# Figure 7: does a fake set score higher when it resembles the real layers?
fig7_data <- scores %>% filter(type == "null") %>%
  pivot_longer(c(mantel_r, max_abs_r), names_to = "similarity", values_to = "similarity_value") %>%
  mutate(similarity = recode(similarity, mantel_r = "Mantel r (records in PCA space)",
                             max_abs_r = "Largest cell-by-cell |r| with a real layer"))

real_lines <- scores %>% filter(type == "real") %>% group_by(scenario) %>% summarise(block.AUC = median(block.AUC))

fig7 <- ggplot(fig7_data, aes(similarity_value, block.AUC)) +
  geom_hline(data = real_lines, aes(yintercept = block.AUC), colour = "#c0392b") +
  geom_point(colour = "grey40") +
  geom_smooth(method = "lm", se = FALSE, colour = "#1b6ca8") +
  facet_grid(scenario ~ similarity, scales = "free_x") +
  labs(title = "Do fake layers that resemble the real ones score higher?",
       subtitle = "Each point is one fake set (block AUC). Red line: real layers.",
       x = "Similarity to the real layers", y = "Block AUC") +
  theme_minimal()
ggsave(file.path(out_dir, "fig7_null_vs_similarity.png"), fig7, width = 10, height = 7, dpi = 150)

# Figure 8: null distributions (passing sets) with the real scores marked
passing    <- filter(scores_long, passes)
real_marks <- filter(summary_table, null_sets != "all")

fig8 <- ggplot(filter(passing, type == "null"), aes(score)) +
  geom_histogram(bins = 20, fill = "grey70", colour = "white") +
  geom_vline(data = real_marks, aes(xintercept = null_95), linetype = 2, colour = "grey30") +
  geom_vline(data = real_marks, aes(xintercept = real_median), colour = "#c0392b", linewidth = 1) +
  geom_rug(data = filter(passing, type == "real"), aes(score), colour = "#c0392b", sides = "b") +
  facet_grid(scenario ~ metric, scales = "free_x") +
  labs(title = "Real layers against fake layers (sets with Mantel r <= 0.3)",
       subtitle = "Grey: fake sets. Dashed: their 95th percentile. Red line: real median (rug: each real repeat).",
       x = "Score", y = "Number of fake sets") +
  theme_minimal()
ggsave(file.path(out_dir, "fig8_surrogate_vs_real.png"), fig8, width = 13, height = 6, dpi = 150)

cat("Figures and summary written to", out_dir, "\n")

# End of the script
