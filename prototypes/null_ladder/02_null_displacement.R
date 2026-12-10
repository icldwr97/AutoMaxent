##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Null ladder, step 4b: null B, rigid displacement of the records           #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Uses the two virtual species from 01_simulated_species.R (even and biased
# recording). For each, the whole set of records is rotated and shifted at
# random many times (Functions/Null_displacement.R). The pipeline's chosen
# MaxEnt settings are fitted to each displaced set against the same
# background, and scored on a random split and on spatial blocks.
#
# Question: how much of each model's score survives once the records no
# longer sit where the species is? The real score must clear the null scores.
#
# Expectation: both species should clear their nulls, since both carry a
# real signal. The margin should be smaller for biased recording: its
# records are more clustered, so displaced copies of them still score well.
# In 01 the biased run had the higher AUC despite the worse map; if null B
# works, the margin over the null should put the two in the right order.
#
# Fairness: a displaced set keeps only the points that land on land (at least
# 70%, often fewer than all 300). The real records are therefore scored on
# random subsets of 75% of the points, repeated, so sizes are comparable.
#
# Outputs (in ./output):
#   null_scores_even.csv, null_scores_biased.csv - one row per real or null fit
#   null_summary.csv            - real median, null 95th percentile, margin, p-value
#   fig4_displacement_example.png - real records and one displaced copy, per species
#   fig5_null_vs_real.png       - null distributions with the real scores marked
#
# Run from the repository root, one species per process (about 20 minutes each):
#   Rscript prototypes/null_ladder/02_null_displacement.R even
#   Rscript prototypes/null_ladder/02_null_displacement.R biased
# then with no argument to combine and draw the figures:
#   Rscript prototypes/null_ladder/02_null_displacement.R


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
source("Functions/Null_displacement.R")
source("Functions/auto_MaxEnt.R")

sf_use_s2(FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

worldclim_file <- "/Users/david.redding/Documents/Documents/andes/Resample_rast.tif"

out_dir <- "prototypes/null_ladder/output"

n_null     <- 49     # displaced copies per species
n_real     <- 10     # repeated scorings of the real records
real_share <- 0.75   # share of real records used in each repeat (see Fairness)

cmd_args <- commandArgs(trailingOnly = TRUE)


# 1. Fit and nulls for one species (when a scenario is given) ----------------------

if (length(cmd_args) >= 1) {

  scenario <- cmd_args[1]
  if (length(cmd_args) == 2) n_null <- as.numeric(cmd_args[2])   # e.g. 2 for a quick test

  set.seed(2024)

  # 1.a Predictors and study area, as in 01
  europe_box <- ext(-10, 35, 35, 60)
  world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

  local_stack <- rast(worldclim_file)
  bio_all     <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]
  bio_europe  <- crop(bio_all, europe_box)
  bio_europe  <- mask(bio_europe, vect(world_land))

  valid_cells <- rast(file.path(out_dir, "true_suitability.tif"))   # non-NA = land in the box

  europe_polygon <- st_as_sf(as.polygons(europe_box, crs = "EPSG:4326"))

  # 1.b The pipeline's fit to the real records (same call as 01, so the same result)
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

  # The best model by AICc gives the settings used for every null
  best_model <- fit$AICc$model.id[1]
  best_args  <- fit$ARGS[[best_model]]
  cat("Settings from", best_model, ":", paste(best_args[grepl("betamultiplier|^no", best_args)], collapse = " "), "\n")

  # Background: the pipeline's own background points and values
  is_bg  <- fit$block.groups$presence == 0
  bg_xy  <- as.matrix(fit$block.groups[is_bg, c("X", "Y")])
  bg_env <- as.data.frame(fit$mod.data)[is_bg, fit$variables, drop = FALSE]

  real_xy <- as.matrix(presence[, c("decimalLongitude", "decimalLatitude")])

  work_dir <- file.path(tempdir(), paste0("null_", scenario))

  # 1.c Real records, scored n_real times on random subsets
  real_scores <- list()
  for (i in 1:n_real) {
    subset_rows <- sample(nrow(real_xy), round(nrow(real_xy) * real_share))
    real_scores[[i]] <- score_point_set(p_xy = real_xy[subset_rows, ], bg_xy = bg_xy, bg_env = bg_env,
                                        predictors = bio_europe, args = best_args, path_root = work_dir)
  }
  real_scores <- as.data.frame(do.call(rbind, real_scores)) %>%
    mutate(type = "real", angle_deg = 0, shift_x_km = 0, shift_y_km = 0, kept = real_share)

  # 1.d Displaced records, n_null times
  null_scores  <- list()
  example_move <- NULL

  for (i in 1:n_null) {
    move <- displace_points(xy = real_xy, valid = valid_cells, min_keep = 0.7)
    if (i == 1) example_move <- move$xy

    scores <- score_point_set(p_xy = move$xy, bg_xy = bg_xy, bg_env = bg_env,
                              predictors = bio_europe, args = best_args, path_root = work_dir)

    null_scores[[i]] <- data.frame(t(scores), type = "null",
                                   angle_deg = move$angle_deg,
                                   shift_x_km = move$shift_km[1], shift_y_km = move$shift_km[2],
                                   kept = move$kept)
    cat("null", i, "of", n_null, "- block AUC", round(scores["block.AUC"], 3), "\n")
  }
  null_scores <- do.call(rbind, null_scores)

  all_scores <- bind_rows(real_scores, null_scores) %>% mutate(scenario = scenario, model = best_model)
  write.csv(all_scores, file.path(out_dir, paste0("null_scores_", scenario, ".csv")), row.names = FALSE)

  # The example displacement, for the map
  write.csv(data.frame(x = example_move[, 1], y = example_move[, 2], scenario = scenario),
            file.path(out_dir, paste0("null_example_", scenario, ".csv")), row.names = FALSE)

  quit(save = "no")
}


# 2. Combine the two species ------------------------------------------------------------

scores <- bind_rows(read.csv(file.path(out_dir, "null_scores_even.csv")),
                    read.csv(file.path(out_dir, "null_scores_biased.csv"))) %>%
  mutate(scenario = factor(scenario, levels = c("even", "biased")))

scores_long <- scores %>%
  pivot_longer(c(random.AUC, random.Boyce, block.AUC, block.Boyce), names_to = "metric", values_to = "score") %>%
  mutate(metric = factor(metric, levels = c("random.AUC", "block.AUC", "random.Boyce", "block.Boyce")))

# Real median, null 95th percentile, margin and an empirical p-value
summary_table <- scores_long %>%
  group_by(scenario, metric) %>%
  summarise(real_median = median(score[type == "real"], na.rm = TRUE),
            null_median = median(score[type == "null"], na.rm = TRUE),
            null_95     = quantile(score[type == "null"], 0.95, na.rm = TRUE),
            margin      = real_median - null_95,
            p_value     = (sum(score[type == "null"] >= real_median, na.rm = TRUE) + 1) / (sum(type == "null") + 1),
            .groups = "drop")

print(as.data.frame(summary_table), digits = 3)
write.csv(summary_table, file.path(out_dir, "null_summary.csv"), row.names = FALSE)

cat("\nNull placements - share of points kept: median",
    round(median(scores$kept[scores$type == "null"]), 2), "\n")


# 3. Figures ----------------------------------------------------------------------------

# Figure 4: the real records and one displaced copy, on the true suitability
truth_df <- as.data.frame(rast(file.path(out_dir, "true_suitability.tif")), xy = TRUE, na.rm = TRUE)

real_points <- bind_rows(
  read.csv(file.path(out_dir, "records_even.csv"))   %>% mutate(scenario = "even"),
  read.csv(file.path(out_dir, "records_biased.csv")) %>% mutate(scenario = "biased")
) %>% transmute(x = decimalLongitude, y = decimalLatitude, scenario, set = "real records")

moved_points <- bind_rows(
  read.csv(file.path(out_dir, "null_example_even.csv")),
  read.csv(file.path(out_dir, "null_example_biased.csv"))
) %>% mutate(set = "one displaced copy")

map_points <- bind_rows(real_points, moved_points) %>%
  mutate(scenario = factor(scenario, levels = c("even", "biased"), labels = c("Even recording", "Biased recording")),
         set      = factor(set, levels = c("real records", "one displaced copy")))

fig4 <- ggplot() +
  geom_raster(data = truth_df, aes(x, y, fill = true_suitability)) +
  geom_point(data = map_points, aes(x, y), size = 0.5, colour = "white") +
  scale_fill_viridis_c(name = "True\nsuitability", limits = c(0, 1)) +
  facet_grid(set ~ scenario) +
  coord_equal() +
  labs(title = "Null B: the whole set of records rotated and shifted as one body",
       subtitle = "Clustering is kept; the link between records and environment is broken. Points landing off land are dropped.",
       x = NULL, y = NULL) +
  theme_minimal()
ggsave(file.path(out_dir, "fig4_displacement_example.png"), fig4, width = 12, height = 8, dpi = 150)

# Figure 5: null distributions with the real scores marked
real_marks <- summary_table %>% dplyr::select(scenario, metric, real_median)
null_marks <- summary_table %>% dplyr::select(scenario, metric, null_95)

fig5 <- ggplot(filter(scores_long, type == "null"), aes(score)) +
  geom_histogram(bins = 20, fill = "grey70", colour = "white") +
  geom_vline(data = null_marks, aes(xintercept = null_95), linetype = 2, colour = "grey30") +
  geom_vline(data = real_marks, aes(xintercept = real_median), colour = "#c0392b", linewidth = 1) +
  geom_rug(data = filter(scores_long, type == "real"), aes(score), colour = "#c0392b", sides = "b") +
  facet_grid(scenario ~ metric, scales = "free_x") +
  labs(title = "Real scores against displaced-record nulls",
       subtitle = "Grey: displaced copies. Dashed: their 95th percentile. Red line: real median (rug: each real repeat).",
       x = "Score", y = "Number of nulls") +
  theme_minimal()
ggsave(file.path(out_dir, "fig5_null_vs_real.png"), fig5, width = 13, height = 6, dpi = 150)

cat("Figures and summary written to", out_dir, "\n")

# End of the script
