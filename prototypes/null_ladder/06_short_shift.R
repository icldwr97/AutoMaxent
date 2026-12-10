##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Null ladder step 4e: scores and response curves against shift distance   #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Why (design note, section 3.2, null B): moving records several hundred
# kilometres puts them in another climate and will always change the model.
# The question here is narrower: over what distance does the model depend
# on where the records exactly are? If scores and response curves barely
# change when every record moves 25 or 50 km, the model is reading broad
# climate gradients, and its curves say nothing finer than that. Whether
# that is good or bad depends on how far each covariate is correlated with
# itself in space, so the curve is read against that distance.
#
# Two kinds of move at each distance (5, 10, 25, 50, 100 km):
#   - rigid shift: all records move together (clustering kept);
#   - jitter: each record moves in its own direction (as location error would).
# Distance 0 is the real records. Each set is scored as in 02 and 03 and
# fitted once on all records to give response curves for bio1 and bio15
# (the two true niche axes) and a match to the true suitability.
#
# The same 5 species x 2 recording schemes as 05_replicates.R.
#
# Outputs (in ./output/short_shift):
#   shift_r<k>_<scheme>.csv    - scores, match to truth, peak positions, per set
#   curves_r<k>_<scheme>.csv   - response curves, per set
#   points_r1_<scheme>.csv     - example moved records (50 km), for the map
#   autocorrelation.csv        - distance at which each covariate's correlation falls to 0.5
#   shift_summary.csv          - medians per species x scheme x kind x distance
#   fig14_scores_vs_distance.png
#   fig15_truth_vs_distance.png
#   fig16_response_curves.png
#   fig17_moved_points_map.png
#
# Run from the repository root; one job about 20 minutes:
#   Rscript prototypes/null_ladder/06_short_shift.R <replicate 1-5> <even|biased> [n_repeats]
# then with no argument to combine:
#   Rscript prototypes/null_ladder/06_short_shift.R


# 0. Packages and functions ------------------------------------------------------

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
source("Functions/Null_displacement.R")   # score_point_set(), shift_points(), jitter_points(), response_curves()
source("Functions/auto_MaxEnt.R")
source("prototypes/null_ladder/simulate_species.R")

sf_use_s2(FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

worldclim_file <- "/Users/david.redding/Documents/Documents/andes/Resample_rast.tif"

out_dir <- "prototypes/null_ladder/output/short_shift"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

distances <- c(5, 10, 25, 50, 100)   # km
n_repeats <- 10                      # sets per kind x distance (and repeats of the real records)
true_vars <- c("wc2.1_2.5m_bio_1", "wc2.1_2.5m_bio_15")

cmd_args <- commandArgs(trailingOnly = TRUE)

# Predictors and study area, as in 01 (needed by both the jobs and the combine step)
europe_box <- ext(-10, 35, 35, 60)
world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

local_stack <- rast(worldclim_file)
bio_all     <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]
bio_europe  <- crop(bio_all, europe_box)
bio_europe  <- mask(bio_europe, vect(world_land))


# 1. One job: one species, one recording scheme ------------------------------------

if (length(cmd_args) >= 2) {

  replicate <- as.numeric(cmd_args[1])
  scheme    <- cmd_args[2]
  if (length(cmd_args) == 3) n_repeats <- as.numeric(cmd_args[3])
  job <- paste0("r", replicate, "_", scheme)

  europe_polygon <- st_as_sf(as.polygons(europe_box, crs = "EPSG:4326"))

  # 1.a The species and the pipeline's fit, exactly as in 05
  species  <- simulate_species(replicate, bio_europe, world_land)
  presence <- species[[scheme]]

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

  best_args   <- fit$ARGS[[fit$AICc$model.id[1]]]
  used_vars   <- fit$variables
  real_layers <- bio_europe[[used_vars]]
  args_fixed  <- c(best_args[!grepl("^randomtestpoints=", best_args)], "randomtestpoints=0")

  is_bg  <- fit$block.groups$presence == 0
  bg_xy  <- as.matrix(fit$block.groups[is_bg, c("X", "Y")])
  p_xy   <- as.matrix(presence[, c("decimalLongitude", "decimalLatitude")])
  bg_env <- terra::extract(real_layers, data.frame(x = bg_xy[, 1], y = bg_xy[, 2]))[, used_vars, drop = FALSE]

  # Truth at the background points, to match each model against
  truth_bg <- terra::extract(species$truth, data.frame(x = bg_xy[, 1], y = bg_xy[, 2]))[, "true_suitability"]

  valid    <- real_layers[[1]]   # land inside the study area
  work_dir <- file.path(tempdir(), paste0("shift_", job))
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(3025 + replicate)

  # 1.b Score one set of records and fit it once for curves and match to truth
  run_set <- function(points, kind, distance, set) {

    scores <- score_point_set(p_xy = points, bg_xy = bg_xy, bg_env = bg_env,
                              predictors = real_layers, args = best_args, path_root = work_dir)

    p_env <- terra::extract(real_layers, data.frame(x = points[, 1], y = points[, 2]))[, used_vars, drop = FALSE]
    p_env <- p_env[complete.cases(p_env), , drop = FALSE]

    full_path  <- file.path(work_dir, "full")
    dir.create(full_path, showWarnings = FALSE)
    full_model <- dismo::maxent(x = rbind(p_env, bg_env), p = c(rep(1, nrow(p_env)), rep(0, nrow(bg_env))),
                                args = args_fixed, path = full_path)
    unlink(full_path, recursive = TRUE, force = TRUE)

    # Match to truth over the background points
    predicted_bg <- dismo::predict(full_model, bg_env)
    match_truth  <- cor(predicted_bg, truth_bg, method = "spearman", use = "complete.obs")

    curves <- response_curves(full_model, bg_env, intersect(true_vars, used_vars)) %>%
      mutate(kind = kind, distance = distance, set = set)

    peaks <- curves %>% group_by(variable) %>% summarise(peak = value[which.max(response)], .groups = "drop")

    row <- data.frame(t(scores), kind = kind, distance = distance, set = set, match_truth = match_truth,
                      peak_bio1  = peaks$peak[peaks$variable == true_vars[1]][1],
                      peak_bio15 = peaks$peak[peaks$variable == true_vars[2]][1])

    cat(job, kind, distance, "km set", set, "- block AUC", round(scores["block.AUC"], 3),
        "match to truth", round(match_truth, 3), "\n")

    return(list(row = row, curves = curves))
  }

  results <- list()

  # 1.c The real records (distance 0), repeated for the random parts of the scoring
  for (i in 1:n_repeats) {
    results[[length(results) + 1]] <- run_set(p_xy, "real", 0, i)
  }

  # 1.d Shifted and jittered records
  example_points <- list()

  for (d in distances) {
    for (i in 1:n_repeats) {

      shifted  <- shift_points(p_xy, valid, distance_km = d)
      jittered <- jitter_points(p_xy, valid, distance_km = d)

      results[[length(results) + 1]] <- run_set(shifted$xy,  "rigid shift", d, i)
      results[[length(results) + 1]] <- run_set(jittered$xy, "jitter",      d, i)

      # Keep one example of each at 50 km for the map
      if (d == 50 && i == 1) {
        example_points <- rbind(data.frame(kind = "real",        x = p_xy[, 1],         y = p_xy[, 2]),
                                data.frame(kind = "rigid shift", x = shifted$xy[, 1],  y = shifted$xy[, 2]),
                                data.frame(kind = "jitter",      x = jittered$xy[, 1], y = jittered$xy[, 2]))
      }
    }
  }

  rows   <- do.call(rbind, lapply(results, `[[`, "row"))
  curves <- do.call(rbind, lapply(results, `[[`, "curves"))

  truth_peaks <- data.frame(true_peak_bio1 = species$info$temp_optimum, true_peak_bio15 = species$info$season_optimum)

  write.csv(cbind(rows, truth_peaks, replicate = replicate, scheme = scheme),
            file.path(out_dir, paste0("shift_", job, ".csv")), row.names = FALSE)
  write.csv(curves %>% mutate(replicate = replicate, scheme = scheme),
            file.path(out_dir, paste0("curves_", job, ".csv")), row.names = FALSE)
  if (replicate == 1) {
    write.csv(example_points, file.path(out_dir, paste0("points_", job, ".csv")), row.names = FALSE)
  }

  quit(save = "no")
}


# 2. Combine all jobs ------------------------------------------------------------------

read_all <- function(prefix) {
  files <- list.files(out_dir, pattern = paste0("^", prefix, "_r.*\\.csv$"), full.names = TRUE)
  bind_rows(lapply(files, read.csv))
}

shifts <- read_all("shift") %>% mutate(scheme = factor(scheme, levels = c("even", "biased")))
curves <- read_all("curves") %>% mutate(scheme = factor(scheme, levels = c("even", "biased")))

# 2.a How far is each covariate correlated with itself? Distance at which the
#     correlation between cell values falls to 0.5 (2000 random land cells,
#     all pairs, 10 km distance bins)
set.seed(1)
sample_cells <- spatSample(bio_europe[[true_vars]], 2000, method = "random", na.rm = TRUE, xy = TRUE)
cells_m      <- st_coordinates(st_transform(st_as_sf(sample_cells, coords = c("x", "y"), crs = 4326), "EPSG:3035"))
pair_km      <- as.matrix(dist(cells_m)) / 1000
upper        <- upper.tri(pair_km)

autocorrelation <- list()
for (v in true_vars) {
  z     <- as.numeric(scale(sample_cells[[v]]))
  prods <- outer(z, z)[upper]
  bins  <- cut(pair_km[upper], breaks = seq(0, 1000, by = 10))
  correlogram <- tapply(prods, bins, mean)
  half_km     <- seq(5, 995, by = 10)[which(correlogram < 0.5)[1]]
  autocorrelation[[v]] <- data.frame(variable = v, half_correlation_km = half_km)
}
autocorrelation <- do.call(rbind, autocorrelation)
write.csv(autocorrelation, file.path(out_dir, "autocorrelation.csv"), row.names = FALSE)
cat("Distance at which each true covariate's correlation falls to 0.5:\n")
print(autocorrelation)

# 2.b Medians per species x scheme x kind x distance. The real records appear
#     at distance 0 under both kinds, so each curve starts from the same point.
real_rows <- shifts %>% filter(kind == "real")
long <- bind_rows(shifts %>% filter(kind != "real"),
                  real_rows %>% mutate(kind = "rigid shift"),
                  real_rows %>% mutate(kind = "jitter")) %>%
  mutate(peak_error_bio1  = abs(peak_bio1 - true_peak_bio1),
         peak_error_bio15 = abs(peak_bio15 - true_peak_bio15))

summary_table <- long %>%
  group_by(replicate, scheme, kind, distance) %>%
  summarise(across(c(random.AUC, block.AUC, random.Boyce, block.Boyce, match_truth,
                     peak_error_bio1, peak_error_bio15, n_presence), median), .groups = "drop")
write.csv(summary_table, file.path(out_dir, "shift_summary.csv"), row.names = FALSE)

# Change from distance 0, averaged over species
change <- summary_table %>%
  group_by(replicate, scheme, kind) %>%
  mutate(across(c(random.AUC, block.AUC, random.Boyce, block.Boyce, match_truth),
                ~ .x - .x[distance == 0])) %>%
  group_by(scheme, kind, distance) %>%
  summarise(across(c(random.AUC, block.AUC, random.Boyce, block.Boyce, match_truth), mean), .groups = "drop")
cat("\nMean change from the real records, over 5 species:\n")
print(as.data.frame(change), digits = 2)


# 3. Figures ----------------------------------------------------------------------------

kind_colours <- c("rigid shift" = "#1b6ca8", "jitter" = "#d35400")
# The autocorrelation distances (300-400 km) lie far beyond the largest move,
# so they are given in the subtitles rather than drawn (a line would squash the axis)
half_text <- paste0("bio1 and bio15 keep half their spatial correlation out to ",
                    paste(autocorrelation$half_correlation_km, collapse = " and "), " km")

# Figure 14: the four scores against distance, one thin line per species
score_long <- summary_table %>%
  pivot_longer(c(random.AUC, block.AUC, random.Boyce, block.Boyce), names_to = "metric", values_to = "score") %>%
  mutate(metric = factor(metric, levels = c("random.AUC", "block.AUC", "random.Boyce", "block.Boyce")))
score_mean <- score_long %>% group_by(scheme, kind, distance, metric) %>% summarise(score = mean(score), .groups = "drop")

fig14 <- ggplot(score_long, aes(distance, score, colour = kind)) +
  geom_line(aes(group = interaction(replicate, kind)), alpha = 0.3) +
  geom_line(data = score_mean, linewidth = 1.2) +
  geom_point(data = score_mean, size = 1.8) +
  scale_x_continuous(trans = "sqrt", breaks = c(0, distances)) +
  scale_colour_manual(values = kind_colours, name = NULL) +
  facet_grid(scheme ~ metric) +
  labs(title = "How far must the records move before the scores notice?",
       subtitle = paste0("Thin lines: 5 species (median of ", n_repeats,
                         " sets); thick: mean. ", half_text),
       x = "Distance moved (km, square-root scale)", y = "Score") +
  theme_minimal() + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "fig14_scores_vs_distance.png"), fig14, width = 13, height = 6.5, dpi = 150)

# Figure 15: match to truth and error in the fitted optimum against distance
truth_long <- summary_table %>%
  pivot_longer(c(match_truth, peak_error_bio1, peak_error_bio15), names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(measure, levels = c("match_truth", "peak_error_bio1", "peak_error_bio15"),
                          labels = c("Match to true suitability (Spearman)",
                                     "Error in fitted bio1 optimum (deg C)",
                                     "Error in fitted bio15 optimum (%)")))
truth_mean <- truth_long %>% group_by(scheme, kind, distance, measure) %>% summarise(value = mean(value), .groups = "drop")

fig15 <- ggplot(truth_long, aes(distance, value, colour = kind)) +
  geom_line(aes(group = interaction(replicate, kind)), alpha = 0.3) +
  geom_line(data = truth_mean, linewidth = 1.2) +
  geom_point(data = truth_mean, size = 1.8) +
  scale_x_continuous(trans = "sqrt", breaks = c(0, distances)) +
  scale_colour_manual(values = kind_colours, name = NULL) +
  facet_wrap(scheme ~ measure, scales = "free_y", ncol = 3) +
  labs(title = "Does the model still find the true niche when the records move?",
       subtitle = paste0("Thin lines: 5 species; thick: mean. ", half_text),
       x = "Distance moved (km, square-root scale)", y = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "fig15_truth_vs_distance.png"), fig15, width = 12, height = 6.5, dpi = 150)

# Figure 16: response curves for species 1, real records against moved ones, with the truth
info_r1 <- shifts %>% filter(replicate == 1) %>% slice(1)
true_curves <- curves %>% filter(replicate == 1) %>% distinct(variable, value) %>%
  mutate(response = ifelse(variable == true_vars[1],
                           exp(-(value - info_r1$true_peak_bio1)^2 / (2 * 1.5^2)),
                           exp(-(value - info_r1$true_peak_bio15)^2 / (2 * 6^2))))

curves_r1 <- curves %>% filter(replicate == 1, kind != "real") %>%
  mutate(variable = ifelse(variable == true_vars[1], "bio1", "bio15"))
real_r1   <- curves %>% filter(replicate == 1, kind == "real", set == 1) %>%
  mutate(variable = ifelse(variable == true_vars[1], "bio1", "bio15"))
true_curves <- true_curves %>% mutate(variable = ifelse(variable == true_vars[1], "bio1", "bio15"))

fig16 <- ggplot(curves_r1, aes(value, response)) +
  geom_line(aes(group = interaction(set, kind, scheme), colour = kind), alpha = 0.35) +
  geom_line(data = real_r1, aes(group = scheme), colour = "black", linewidth = 0.9) +
  geom_line(data = true_curves, colour = "black", linetype = 2) +
  scale_colour_manual(values = kind_colours, name = NULL) +
  facet_grid(factor(scheme, levels = c("even", "biased")) + distance ~ variable, scales = "free_x",
             labeller = labeller(distance = function(x) paste(x, "km"))) +
  labs(title = "Response curves of species 1 as the records move",
       subtitle = "Solid black: real records; dashed: true response; colour: moved records (10 sets each)",
       x = "Covariate value", y = "Response (scaled to maximum 1)") +
  theme_minimal() + theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))
ggsave(file.path(out_dir, "fig16_response_curves.png"), fig16, width = 9, height = 14, dpi = 150)

# Figure 17: map of the real records and one 50 km rigid shift and jitter (species 1)
example_files <- list.files(out_dir, pattern = "^points_r1_", full.names = TRUE)
if (length(example_files) > 0) {
  examples <- bind_rows(lapply(example_files, function(f) {
    read.csv(f) %>% mutate(scheme = sub(".*points_r1_(.*)\\.csv", "\\1", f))
  })) %>% mutate(scheme = factor(scheme, levels = c("even", "biased")),
                 kind   = factor(kind, levels = c("real", "rigid shift", "jitter")))

  europe_land <- st_crop(world_land, st_bbox(c(xmin = -10, xmax = 35, ymin = 35, ymax = 60), crs = 4326))

  fig17 <- ggplot() +
    geom_sf(data = europe_land, fill = "grey92", colour = "grey70", linewidth = 0.2) +
    geom_point(data = examples, aes(x, y, colour = kind), size = 0.7) +
    scale_colour_manual(values = c("real" = "black", kind_colours), guide = "none") +
    facet_grid(scheme ~ kind) +
    coord_sf(xlim = c(-10, 35), ylim = c(35, 60), expand = FALSE) +
    labs(title = "Species 1: real records and the same records moved 50 km", x = NULL, y = NULL) +
    theme_minimal() + theme(axis.text = element_blank())
  ggsave(file.path(out_dir, "fig17_moved_points_map.png"), fig17, width = 12, height = 7, dpi = 150)
}

cat("\nFigures written to", out_dir, "\n")

# End of the script
