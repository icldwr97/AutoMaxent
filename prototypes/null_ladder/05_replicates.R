##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Null ladder: replicate species for nulls A and the block environment      #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Steps 4c and 4d each rested on one virtual species per recording scheme.
# This script repeats them on 5 new species (simulate_species.R), each with
# its own niche, recorded both evenly and with western-Europe bias, to see
# which findings hold:
#   1. random-split Boyce does not separate real layers from fake ones;
#   2. the margin over fake layers is larger for even than for biased
#      recording (scores that look better under bias earn less real signal);
#   3. niche_D is higher with real layers than with fake ones.
# None of these is tuned here: settings are those of 01, 03 and 04.
#
# One job = one species x one scheme: fit Auto_maxent(), score the real
# layers 10 times, then 49 fake-layer sets (null A), each also giving
# env_D / niche_D per block (step 4d) at no extra fitting cost.
#
# Outputs (in ./output/replicates):
#   info_r<k>_<scheme>.csv    - niche, prevalence, bias check, match to truth
#   scores_r<k>_<scheme>.csv  - real and fake-layer scores (as in 03)
#   blockenv_r<k>_<scheme>.csv - env_D and niche_D per block (as in 04)
#   replicate_summary.csv     - one row per species x scheme x metric
#   fig12_replicate_margins.png - margin over fake layers, even vs biased, paired
#   fig13_replicate_niche_D.png - niche_D, real against fake, per species
#
# Run from the repository root; each job about 30 minutes:
#   Rscript prototypes/null_ladder/05_replicates.R <replicate 1-5> <even|biased> [n_sets]
# All ten, two at a time:
#   for r in 1 2 3 4 5; do for s in even biased; do echo "$r $s"; done; done |
#     xargs -P 2 -L 1 Rscript prototypes/null_ladder/05_replicates.R
# then with no argument to combine:
#   Rscript prototypes/null_ladder/05_replicates.R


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
source("Functions/Null_displacement.R")   # score_point_set()
source("Functions/Null_surrogates.R")
source("Functions/Block_environment.R")
source("Functions/auto_MaxEnt.R")
source("prototypes/null_ladder/simulate_species.R")

sf_use_s2(FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

worldclim_file <- "/Users/david.redding/Documents/Documents/andes/Resample_rast.tif"

out_dir <- "prototypes/null_ladder/output/replicates"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

n_sets        <- 49    # fake-layer sets per job
n_real        <- 10    # repeated scorings of the real layers
mantel_cutoff <- 0.3   # as in 03

cmd_args <- commandArgs(trailingOnly = TRUE)


# 1. One job: one species, one recording scheme ------------------------------------

if (length(cmd_args) >= 2) {

  replicate <- as.numeric(cmd_args[1])
  scheme    <- cmd_args[2]
  if (length(cmd_args) == 3) n_sets <- as.numeric(cmd_args[3])
  job <- paste0("r", replicate, "_", scheme)

  # 1.a Predictors and study area, as in 01
  europe_box <- ext(-10, 35, 35, 60)
  world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

  local_stack <- rast(worldclim_file)
  bio_all     <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]
  bio_europe  <- crop(bio_all, europe_box)
  bio_europe  <- mask(bio_europe, vect(world_land))

  europe_polygon <- st_as_sf(as.polygons(europe_box, crs = "EPSG:4326"))

  # 1.b The species (identical for both schemes of a replicate)
  species  <- simulate_species(replicate, bio_europe, world_land)
  presence <- species[[scheme]]

  # 1.c The pipeline's fit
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

  # Match to truth (Spearman, all land cells)
  predicted  <- resample(fit$avr.preds, species$truth)
  both_cells <- as.data.frame(c(predicted, species$truth), na.rm = TRUE)

  info <- species$info %>%
    mutate(scheme         = scheme,
           cor_with_truth = cor(both_cells[, 1], both_cells[, 2], method = "spearman"),
           best_model     = best_model,
           true_vars_kept = all(c("wc2.1_2.5m_bio_1", "wc2.1_2.5m_bio_15") %in% used_vars),
           variables      = paste(used_vars, collapse = " "))
  write.csv(info, file.path(out_dir, paste0("info_", job, ".csv")), row.names = FALSE)

  # 1.d Shared pieces
  is_bg   <- fit$block.groups$presence == 0
  bg_xy   <- as.matrix(fit$block.groups[is_bg, c("X", "Y")])
  p_xy    <- as.matrix(presence[, c("decimalLongitude", "decimalLatitude")])

  real_layers <- bio_europe[[used_vars]]

  values_at <- function(layers, xy) {
    terra::extract(layers, data.frame(x = xy[, 1], y = xy[, 2]))[, names(layers), drop = FALSE]
  }

  blocks   <- spatial_blocks(xy = rbind(p_xy, bg_xy), presence = c(rep(1, nrow(p_xy)), rep(0, nrow(bg_xy))))
  p_block  <- blocks[1:nrow(p_xy)]
  bg_block <- blocks[-(1:nrow(p_xy))]

  work_dir <- file.path(tempdir(), job)
  set.seed(2025 + replicate)

  # 1.e Real layers: scores (10 repeats) and block environment
  real_bg <- values_at(real_layers, bg_xy)
  real_p  <- values_at(real_layers, p_xy)

  real_scores <- list()
  for (i in 1:n_real) {
    real_scores[[i]] <- score_point_set(p_xy = p_xy, bg_xy = bg_xy, bg_env = real_bg,
                                        predictors = real_layers, args = best_args, path_root = work_dir)
  }
  real_scores <- as.data.frame(do.call(rbind, real_scores)) %>%
    mutate(type = "real", set = 0, max_abs_r = 1, mantel_r = 1)

  real_env <- block_environment(real_p, real_bg, p_block, bg_block) %>% mutate(layers = "real", set = 0)

  # 1.f Fake layers: scores and block environment from the same sets
  null_scores <- list()
  fake_env    <- list()

  for (i in 1:n_sets) {
    fake_layers <- iaaft_surrogates(real_layers, n_iter = 30, aggregate_factor = 4, seed = i)
    checks      <- surrogate_checks(real_layers, fake_layers, p_xy)

    fake_bg <- values_at(fake_layers, bg_xy)
    fake_p  <- values_at(fake_layers, p_xy)

    scores <- score_point_set(p_xy = p_xy, bg_xy = bg_xy, bg_env = fake_bg,
                              predictors = fake_layers, args = best_args, path_root = work_dir)

    null_scores[[i]] <- data.frame(t(scores), type = "null", set = i,
                                   max_abs_r = max(abs(checks$cell_r)), mantel_r = checks$mantel_r)
    fake_env[[i]] <- block_environment(fake_p, fake_bg, p_block, bg_block) %>% mutate(layers = "fake", set = i)

    cat(job, "set", i, "of", n_sets, "- block AUC", round(scores["block.AUC"], 3), "\n")
  }

  write.csv(bind_rows(real_scores, do.call(rbind, null_scores)) %>% mutate(replicate = replicate, scheme = scheme),
            file.path(out_dir, paste0("scores_", job, ".csv")), row.names = FALSE)
  write.csv(bind_rows(real_env, do.call(rbind, fake_env)) %>% mutate(replicate = replicate, scheme = scheme),
            file.path(out_dir, paste0("blockenv_", job, ".csv")), row.names = FALSE)

  quit(save = "no")
}


# 2. Combine all jobs ------------------------------------------------------------------

read_all <- function(prefix) {
  files <- list.files(out_dir, pattern = paste0("^", prefix, "_r.*\\.csv$"), full.names = TRUE)
  bind_rows(lapply(files, read.csv))
}

info     <- read_all("info")
scores   <- read_all("scores")
blockenv <- read_all("blockenv")

cat("Species and recording checks:\n")
print(info %>% dplyr::select(replicate, scheme, prevalence, suitability_effort_10, suitability_effort_1,
                             share_west_even, share_west_biased, cor_with_truth, true_vars_kept) %>%
        arrange(replicate, scheme) %>% as.data.frame(), digits = 2)

# 2.a Margins over fake layers (sets with Mantel r <= 0.3), per species x scheme x metric
margins <- scores %>%
  filter(type == "real" | mantel_r <= mantel_cutoff) %>%
  pivot_longer(c(random.AUC, block.AUC, random.Boyce, block.Boyce), names_to = "metric", values_to = "score") %>%
  group_by(replicate, scheme, metric) %>%
  summarise(n_null      = sum(type == "null"),
            real_median = median(score[type == "real"], na.rm = TRUE),
            null_95     = quantile(score[type == "null"], 0.95, na.rm = TRUE),
            margin      = real_median - null_95,
            p_value     = (sum(score[type == "null"] >= real_median, na.rm = TRUE) + 1) / (n_null + 1),
            .groups = "drop") %>%
  mutate(metric = factor(metric, levels = c("random.AUC", "block.AUC", "random.Boyce", "block.Boyce")),
         scheme = factor(scheme, levels = c("even", "biased")))

# 2.b niche_D: real mean over blocks against fake sets
niche <- blockenv %>%
  group_by(replicate, scheme, layers, set) %>%
  summarise(mean_niche_D = mean(niche_D, na.rm = TRUE), mean_env_D = mean(env_D), .groups = "drop")

niche_test <- niche %>%
  group_by(replicate, scheme) %>%
  summarise(real_niche_D = mean_niche_D[layers == "real"],
            fake_median  = median(mean_niche_D[layers == "fake"]),
            p_value      = (sum(mean_niche_D[layers == "fake"] >= real_niche_D) + 1) / (sum(layers == "fake") + 1),
            .groups = "drop") %>%
  mutate(scheme = factor(scheme, levels = c("even", "biased")))

write.csv(margins, file.path(out_dir, "replicate_summary.csv"), row.names = FALSE)
write.csv(niche_test, file.path(out_dir, "replicate_niche_D.csv"), row.names = FALSE)

# 2.c The three findings, counted
cat("\n1. Random-split Boyce clears fake layers (p <= 0.05):",
    sum(margins$metric == "random.Boyce" & margins$p_value <= 0.05), "of",
    sum(margins$metric == "random.Boyce"), "species x scheme\n")
cat("   Block Boyce clears fake layers:",
    sum(margins$metric == "block.Boyce" & margins$p_value <= 0.05), "of", sum(margins$metric == "block.Boyce"), "\n")

paired <- margins %>% dplyr::select(replicate, scheme, metric, margin) %>%
  pivot_wider(names_from = scheme, values_from = margin)
cat("\n2. Species where the margin is larger for even than biased recording:\n")
print(paired %>% group_by(metric) %>% summarise(even_larger = sum(even > biased), of = n(),
                                                 mean_difference = mean(even - biased)) %>% as.data.frame(), digits = 2)

cat("\n3. niche_D higher with real than fake layers (p <= 0.05):\n")
print(niche_test %>% group_by(scheme) %>% summarise(clears = sum(p_value <= 0.05), of = n(),
                                                     mean_real = mean(real_niche_D), mean_fake = mean(fake_median)) %>%
        as.data.frame(), digits = 2)

# Raw scores, so the margins can be read against the scores the pipeline would report
cat("\nReal-layer scores (median over repeats), and match to truth:\n")
print(margins %>% dplyr::select(replicate, scheme, metric, real_median) %>%
        pivot_wider(names_from = metric, values_from = real_median) %>%
        left_join(info %>% mutate(scheme = factor(scheme, levels = c("even", "biased"))) %>%
                    dplyr::select(replicate, scheme, cor_with_truth), by = c("replicate", "scheme")) %>%
        arrange(replicate, scheme) %>% as.data.frame(), digits = 3)


# 3. Figures ----------------------------------------------------------------------------

# Figure 12: margin over fake layers, each species a pair of points joined by a line
fig12 <- ggplot(margins, aes(scheme, margin, group = replicate)) +
  geom_hline(yintercept = 0, colour = "grey50", linetype = 2) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = p_value <= 0.05), size = 2.5) +
  scale_colour_manual(values = c("TRUE" = "#1b6ca8", "FALSE" = "#c0392b"),
                      labels = c("TRUE" = "clears fake layers (p <= 0.05)", "FALSE" = "does not"), name = NULL) +
  facet_wrap(~ metric, nrow = 1) +
  labs(title = "Margin over fake layers, 5 virtual species, each recorded evenly and with bias",
       subtitle = "Margin = real median minus the 95th percentile of fake-layer scores. Lines join the same species.",
       x = "Recording", y = "Margin") +
  theme_minimal() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "fig12_replicate_margins.png"), fig12, width = 12, height = 5, dpi = 150)

# Figure 13: niche_D, real against fake layers, per species
fig13 <- ggplot(filter(niche, layers == "fake"), aes(factor(replicate), mean_niche_D)) +
  geom_boxplot(fill = "grey85", outlier.size = 0.5) +
  geom_point(data = filter(niche, layers == "real"), colour = "#c0392b", size = 3) +
  facet_wrap(~ factor(scheme, levels = c("even", "biased"))) +
  labs(title = "Do records occupy the same niche in every block? Real layers (red) against fake layers (grey)",
       subtitle = "Mean niche_D over the four blocks; grey boxes: 49 fake-layer sets per species",
       x = "Virtual species", y = "Mean niche_D") +
  theme_minimal()
ggsave(file.path(out_dir, "fig13_replicate_niche_D.png"), fig13, width = 10, height = 5, dpi = 150)

cat("\nFigures written to", out_dir, "\n")

# End of the script
