##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Check: Auto_maxent() with block_eval = TRUE                               #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Runs the AutoMaxEntDoc example (Microtus subterraneus) with the new spatial
# block evaluation switched on, and compares each model's random-split score
# with its block score.
#
# Expectation (Fourcade et al. 2018): scores drop when models are tested on
# a block of the study area they were not trained on, and models that look
# alike under the random split may separate under blocks.
#
# Outputs (in ./output):
#   fig1_blocks.png  - the four spatial blocks
#   fig2_scores.png  - random-split vs block scores, one point per model
#   params.csv       - Auto_maxent() model table, including the block columns
#
# Needs Java (JAVA_HOME in ~/.Renviron) and MaxEnt in dismo's java folder.
# Run from the repository root:  Rscript prototypes/block_eval_check/check_block_eval.R


# 0. Packages and AutoMaxent functions ----------------------------------------

library(dplyr)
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
source("Functions/auto_MaxEnt.R")

sf_use_s2(FALSE)

# backgroundPOINTS() tries to install 'raptr' on every call (a known issue,
# raptr is not on CRAN). With a mirror set the attempt only warns; without one
# Rscript stops. Random background points do not use raptr.
options(repos = c(CRAN = "https://cloud.r-project.org"))

worldclim_file <- "/Users/david.redding/Documents/Documents/andes/Resample_rast.tif"

out_dir <- "prototypes/block_eval_check/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# 1. Data, as in AutoMaxEntDoc.Rmd ---------------------------------------------

presence_dat <- read.csv("Data/Sp_info/Records/Microtus subterraneus.csv") %>%
  filter(!is.na(decimalLongitude), !is.na(decimalLatitude))

iucn_range <- st_read("Data/Sp_info/Ranges/Sp_ranges.shp", quiet = TRUE)

# Land outline (ships with rnaturalearthdata; the Rmd downloads it with geodata)
world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

# WorldClim 2.1 bioclim layers, 2.5 arc-minutes (as in the Rmd)
local_stack <- rast(worldclim_file)
bio_w       <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]


# 2. Run Auto_maxent() with block evaluation -----------------------------------
# Settings follow the Rmd example (random features, no model selection),
# with eight models and four regularisation values so there is a range to compare.

run_time <- system.time({
  fit <- Auto_maxent(presence_dat    = presence_dat,
                     predictors      = bio_w,
                     sp_range        = iucn_range,
                     world_pol       = world_land,
                     random_features = TRUE,
                     beta.val        = c(1, 2, 4, 7),
                     n.m             = 8,
                     mod.select      = FALSE,
                     block_eval      = TRUE)
})

cat("Run time (min):", round(run_time[["elapsed"]] / 60, 1), "\n")

params <- fit$params
write.csv(params, file.path(out_dir, "params.csv"), row.names = FALSE)


# 3. Summary --------------------------------------------------------------------

cat("\n---- Summary ----\n")
print(params %>% dplyr::select(model.id, test.AUC.MAXENT, block.AUC, C.Boyce, block.Boyce, TSS.max.TEST, block.TSS.max))
cat("Mean test AUC, random:", round(mean(params$test.AUC.MAXENT), 3),
    "| block:", round(mean(params$block.AUC), 3), "\n")
cat("Mean Boyce, random:", round(mean(params$C.Boyce, na.rm = TRUE), 3),
    "| block:", round(mean(params$block.Boyce, na.rm = TRUE), 3), "\n")


# 4. Figures --------------------------------------------------------------------

# Figure 1: which block each presence and background point fell in
fig1_data <- fit$block.groups %>%
  mutate(block = factor(block),
         type  = ifelse(presence == 1, "presence", "background"))

fig1 <- ggplot() +
  geom_sf(data = st_as_sf(fit$study.area), fill = "grey97", colour = "grey60") +
  geom_point(data = filter(fig1_data, type == "background"), aes(X, Y, colour = block), size = 0.2, alpha = 0.3) +
  geom_point(data = filter(fig1_data, type == "presence"),   aes(X, Y, colour = block), size = 0.9) +
  scale_colour_brewer(palette = "Dark2", name = "Block",
                      labels = c("1" = "south-west", "2" = "south-east", "3" = "north-west", "4" = "north-east")) +
  labs(title = "Spatial blocks: each is held out in turn",
       subtitle = "Large points: presences; small points: background",
       x = NULL, y = NULL) +
  theme_minimal()
ggsave(file.path(out_dir, "fig1_blocks.png"), fig1, width = 8, height = 6, dpi = 150)

# Figure 2: random-split score against block score, one point per model
score_panel <- function(x, y, title) {
  ggplot(params, aes(.data[[x]], .data[[y]])) +
    geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
    geom_point(colour = "#1b6ca8", size = 2) +
    labs(title = title, x = "Random 30% test split", y = "Spatial blocks (mean of 4)") +
    theme_minimal()
}

fig2 <- score_panel("test.AUC.MAXENT", "block.AUC", "AUC") +
  score_panel("C.Boyce", "block.Boyce", "Boyce index") +
  score_panel("TSS.max.TEST", "block.TSS.max", "Maximum TSS") +
  plot_annotation(title = "Random-split vs spatial-block evaluation of the same models",
                  subtitle = "Below the dashed line: the model scores lower on a part of the range it was not trained on")
ggsave(file.path(out_dir, "fig2_scores.png"), fig2, width = 12, height = 4.5, dpi = 150)

cat("Figures and table written to", out_dir, "\n")

# End of the script
