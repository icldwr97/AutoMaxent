##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Check: the four bug fixes, with model selection switched on               #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Runs Auto_maxent() with mod.select = TRUE, once with the code before the
# fixes and once with the code after them, on the same data and seed.
#
# What should happen:
#   - the eight fitted models' AICc should be identical (raw_preds only
#     changed when the background sum was exactly 1, which never happens);
#   - the null model's AICc should change, because its background now
#     excludes its own presences (fix 1);
#   - both runs should finish on macOS (fixes 3 and 4).
#
# Outputs (in ./output):
#   aicc_before_after.csv - full AICc table (null model included) for both runs
#   fig1_aicc.png         - AICc of every model, before against after
#
# Run from the repository root, giving the folder holding the code to test:
#   Rscript prototypes/bugfix_check/check_bugfixes.R <code_folder> <label>
# e.g. Functions (after) or a folder with the files from commit 7d67dda (before).
# With no arguments it draws the figure from the two saved tables.


# 0. Packages ---------------------------------------------------------------------

library(dplyr)
library(sf)
library(terra)
library(dismo)
library(ggplot2)

sf_use_s2(FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

out_dir <- "prototypes/bugfix_check/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cmd_args <- commandArgs(trailingOnly = TRUE)


# 1. Fit the models (only when a code folder is given) ----------------------------

if (length(cmd_args) == 2) {

  code_dir  <- cmd_args[1]
  run_label <- cmd_args[2]

  # Helper functions are unchanged by the fixes, so come from Functions/
  source("Functions/auto_MaxEnt_complementary.R")
  source("Functions/Environmental_weigthing_random_points.R")
  source("Functions/Time_matchine.R")
  source("Functions/Block_evaluation.R")

  # The two files the fixes touched come from the folder under test
  source(file.path(code_dir, "BackgroundPOINTS.R"))

  # Auto_maxent() only returns the AICc table of the selected models, which
  # drops the null model. For this check, keep a copy of the full table.
  maxent_code <- readLines(file.path(code_dir, "auto_MaxEnt.R"))
  maxent_code <- sub("AICc_mods_raw <- AICc_mods",
                     "AICc_mods_raw <- AICc_mods; assign('aicc_full', AICc_mods_raw, envir = globalenv())",
                     maxent_code, fixed = TRUE)
  eval(parse(text = maxent_code))

  # Data, as in AutoMaxEntDoc.Rmd
  presence_dat <- read.csv("Data/Sp_info/Records/Microtus subterraneus.csv") %>%
    filter(!is.na(decimalLongitude), !is.na(decimalLatitude))

  iucn_range <- st_read("Data/Sp_info/Ranges/Sp_ranges.shp", quiet = TRUE)
  world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

  local_stack <- rast("/Users/david.redding/Documents/Documents/andes/Resample_rast.tif")
  bio_w       <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]

  # Before commit "Seed the background sampling", background points were drawn
  # before Auto_maxent() set its own seed (seed.r), so this was needed for the two
  # runs to share a background. The before code (7d67dda) still needs it.
  set.seed(1)

  run_time <- system.time({
    fit <- Auto_maxent(presence_dat    = presence_dat,
                       predictors      = bio_w,
                       sp_range        = iucn_range,
                       world_pol       = world_land,
                       random_features = TRUE,
                       beta.val        = c(1, 2, 4, 7),
                       n.m             = 8,
                       mod.select      = TRUE,
                       n.mods          = 3)
  })

  cat(run_label, "run time (min):", round(run_time[["elapsed"]] / 60, 1), "\n")
  cat(run_label, "selected models:", paste(fit$params$model.id, collapse = ", "), "\n")

  aicc_full$run      <- run_label
  aicc_full$selected <- aicc_full$model.id %in% fit$params$model.id
  write.csv(aicc_full, file.path(out_dir, paste0("aicc_", run_label, ".csv")), row.names = FALSE)

  quit(save = "no")
}


# 2. Compare the two runs -----------------------------------------------------------

before <- read.csv(file.path(out_dir, "aicc_before.csv"))
after  <- read.csv(file.path(out_dir, "aicc_after.csv"))

both <- full_join(before, after, by = "model.id", suffix = c(".before", ".after"))
write.csv(both, file.path(out_dir, "aicc_before_after.csv"), row.names = FALSE)

print(both %>% dplyr::select(model.id, ncoefs.before, ncoefs.after, AICc.before, AICc.after,
                             selected.before, selected.after))

# Figure 1: AICc of every model before against after; the null model is in red
both <- both %>% mutate(type = ifelse(model.id == "NULL_mod", "null model", "fitted model"))

fig1 <- ggplot(both, aes(AICc.before, AICc.after, colour = type)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
  geom_point(size = 2.5) +
  geom_text(aes(label = sub("^.*_", "", model.id)), size = 3, vjust = -0.9, show.legend = FALSE) +
  scale_colour_manual(values = c("fitted model" = "#1b6ca8", "null model" = "#c0392b"), name = NULL) +
  labs(title = "AICc before and after the bug fixes (same data and seed)",
       subtitle = "On the dashed line: unchanged. Fitted models should sit on it; the null model should move.",
       x = "AICc, code before the fixes (7d67dda)", y = "AICc, code after the fixes") +
  theme_minimal()
ggsave(file.path(out_dir, "fig1_aicc.png"), fig1, width = 7, height = 6, dpi = 150)

cat("Table and figure written to", out_dir, "\n")

# End of the script
