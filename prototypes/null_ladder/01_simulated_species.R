##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                                            #
#  Null ladder, step 4a: simulated species with a known niche                #
#                                                                            #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# Design note, sections 3.4 and 8: every null should first be tried on a
# species whose true niche we know, so the expected outcome is fixed before
# real data are used.
#
# The virtual species:
#   - true suitability is a Gaussian response to two WorldClim variables,
#     annual mean temperature (bio1) and precipitation seasonality (bio15),
#     each centred on its median over European land (an a priori choice: a
#     species of typical conditions, not tied to any one region);
#   - widths are set so that about 20% of land is suitable (prevalence);
#   - each land cell in Europe is occupied with probability = suitability;
#   - 300 records are drawn from the occupied cells in two ways:
#       "even"   - every occupied cell equally likely to be recorded;
#       "biased" - cells in well-recorded countries (western Europe) are
#                  ten times more likely to be recorded, which clusters the
#                  records as in the real Microtus data (dense in France).
#                  Because the optima sit at the European medians, this region
#                  is about as suitable as the rest, so the bias is not a
#                  shortcut to the truth. The script prints both means.
#
# Version 1 used bio12 and wider niches: prevalence was 0.47, the bias region
# was the core of the niche (mean suitability 0.66 against 0.41), and variable
# selection dropped bio12. Even recording then scored worse than biased.
#
# Each record set is then modelled with Auto_maxent() (block evaluation on),
# and the prediction is compared with the true suitability.
#
# Expectation: with even recording the model should recover the niche well;
# with biased recording it should recover it less well, while its random-split
# scores stay high. That gap is what the nulls are meant to expose.
#
# Outputs (in ./output):
#   true_suitability.tif         - the known niche, Europe
#   records_even.csv, records_biased.csv
#   fig1_truth_and_records.png   - truth map with both record sets
#   fig2_true_response.png       - the true response curves
#   fig3_predicted_vs_truth.png  - model predictions beside the truth, with records
#   recovery.csv                 - correlation with truth, random and block scores
#
# Run from the repository root (about 6 minutes):
#   Rscript prototypes/null_ladder/01_simulated_species.R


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
source("Functions/auto_MaxEnt.R")

sf_use_s2(FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))

set.seed(42)

worldclim_file <- "/Users/david.redding/Documents/Documents/andes/Resample_rast.tif"

out_dir <- "prototypes/null_ladder/output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# 1. Study area and predictors -----------------------------------------------------

# A fixed box over Europe, land only
europe_box <- ext(-10, 35, 35, 60)

world_land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>% st_make_valid()

local_stack <- rast(worldclim_file)
bio_all     <- local_stack[[grep("_bio_[0-9]+$", names(local_stack))]]
bio_europe  <- crop(bio_all, europe_box)
bio_europe  <- mask(bio_europe, vect(world_land))

temperature <- bio_europe[["wc2.1_2.5m_bio_1"]]
seasonality <- bio_europe[["wc2.1_2.5m_bio_15"]]


# 2. The true niche ------------------------------------------------------------------

# Gaussian response to each variable; suitability is their product (0-1)
# Optima: the median of each variable over European land
temp_optimum   <- global(temperature, median, na.rm = TRUE)[[1]]   # degrees C
season_optimum <- global(seasonality, median, na.rm = TRUE)[[1]]   # coefficient of variation, %

# Widths: chosen so that prevalence (mean suitability) is about 0.2
temp_width   <- 1.5
season_width <- 6

temp_response   <- exp(-(temperature - temp_optimum)^2 / (2 * temp_width^2))
season_response <- exp(-(seasonality - season_optimum)^2 / (2 * season_width^2))

true_suitability <- temp_response * season_response
names(true_suitability) <- "true_suitability"

writeRaster(true_suitability, file.path(out_dir, "true_suitability.tif"), overwrite = TRUE)


# 3. Occupied cells -------------------------------------------------------------------

# Each cell is occupied with probability equal to its suitability
cells <- as.data.frame(true_suitability, xy = TRUE, cells = TRUE, na.rm = TRUE)
cells$occupied <- rbinom(nrow(cells), size = 1, prob = cells$true_suitability)

cat("Land cells:", nrow(cells), "| occupied:", sum(cells$occupied),
    "| prevalence:", round(mean(cells$occupied), 3), "\n")


# 4. Recording effort ------------------------------------------------------------------

# Well-recorded countries get ten times the effort of the rest
well_recorded <- c("France", "United Kingdom", "Belgium", "Netherlands",
                   "Germany", "Switzerland", "Denmark", "Luxembourg")

country_effort <- world_land %>%
  mutate(effort = ifelse(name %in% well_recorded, 10, 1)) %>%
  dplyr::select(effort)

effort_raster <- rasterize(vect(country_effort), true_suitability, field = "effort")
cells$effort  <- terra::extract(effort_raster, cells[, c("x", "y")])[, 2]
cells$effort[is.na(cells$effort)] <- 1


# 5. Draw the records ---------------------------------------------------------------------

n_records <- 300

occupied_cells <- cells %>% filter(occupied == 1)

even_rows   <- sample(nrow(occupied_cells), size = n_records)
biased_rows <- sample(nrow(occupied_cells), size = n_records, prob = occupied_cells$effort)

records_even   <- occupied_cells[even_rows, ]   %>% mutate(scenario = "even")
records_biased <- occupied_cells[biased_rows, ] %>% mutate(scenario = "biased")

# In the GBIF-like format Auto_maxent() expects
to_gbif_format <- function(records, species_name) {
  data.frame(species          = species_name,
             decimalLongitude = records$x,
             decimalLatitude  = records$y)
}

presence_even   <- to_gbif_format(records_even,   "virtual_even")
presence_biased <- to_gbif_format(records_biased, "virtual_biased")

write.csv(presence_even,   file.path(out_dir, "records_even.csv"),   row.names = FALSE)
write.csv(presence_biased, file.path(out_dir, "records_biased.csv"), row.names = FALSE)

cat("Optima - temperature:", round(temp_optimum, 1), "C | seasonality:", round(season_optimum, 1), "%\n")
cat("Mean true suitability - well-recorded countries:", round(mean(cells$true_suitability[cells$effort == 10]), 2),
    "| elsewhere:", round(mean(cells$true_suitability[cells$effort == 1]), 2), "\n")

cat("Share of records in well-recorded countries - even:",
    round(mean(records_even$effort == 10), 2),
    "| biased:", round(mean(records_biased$effort == 10), 2), "\n")


# 6. Figures of the simulation -------------------------------------------------------------

truth_df <- cells %>% dplyr::select(x, y, true_suitability)

all_records <- bind_rows(records_even, records_biased) %>%
  mutate(scenario = factor(scenario, levels = c("even", "biased"),
                           labels = c("Even recording", "Biased recording (W. Europe x10)")))

# Figure 1: truth with the two record sets
fig1 <- ggplot() +
  geom_raster(data = truth_df, aes(x, y, fill = true_suitability)) +
  geom_point(data = all_records, aes(x, y), size = 0.6, colour = "black") +
  scale_fill_viridis_c(name = "True\nsuitability", limits = c(0, 1)) +
  facet_wrap(~ scenario) +
  coord_equal() +
  labs(title = "Virtual species: known niche and 300 records under two recording schemes",
       x = NULL, y = NULL) +
  theme_minimal()
ggsave(file.path(out_dir, "fig1_truth_and_records.png"), fig1, width = 12, height = 5, dpi = 150)

# Figure 2: the true response curves
temp_curve <- data.frame(value = seq(-5, 25, length.out = 200)) %>%
  mutate(response = exp(-(value - temp_optimum)^2 / (2 * temp_width^2)))

season_curve <- data.frame(value = seq(0, 80, length.out = 200)) %>%
  mutate(response = exp(-(value - season_optimum)^2 / (2 * season_width^2)))

fig2 <- ggplot(temp_curve, aes(value, response)) + geom_line(linewidth = 1) +
  labs(title = "Annual mean temperature (bio1)", x = "degrees C", y = "Response") + theme_minimal() +
  ggplot(season_curve, aes(value, response)) + geom_line(linewidth = 1) +
  labs(title = "Precipitation seasonality (bio15)", x = "coefficient of variation (%)", y = "Response") + theme_minimal() +
  plot_annotation(title = "True response curves (suitability = product of the two)")
ggsave(file.path(out_dir, "fig2_true_response.png"), fig2, width = 9, height = 3.5, dpi = 150)


# 7. Model each record set with Auto_maxent() ---------------------------------------------

# The study area is the Europe box (passed as the range), land only
europe_polygon <- st_as_sf(as.polygons(europe_box, crs = "EPSG:4326"))

fit_one <- function(presence) {
  Auto_maxent(presence_dat    = presence,
              predictors      = bio_europe,
              sp_range        = europe_polygon,
              world_pol       = world_land,
              random_features = TRUE,
              beta.val        = c(1, 2, 4, 7),
              n.m             = 8,
              mod.select      = TRUE,
              n.mods          = 3,
              block_eval      = TRUE)
}

fit_even   <- fit_one(presence_even)
fit_biased <- fit_one(presence_biased)


# 8. Compare the predictions with the truth ----------------------------------------------

# Spearman correlation between the averaged prediction and true suitability
recovery_score <- function(fit) {
  predicted  <- resample(fit$avr.preds, true_suitability)
  both       <- c(predicted, true_suitability)
  both_cells <- as.data.frame(both, na.rm = TRUE)
  cor(both_cells[, 1], both_cells[, 2], method = "spearman")
}

recovery <- data.frame(
  scenario          = c("even", "biased"),
  cor_with_truth    = c(recovery_score(fit_even), recovery_score(fit_biased)),
  random_AUC        = c(mean(fit_even$params$test.AUC.MAXENT), mean(fit_biased$params$test.AUC.MAXENT)),
  block_AUC         = c(mean(fit_even$params$block.AUC),       mean(fit_biased$params$block.AUC)),
  random_Boyce      = c(mean(fit_even$params$C.Boyce),         mean(fit_biased$params$C.Boyce)),
  block_Boyce       = c(mean(fit_even$params$block.Boyce),     mean(fit_biased$params$block.Boyce)),
  variables_kept    = c(paste(fit_even$variables,   collapse = " "),
                        paste(fit_biased$variables, collapse = " ")),
  true_vars_kept    = c(all(c("wc2.1_2.5m_bio_1", "wc2.1_2.5m_bio_15") %in% fit_even$variables),
                        all(c("wc2.1_2.5m_bio_1", "wc2.1_2.5m_bio_15") %in% fit_biased$variables))
)

print(recovery)
write.csv(recovery, file.path(out_dir, "recovery.csv"), row.names = FALSE)

# Figure 3: truth and the two predictions side by side, records on top
as_map_df <- function(r, label) {
  df <- as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(df)[3] <- "value"
  df$panel <- label
  df
}

map_df <- bind_rows(
  as_map_df(true_suitability, "Truth"),
  as_map_df(resample(fit_even$avr.preds, true_suitability),   "Predicted, even recording"),
  as_map_df(resample(fit_biased$avr.preds, true_suitability), "Predicted, biased recording")
) %>% mutate(panel = factor(panel, levels = c("Truth", "Predicted, even recording", "Predicted, biased recording")))

record_df <- bind_rows(
  records_even   %>% mutate(panel = "Predicted, even recording"),
  records_biased %>% mutate(panel = "Predicted, biased recording")
) %>% mutate(panel = factor(panel, levels = levels(map_df$panel)))

panel_labels <- c("Truth" = "Truth",
                  "Predicted, even recording"   = paste0("Predicted, even recording (rho = ",   round(recovery$cor_with_truth[1], 2), ")"),
                  "Predicted, biased recording" = paste0("Predicted, biased recording (rho = ", round(recovery$cor_with_truth[2], 2), ")"))

fig3 <- ggplot() +
  geom_raster(data = map_df, aes(x, y, fill = value)) +
  geom_point(data = record_df, aes(x, y), size = 0.4, colour = "white") +
  scale_fill_viridis_c(name = "Suitability", limits = c(0, 1)) +
  facet_wrap(~ panel, ncol = 3, labeller = as_labeller(panel_labels)) +
  coord_equal() +
  labs(title = "Does Auto_maxent() recover the known niche?",
       subtitle = "rho: Spearman correlation between prediction and true suitability over all land cells",
       x = NULL, y = NULL) +
  theme_minimal()
ggsave(file.path(out_dir, "fig3_predicted_vs_truth.png"), fig3, width = 15, height = 4.5, dpi = 150)

cat("Outputs written to", out_dir, "\n")

# End of the script
