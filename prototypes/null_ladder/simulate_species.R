##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#                                                              #
#  Virtual species for the replicate runs                      #
#                                                              #
##~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~##
#
# The same recipe as 01_simulated_species.R, written as a function so that
# 05_replicates.R can make several species. Each replicate gets its own niche
# and its own records:
#   - Gaussian response to bio1 and bio15, with optima drawn near the
#     European medians (median +/- 1.5 C and +/- 6 %), widths 1.5 C and 6 %
#     as in 01 (prevalence about 0.2);
#   - each land cell occupied with probability = suitability;
#   - 300 records drawn evenly, and 300 drawn with 10x effort in western
#     Europe, from the same occupied cells (so the two schemes are paired).
# Because the optima are near the medians, the effort region should have
# about the same mean suitability as the rest; this is printed and saved for
# every replicate rather than assumed.


simulate_species <- function(replicate, # [NUMERIC] replicate number, also the seed
                             bio_europe, # [SpatRaster] WorldClim bio layers, Europe box, land only
                             world_land, # [sf] land polygons with country names
                             n_records = 300 # [NUMERIC] records per scheme
                             ){
  set.seed(1000 + replicate)

  temperature <- bio_europe[["wc2.1_2.5m_bio_1"]]
  seasonality <- bio_europe[["wc2.1_2.5m_bio_15"]]

  # 1. The niche
  temp_optimum   <- global(temperature, median, na.rm = TRUE)[[1]] + runif(1, -1.5, 1.5)
  season_optimum <- global(seasonality, median, na.rm = TRUE)[[1]] + runif(1, -6, 6)
  temp_width     <- 1.5
  season_width   <- 6

  true_suitability <- exp(-(temperature - temp_optimum)^2 / (2 * temp_width^2)) *
                      exp(-(seasonality - season_optimum)^2 / (2 * season_width^2))
  names(true_suitability) <- "true_suitability"

  # 2. Occupied cells
  cells <- as.data.frame(true_suitability, xy = TRUE, na.rm = TRUE)
  cells$occupied <- rbinom(nrow(cells), size = 1, prob = cells$true_suitability)

  # 3. Recording effort: western Europe x10
  well_recorded <- c("France", "United Kingdom", "Belgium", "Netherlands",
                     "Germany", "Switzerland", "Denmark", "Luxembourg")
  country_effort <- world_land %>%
    mutate(effort = ifelse(name %in% well_recorded, 10, 1)) %>%
    dplyr::select(effort)
  effort_raster <- rasterize(vect(country_effort), true_suitability, field = "effort")
  cells$effort  <- terra::extract(effort_raster, cells[, c("x", "y")])[, 2]
  cells$effort[is.na(cells$effort)] <- 1

  # 4. Records
  occupied_cells <- cells %>% filter(occupied == 1)
  even_rows   <- sample(nrow(occupied_cells), size = n_records)
  biased_rows <- sample(nrow(occupied_cells), size = n_records, prob = occupied_cells$effort)

  as_records <- function(rows, scheme) {
    data.frame(species          = paste0("virtual_r", replicate, "_", scheme),
               decimalLongitude = occupied_cells$x[rows],
               decimalLatitude  = occupied_cells$y[rows])
  }

  info <- data.frame(replicate             = replicate,
                     temp_optimum          = temp_optimum,
                     season_optimum        = season_optimum,
                     prevalence            = mean(cells$occupied),
                     suitability_effort_10 = mean(cells$true_suitability[cells$effort == 10]),
                     suitability_effort_1  = mean(cells$true_suitability[cells$effort == 1]),
                     share_west_even       = mean(occupied_cells$effort[even_rows] == 10),
                     share_west_biased     = mean(occupied_cells$effort[biased_rows] == 10))

  return(list(truth  = true_suitability,
              even   = as_records(even_rows, "even"),
              biased = as_records(biased_rows, "biased"),
              info   = info))
}

# End of the script
