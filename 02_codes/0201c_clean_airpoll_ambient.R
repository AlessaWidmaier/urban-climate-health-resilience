################################################################################
#NAME:         0201c_clean_airpoll_ambient.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get population exposure to ambient PM2.5 with and without traffic
#              control and clean cooking
#RUNNING TIME: 4-16 hours per scenario
################################################################################




################################################################################
#SECTION 1: MISCELLANEOUS
################################################################################

#Display starting message
cat(green("\n\nCleaning ambient air pollution data started."))


#Define folders and use local storage for temporary maps
airpoll_dir <- file.path(path$raw, "04_airpoll")
adapt_dir <- file.path(path$adapt, "airpoll")
temp_dir <- file.path(tempdir(), "urban_climate_health_airpoll")
dir_create(temp_dir)
terraOptions(tempdir = temp_dir, memfrac = 0.6, todisk = FALSE, progress = 0)


#Group PM2.5 concentrations in intervals of 0.1 micrograms per cubic metre
bucket_width <- 0.1




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Geographical data -------------------------------------------------------

#Match each year to the corresponding GHSL boundaries
boundaries <- read_csv(file.path(path$geo, "boundary_years.csv"), show_col_types = FALSE) %>%
  filter(year %in% years_airpoll)
stopifnot(setequal(boundaries$year, years_airpoll), !anyDuplicated(boundaries$year))


#Get city boundaries, city fragments and areas outside cities
city_ids <- c("fragment_id", "boundary_year", "city_id", "city_name", "country_id", "ihme_loc_id")
noncity_ids <- c("boundary_year", "country_id", "region_id", "ihme_loc_id")
get_boundaries <- function(file, ids){
  terra::vect(file.path(path$geo, file)) %>%
    tidyterra::select(all_of(ids)) %>%
    st_as_sf() %>%
    st_make_valid() %>%
    st_transform(crs_choice)
}
cities <- get_boundaries("cities.gpkg", c("boundary_year", "city_id"))
city_frag <- get_boundaries("city_frag.gpkg", city_ids)
noncity <- get_boundaries("noncity.gpkg", noncity_ids)



#2.2: Air pollution interventions ---------------------------------------------

#Get the contribution of road transport to PM2.5 and the scope for reducing emissions
road_shares <- list(gbd_maps = rast(file.path(adapt_dir, "airpoll_road_fraction_1km.tif")),
                    edgar = rast(file.path(adapt_dir, "airpoll_transport_fraction_edgar_1km.tif")))
gains <- rast(file.path(adapt_dir, "transport_mtfr_reduction.tif"))
transport <- readRDS(file.path(adapt_dir, "transport_scenarios.rds"))


#Adjust the share from cooking for the fraction of emissions reaching the outdoors
cooking <- readRDS(file.path(adapt_dir, "cooking_scenarios.rds"))
cooking_shares <- readRDS(file.path(adapt_dir, "cooking_ambient_shares.rds"))
cooking_frag <- city_frag %>%
  left_join(cooking_shares, by = "country_id", relationship = "many-to-one") %>%
  mutate(cooking_ambient_share = coalesce(cooking_ambient_share, 0) * cooking_outdoor_escape_fraction)


#Combine both transport estimates with all levels of clean cooking uptake and effectiveness
combined <- crossing(transport_source = names(road_shares), cooking) %>%
  mutate(source_variant = paste0(transport_source, "_cooking_", adapt_effect),
         adapt_intervention = "combined")


#Assess the two interventions separately at medium ambition
scenarios <- bind_rows(
  combined,
  crossing(transport_source = names(road_shares), filter(transport, adapt_scale == "med")) %>%
    mutate(source_variant = transport_source, adapt_intervention = "transport"),
  cooking %>%
    filter(adapt_scale == "med", adapt_effect == "med") %>%
    mutate(source_variant = "cooking_med")) %>%
  mutate(adapt_scenario = paste0("adapt_", adapt_scale),
         reduction_potential = if_else(!is.na(transport_source), "gains_cle_to_mtfr", NA_character_),
         main_specification = adapt_intervention == "combined" & adapt_effect == "med")



#2.3: PM2.5 projections -------------------------------------------------------

#Use 2019-2023 for the baseline and five years centred on each projection year
periods <- tibble(year = years_airpoll,
                  climate_year_start = if_else(year == airpoll_baseline_year,
                                               min(airpoll_baseline_years), year + min(airpoll_slice_offsets)),
                  climate_year_end = if_else(year == airpoll_baseline_year,
                                             max(airpoll_baseline_years), year + max(airpoll_slice_offsets)))


#Get all monthly files for each model and climate scenario
models <- as_tibble(airpoll_model_choices)
n_models <- nrow(models)
stopifnot(n_models == 5, !anyDuplicated(models$model))
model_files <- pmap(models, function(model, climate_variant, grid, calendar){
  prefix <- paste(airpoll_variable, "AERmon", model, scenario_choice, climate_variant, grid, sep = "_")
  files <- list.files(file.path(airpoll_dir, "future"),
                      pattern = paste0("^", prefix, "_[0-9]{6}-[0-9]{6}\\.nc$"), full.names = TRUE)
  if(!length(files)) stop("No PM2.5 projections for ", model)
  sort(files)
}) %>%
  set_names(models$model)




################################################################################
#SECTION 3: GET FIVE-YEAR MEAN PM2.5 CONCENTRATIONS
################################################################################

#3.1: Observed concentrations in 2019-2023 ------------------------------------

#Exclude negative values in the annual SatPM maps (-999.9 indicates missing data)
cat(green("\nGetting mean PM2.5 concentrations in 2019-2023."))
annual_pm25 <- map(airpoll_baseline_years, function(yr){
  file <- paste0("V6GL02.04.CNNPM25.GL.", yr, "01-", yr, "12.nc")
  pm25 <- rast(file.path(airpoll_dir, "baseline", file))
  crs(pm25) <- crs_choice
  terra::clamp(pm25, lower = 0, values = FALSE)
})


#Average across the years with observations in each grid cell
baseline <- mean(do.call(c, annual_pm25), na.rm = TRUE)
rm(annual_pm25)



#3.2: Monthly near-surface PM2.5 concentrations by model -----------------------

#Account for leap years in models using the Gregorian calendar
is_leap_year <- function(year){
  year %% 4 == 0 & (year %% 100 != 0 | year %% 400 == 0)
}


#Weight each month by the number of days in the model calendar
get_month_weights <- function(years, months, calendar){
  if(calendar == "360_day") return(rep(30, length(months)))
  days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)[months]
  if(calendar %in% c("gregorian", "standard", "proleptic_gregorian")){
    days[months == 2 & is_leap_year(years)] <- 29
  }
  days
}


#Select the level closest to the ground for each month
near_surface_layers <- function(depths, timestamps){
  if(length(depths) != length(timestamps) || any(!is.finite(depths))) return(integer())
  layers <- which(depths == max(depths))
  if(anyDuplicated(timestamps[layers]) || length(layers) != length(unique(timestamps))) return(integer())
  layers
}


#Read monthly concentrations for one file
read_pm25 <- function(file){
  pm25 <- rast(file, subds = airpoll_variable, drivers = "NETCDF")
  dates <- terra::time(pm25)
  stopifnot(length(dates) == nlyr(pm25), !anyNA(dates))
  layers <- near_surface_layers(terra::depth(pm25), dates)


  #Read the level directly from the NetCDF file if terra reports the same depth for all layers
  if(!length(layers)){
    dataset <- sprintf('NETCDF:"%s":%s', normalizePath(file, winslash = "/"), airpoll_variable)
    metadata <- unlist(strsplit(terra::describe(dataset), "\n", fixed = TRUE))
    levels <- grep("^\\s*NETCDF_DIM_lev=", metadata, value = TRUE)
    layers <- near_surface_layers(as.numeric(sub("^.*=", "", levels)), dates)
    if(!length(layers)) stop("Cannot identify the near-surface level in ", basename(file))
  }
  pm25[[layers]]
}


#Combine files in chronological order and check that each month occurs only once
cat(green("\nReading monthly PM2.5 projections."))
projections <- map2(model_files, models$calendar, function(files, calendar){
  pm25 <- do.call(c, map(files, read_pm25))
  pm25 <- pm25[[order(terra::time(pm25))]]
  dates <- terra::time(pm25)
  years <- as.numeric(format(dates, "%Y"))
  months <- as.numeric(format(dates, "%m"))
  stopifnot(!anyDuplicated(paste(years, months)))
  list(pm25 = pm25, year = years, days = get_month_weights(years, months, calendar))
})



#3.3: Project concentrations to 2030 and 2050 ---------------------------------

#Get the day-weighted mean over all 60 months
get_mean_pm25 <- function(model, years){
  layers <- which(model$year %in% years)
  stopifnot(length(layers) == 12 * length(years))
  terra::weighted.mean(model$pm25[[layers]], w = model$days[layers], na.rm = TRUE)
}


#Get each model's mean concentration over the SatPM baseline period
model_baselines <- map(projections, get_mean_pm25, years = airpoll_baseline_years)


#Apply the proportional change in each model to the observed SatPM concentrations
project_pm25 <- function(model_name, yr){
  current <- model_baselines[[model_name]]
  future <- get_mean_pm25(projections[[model_name]], yr + airpoll_slice_offsets)
  change <- terra::ifel(current > 0, future / current, NA) %>%
    terra::rotate() %>%
    terra::resample(baseline, method = "bilinear")
  baseline * change
}




################################################################################
#SECTION 4: GET REDUCTIONS IN AMBIENT PM2.5
################################################################################

#4.1: Align transport data with the SatPM grid --------------------------------

#Limit shares to 0-1 and assume no reduction where the source estimate is missing
get_share <- function(x){
  share <- terra::clamp(x, lower = 0, upper = 1, values = TRUE)
  terra::ifel(is.na(share), 0, share)
}


#Align the GBD-MAPS and EDGAR road shares with SatPM
cat(green("\nAligning road transport shares and GAINS reductions with SatPM."))
road_shares <- map(road_shares, function(share){
  share <- terra::crop(share, baseline, snap = "near")
  if(!compareGeom(share, baseline, stopOnError = FALSE)){
    share <- terra::resample(share, baseline, method = "bilinear")
  }
  get_share(share)
})


#Interpolate the GAINS reduction potential to the SatPM grid
gains <- gains %>%
  terra::crop(baseline, snap = "near") %>%
  terra::resample(baseline, method = "bilinear")



#4.2: Transport and clean cooking interventions --------------------------------

#Restrict both interventions to the city boundaries in the relevant year
get_reductions <- function(yr, boundary){
  city_mask <- cities %>%
    filter(boundary_year == boundary) %>%
    terra::vect() %>%
    terra::rasterize(baseline, field = 1, background = 0)
  potential <- get_share(gains[[paste0("y", yr)]])
  traffic <- map(road_shares, ~ .x * potential * city_mask)


  #Allow the contribution from cooking to vary by country within cross-border cities
  cooking_map <- cooking_frag %>%
    filter(boundary_year == boundary) %>%
    terra::vect() %>%
    terra::rasterize(baseline, field = "cooking_ambient_share", background = 0)
  list(traffic = traffic, cooking = cooking_map)
}


#Apply both reductions to the same initial concentration and cap their sum at 100%
adapt_pm25 <- function(pm25, reductions, scenario){
  traffic <- if(scenario$adapt_intervention == "cooking") 0 else
    reductions$traffic[[scenario$transport_source]]
  cooking <- if(scenario$adapt_intervention == "transport") 0 else
    reductions$cooking * scenario$cooking_ambient_effect_factor
  reduction <- terra::clamp((traffic + cooking) * scenario$airpoll_scale_factor,
                            lower = 0, upper = 1, values = TRUE)
  pm25 * (1 - reduction)
}




################################################################################
#SECTION 5: GET POPULATION EXPOSURE TO PM2.5
################################################################################

#5.1: Population exposed by concentration interval ----------------------------

#Count people in cells with PM2.5 data only
get_population <- function(valid, population, areas){
  exactextractr::exact_extract(valid, areas, fun = "weighted_sum", weights = population,
                               default_weight = 0, progress = FALSE) %>%
    unlist() %>%
    as.numeric()
}


#Get the population share in each concentration interval
get_exposure <- function(buckets, population, areas, covered, yr){
  shares <- exactextractr::exact_extract(buckets, areas, fun = "weighted_frac", weights = population,
                                         default_weight = 0, force_df = TRUE, progress = FALSE)


  #Multiply shares by the population covered and assign the midpoint of each interval
  areas %>%
    st_drop_geometry() %>%
    as_tibble() %>%
    bind_cols(tibble(population_covered = covered), as_tibble(shares)) %>%
    mutate(year = yr) %>%
    pivot_longer(starts_with("weighted_frac_"), names_to = "bucket", values_to = "share") %>%
    mutate(pm25_bucket = as.numeric(str_remove(bucket, "^weighted_frac_")) * bucket_width + bucket_width / 2,
           population_exposed = share * population_covered) %>%
    filter(is.finite(population_exposed), population_exposed > 0) %>%
    select(-population_covered, -bucket, -share)
}



#5.2: Average across models ---------------------------------------------------

#Check that every populated area is represented in all five models
validate_ensemble_members <- function(data, id_columns, expected_models, scenario_columns = character()){
  counts <- data %>%
    group_by(across(all_of(c(id_columns, "year", scenario_columns)))) %>%
    summarise(n_models = n_distinct(model), .groups = "drop")
  if(any(counts$n_models != expected_models)) stop("Incomplete PM2.5 model coverage.")
}


#Give each model equal weight, including those with no population in a particular interval
average_ensemble_distributions <- function(data, id_columns, expected_models, scenario_columns = character()){
  data %>%
    group_by(across(all_of(c(id_columns, "year", scenario_columns, "pm25_bucket")))) %>%
    summarise(population_exposed = sum(population_exposed) / expected_models, .groups = "drop")
}


#Combine model estimates in the same order for each area
get_average <- function(distributions, ids, adapted = FALSE){
  data <- bind_rows(distributions, .id = "model")
  if(!adapted) data <- arrange(data, model)
  validate_ensemble_members(data, ids, n_models)
  average_ensemble_distributions(data, ids, n_models)
}



#5.3: Exposure by year and intervention --------------------------------------

#Select the boundaries and sum population counts on the SatPM grid
get_annual_exposure <- function(yr){
  cat(green(paste0("\nGetting PM2.5 exposure in ", yr, ".")))
  boundary <- boundaries$boundary_year[boundaries$year == yr]
  urban <- filter(city_frag, boundary_year == boundary)
  rural <- filter(noncity, boundary_year == boundary)
  stopifnot(nrow(urban) > 0, nrow(rural) > 0)
  population <- rast(population_raster_path(yr)) %>%
    terra::resample(baseline, method = "sum")


  #Calculate the observed baseline once and apply interventions from the policy start year
  observed <- yr == airpoll_baseline_year
  active <- !observed && yr >= airpoll_policy_start_year
  if(active) reductions <- get_reductions(yr, boundary)
  city_results <- noncity_results <- list()
  adapted <- vector("list", nrow(scenarios))


  #Get exposure in and outside cities before the interventions
  for(model_name in models$model){
    pm25 <- if(observed) baseline else project_pm25(model_name, yr)
    valid <- terra::ifel(!is.na(pm25), 1, NA)
    city_pop <- get_population(valid, population, urban)
    noncity_pop <- get_population(valid, population, rural)
    buckets <- floor(pm25 / bucket_width)
    city_results[[model_name]] <- get_exposure(buckets, population, urban, city_pop, yr)
    noncity_results[[model_name]] <- get_exposure(buckets, population, rural, noncity_pop, yr)
    rm(valid, buckets)


    #Use the same observed distribution for all models in 2023
    if(observed){
      city_results <- rep(city_results, n_models) %>% set_names(models$model)
      noncity_results <- rep(noncity_results, n_models) %>% set_names(models$model)
      break
    }


    #Recalculate exposure in cities for each intervention
    if(active){
      for(i in seq_len(nrow(scenarios))){
        adjusted <- adapt_pm25(pm25, reductions, scenarios[i, ])
        adapted[[i]][[model_name]] <- get_exposure(floor(adjusted / bucket_width), population,
                                                  urban, city_pop, yr)
        rm(adjusted)
        gc()
      }
    }
    rm(pm25)
    cat(green(paste0("\nCompleted ", model_name, " in ", yr, ".")))
  }


  #Average population counts separately for each intervention
  city_mean <- get_average(city_results, city_ids)
  noncity_mean <- get_average(noncity_results, noncity_ids)
  for(i in seq_len(nrow(scenarios))){
    scenario <- scenarios[i, ]
    exposure <- if(active) get_average(adapted[[i]], city_ids, adapted = TRUE) else city_mean
    adapted[[i]] <- exposure %>%
      mutate(adapt_intervention = scenario$adapt_intervention, source_variant = scenario$source_variant,
             adapt_scale = scenario$adapt_scale, adapt_scenario = scenario$adapt_scenario, .before = year)
  }
  list(city = city_mean, noncity = noncity_mean, adapted = bind_rows(adapted))
}


#Combine the three years
exposure <- map(years_airpoll, get_annual_exposure)
airpoll_city_frag <- map_dfr(exposure, "city") %>%
  arrange(year, fragment_id, pm25_bucket)
airpoll_noncity <- map_dfr(exposure, "noncity") %>%
  arrange(year, country_id, region_id, pm25_bucket)
airpoll_city_frag_adapt <- map_dfr(exposure, "adapted") %>%
  arrange(adapt_intervention, source_variant, adapt_scenario, year, fragment_id, pm25_bucket)




################################################################################
#SECTION 6: SAVE AND CLOSE
################################################################################

#Save the population exposed to each level of PM2.5
dir_create(path$air)
saveRDS(airpoll_city_frag, file.path(path$air, "air_city_frag.rds"))
saveRDS(airpoll_noncity, file.path(path$air, "air_noncity.rds"))
saveRDS(airpoll_city_frag_adapt, file.path(path$air, "air_city_frag_adapt.rds"))


#Save the climate scenario and source files used for each model
ensemble_models <- models %>%
  mutate(scenario = scenario_choice, variable = airpoll_variable,
         projection_files = map_chr(model, ~ paste(basename(model_files[[.x]]), collapse = ";")))
saveRDS(ensemble_models, file.path(path$air, "air_ensemble_models.rds"))


#Save the intervention assumptions and the share implemented in each year
airpoll_scenarios <- crossing(scenarios, year = years_airpoll) %>%
  left_join(periods, by = "year") %>%
  mutate(n_models = n_models, ensemble_method = "equal_weighted_model_specific_distributions",
         airpoll_adaptation_intervention = adapt_intervention,
         airpoll_intervention_boundary = "active_dynamic_ghsl_city",
         airpoll_policy_start_year = airpoll_policy_start_year,
         airpoll_policy_active = as.numeric(year >= airpoll_policy_start_year),
         airpoll_realised_scale_factor = airpoll_scale_factor * airpoll_policy_active,
         cooking_ambient_share_year = if_else(adapt_intervention != "transport", 2010L, NA_integer_),
         cooking_outdoor_escape_fraction = if_else(adapt_intervention != "transport",
                                                   cooking_outdoor_escape_fraction, NA_real_)) %>%
  arrange(adapt_intervention, source_variant, adapt_scenario, year)
saveRDS(airpoll_scenarios, file.path(path$air, "air_scenarios.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nCleaning ambient air pollution data complete."))
