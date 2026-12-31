################################################################################
#NAME:         0204_get_excess_risk.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Calculate excess relative risk by cause with and without
#              intervention and prepare the inputs for paired draws
#RUNNING TIME: 10-65 min per scenario
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nComputing air pollution and heat-related excess risk started."))


#Match the exposure data to the selected pathway
years_er <- sort(unique(c(years_airpoll, years_heat)))
heat_input_dir <- path$heat
air_models <- readRDS(file.path(path$air, "air_ensemble_models.rds"))
stopifnot(identical(unique(as.character(air_models$scenario)), scenario_choice))
er_input_sources <- list(heat_scenario = scenario_choice, heat = heat_input_dir, air = path$air)




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Read in geographical data ------------------------------------------------

#Get the parent location for areas without a minimum-risk temperature
ihme_locations <- read_excel(
  file.path(path$raw, "01_geographies/IHME_hierarchies/IHME_hierarchies.xlsx"),
  sheet = "All Location Hierarchies") %>%
  select(c(ihme_loc_id = 2, parent_loc_id = 4)) %>%
  mutate(ihme_loc_id = as.character(ihme_loc_id), parent_loc_id = as.character(parent_loc_id))


#Keep the identifiers for city fragments, areas outside cities and countries
read_areas <- function(file) terra::vect(file.path(path$geo, file)) %>% as.data.frame()
city_frag <- read_areas("city_frag.gpkg") %>%
  select(fragment_id, boundary_year, city_id, city_name, country_id, ihme_loc_id)
noncity <- read_areas("noncity.gpkg") %>% select(boundary_year, country_id, ihme_loc_id)
country <- read_areas("countries.gpkg") %>% select(country_id, national_ihme_loc_id = ihme_loc_id)


#Read boundary-year mappings
ghsl_boundary_years <- read_csv(file.path(path$geo, "boundary_years.csv"))



#2.2: Read in relative-risk data -----------------------------------------------

#Read air pollution and heat relative-risk and TMREL data
airpoll_rr <- readRDS(file.path(path$rr, "air_rr.rds"))
airpoll_tmrel <- readRDS(file.path(path$rr, "air_tmrel.rds"))
heat_rr <- readRDS(file.path(path$rr, "heat_rr.rds"))
heat_tmrel <- readRDS(file.path(path$rr, "heat_tmrel.rds"))


#Match the causes in the curves to those specified in 00
rr_cause_risk_scope <- bind_rows(
  airpoll_rr %>% distinct(cause_id) %>% mutate(risk = "air_pollution"),
  heat_rr %>% distinct(cause_id) %>% mutate(risk = "heat"))
stopifnot(dplyr::setequal(select(health_cause_risk_scope, cause_id, risk), rr_cause_risk_scope))



#2.3: Read in air pollution data -----------------------------------------------

#Read air pollution exposure distributions
airpoll_city_frag <- readRDS(file.path(path$air, "air_city_frag.rds"))
airpoll_noncity <- readRDS(file.path(path$air, "air_noncity.rds"))
airpoll_city_frag_adapt <- readRDS(file.path(path$air, "air_city_frag_adapt.rds"))
airpoll_household <- readRDS(file.path(path$air, "air_household_exposure.rds"))
airpoll_household_scenarios <- readRDS(file.path(path$air, "air_household_scenarios.rds"))
expected_airpoll_scenarios <- readRDS(file.path(path$air, "air_scenarios.rds")) %>%
  distinct(year, source_variant, adapt_scenario)


#Check coverage of each exposure year
check_years <- function(years, ...){
  stopifnot(all(map_lgl(list(...), ~ setequal(unique(.x$year), years))))
}
check_years(years_airpoll, airpoll_city_frag, airpoll_noncity, airpoll_city_frag_adapt)



#2.4: Read in heat data --------------------------------------------------------

#Read the temperature distributions and corresponding populations
cat(green("\nReading temperature distributions."))
heat_city_frag <- readRDS(file.path(heat_input_dir, "temp_city_frag.rds"))
heat_noncity <- readRDS(file.path(heat_input_dir, "temp_noncity.rds"))
heat_city_frag_adapt <- readRDS(file.path(heat_input_dir, "temp_city_frag_adapt.rds"))
heat_adapt_scenario_manifest <- readRDS(file.path(heat_input_dir, "heat_scenarios.rds"))
annual_temp_city_frag <- readRDS(file.path(heat_input_dir, "annual_temp_city_frag.rds"))
annual_temp_noncity <- readRDS(file.path(heat_input_dir, "annual_temp_noncity.rds"))
population_city_frag <- readRDS(file.path(heat_input_dir, "heat_pop_city_frag.rds"))
population_noncity <- readRDS(file.path(heat_input_dir, "heat_pop_noncity.rds"))


#Get the intervention combinations for the analysis years
expected_heat_scenarios <- heat_adapt_scenario_manifest %>%
  filter(year %in% years_heat) %>%
  distinct(year, source_variant, adapt_scenario)


#Check the years used for temperature exposure and population
check_years(years_heat, heat_city_frag, heat_noncity, heat_city_frag_adapt, annual_temp_city_frag,
            annual_temp_noncity, population_city_frag, population_noncity)




################################################################################
#SECTION 3: TIDY DATA AND DEFINE FUNCTIONS
################################################################################

#3.1: Create target mappings ---------------------------------------------------

#Create city-fragment and non-city mappings
city_frag_map <- city_frag %>%
  left_join(country, by = "country_id") %>%
  mutate(target_type = "city_fragment", target_id = paste0("city_frag_", fragment_id))
noncity_map <- noncity %>%
  select(-boundary_year) %>%
  distinct() %>%
  left_join(country, by = "country_id") %>%
  mutate(target_type = "noncity", target_id = paste0("noncity_", ihme_loc_id))
target_map <- bind_rows(city_frag_map, noncity_map)


#Create country and output mappings
country_map <- country %>%
  mutate(target_type = "country",
         target_id = paste0("country_", national_ihme_loc_id), ihme_loc_id = national_ihme_loc_id)
output_map <- bind_rows(target_map, country_map)


#Keep one geographical identifier per area
stopifnot(!anyDuplicated(output_map$target_id), !anyNA(output_map$national_ihme_loc_id))


#Create the target aggregation map
aggregation_map <- bind_rows(
  target_map %>% transmute(source_id = target_id, target_id = target_id),
  target_map %>% transmute(source_id = target_id, target_id = paste0("country_", national_ihme_loc_id)))


#Create expected target-year combinations
expected_target_years <- bind_rows(
  city_frag_map %>%
    inner_join(
      ghsl_boundary_years,
      by = "boundary_year",
      relationship = "many-to-many") %>%
    filter(year %in% years_er) %>%
    select(target_id, year),
  crossing(target_id = noncity_map$target_id, year = years_er)) %>%
  distinct()
expected_heat_target_years <- expected_target_years %>%
  filter(year %in% years_heat)



#3.2: Combine exposure data across target types --------------------------------

#Use a common identifier for each city fragment and non-city area
combine_areas <- function(city, other, years){
  bind_rows(mutate(city, target_id = paste0("city_frag_", fragment_id)),
            mutate(other, target_id = paste0("noncity_", ihme_loc_id))) %>%
    filter(year %in% years)
}
adapt_columns <- c("adapt_scenario", "source_variant")


#Get the population exposed to each PM2.5 concentration
airpoll_target <- combine_areas(airpoll_city_frag, airpoll_noncity, years_airpoll) %>%
  select(target_id, year, pm25_bucket, population_exposed)
airpoll_adapt_target <- airpoll_city_frag_adapt %>%
  filter(year %in% years_airpoll) %>%
  transmute(target_id = paste0("city_frag_", fragment_id), adapt_scenario, source_variant,
            year, pm25_bucket, population_exposed)


#Get person-days in each temperature interval
heat_target <- combine_areas(heat_city_frag, heat_noncity, years_heat) %>%
  select(target_id, year, temp_bucket, person_days)
heat_adapt_target <- heat_city_frag_adapt %>%
  filter(year %in% years_heat) %>%
  transmute(target_id = paste0("city_frag_", fragment_id), adapt_scenario, source_variant,
            year, temp_bucket, person_days)


#Keep annual temperatures and the full-year denominator, including days without observations
annual_temp_target <- combine_areas(annual_temp_city_frag, annual_temp_noncity, years_heat) %>%
  select(target_id, year, annual_temp_c)
population_target <- combine_areas(population_city_frag, population_noncity, years_heat) %>%
  select(target_id, year, population, valid_person_days) %>%
  right_join(expected_heat_target_years, by = c("target_id", "year")) %>%
  mutate(total_person_days = population * 365)
rm(heat_city_frag_adapt, airpoll_city_frag_adapt)
gc()


#Match the intervention cases to the scenarios from 0201c and 0202c
if(!dplyr::setequal(airpoll_adapt_target %>% distinct(year, source_variant, adapt_scenario),
                   expected_airpoll_scenarios) ||
   !dplyr::setequal(heat_adapt_target %>% distinct(year, source_variant, adapt_scenario),
                   expected_heat_scenarios)){
  stop("Adaptation inputs do not match the air-pollution and heat scenario manifests.")
}



#3.3: Define common functions --------------------------------------------------

#Identify and order draw columns
get_draw_names <- function(x, prefix){
  draw_names <- names(x)[grepl(paste0("^", prefix, "[0-9]+$"), names(x))]
  draw_names[order(as.numeric(sub(prefix, "", draw_names)))]
}


#Calculate row means in chunks to avoid copying all draw columns at once
row_draw_mean <- function(x, draw_names, chunk_size = 2000L){
  result <- numeric(nrow(x))
  chunk_starts <- seq.int(1L, nrow(x), by = chunk_size)
  for(chunk_start in chunk_starts){
    chunk_rows <- chunk_start:min(chunk_start + chunk_size - 1L, nrow(x))
    result[chunk_rows] <- rowMeans(as.matrix(x[chunk_rows, draw_names, drop = FALSE]), na.rm = TRUE)
  }
  result
}


#Aggregate exposure across target types
aggregate_exposure <- function(x, strata, count_name){
  x %>%
    rename(source_id = target_id) %>%
    inner_join(aggregation_map, by = "source_id", relationship = "many-to-many") %>%
    group_by(across(all_of(c("target_id", "year", strata)))) %>%
    summarise(across(all_of(count_name), sum), .groups = "drop")
}




################################################################################
#SECTION 4: COMPUTE EXCESS RELATIVE RISK FOR AIR POLLUTION
################################################################################

#4.1: Prepare relative-risk and exposure data ----------------------------------

#Calculate central air pollution relative-risk and TMREL values
airpoll_draw_names <- get_draw_names(airpoll_rr, "draw_")
airpoll_rr_central <- airpoll_rr %>%
  select(cause_id, pm25_ugm3)
airpoll_rr_central$rr_central <- row_draw_mean(airpoll_rr, airpoll_draw_names)
airpoll_tmrel_central <- mean(airpoll_tmrel$tmrel_ugm3)


#Read shared risk functions
source(file.path(code_dir, "0204_excess_risk_functions.R"))


#Preserve fuel-specific household exposure when aggregating to national targets
airpoll_exposure <- aggregate_exposure(
  attach_household_exposure(airpoll_target, airpoll_household),
  strata = c("pm25_bucket", "biomass_share", "coal_share",
             "biomass_excess_pm25", "coal_excess_pm25",
             "cooking_coverage", "cooking_effect"), count_name = "population_exposed")



#4.2: Calculate central excess relative risk -----------------------------------

#Get excess relative risk with and without adaptation
cat(green("\nCalculating excess risk from air pollution."))
airpoll_er_central <- calculate_airpoll_er(airpoll_exposure)
airpoll_er_adapt <- calculate_airpoll_er(
  attach_household_exposure(
    airpoll_adapt_target, airpoll_household, airpoll_household_scenarios),
  scenario_columns = adapt_columns)


#Use the same non-city risk in all scenarios where a city fragment has no PM2.5 data
missing_airpoll_city <- expected_target_years %>%
  semi_join(city_frag_map %>% select(target_id), by = "target_id") %>%
  anti_join(
    airpoll_er_central %>% distinct(target_id, year),
    by = c("target_id", "year")) %>%
  left_join(
    city_frag_map %>% select(target_id, city_id, ihme_loc_id),
    by = "target_id") %>%
  mutate(fallback_target_id = paste0("noncity_", ihme_loc_id))
if(nrow(missing_airpoll_city) > 0){


  #Create fallback excess risks from corresponding non-city targets
  airpoll_er_fallback <- missing_airpoll_city %>%
    select(target_id, year, fallback_target_id) %>%
    inner_join(
      airpoll_er_central %>% rename(fallback_target_id = target_id),
      by = c("fallback_target_id", "year")) %>%
    select(target_id, year, cause_id, risk, excess_rr)


  #Apply the non-city estimate to all interventions in the same year
  airpoll_er_central <- bind_rows(airpoll_er_central, airpoll_er_fallback)
  airpoll_er_adapt <- bind_rows(airpoll_er_adapt,
                               inner_join(airpoll_er_fallback, expected_airpoll_scenarios, by = "year"))
}




################################################################################
#SECTION 5: COMPUTE EXCESS RELATIVE RISK FOR HEAT
################################################################################

#5.1: Prepare relative-risk and TMREL data -------------------------------------

#Calculate central heat relative-risk and latest TMREL values
heat_draw_names <- get_draw_names(heat_rr, "draw_")
heat_tmrel_names <- get_draw_names(heat_tmrel, "tmrel_")
heat_rr_central <- heat_rr %>%
  select(cause_id, annual_temp_c, daily_temp_c)
heat_rr_central$rr_central <- row_draw_mean(heat_rr, heat_draw_names)
heat_tmrel_latest <- heat_tmrel %>%
  filter(year == max(year))
heat_tmrel_central <- heat_tmrel_latest %>%
  select(ihme_loc_id, annual_temp_c)
heat_tmrel_central$tmrel_c <- row_draw_mean(heat_tmrel_latest, heat_tmrel_names)


#Define function to find the closest IHME parent with available TMREL data
get_tmrel_parent <- function(location_ids, available_tmrel_ids){
  available_tmrel_ids <- as.character(available_tmrel_ids)
  vapply(location_ids, function(location_id){
    current_id <- as.character(location_id)
    visited_ids <- character()
    while(!current_id %in% available_tmrel_ids){
      if(is.na(current_id) || current_id %in% visited_ids){
        return(NA_real_)
      }
      visited_ids <- c(visited_ids, current_id)
      current_location <- ihme_locations %>%
        filter(ihme_loc_id == current_id)
      if(nrow(current_location) != 1){
        return(NA_real_)
      }
      current_id <- current_location$parent_loc_id[1]
    }
    as.numeric(current_id)
  }, numeric(1))
}


#Create the nearest available TMREL parent mapping
tmrel_parent_map <- target_map %>%
  distinct(ihme_loc_id) %>%
  mutate(tmrel_ihme_loc_id = get_tmrel_parent(ihme_loc_id, unique(heat_tmrel_central$ihme_loc_id)))



#5.2: Assign fixed annual temperature categories -------------------------------

#Get the 2023 population-weighted temperature for each city within an IHME location
city_baseline_fallback <- annual_temp_city_frag %>%
  filter(year == heat_baseline_year, is.finite(annual_temp_c)) %>%
  left_join(
    population_city_frag %>%
      select(c(fragment_id, year, population)),
    by = c("fragment_id", "year")) %>%
  group_by(city_id, ihme_loc_id, year) %>%
  summarise(
    city_fallback_temp_c = {
      weights <- ifelse(is.finite(population) & population > 0, population, 0)
      if(sum(weights) > 0){
        weighted.mean(annual_temp_c, weights)
      } else {
        mean(annual_temp_c)
      }
    }, .groups = "drop")


#Create non-city values used to fill remaining missing annual temperatures
annual_temp_fallback <- annual_temp_target %>%
  inner_join(
    noncity_map %>% select(c(target_id, ihme_loc_id)),
    by = "target_id") %>%
  filter(year == heat_baseline_year, is.finite(annual_temp_c)) %>%
  select(c(ihme_loc_id, year, fallback_temp_c = annual_temp_c))


#Retain the earliest finite value for targets without any baseline comparator
annual_temp_earliest <- annual_temp_target %>%
  filter(is.finite(annual_temp_c)) %>%
  group_by(target_id) %>%
  filter(year == min(year)) %>%
  summarise(earliest_temp_c = mean(annual_temp_c), .groups = "drop")


#Fill gaps using the same city, the surrounding area, then the earliest available year
annual_temp_baseline <- target_map %>%
  transmute(target_id, year = heat_baseline_year, city_id, ihme_loc_id) %>%
  left_join(annual_temp_target, by = c("target_id", "year")) %>%
  left_join(city_baseline_fallback, by = c("city_id", "ihme_loc_id", "year")) %>%
  left_join(annual_temp_fallback, by = c("ihme_loc_id", "year")) %>%
  left_join(annual_temp_earliest, by = "target_id") %>%
  mutate(annual_temp_c = case_when(is.finite(annual_temp_c) ~ annual_temp_c,
                                   is.finite(city_fallback_temp_c) ~ city_fallback_temp_c,
                                   is.finite(fallback_temp_c) ~ fallback_temp_c,
                                   is.finite(earliest_temp_c) ~ earliest_temp_c))


#Assign fixed annual temperature categories and TMRELs
heat_annual_range <- range(heat_rr_central$annual_temp_c)
annual_temp_category <- annual_temp_baseline %>%
  group_by(target_id, ihme_loc_id) %>%
  summarise(
    annual_temp_category = if(all(!is.finite(annual_temp_c))){
      NA_real_
    } else {
      round(mean(annual_temp_c[is.finite(annual_temp_c)]))
    },
    .groups = "drop") %>%
  mutate(annual_temp_category = pmin(
    heat_annual_range[2],
    pmax(heat_annual_range[1], annual_temp_category))) %>%
  left_join(tmrel_parent_map, by = "ihme_loc_id") %>%
  left_join(
    heat_tmrel_central %>%
      rename(tmrel_ihme_loc_id = ihme_loc_id,
             annual_temp_category = annual_temp_c),
    by = c("tmrel_ihme_loc_id", "annual_temp_category"))


#Keep one annual temperature category and TMREL for each populated area
missing_heat_parameters <- annual_temp_category %>%
  semi_join(filter(population_target, population > 0), by = "target_id") %>%
  filter(!is.finite(annual_temp_category) | !is.finite(tmrel_c))
if(nrow(missing_heat_parameters)) stop("Missing temperature category or TMREL in populated areas.")



#5.3: Fill gaps in temperature exposure ---------------------------------------

#Calculate valid temperature coverage by target-year
coverage_tolerance <- 0.000001
population_target <- population_target %>%
  mutate(temp_coverage = ifelse(total_person_days > 0, valid_person_days / total_person_days, 1))


#Identify populated targets without valid heat exposure
missing_heat <- population_target %>%
  filter(population > 0,
         temp_coverage <= coverage_tolerance) %>%
  left_join(
    target_map %>% select(c(target_id, ihme_loc_id)), by = "target_id")
if(nrow(missing_heat) > 0){


  #Use any non-city distribution with positive coverage and retain its denominator
  heat_fallback <- population_target %>%
    filter(temp_coverage > coverage_tolerance,
           population > 0) %>%
    inner_join(
      noncity_map %>% select(c(target_id, ihme_loc_id)),
      by = "target_id") %>%
    select(c(
      ihme_loc_id,
      year,
      fallback_target_id = target_id,
      fallback_person_days = valid_person_days, fallback_coverage = temp_coverage))
  missing_heat <- missing_heat %>%
    left_join(heat_fallback, by = c("ihme_loc_id", "year"))


  #Flag areas where even the surrounding area has no data
  if(anyNA(missing_heat$fallback_target_id)) warning("Some areas lack a non-city temperature estimate.")


  #Scale available fallback distributions to the missing target's person-days
  heat_imputed <- missing_heat %>%
    filter(!is.na(fallback_target_id), fallback_person_days > 0) %>%
    select(c(
      target_id,
      year,
      total_person_days,
      fallback_target_id,
      fallback_person_days)) %>%
    inner_join(
      heat_target %>%
        rename(fallback_target_id = target_id),
      by = c("fallback_target_id", "year"),
      relationship = "many-to-many") %>%
    transmute(
      target_id,
      year, temp_bucket, person_days = person_days / fallback_person_days * total_person_days)
  heat_target <- heat_target %>%
    anti_join(missing_heat, by = c("target_id", "year")) %>%
    bind_rows(heat_imputed)
}


#Keep the same imputed distribution across all interventions
missing_heat_city <- missing_heat %>%
  semi_join(city_frag_map, by = "target_id") %>%
  select(c(target_id, year))
if(nrow(missing_heat_city) > 0){
  heat_adapt_imputed <- missing_heat_city %>%
    inner_join(
      heat_adapt_scenario_manifest %>%
        filter(year %in% years_heat) %>%
        select(c(year, all_of(adapt_columns))),
      by = "year",
      relationship = "many-to-many") %>%
    inner_join(
      heat_target,
      by = c("target_id", "year"),
      relationship = "many-to-many") %>%
    select(c(target_id, all_of(adapt_columns), year, temp_bucket, person_days))
  heat_adapt_target <- heat_adapt_target %>%
    anti_join(missing_heat_city, by = c("target_id", "year")) %>%
    bind_rows(heat_adapt_imputed)
}



#5.4: Aggregate temperature exposure ------------------------------------------

#Keep the baseline temperature category and TMREL when combining areas within countries
heat_strata <- c("temp_bucket", "annual_temp_category", "tmrel_ihme_loc_id", "tmrel_c")
heat_parameters <- annual_temp_category %>%
  select(target_id, annual_temp_category, tmrel_ihme_loc_id, tmrel_c)
heat_exposure <- heat_target %>%
  left_join(heat_parameters, by = "target_id") %>%
  aggregate_exposure(heat_strata, "person_days")


#Aggregate full-year denominators for unadapted exposure
heat_denominators <- population_target %>%
  rename(source_id = target_id) %>%
  inner_join(aggregation_map, by = "source_id", relationship = "many-to-many") %>%
  group_by(target_id, year) %>%
  summarise(total_person_days = sum(total_person_days), .groups = "drop")


#Aggregate adapted exposure by scenario and temperature category
heat_exposure_adapt <- heat_adapt_target %>%
  left_join(heat_parameters, by = "target_id") %>%
  group_by(across(all_of(c("target_id", "year", adapt_columns, heat_strata)))) %>%
  summarise(person_days = sum(person_days), .groups = "drop")


#Create full-year denominators for adapted city fragments
heat_denominators_adapt <- population_target %>%
  semi_join(city_frag_map, by = "target_id") %>%
  select(c(target_id, year, total_person_days)) %>%
  inner_join(select(expected_heat_scenarios, year, all_of(adapt_columns)),
             by = "year", relationship = "many-to-many")



#5.5: Calculate excess relative risk ------------------------------------------

#Get excess relative risk with and without adaptation
cat(green("\nCalculating excess risk from heat."))
heat_er_central <- calculate_heat_er(heat_exposure, heat_denominators)
heat_er_adapt <- calculate_heat_er(
  heat_exposure_adapt, heat_denominators_adapt, scenario_columns = adapt_columns)




################################################################################
#SECTION 6: SAVE AND CLOSE
################################################################################

#6.1: Tidy and check output data -----------------------------------------------

#Combine central air pollution and heat results
excess_risk <- bind_rows(airpoll_er_central, heat_er_central) %>%
  left_join(output_map, by = "target_id") %>%
  select(target_type, target_id, fragment_id, city_id, city_name, country_id, ihme_loc_id,
         national_ihme_loc_id, year, cause_id, risk, excess_rr) %>%
  arrange(target_type, target_id, risk, cause_id, year)


#Format adaptation results
format_adapt_er <- function(x){
  x %>%
    left_join(output_map, by = "target_id") %>%
    select(
      target_type, target_id, fragment_id, city_id, city_name, country_id,
      ihme_loc_id, national_ihme_loc_id, adapt_scenario, source_variant,
      year, cause_id, risk, excess_rr) %>%
    arrange(target_id, source_variant, adapt_scenario, cause_id, year)
}


#Format air pollution and heat adaptation results
excess_risk_airpoll_adapt <- format_adapt_er(airpoll_er_adapt)
excess_risk_heat_adapt <- format_adapt_er(heat_er_adapt)


#Check each cause and risk appears once per area, year and scenario
for(result in list(excess_risk, excess_risk_airpoll_adapt, excess_risk_heat_adapt)){
  keys <- intersect(c("target_id", "year", adapt_columns, "cause_id", "risk"), names(result))
  expected <- health_cause_risk_scope %>% filter(risk %in% unique(result$risk)) %>% select(cause_id, risk)
  stopifnot(!anyDuplicated(result[keys]), dplyr::setequal(distinct(result, cause_id, risk), expected))
}
rm(result)



#6.2: Save and close -----------------------------------------------------------

#Save central excess-risk results by target type
saveRDS(excess_risk %>% filter(target_type == "city_fragment"), file.path(path$er, "er_city_frag.rds"))
saveRDS(excess_risk %>% filter(target_type == "noncity"), file.path(path$er, "er_noncity.rds"))
saveRDS(excess_risk %>% filter(target_type == "country"), file.path(path$er, "er_country.rds"))


#Save adaptation excess-risk results
saveRDS(excess_risk_airpoll_adapt, file.path(path$er, "er_air_adapt.rds"))
saveRDS(excess_risk_heat_adapt, file.path(path$er, "er_heat_adapt.rds"))


#Sample complete curves and minimum-risk exposures for the uncertainty analysis
set.seed(seed_choice)
er_draw_choices <- tibble(
  draw = seq_len(draws_choice),
  airpoll_curve = sample(airpoll_draw_names, draws_choice,
                         replace = draws_choice > length(airpoll_draw_names)),
  heat_curve = sample(heat_draw_names, draws_choice,
                      replace = draws_choice > length(heat_draw_names)),
  heat_tmrel = sample(heat_tmrel_names, draws_choice,
                      replace = draws_choice > length(heat_tmrel_names)),
  airpoll_tmrel_row = sample.int(nrow(airpoll_tmrel), draws_choice,
                                 replace = draws_choice > nrow(airpoll_tmrel)))
er_draw_inputs <- list(
  seed = seed_choice,
  input_sources = er_input_sources,
  draw_choices = er_draw_choices,
  airpoll_rr = airpoll_rr %>%
    select(cause_id, pm25_ugm3, all_of(unique(er_draw_choices$airpoll_curve))),
  heat_rr = heat_rr %>%
    select(cause_id, annual_temp_c, daily_temp_c,
           all_of(unique(er_draw_choices$heat_curve))),
  airpoll_tmrel = airpoll_tmrel,
  heat_tmrel = heat_tmrel_latest %>%
    select(ihme_loc_id, annual_temp_c, all_of(unique(er_draw_choices$heat_tmrel))),
  airpoll_rr_central = airpoll_rr_central,
  heat_rr_central = heat_rr_central,
  airpoll_tmrel_central = airpoll_tmrel_central,
  heat_parameters = annual_temp_category,
  target_map = target_map,
  population = population_target,
  heat_tail_method = heat_tail_method, heat_extrapolation_interval_c = heat_extrapolation_interval_c)
saveRDS(er_draw_inputs, file.path(path$er, "er_draw_inputs.rds"))


#Remove data that are no longer needed
clean_workspace()


#Display completion message
cat(green("\nComputing air pollution and heat-related excess risk complete."))
