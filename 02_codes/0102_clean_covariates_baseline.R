################################################################################
#NAME:         0102_clean_covariates_baseline.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get baseline population, income and access to healthcare, and
#              assign cities to archetypes
#RUNNING TIME: 40 min to 3 hours
################################################################################




################################################################################
#SECTION 1: MISCELLANEOUS
################################################################################

#Display starting message
cat(green("\n\nCleaning covariate data started."))


#Define folder for raw covariates and years with GDP data
cov_dir <- file.path(path$raw, "03_covariates")
gdp_years <- c(2015, 2020, 2024)




################################################################################
#SECTION 2: LOAD DATA AND ALIGN RASTERS
################################################################################

#2.1: Population by age group --------------------------------------------------

#Read in total population for each baseline year
pop <- terra::rast(sapply(years_baseline, population_raster_path))
names(pop) <- paste0("pop_", years_baseline)


#Add up population counts across the selected WorldPop age groups
get_age_group <- function(ages){
  lapply(years_baseline, function(yr){
    files <- paste0("global_t_", ages, "_", yr, "_CN_1km_R2025A_UA_v1.tif")
    sum(terra::rast(file.path(cov_dir, "demographics", files)), na.rm = TRUE)
  }) %>% terra::rast()
}


#Get the number of children under 5 and adults aged 65 and over
cat(green("\nGetting population by age group."))
pop_u5 <- get_age_group(c("00", "01"))
pop_o65 <- get_age_group(seq(65, 90, 5))
names(pop_u5) <- paste0("pop_u5_", years_baseline)
names(pop_o65) <- paste0("pop_o65_", years_baseline)
population <- c(pop, pop_u5, pop_o65)



#2.2: GDP and travel time to healthcare ----------------------------------------

#Read in population for the two GDP years outside the baseline period
pop_other <- terra::rast(sapply(c(2015, 2024), population_raster_path))
names(pop_other) <- c("pop_2015", "pop_2024")


#Align GDP in 2015, 2020 and 2024 to the WorldPop grid
cat(green("\nAligning GDP and travel time to the population grid."))
gdp <- terra::rast(file.path(cov_dir, "gdp/rast_gdpTot_1990_2024_30arcsec.tif"))
gdp <- lapply(gdp_years, function(yr){
  resample(gdp[[paste0("gdp_", yr)]], pop[["pop_2020"]], method = "bilinear")
}) %>% terra::rast()


#Weight travel time to healthcare by the population in each grid cell and year
hctt <- terra::rast(file.path(cov_dir, "healthcare_access/2020_motorized_travel_time_to_healthcare.geotiff"))
hctt <- resample(hctt, pop[["pop_2020"]], method = "bilinear")
hctt_pop <- lapply(years_baseline, function(yr) hctt * pop[[paste0("pop_", yr)]]) %>% terra::rast()
names(hctt_pop) <- paste0("hctt_x_pop_", years_baseline)
other_covariates <- c(gdp, pop_other, hctt_pop)




################################################################################
#SECTION 3: GET ANNUAL COVARIATES
################################################################################

#3.1: Aggregate grid cells to geographical units -------------------------------

#Match geographical files to the corresponding covariate files
maps <- c(ihme = "ihme_spatial_units", city = "cities", city_frag = "city_frag", noncity = "noncity")
history_files <- c(city_frag = "gdp_pc_city_frag_history.rds", noncity = "gdp_pc_noncities_history.rds")


#Loop across geographical units
for(agg in names(maps)){

  #Display progress
  unit <- switch(agg, ihme = "IHME locations", city = "cities",
                 city_frag = "city fragments", noncity = "non-city areas")
  cat(green(paste0("\nGetting covariates for ", unit, ".")))


  #Read in outlines and keep only the 2020 boundaries for whole cities
  areas <- terra::vect(file.path(path$geo, paste0(maps[[agg]], ".gpkg")))
  if(agg == "city") areas <- filter(areas, boundary_year == 2020)
  if(agg == "noncity") areas <- select(areas, boundary_year, everything())
  ids <- names(areas)
  areas_sf <- st_as_sf(areas)


  #Weight each grid cell by the share falling within the boundary
  totals <- bind_cols(as.data.frame(areas),
                      exact_extract(population, areas_sf, "sum", progress = FALSE),
                      exact_extract(other_covariates, areas_sf, "sum", progress = FALSE))


  #Get area in km2 and reshape to one row per area and year
  annual <- totals %>%
    mutate(area_km2 = terra::expanse(areas, unit = "km")) %>%
    pivot_longer(starts_with("sum."), names_to = c(".value", "year"),
                 names_pattern = "sum\\.(.*)_(\\d{4})", names_transform = list(year = as.numeric))



#3.2: Get GDP per capita, population density and average travel time -----------

  #Interpolate GDP per capita between 2015, 2020 and 2024
  annual <- annual %>%
    group_by(across(all_of(ids))) %>%
    mutate(gdp_pc = approx(year, gdp / pop, xout = year)$y) %>%
    ungroup()


  #Save GDP per capita for all boundary years to calculate lagged income in 0103
  if(agg %in% names(history_files)){
    annual %>%
      filter(year %in% gdp_years) %>%
      select(all_of(ids), year, value = gdp_pc) %>%
      arrange(across(all_of(ids)), year) %>%
      saveRDS(file.path(path$cov, history_files[[agg]]))
  }


  #Get population per km2 and population-weighted travel time to healthcare
  covariates <- annual %>%
    filter(year %in% years_baseline) %>%
    mutate(pop_dens = if_else(area_km2 > 0, pop / area_km2, NA_real_),
           hc_travel_time_popweight = hctt_x_pop / pop) %>%
    select(all_of(ids), year, pop, pop_u5, pop_o65, pop_dens, `gdp/capita` = gdp_pc, hc_travel_time_popweight) %>%
    pivot_longer(-c(all_of(ids), year), names_to = "variable", values_to = "value") %>%
    select(all_of(ids), variable, year, value) %>%
    arrange(across(all_of(ids)), variable, year)


  #Keep all boundaries for future downscaling and the 2020 boundaries for the baseline
  if(agg %in% names(history_files)){
    saveRDS(covariates, file.path(path$cov, paste0("cov_", agg, "_anchor.rds")))
    covariates <- filter(covariates, boundary_year == 2020)
  }
  saveRDS(covariates, file.path(path$cov, paste0("cov_", agg, ".rds")))
}




################################################################################
#SECTION 4: GROUP CITIES BY INCOME
################################################################################

#4.1: Get the share of the world population in each World Bank income group ----

#Read in baseline covariates and the World Bank income classification
get_city_archetypes <- function(
    cov_cities = readRDS(file.path(path$cov, "cov_city.rds")),
    cov_noncities = readRDS(file.path(path$cov, "cov_noncity.rds")),
    wb_inc_class = read_excel(file.path(path$raw, "01_geographies/WB_countries/WB_income_class.xlsx"),
                              sheet = "Country Analytical History", skip = 5, .name_repair = "unique_quiet")){

  #Get national population by adding up city and non-city populations
  country_pop <- bind_rows(cov_cities, cov_noncities) %>%
    filter(year == 2023, variable == "pop") %>%
    group_by(country_id) %>%
    summarise(pop = sum(value, na.rm = TRUE))


  #Get cumulative population shares starting with low-income countries
  income_groups <- wb_inc_class %>%
    select(country_id = 1, class = "2023") %>%
    left_join(country_pop, by = "country_id") %>%
    drop_na(pop, class) %>%
    group_by(class) %>%
    summarise(pop = sum(pop)) %>%
    arrange(factor(class, levels = c("L", "LM", "UM", "H"))) %>%
    mutate(cum_pop_share = cumsum(pop / sum(pop)))



#4.2: Assign cities to income groups -------------------------------------------

  #Rank cities by GDP per capita and get their cumulative share of the urban population
  cities <- cov_cities %>%
    filter(year == 2023, variable %in% c("gdp/capita", "pop")) %>%
    select(city_id, city_name, country_id, variable, value) %>%
    pivot_wider(names_from = variable, values_from = value) %>%
    rename(gdp_capita = `gdp/capita`) %>%
    arrange(gdp_capita, city_id) %>%
    mutate(cum_pop = cumsum(pop),
           cum_pop_share = cum_pop / sum(pop),
           pop_midpoint_share = (cum_pop - pop / 2) / sum(pop))


  #Use the population midpoint where a city falls across two income groups
  cities %>%
    mutate(group = findInterval(pop_midpoint_share, head(income_groups$cum_pop_share, -1)) + 1,
           income_class = c("Low income", "Lower middle income", "Upper middle income", "High income")[group],
           archetype = c("emerging", "transitioning", "maturing", "established_ageing")[group]) %>%
    select(-group)
}


#Save city archetypes for the uncertainty analysis and exhibits
saveRDS(get_city_archetypes(), file.path(path$cov, "city_archetypes.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nCleaning covariate data complete."))
