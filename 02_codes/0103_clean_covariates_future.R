################################################################################
#NAME:         0103_clean_covariates_future.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Project population, age structure and income for city fragments
#              and non-city areas, and calculate lagged income
#RUNNING TIME: 15-90 min per scenario
################################################################################




################################################################################
#SECTION 1: MISCELLANEOUS
################################################################################

#Display starting message
cat(green("\n\nCleaning future covariate data started."))




################################################################################
#SECTION 2: LOAD DATA AND GET NATIONAL PROJECTIONS
################################################################################

#2.1: Geographical data --------------------------------------------------------

#Read in city fragments and non-city areas
city_frag <- terra::vect(file.path(path$geo, "city_frag.gpkg"))
noncities <- terra::vect(file.path(path$geo, "noncity.gpkg")) %>%
  tidyterra::select(boundary_year, everything())


#Match each analysis year to the corresponding GHSL boundaries
boundaries <- read_csv(file.path(path$geo, "boundary_years.csv"), show_col_types = FALSE)
future_boundaries <- boundaries %>% filter(year %in% years_future)
income_boundaries <- boundaries %>% filter(year %in% years_airpoll)
stopifnot(setequal(future_boundaries$year, years_future), !anyDuplicated(future_boundaries$year))



#2.2: GDP per capita -----------------------------------------------------------

#Get countries and years covered by the analysis
target_country_ids <- sort(unique(c(city_frag$country_id, noncities$country_id)))
gdp_dir <- file.path(path$raw, "03_covariates/gdp")
gdp_years <- seq.int(2024, max(years_future, years_airpoll))


#Read in national GDP per capita to fill gaps in the Kummu maps and estimate 2014 income
gdp_history_national <- read_csv(file.path(gdp_dir, "tabulated_adm0_gdp_perCapita.csv"), show_col_types = FALSE) %>%
  transmute(country_id = iso3, growth_2014 = `2014` / `2015`,
            national_2015 = `2015`, national_2020 = `2020`, national_2024 = `2024`)


#Read in OECD projections for the chosen SSP and match country names to ISO codes
gdp_projection <- read_csv(file.path(gdp_dir, "iamc_data-cbc97a76-176d-48d2-831a-8c3749f72df4.csv"),
                           show_col_types = FALSE) %>%
  filter(model == "OECD ENV-Growth 2025", scenario == socioeconomic_pathway,
         variable == "GDP|PPP [per capita]", unit == "USD_2017/yr") %>%
  mutate(country_id = countrycode::countrycode(
    region, "country.name", "iso3c", warn = FALSE,
    custom_match = c("Congo" = "COG", "Democratic Republic of the Congo" = "COD",
                     "North Korea" = "PRK", "South Korea" = "KOR", "Taiwan" = "TWN"))) %>%
  filter(country_id %in% target_country_ids) %>%
  select(country_id, all_of(as.character(seq(2025, 2050, 5)))) %>%
  pivot_longer(-country_id, names_to = "year", values_to = "gdp_pc_ppp") %>%
  mutate(year = as.numeric(year), gdp_pc_ppp = as.numeric(gdp_pc_ppp)) %>%
  distinct(country_id, year, .keep_all = TRUE)
stopifnot(all(is.finite(gdp_projection$gdp_pc_ppp) & gdp_projection$gdp_pc_ppp > 0))


#Use French GDP growth for Monaco
if("MCO" %in% target_country_ids && !"MCO" %in% gdp_projection$country_id){
  monaco <- gdp_projection %>% filter(country_id == "FRA") %>% mutate(country_id = "MCO")
  gdp_projection <- bind_rows(gdp_projection, monaco)
}


#Interpolate annual GDP per capita and use growth from 2025 to 2030 to estimate 2024
gdp_projection <- gdp_projection %>%
  group_by(country_id) %>%
  complete(year = gdp_years) %>%
  mutate(growth = (gdp_pc_ppp[year == 2030] / gdp_pc_ppp[year == 2025])^(1/5),
         gdp_pc_ppp = if_else(year == 2024, gdp_pc_ppp[year == 2025] / growth,
                              approx(year, gdp_pc_ppp, xout = year)$y),
         gdp_pc_growth = gdp_pc_ppp / gdp_pc_ppp[year == 2024]) %>%
  ungroup() %>%
  select(-growth)


#Hold GDP per capita constant in the four countries without OECD projections
missing_countries <- setdiff(target_country_ids, gdp_projection$country_id)
stopifnot(all(missing_countries %in% c("AFG", "PSE", "SYR", "VEN")))
constant_gdp <- expand_grid(country_id = missing_countries, year = gdp_years, gdp_pc_growth = 1)
gdp_projection <- bind_rows(gdp_projection, constant_gdp)



#2.3: Population by age group --------------------------------------------------

#Keep the national shares of children under 5 and adults aged 65 and over at 2023 levels
age_shares <- readRDS(file.path(path$cov, "cov_ihme.rds")) %>%
  filter(year == max(years_baseline), variable %in% c("pop", "pop_u5", "pop_o65")) %>%
  group_by(country_id, variable) %>%
  summarise(value = sum(value), .groups = "drop") %>%
  pivot_wider(names_from = variable, values_from = value) %>%
  filter(is.finite(pop), pop > 0, pop_u5 >= 0, pop_o65 >= 0, pop_u5 + pop_o65 <= pop) %>%
  transmute(country_id, share_u5 = pop_u5 / pop, share_o65 = pop_o65 / pop)
stopifnot(all(target_country_ids %in% age_shares$country_id))




################################################################################
#SECTION 3: GET COVARIATES FOR CITY FRAGMENTS AND NON-CITY AREAS
################################################################################

#3.1: Get GDP per capita in 2024 -----------------------------------------------

#Align GDP and travel time to healthcare to the 2024 WorldPop grid
cat(green("\nAligning GDP and travel time to the population grid."))
pop_2024 <- terra::rast(population_raster_path(2024))
gdp <- terra::rast(file.path(gdp_dir, "rast_gdpTot_1990_2024_30arcsec.tif"))
gdp <- resample(gdp[["gdp_2024"]], pop_2024, method = "bilinear")
hctt <- terra::rast(file.path(path$raw, "03_covariates/healthcare_access",
                              "2020_motorized_travel_time_to_healthcare.geotiff"))
hctt <- resample(hctt, pop_2024, method = "bilinear")


#Get 2024 population and GDP on each set of boundaries, including 2020 for lagged income
cat(green("\nGetting 2024 population and GDP for all boundary years."))
areas <- bind_rows(city_frag = st_as_sf(city_frag), noncities = st_as_sf(noncities), .id = "type")
totals <- st_drop_geometry(areas) %>%
  mutate(pop_2024 = exact_extract(pop_2024, areas, "sum", progress = FALSE),
         gdp_2024 = exact_extract(gdp, areas, "sum", progress = FALSE))


#Get non-city GDP per capita by IHME location and country
noncity_gdp <- totals %>%
  filter(type == "noncities", is.finite(pop_2024), pop_2024 > 0, is.finite(gdp_2024))
regional_gdp <- noncity_gdp %>%
  group_by(boundary_year, country_id, ihme_loc_id) %>%
  summarise(regional = sum(gdp_2024) / sum(pop_2024), .groups = "drop")
national_gdp <- noncity_gdp %>%
  group_by(boundary_year, country_id) %>%
  summarise(national = sum(gdp_2024) / sum(pop_2024), .groups = "drop")


#Fill gaps with non-city income in the same region, then country, then the OECD estimate
income <- totals %>%
  left_join(regional_gdp, by = c("boundary_year", "country_id", "ihme_loc_id")) %>%
  left_join(national_gdp, by = c("boundary_year", "country_id")) %>%
  left_join(gdp_projection %>% filter(year == 2024) %>% select(country_id, gdp_pc_ppp),
            by = "country_id", relationship = "many-to-one") %>%
  mutate(local = if_else(pop_2024 > 0, gdp_2024 / pop_2024, NA_real_),
         gdp_pc_2024 = case_when(is.finite(local) ~ local,
                                 is.finite(regional) ~ regional,
                                 is.finite(national) ~ national,
                                 TRUE ~ gdp_pc_ppp)) %>%
  select(-gdp_2024, -regional, -national, -gdp_pc_ppp, -local)



#3.2: Project covariates on the boundaries for each year -----------------------

#Get population and population-weighted travel time on the corresponding GHSL boundaries
annual <- lapply(years_future, function(yr){
  cat(green(paste0("\nGetting population and travel time for ", yr, ".")))
  pop_map <- terra::rast(population_raster_path(yr))
  boundary <- future_boundaries$boundary_year[future_boundaries$year == yr]
  keep <- areas$boundary_year == boundary
  outlines <- areas[keep, ]


  #Reuse the 2024 counts and get population density and average travel time
  income[keep, ] %>%
    mutate(year = yr, boundary_year = boundary,
           pop = if(yr == 2024) pop_2024 else exact_extract(pop_map, outlines, "sum", progress = FALSE),
           area_km2 = terra::expanse(terra::vect(outlines), unit = "km"),
           pop_dens = if_else(area_km2 > 0, pop / area_km2, NA_real_),
           travel_time = exact_extract(hctt * pop_map, outlines, "sum", progress = FALSE),
           hc_travel_time_popweight = if_else(pop > 0, travel_time / pop, NA_real_))
}) %>% bind_rows()


#Apply national age shares and GDP growth to local population and income
annual <- annual %>%
  left_join(age_shares, by = "country_id") %>%
  left_join(gdp_projection, by = c("country_id", "year")) %>%
  mutate(pop_u5 = pop * share_u5, pop_o65 = pop * share_o65,
         `gdp/capita` = gdp_pc_2024 * gdp_pc_growth)




################################################################################
#SECTION 4: GET LAGGED INCOME AND SAVE DATA
################################################################################

#4.1: Save covariates for health downscaling -----------------------------------

#Loop across city fragments and non-city areas
ids <- list(city_frag = names(city_frag), noncities = names(noncities))
for(agg in names(ids)){
  group_vars <- ids[[agg]]


  #Save the six annual covariates for each area
  output <- if(agg == "city_frag") "cov_city_frag_future.rds" else "cov_noncity_future.rds"
  annual %>%
    filter(type == agg) %>%
    select(all_of(group_vars), year, pop, pop_u5, pop_o65, pop_dens, `gdp/capita`, hc_travel_time_popweight) %>%
    pivot_longer(-c(all_of(group_vars), year), names_to = "variable", values_to = "value") %>%
    select(all_of(group_vars), variable, year, value) %>%
    arrange(across(all_of(group_vars)), variable, year) %>%
    saveRDS(file.path(path$cov_future, output))



#4.2: Get lagged income for household air pollution ----------------------------

  #Read in GDP per capita from 0102 for each boundary year
  history <- readRDS(file.path(path$cov, paste0("gdp_pc_", agg, "_history.rds"))) %>%
    pivot_wider(names_from = year, values_from = value, names_prefix = "gdp_pc_")


  #Fill gaps in local income with national values and estimate 2014 income from 2015
  income_years <- income %>%
    filter(type == agg) %>%
    select(all_of(group_vars), gdp_pc_2024) %>%
    left_join(history, by = group_vars, suffix = c("", "_history"), relationship = "one-to-one") %>%
    left_join(gdp_history_national, by = "country_id") %>%
    mutate(across(c(gdp_pc_2015, gdp_pc_2020, gdp_pc_2024, gdp_pc_2024_history),
                  ~ if_else(is.finite(.x) & .x > 0, .x, NA_real_)),
           gdp_pc_2015 = coalesce(gdp_pc_2015, national_2015),
           gdp_pc_2020 = coalesce(gdp_pc_2020, national_2020),
           gdp_pc_2024 = coalesce(gdp_pc_2024, national_2024),
           gdp_pc_2024_history = coalesce(gdp_pc_2024_history, gdp_pc_2024),
           gdp_pc_2015 = coalesce(gdp_pc_2015, gdp_pc_2020, gdp_pc_2024),
           gdp_pc_2020 = coalesce(gdp_pc_2020, gdp_pc_2015),
           gdp_pc_2014 = gdp_pc_2015 * if_else(is.finite(growth_2014) & growth_2014 > 0, growth_2014, 1))


  #Interpolate historical income and apply SSP growth from 2024 onwards
  income_years <- income_years %>%
    inner_join(income_boundaries, by = "boundary_year", relationship = "many-to-many") %>%
    crossing(lag = 0:9) %>%
    mutate(income_year = year - lag, weight = 10 - lag) %>%
    left_join(gdp_projection, by = c("country_id", "income_year" = "year")) %>%
    mutate(gdp_pc = case_when(
      income_year == 2014 ~ gdp_pc_2014,
      income_year <= 2020 ~ gdp_pc_2015 + (gdp_pc_2020 - gdp_pc_2015) * (income_year - 2015) / 5,
      income_year < 2024 ~ gdp_pc_2020 + (gdp_pc_2024_history - gdp_pc_2020) * (income_year - 2020) / 4,
      TRUE ~ gdp_pc_2024 * gdp_pc_growth))


  #Weight income from 1 for the earliest year to 10 for the current year
  income_years %>%
    group_by(across(all_of(group_vars)), year) %>%
    summarise(ldi = weighted.mean(gdp_pc, weight), .groups = "drop") %>%
    saveRDS(file.path(path$cov_future, paste0("ldi_", agg, ".rds")))
}


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nCleaning future covariate data complete."))
