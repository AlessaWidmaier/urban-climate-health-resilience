################################################################################
#NAME:         0501_main_exhibits.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Prepare the manuscript estimates, summary tables, capital-city
#              workbook, maps and figures for both climate scenarios
#RUNNING TIME: 10-90 min for both scenarios, including annual population
#              weighting
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nProducing final outputs started."))


#Save the figures and summary tables in the exhibits folder
final_exhibits_dir <- "03_exhibits"
dir_create(final_exhibits_dir)




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Geographical data --------------------------------------------------------

#Read geographical data
cities <- terra::vect(file.path(path$geo, "cities.gpkg"))
ghsl_boundary_years <- read_csv(file.path(path$geo, "boundary_years.csv"))


#Read the shared baseline classification used by 0402
archetypes <- readRDS(file.path(path$cov, "city_archetypes.rds"))
world <- sf::st_read(file.path(path$raw,
  "01_geographies/WB_countries/world-administrative-boundaries.shp"), quiet = TRUE)



#2.2: Get the paired draws for both climate scenarios -------------------------

#Use the same draws for the tables, distributions and manuscript estimates
source(file.path(code_dir, "0402_uncertainty_functions.R"), local = TRUE)
comparison_scenarios <- c("ssp245", "ssp370")
results <- map(set_names(comparison_scenarios), function(climate){
  x <- readRDS(final_file("uncertainty_city_totals", climate))
  if(x$seed != seed_choice || nrow(x$draw_choices) != draws_choice ||
     !identical(archetypes %>% select(city_id, archetype), x$archetypes %>% select(city_id, archetype))){
    stop("Check the draws and city archetypes in 0402 for ", climate, ".")
  }
  x
})
if(!identical(results$ssp245$draw_choices, results$ssp370$draw_choices)){
  stop("The climate scenarios need matching draws.")
}


#Read healthcare costs and emissions once per scenario
savings <- map(set_names(comparison_scenarios), function(climate){
  readRDS(final_file("healthcare_savings_summary", climate)) %>%
    filter(scenario == "adapt_med", air_source_variant == main_source_variants[["air_pollution"]])
})


#Check the city boundaries when loading the point estimates
read_trajectory <- function(climate, file){
  x <- readRDS(final_file(file, climate))
  missing <- distinct(x, year, boundary_year) %>%
    anti_join(ghsl_boundary_years, by = c("year", "boundary_year"))
  if(nrow(missing)) stop("Check the boundary years in 0401 and 0403.")
  x
}




################################################################################
#SECTION 3: PREPARE HEALTH ESTIMATES
################################################################################

#Sum risks within each draw before comparing scenarios
health_draws <- imap(results, ~ get_main_health_draws(.x$totals, .y))
archetype_draws <- imap(results, ~ get_main_health_draws(.x$archetype_totals, .y,
                                                         group_vars = "archetype"))


#Use a single baseline for the tables and retain the paired draws for each pathway
health_summary <- map(comparison_scenarios, function(climate){
  bind_rows(summarise_main_health_draws(health_draws[[climate]]),
            summarise_main_health_draws(archetype_draws[[climate]], "archetype")) %>%
    filter(year != 2023 | climate == "ssp245")
}) %>% set_names(comparison_scenarios)


#Compare deaths in 2050 by country for the maps
map_estimates <- imap_dfr(results, function(x, climate){
  summarise_country_health_draws(x$country_totals, climate, main_source_variants,
                                 scenarios = c("no_adapt", "adapt_med"), years = 2050) %>%
    filter(measure == "deaths") %>%
    transmute(country_id, climate = climate, scenario,
              map_percent = if_else(scenario == "no_adapt", percent_baseline_median,
                                    percent_reduction_median))
})




################################################################################
#SECTION 4: PREPARE INTERVENTION ESTIMATES
################################################################################

#4.1: Get population-weighted exposure reductions in 2050 ---------------------

#Use the same annual planting allocation as 0202c
source(file.path(code_dir, "0202_heat_functions.R"), local = TRUE)


#Join tree and roof characteristics once for cooling and the capital-city table
cooling_cells <- readRDS(file.path(path$adapt, "heat", "cooling_cells.rds")) %>%
  select(cell_id, fragment_id, boundary_year, city_id, Longitude, Latitude,
         Landscan_pop, cell_area_m2, cell_coverage_fraction,
         area_new_tree_cover_max_m2,
         cooling_mcdonald_day_c_20, cooling_mcdonald_day_c_25, cooling_mcdonald_day_c_30) %>%
  left_join(
    readRDS(file.path(path$adapt, "heat", "roof_cooling_cells.rds")) %>%
      select(cell_id, fragment_id, boundary_year, roof_neighbourhood_albedo_increase_max),
    by = c("cell_id", "fragment_id", "boundary_year"), relationship = "one-to-one")


#Keep the planted area for each rollout in 2050
tree_area <- map(comparison_scenarios, function(climate){
  readRDS(file.path(dirname(path$heat), climate, "tree_area_city_year.rds")) %>%
    filter(year == 2050)
}) %>% set_names(comparison_scenarios)


#Get the mean reduction in PM2.5 and temperature at medium rollout
intervention_numbers <- local({
  intervention_year <- 2050
  intervention_scenario <- "adapt_med"


  #Check that McDonald cooling is constant across temperatures
  if(main_source_variants[["heat"]] != "mcdonald_roofs" ||
     anyNA(cooling_cells[c("cooling_mcdonald_day_c_20", "cooling_mcdonald_day_c_25",
                           "cooling_mcdonald_day_c_30", "roof_neighbourhood_albedo_increase_max")]) ||
     any(abs(cooling_cells$cooling_mcdonald_day_c_20 -
               cooling_cells$cooling_mcdonald_day_c_25) > 1e-10) ||
     any(abs(cooling_cells$cooling_mcdonald_day_c_20 -
               cooling_cells$cooling_mcdonald_day_c_30) > 1e-10)){
    stop("The manuscript annual-cooling calculation requires complete, temperature-independent McDonald inputs.")
  }


  #Apply the same rollout under both climate scenarios
  intervention_values <- numeric()
  for(climate in comparison_scenarios){


    #Compare equally weighted ensemble PM2.5 distributions at the same population
    air_folder <- file.path(dirname(path$air), climate)
    ambient <- readRDS(file.path(air_folder, "air_city_frag.rds")) %>%
      filter(year == intervention_year)
    ambient_without <- weighted.mean(ambient$pm25_bucket, ambient$population_exposed)
    ambient_population <- sum(ambient$population_exposed)
    rm(ambient)
    ambient <- readRDS(file.path(air_folder, "air_city_frag_adapt.rds")) %>%
      filter(year == intervention_year, adapt_scenario == intervention_scenario,
             source_variant == main_source_variants[["air_pollution"]])
    ambient_with <- weighted.mean(ambient$pm25_bucket, ambient$population_exposed)
    if(abs(sum(ambient$population_exposed) / ambient_population - 1) > 1e-7){
      stop("Adapted and unadapted PM2.5 distributions have different population coverage for ", climate, ".")
    }
    ambient_reduction <- 100 * (1 - ambient_with / ambient_without)
    rm(ambient)


    #Read the realised policy settings and replay the existing planting allocation
    heat_folder <- file.path(dirname(path$heat), climate)
    heat_manifest <- readRDS(file.path(heat_folder, "heat_scenarios.rds"))
    heat_case <- heat_manifest %>%
      filter(year == intervention_year, adapt_scenario == intervention_scenario,
             source_variant == main_source_variants[["heat"]])
    rollout_scenario <- heat_case %>%
      select(adapt_scale, heat_scale_factor, adapt_scenario)
    rollout_years <- heat_manifest %>%
      filter(year <= intervention_year, heat_policy_active > 0) %>%
      distinct(year) %>% arrange(year) %>% pull(year)
    if(nrow(heat_case) != 1 || !intervention_year %in% rollout_years){
      stop("Missing main heat-intervention settings for ", climate, " in ", intervention_year, ".")
    }
    allocation_ledger <- tibble(cell_id = character(), city_id = integer(),
                                adapt_scenario = character(), allocated_tree_m2 = numeric())
    city_peak_potential <- tibble(city_id = integer(), peak_tree_potential_m2 = numeric())

    for(yr in rollout_years){


      #Use the same annual population and dynamic boundaries as the heat model
      boundary <- ghsl_boundary_years$boundary_year[ghsl_boundary_years$year == yr]
      active_cells <- cooling_cells %>% filter(boundary_year == boundary)
      population <- terra::rast(population_raster_path(yr, climate))
      cell_points <- terra::vect(active_cells, geom = c("Longitude", "Latitude"),
                                 crs = "EPSG:4326", keepgeom = TRUE) %>%
        terra::project(terra::crs(population))
      annual_population <- terra::extract(population, cell_points, ID = FALSE)[[1]] *
        active_cells$cell_coverage_fraction
      annual_density <- annual_population / (active_cells$cell_area_m2 / 1e6)
      rollout <- calculate_heat_rollout(
        active_cells, annual_population, annual_density, rollout_scenario,
        allocation_ledger, city_peak_potential, yr, 1)
      allocation_ledger <- rollout$ledger
      city_peak_potential <- rollout$city_peak_potential

      if(yr == intervention_year){


        #Check that replayed planting matches the allocation in the saved model run
        saved_area <- tree_area[[climate]] %>% filter(adapt_scenario == intervention_scenario)
        replayed_area <- rollout$city$total_planted_tree_m2[
          match(saved_area$city_id, rollout$city$city_id)]
        if(anyNA(replayed_area) || any(abs(saved_area$total_planted_tree_m2 - replayed_area) > 1)){
          stop("Manuscript cooling does not match the saved tree allocation for ", climate, ".")
        }


        #Tree cooling affects the planted population share and roofs affect both groups
        tree_fraction <- rollout$cell$allocation_fraction[
          match(active_cells$cell_id, rollout$cell$cell_id)]
        tree_fraction <- replace_na(tree_fraction, 0)
        annual_population[!is.finite(annual_population) | annual_population < 0] <- 0
        daily_cooling <- heat_case$daytime_to_mean_factor *
          (active_cells$cooling_mcdonald_day_c_20 * tree_fraction +
             active_cells$roof_neighbourhood_albedo_increase_max *
               heat_case$roof_coefficient / 0.10 * heat_case$heat_scale_factor)
        mean_cooling <- weighted.mean(daily_cooling, annual_population)
      }
    }


    #Keep both climate scenarios in the shared manuscript table
    intervention_values <- c(
      intervention_values,
      setNames(c(ambient_reduction, mean_cooling),
               paste0(c("urban_ambient_pm25_reduction_pct_", "urban_daily_mean_cooling_c_"),
                      intervention_scenario, "_", climate, "_", intervention_year)))
  }
  if(any(!is.finite(intervention_values))){
    stop("Incomplete PM2.5 or daily-mean cooling estimates for the manuscript.")
  }
  data.frame(variable = names(intervention_values), value = unname(intervention_values))
})


#Retain only the cell characteristics needed for the capital-city table
map_boundary_year <- ghsl_boundary_years$boundary_year[ghsl_boundary_years$year == 2050]
capital_grid <- cooling_cells %>%
  filter(boundary_year == map_boundary_year) %>%
  select(city_id, cell_id, fragment_id, Longitude, Latitude, cell_area_m2,
         roof_neighbourhood_albedo_increase_max)
rm(cooling_cells)



#4.2: Split avoided deaths between interventions by archetype -----------------

#Compare the individual interventions with the combined package
intervention_benefits_breakdown <- local({
  benefit_year <- 2050
  benefit_scenario <- "adapt_med"
  intervention_cases <- c(cooking_med = "first", gbd_maps = "second",
                           gbd_maps_cooking_med = "combined",
                           mcdonald = "first", roofs = "second", mcdonald_roofs = "combined")


  #Use point estimates for the individual and combined interventions
  map_dfr(comparison_scenarios, function(climate){
    health <- read_trajectory(climate, "climate_health_trajectories") %>%
      filter(year == benefit_year, measure == "deaths", scenario == "no_adapt" |
               (scenario == benefit_scenario & source_variant %in% names(intervention_cases))) %>%
      transmute(city_id, risk, value,
                intervention_case = if_else(scenario == "no_adapt", "none",
                                             unname(intervention_cases[source_variant]))) %>%
      left_join(archetypes %>% select(city_id, archetype),
                by = "city_id", relationship = "many-to-one")


    #Require the same city-risk coverage for no policy, each policy alone and both
    coverage <- health %>% distinct(city_id, risk, intervention_case) %>% count(city_id, risk)
    if(anyNA(health) || any(coverage$n != 4)){
      stop("Incomplete standalone or combined intervention estimates by archetype for ", climate, ".")
    }


    #Sum deaths before calculating shares, so large and small cities are not weighted equally
    benefits <- health %>%
      group_by(archetype, risk, intervention_case) %>%
      summarise(deaths = sum(value), .groups = "drop") %>%
      pivot_wider(names_from = intervention_case, values_from = deaths) %>%
      mutate(combined_deaths_avoided = none - combined,
             first_standalone = none - first,
             second_standalone = none - second,
             interaction = combined_deaths_avoided - first_standalone - second_standalone)
    if(nrow(benefits) != 8 || anyNA(benefits) || any(benefits$combined_deaths_avoided <= 0)){
      stop("Missing or non-positive combined intervention benefits by archetype for ", climate, ".")
    }


    #Allocate half the interaction to each intervention
    benefits %>%
      pivot_longer(c(first_standalone, second_standalone), names_to = "policy",
                   values_to = "standalone", cols_vary = "slowest") %>%
      transmute(climate_scenario = climate, year = benefit_year, scenario = benefit_scenario,
                archetype, risk,
                intervention = case_when(
                  risk == "air_pollution" & policy == "first_standalone" ~ "clean_cooking",
                  risk == "air_pollution" ~ "traffic_control",
                  policy == "first_standalone" ~ "tree_planting",
                  TRUE ~ "cool_roofs"),
                share_pct = 100 * (standalone + interaction / 2) / combined_deaths_avoided)
  })
})


#Save the intervention shares quoted by archetype
write.csv(intervention_benefits_breakdown,
          file.path(final_exhibits_dir, "intervention_benefits_breakdown.csv"), row.names = FALSE)




################################################################################
#SECTION 5: GET MANUSCRIPT NUMBERS
################################################################################

#5.1: Compare urban and national PM2.5 exposure in 2023 -----------------------

#Compare population-weighted outdoor concentrations in the same mix of countries
ambient_by_country <- function(file){
  x <- as.data.frame(readRDS(file.path(path$air, file)))
  x <- x[x$year == 2023 & x$population_exposed > 0, ]
  rowsum(cbind(population = x$population_exposed,
               exposure = x$population_exposed * x$pm25_bucket), x$country_id)
}
city_air <- ambient_by_country("air_city_frag.rds")
noncity_air <- ambient_by_country("air_noncity.rds")
national_air <- rowsum(rbind(city_air, noncity_air), c(rownames(city_air), rownames(noncity_air)))
national_air <- national_air[rownames(city_air), , drop = FALSE]
city_pm25 <- sum(city_air[, "exposure"]) / sum(city_air[, "population"])
national_pm25 <- weighted.mean(national_air[, "exposure"] / national_air[, "population"],
                                city_air[, "population"])
air_numbers <- c(urban_ambient_pm25_ug_m3_2023 = city_pm25,
                 national_ambient_pm25_ug_m3_2023 = national_pm25,
                 urban_ambient_pm25_vs_national_pct_2023 = 100 * (city_pm25 / national_pm25 - 1))



#5.2: Get mortality rates for emerging and transitioning cities ---------------

#Match the 2023 population to the same cities as the combined burdens
city_population <- readRDS(file.path(path$cov, "cov_city_frag.rds")) %>%
  filter(year == 2023, variable == "pop") %>%
  left_join(archetypes %>% select(city_id, archetype), by = "city_id", relationship = "many-to-one") %>%
  group_by(archetype) %>%
  summarise(population = sum(value), .groups = "drop")


#Take the median after calculating deaths per 100,000 in each draw
archetype_rates <- archetype_draws[[scenario_choice]] %>%
  filter(archetype %in% c("emerging", "transitioning"), year == 2023,
         measure == "deaths", risk == "cumulative", scenario == "no_adapt") %>%
  left_join(city_population, by = "archetype") %>%
  group_by(archetype) %>%
  summarise(value = median(1e5 * value / population), .groups = "drop") %>%
  transmute(variable = paste0(archetype, "_climate_health_death_rate_per_100k_2023"), value)



#5.3: Get healthcare emissions and tree sequestration in 2050 -----------------

#Count planted area once per city and keep the two sources of carbon savings separate
carbon_numbers <- imap_dfr(savings, function(data, climate){
  healthcare <- data %>%
    filter(is.na(archetype), risk == "cumulative", year == 2050, metric == "health_co2_savings_t") %>%
    pull(median)
  trees <- read_trajectory(climate, "coimpact_trajectories") %>%
    filter(year == 2050, risk == "heat", scenario == "adapt_med",
           source_variant == main_source_variants[["heat"]])
  if(anyDuplicated(trees$city_id) || !nrow(trees) || length(healthcare) != 1){
    stop("Check the 2050 carbon savings for ", climate, ".")
  }
  tibble(variable = paste0(c("annual_avoided_healthcare_emissions_", "annual_additional_tree_sequestration_"),
                           "mtco2_adapt_med_", climate, "_2050"),
         value = c(healthcare, sum(trees$direct_co2_savings_t)) / 1e6)
})



#5.4: Compare annual deaths in 2050 across scenarios --------------------------

#Subtract the paired burdens before taking the median
mortality <- imap_dfr(health_draws, function(data, climate){
  data %>%
    filter(year == 2050, measure == "deaths", risk == "cumulative", scenario == "no_adapt") %>%
    transmute(draw, climate = climate, value)
}) %>%
  pivot_wider(names_from = climate, values_from = value)
if(nrow(mortality) != draws_choice || anyNA(mortality)) stop("Incomplete paired mortality estimates.")



#5.5: Compare additive and multiplicative attribution at IHME reporting locations

#Calculate the overlap by cause before summing across urban and non-urban populations
overlap_numbers <- map_dfr(c("baseline", comparison_scenarios), function(climate){
  baseline <- climate == "baseline"
  folder <- if(baseline) file.path(path$health, "baseline") else get_paths(climate)$health_future
  years <- if(baseline) max(years_baseline) else years_projection
  totals <- readRDS(file.path(folder, if(baseline) "health.rds" else "health_anchored.rds")) %>%
    select(ihme_loc_id, cause_id, measure, year, total = value)
  readRDS(file.path(folder, "health_by_risk.rds")) %>%
    filter(year %in% years) %>%
    pivot_wider(id_cols = c(ihme_loc_id, cause_id, measure, year), names_from = risk,
                values_from = value, values_fill = 0) %>%
    left_join(totals, by = c("ihme_loc_id", "cause_id", "measure", "year"), relationship = "one-to-one") %>%
    mutate(overlap = if_else(total > 0, air_pollution * heat / total, 0)) %>%
    group_by(year, measure) %>%
    summarise(value = 100 * sum(overlap) / sum(air_pollution + heat), .groups = "drop") %>%
    transmute(variable = paste("ihme_attribution_reduction_pct", measure, climate, year, sep = "_"), value)
})


#Save the figures cited in the main text
paper_numbers <- bind_rows(enframe(air_numbers, name = "variable"), archetype_rates,
                           intervention_numbers, carbon_numbers,
                           tibble(variable = "annual_deaths_difference_ssp370_minus_ssp245_2050",
                                  value = median(mortality$ssp370 - mortality$ssp245)),
                           overlap_numbers,
                           tibble(variable = paste0("ihme_attribution_reduction_pct_", c("min", "max")),
                                  value = range(overlap_numbers$value))) %>%
  as.data.frame()
if(any(!is.finite(paper_numbers$value))) stop("Missing manuscript estimates.")
write.csv(paper_numbers, file.path(final_exhibits_dir, "paper_numbers.csv"), row.names = FALSE)




################################################################################
#SECTION 6: PREPARE THE GLOBAL AND ARCHETYPE TABLES
################################################################################

#6.1: Format the estimates and uncertainty intervals --------------------------

#Use consistent archetype labels in the summary tables
label_archetype <- function(x){
  recode(as.character(x), emerging = "Emerging", transitioning = "Transitioning",
         maturing = "Maturing", established_ageing = "Established ageing")
}


#Show deaths in thousands, DALYs in millions and healthcare savings in USD billion
get_scenario_summary <- function(climate){
  health <- health_summary[[climate]] %>%
    transmute(risk, archetype, metric = measure, scenario, year,
              across(c(median, q025, q975), ~ .x / if_else(measure == "deaths", 1e3, 1e6)),
              percent_median)
  costs <- savings[[climate]] %>%
    filter(metric == "health_exp_savings_usd") %>%
    transmute(risk, archetype, metric = "savings", scenario, year,
              median = median / 1e9, q025 = q025 / 1e9, q975 = q975 / 1e9, percent_median = NA_real_)


  #Use the same precision for each estimate and its interval bounds
  bind_rows(health, costs) %>%
    mutate(across(c(median, q025, q975),
                  ~ sprintf(if_else(metric == "deaths", "%.0f", "%.2f"), .x))) %>%
    transmute(risk, archetype, metric, scenario,
              column = if_else(year == 2023, "baseline", paste(climate, year, sep = "_")),
              result = paste0(median,
                              if_else(year == 2023 | metric == "savings", "",
                                      sprintf(" (%+.1f%%)", percent_median)),
                              " [", q025, ", ", q975, "]"))
}



#6.2: Format the workbooks ----------------------------------------------------

#Use a common layout for the two tables
save_summary_table <- function(data, filename){
  output <- file.path(final_exhibits_dir, filename)
  if(!requireNamespace("openxlsx", quietly = TRUE)){
    return(writexl::write_xlsx(list("Summary table" = data), output))
  }


  #Size the worksheet for the estimate and interval in each cell
  sheet <- "Summary table"
  workbook <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(workbook, sheet, gridLines = FALSE)
  openxlsx::writeData(workbook, sheet, data)
  openxlsx::freezePane(workbook, sheet, firstRow = TRUE)
  widths <- c(22, if("City archetype" %in% names(data)) 23, 37, 23, 25, rep(36, 4))
  openxlsx::setColWidths(workbook, sheet, cols = seq_along(data), widths = widths)
  openxlsx::setRowHeights(workbook, sheet, rows = 1, heights = 27)
  openxlsx::setRowHeights(workbook, sheet, rows = 2:(nrow(data) + 1), heights = 21)


  #Shade alternate groups of five rows and use one header colour per scenario
  n <- ncol(data)
  header <- function(cols, colour){
    style <- openxlsx::createStyle(fgFill = colour, fontColour = "#FFFFFF", textDecoration = "bold",
                                   halign = "center", valign = "center")
    openxlsx::addStyle(workbook, sheet, style, rows = 1, cols = cols, gridExpand = TRUE)
  }
  header(1:(n - 4), "#243F54")
  header((n - 3):(n - 2), "#25616D")
  header((n - 1):n, "#764033")
  body <- openxlsx::createStyle(fontSize = 10, fontColour = "#183246", valign = "center")
  band <- openxlsx::createStyle(fgFill = "#EDF4F6")
  shaded_rows <- which((seq_len(nrow(data)) - 1) %/% 5 %% 2 == 1) + 1
  openxlsx::addStyle(workbook, sheet, body, rows = 2:(nrow(data) + 1), cols = 1:n, gridExpand = TRUE)
  openxlsx::addStyle(workbook, sheet, band, rows = shaded_rows, cols = 1:n, gridExpand = TRUE, stack = TRUE)
  openxlsx::saveWorkbook(workbook, output, overwrite = TRUE)
}


#Combine the two pathways, keeping one shared baseline on the rows without intervention
trajectory_label <- "Trajectory"
impact_label <- "Intervention impact"
summary_values <- map_dfr(comparison_scenarios, get_scenario_summary) %>%
  pivot_wider(names_from = column, values_from = result) %>%
  arrange(match(risk, c("air_pollution", "heat", "cumulative")),
          match(archetype, c("emerging", "transitioning", "maturing", "established_ageing")),
          match(metric, c("deaths", "dalys", "savings")),
          match(scenario, c("no_adapt", "adapt_med"))) %>%
  transmute(
    `Climate-Health Risk` = recode(risk, air_pollution = "Air Quality", heat = "Heat",
                                cumulative = "Cumulative"),
    `City archetype` = label_archetype(archetype),
    `Outcome metric` = recode(metric, deaths = "Deaths (thousands)", dalys = "DALYs (millions)",
                              savings = "Healthcare savings (in USD billion)"),
    `Estimate type` = recode(scenario, no_adapt = trajectory_label, adapt_med = impact_label),
    `2023 (baseline)` = baseline,
    `2030 (SSP2, RCP4.5)` = ssp245_2030,
    `2050 (SSP2, RCP4.5)` = ssp245_2050,
    `2030 (SSP3, RCP7.0)` = ssp370_2030, `2050 (SSP3, RCP7.0)` = ssp370_2050)


#Separate global totals from the four archetypes before exporting
summary_table <- summary_values %>%
  filter(is.na(`City archetype`)) %>%
  select(-`City archetype`)
summary_table_archetype <- summary_values %>%
  filter(!is.na(`City archetype`))
if(nrow(summary_table) != 15 || nrow(summary_table_archetype) != 60 ||
   anyNA(summary_values[, 6:9]) ||
   anyNA(summary_values$`2023 (baseline)`[summary_values$`Estimate type` == trajectory_label])){
  stop("Incomplete summary tables. Check the 0402 and 0403 results for both climate scenarios.")
}


#Save both final tables directly in the project exhibits folder
save_summary_table(summary_table, "summary_table.xlsx")
save_summary_table(summary_table_archetype, "summary_table_archetype.xlsx")




################################################################################
#SECTION 7: PLOT TRAJECTORIES AND INTERVENTION IMPACTS
################################################################################

#7.1: Prepare the distribution curves -----------------------------------------

#Keep the common baseline once and use the saved reductions within each draw
distribution_draws <- imap_dfr(health_draws, function(data, climate){
  data %>%
    filter(risk != "cumulative", year != 2023 | climate == "ssp245") %>%
    transmute(risk, measure, year, climate_scenario = if_else(year == 2023, "shared", climate), draw,
              outcome = if_else(scenario == "no_adapt", "trajectory", "avoided"),
              value = if_else(outcome == "trajectory", value, avoided) /
                if_else(measure == "deaths", 1e3, 1e6))
})
coverage <- distribution_draws %>% count(outcome, risk, measure, year, climate_scenario)
if(nrow(coverage) != 4 * (5 + 4) || any(coverage$n != draws_choice)){
  stop("Check the trajectory and main intervention draws for both climate scenarios in 0402.")
}


#Estimate densities and locate the median of the draws on each curve
distribution_curves <- distribution_draws %>%
  group_by(outcome, risk, measure, year, climate_scenario) %>%
  group_modify(function(data, key){
    bandwidth <- bw.nrd0(data$value)
    lower <- min(data$value) - 3 * bandwidth
    if(key$outcome == "trajectory") lower <- max(0, lower)
    curve <- density(data$value, bw = bandwidth, n = 512, from = lower,
                     to = max(data$value) + 3 * bandwidth)
    draw_median <- median(data$value)
    tibble(x = curve$x, density = curve$y, draw_median = draw_median,
           median_height = approx(curve$x, curve$y, xout = draw_median)$y)
  }) %>%
  ungroup() %>%
  mutate(series = factor(paste(year, climate_scenario),
                         levels = c("2023 shared", "2030 ssp245", "2030 ssp370",
                                    "2050 ssp245", "2050 ssp370"),
                         labels = c("2023 baseline", "2030 SSP2-4.5", "2030 SSP3-7.0",
                                    "2050 SSP2-4.5", "2050 SSP3-7.0")))



#7.2: Set the labels and format for the distribution and robustness charts ----

#Distinguish years by colour and climate scenarios by line type
series_labels <- levels(distribution_curves$series)
year_colours <- setNames(c("#426B9A", "#2A9D8F", "#2A9D8F", "#D97932", "#D97932"), series_labels)
scenario_lines <- setNames(c("solid", "42", "dotted", "42", "dotted"), series_labels)
risk_labels <- c(air_pollution = "air pollution", heat = "heat")
intervention_labels <- c(air_pollution = "air pollution control", heat = "heat adaptation")
measure_labels <- c(deaths = "Deaths", dalys = "DALYs")
measure_units <- c(deaths = "thousands", dalys = "millions")
climate_labels <- c(ssp245 = "SSP2-4.5", ssp370 = "SSP3-7.0")
chart_specs <- expand_grid(risk_name = names(risk_labels), measure_name = names(measure_labels))


#Keep the grid, axis labels and legend consistent across panels
chart_theme <- function(size){
  theme_minimal(base_size = size) +
    theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = "#334455"),
          legend.position = "bottom")
}



#7.3: Plot the distributions --------------------------------------------------

#Plot the baseline only for trajectories and use the same future series in both figures
plot_distribution <- function(risk_name, measure_name, outcome_name){
  description <- if(outcome_name == "avoided") paste("avoided through", intervention_labels[[risk_name]]) else
    paste("attributable to", risk_labels[[risk_name]])
  axis_label <- paste0(measure_labels[[measure_name]], " ", description, " (", measure_units[[measure_name]], ")")
  distribution_plot <- distribution_curves %>%
    filter(risk == risk_name, measure == measure_name, outcome == outcome_name) %>%
    ggplot(aes(x, density, group = series)) +
    geom_area(aes(fill = series), stat = "identity", position = "identity",
              alpha = 0.08, colour = NA, show.legend = FALSE) +
    geom_segment(data = ~ distinct(.x, series, draw_median, median_height),
                 aes(x = draw_median, xend = draw_median, y = 0, yend = median_height,
                     colour = series), linetype = "dotted", linewidth = 0.7,
                 lineend = "round", show.legend = FALSE) +
    geom_line(aes(colour = series, linetype = series), linewidth = 1, lineend = "round") +
    scale_fill_manual(values = year_colours) +
    scale_colour_manual(values = year_colours, name = NULL) +
    scale_linetype_manual(values = scenario_lines, name = NULL) +
    scale_x_continuous(labels = scales::label_comma(), n.breaks = 8,
                       expand = expansion(mult = 0.015)) +
    scale_y_continuous(labels = scales::label_number(), n.breaks = 5,
                       expand = expansion(mult = c(0, 0.06))) +
    labs(x = axis_label, y = "Probability density") +
    chart_theme(12) +
    theme(panel.grid.major.x = element_blank(),
          axis.title.x = element_text(margin = margin(t = 9)),
          axis.title.y = element_text(margin = margin(r = 8)),
          legend.key.width = grid::unit(1.5, "cm"),
          legend.text = element_text(size = 10.5), plot.margin = margin(12, 18, 5, 10))
  filename <- paste(risk_name, measure_name, outcome_name, "distributions.png", sep = "_")
  ggsave(file.path(final_exhibits_dir, filename), distribution_plot, width = 11, height = 5,
         dpi = 300, bg = "white")
}


#Save one trajectory and one intervention figure per outcome
crossing(chart_specs, outcome_name = c("trajectory", "avoided")) %>%
  pwalk(plot_distribution)




################################################################################
#SECTION 8: PLOT RESULTS ACROSS INTERVENTION SPECIFICATIONS
################################################################################

#Rank each measure separately within each scenario, year and ambition level
robust_labels <- c(deaths = "Deaths avoided (thousands)", dalys = "DALYs avoided (millions)")
robustness_data <- map_dfr(results, "summary") %>%
  filter(measure %in% names(robust_labels), outcome == "avoided", intervention == "combined",
         year %in% c(2030, 2050), climate_scenario %in% comparison_scenarios) %>%
  mutate(across(c(q025, q25, median, q75, q975), ~ .x / if_else(measure == "deaths", 1e3, 1e6)),
         main = source_variant == main_source_variants[risk],
         level = as.integer(factor(ambition)) + if_else(climate_scenario == "ssp370", 0.225, -0.225),
         row_height = if_else(main, 1.8, 1)) %>%
  group_by(risk, measure, climate_scenario, ambition, year) %>%
  arrange(desc(median), .by_group = TRUE) %>%
  mutate(y = level + 0.42 * (0.5 - (cumsum(row_height) - row_height / 2) / sum(row_height))) %>%
  ungroup()


#Place SSP3-7.0 above SSP2-4.5 in each ambition group
robust_colours <- c(ssp370 = "#BD4357", ssp245 = "#3169A1")
ambition_levels <- sort(unique(robustness_data$ambition))


#Use the same horizontal scale for both years within each risk and measure
plot_robustness <- function(risk_name, measure_name){
  risk_data <- robustness_data %>% filter(risk == risk_name, measure == measure_name)
  x_max <- max(risk_data$q975)
  box_padding <- 0.009 * x_max
  for(year_value in c(2030, 2050)){
    panel_data <- risk_data %>% filter(year == year_value)
    robust_plot <- ggplot(panel_data, aes(y = y, colour = climate_scenario)) +
      geom_hline(yintercept = c(1.5, 2.5), colour = "#CCD3DA", linewidth = 0.45) +
      geom_rect(data = filter(panel_data, main), inherit.aes = FALSE,
                aes(xmin = q025 - box_padding, xmax = q975 + box_padding,
                    ymin = y - 0.03, ymax = y + 0.03, linetype = "Main specification"),
                fill = NA, colour = "#425266", linewidth = 0.35) +
      geom_segment(aes(x = q025, xend = q975, yend = y), linewidth = 0.4) +
      geom_segment(aes(x = q25, xend = q75, yend = y), linewidth = 1.05) +
      geom_point(aes(x = median), size = 1.7, stroke = 0.25) +
      scale_colour_manual(values = robust_colours, breaks = names(robust_colours),
                          labels = unname(climate_labels[names(robust_colours)]),
                          name = NULL, guide = guide_legend(order = 1)) +
      scale_linetype_manual(values = c("Main specification" = "solid"),
                            name = NULL, guide = guide_legend(order = 2)) +
      scale_x_continuous(limits = c(0, x_max), labels = scales::label_comma(),
                         n.breaks = 7, expand = expansion(mult = c(0.01, 0.03))) +
      scale_y_continuous(breaks = seq_along(ambition_levels), labels = scales::percent(ambition_levels),
                         limits = c(0.5, 3.5), expand = expansion(mult = 0)) +
      labs(x = robust_labels[[measure_name]], y = "Share of maximum adaptation potential implemented") +
      chart_theme(13) +
      theme(panel.grid.major.y = element_blank(),
            panel.grid.major.x = element_line(colour = "#E1E5E9", linewidth = 0.35),
            axis.title.x = element_text(margin = margin(t = 8)),
            axis.title.y = element_text(margin = margin(r = 9)),
            axis.text.y = element_text(face = "bold"),
            legend.key.width = grid::unit(1.1, "cm"), plot.margin = margin(8, 16, 5, 9))


    #Save compact landscape panels for the four-panel figures
    filename <- paste(risk_name, measure_name, "avoided", year_value, "robust.png", sep = "_")
    ggsave(file.path(final_exhibits_dir, filename), robust_plot,
           width = 10.5, height = 6.3, dpi = 300, bg = "white")
  }
}


#Plot both years for each measure and risk
pwalk(chart_specs, plot_robustness)




################################################################################
#SECTION 9: MAP MORTALITY CHANGES AND INTERVENTION IMPACTS IN 2050
################################################################################

#Retain the full world layer and use the same national groupings as 0101
map_countries <- world %>%
  transmute(country_id = case_when(
    ISO_3_terri %in% c("HKG", "MAC") ~ "CHN",
    ISO_3_terri %in% c("GLP", "GUF", "MTQ", "MYT", "REU") ~ "FRA",
    TRUE ~ ISO_3_terri)) %>%
  sf::st_transform("+proj=robin") %>%
  sf::st_simplify(dTolerance = 2500, preserveTopology = TRUE)


#Place one black dot inside each 2050 city boundary in all four panels
map_city_points <- cities[cities$boundary_year == map_boundary_year, ] %>%
  terra::centroids(inside = TRUE) %>%
  sf::st_as_sf() %>%
  sf::st_transform("+proj=robin")


#Use the same two scales for both climates and limit only the displayed colours
map_labels <- c(no_adapt = "Excess deaths without intervention", adapt_med = "Intervention impact")
map_suffix <- c(no_adapt = "noadapt", adapt_med = "adapt")
map_scale <- function(title, colours, upper){
  breaks <- seq(0, upper, length.out = 4)
  scale_fill_gradientn(
    colours = colours, limits = c(0, upper), oob = scales::squish, na.value = "#DADADA",
    breaks = breaks, labels = c("\u22640%", paste0(breaks[2:3], "%"), paste0(upper, "%+")),
    name = title, guide = guide_colourbar(barwidth = 34, barheight = 0.8, nbin = 401))
}
map_scales <- list(
  no_adapt = map_scale("Median change in deaths from 2023 to 2050",
                       c("white", "#FDC9B4", "#FC8069", "#DE352C", "#970B1C"), 150),
  adapt_med = map_scale("Median reduction in 2050 deaths relative to no intervention",
                        c("white", "#BDE7C4", "#70C88A", "#299756", "#005D32"), 15))


#Export a standalone PNG for each climate scenario and intervention pathway
for(climate_name in comparison_scenarios){
  for(scenario_name in names(map_labels)){
    panel_estimates <- map_estimates %>%
      filter(climate == climate_name, scenario == scenario_name) %>%
      select(country_id, map_percent)
    panel_countries <- map_countries %>%
      left_join(panel_estimates, by = "country_id", relationship = "many-to-one")

    deaths_map <- ggplot() +
      geom_sf(data = panel_countries, aes(fill = map_percent), colour = "grey55", linewidth = 0.1) +
      geom_sf(data = map_city_points, colour = "black", shape = 16, size = 0.26, stroke = 0) +
      map_scales[[scenario_name]] +
      coord_sf(datum = NA, expand = FALSE) +
      labs(title = paste(climate_labels[[climate_name]], map_labels[[scenario_name]], sep = "  |  ")) +
      theme_void(base_size = 12) +
      theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5, margin = margin(b = 6)),
            legend.position = "bottom", legend.title.position = "top",
            legend.title = element_text(size = 11, hjust = 0.5, margin = margin(b = 5)),
            legend.text = element_text(size = 10),
            legend.box.spacing = grid::unit(4, "pt"), plot.margin = margin(10, 12, 6, 12))

    filename <- paste("combined_deaths_map", map_suffix[[scenario_name]], climate_name, sep = "_")
    ggsave(file.path(final_exhibits_dir, paste0(filename, ".png")), deaths_map,
           width = 10, height = 5.8, dpi = 300, bg = "white")
  }
}




################################################################################
#SECTION 10: PLOT NATIONAL DEATH RATES AGAINST INCOME IN 2023
################################################################################

#Use IHME rates and national GDP/capita in constant 2021 PPP dollars
national_rates <- read_csv(file.path(path$raw,
  "02_health/baseline/vulnerability/IHME_GBD_2023_rate_by_risk_national.csv")) %>%
  filter(year == 2023, population_group_id == 1, measure_id == 1,
         sex_id == 3, age_id == 22, cause_id == 294, metric_id == 3,
         rei_id %in% c(86, 87, 337)) %>%
  transmute(location_id, country = location_name,
            country_id = countrycode::countrycode(location_name, "country.name", "iso3c"),
            risk = recode(as.character(rei_id), `86` = "ambient_air_pollution",
                          `87` = "household_air_pollution", `337` = "heat"), deaths_per_100k = val)


#Match death rates to GDP per capita
national_gdp <- read_csv(file.path(path$raw,
  "03_covariates/gdp/tabulated_adm0_gdp_perCapita.csv")) %>%
  transmute(country_id = iso3, gdp_capita = `2023`)
national_scatter_data <- national_rates %>%
  left_join(national_gdp, by = "country_id", relationship = "many-to-one") %>%
  mutate(exclusion = case_when(
    is.na(country_id) ~ "Unmatched country code",
    !is.finite(gdp_capita) | gdp_capita <= 0 ~ "Missing, nonfinite or nonpositive GDP/capita",
    !is.finite(deaths_per_100k) | deaths_per_100k < 0 ~ "Missing, nonfinite or negative death rate",
    TRUE ~ NA_character_))
if(anyDuplicated(national_scatter_data[c("location_id", "risk")]) ||
   !setequal(national_scatter_data$risk, c("ambient_air_pollution", "household_air_pollution", "heat"))){
  stop("Check the national IHME download: expected one 2023 death rate per country and risk.")
}


#Use the same logarithmic income axis and retain zero death rates in all panels
scatter_risk_labels <- c(ambient_air_pollution = "Ambient PM2.5 pollution",
                         household_air_pollution = "Household air pollution", heat = "Heat")
scatter_filenames <- c(ambient_air_pollution = "air_pollution_ambient_gdp_scatterplot.png",
                       household_air_pollution = "air_pollution_indoor_gdp_scatterplot.png",
                       heat = "heat_gdp_scatterplot.png")
scatter_gdp_limits <- range(national_scatter_data$gdp_capita[is.na(national_scatter_data$exclusion)])
for(risk_name in names(scatter_risk_labels)){
  plot_data <- national_scatter_data %>% filter(risk == risk_name, is.na(exclusion))
  if(nrow(plot_data) == 0) stop("No valid national scatterplot data for ", risk_name, ".")


  #Fit an unweighted descriptive LOESS curve to log10 income, with a 95% confidence band
  scatter_trend <- loess(deaths_per_100k ~ log10(gdp_capita), data = plot_data, span = 0.9)
  scatter_r2 <- 1 - sum(residuals(scatter_trend)^2) /
    sum((plot_data$deaths_per_100k - mean(plot_data$deaths_per_100k))^2)


  #Show the fitted curve and the share of variation explained
  national_scatterplot <- ggplot(plot_data, aes(x = gdp_capita, y = deaths_per_100k)) +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.9, se = TRUE, level = 0.95,
                n = 200, colour = "#163D59", fill = "#B7CFDE", alpha = 0.3, linewidth = 0.9) +
    geom_point(size = 1.6, alpha = 0.55, shape = 16, colour = "#2166AC") +
    annotate("text", x = Inf, y = Inf, label = sprintf("italic(R)^2 == %.2f", scatter_r2),
             parse = TRUE, hjust = 1.15, vjust = 1.5, size = 3.5,
             family = "Arial", colour = "#163D59") +
    scale_x_log10(limits = scatter_gdp_limits, breaks = c(1000, 3000, 10000, 30000, 100000),
                  labels = scales::label_comma(), expand = expansion(mult = c(0.03, 0.03))) +
    scale_y_continuous(labels = scales::label_comma(), breaks = scales::breaks_pretty(n = 5),
                       expand = expansion(mult = c(0, 0.05))) +
    coord_cartesian(ylim = c(0, NA)) +
    labs(title = NULL, subtitle = NULL, caption = NULL,
         x = "GDP per capita (constant 2021 PPP international $; log scale)",
         y = paste0(scatter_risk_labels[[risk_name]], " deaths\nper 100,000 people")) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          axis.line = element_line(colour = "grey35", linewidth = 0.35),
          axis.ticks = element_line(colour = "grey35", linewidth = 0.3),
          axis.text = element_text(colour = "grey20", size = 10),
          axis.title.x = element_text(margin = margin(t = 9)),
          axis.title.y = element_text(margin = margin(r = 9)), plot.margin = margin(8, 12, 8, 8))
  ggsave(file.path(final_exhibits_dir, scatter_filenames[[risk_name]]),
         national_scatterplot, width = 7, height = 5, dpi = 600, bg = "white")
}




################################################################################
#SECTION 11: PREPARE THE CAPITAL-CITY TABLE
################################################################################

#11.1: Match World Bank capitals to baseline GHSL cities ----------------------

#Freeze the reviewed capitalCity entries for reproducibility (api.worldbank.org/v2/country, December 2026)
wb_capitals <- c(
  AFG = "Kabul", AGO = "Luanda", ALB = "Tirane", ARE = "Abu Dhabi", ARG = "Buenos Aires",
  ARM = "Yerevan", AUT = "Vienna", AZE = "Baku", BEL = "Brussels", BEN = "Porto-Novo",
  BFA = "Ouagadougou", BGD = "Dhaka", BGR = "Sofia", BHR = "Manama", BHS = "Nassau",
  BIH = "Sarajevo", BLR = "Minsk", BOL = "La Paz", BRA = "Brasilia", BRB = "Bridgetown",
  BRN = "Bandar Seri Begawan", BTN = "Thimphu", BWA = "Gaborone", CAF = "Bangui", CAN = "Ottawa",
  CHE = "Bern", CHL = "Santiago", CHN = "Beijing", CIV = "Yamoussoukro", CMR = "Yaounde",
  COD = "Kinshasa", COG = "Brazzaville", COL = "Bogota", COM = "Moroni", CRI = "San Jose",
  CUB = "Havana", CYP = "Nicosia", CZE = "Prague", DEU = "Berlin", DJI = "Djibouti",
  DNK = "Copenhagen", DOM = "Santo Domingo", DZA = "Algiers", ECU = "Quito", EGY = "Cairo",
  ERI = "Asmara", ESP = "Madrid", EST = "Tallinn", ETH = "Addis Ababa", FIN = "Helsinki",
  FJI = "Suva", FRA = "Paris", GAB = "Libreville", GBR = "London", GEO = "Tbilisi",
  GHA = "Accra", GIN = "Conakry", GNB = "Bissau", GNQ = "Malabo", GRC = "Athens",
  GTM = "Guatemala City", GUY = "Georgetown", HND = "Tegucigalpa", HRV = "Zagreb",
  HTI = "Port-au-Prince", HUN = "Budapest", IDN = "Jakarta", IND = "New Delhi", IRL = "Dublin",
  IRN = "Tehran", IRQ = "Baghdad", ISL = "Reykjavik", ITA = "Rome", JAM = "Kingston",
  JOR = "Amman", JPN = "Tokyo", KAZ = "Astana", KEN = "Nairobi", KGZ = "Bishkek",
  KHM = "Phnom Penh", KOR = "Seoul", KWT = "Kuwait City", LAO = "Vientiane", LBN = "Beirut",
  LBR = "Monrovia", LBY = "Tripoli", LKA = "Colombo", LSO = "Maseru", LTU = "Vilnius",
  LUX = "Luxembourg", LVA = "Riga", MAR = "Rabat", MCO = "Monaco", MDA = "Chisinau",
  MDG = "Antananarivo", MDV = "Male", MEX = "Mexico City", MKD = "Skopje", MLI = "Bamako",
  MLT = "Valletta", MMR = "Naypyidaw", MNE = "Podgorica", MNG = "Ulaanbaatar", MOZ = "Maputo",
  MRT = "Nouakchott", MUS = "Port Louis", MWI = "Lilongwe", MYS = "Kuala Lumpur",
  NAM = "Windhoek", NER = "Niamey", NGA = "Abuja", NIC = "Managua", NLD = "Amsterdam",
  NOR = "Oslo", NPL = "Kathmandu", NZL = "Wellington", OMN = "Muscat", PAK = "Islamabad",
  PAN = "Panama City", PER = "Lima", PHL = "Manila", PNG = "Port Moresby", POL = "Warsaw",
  PRI = "San Juan", PRK = "Pyongyang", PRT = "Lisbon", PRY = "Asuncion", QAT = "Doha",
  ROU = "Bucharest", RUS = "Moscow", RWA = "Kigali", SAU = "Riyadh", SDN = "Khartoum",
  SEN = "Dakar", SGP = "Singapore", SLB = "Honiara", SLE = "Freetown", SLV = "San Salvador",
  SOM = "Mogadishu", SRB = "Belgrade", SSD = "Juba", STP = "Sao Tome", SUR = "Paramaribo",
  SVK = "Bratislava", SVN = "Ljubljana", SWE = "Stockholm", SYR = "Damascus", TCD = "N'Djamena",
  TGO = "Lome", THA = "Bangkok", TJK = "Dushanbe", TKM = "Ashgabat", TLS = "Dili",
  TTO = "Port-of-Spain", TUN = "Tunis", TUR = "Ankara", TZA = "Dodoma", UGA = "Kampala",
  UKR = "Kiev", URY = "Montevideo", USA = "Washington D.C.", UZB = "Tashkent", VEN = "Caracas",
  VNM = "Hanoi", YEM = "Sana'a", ZAF = "Pretoria", ZMB = "Lusaka", ZWE = "Harare")


#Use Gitega for 2023 and retain the three capitals without World Bank designations
capital_list <- c(wb_capitals, BDI = "Gitega", ISR = "Jerusalem", PSE = "Ramallah", TWN = "Taipei")


#Exclude Sao Tome from this table only: its extremely low baseline heat risk inflates the SSP3-7.0 increase
capital_list <- capital_list[names(capital_list) != "STP"]


#Use Natural Earth for locations only, allowing for differences in names and spelling
capital_points <- sf::st_read(file.path(path$raw,
  "01_geographies/NaturalEarth_populated_places/ne_10m_populated_places.shp"), quiet = TRUE) %>%
  mutate(country_id = recode(ADM0_A3, PSX = "PSE"),
         wb_name = recode(NAMEASCII, Tirana = "Tirane", Kobenhavn = "Copenhagen",
                          Guatemala = "Guatemala City", Ndjamena = "N'Djamena",
                          `Washington, D.C.` = "Washington D.C.", Sanaa = "Sana'a")) %>%
  filter(wb_name == capital_list[country_id]) %>%
  transmute(country_id, capital_ascii = NAMEASCII,
            capital_name = case_when(country_id == "DNK" ~ "Copenhagen",
                                     country_id == "KAZ" ~ "Astana", TRUE ~ str_squish(NAME)))
baseline_cities <- sf::st_as_sf(cities) %>%
  filter(boundary_year == ghsl_boundary_years$boundary_year[ghsl_boundary_years$year == 2023]) %>%
  sf::st_make_valid()
capital_points <- sf::st_transform(capital_points, sf::st_crs(baseline_cities))


#Use point-in-polygon matches within the same country; do not force nearest-city matches
capital_intersections <- sf::st_intersects(capital_points, baseline_cities)
capital_matches <- sf::st_drop_geometry(capital_points)
capital_matches$city_id <- vapply(seq_along(capital_intersections), function(i){
  rows <- capital_intersections[[i]]
  rows <- rows[baseline_cities$country_id[rows] == capital_matches$country_id[i]]
  if(length(rows) == 1) baseline_cities$city_id[rows] else NA_integer_
}, integer(1))


#Resolve unique same-country name matches when the Natural Earth point falls outside GHSL
normalise_city_name <- function(x){
  str_remove_all(tolower(stringi::stri_trans_general(x, "Latin-ASCII")), "[^a-z0-9]")
}
capital_name_matches <- sf::st_drop_geometry(baseline_cities) %>%
  transmute(country_id, name_key = normalise_city_name(city_name), city_id_name = city_id) %>%
  add_count(country_id, name_key) %>% filter(n == 1) %>% select(-n)
capital_matches <- capital_matches %>%
  mutate(name_key = normalise_city_name(recode(capital_ascii,
    Bern = "Berne (Bern)", Naypyidaw = "Nay Pyi Taw"))) %>%
  left_join(capital_name_matches, by = c("country_id", "name_key"), relationship = "many-to-one") %>%
#Use the San Juan urban centre for Puerto Rico
  mutate(use_name = is.na(city_id) | country_id == "PRI",
         city_id = if_else(use_name, city_id_name, city_id),
         match_method = if_else(use_name, "Unique same-country name", "Point within GHSL boundary")) %>%
  left_join(sf::st_drop_geometry(baseline_cities) %>% select(city_id, city_name),
            by = "city_id", relationship = "many-to-one")


#Use the largest modelled city in 2023 for the four capitals without a GHSL match
unmatched_capitals <- c(AUS = "Canberra", BLZ = "Belmopan", CPV = "Praia", GMB = "Banjul")
baseline_population <- readRDS(file.path(path$cov, "cov_city.rds")) %>%
  filter(year == 2023, variable == "pop")
capital_substitutes <- baseline_population %>%
  filter(country_id %in% names(unmatched_capitals)) %>%
  group_by(country_id) %>% slice_max(value, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(city_id, country_id, city = paste0(city_name, "*"), modelled_city = city_name,
            match_method = paste("Largest 2023 city in place of", unmatched_capitals[country_id]))


#Group capitals by continent, including Central America and the Caribbean in North America
country_continents <- sf::st_drop_geometry(world) %>%
  transmute(country_id = ISO_3_terri,
            continent = case_when(Region_of_t == "South America" ~ "South America",
                                  Continent_o == "Americas" ~ "North America",
                                  TRUE ~ Continent_o)) %>%
  distinct(country_id, .keep_all = TRUE)
capital_cities <- capital_matches %>%
  transmute(city_id, country_id, city = capital_name, modelled_city = city_name, match_method) %>%
  bind_rows(capital_substitutes) %>%
  left_join(country_continents, by = "country_id")



#11.2: Calculate annual deaths and deaths avoided per 100,000 -------------------

#Use a common 2023 population and each pathway's own 2050 population
baseline_population <- baseline_population %>%
  filter(city_id %in% capital_cities$city_id) %>%
  transmute(city_id, population_2023 = value)


#Sum projected population across the fragments in each capital
capital_population <- map_dfr(comparison_scenarios, function(climate){
  readRDS(file.path(get_paths(climate)$cov_future, "cov_city_frag_future.rds")) %>%
    filter(city_id %in% capital_cities$city_id, year == 2050, variable == "pop") %>%
    group_by(city_id) %>%
    summarise(climate_scenario = climate, population_2050 = sum(value), .groups = "drop")
}) %>%
  left_join(baseline_population, by = "city_id", relationship = "many-to-one")


#Use the median of paired differences for each intervention package and ambition level
capital_health <- imap_dfr(results, function(data, climate){
  data$city_summary %>%
    filter(city_id %in% capital_cities$city_id, measure == "deaths", risk %in% c("air_pollution", "heat"),
           (year == 2023 & climate == "ssp245" & climate_scenario == "shared" & scenario == "no_adapt") |
             (year == 2050 & climate_scenario == climate &
                scenario %in% c("no_adapt", "adapt_low", "adapt_med", "adapt_high"))) %>%
    transmute(city_id, climate_scenario, risk, year,
              metric = if_else(scenario == "no_adapt", as.character(year),
                               str_replace(scenario, "adapt_", "avoided_")),
              deaths = if_else(scenario == "no_adapt", value_median, -change_intervention_median))
})
capital_rates <- bind_rows(
  capital_health %>% filter(year == 2050),
  capital_health %>% filter(year == 2023) %>% select(-climate_scenario) %>%
    crossing(climate_scenario = comparison_scenarios)) %>%
  left_join(capital_population, by = c("city_id", "climate_scenario"), relationship = "many-to-one") %>%
  mutate(rate = deaths * 100000 / if_else(year == 2023, population_2023, population_2050)) %>%
  pivot_wider(id_cols = c(city_id, climate_scenario), names_from = c(risk, metric),
              values_from = rate, names_glue = "{risk}_{metric}_per_100k")



#11.3: Calculate the scale of interventions in 2050 ----------------------------

#Recover eligible roof coverage from the albedo changes in 0202b, excluding roofs already at target
roof_albedo <- readRDS(file.path(path$adapt, "heat", "roof_albedo_baseline.rds")) %>%
  filter(boundary_year == map_boundary_year) %>%
  select(fragment_id, roof_albedo_increase_max)
capital_cells <- capital_grid %>%
  filter(city_id %in% capital_cities$city_id) %>%
  left_join(roof_albedo, by = "fragment_id", relationship = "many-to-one") %>%
  mutate(roof_share = if_else(roof_albedo_increase_max > 0,
                              roof_neighbourhood_albedo_increase_max / roof_albedo_increase_max, 0))


#Area-weight the GAINS reduction in traffic-attributable PM2.5 over the same city cells
transport <- terra::rast(file.path(path$adapt, "airpoll", "transport_mtfr_reduction.tif"))[["y2050"]]
capital_cells$transport_share <- terra::extract(transport,
  as.matrix(capital_cells[, c("Longitude", "Latitude")]), method = "bilinear")[, 1]
capital_potential <- capital_cells %>%
  group_by(city_id) %>%
  summarise(eligible_roof_ha = sum(cell_area_m2 * roof_share) / 10000,
            traffic_share = weighted.mean(transport_share, cell_area_m2), .groups = "drop")


#Use cumulative planted canopy, equivalent roof area upgraded to target albedo and people switching fuels
traffic <- readRDS(file.path(path$adapt, "airpoll", "transport_scenarios.rds")) %>%
  select(adapt_scale, airpoll_scale_factor)
cooking <- readRDS(file.path(path$adapt, "airpoll", "cooking_reduction_factors.rds")) %>%
  filter(year == 2050, adapt_effect == "med") %>%
  select(country_id, adapt_scale, implementation_population_share)
capital_scale <- map_dfr(comparison_scenarios, function(climate){
  tree_area[[climate]] %>%
    filter(city_id %in% capital_cities$city_id) %>%
    transmute(city_id, climate_scenario = climate, adapt_scale, heat_scale_factor,
              trees_ha = total_planted_tree_m2 / 10000)
}) %>%
  left_join(capital_cities %>% select(city_id, country_id), by = "city_id") %>%
  left_join(capital_population, by = c("city_id", "climate_scenario")) %>%
  left_join(capital_potential, by = "city_id") %>%
  left_join(traffic, by = "adapt_scale") %>%
  left_join(cooking, by = c("country_id", "adapt_scale"), relationship = "many-to-one") %>%
  mutate(cooking_people = population_2050 * implementation_population_share,
         traffic_reduction = traffic_share * airpoll_scale_factor,
         equivalent_roof_ha = eligible_roof_ha * heat_scale_factor) %>%
  pivot_wider(id_cols = c(city_id, climate_scenario), names_from = adapt_scale,
              values_from = c(cooking_people, traffic_reduction, trees_ha, equivalent_roof_ha))


#Keep one numeric row per capital and pathway. No cooking prevalence is available for Taiwan.
capital_table <- capital_population %>%
  left_join(capital_cities, by = "city_id", relationship = "many-to-one") %>%
  left_join(capital_rates, by = c("city_id", "climate_scenario"), relationship = "one-to-one") %>%
  left_join(capital_scale, by = c("city_id", "climate_scenario"), relationship = "one-to-one") %>%
  arrange(continent, normalise_city_name(city), country_id, climate_scenario) %>%
  select(continent, city, iso3 = country_id, climate_scenario, city_id, modelled_city, match_method,
         population_2023, population_2050,
         air_pollution_2023_per_100k, air_pollution_2050_per_100k,
         air_pollution_avoided_low_per_100k, air_pollution_avoided_med_per_100k, air_pollution_avoided_high_per_100k,
         heat_2023_per_100k, heat_2050_per_100k,
         heat_avoided_low_per_100k, heat_avoided_med_per_100k, heat_avoided_high_per_100k,
         cooking_people_low, cooking_people_med, cooking_people_high,
         traffic_reduction_low, traffic_reduction_med, traffic_reduction_high,
         trees_ha_low, trees_ha_med, trees_ha_high,
         equivalent_roof_ha_low, equivalent_roof_ha_med, equivalent_roof_ha_high)
expected_countries <- c(names(capital_list), names(unmatched_capitals))
if(nrow(capital_table) != 2 * length(expected_countries) ||
   anyDuplicated(capital_table[c("iso3", "climate_scenario")]) ||
   !setequal(capital_table$iso3, expected_countries) ||
   anyNA(select(capital_table, -starts_with("cooking_people"))) ||
   anyNA(filter(capital_table, iso3 != "TWN")) ||
   any(capital_table$population_2023 <= 0 | capital_table$population_2050 <= 0)){
  stop("Check the capital matches, populations and intervention estimates for both pathways.")
}


#Save one row per capital and scenario before rounding or formatting
writexl::write_xlsx(capital_table, file.path(path$final, "capital_city_estimates.xlsx"), format_headers = FALSE)



#11.4: Prepare the two scenario rows for each city ----------------------------

#Lead with 50% implementation and show the 25% and 100% endpoints in parentheses
capital_number <- function(x, digits = 1){
  x[!is.na(x) & abs(x) < 1e-9] <- 0
  rounded <- sprintf("%.*f", digits, x)
  if_else(x > 0 & round(x, digits) == 0, if(digits == 0) "<1" else "<0.1", rounded)
}
capital_range <- function(low, med, high){
  paste0(capital_number(med), " (", capital_number(low), "-", capital_number(high), ")")
}


#Keep both pathways on separate rows and use medium ambition for intervention scale
capital_rows <- capital_table %>%
  transmute(continent, City = city, ISO3 = iso3,
            Scenario = recode(climate_scenario, ssp245 = "SSP2-4.5", ssp370 = "SSP3-7.0"),
            `Air pollution 2023` = capital_number(air_pollution_2023_per_100k),
            `Air pollution 2050` = capital_number(air_pollution_2050_per_100k),
            `Air pollution avoided in 2050` = capital_range(
              air_pollution_avoided_low_per_100k, air_pollution_avoided_med_per_100k, air_pollution_avoided_high_per_100k),
            `Air pollution intervention scale` = paste0(
              "C: ", if_else(is.na(cooking_people_med), "n/a", capital_number(cooking_people_med / 1000, 0)),
              ", T: ", capital_number(traffic_reduction_med * 100), "%"),
            `Heat 2023` = capital_number(heat_2023_per_100k),
            `Heat 2050` = capital_number(heat_2050_per_100k),
            `Heat avoided in 2050` = capital_range(
              heat_avoided_low_per_100k, heat_avoided_med_per_100k, heat_avoided_high_per_100k),
            `Heat intervention scale` = paste0(
              "T: ", capital_number(trees_ha_med, 0), ", R: ", capital_number(equivalent_roof_ha_med, 0)),
            air_pollution_2023_per_100k, air_pollution_2050_per_100k, air_pollution_avoided_med_per_100k,
            heat_2023_per_100k, heat_2050_per_100k, heat_avoided_med_per_100k)


#Insert continent headings and show the city, ISO3 and shared baseline only once
capital_display <- capital_rows %>%
  group_by(continent) %>%
  group_map(~ bind_rows(tibble(City = toupper(.y$continent)), .x)) %>%
  bind_rows()
city_rows <- which(capital_display$Scenario == "SSP2-4.5") + 1
shared_columns <- c(1, 2, 4, 8)
capital_display[which(capital_display$Scenario == "SSP3-7.0"), shared_columns] <- NA_character_



#11.5: Format the capital-city exhibit ----------------------------------------

#Keep the six unrounded numeric helpers in columns L to Q for conditional formatting
capital_book <- openxlsx::createWorkbook()
sheet <- "underlying_data"
openxlsx::addWorksheet(capital_book, sheet, gridLines = FALSE)
openxlsx::writeData(capital_book, sheet, capital_display)
openxlsx::setColWidths(capital_book, sheet, cols = 1:11,
                       widths = c(24, 8, 14, 13, 13, 22, 28, 12, 12, 22, 28))
openxlsx::setColWidths(capital_book, sheet, cols = 12:17, hidden = TRUE)
openxlsx::freezePane(capital_book, sheet, firstRow = TRUE)
openxlsx::setRowHeights(capital_book, sheet, rows = 1, heights = 34)
openxlsx::addStyle(capital_book, sheet, openxlsx::createStyle(wrapText = TRUE, valign = "center"),
                   rows = 1:(nrow(capital_display) + 1), cols = 1:11, gridExpand = TRUE)
for(i in city_rows){
  for(j in shared_columns) openxlsx::mergeCells(capital_book, sheet, cols = j, rows = i:(i + 1))
}


#Retain the full estimates for checking the displayed ranges
openxlsx::addWorksheet(capital_book, "numeric_data")
openxlsx::writeData(capital_book, "numeric_data", capital_table)


#Use common mortality bands across years and scenarios. Top bands start near the pooled 95th percentiles.
mortality_colours <- c("#FFFFFF", "#FEE9E5", "#FBCFC6", "#F6AA9F", "#E97D74", "#AE2E36")
avoided_colours <- c("#FFFFFF", "#E2F4E9", "#BDE6D0", "#8FD4B0", "#54B88A", "#14714D")
openxlsx::addWorksheet(capital_book, "colour_key", gridLines = FALSE)
openxlsx::setColWidths(capital_book, "colour_key", cols = 1:7, widths = c(34, rep(14, 6)))
openxlsx::writeData(capital_book, "colour_key", "Annual deaths per 100,000 people. Deaths avoided reflect 50% implementation.")


#Add the key and apply the same thresholds to the displayed rates
add_capital_bands <- function(columns, helpers, limits, colours, key_row, label){
  bands <- c(paste0("<", limits[1]), paste0(limits[1:4], "-", limits[2:5] - 0.1), paste0(limits[5], "+"))
  openxlsx::writeData(capital_book, "colour_key", t(c(label, bands)), startRow = key_row, colNames = FALSE)
  for(k in seq_along(colours)){
    font <- if(k == length(colours)) "#FFFFFF" else "#151515"
    key_style <- openxlsx::createStyle(fgFill = colours[k], fontColour = font, halign = "center")
    openxlsx::addStyle(capital_book, "colour_key", key_style, rows = key_row, cols = k + 1)
  }


  #Compare at the displayed precision so identical printed rates receive the same colour
  for(j in seq_along(columns)){
    value <- paste0("$", helpers[j], "2")
    rate <- paste0("ROUND(", value, ",1)")
    for(k in seq_along(colours)){
      lower <- if(k > 1) paste0(",", rate, ">=", limits[k - 1]) else ""
      upper <- if(k <= length(limits)) paste0(",", rate, "<", limits[k]) else ""
      rule <- paste0("AND(ISNUMBER(", value, ")", lower, upper, ")")
      style <- openxlsx::createStyle(bgFill = colours[k],
                                     fontColour = if(k == length(colours)) "#FFFFFF" else "#151515")
      openxlsx::conditionalFormatting(capital_book, sheet, cols = columns[j],
                                      rows = 2:(nrow(capital_display) + 1), rule = rule, style = style)
    }
  }
}
add_capital_bands(4:5, c("L", "M"), c(30, 50, 75, 100, 145), mortality_colours, 3, "Air pollution deaths")
add_capital_bands(6, "N", c(0.5, 1, 2, 4, 7), avoided_colours, 4, "Air pollution deaths avoided")
add_capital_bands(8:9, c("O", "P"), c(1, 3, 7, 15, 45), mortality_colours, 5, "Heat deaths")
add_capital_bands(10, "Q", c(0.1, 0.3, 0.6, 1.5, 3.3), avoided_colours, 6, "Heat deaths avoided")


#Save the formatted table and colour key with the other exhibits
openxlsx::saveWorkbook(capital_book, file.path(final_exhibits_dir, "summary_table_capitals.xlsx"), overwrite = TRUE)




################################################################################
#SECTION 12: CLOSE
################################################################################

#Remove data
clean_workspace()


#Display completion message
cat(green("\nProducing final outputs complete."))
