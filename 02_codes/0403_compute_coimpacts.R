################################################################################
#NAME:         0403_compute_coimpacts.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Estimate healthcare costs, healthcare emissions and carbon
#              sequestration from additional tree cover
#RUNNING TIME: 3-25 min per scenario with 500 paired draws
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nComputing healthcare and emission co-impacts started."))


#Set reference year for national health, spending and emissions data
reference_year <- 2023




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Geographical data --------------------------------------------------------

#Read geographical data
ghsl_boundary_years <- read_csv(file.path(path$geo, "boundary_years.csv"))
ihme_to_wb <- terra::vect(file.path(path$geo, "countries.gpkg")) %>%
  as.data.frame()



#2.2: Health data --------------------------------------------------------------

#Read health data
health_bl_dalys_nat <- read.csv(file.path(path$raw, "02_health/baseline/IHME_GBD_2023_DALYs_national.csv"))
health_future_city <- readRDS(final_file("climate_health_trajectories"))



#2.3: GDP and spending data ----------------------------------------------------

#Read GDP and healthcare-spending data
spending_dir <- file.path(path$raw, "08_coimpacts/healthcare_spending")
wb_gdp <- read_csv(file.path(spending_dir, "wb_gdp_current_usd.csv"), skip = 3)
health_gdp_share <- read_csv(file.path(spending_dir, "wb_health_exp_pct_gdp.csv"), skip = 3)



#2.4: Emissions data -----------------------------------------------------------

#Read emissions data
owid_co2 <- readxl::read_excel(file.path(path$raw, "08_coimpacts/emissions/owid-co2-data.xlsx"))
health_co2_share <- read_csv(file.path(path$raw, "08_coimpacts/emissions/co2_share_healthcare.csv"))
trees_co2 <- read_excel(file.path(path$raw, "05_heat/heat_interventions_net_sequestration.xlsx"))


#Get the interventions and the area planted with trees
airpoll_adapt_scenarios <- readRDS(file.path(path$air, "air_scenarios.rds"))
heat_tree_area_city_year <- readRDS(file.path(path$heat, "tree_area_city_year.rds"))
heat_roof_only_variants <- readRDS(file.path(path$heat, "heat_scenarios.rds")) %>%
  filter(tree_variant == "none") %>%
  pull(source_variant) %>%
  unique()




################################################################################
#SECTION 3: CLEAN AND TIDY
################################################################################

#3.1: Health data --------------------------------------------------------------

#Get all-cause DALYs for both sexes and all ages
health_bl_dalys_nat <- health_bl_dalys_nat %>%
  filter(year == reference_year, measure_id == 2, cause_id == 294,
         sex_id == 3, age_id == 22, metric_id == 1) %>%
  select(ihme_loc_id = location_id, daly_year = year, dalys = val) %>%
  left_join(ihme_to_wb, by = "ihme_loc_id") %>%
  group_by(country_id, daly_year) %>%
  summarise(dalys = sum(dalys, na.rm = TRUE), .groups = "drop")


#Aggregate city DALYs
health_future_city <- health_future_city %>%
  filter(measure == "dalys") %>%
  group_by(boundary_year, city_id, city_name, country_id,
           risk, scenario, source_variant, year) %>%
  summarise(dalys = sum(value, na.rm = TRUE), .groups = "drop") %>%
  arrange(city_id, risk, desc(scenario), source_variant, year)



#3.2: GDP and spending data ----------------------------------------------------

#Keep the latest available year for each country
latest_value <- function(x){
  x %>%
    janitor::clean_names() %>%
    select(country_name, country_code, starts_with("x")) %>%
    pivot_longer(starts_with("x"), names_to = "year", values_to = "value") %>%
    mutate(year = as.numeric(sub("^x", "", year))) %>%
    filter(year <= reference_year, !is.na(value)) %>%
    group_by(country_name, country_code) %>%
    slice_max(year, n = 1, with_ties = FALSE) %>%
    ungroup()
}


#Apply the health expenditure share to GDP in current US dollars
health_gdp <- latest_value(health_gdp_share) %>%
  rename(health_exp_year = year, share = value) %>%
  left_join(latest_value(wb_gdp), by = c("country_name", "country_code")) %>%
  transmute(country_code, gdp_year = year, health_exp_year, health_exp_usd = share / 100 * value) %>%
  filter(!is.na(health_exp_usd))



#3.3: Emissions data -----------------------------------------------------------

#Clean national emissions data
owid_co2 <- owid_co2 %>%
  janitor::clean_names() %>%
  select(country, year, iso_code, co2) %>%
  filter(year <= reference_year, !is.na(iso_code), !is.na(co2)) %>%
  group_by(iso_code) %>%
  slice_max(year, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  rename(country_code = iso_code, co2_year = year) %>%
  select(country_code, co2_year, co2)


#Clean healthcare-emissions shares
health_co2_share <- health_co2_share %>%
  select(c(country_code = 1, health_co2_share = 4))


#Calculate healthcare emissions
health_co2 <- owid_co2 %>%
  left_join(health_co2_share, by = c("country_code")) %>%
  mutate(health_co2_share = ifelse(is.na(health_co2_share), median(health_co2_share, na.rm = TRUE), health_co2_share),
         health_co2_t = health_co2_share / 100 * co2 * 10^6) %>%
  select(c(country_code, co2_year, health_co2_t))


#Bring healthcare expenditure and emissions together
health_exp_co2 <- health_gdp %>%
  inner_join(health_co2, by = join_by("country_code"))




################################################################################
#SECTION 4: COMPUTE HEALTHCARE EXPENDITURE AND EMISSION IMPACTS
################################################################################

#4.1: Get healthcare expenditure and emissions per DALY ------------------------

#Calculate expenditure and emissions per DALY
health_bl_dalys_nat <- health_bl_dalys_nat %>%
  left_join(health_exp_co2, by = c("country_id" = "country_code")) %>%
  mutate(usd_per_daly = health_exp_usd / dalys, co2_per_daly = health_co2_t / dalys) %>%
  select(-dalys)



#4.2: Get healthcare expenditure and emissions trajectories at city level ------

#Calculate city-level expenditure and emissions trajectories
health_exp_co2_future_city <- health_future_city %>%
  left_join(health_bl_dalys_nat, by = c("country_id")) %>%
  mutate(health_exp_usd = dalys * usd_per_daly,
         health_co2_t = dalys * co2_per_daly) %>%
  dplyr::select(c(boundary_year, city_id:dalys, daly_year, gdp_year,
                  health_exp_year, co2_year, health_exp_usd, health_co2_t))



#4.3: Estimate healthcare savings from paired DALY draws -----------------------

#Value the paired differences in DALYs using national rates
get_healthcare_savings_draws <- function(cases, rates, draw_ids, city_geography = NULL){
  cases <- Filter(function(x) x$measure == "dalys", cases)
  lapply(Filter(function(x) x$adapt_scenario != "no_adapt", cases), function(case){
    reference <- Filter(function(x) x$adapt_scenario == "no_adapt" &&
      x$risk == case$risk && x$year == case$year &&
      x$climate_scenario == case$climate_scenario, cases)
    if(length(reference) != 1L){
      stop("Expected one same-year no-adaptation DALY matrix for ", case$risk, " in ", case$year, ".")
    }
    adapted <- case$value
    baseline <- reference[[1]]$value
    if(is.null(rownames(adapted)) || anyDuplicated(rownames(adapted)) ||
       anyDuplicated(rownames(baseline)) || !setequal(rownames(adapted), rownames(baseline)) ||
       anyDuplicated(colnames(adapted)) || anyDuplicated(colnames(baseline)) ||
       !setequal(colnames(adapted), draw_ids) || !setequal(colnames(baseline), draw_ids) ||
       any(!is.finite(adapted)) || any(!is.finite(baseline))){
      stop("Cannot pair healthcare DALY draws for ", case$risk, " in ", case$year, ".")
    }


    #Calculate avoided DALYs within each draw
    ids <- rownames(adapted)
    avoided <- baseline[ids, draw_ids, drop = FALSE] - adapted[ids, draw_ids, drop = FALSE]
    if(is.null(city_geography)){
      country_id <- ids
      group <- rep("all_cities", length(ids))
    } else {
      geography <- city_geography[match(ids, city_geography$city_id), ]
      country_id <- geography$country_id
      group <- as.character(geography$archetype)
      if(anyNA(country_id) || anyNA(group)) stop("City DALY draws lack country or archetype IDs.")
    }


    #Use the same countries in both scenarios for each metric.
    rate_rows <- match(country_id, rates$country_id)
    case$savings <- lapply(list(health_exp_savings_usd = rates$usd_per_daly[rate_rows],
                                health_co2_savings_t = rates$co2_per_daly[rate_rows]), function(rate){
      available <- is.finite(rate)
      result <- matrix(NA_real_, length(unique(group)), length(draw_ids),
                       dimnames = list(unique(group), draw_ids))
      if(any(available)){
        weighted <- rowsum(avoided[available, , drop = FALSE] * rate[available], group[available])
        result[rownames(weighted), ] <- weighted
      }
      result
    })
    case$value <- NULL
    case
  })
}


#Combine savings across risks before taking quantiles
summarise_healthcare_savings <- function(cases, air_variants, heat_variant){
  map_dfr(air_variants, function(air_variant){
    selected <- Filter(function(x){
      variant <- if(x$risk == "heat") heat_variant else air_variant
      x$source_variant == variant
    }, cases)


    #Add heat and air pollution for the same year and level of ambition
    combined <- lapply(Filter(function(x) x$risk == "air_pollution", selected), function(air){
      heat <- Filter(function(x) x$risk == "heat" && x$year == air$year &&
        x$adapt_scenario == air$adapt_scenario, selected)
      if(length(heat) != 1L) return(NULL)
      air$risk <- "cumulative"
      air$savings <- Map(function(a, h){
        groups <- intersect(rownames(a), rownames(h))
        a[groups, , drop = FALSE] + h[groups, colnames(a), drop = FALSE]
      }, air$savings, heat[[1]]$savings)
      air
    })


    #Get median savings and 95% uncertainty intervals
    map_dfr(c(selected, purrr::compact(combined)), function(case){
      map_dfr(names(case$savings), function(metric){
        values <- case$savings[[metric]]
        if(nrow(values) == 0L) return(NULL)
        interval <- summarise_uncertainty_matrix(values, "savings")
        tibble(archetype = na_if(rownames(values), "all_cities"),
               air_source_variant = air_variant, risk = case$risk, year = case$year,
               scenario = case$adapt_scenario, metric = metric,
               median = interval$savings_median, q025 = interval$savings_q025,
               q975 = interval$savings_q975)
      })
    })
  })
}


#Read the paired draws from 0402
source(file.path(code_dir, "0402_uncertainty_functions.R"), local = TRUE)
uncertainty_results <- readRDS(final_file("uncertainty_city_totals"))
if(!isTRUE(uncertainty_results$seed == seed_choice) ||
   !isTRUE(nrow(uncertainty_results$draw_choices) == draws_choice)){
  stop("Rerun 0402 with the current seed and draw count.")
}


#Get savings across all cities
draw_ids <- as.character(uncertainty_results$draw_choices$draw)
country_daly_cases <- Filter(function(x) x$measure == "dalys" &&
  x$climate_scenario == scenario_choice, uncertainty_results$country_totals)
if(length(country_daly_cases) == 0L) stop("No country DALY draws saved for ", scenario_choice, ".")
air_variants <- unique(airpoll_adapt_scenarios$source_variant[airpoll_adapt_scenarios$main_specification])
country_savings_draws <- get_healthcare_savings_draws(country_daly_cases, health_bl_dalys_nat, draw_ids)
healthcare_savings_summary <- summarise_healthcare_savings(country_savings_draws, air_variants,
                                                          main_source_variants[["heat"]])


#Match city draws to the same country totals before calculating savings by archetype
city_geography <- uncertainty_results$archetypes %>% select(city_id, country_id, archetype)
checkpoint_folders <- unique(vapply(Filter(function(x) x$adapt_scenario != "no_adapt", country_daly_cases), function(x){
  file.path(path$uncertainty, paste(scenario_choice, x$risk, x$year, sep = "_"))
}, character(1)))
archetype_savings_draws <- lapply(checkpoint_folders, function(folder){
  for(marker in list.files(folder, pattern = "^cp-[[:alnum:]]+[.]ok$", full.names = TRUE)){
    manifest <- sub("[.]ok$", ".rds", marker)
    if(!file.exists(manifest)) next
    checkpoint <- tryCatch(readRDS(manifest), error = function(e) NULL)
    cases <- Filter(function(x) x$measure == "dalys", checkpoint$city_results)
    if(length(cases) == 0L || !all(names(cases) %in% names(country_daly_cases)) ||
       !all(vapply(names(cases), function(key){
         identical(checkpoint$country_totals[[key]], country_daly_cases[[key]])
       }, logical(1)))) next
    files <- file.path(folder, vapply(cases, `[[`, character(1), "file"))
    if(!all(file.exists(files))) next
    cases <- Map(function(case, file){
      case$value <- tryCatch(readRDS(file), error = function(e) NULL)
      case
    }, cases, files)
    if(any(vapply(cases, function(case) is.null(case$value), logical(1)))) next
    return(get_healthcare_savings_draws(cases, health_bl_dalys_nat, draw_ids, city_geography))
  }
  warning("No matching city DALY checkpoint for ", basename(folder), ". Archetype intervals are unavailable.")
  NULL
})
archetype_savings_draws <- do.call(c, archetype_savings_draws)
if(length(archetype_savings_draws) > 0L){
  healthcare_savings_summary <- bind_rows(healthcare_savings_summary,
    summarise_healthcare_savings(archetype_savings_draws, air_variants, main_source_variants[["heat"]]))
}


#Convert DALYs to savings and reverse the bounds when changing signs
city_healthcare_savings <- uncertainty_results$city_summary %>%
  filter(measure == "dalys", risk %in% names(main_source_variants),
         climate_scenario == scenario_choice | (climate_scenario == "shared" & year == reference_year)) %>%
  mutate(source_variant = if_else(scenario == "no_adapt", "reference", unname(main_source_variants[risk]))) %>%
  left_join(health_bl_dalys_nat %>% select(country_id, usd_per_daly, co2_per_daly),
            by = "country_id", relationship = "many-to-one") %>%
  transmute(city_id, country_id, year, risk, scenario, source_variant,
            health_exp_savings_usd_median = -change_intervention_median * usd_per_daly,
            health_exp_savings_usd_q025 = -change_intervention_q975 * usd_per_daly,
            health_exp_savings_usd_q975 = -change_intervention_q025 * usd_per_daly,
            health_co2_savings_t_median = -change_intervention_median * co2_per_daly,
            health_co2_savings_t_q025 = -change_intervention_q975 * co2_per_daly,
            health_co2_savings_t_q975 = -change_intervention_q025 * co2_per_daly)


#Add the paired intervals to the city trajectories
health_exp_co2_future_city <- health_exp_co2_future_city %>%
  left_join(city_healthcare_savings,
            by = c("city_id", "country_id", "year", "risk", "scenario", "source_variant"),
            relationship = "many-to-one")




################################################################################
#SECTION 5: COMPUTE POLICY IMPACTS
################################################################################

#5.1: Get emission savings from air pollution intervention ---------------------

#Only estimate transport emissions if the scenarios specify a change in activity
model_transport <- "airpoll_realised_effect_factor" %in% names(airpoll_adapt_scenarios)
cities <- if(model_transport){
  terra::vect(file.path(path$geo, "cities.gpkg"))
}
transport_co2 <- if(model_transport){
  terra::rast(file.path(path$raw, "08_coimpacts/emissions/EDGAR_2025_1km_CO2_2024/CO2_2024_Transport.tif"))
}
city_transport_co2 <- if(!is.null(transport_co2)){
  terra::extract(transport_co2, cities, fun = sum, na.rm = TRUE, exact = TRUE) %>%
    select(transport_co2_t = 2) %>%
    bind_cols(as.data.frame(cities) %>% select(boundary_year, city_id))
}


#Leave direct savings missing when only PM2.5 reductions are available
airpoll_co2_savings <- if(model_transport){
  city_transport_co2 %>%
    inner_join(ghsl_boundary_years, by = "boundary_year", relationship = "many-to-many") %>%
    inner_join(distinct(airpoll_adapt_scenarios, adapt_scenario, year, airpoll_realised_effect_factor),
               by = "year", relationship = "many-to-many") %>%
    transmute(boundary_year, city_id, risk = "air_pollution", scenario = adapt_scenario, year,
              area_new_tree_cover_m2 = NA_real_,
              direct_co2_savings_t = transport_co2_t * airpoll_realised_effect_factor)
}



#5.2: Get emission savings from heat intervention ------------------------------

#Calculate sequestration per square metre
tree_co2_t_m2 <- trees_co2 %>%
  filter(intervention == "tree_cover") %>%
  summarise(tree_co2_t_m2 = abs(mean(co2_impact, na.rm = TRUE)) / 1000) %>%
  pull(tree_co2_t_m2)


#Multiply persistent tree cover by annual sequestration per square metre
heat_co2_savings <- heat_tree_area_city_year %>%
  inner_join(ghsl_boundary_years, by = "year") %>%
  transmute(boundary_year, city_id, risk = "heat", scenario = adapt_scenario, year,
            area_new_tree_cover_m2 = total_planted_tree_m2,
            direct_co2_savings_t = area_new_tree_cover_m2 * tree_co2_t_m2)



#5.3: Combine healthcare and direct emission impacts --------------------------

#Combine direct savings for the two risks
direct_co2_savings <- bind_rows(airpoll_co2_savings, heat_co2_savings)


#Join healthcare and direct emission impacts
coimpacts_city <- health_exp_co2_future_city %>%
  left_join(direct_co2_savings,
            by = c("boundary_year", "city_id", "risk", "scenario", "year")) %>%
  mutate(area_new_tree_cover_m2 = ifelse(
           risk == "heat" & source_variant %in% heat_roof_only_variants,
           0, replace_na(area_new_tree_cover_m2, 0)),
         direct_co2_savings_t = case_when(
           scenario == "no_adapt" ~ 0,
           risk == "air_pollution" ~ direct_co2_savings_t,
           source_variant %in% heat_roof_only_variants ~ 0,
           TRUE ~ replace_na(direct_co2_savings_t, 0))) %>%
  arrange(city_id, risk, source_variant, desc(scenario), year)




################################################################################
#SECTION 6: SAVE AND CLOSE
################################################################################

#Save co-impact trajectories
saveRDS(coimpacts_city, final_file("coimpact_trajectories"))
saveRDS(healthcare_savings_summary, final_file("healthcare_savings_summary"))


#Remove data that is no longer needed
clean_workspace()


#Display completion message
cat(green("\nComputing healthcare and emission co-impacts complete."))
