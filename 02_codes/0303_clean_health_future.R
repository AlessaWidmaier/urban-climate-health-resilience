################################################################################
#NAME:         0303_clean_health_future.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Anchor national health projections to 2023 and calculate future
#              burdens by risk and after risk deletion
#RUNNING TIME: 10 sec to 2 min per scenario
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nCleaning future health data started."))




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Read in IHME hierarchies -------------------------------------------------

#Read location and cause hierarchies
ihme_hierarchy_file <- file.path(path$raw, "01_geographies/IHME_hierarchies/IHME_hierarchies.xlsx")
ihme_loc <- read_excel(ihme_hierarchy_file, sheet = "All Location Hierarchies")
ihme_cause <- read_excel(ihme_hierarchy_file, sheet = "Cause Hierarchy")



#2.2: Read in IHME health data -------------------------------------------------

#Read future health burden
fb_files <- list.files(file.path(path$raw, "02_health/future"), pattern = "[.]csv$", full.names = TRUE)
fb <- map_dfr(fb_files, read.csv)


#Read baseline health burden
bb <- readRDS(file.path(path$health, "baseline/health.rds"))
bb_by_risk <- readRDS(file.path(path$health, "baseline/health_by_risk.rds"))


#Match baseline causes to the risks specified in 00
stopifnot(dplyr::setequal(distinct(bb_by_risk, cause_id, cause_name, risk), health_cause_risk_scope))



#2.3: Read in excess risk data -------------------------------------------------

#Read country excess risks
er <- readRDS(file.path(path$er, "er_country.rds"))



#2.4: Read SSP2-4.5 reference burden and population projections -----------------

if(scenario_choice == "ssp370"){


  #Use the existing SSP2-4.5 risk-deleted burden and its uncertainty bounds
  reference_file <- file.path(path$health, "future", "ssp245", "health_rd.rds")
  if(!file.exists(reference_file)){
    stop("Run 0303 for SSP2-4.5 before projecting SSP3-7.0.")
  }
  reference_rd <- readRDS(reference_file)


  #Sum city and non-city populations within the same national boundaries
  get_population <- function(folder){
    bind_rows(
      readRDS(file.path(folder, "cov_city_frag_future.rds")),
      readRDS(file.path(folder, "cov_noncity_future.rds"))) %>%
      filter(variable == "pop", year %in% years_future) %>%
      group_by(country_id, year) %>%
      summarise(population = sum(value), .groups = "drop")
  }
  population_reference <- get_population(get_paths("ssp245")$cov_future)
  population_future <- get_population(path$cov_future)
  country_ids <- er %>% distinct(country_id, ihme_loc_id)
}




################################################################################
#SECTION 3: CLEAN AND TIDY
################################################################################

#3.1: Tidy hierarchies ---------------------------------------------------------

#Clean location hierarchy
ihme_loc <- ihme_loc %>%
  select(c(ihme_loc_id = 2, ihme_loc_name = 3, parent_loc_id = 4, level = 5)) %>%
  filter(level >= 3)


#Match national names to those used in GBD Foresight
ihme_nat_loc <- ihme_loc %>%
  filter(level == 3) %>%
  transmute(ihme_loc_id, ihme_loc_name = case_when(ihme_loc_id == 205 ~ "C\u00f4te d'Ivoire",
                                                    ihme_loc_id == 155 ~ "Turkey",
                                                    ihme_loc_id == 8 ~ "Taiwan (Province of China)",
                                                    TRUE ~ ihme_loc_name))


#Link subnational units to their country, allowing for two administrative levels
ihme_subnat_loc <- ihme_loc %>%
  filter(level > 3) %>%
  left_join(select(ihme_loc, ihme_loc_id, country = parent_loc_id), by = c("parent_loc_id" = "ihme_loc_id")) %>%
  transmute(ihme_loc_id, parent_loc_id = ifelse(level == 5, country, parent_loc_id))


#Clean cause hierarchy
ihme_cause <- ihme_cause %>%
  select(c(cause_id = 1, cause_name = 2, parent_cause_id = 3, level = 5)) %>%
  mutate(parent_cause_id = ifelse(cause_name == "All causes", NA, parent_cause_id))
ihme_cause_names <- select(ihme_cause, cause_id, cause_name)
bb_causes <- unique(bb$cause_id)


#Trace each forecast cause up to three levels to find its baseline equivalent
parents <- select(ihme_cause, cause_id, parent_cause_id)
ihme_cause_hier <- ihme_cause %>%
  left_join(rename(parents, parent2 = parent_cause_id), by = c("parent_cause_id" = "cause_id")) %>%
  left_join(rename(parents, parent3 = parent_cause_id), by = c("parent2" = "cause_id")) %>%
  transmute(cause_name, cause_id = case_when(cause_id %in% bb_causes ~ cause_id,
                                             parent_cause_id %in% bb_causes ~ parent_cause_id,
                                             parent2 %in% bb_causes ~ parent2,
                                             parent3 %in% bb_causes ~ parent3))



#3.2: Tidy future burden data --------------------------------------------------

#Keep deaths and DALYs for the causes in the baseline data
fb <- fb %>%
  select(ihme_loc_name = Location, measure = Measure, cause_name = Cause.of.death.or.injury,
         year = Year, value = Value, value_low = Lower.bound, value_high = Upper.bound) %>%
  mutate(measure = recode(measure, "Deaths" = "deaths", "DALYs" = "dalys")) %>%
  filter(measure %in% c("deaths", "dalys")) %>%
  left_join(ihme_nat_loc, by = "ihme_loc_name") %>%
  left_join(ihme_cause_hier, by = "cause_name") %>%
  filter(!is.na(cause_id))




################################################################################
#SECTION 4: ANCHOR FUTURE HEALTH BURDEN TO BASELINE HEALTH BURDEN
################################################################################

#4.1: Get baseline and future health burden to same levels ---------------------

#Aggregate the baseline estimates to the national level of the forecasts
keys <- c("ihme_loc_id", "measure", "cause_id", "year")
national_burden <- function(x, by_risk = FALSE){
  groups <- c(keys, if(by_risk) "risk")
  x %>%
    left_join(ihme_subnat_loc, by = "ihme_loc_id") %>%
    mutate(ihme_loc_id = ifelse(!is.na(parent_loc_id), parent_loc_id, ihme_loc_id)) %>%
    group_by(across(all_of(groups))) %>%
    summarise(across(value:value_high, ~ sum(.x, na.rm = TRUE)), .groups = "drop")
}
bb <- national_burden(bb)
bb_by_risk <- national_burden(bb_by_risk, by_risk = TRUE)


#Sum the forecast causes and widen intervals where needed to include the point estimate
fb <- fb %>%
  group_by(across(all_of(keys))) %>%
  summarise(across(value:value_high, ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  mutate(value_low = pmin(value_low, value), value_high = pmax(value_high, value))


#Check that each baseline outcome has a forecast in every projection year
required <- bb %>%
  filter(year == 2023) %>%
  distinct(ihme_loc_id, measure, cause_id) %>%
  crossing(year = unique(c(2023, years_future)))
stopifnot(!nrow(anti_join(required, fb, by = keys)))



#4.2: Scale baseline health burden by changes in future health burden ----------

#Express each forecast and its bounds relative to the 2023 point estimate
fb <- fb %>%
  group_by(ihme_loc_id, measure, cause_id) %>%
  mutate(forecast_value_2023 = value[year == 2023],
         across(value:value_high, ~ ifelse(forecast_value_2023 > 0, .x / forecast_value_2023, 1),
                .names = "{.col}_wrt_2023")) %>%
  ungroup() %>%
  select(-value, -value_low, -value_high, -forecast_value_2023)


#Scale baseline burden by future change
fb_anchored <- bb %>%
  filter(year == 2023) %>%
  select(c(ihme_loc_id, measure, cause_id, value_2023 = value)) %>%
  left_join(fb, by = c("ihme_loc_id", "measure", "cause_id")) %>%
  mutate(value = value_2023 * value_wrt_2023,
         value_low = value_2023 * value_low_wrt_2023,
         value_high = value_2023 * value_high_wrt_2023) %>%
  left_join(ihme_nat_loc, by = "ihme_loc_id") %>%
  left_join(ihme_cause_names, by = "cause_id") %>%
  select(c(ihme_loc_id, ihme_loc_name, measure, cause_id, cause_name,
                  year, value, value_low, value_high))




################################################################################
#SECTION 5: COMPUTE FUTURE BURDEN BY RISK AND RISK-DELETED BURDEN
################################################################################

#5.1: Compute risk-specific excess-RR changes from 2023 ------------------------

#Calculate excess-risk change relative to 2023
er <- er %>%
  select(ihme_loc_id, cause_id, year, risk, excess_rr) %>%
  arrange(ihme_loc_id, cause_id, risk, year) %>%
  group_by(ihme_loc_id, cause_id, risk) %>%
  mutate(excess_rr_2023 = if(any(year == 2023)) excess_rr[year == 2023] else first(excess_rr),
         er_wrt_2023 = ifelse(excess_rr_2023 > 0,
                              excess_rr / excess_rr_2023, NA)) %>%
  ungroup() %>%
  select(ihme_loc_id, cause_id, year, risk, excess_rr, excess_rr_2023, er_wrt_2023)



#5.2: Calculate observed 2023 risk-specific PAFs and excess RRs ----------------

#Calculate observed PAFs and excess risks
paf_2023 <- bb_by_risk %>%
  filter(year == 2023) %>%
  left_join(bb %>%
              filter(year == 2023) %>%
              select(ihme_loc_id, measure, cause_id, value_total = value),
            by = c("ihme_loc_id", "measure", "cause_id"))


#A zero total requires zero attributable deaths or DALYs
stopifnot(all(is.finite(paf_2023$value_total)), all(paf_2023$value_total >= 0),
          !any(with(paf_2023, value_total == 0 & (value != 0 | value_low != 0 | value_high != 0))))


#Treat 0 / 0 as zero because the anchored future total also remains zero
paf_2023 <- paf_2023 %>%
  mutate(paf_2023 = ifelse(value_total == 0, 0, value / value_total),
         paf_low_2023 = ifelse(value_total == 0, 0,
                               value_low / (value_total - (value - value_low))),
         paf_high_2023 = ifelse(value_total == 0, 0,
                                value_high / (value_total + (value_high - value))),
         er_2023 = paf_2023 / (1 - paf_2023),
         er_low_2023 = paf_low_2023 / (1 - paf_low_2023),
         er_high_2023 = paf_high_2023 / (1 - paf_high_2023)) %>%
  select(ihme_loc_id, measure, cause_id, risk, er_2023, er_low_2023, er_high_2023)



#5.3: Compute future risk-specific PAFs ----------------------------------------

#Cross observed PAFs with future years
paf_future <- paf_2023 %>%
  crossing(year = sort(unique(fb_anchored$year))) %>%
  left_join(er, by = c("ihme_loc_id", "cause_id", "year", "risk"))


#Use the 2023 risk where no projection is available and add the change where baseline risk was zero
project_risk <- function(baseline, current, reference, ratio){
  case_when(is.na(current) ~ baseline, reference > 0 ~ baseline * ratio,
            TRUE ~ pmax(baseline + current, 0))
}
paf_future <- paf_future %>%
  mutate(er = project_risk(er_2023, excess_rr, excess_rr_2023, er_wrt_2023),
         er_low = project_risk(er_low_2023, excess_rr, excess_rr_2023, er_wrt_2023),
         er_high = project_risk(er_high_2023, excess_rr, excess_rr_2023, er_wrt_2023),
         paf = er / (1 + er), paf_low = er_low / (1 + er_low), paf_high = er_high / (1 + er_high)) %>%
  select(ihme_loc_id, measure, cause_id, year, risk, paf, paf_low, paf_high)
stopifnot(with(paf_future, all(0 <= paf_low & paf_low <= paf & paf <= paf_high & paf_high <= 1)))



#5.4: Compute joint future PAFs ------------------------------------------------

#Combine air pollution and heat PAFs
paf_joint <- paf_future %>%
  pivot_wider(names_from = risk, values_from = c(paf, paf_low, paf_high),
              values_fill = 0) %>%
  mutate(risk = "joint",
         paf = 1 - (1 - paf_air_pollution) * (1 - paf_heat),
         paf_low = 1 - (1 - paf_low_air_pollution) * (1 - paf_low_heat),
         paf_high = 1 - (1 - paf_high_air_pollution) * (1 - paf_high_heat)) %>%
  select(ihme_loc_id, measure, cause_id, year, risk, paf, paf_low, paf_high)



#5.5: Reconstruct SSP3-7.0 burden from SSP2-4.5 risk-deleted rates --------------

if(scenario_choice == "ssp370"){


  #Keep the reference trajectory outside the modelled exposure years
  projection_years <- intersect(years_future, union(years_airpoll, years_heat))
  health_keys <- c("ihme_loc_id", "measure", "cause_id", "year")
  population_change <- population_future %>%
    left_join(population_reference, by = c("country_id", "year"), suffix = c("", "_ref")) %>%
    left_join(country_ids, by = "country_id", relationship = "many-to-one") %>%
    transmute(ihme_loc_id, year, population_ratio = population / population_ref)


  #Apply the same population ratio to the central estimate and both bounds
  projected_rd <- fb_anchored %>%
    filter(year %in% projection_years) %>%
    select(all_of(health_keys)) %>%
    left_join(reference_rd, by = health_keys, relationship = "one-to-one") %>%
    left_join(population_change, by = c("ihme_loc_id", "year"), relationship = "many-to-one") %>%
    mutate(across(c(value_rd, value_rd_low, value_rd_high), ~ .x * population_ratio))


  #Restore both risks jointly and retain the relative Foresight uncertainty
  projected_total <- projected_rd %>%
    left_join(paf_joint %>% select(all_of(health_keys), paf), by = health_keys) %>%
    transmute(across(all_of(health_keys)), population_ratio, total = value_rd / (1 - paf))
  if(any(!is.finite(projected_total$population_ratio) | projected_total$population_ratio <= 0 |
         !is.finite(projected_total$total) | projected_total$total < 0)){
    stop("Check SSP2-4.5 burden, national populations and SSP3-7.0 attributable fractions.")
  }
  fb_anchored <- fb_anchored %>%
    left_join(projected_total, by = health_keys, relationship = "one-to-one") %>%
    mutate(scale_factor = if_else(!is.na(total) & value > 0, total / value, 1),
           value = coalesce(total, value),
           across(c(value_low, value_high), ~ .x * scale_factor),
           population_ratio = coalesce(population_ratio, 1)) %>%
    select(-total, -scale_factor)
}



#5.6: Compute future burden by risk --------------------------------------------

#Calculate future risk-specific burden
fb_by_risk <- fb_anchored %>%
  inner_join(paf_future, by = c("ihme_loc_id", "measure", "cause_id", "year")) %>%
  mutate(value = value * paf,
         value_low = value_low * paf_low,
         value_high = value_high * paf_high) %>%
  filter(year %in% years_future) %>%
  select(ihme_loc_id, ihme_loc_name, measure, cause_id, cause_name,
                year, risk, value, value_low, value_high)


#Keep the same causes and risks as in 2023
stopifnot(dplyr::setequal(distinct(fb_by_risk, cause_id, cause_name, risk), health_cause_risk_scope))



#5.7: Compute risk-deleted future burden ---------------------------------------

#Calculate risk-deleted future burden
fb_rd <- fb_anchored %>%
  left_join(paf_joint, by = c("ihme_loc_id", "measure", "cause_id", "year")) %>%
  mutate(across(c(paf, paf_low, paf_high), ~ replace_na(.x, 0)),
         risk = "all_excl_airpoll_heat",
         value_rd = value * (1 - paf),
         value_rd_low = pmin(value_low * (1 - paf), value * (1 - paf_high)),
         value_rd_high = pmax(value_high * (1 - paf), value * (1 - paf_low))) %>%
  filter(year %in% years_future) %>%
  select(ihme_loc_id, ihme_loc_name, measure, cause_id, cause_name,
                year, risk, value_rd, value_rd_low, value_rd_high)


#Retain the scaled reference bounds without removing the SSP3-7.0 risks twice
if(scenario_choice == "ssp370"){
  fb_rd <- fb_rd %>%
    rows_update(projected_rd %>% select(all_of(names(fb_rd))), by = health_keys)
}


#Check the uncertainty bounds after adjusting for population
stopifnot(with(fb_rd, all(value_rd_low <= value_rd & value_rd <= value_rd_high)))




################################################################################
#SECTION 6: SAVE AND CLOSE
################################################################################

#Create output folder
health_future_dir <- path$health_future
dir_create(health_future_dir)


#Save anchored total burden before risk deletion
saveRDS(fb_anchored, file.path(health_future_dir, "health_anchored.rds"))


#Save future health burden
saveRDS(fb_rd, file.path(health_future_dir, "health_rd.rds"))
saveRDS(fb_by_risk, file.path(health_future_dir, "health_by_risk.rds"))


#Remove data that is no longer needed
clean_workspace()


#Display completion message
cat(green("\nCleaning future health data complete."))
