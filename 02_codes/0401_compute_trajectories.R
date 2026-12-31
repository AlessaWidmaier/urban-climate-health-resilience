################################################################################
#NAME:         0401_compute_trajectories.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Calculate city deaths and DALYs attributable to heat and air
#              pollution with and without intervention
#RUNNING TIME: 2-10 min per scenario
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nComputing climate-health trajectories started."))




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Read in excess-risk data -------------------------------------------------

#Read GHSL boundary years
ghsl_boundary_years <- read_csv(file.path(path$geo, "boundary_years.csv"))


#Read excess risk without adaptation
excess_risk_city_frag <- readRDS(file.path(path$er, "er_city_frag.rds"))
excess_risk_noncity <- readRDS(file.path(path$er, "er_noncity.rds"))
excess_risk_no_adapt <- bind_rows(excess_risk_city_frag, excess_risk_noncity)


#Read excess risk with adaptation
excess_risk_heat_adapt <- readRDS(file.path(path$er, "er_heat_adapt.rds"))
excess_risk_airpoll_adapt <- readRDS(file.path(path$er, "er_air_adapt.rds"))
airpoll_scenario_manifest <- readRDS(file.path(path$air, "air_scenarios.rds"))
if(!dplyr::setequal(excess_risk_airpoll_adapt %>% distinct(year, source_variant, adapt_scenario),
                   airpoll_scenario_manifest %>% distinct(year, source_variant, adapt_scenario))){
  stop("Air pollution scenarios differ from those in 0201c.")
}


#Match heat interventions to those used to calculate exposure
expected_heat_scenarios <- readRDS(file.path(path$heat, "heat_scenarios.rds")) %>%
  filter(year %in% years_heat) %>%
  distinct(year, source_variant, adapt_scenario)
if(!dplyr::setequal(excess_risk_heat_adapt %>% distinct(year, source_variant, adapt_scenario),
                   expected_heat_scenarios)){
  stop("Heat scenarios differ from those in 0202c.")
}


#Combine excess risks for both interventions
excess_risk_adapt <- bind_rows(excess_risk_heat_adapt, excess_risk_airpoll_adapt)



#2.2: Read in risk-deleted health data -----------------------------------------

#Read baseline risk-deleted health data
health_baseline_city_frag <- readRDS(file.path(path$health, "baseline/health_rd_city.rds"))
health_baseline_noncity <- readRDS(file.path(path$health, "baseline/health_rd_noncity.rds"))


#Read future risk-deleted health data
health_future_city_frag <- readRDS(file.path(path$health_future, "health_rd_city.rds"))
health_future_noncity <- readRDS(file.path(path$health_future, "health_rd_noncity.rds"))


#Read national health burden by risk
health_by_risk <- readRDS(file.path(path$health, "baseline/health_by_risk.rds"))
health_future_by_risk <- readRDS(file.path(path$health_future, "health_by_risk.rds"))


#Attach the 2020 GHSL boundary vintage to the five baseline years
health_baseline_city_frag <- health_baseline_city_frag %>%
  left_join(ghsl_boundary_years, by = "year", relationship = "many-to-one")
health_baseline_noncity <- health_baseline_noncity %>%
  left_join(ghsl_boundary_years, by = "year", relationship = "many-to-one")




################################################################################
#SECTION 3: DEFINE FUNCTION TO APPLY EXCESS RISK
################################################################################

#Apply excess risks by cause to the risk-deleted burden
apply_excess_risk <- function(health_city_frag, health_noncity, excess_risk, scenario_name){


  #Match city fragments and the rest of each location to the exposure data
  health_target <- bind_rows(
    health_city_frag %>%
      mutate(ihme_loc_id = as.character(ihme_loc_id), target_type = "city_fragment",
             target_id = paste0("city_frag_", fragment_id)),
    health_noncity %>%
      mutate(ihme_loc_id = as.character(ihme_loc_id), target_type = "noncity",
             target_id = paste0("noncity_", ihme_loc_id))) %>%
    select(-risk)


  #Keep the risk and intervention from the exposure data
  excess_risk <- excess_risk %>%
    filter(target_type %in% c("city_fragment", "noncity")) %>%
    select(target_id, year, cause_id, risk, excess_rr, any_of(c("adapt_scenario", "source_variant")))


  #Check coverage of each risk before joining the causes
  targets <- health_target %>% distinct(target_type, target_id, year)
  if(scenario_name != "no_adapt") targets <- filter(targets, target_type == "city_fragment")
  required <- bind_rows(targets %>% filter(year %in% years_airpoll) %>% mutate(risk = "air_pollution"),
                        targets %>% filter(year %in% years_heat) %>% mutate(risk = "heat"))
  missing <- anti_join(required, distinct(excess_risk, target_id, year, risk),
                       by = c("target_id", "year", "risk"))
  if(nrow(missing) > 0) stop("Missing excess risk estimates.")


  #Calculate attributable deaths and DALYs before alignment to IHME
  health_target %>%
    inner_join(excess_risk, by = c("target_id", "year", "cause_id"), relationship = "many-to-many") %>%
    mutate(scenario = scenario_name, value_unadj = value_rd * excess_rr)
}




################################################################################
#SECTION 4: COMPUTE BASELINE HEALTH BURDEN
################################################################################

#4.1: Apply baseline excess risks ----------------------------------------------

#Apply excess risks to baseline health burden
health_baseline <- apply_excess_risk(health_baseline_city_frag, health_baseline_noncity,
                                     excess_risk_no_adapt, "no_adapt")



#4.2: Align baseline burden to IHME totals -------------------------------------

#Tidy national health burden by risk
health_by_risk <- health_by_risk %>%
  mutate(ihme_loc_id = as.character(ihme_loc_id)) %>%
  select(ihme_loc_id, measure, cause_id, year, risk, ihme_total = value)


#Match baseline estimates to IHME totals by location
health_baseline <- health_baseline %>%
  left_join(health_by_risk, by = c("ihme_loc_id", "measure", "cause_id", "year", "risk"))
if(any(is.na(health_baseline$ihme_total))){
  stop("Some baseline trajectory rows lack IHME cause-risk calibration totals.")
}


#Use risk-deleted shares where the estimated burden is zero
health_baseline <- health_baseline %>%
  group_by(ihme_loc_id, measure, cause_id, year, risk) %>%
  mutate(unadj_total = sum(value_unadj, na.rm = TRUE),
         rd_total = sum(value_rd, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(value = case_when(unadj_total > 0 ~ value_unadj * ihme_total / unadj_total,
                           ihme_total == 0 ~ 0,
                           rd_total > 0 ~ value_rd * ihme_total / rd_total)) %>%
  select(-c(ihme_total, unadj_total, rd_total))




################################################################################
#SECTION 5: COMPUTE FUTURE HEALTH BURDEN WITHOUT ADAPTATION
################################################################################

#5.1: Apply future excess risks ------------------------------------------------

#Apply excess risks to future health burden
health_future_no_adapt <- apply_excess_risk(health_future_city_frag, health_future_noncity,
                                            excess_risk_no_adapt, "no_adapt")



#5.2: Align future burden to national totals -----------------------------------

#Tidy future national health burden by risk
health_future_by_risk <- health_future_by_risk %>%
  transmute(national_ihme_loc_id = as.character(ihme_loc_id), measure, cause_id, year, risk, ihme_total = value)


#Align future burden to national totals
health_future_no_adapt <- health_future_no_adapt %>%
  mutate(national_ihme_loc_id = as.character(national_ihme_loc_id)) %>%
  left_join(health_future_by_risk,
            by = c("national_ihme_loc_id", "measure", "cause_id", "year", "risk"))
if(any(is.na(health_future_no_adapt$ihme_total))){
  stop("Some future trajectory rows lack IHME cause-risk calibration totals.")
}


#Calculate a common adjustment for each country, measure, cause, year and risk
health_future_no_adapt <- health_future_no_adapt %>%
  group_by(national_ihme_loc_id, measure, cause_id, year, risk) %>%
  mutate(unadj_total = sum(value_unadj, na.rm = TRUE),
         rd_total = sum(value_rd, na.rm = TRUE),
         adjustment_factor = ifelse(unadj_total > 0, ihme_total / unadj_total, NA_real_)) %>%
  ungroup()


#Save calibration factors for the adaptation scenarios
future_alignment_factors <- health_future_no_adapt %>%
  distinct(national_ihme_loc_id, measure, cause_id, year, risk, ihme_total, rd_total, adjustment_factor)


#Apply the same adjustment with and without intervention
align_future <- function(data){
  data %>%
    mutate(value = case_when(!is.na(adjustment_factor) ~ value_unadj * adjustment_factor,
                             ihme_total == 0 ~ 0,
                             rd_total > 0 ~ value_rd * ihme_total / rd_total)) %>%
    select(-c(ihme_total, rd_total, adjustment_factor), -any_of(c("unadj_total", "adapt_scenario")))
}


#Get future burdens without intervention
health_future_no_adapt <- align_future(health_future_no_adapt)




################################################################################
#SECTION 6: COMPUTE FUTURE HEALTH BURDEN WITH ADAPTATION
################################################################################

#Apply adapted excess risks and national alignment factors
health_future_adapt <- apply_excess_risk(health_future_city_frag, health_future_noncity,
                                         excess_risk_adapt, "future_with_adaptation") %>%
  mutate(scenario = adapt_scenario, national_ihme_loc_id = as.character(national_ihme_loc_id)) %>%
  left_join(future_alignment_factors, by = c("national_ihme_loc_id", "measure", "cause_id", "year", "risk")) %>%
  align_future()




################################################################################
#SECTION 7: COMBINE TRAJECTORIES AND GET CITY TOTALS
################################################################################

#Add the 2023 baseline to each adaptation scenario
adapt_scenarios <- health_future_adapt %>%
  distinct(risk, scenario, source_variant)
health_baseline_adapt <- health_baseline %>%
  filter(year == 2023) %>%
  select(-any_of(c("scenario", "source_variant"))) %>%
  inner_join(adapt_scenarios, by = "risk", relationship = "many-to-many")


#Combine baseline and future trajectories
health_trajectories <- bind_rows(health_baseline, health_baseline_adapt,
                                 health_future_no_adapt, health_future_adapt) %>%
  filter(target_type == "city_fragment")


#Add up deaths and DALYs across city fragments
health_trajectories <- health_trajectories %>%
  group_by(boundary_year, city_id, city_name, country_id, measure, cause_id, cause_name,
           year, risk, scenario, source_variant) %>%
  summarise(value = sum(value), .groups = "drop") %>%
  arrange(city_id, measure, cause_id, risk, source_variant, scenario, year)


#Check that all causes are represented for each risk
if(!dplyr::setequal(distinct(health_trajectories, cause_id, risk),
                   select(health_cause_risk_scope, cause_id, risk))){
  stop("Missing or unexpected cause-risk pairs in city trajectories.")
}


#Confirm that city trajectories use the correct GHSL boundary vintage
invalid_trajectory_boundaries <- health_trajectories %>%
  distinct(year, boundary_year) %>%
  anti_join(ghsl_boundary_years, by = c("year", "boundary_year"))
if(nrow(invalid_trajectory_boundaries) > 0){
  stop("Final health trajectories contain incorrect GHSL boundary vintages.")
}




################################################################################
#SECTION 8: SAVE AND CLOSE
################################################################################

#Save city trajectories
saveRDS(health_trajectories, final_file("climate_health_trajectories"))


#Display completion message
airpoll_summary_scenarios <- adapt_scenarios %>% filter(risk == "air_pollution")
cat(green(paste0("\nComputing climate-health trajectories complete (",
                 nrow(airpoll_summary_scenarios), " air pollution and ",
                 sum(adapt_scenarios$risk == "heat"), " heat scenarios).")))


#Remove data that is no longer needed
clean_workspace()
