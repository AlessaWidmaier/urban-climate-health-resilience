################################################################################
#NAME:         0201d_clean_airpoll_indoor.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get additional PM2.5 exposure from cooking with solid fuels and
#              match it to the intervention scenarios
#RUNNING TIME: 5-60 sec per scenario
################################################################################




################################################################################
#SECTION 1: LOAD DATA
################################################################################

#Display starting message
cat(green("\n\nCleaning household air pollution data started."))


#Use lagged GDP per capita from 0103 as a proxy for IHME's income measure
income <- bind_rows(
  readRDS(file.path(path$cov_future, "ldi_city_frag.rds")) %>%
    transmute(target_id = paste0("city_frag_", fragment_id),
              country_id, residence = "urban", year, ldi),
  readRDS(file.path(path$cov_future, "ldi_noncities.rds")) %>%
    transmute(target_id = paste0("noncity_", ihme_loc_id),
              country_id, residence = "total", year, ldi))


#Get 2023 fuel shares and use national estimates outside cities, including smaller towns
fuels <- readRDS(file.path(path$adapt, "airpoll", "cooking_fuel_shares.rds")) %>%
  select(country_id, residence, year, biomass, coal = coal_charcoal)
national <- fuels %>%
  filter(residence == "total") %>%
  transmute(country_id, year, biomass_total = biomass, coal_total = coal)




################################################################################
#SECTION 2: GET HOUSEHOLD PM2.5 EXPOSURE
################################################################################

#2.1: Share of the population cooking with solid fuels -------------------------

#Use national shares if urban data are missing and zero where neither is available (Taiwan)
fuel_shares <- income %>%
  left_join(fuels, by = c("country_id", "residence", "year"), relationship = "many-to-one") %>%
  left_join(national, by = c("country_id", "year"), relationship = "many-to-one") %>%
  mutate(biomass = pmax(coalesce(biomass, biomass_total, 0), 0),
         coal = pmax(coalesce(coal, coal_total, 0), 0),
         scale = pmax(biomass + coal, 1),
         biomass_share = biomass / scale, coal_share = coal / scale)



#2.2: Additional exposure by fuel and clean cooking scenario -------------------

#Apply the 24-hour adult exposure coefficients to all ages (GBD 2021 household PM2.5 model, Table 5)
adult_factor <- mean(exp(c(-0.37, -0.27)))
household_exposure <- fuel_shares %>%
  mutate(log_pm25 = 5.34 - 0.68 - 2.93e-4 * ldi,
         biomass_excess_pm25 = if_else(biomass_share > 0, adult_factor * exp(log_pm25 + 1.99), 0),
         coal_excess_pm25 = if_else(coal_share > 0, adult_factor * exp(log_pm25 + 1.66), 0)) %>%
  select(target_id, country_id, year, ldi, biomass_share, coal_share,
         biomass_excess_pm25, coal_excess_pm25)
if(!all(is.finite(household_exposure$biomass_excess_pm25)) ||
   !all(is.finite(household_exposure$coal_excess_pm25))){
  stop("Check lagged income from 0103 for areas using solid fuels.")
}


#Get uptake and effectiveness for the clean cooking and combined interventions
household_scenarios <- readRDS(file.path(path$air, "air_scenarios.rds")) %>%
  filter(adapt_intervention %in% c("cooking", "combined")) %>%
  transmute(adapt_scenario, source_variant, year,
            cooking_coverage = airpoll_realised_scale_factor, cooking_effect = cooking_effect_factor)




################################################################################
#SECTION 3: SAVE AND CLOSE
################################################################################

#Save exposure by fuel and the clean cooking assumptions for 0204
saveRDS(household_exposure, file.path(path$air, "air_household_exposure.rds"))
saveRDS(household_scenarios, file.path(path$air, "air_household_scenarios.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nCleaning household air pollution data complete."))
