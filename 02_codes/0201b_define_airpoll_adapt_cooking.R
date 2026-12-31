################################################################################
#NAME:         0201b_define_airpoll_adapt_cooking.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get solid fuel use by country and define clean cooking scenarios
#RUNNING TIME: 10 sec to 2 min
################################################################################




################################################################################
#SECTION 1: MISCELLANEOUS
################################################################################

#Display starting message
cat(green("\n\nDefining clean-cooking adaptation started."))


#Define folders
cooking_dir <- file.path(path$raw, "07_adapt/airpoll/indoor")
airpoll_dir <- file.path(path$adapt, "airpoll")
dir_create(airpoll_dir)




################################################################################
#SECTION 2: GET THE SHARE OF THE POPULATION COOKING WITH SOLID FUELS
################################################################################

#2.1: Urban and national shares in 2023 ---------------------------------------

#Get the share using each fuel for cooking from WHO
who_cooking <- read_csv(file.path(cooking_dir, "WHO_cooking_fuels_technologies_database.csv"),
                        col_select = c(IndicatorCode, Period, SpatialDimValueCode, Location,
                                       Dim1, Dim2, FactValueNumeric), show_col_types = FALSE) %>%
  filter(IndicatorCode == "PHE_HHAIR_PROP_POP_CATEGORY_FUELS", Period == 2023,
         Dim1 %in% c("Urban", "Total"), Dim2 %in% c("Biomass", "Charcoal", "Coal")) %>%
  transmute(country_id = SpatialDimValueCode, country_name = Location,
            residence = str_to_lower(Dim1), fuel = Dim2, share = as.numeric(FactValueNumeric) / 100)


#Combine coal and charcoal, counting each fuel only once
stopifnot(!anyDuplicated(who_cooking[c("country_id", "residence", "fuel")]))
who_shares <- who_cooking %>%
  mutate(fuel = if_else(fuel == "Biomass", "biomass", "coal_charcoal")) %>%
  group_by(country_id, country_name, residence, fuel) %>%
  summarise(share = if(all(is.finite(share))) sum(share) else NA_real_, .groups = "drop") %>%
  pivot_wider(names_from = fuel, values_from = share, values_fill = 0)


#Apply the biomass coefficient to the full solid fuel share where WHO data are missing
cooking_fallback <- read_csv(file.path(cooking_dir, "solid_fuel_cooking_fallback.csv"),
                             show_col_types = FALSE) %>%
  pivot_longer(c(urban, total), names_to = "residence", values_to = "solid_fuel_percent") %>%
  anti_join(who_shares, by = c("country_id", "residence")) %>%
  transmute(country_id, country_name, residence,
            biomass = solid_fuel_percent / 100, coal_charcoal = 0)



#2.2: Solid fuel use by year --------------------------------------------------

#Keep the share cooking with solid fuels at its 2023 level in 2030 and 2050
cooking_fuel_shares <- bind_rows(who_shares, cooking_fallback) %>%
  mutate(solid_fuel_share = pmin(pmax(biomass + coal_charcoal, 0), 1),
         cooking_prevalence_year = 2023) %>%
  crossing(year = years_airpoll) %>%
  arrange(country_id, year)




################################################################################
#SECTION 3: DEFINE CLEAN COOKING SCENARIOS
################################################################################

#3.1: Uptake and effectiveness ------------------------------------------------

#Combine the three levels of uptake and effectiveness specified in 00
cooking_scenarios <- crossing(adapt_scale = names(airpoll_scale_factors),
                              adapt_effect = names(cooking_effect_factors)) %>%
  mutate(airpoll_scale_factor = as.numeric(airpoll_scale_factors[adapt_scale]),
         cooking_effect_factor = as.numeric(cooking_effect_factors[adapt_effect]),
         cooking_ambient_effect_factor = as.numeric(cooking_ambient_effect_factors[adapt_effect]),
         adapt_scenario = paste0("adapt_", adapt_scale), adapt_intervention = "cooking",
         .before = adapt_scale)


#Get the share of the urban population switching fuels and the reduction in indoor exposure
cooking_reduction_factors <- cooking_fuel_shares %>%
  filter(residence == "urban") %>%
  crossing(cooking_scenarios) %>%
  mutate(implementation_population_share = solid_fuel_share * airpoll_scale_factor,
         indoor_excess_reduction_factor = airpoll_scale_factor * cooking_effect_factor,
         population_average_indoor_reduction_weight = solid_fuel_share * indoor_excess_reduction_factor) %>%
  arrange(country_id, year, adapt_scenario, adapt_effect)



#3.2: Share of ambient PM2.5 from cooking with solid fuels --------------------

#Assign the 2010 regional shares in Chafe et al. (2014), Table 2 (https://doi.org/10.1289/ehp.1206340)
#Regions follow World Bank/IHME, Transport for Health, Table A1, with South Sudan grouped with Sudan
#Chafe et al. do not report a share for Oceania
cooking_ambient_shares <- tribble(
  ~chafe_region, ~cooking_ambient_percent, ~country_id,
  "Andean Latin America", 5.7, "BOL ECU PER",
  "Australasia", 0, "AUS NZL",
  "Caribbean", 5.3, "ATG BHS BRB BLZ CUB DMA DOM GRD GUY HTI JAM LCA VCT SUR TTO",
  "Central Asia", 0.2, "ARM AZE GEO KAZ KGZ MNG TJK TKM UZB",
  "Central Europe", 0, "ALB BIH BGR HRV CZE HUN MKD MNE POL ROU SRB SVK SVN XKX",
  "Central Latin America", 5.3, "COL CRI SLV GTM HND MEX NIC PAN VEN",
  "Central sub-Saharan Africa", 9.8, "AGO CAF COG COD GNQ GAB",
  "East Asia", 10, "CHN PRK TWN",
  "Eastern Europe", 0, "BLR EST LVA LTU MDA RUS UKR",
  "Eastern sub-Saharan Africa", 13, "BDI COM DJI ERI ETH KEN MDG MWI MUS MOZ RWA SYC SOM SSD SDN TZA UGA ZMB",
  "High-income Asia Pacific", 0.6, "BRN JPN SGP KOR",
  "High-income North America", 0, "CAN USA",
  "North Africa and Middle East", 3.3, "DZA BHR EGY IRN IRQ JOR KWT LBN LBY MAR PSE OMN QAT SAU SYR TUN TUR ARE YEM",
  "Oceania", NA_real_, "FJI KIR MHL FSM PNG WSM SLB TON VUT",
  "South Asia", 26, "AFG BGD BTN IND NPL PAK",
  "Southeast Asia", 11, "KHM IDN LAO MYS MDV MMR PHL LKA THA TLS VNM",
  "Southern Latin America", 15, "ARG CHL URY",
  "Southern sub-Saharan Africa", 37, "BWA LSO NAM ZAF SWZ ZWE",
  "Tropical Latin America", 7.1, "BRA PRY",
  "Western Europe", 0, "AND AUT BEL CYP DNK FIN FRA DEU GRC ISL IRL ISR ITA LUX MLT NLD NOR PRT ESP SWE CHE GBR",
  "Western sub-Saharan Africa", 10, "BEN BFA CMR CPV TCD CIV GMB GHA GIN GNB LBR MLI MRT NER NGA STP SEN SLE TGO") %>%
  separate_longer_delim(country_id, delim = " ") %>%
  transmute(country_id, chafe_region,
            cooking_ambient_share = cooking_ambient_percent / 100,
            cooking_ambient_share_year = 2010L)




################################################################################
#SECTION 4: SAVE AND CLOSE
################################################################################

#Save fuel shares, clean cooking scenarios and reductions in exposure
saveRDS(cooking_fuel_shares, file.path(airpoll_dir, "cooking_fuel_shares.rds"))
saveRDS(cooking_scenarios, file.path(airpoll_dir, "cooking_scenarios.rds"))
saveRDS(cooking_reduction_factors, file.path(airpoll_dir, "cooking_reduction_factors.rds"))
saveRDS(cooking_ambient_shares, file.path(airpoll_dir, "cooking_ambient_shares.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nDefining clean-cooking adaptation complete.\n"))
