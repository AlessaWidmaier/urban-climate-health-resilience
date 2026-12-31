################################################################################
#NAME:         0301_clean_health_baseline.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get baseline deaths and DALYs by cause and risk, and remove the
#              burden attributable to heat and air pollution
#RUNNING TIME: 10 sec to 2 min
################################################################################




################################################################################
#SECTION 1: LOAD BASELINE HEALTH DATA
################################################################################

#Display starting message
cat(green("\n\nCleaning baseline health data started."))


#Read baseline health burden
health_raw_dir <- file.path(path$raw, "02_health/baseline")
bb <- read.csv(file.path(health_raw_dir, "IHME_GBD_2019_to_2023.csv"), encoding = "UTF-8")
bb_by_risk <- read.csv(file.path(health_raw_dir, "IHME_GBD_2019_to_2023_by_risk.csv"), encoding = "UTF-8")


#Read IHME spatial units
spat_units <- terra::vect(file.path(path$geo, "ihme_spatial_units.gpkg")) %>%
  as.data.frame()




################################################################################
#SECTION 2: CLEAN DEATHS AND DALYS
################################################################################

#2.1: Total and risk-attributable burden --------------------------------------

#Use counts for all ages and both sexes combined in each baseline year
check_ihme_download_scope <- function(x){
  stopifnot(setequal(x$population_group_id, 1), setequal(x$measure_id, c(1, 2)),
            setequal(x$sex_id, 3), setequal(x$age_id, 22), setequal(x$metric_id, 1),
            setequal(x$year, years_baseline))
}
check_ihme_download_scope(bb)
check_ihme_download_scope(bb_by_risk)


#Keep the locations and causes in the analysis and ensure the bounds include the point estimate
clean_burden <- function(x){
  x %>%
    filter(location_id %in% spat_units$ihme_loc_id, cause_id %in% health_cause_scope$cause_id) %>%
    transmute(ihme_loc_id = location_id, ihme_loc_name = location_name,
              measure = recode(measure_name, "Deaths" = "deaths",
                               "DALYs (Disability-Adjusted Life Years)" = "dalys", .default = NA_character_),
              cause_id, cause_name, year, risk, value = pmax(val, 0),
              value_low = pmin(pmax(lower, 0), value), value_high = pmax(pmax(upper, 0), value)) %>%
    arrange(ihme_loc_id, measure, cause_id, year, risk)
}


#Use the aggregate diabetes cause to avoid double counting type 2 diabetes
bb <- bb %>%
  mutate(risk = "all") %>%
  clean_burden()


#Use joint ambient and household PM2.5 for all air pollution outcomes except dementia
joint_pm <- health_cause_scope %>% filter(air_pollution, cause_id != 543) %>% pull(cause_id)
bb_by_risk <- bb_by_risk %>%
  filter((rei_name == "Particulate matter pollution" & cause_id %in% joint_pm) |
         (rei_name == "Ambient particulate matter pollution" & cause_id == 543) |
           rei_name == "High temperature") %>%
  mutate(risk = if_else(rei_name == "High temperature", "heat", "air_pollution")) %>%
  clean_burden()


#Check that each location and year has both measures for all expected causes and risks
keys <- c("ihme_loc_id", "ihme_loc_name", "measure", "cause_id", "cause_name", "year")
n_groups <- n_distinct(spat_units$ihme_loc_id) * length(years_baseline) * 2
stopifnot(!anyDuplicated(bb[keys]), !anyDuplicated(bb_by_risk[c(keys, "risk")]),
          nrow(bb) == n_groups * nrow(health_cause_scope),
          nrow(bb_by_risk) == n_groups * nrow(health_cause_risk_scope),
          dplyr::setequal(distinct(bb_by_risk, cause_id, cause_name, risk), health_cause_risk_scope))




################################################################################
#SECTION 3: REMOVE THE BURDEN ATTRIBUTABLE TO AIR POLLUTION AND HEAT
################################################################################

#3.1: Population-attributable fractions (PAFs) --------------------------------

#Adjust the denominator by the change in attributable burden at each uncertainty bound
paf <- bb_by_risk %>%
  left_join(select(bb, all_of(keys), value_total = value), by = keys, relationship = "many-to-one") %>%
  mutate(
    paf_low_denominator = value_total - (value - value_low),
    paf_high_denominator = value_total + (value_high - value),
    paf = ifelse(value_total > 0, value / value_total, 0),
    paf_low = ifelse(paf_low_denominator > 0,
                     value_low / paf_low_denominator, 0),
    paf_high = ifelse(paf_high_denominator > 0,
                      value_high / paf_high_denominator, 0)) %>%
  select(ihme_loc_id, ihme_loc_name, measure, cause_id, cause_name, year, risk, paf, paf_low, paf_high)


#Combine the two marginal PAFs multiplicatively
paf_joint <- paf %>%
  filter(risk == "air_pollution") %>%
  full_join(paf %>% filter(risk == "heat"),
            by = keys) %>%
  mutate(across(c(paf.x:paf_high.x, paf.y:paf_high.y), ~ replace_na(.x, 0)),
         risk = "joint",
         paf = 1 - (1 - paf.x) * (1 - paf.y),
         paf_low = 1 - (1 - paf_low.x) * (1 - paf_low.y),
         paf_high = 1 - (1 - paf_high.x) * (1 - paf_high.y)) %>%
  select(ihme_loc_id:year, risk:paf_high)



#3.2: Risk-deleted deaths and DALYs -------------------------------------------

#Retain the wider of total-burden and PAF uncertainty bounds
bb_rd <- bb %>%
  left_join(paf_joint, by = keys) %>%
  mutate(across(c(paf, paf_low, paf_high), ~ replace_na(.x, 0)),
         risk = "all_excl_airpoll_heat",
         value_rd = value * (1 - paf),
         value_rd_low = pmin(value_low * (1 - paf), value * (1 - paf_high)),
         value_rd_high = pmax(value_high * (1 - paf), value * (1 - paf_low))) %>%
  select(ihme_loc_id:year, risk, value_rd, value_rd_low, value_rd_high)


#Keep positive estimates and bounds for the log-linear downscaling model
stopifnot(all(is.finite(bb_rd$value_rd_low)), all(is.finite(bb_rd$value_rd_high)),
          all(bb_rd$value_rd_low <= bb_rd$value_rd & bb_rd$value_rd <= bb_rd$value_rd_high))
bb_rd <- bb_rd %>%
  filter(if_all(c(value_rd, value_rd_low, value_rd_high), ~ .x > 0))




################################################################################
#SECTION 4: SAVE AND CLOSE
################################################################################

#Save cleaned health data
health_bl_dir <- file.path(path$health, "baseline")
dir_create(health_bl_dir)
saveRDS(bb, file.path(health_bl_dir, "health.rds"))
saveRDS(bb_by_risk, file.path(health_bl_dir, "health_by_risk.rds"))
saveRDS(bb_rd, file.path(health_bl_dir, "health_rd.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nCleaning baseline health data complete."))
