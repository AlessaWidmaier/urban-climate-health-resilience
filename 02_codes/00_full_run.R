################################################################################
#NAME:         00_full_run.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Prepare shared inputs, model one or both climate scenarios and
#              produce the paper exhibits
#RUNNING TIME: 7-24 days for both scenarios from scratch with local inputs,
#              including one baseline model fit and 500 draws per scenario
################################################################################




################################################################################
#SETUP 1: INITIATE
################################################################################

#1.1: Prepare for analysis -----------------------------------------------------

#Clear environment
cat("\014")
rm(list = ls())
gc()



#1.2: Load required packages ---------------------------------------------------

#Keep packages called with :: separate to avoid masking other functions
packages <- c("tidyverse", "readxl", "writexl", "janitor", "terra", "sf", "tidyterra",
              "exactextractr", "data.table", "crayon", "lubridate", "countrycode",
              "stringi", "glue", "fs", "curl", "MCMCglmm", "coda", "spatstat.geom")
required_packages <- c(packages, "ncdf4", "openxlsx", "Matrix", "scales")


#Install missing packages and load the workflow packages
missing_packages <- setdiff(required_packages, basename(find.package(required_packages, quiet = TRUE)))
if(length(missing_packages) > 0) install.packages(missing_packages)
suppressMessages(suppressWarnings(invisible(lapply(packages, library, character.only = TRUE))))
rm(packages, required_packages, missing_packages)


#Set global options
options(scipen = 999, dplyr.summarise.inform = FALSE, readr.show_col_types = FALSE, warn = 0)
terra::terraOptions(progress = 1)



#1.3: Define workflow functions ------------------------------------------------

#Clear intermediate objects after each script
clean_workspace <- function(){
  rm(list = setdiff(ls(envir = .GlobalEnv), workflow_objects), envir = .GlobalEnv)
  invisible(gc())
}


#Keep shared inputs together and separate scenario-specific calculations
get_paths <- function(climate){
  interim <- "01_data/02_interim"

  list(raw = "01_data/01_raw",
       geo = file.path(interim, "01_geographies"),
       health = file.path(interim, "02_health"),
       health_future = file.path(interim, "02_health", "future", climate),
       model = file.path(interim, "02_health", "models"),
       model_future = file.path(interim, "02_health", "models", climate),
       uncertainty = file.path(interim, "02_health", "uncertainty"),
       cov = file.path(interim, "03_covariates", "baseline"),
       cov_future = file.path(interim, "03_covariates", "future", climate),
       air = file.path(interim, "04_airpoll", climate),
       heat = file.path(interim, "05_heat", climate),
       rr = file.path(interim, "06_rr"),
       er = file.path(interim, "06_rr", climate),
       adapt = file.path(interim, "07_adapt"),
       final = "01_data/03_final")
}


#Identify the climate scenario in each final model filename
final_file <- function(name, climate = scenario_choice){
  file.path(path$final, paste0(name, "_", climate, ".rds"))
}


#Use WorldPop through 2030 for SSP2 and switch to SSP3 projections in 2030
population_raster_path <- function(year, climate = scenario_choice){
  population_dir <- file.path(path$raw, "03_covariates", "population_count")
  population_pathway <- pathways[[climate]]
  use_ssp_snapshot <- year > 2030 || (climate == "ssp370" && year == 2030)
  raster_path <- if(!use_ssp_snapshot){
    file.path(population_dir, paste0("global_pop_", year, "_CN_1km_R2025A_UA_v1.tif"))
  } else {
    file.path(population_dir, paste0("FuturePop_", population_pathway, "_1km_v0_2"),
              paste0("FuturePop_", population_pathway, "_", year, "_1km_v0_2.tif"))
  }
  if(!file.exists(raster_path)) stop("Population raster not found: ", raster_path)
  raster_path
}




################################################################################
#SETUP 2: MODEL RUN CHOICES
################################################################################

#2.1: Select climate scenarios and project folders ------------------------------

#Choose "ssp245", "ssp370" or "both". A new analysis needs SSP2-4.5 first
scenario_choice <- "both"
pathways <- c(ssp245 = "SSP2", ssp370 = "SSP3")
if(length(scenario_choice) != 1L || !scenario_choice %in% c(names(pathways), "both")){
  stop("Choose ssp245, ssp370 or both.")
}
run_both <- scenario_choice == "both"


#Set up the first scenario so individual scripts can also be run after setup
code_dir <- "02_codes"
if(run_both) scenario_choice <- "ssp245"
socioeconomic_pathway <- pathways[[scenario_choice]]
path <- get_paths(scenario_choice)
if(!dir.exists(path$raw)) stop("Run 00_full_run.R from the project root.")
dir_create(unname(unlist(path)))


#Check the reference inputs before starting a separate SSP3-7.0 run
if(scenario_choice == "ssp370"){
  reference <- get_paths("ssp245")
  reference_files <- c(file.path(reference$cov_future, c("cov_city_frag_future.rds", "cov_noncity_future.rds")),
                       file.path(reference$health_future, c("health_rd.rds", "health_anchored.rds", "health_by_risk.rds")),
                       file.path(reference$model_future, "allocation_future_inputs.rds"),
                       file.path(reference$er, "er_country.rds"))
  if(!all(file.exists(reference_files))) stop("Run SSP2-4.5 first or select both scenarios.")
  rm(reference, reference_files)
}



#2.2: Define high-level model choices ------------------------------------------

#Choose coordinate reference system, number of paired draws and random seed
crs_choice <- "EPSG:4326"
draws_choice <- 500
seed_choice <- 1234
set.seed(seed_choice)


#Include 2024 for the first year of intervention rollout
years_baseline <- 2019:2023
years_projection <- c(2030, 2050)
years_future <- c(2024, years_projection)


#Use the same baseline and five-year exposure periods for both risks
heat_baseline_year <- airpoll_baseline_year <- as.numeric(max(years_baseline))
heat_baseline_years <- airpoll_baseline_years <- years_baseline
heat_slice_offsets <- airpoll_slice_offsets <- -2:2
years_heat <- years_airpoll <- c(heat_baseline_year, years_projection)


#Define the mutually exclusive GBD causes modelled for either environmental risk
health_cause_scope <- tribble(
  ~cause_id, ~cause_name,                                      ~air_pollution, ~heat,
  322,       "Lower respiratory infections",                  TRUE,           TRUE,
  426,       "Tracheal, bronchus, and lung cancer",            TRUE,           FALSE,
  493,       "Ischemic heart disease",                         TRUE,           TRUE,
  494,       "Stroke",                                         TRUE,           TRUE,
  498,       "Hypertensive heart disease",                     FALSE,          TRUE,
  499,       "Cardiomyopathy and myocarditis",                 FALSE,          TRUE,
  509,       "Chronic obstructive pulmonary disease",          TRUE,           TRUE,
  543,       "Alzheimer's disease and other dementias",        TRUE,           FALSE,
  587,       "Diabetes mellitus",                              TRUE,           TRUE,
  589,       "Chronic kidney disease",                         FALSE,          TRUE,
  689,       "Road injuries",                                  FALSE,          TRUE,
  695,       "Other transport injuries",                       FALSE,          TRUE,
  698,       "Drowning",                                       FALSE,          TRUE,
  704,       "Exposure to mechanical forces",                  FALSE,          TRUE,
  709,       "Animal contact",                                 FALSE,          TRUE,
  716,       "Other unintentional injuries",                   FALSE,          TRUE,
  718,       "Self-harm",                                      FALSE,          TRUE,
  724,       "Interpersonal violence",                         FALSE,          TRUE,
  729,       "Exposure to forces of nature",                   FALSE,          TRUE)


#Create the corresponding cause-risk pairs used to validate every model stage
health_cause_risk_scope <- health_cause_scope %>%
  pivot_longer(c(air_pollution, heat), names_to = "risk", values_to = "included") %>%
  filter(included) %>%
  select(cause_id, cause_name, risk) %>%
  arrange(risk, cause_id)



#2.3: Define climate models and heat risk assumptions --------------------------

#Choose how to treat temperatures above the heat exposure-response curves
heat_tail_method <- "extrapolate"                                               #Options are: "extrapolate" (linear log-RR) or "cap" (constant at curve endpoint)
heat_extrapolation_interval_c <- 1                                              #Interval used to estimate the final log-RR slope


#Choose temperature-data scenarios and five-model ensemble
model_choices <- list(model = c("ACCESS-CM2", "CanESM5", "MPI-ESM1-2-HR", "MRI-ESM2-0", "NorESM2-MM"),
                      climate_variant = rep("r1i1p1f1", 5),
                      grid = rep("gn", 5))
variable <- "tas"


#Choose air-pollution-data ensemble
airpoll_model_choices <- list(
  model = c("GFDL-ESM4", "GISS-E2-1-G", "MRI-ESM2-0", "NorESM2-LM", "MIROC6"),
  climate_variant = c("r1i1p1f1", "r1i1p3f1", "r1i1p1f1", "r1i1p1f1", "r1i1p1f1"),
  grid = c("gr1", "gn", "gn", "gn", "gn"),
  calendar = c("noleap", "365_day", "proleptic_gregorian", "noleap", "gregorian"))
airpoll_variable <- "mmrpm2p5"



#2.4: Define air pollution interventions ---------------------------------------

#Apply low, medium and high shares of the maximum potential from 2024
airpoll_policy_start_year <- min(years_future)
airpoll_scale_factors <- c(low = 0.25, med = 0.50, high = 1.00)


#Use household exposure reductions as proxies for outdoor emission reductions
cooking_effect_factors <- c(low = 0.50, med = 0.65, high = 0.85)
cooking_ambient_effect_factors <- cooking_effect_factors
cooking_outdoor_escape_fraction <- 0.60



#2.5: Define heat interventions ------------------------------------------------

#Apply fully mature planting and cool roofs from 2024
heat_policy_start_year <- min(years_future)
heat_scale_factors <- c(low = 0.25, med = 0.50, high = 1.00)


#Set the McDonald cooling estimate, Krayenhoff coefficient and Zhao conversion
tree_max_cool_popweight <- 0.295 - 0.151
tree_krayenhoff_coefficient <- 0.3
zhao_global_surface_to_air_factor <- 0.25


#Set target roof albedo and afternoon cooling per 0.10 increase in neighbourhood albedo
roof_albedo_target <- 0.55
roof_cooling_coefficients <- c(low = 0.2, med = 0.4, high = 0.6)


#Convert afternoon cooling to daily mean cooling and set temperature bin width
heat_day_to_mean_factor <- 0.5
heat_bucket_width <- 0.1


#Retain the setup objects between scripts
workflow_objects <- c(ls(), "workflow_objects")




################################################################################
#SECTION 01: PREPARE GEOGRAPHY AND COVARIATES
################################################################################

#Display starting message
cat(green("\n\nFull model run started."))


#01.1: Define geographical units ----------------------------------------------

source(file.path(code_dir, "0101_clean_geographies.R"))



#01.2: Prepare baseline and future covariates ----------------------------------

source(file.path(code_dir, "0102_clean_covariates_baseline.R"))
source(file.path(code_dir, "0103_clean_covariates_future.R"))




################################################################################
#SECTION 02: PREPARE EXPOSURE AND EXCESS RISK
################################################################################

#02.1: Define air pollution interventions and estimate exposure ----------------

source(file.path(code_dir, "0201a_define_airpoll_adapt_transport.R"))
source(file.path(code_dir, "0201b_define_airpoll_adapt_cooking.R"))
source(file.path(code_dir, "0201c_clean_airpoll_ambient.R"))
source(file.path(code_dir, "0201d_clean_airpoll_indoor.R"))



#02.2: Define heat interventions and estimate exposure -------------------------

source(file.path(code_dir, "0202a_define_heat_adapt_trees.R"))
source(file.path(code_dir, "0202b_define_heat_adapt_roofs.R"))
source(file.path(code_dir, "0202c_clean_heat.R"))



#02.3: Prepare relative risk curves and calculate excess risks -----------------

source(file.path(code_dir, "0203_clean_rel_risk.R"))
source(file.path(code_dir, "0204_get_excess_risk.R"))




################################################################################
#SECTION 03: ESTIMATE BASELINE AND FUTURE HEALTH BURDENS
################################################################################

#03.1: Estimate baseline health burdens ----------------------------------------

source(file.path(code_dir, "0301_clean_health_baseline.R"))
source(file.path(code_dir, "0302_downscale_health_baseline.R"))



#03.2: Project future health burdens -------------------------------------------

source(file.path(code_dir, "0303_clean_health_future.R"))
source(file.path(code_dir, "0304_downscale_health_future.R"))




################################################################################
#SECTION 04: COMPUTE HEALTH BURDENS AND CO-IMPACTS
################################################################################

#04.1: Calculate trajectories, paired draws and co-benefits --------------------

source(file.path(code_dir, "0401_compute_trajectories.R"))
source(file.path(code_dir, "0402_propagate_uncertainty.R"))
source(file.path(code_dir, "0403_compute_coimpacts.R"))



#04.2: Repeat the scenario-specific steps for SSP3-7.0 -------------------------

#Reuse the baseline model and the SSP2-4.5 reference projections
if(run_both){
  scenario_choice <- "ssp370"
  socioeconomic_pathway <- pathways[[scenario_choice]]
  path <- get_paths(scenario_choice)
  dir_create(unname(unlist(path)))


  #Project population, income and exposure
  source(file.path(code_dir, "0103_clean_covariates_future.R"))
  source(file.path(code_dir, "0201c_clean_airpoll_ambient.R"))
  source(file.path(code_dir, "0201d_clean_airpoll_indoor.R"))
  source(file.path(code_dir, "0202c_clean_heat.R"))
  source(file.path(code_dir, "0204_get_excess_risk.R"))


  #Project health burdens and calculate co-benefits
  source(file.path(code_dir, "0303_clean_health_future.R"))
  source(file.path(code_dir, "0304_downscale_health_future.R"))
  source(file.path(code_dir, "0401_compute_trajectories.R"))
  source(file.path(code_dir, "0402_propagate_uncertainty.R"))
  source(file.path(code_dir, "0403_compute_coimpacts.R"))
}




################################################################################
#SECTION 05: PRODUCE THE PAPER EXHIBITS
################################################################################

#05.1: Prepare the main exhibits once both scenarios are available -------------

#For a single scenario, check that the other projection has already been saved
other_scenario <- if(scenario_choice == "ssp245") "ssp370" else "ssp245"
exhibit_inputs <- c("uncertainty_city_totals", "climate_health_trajectories",
                    "coimpact_trajectories", "healthcare_savings_summary")
if(run_both || all(file.exists(final_file(exhibit_inputs, other_scenario)))){
  source(file.path(code_dir, "0501_main_exhibits.R"))
} else {
  message("Run 0501 once results for both scenarios are available.")
}



#05.2: Prepare the 2023 vulnerability matrix -----------------------------------

source(file.path(code_dir, "0502_vulnerability_matrix.R"))


#Display completion message
cat(green("\nFull model run complete."))
