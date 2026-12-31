################################################################################
#NAME:         0402_propagate_uncertainty.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Propagate paired draws of health burdens and intervention impacts
#              across cities, countries and archetypes
#RUNNING TIME: 10-28 hours per scenario for 500 paired draws without checkpoints
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nPropagating uncertainty started."))


#Set the years, pathway and number of paired draws
years <- c(2023, 2030, 2050)
climate <- scenario_choice
n_draws <- draws_choice
draw_ids <- seq_len(n_draws)




################################################################################
#SECTION 2: LOAD AND PREPARE DATA
################################################################################

#2.1: Get model inputs and baseline health ------------------------------------

#Read the fitted models and paired draws
allocation <- readRDS(file.path(path$model, "allocation.rds"))
er_inputs <- readRDS(file.path(path$er, "er_draw_inputs.rds"))


#Check that exposure and risk inputs match the current settings
if(!is.null(er_inputs$input_sources) && er_inputs$input_sources$heat_scenario != scenario_choice){
  stop("Saved excess-risk inputs do not match the active pathway.")
}
if(nrow(er_inputs$draw_choices) != draws_choice || er_inputs$seed != seed_choice){
  stop("Rerun 0204 with the current draws_choice and seed_choice.")
}
if(er_inputs$heat_tail_method != heat_tail_method ||
   er_inputs$heat_extrapolation_interval_c != heat_extrapolation_interval_c){
  stop("Rerun 0204 with the current heat-tail choices.")
}


#Load the functions for excess risks and paired draws
source(file.path(code_dir, "0204_excess_risk_functions.R"), local = TRUE)
source(file.path(code_dir, "0402_uncertainty_functions.R"), local = TRUE)


#Set the baseline and the locations of the exposure files
baseline_year <- max(allocation$baseline_years)
heat_folder <- path$heat
air_folder <- path$air


#Read baseline health totals
health_baseline <- readRDS(file.path(path$health, "baseline/health_rd.rds")) %>%
  filter(year == baseline_year)
risk_baseline <- readRDS(file.path(path$health, "baseline/health_by_risk.rds")) %>%
  filter(year == baseline_year)
cause_baseline <- readRDS(file.path(path$health, "baseline/health.rds")) %>%
  filter(year == baseline_year)


#Keep the allocation for each outcome and the archetype of each city
burden_cache <- new.env(parent = emptyenv())
archetype_file <- file.path(path$cov, "city_archetypes.rds")
archetypes <- readRDS(archetype_file)
blocks <- list()
coverage <- list()



#2.2: Get projected national burdens ------------------------------------------

future_file <- file.path(path$model_future, "allocation_future_inputs.rds")
future_inputs <- if(file.exists(future_file)) readRDS(future_file) else NULL
years_available <- union(baseline_year, unique(future_inputs$target_future$year))
future_health_files <- file.path(path$health_future, c("health_by_risk.rds", "health_anchored.rds"))
if(any(intersect(years, years_available) > baseline_year)){
  risk_future <- readRDS(future_health_files[1])
  cause_future <- readRDS(future_health_files[2])
}


#Read the SSP2-4.5 national inputs only for the paired SSP3-7.0 projections
reference_files <- character()
if(scenario_choice == "ssp370" && any(intersect(years, years_available) > baseline_year)){
  if(!"population_ratio" %in% names(cause_future)){
    stop("Rerun 0303 and 0304 for SSP3-7.0 with the SSP2-4.5 risk-deleted reference.")
  }
  reference_files <- c(file.path(path$health, "future", "ssp245", c("health_anchored.rds", "health_by_risk.rds")),
                       file.path(path$model, "ssp245", "allocation_future_inputs.rds"),
                       file.path(path$rr, "ssp245", "er_country.rds"), file.path(path$er, "er_country.rds"))
  reference_targets <- readRDS(reference_files[3])$target_future
  reference <- list(cause = readRDS(reference_files[1]), risk = readRDS(reference_files[2]),
                    parents = lapply(split(reference_targets$national_ihme_loc_id, reference_targets$year), unique))
  rm(reference_targets)


  #Compare the two trends relative to 2023, retaining the additive rule in 0303 for zero baseline ER
  get_trend <- function(file){
    readRDS(file) %>%
      group_by(ihme_loc_id, cause_id, risk) %>%
      mutate(base = excess_rr[year == baseline_year]) %>%
      ungroup() %>%
      select(ihme_loc_id, cause_id, risk, year, excess_rr, base)
  }
  reference$change <- get_trend(reference_files[5]) %>%
    left_join(get_trend(reference_files[4]), by = c("ihme_loc_id", "cause_id", "risk", "year"),
              suffix = c("", "_ref"), relationship = "one-to-one") %>%
    mutate(multiplier = if_else(base > 0 & base_ref > 0 & excess_rr_ref > 0,
                                (excess_rr / base) / (excess_rr_ref / base_ref), 1),
           addition = if_else(base == 0 & base_ref == 0, excess_rr - excess_rr_ref, 0),
           emerging = base > 0 & excess_rr_ref == 0 & excess_rr > 0)
  if(anyNA(reference$change) || any((reference$change$base == 0) != (reference$change$base_ref == 0))){
    stop("Check the common 2023 excess-risk coverage in both pathways.")
  }
}



#2.3: Identify completed draws ------------------------------------------------

#Include each model-specific heat file in the checkpoint signature
heat_index_file <- file.path(heat_folder, "temp_city_frag_adapt_by_model.rds")
heat_index <- if(file.exists(heat_index_file)) readRDS(heat_index_file) else NULL
checkpoint_signatures <- uncertainty_checkpoint_signatures(
  list(scenarios = climate, years = years, seed = seed_choice, draws = n_draws,
       causes = health_cause_risk_scope, models = model_choices$model,
       heat_tail = heat_tail_method, heat_interval = heat_extrapolation_interval_c,
       rng = RNGkind(), r_version = getRversion()),
  c(file.path(path$model, "allocation.rds"), file.path(path$er, "er_draw_inputs.rds"),
    file.path(path$health, "baseline", c("health_rd.rds", "health_by_risk.rds", "health.rds")),
    archetype_file, future_file, future_health_files, reference_files,
    file.path(heat_folder, c("temp_city_frag.rds", "temp_noncity.rds", "heat_scenarios.rds")),
    heat_index_file, heat_index$file,
    file.path(air_folder, c("air_city_frag.rds", "air_noncity.rds", "air_scenarios.rds",
                           "air_city_frag_adapt.rds", "air_household_exposure.rds",
                           "air_household_scenarios.rds"))),
  file.path(code_dir, c("0402_propagate_uncertainty.R", "0402_uncertainty_functions.R",
                        "0204_excess_risk_functions.R")))




################################################################################
#SECTION 3: CALCULATE PAIRED DRAWS
################################################################################

#3.1: Get health burdens for one risk and year --------------------------------

#Keep incomplete draws separate until all causes have been added
calculate_year <- function(risk_name, year_value, causes, block_folder, unadapted, manifest,
                           household = NULL, household_scenarios = NULL){
  dir_create(block_folder)
  checkpoint_prefix <- tempfile("cp-", tmpdir = block_folder)
  pending_city_files <- character()
  on.exit({
    if(!is.null(checkpoint_prefix) && !file.exists(paste0(checkpoint_prefix, ".ok"))){
      unlink(c(pending_city_files, paste0(checkpoint_prefix, ".rds")))
    }
  }, add = TRUE)
  result_list <- list()
  country_results <- new.env(parent = emptyenv())
  archetype_results <- new.env(parent = emptyenv())
  city_results <- list()
  bounded_draws <- tested_draws <- 0


  #Get the exposure distributions for each available intervention
  pathway <- if(year_value == baseline_year) "shared" else climate
  targets <- get_burden("deaths", causes[1], year_value, pathway)$targets
  cases <- tibble(source_variant = "reference", adapt_scenario = "no_adapt",
    intervention = "none", ambition = 0, tree_variant = "none", roof_coefficient = 0)
  exposure <- if(risk_name == "heat"){
    get_heat_weights(unadapted, targets, er_inputs, year_value, manifest, cases)
  } else {
    get_air_weights(unadapted, targets, er_inputs, year_value, manifest, cases,
                    household, household_scenarios)
  }
  cases <- exposure$cases


  #Match burden and exposure by cause
  risk_health <- if(year_value == baseline_year) risk_baseline else filter(risk_future, year == year_value)
  cause_health <- if(year_value == baseline_year) cause_baseline else cause_future %>% filter(year == year_value)


  #Match each city to its country and archetype
  city <- targets$target_type == "city_frag"
  city_ids <- as.character(targets$city_id[city])
  country_ids <- as.character(targets$country_id[city])
  archetype_ids <- archetypes$archetype[match(city_ids, as.character(archetypes$city_id))]
  if(anyNA(city_ids) || anyNA(country_ids) || any(country_ids == "") || anyNA(archetype_ids)){
    stop("Missing city, country or archetype.")
  }
  country_variant <- if(risk_name == "heat") main_source_variants[["heat"]] else
    unique(manifest$source_variant[manifest$main_specification])


  #Apply the joint exposure to all air pollution outcomes except dementia
  for(cause in causes){
    bases <- if(risk_name == "air_pollution" && cause != 543) exposure$joint else exposure$ambient
    er <- get_excess_risk(bases, risk_name, cause, er_inputs, targets)


    #Calibrate all interventions to the same sampled national burden
    for(measure_name in c("deaths", "dalys")){
      allocated <- get_burden(measure_name, cause, year_value, pathway)
      if(!identical(allocated$targets$target_id, targets$target_id)){
        stop("Uncertainty outcomes contain different allocation targets.")
      }
      adjustment <- calibrate_burden(allocated, er, risk_health, cause_health, measure_name,
                                     cause, year_value, risk_name)
      bounded_draws <- bounded_draws + adjustment$bounded
      tested_draws <- tested_draws + adjustment$tested


      #Compare each intervention with the same draw without adaptation
      for(k in seq_along(bases)){
        city_value <- (ifelse(adjustment$zero, allocated$burden, allocated$burden * er[[k]]) *
                         adjustment$factor)[city, , drop = FALSE]
        value <- colSums(city_value)
        if(k == 1) base_total <- value
        current <- cases[k, ]
        result_list[[length(result_list) + 1L]] <- current %>% slice(rep(1, n_draws)) %>%
          mutate(draw = draw_ids, cause_id = cause, measure = measure_name, risk = risk_name,
                 year = year_value, climate_scenario = pathway, value = value,
                 avoided = if(k == 1) NA_real_ else base_total - value)


        #Sum the main specifications by country and city archetype
        if(k > 1 && (!current$source_variant %in% country_variant ||
                     !current$adapt_scenario %in% c("adapt_low", "adapt_med", "adapt_high"))) next
        key <- paste(measure_name, risk_name, climate, year_value,
                     current$source_variant, current$adapt_scenario, sep = "__")
        info <- list(measure = measure_name, risk = risk_name, climate_scenario = pathway,
                     year = year_value, source_variant = current$source_variant,
                     adapt_scenario = current$adapt_scenario,
                     cause_ids = c(country_results[[key]]$cause_ids, cause))
        country_results[[key]] <- c(info, list(value = add_causes(
          city_value, country_ids, country_results[[key]], cause)))
        archetype_results[[key]] <- c(info, list(value = add_causes(
          city_value, archetype_ids, archetype_results[[key]], cause)))


        #Keep city draws on disk for the paired summaries and healthcare savings
        if(k > 1 && current$source_variant != main_source_variants[[risk_name]]) next
        previous <- city_results[[key]]
        if(is.null(previous)){
          city_file <- paste0(checkpoint_prefix, "-", length(city_results) + 1L, ".rds")
          pending_city_files <- c(pending_city_files, city_file)
        } else {
          city_file <- file.path(block_folder, previous$file)
          previous$value <- readRDS(city_file)
        }
        saveRDS(add_causes(city_value, city_ids, previous, cause), city_file, compress = FALSE)
        city_results[[key]] <- c(info, list(file = basename(city_file)))
        previous <- NULL
      }
    }
  }


  #Mark this year as complete and return the location of each city file
  checkpoint <- list(signature = checkpoint_signatures[1L],
    totals = bind_rows(result_list), country_totals = as.list(country_results),
    archetype_matrices = as.list(archetype_results), city_results = city_results,
    bounded_draws = bounded_draws, tested_draws = tested_draws,
    coverage = tibble(climate_scenario = climate, year = year_value,
      risk = risk_name, status = paste(nrow(cases) - 1, "adapted cases calculated")))
  save_uncertainty_checkpoint(checkpoint, checkpoint_prefix)
  checkpoint$city_results <- lapply(checkpoint$city_results, function(result){
    result$file <- file.path(block_folder, result$file)
    result
  })
  checkpoint
}



#3.2: Run the remaining years for heat and air pollution ----------------------

#Get the exposure files for each risk
for(risk_name in c("heat", "air_pollution")){
  folder <- if(risk_name == "heat") heat_folder else air_folder
  exposure_names <- if(risk_name == "heat") c("temp_city_frag.rds", "temp_noncity.rds") else
    c("air_city_frag.rds", "air_noncity.rds")
  if(!all(file.exists(file.path(folder, exposure_names)))){
    coverage[[length(coverage) + 1L]] <- tibble(climate_scenario = climate, year = NA_real_,
      risk = risk_name, status = "Awaiting saved exposure distributions")
    next
  }
  unadapted <- NULL
  household <- household_scenarios <- NULL
  causes <- health_cause_risk_scope %>% filter(risk == risk_name) %>% pull(cause_id)


  #Reuse existing draws for completed years
  for(year_value in intersect(years, years_available)){
    block_folder <- file.path(path$uncertainty, paste(climate, risk_name, year_value, sep = "_"))
    checkpoint <- read_uncertainty_checkpoint(block_folder, checkpoint_signatures)
    if(!is.null(checkpoint)){
      cat("\nResuming from checkpoint: ", climate, ", ", risk_name, ", ", year_value, ".\n", sep = "")
    } else {
      cat("\nUncertainty: ", climate, ", ", risk_name, ", ", year_value, ".\n", sep = "")


      #Read the distributions once for each risk
      if(is.null(unadapted)){
        unadapted <- bind_rows(readRDS(file.path(folder, exposure_names[1])) %>%
          mutate(target_id = paste0("city_frag_", fragment_id)),
          readRDS(file.path(folder, exposure_names[2])) %>%
            mutate(target_id = paste0("noncity_", ihme_loc_id)))
        manifest_file <- file.path(folder, if(risk_name == "heat") "heat_scenarios.rds" else "air_scenarios.rds")
        manifest <- if(file.exists(manifest_file)) readRDS(manifest_file) else tibble()
        if(risk_name == "air_pollution"){
          household <- readRDS(file.path(air_folder, "air_household_exposure.rds"))
          household_scenarios <- readRDS(file.path(air_folder, "air_household_scenarios.rds"))
        }
      }


      #Calculate all causes and interventions for this year
      checkpoint <- calculate_year(risk_name, year_value, causes, block_folder, unadapted,
                                   manifest, household, household_scenarios)
      gc()
    }
    blocks[[length(blocks) + 1L]] <- checkpoint
    coverage[[length(coverage) + 1L]] <- checkpoint$coverage
  }


  #Record any years for which the projections are still missing
  missing_years <- setdiff(years, years_available)
  if(length(missing_years) > 0) coverage[[length(coverage) + 1L]] <- tibble(
    climate_scenario = climate, year = missing_years, risk = risk_name,
    status = "Awaiting allocation_future_inputs.rds from 0304")
  rm(unadapted)
  gc()
}




################################################################################
#SECTION 4: AGGREGATE RESULTS
################################################################################

#4.1: Get global estimates and uncertainty intervals --------------------------

#Sum causes within each draw
if(length(blocks) == 0) stop("No complete uncertainty inputs are available.")
totals <- bind_rows(lapply(blocks, `[[`, "totals")) %>% group_by(draw, measure, risk, climate_scenario, year,
  source_variant, adapt_scenario, intervention, ambition, tree_variant, roof_coefficient) %>%
  summarise(value = sum(value), avoided = if(all(is.na(avoided))) NA_real_ else sum(avoided),
    n_causes = n_distinct(cause_id), .groups = "drop")
expected <- health_cause_risk_scope %>% count(risk, name = "expected_causes")
if(any(totals$n_causes != expected$expected_causes[match(totals$risk, expected$risk)])){
  stop("Incomplete cause totals.")
}


#Get intervals for health burdens and avoided deaths and DALYs
summary <- bind_rows(totals %>% filter(adapt_scenario == "no_adapt") %>%
    mutate(outcome = "allocated", estimate = value),
  totals %>% filter(adapt_scenario != "no_adapt") %>% mutate(outcome = "avoided", estimate = avoided)) %>%
  group_by(measure, risk, climate_scenario, year, source_variant, adapt_scenario,
    intervention, ambition, tree_variant, roof_coefficient, outcome) %>%
  summarise(draw_statistics(estimate), .groups = "drop")
coverage <- bind_rows(coverage)



#4.2: Get country, archetype and city estimates -------------------------------

#Confirm that group totals reconcile to the same draws used by the main table
country_totals <- do.call(c, lapply(blocks, `[[`, "country_totals"))
archetype_matrices <- do.call(c, lapply(blocks, `[[`, "archetype_matrices"))
city_results <- do.call(c, lapply(blocks, `[[`, "city_results"))
bounded_draws <- sum(vapply(blocks, `[[`, numeric(1), "bounded_draws"))
tested_draws <- sum(vapply(blocks, `[[`, numeric(1), "tested_draws"))
for(group_result in c(country_totals, archetype_matrices, city_results)){
  if(is.null(group_result$value)) group_result$value <- readRDS(group_result$file)
  expected_causes <- health_cause_risk_scope %>% filter(risk == group_result$risk) %>% pull(cause_id)
  draw_totals <- totals %>%
    filter(measure == group_result$measure, risk == group_result$risk,
           climate_scenario == group_result$climate_scenario, year == group_result$year,
           source_variant == group_result$source_variant, adapt_scenario == group_result$adapt_scenario) %>%
    arrange(draw)
  if(!setequal(group_result$cause_ids, expected_causes) ||
     !identical(as.character(draw_totals$draw), colnames(group_result$value)) ||
     !isTRUE(all.equal(unname(colSums(group_result$value)), draw_totals$value, tolerance = 1e-10))){
    stop("Grouped uncertainty draws do not reconcile to the complete city totals.")
  }
}


#Retain only compact archetype draws
archetype_totals <- bind_rows(lapply(archetype_matrices, function(x){
  as.data.frame(as.table(x$value), stringsAsFactors = FALSE) %>%
    setNames(c("archetype", "draw", "value")) %>%
    mutate(draw = as.integer(draw), measure = x$measure, risk = x$risk,
           climate_scenario = x$climate_scenario, year = x$year,
           source_variant = x$source_variant, adapt_scenario = x$adapt_scenario)
}))


#Summarise the paired draws for individual cities
city_summary <- map_dfr(c(names(main_source_variants), "cumulative"), function(risk_name){
  variants <- if(risk_name == "cumulative") main_source_variants else main_source_variants[risk_name]
  estimates <- summarise_country_health_draws(city_results, climate, variants, baseline_year,
                                             group_var = "city_id", available_only = TRUE)
  if(!nrow(estimates)) return(NULL)
  estimates %>%
    mutate(risk = risk_name, climate_scenario = if_else(year == baseline_year, "shared", climate))
}) %>%
  distinct() %>%
  mutate(city_id = as.integer(city_id)) %>%
  left_join(archetypes %>% select(city_id, city_name, country_id, archetype), by = "city_id")




################################################################################
#SECTION 5: SAVE AND CLOSE
################################################################################

#Save the draws and intervals used in 0403 and 0501
saveRDS(list(totals = totals, country_totals = country_totals,
  archetype_totals = archetype_totals, archetypes = archetypes, city_summary = city_summary,
  summary = summary, coverage = coverage,
  seed = seed_choice, draw_choices = er_inputs$draw_choices,
  health_draws_bounded = bounded_draws, health_draws_tested = tested_draws,
  scope = "All modelled cities; causes summed within each draw",
  assumptions = c("Asymmetric sampling from reported health bounds, using the central estimate as the median",
    if(scenario_choice == "ssp370")
      "Paired SSP2-4.5 cause and risk draws adjusted for national population and both excess-risk trends" else
      "Separately sampled risk-attributed burdens bounded by their matching cause totals",
    "Ensemble-mean exposures; climate pathways and cooling methods reported separately",
    "National health calibration uses the selected climate pathway's projected risk totals")),
  final_file("uncertainty_city_totals"))


#Remove data that is no longer needed
clean_workspace()


#Display completion message
cat(green("\nPropagating uncertainty complete."))
