################################################################################
#NAME:         0304_downscale_health_future.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Allocate projected national deaths and DALYs using the fitted
#              baseline models and future city boundaries
#RUNNING TIME: 8-60 min per scenario
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nDownscaling future health burden started."))




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Read in future health data -----------------------------------------------

#Read future and baseline risk-deleted health data
health_future <- readRDS(file.path(path$health_future, "health_rd.rds"))
health_ihme <- readRDS(file.path(path$health, "baseline/health_rd.rds"))



#2.2: Read in covariate data ---------------------------------------------------

#Read anchor covariates
cov_city_frag <- readRDS(file.path(path$cov, "cov_city_frag_anchor.rds"))
cov_noncities <- readRDS(file.path(path$cov, "cov_noncity_anchor.rds"))


#Read future covariates and retain only the years selected for the current run
cov_city_frag_future <- readRDS(file.path(path$cov_future, "cov_city_frag_future.rds")) %>%
  filter(year %in% years_future)
cov_noncities_future <- readRDS(file.path(path$cov_future, "cov_noncity_future.rds")) %>%
  filter(year %in% years_future)



#2.3: Read in fitted allocation models and IHME hierarchy ----------------------

#Read fitted allocation models
allocation_model_bundle <- readRDS(file.path(path$model, "allocation.rds"))


#Read and tidy the IHME location hierarchy
ihme_locations <- read_excel(file.path(path$raw, "01_geographies/IHME_hierarchies/IHME_hierarchies.xlsx"),
                             sheet = "All Location Hierarchies") %>%
  filter(`Location Set Version ID` == 1511) %>%
  select(c(ihme_loc_id = 2, parent_loc_id = 4, admin_level = 5)) %>%
  mutate(ihme_loc_id = as.character(ihme_loc_id), parent_loc_id = as.character(parent_loc_id))


#Confirm that IHME location identifiers are unique
if(anyDuplicated(ihme_locations$ihme_loc_id)){
  stop("The selected IHME hierarchy contains duplicate location IDs.")
}




################################################################################
#SECTION 3: TIDY DATA
################################################################################

#3.1: Baseline model coefficients and standardisation -------------------------

#Use the same predictors and reference years as in 0302
outcome_models <- allocation_model_bundle$outcome_models
base_predictors <- allocation_model_bundle$base_predictors
model_predictors <- allocation_model_bundle$model_predictors
z_predictors <- allocation_model_bundle$z_predictors
predictor_means <- allocation_model_bundle$predictor_means
predictor_sds <- allocation_model_bundle$predictor_sds
baseline_years <- allocation_model_bundle$baseline_years
anchor_year <- max(baseline_years)



#3.2: Change covariates to wide format -----------------------------------------

#Define function to reshape and transform covariates
cov_to_wide <- function(x){
  x %>%
    pivot_wider(names_from = variable, values_from = value) %>%
    rename(gdp_pc = `gdp/capita`,
           travel_time = hc_travel_time_popweight) %>%
    mutate(share_u5 = if_else(pop > 0, pop_u5 / pop, NA_real_),
           share_o65 = if_else(pop > 0, pop_o65 / pop, NA_real_),
           log_gdp_pc = log1p(gdp_pc),
           log_travel_time = log1p(travel_time), log_pop_dens = log1p(pop_dens))
}


#Keep positive populations and exclude fragments without a populated 2023 anchor
city_anchor <- cov_to_wide(cov_city_frag)
valid_city_fragments <- city_anchor %>%
  filter(year == anchor_year, is.finite(pop), pop > 0) %>%
  distinct(fragment_id)


#Match the 2023 population and covariates to each future boundary
get_targets <- function(city, other){
  fragments <- city %>%
    semi_join(valid_city_fragments, by = "fragment_id") %>%
    filter(pop > 0) %>%
    mutate(target_type = "city_frag", target_id = paste0("city_frag_", fragment_id))
  noncity <- other %>%
    filter(pop > 0) %>%
    mutate(target_type = "noncity", target_id = paste0("noncity_", ihme_loc_id, "_", boundary_year))
  bind_rows(fragments, noncity) %>% mutate(ihme_loc_id = as.character(ihme_loc_id))
}
target_anchor_all <- get_targets(city_anchor, cov_to_wide(cov_noncities))
target_anchor <- filter(target_anchor_all, year == anchor_year)
target_future <- get_targets(cov_to_wide(cov_city_frag_future), cov_to_wide(cov_noncities_future))
future_years <- sort(unique(target_future$year))
stopifnot(all(future_years > anchor_year))



#3.3: Link IHME units to countries --------------------------------------------

#Define function to move up the IHME hierarchy until reaching the national level
get_national_parent <- function(location_ids){
  vapply(location_ids, function(location_id){
    current_id <- as.character(location_id)
    visited_ids <- character()
    current_location <- ihme_locations %>% filter(ihme_loc_id == current_id)
    while(nrow(current_location) == 1 && current_location$admin_level[1] > 3){
      if(current_id %in% visited_ids){
        return(NA_character_)
      }
      visited_ids <- c(visited_ids, current_id)
      current_id <- current_location$parent_loc_id[1]
      current_location <- ihme_locations %>% filter(ihme_loc_id == current_id)
    }
    if(nrow(current_location) != 1 || current_location$admin_level[1] != 3){
      return(NA_character_)
    }
    current_id
  }, character(1))
}


#Match granular target units to national IHME parents
target_parent_map <- tibble(
  ihme_loc_id = unique(c(target_anchor$ihme_loc_id, target_future$ihme_loc_id))) %>%
  mutate(national_ihme_loc_id = get_national_parent(ihme_loc_id))
if(any(is.na(target_parent_map$national_ihme_loc_id))){
  stop("Some granular IHME units cannot be matched to a national IHME parent.")
}


#Append national IHME parents to anchor and future targets
target_anchor <- target_anchor %>%
  left_join(target_parent_map, by = c("ihme_loc_id"))
target_future <- target_future %>%
  left_join(target_parent_map, by = c("ihme_loc_id"))



#3.4: Construct and standardise predictors ------------------------------------

#Calculate 2019-2023 reference means on each dynamic boundary vintage
target_reference_means <- target_anchor_all %>%
  group_by(target_id) %>%
  summarise(
    across(
      all_of(base_predictors),
      ~ mean(.x, na.rm = TRUE),
      .names = "{.col}_between"
    ), .groups = "drop")


#Define function to construct future Mundlak predictors from 2019-2023 means
add_reference_mundlak <- function(x){
  x %>%
    left_join(target_reference_means, by = c("target_id")) %>%
    mutate(log_gdp_pc_within = log_gdp_pc - log_gdp_pc_between,
           log_pop_dens_within = log_pop_dens - log_pop_dens_between,
           share_u5_within = share_u5 - share_u5_between,
           share_o65_within = share_o65 - share_o65_between)
}


#Apply the same Mundlak reference values to the anchor and future datasets
target_anchor <- add_reference_mundlak(target_anchor)
target_future <- add_reference_mundlak(target_future)


#Standardise model predictors using the saved training values
for(i in seq_along(model_predictors)){
  predictor <- model_predictors[i]
  z_predictor <- z_predictors[i]
  target_anchor[[z_predictor]] <- (target_anchor[[predictor]] - predictor_means[predictor]) / predictor_sds[predictor]
  target_future[[z_predictor]] <- (target_future[[predictor]] - predictor_means[predictor]) / predictor_sds[predictor]
}


#Keep finite values in both sets of standardised predictors
stopifnot(all(is.finite(as.matrix(target_anchor[z_predictors]))),
          all(is.finite(as.matrix(target_future[z_predictors]))))



#3.5: Match future areas to 2023 ----------------------------------------------

#Get anchor population, geography and predictor values
anchor_values <- target_anchor %>%
  select(target_type, target_id,
         anchor_ihme_loc_id = ihme_loc_id,
         anchor_national_ihme_loc_id = national_ihme_loc_id,
         anchor_pop = pop,
         all_of(z_predictors)) %>%
  rename_with(~ paste0(.x, "_anchor"), all_of(z_predictors))


#Join anchor values to future targets
target_future <- target_future %>%
  left_join(anchor_values, by = c("target_type", "target_id"))


#Keep the same IHME unit and national parent throughout
stopifnot(with(target_future, all(is.finite(anchor_pop) & ihme_loc_id == anchor_ihme_loc_id &
                                   national_ihme_loc_id == anchor_national_ihme_loc_id)))



#3.6: Prepare the national health totals --------------------------------------

#Tidy anchor and future health data
health_ihme <- health_ihme %>%
  mutate(ihme_loc_id = as.character(ihme_loc_id))
health_future <- health_future %>%
  mutate(ihme_loc_id = as.character(ihme_loc_id)) %>%
  filter(ihme_loc_id %in% unique(target_future$national_ihme_loc_id))
health_anchor <- health_ihme %>%
  filter(year == anchor_year, ihme_loc_id %in% unique(target_anchor$ihme_loc_id))
health_future <- health_future %>%
  left_join(ihme_locations %>% select(ihme_loc_id, admin_level), by = c("ihme_loc_id"))
if(any(is.na(health_future$admin_level) | health_future$admin_level != 3)){
  stop("Future health data contain non-national or unmatched IHME locations.")
}
health_future <- health_future %>% select(-admin_level)


#Require every expanded model cause in both the anchor and future burden
expected_health_outcomes <- crossing(
  measure = c("deaths", "dalys"),
  health_cause_scope %>% select(cause_id, cause_name))
anchor_health_outcomes <- health_anchor %>%
  distinct(measure, cause_id, cause_name)
future_health_outcomes <- health_future %>%
  distinct(measure, cause_id, cause_name)
stopifnot(dplyr::setequal(expected_health_outcomes, anchor_health_outcomes),
          dplyr::setequal(expected_health_outcomes, future_health_outcomes),
          !anyDuplicated(health_future[c("ihme_loc_id", "measure", "cause_id", "year")]),
          setequal(health_future$year, future_years))


#Allow zero national burdens in the projections and require positive values in 2023
valid_bounds <- function(x){
  with(x, all(is.finite(value_rd_high) & value_rd_low <= value_rd & value_rd <= value_rd_high))
}
stopifnot(valid_bounds(health_anchor), valid_bounds(health_future),
          all(health_anchor$value_rd_low > 0), all(health_future$value_rd_low >= 0))


#Save prepared allocation inputs before applying posterior draws
saveRDS(list(target_anchor = target_anchor, target_future = target_future,
             health_anchor = health_anchor, health_future = health_future,
             target_parent_map = target_parent_map, z_predictors = z_predictors,
             anchor_year = anchor_year), file.path(path$model_future, "allocation_future_inputs.rds"))




################################################################################
#SECTION 4: PREPARE FOR FUTURE DOWNSCALING
################################################################################

#4.1: Identify health outcomes -------------------------------------------------

#Identify future health outcomes
model_keys <- arrange(future_health_outcomes, measure, cause_id)
saved_keys <- map_dfr(outcome_models, function(model){
  tibble(measure = model$measure, cause_id = model$cause_id, cause_name = model$cause_name)
})
stopifnot(!anyDuplicated(saved_keys[c("measure", "cause_id")]), dplyr::setequal(model_keys, saved_keys))



#4.2: Prepare result lists and functions --------------------------------------

#Create result lists
health_city_fragments_list <- vector("list", nrow(model_keys))
health_noncities_list <- vector("list", nrow(model_keys))


#Check that the central estimates add up to the national burden for each year
totals_match <- function(fragments, other, national){
  keys <- c("national_ihme_loc_id", "measure", "cause_id", "year")
  total <- national %>%
    transmute(national_ihme_loc_id = ihme_loc_id, measure, cause_id, year, value_rd)
  comparison <- bind_rows(select(fragments, all_of(keys), value_rd), select(other, all_of(keys), value_rd)) %>%
    group_by(across(all_of(keys))) %>%
    summarise(allocated = sum(value_rd), .groups = "drop") %>%
    full_join(total, by = keys)
  difference <- with(comparison, abs(allocated - value_rd) / ifelse(value_rd == 0, 1, value_rd))
  nrow(comparison) == nrow(total) && all(is.finite(difference) & difference <= 1e-8)
}


#Draw national burden when the lower uncertainty bound is zero
draw_national_burden <- function(value, lower, upper, n_draws){
  if(value == 0){
    return(rep(0, n_draws))
  }
  if(lower > 0){
    se_log <- (log(upper) - log(lower)) / (2 * qnorm(0.975))
    return(exp(rnorm(n_draws, mean = log(value), sd = se_log)))
  }


  #Treat a zero lower bound as a 2.5% point mass at zero
  zero_probability <- 0.025
  median_probability <- (0.5 - zero_probability) / (1 - zero_probability)
  upper_probability <- (0.975 - zero_probability) / (1 - zero_probability)
  if(upper == value){
    positive_draws <- rep(value, n_draws)
  } else {
    se_log <- (log(upper) - log(value)) /
      (qnorm(upper_probability) - qnorm(median_probability))
    mean_log <- log(value) - se_log * qnorm(median_probability)
    positive_draws <- exp(rnorm(n_draws, mean = mean_log, sd = se_log))
  }
  ifelse(runif(n_draws) < zero_probability, 0, positive_draws)
}




################################################################################
#SECTION 5: DOWNSCALE FUTURE NATIONAL BURDEN
################################################################################

#Downscale each future health outcome
for(model_position in seq_len(nrow(model_keys))){


  #Select the cause and health outcome
  model_key <- model_keys[model_position, ]
  health_future_outcome <- semi_join(health_future, model_key, by = c("measure", "cause_id", "cause_name"))
  #Display outcome starting message
  cat(paste0("\nDownscaling future ", model_key$measure, " from ", model_key$cause_name,
             " (", model_position, " of ", nrow(model_keys), ").\n"))


  #Select the fitted allocation model
  matching_model <- which(saved_keys$measure == model_key$measure & saved_keys$cause_id == model_key$cause_id)
  outcome_model <- outcome_models[[matching_model]]
  coefficient_draws <- as.matrix(outcome_model$coefficient_draws)
  coefficient_variables <- colnames(coefficient_draws)
  n_prediction_draws <- nrow(coefficient_draws)
  if(!setequal(coefficient_variables, z_predictors)){
    stop("Saved coefficient draws contain unexpected model predictors.")
  }


  #Select observed and future health data for the outcome
  health_anchor_outcome <- health_anchor %>%
    semi_join(model_key, by = c("measure", "cause_id", "cause_name"))


  #Create lists for annual results
  city_fragment_estimates <- vector("list", length(future_years))
  noncity_estimates <- vector("list", length(future_years))


  #Set outcome-specific random seed
  set.seed(5321 + model_position)


  #Downscale each future year
  for(year_position in seq_along(future_years)){


    #Prepare target-year data and result objects
    target_year_value <- future_years[year_position]
    target_year <- target_future %>% filter(year == target_year_value)
    burden_draws_year <- matrix(NA_real_, nrow = nrow(target_year), ncol = n_prediction_draws)
    burden_central_year <- rep(NA_real_, nrow(target_year))
    national_groups <- split(seq_len(nrow(target_year)), target_year$national_ihme_loc_id)


    #Downscale each national parent
    for(national_rows in national_groups){


      #Get and check the national health burden
      national_parent_id <- target_year$national_ihme_loc_id[national_rows[1]]
      national_health <- health_future_outcome %>%
        filter(ihme_loc_id == national_parent_id & year == target_year_value)
      stopifnot(nrow(national_health) == 1)


      #Assign zero to every target when national burden is zero
      if(national_health$value_rd == 0){
        burden_draws_year[national_rows, ] <- 0
        burden_central_year[national_rows] <- 0
        next
      }


      #Calculate anchor and future linear predictors from common posterior draws
      future_matrix <- as.matrix(target_year[national_rows, coefficient_variables, drop = FALSE])
      anchor_matrix <- as.matrix(
        target_year[national_rows, paste0(coefficient_variables, "_anchor"), drop = FALSE])
      colnames(anchor_matrix) <- coefficient_variables
      future_linear_predictor <- future_matrix %*% t(coefficient_draws)
      anchor_linear_predictor <- anchor_matrix %*% t(coefficient_draws)


      #Identify granular 2023 anchors available after 0201 removes non-positive burdens
      subnational_groups <- split(
        seq_along(national_rows), target_year$anchor_ihme_loc_id[national_rows])
      anchor_parent_ids <- unique(as.character(target_year$anchor_ihme_loc_id[national_rows]))
      missing_anchor_parent_ids <- setdiff(
        anchor_parent_ids, as.character(health_anchor_outcome$ihme_loc_id))


      #Use observed granular anchors only when every parent in the country is available
      if(length(missing_anchor_parent_ids) == 0){
        anchor_burden_draws <- matrix(NA_real_, nrow = length(national_rows),
                                      ncol = n_prediction_draws)
        for(subnational_rows in subnational_groups){


          #Get and check the observed anchor burden
          anchor_parent_id <- target_year$anchor_ihme_loc_id[national_rows[subnational_rows[1]]]
          anchor_health <- health_anchor_outcome %>%
            filter(ihme_loc_id == anchor_parent_id)
          stopifnot(nrow(anchor_health) == 1)


          #Calculate population-weighted shares within the granular IHME unit
          anchor_linear_subnational <- anchor_linear_predictor[subnational_rows, , drop = FALSE]
          anchor_linear_subnational <- sweep(
            anchor_linear_subnational, 2, apply(anchor_linear_subnational, 2, max), "-")
          anchor_allocation_draws <- sweep(
            exp(anchor_linear_subnational), 1,
            target_year$anchor_pop[national_rows[subnational_rows]], "*")
          anchor_allocation_draws <- sweep(
            anchor_allocation_draws, 2, colSums(anchor_allocation_draws), "/")


          #Draw the observed 2023 granular parent burden
          anchor_parent_draws <- draw_national_burden(anchor_health$value_rd, anchor_health$value_rd_low,
                                                       anchor_health$value_rd_high, n_prediction_draws)
          anchor_burden_draws[subnational_rows, ] <- sweep(
            anchor_allocation_draws, 2, anchor_parent_draws, "*")
        }


        #Project anchored target burdens using population and covariate changes
        log_future_scores <- log(anchor_burden_draws)
        log_future_scores <- sweep(
          log_future_scores, 1,
          log(target_year$pop[national_rows] / target_year$anchor_pop[national_rows]), "+")
        log_future_scores <- log_future_scores +
          future_linear_predictor - anchor_linear_predictor
      } else {


        #When any granular anchor is non-positive, allocate the whole national
        #burden from fitted future rates without adding an arbitrary pseudo-count
        log_future_scores <- sweep(
          future_linear_predictor, 1, log(target_year$pop[national_rows]), "+")
      }


      #Normalise projected scores across the country
      log_future_scores <- sweep(log_future_scores, 2, apply(log_future_scores, 2, max), "-")
      allocation_draws <- exp(log_future_scores)
      allocation_draws <- sweep(allocation_draws, 2, colSums(allocation_draws), "/")


      #Draw and allocate the future national health burden
      national_burden_draws <- draw_national_burden(
        national_health$value_rd, national_health$value_rd_low,
        national_health$value_rd_high, n_prediction_draws)
      burden_draws_year[national_rows, ] <- sweep(allocation_draws, 2, national_burden_draws, "*")
      burden_central_year[national_rows] <-
        rowMeans(allocation_draws) * national_health$value_rd


      #Check reconciliation to the future national total
      if(abs(sum(burden_central_year[national_rows]) - national_health$value_rd) >
         1e-8 * national_health$value_rd){
        stop("Downscaled estimates do not reconcile to the future national burden.")
      }
    }


    #Summarise city fragments before aggregating them to whole cities
    city_rows <- which(target_year$target_type == "city_frag")
    city_fragment_draws <- burden_draws_year[city_rows, , drop = FALSE]
    city_fragment_details <- target_year[city_rows, ]
    city_fragment_estimates[[year_position]] <- city_fragment_details %>%
      transmute(fragment_id, boundary_year, city_id, city_name, country_id, ihme_loc_id,
                national_ihme_loc_id,
                measure = model_key$measure, cause_id = model_key$cause_id,
                cause_name = model_key$cause_name, year,
                risk = first(health_future_outcome$risk),
                value_rd = burden_central_year[city_rows],
                value_rd_low = unname(apply(city_fragment_draws, 1, quantile, 0.025)),
                value_rd_high = unname(apply(city_fragment_draws, 1, quantile, 0.975)))


    #Summarise non-city regions directly because each has one granular IHME unit
    noncity_rows <- which(target_year$target_type == "noncity")
    noncity_draws <- burden_draws_year[noncity_rows, , drop = FALSE]
    noncity_details <- target_year[noncity_rows, ]
    noncity_estimates[[year_position]] <- noncity_details %>%
      transmute(country_id, boundary_year, region_id, ihme_loc_id,
                national_ihme_loc_id,
                measure = model_key$measure, cause_id = model_key$cause_id,
                cause_name = model_key$cause_name, year,
                risk = first(health_future_outcome$risk),
                value_rd = burden_central_year[noncity_rows],
                value_rd_low = unname(apply(noncity_draws, 1, quantile, 0.025)),
                value_rd_high = unname(apply(noncity_draws, 1, quantile, 0.975)))
  }


  #Combine annual estimates for the current outcome
  health_city_fragments_list[[model_position]] <- bind_rows(city_fragment_estimates)
  health_noncities_list[[model_position]] <- bind_rows(noncity_estimates)


  #Release the draws before starting the next outcome
  rm(outcome_model, coefficient_draws, city_fragment_estimates, noncity_estimates)
  gc()
}




################################################################################
#SECTION 6: COMBINE AND CHECK RESULTS
################################################################################

#6.1: Combine outcomes ---------------------------------------------------------

#Combine outcome estimates
health_city_fragments_future <- bind_rows(health_city_fragments_list)
health_noncities_future <- bind_rows(health_noncities_list)


#Match the city and non-city identifiers to the active boundaries
city_keys <- c("fragment_id", "boundary_year", "city_id", "country_id", "ihme_loc_id", "year")
other_keys <- c("boundary_year", "country_id", "region_id", "ihme_loc_id", "year")
stopifnot(dplyr::setequal(filter(target_future, target_type == "city_frag")[city_keys],
                          health_city_fragments_future[city_keys]),
          dplyr::setequal(filter(target_future, target_type == "noncity")[other_keys],
                          health_noncities_future[other_keys]))



#6.2: Check estimates ----------------------------------------------------------

#Define function to check downscaled estimates
check_downscaled_estimates <- function(x, dataset_name){
  invalid <- x %>%
    filter(!is.finite(value_rd) | !is.finite(value_rd_low) | !is.finite(value_rd_high) |
           value_rd < 0 | value_rd_low < 0 | value_rd_high < 0 |
           value_rd_low > value_rd_high)
  if(nrow(invalid) > 0){
    stop(paste(nrow(invalid), "invalid downscaled estimates in", dataset_name))
  }
}


#Check the intervals for fragments and non-city areas
check_downscaled_estimates(health_city_fragments_future, "future city fragments")
check_downscaled_estimates(health_noncities_future, "future non-city regions")


#Reconcile the allocated deaths and DALYs to national totals
stopifnot(totals_match(health_city_fragments_future, health_noncities_future, health_future))




################################################################################
#SECTION 7: SAVE AND CLOSE
################################################################################

#Save downscaled health data
saveRDS(health_city_fragments_future, file.path(path$health_future, "health_rd_city.rds"))
saveRDS(health_noncities_future, file.path(path$health_future, "health_rd_noncity.rds"))


#Remove data that are no longer needed
clean_workspace()


#Display completion message
cat(green("\nDownscaling future health burden complete."))
