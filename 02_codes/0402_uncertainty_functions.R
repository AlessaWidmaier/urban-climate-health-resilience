################################################################################
#NAME:         0402_uncertainty_functions.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Define the functions for sampling health burdens, saving paired
#              draws and summarising results by city, country and archetype
#RUNNING TIME: Under 1 sec to load. Included in 0402, 0403 and 0501.
################################################################################




################################################################################
#SECTION 1: SAMPLE HEALTH ESTIMATES
################################################################################

#1.1: Draw health burdens from the IHME intervals -----------------------------

#Match the lower and upper bounds on either side of the median
sample_uncertainty_health <- function(value, lower, upper, n_draws){
  if(!all(is.finite(c(value, lower, upper))) || lower < 0 || lower > value || value > upper){
    stop("Invalid health bounds in the uncertainty inputs.")
  }
  if(lower == upper) return(rep(value, n_draws))

  z <- rnorm(n_draws) / qnorm(0.975)
  if(value == 0) return(pmax(z, 0) * upper)

  upper_draws <- exp(log(value) + z * (log(upper) - log(value)))
  if(lower == 0){
    #Use a linear lower tail with 2.5% probability at zero.
    return(ifelse(z < 0, value * pmax(0, z + 1), upper_draws))
  }
  ifelse(z < 0, exp(log(value) + z * (log(value) - log(lower))), upper_draws)
}


#Get one row per location in the order used to sample health estimates
sample_health_rows <- function(x, n_draws){
  t(vapply(seq_len(nrow(x)), function(i){
    sample_uncertainty_health(x$value[i], x$value_low[i], x$value_high[i], n_draws)
  }, numeric(n_draws)))
}



#1.2: Project national burdens under SSP3-7.0 ---------------------------------

#Apply changes in population and excess risk to the paired SSP2-4.5 draws
project_national_draws <- function(reference, risk_health, cause_health, parent_ids,
                                   measure_name, cause, year_value, risk_name, n_draws){


  #Use the original SSP2-4.5 country order for sampling, then match by national ID
  ids <- reference$parents[[as.character(year_value)]]
  index <- match(parent_ids, ids)
  if(anyNA(index)) stop("A projected country lacks an SSP2-4.5 allocation.")


  #Keep the same country order for each outcome
  get_outcome <- function(x){
    x <- x %>% filter(year == year_value, measure == measure_name, cause_id == cause)
    x[match(ids, as.character(x$ihme_loc_id)), ]
  }


  #Use separate seeds for cause and risk totals
  sample_outcome <- function(x, offset){
    set.seed(seed_choice + offset + cause + match(measure_name, c("deaths", "dalys")) * 1000L + year_value)
    sample_health_rows(x, n_draws)
  }


  #Start from the paired reference cause totals, scaled only for population
  total <- sample_outcome(get_outcome(reference$cause), 200000L)
  projected <- get_outcome(cause_health)
  cause_draws <- total * projected$population_ratio
  attributed <- list()
  bounded <- 0
  for(r in sort(unique(risk_health$risk[risk_health$cause_id == cause]))){
    h <- get_outcome(reference$risk %>% filter(risk == r))
    draws <- sample_outcome(h, 100000L)
    if(r == risk_name) bounded <- sum(draws > total)
    draws <- pmin(draws, total)


    #For each risk, change the attributable component while holding its complement fixed
    change <- reference$change %>% filter(year == year_value, cause_id == cause, risk == r)
    change <- change[match(ids, as.character(change$ihme_loc_id)), ]
    if(anyNA(change$multiplier)) stop("Missing country excess risks for the paired projection.")
    adjusted <- pmax(draws * change$multiplier + (total - draws) * change$addition, 0)


    #Where reference exposure implied zero risk, use the projected excess-risk bounds
    emerging <- which(change$emerging)
    if(length(emerging) > 0){
      target <- get_outcome(risk_health %>% filter(risk == r))[emerging, ]
      for(v in c("value", "value_low", "value_high")){
        remaining <- projected[[v]][emerging] - target[[v]]
        target[[v]] <- ifelse(remaining > 0, target[[v]] / remaining, 0)
      }
      adjusted[emerging, ] <- total[emerging, , drop = FALSE] * sample_outcome(target, 300000L)
    }


    #Multiply the two risk adjustments for shared causes, avoiding division by a PAF of one
    new_total <- (total - draws) + adjusted
    multiplier <- ifelse(total > 0, new_total / total, 1)
    cause_draws <- cause_draws * multiplier
    attributed[[r]] <- ifelse(new_total > 0, adjusted / new_total, 0)
  }
  list(totals = (cause_draws * attributed[[risk_name]])[index, , drop = FALSE],
       cause_totals = cause_draws[index, , drop = FALSE], bounded = bounded)
}




################################################################################
#SECTION 2: ALLOCATE RISK-DELETED BURDENS
################################################################################

#Normalise scores within each IHME location and draw
normalise_scores <- function(scores, groups){
  shares <- scores
  for(rows in split(seq_len(nrow(scores)), groups)){
    x <- scores[rows, , drop = FALSE]
    x <- exp(sweep(x, 2, apply(x, 2, max), "-"))
    shares[rows, ] <- sweep(x, 2, colSums(x), "/")
  }
  shares
}


#Sample the risk-deleted burden for each location
sample_risk_deleted <- function(health){
  health %>%
    transmute(value = value_rd, value_low = value_rd_low, value_high = value_rd_high) %>%
    sample_health_rows(n_draws)
}


#Replay baseline allocation or the anchored future scores used in 0304
get_burden <- function(measure_name, cause, year_value, climate){
  key <- paste(measure_name, cause, year_value, climate, sep = "_")
  if(exists(key, burden_cache, inherits = FALSE)) return(burden_cache[[key]])
  position <- which(map_lgl(allocation$outcome_models, ~
    .x$measure == measure_name && .x$cause_id == cause))


  #Draw the coefficients jointly for each outcome
  set.seed(seed_choice + 1000L + position)
  beta <- allocation$outcome_models[[position]]$coefficient_draws
  beta <- beta[sample.int(nrow(beta), n_draws, replace = n_draws > nrow(beta)), , drop = FALSE]
  variables <- colnames(beta)
  anchor_health <- health_baseline %>% filter(measure == measure_name, cause_id == cause)
  anchor_draws <- sample_risk_deleted(anchor_health)


  #Allocate baseline draws within the original IHME locations
  if(year_value == baseline_year){
    targets <- allocation$target_prediction_data %>% filter(year == year_value)
    parent <- as.character(targets$ihme_loc_id)
    scores <- sweep(as.matrix(targets[variables]) %*% t(beta), 1, log(targets$pop), "+")
    parent_index <- match(parent, as.character(anchor_health$ihme_loc_id))
    parent_draws <- matrix(0, nrow(targets), n_draws)
    available <- !is.na(parent_index)
    parent_draws[available, ] <- anchor_draws[parent_index[available], , drop = FALSE]
    burden <- normalise_scores(scores, parent) * parent_draws
  } else {
    targets <- future_inputs$target_future %>% filter(year == year_value)
    national_health <- future_inputs$health_future %>%
      filter(year == year_value, measure == measure_name, cause_id == cause)
    parent <- as.character(targets$national_ihme_loc_id)
    scores <- sweep(as.matrix(targets[variables]) %*% t(beta), 1, log(targets$pop), "+")
    anchor_scores <- sweep(as.matrix(targets[paste0(variables, "_anchor")]) %*% t(beta),
                           1, log(targets$anchor_pop), "+")


    #Anchor future scores to the same baseline draws
    for(rows in split(seq_len(nrow(targets)), parent)){
      anchor_parent <- as.character(targets$anchor_ihme_loc_id[rows])
      anchor_index <- match(anchor_parent, as.character(anchor_health$ihme_loc_id))
      if(anyNA(anchor_index)) next
      for(subrows in split(rows, anchor_parent)){
        x <- anchor_scores[subrows, , drop = FALSE]
        centre <- apply(x, 2, max)
        log_total <- centre + log(colSums(exp(sweep(x, 2, centre, "-"))))
        change <- log(anchor_draws[anchor_index[match(subrows[1], rows)], ]) - log_total
        scores[subrows, ] <- sweep(scores[subrows, , drop = FALSE], 2, change, "+")
      }
    }


    #Distribute future national burdens across the new boundaries
    set.seed(seed_choice + 20000L + position * 100L + year_value)
    national_draws <- sample_risk_deleted(national_health)
    national_index <- match(parent, as.character(national_health$ihme_loc_id))
    if(anyNA(national_index)) stop("Future allocation targets lack national health inputs.")
    burden <- normalise_scores(scores, parent) * national_draws[national_index, , drop = FALSE]
  }
  targets <- targets %>% mutate(exposure_id = if_else(target_type == "city_frag",
    paste0("city_frag_", fragment_id), paste0("noncity_", ihme_loc_id)))
  answer <- list(targets = targets, parent = parent, burden = burden)
  burden_cache[[key]] <- answer
  answer
}




################################################################################
#SECTION 3: WEIGHT EXPOSURE BY POPULATION AND PERSON-DAYS
################################################################################

#3.1: Fill gaps in the exposure distributions ---------------------------------

#Use non-city temperatures where the city has no valid observations
fill_heat <- function(x, unadapted, inputs, year_value){
  missing <- inputs$population %>% filter(year == year_value, population > 0,
    valid_person_days <= total_person_days * 0.000001) %>%
    left_join(inputs$target_map %>% select(target_id, ihme_loc_id), by = "target_id") %>%
    mutate(fallback_target_id = paste0("noncity_", ihme_loc_id)) %>%
    left_join(inputs$population %>% filter(year == year_value, valid_person_days > 0) %>%
      select(fallback_target_id = target_id, fallback_person_days = valid_person_days),
      by = "fallback_target_id")
  imputed <- missing %>% filter(!is.na(fallback_person_days)) %>%
    inner_join(unadapted %>% select(fallback_target_id = target_id, temp_bucket, person_days),
               by = "fallback_target_id", relationship = "many-to-many") %>%
    transmute(target_id, year, temp_bucket,
               person_days = person_days / fallback_person_days * total_person_days)
  x <- x %>% anti_join(missing, by = c("target_id", "year")) %>% bind_rows(imputed)
  x
}


#Keep the non-city distribution and use it for missing city observations
fill_air <- function(x, unadapted, targets, year_value){
  x <- bind_rows(x, unadapted %>%
    filter(startsWith(target_id, "noncity_"), !target_id %in% x$target_id))
  missing <- targets %>% filter(target_type == "city_frag", !exposure_id %in% x$target_id) %>%
    transmute(target_id = exposure_id, fallback_target_id = paste0("noncity_", ihme_loc_id))
  imputed <- missing %>% inner_join(unadapted %>%
    select(fallback_target_id = target_id, pm25_bucket, population_exposed),
    by = "fallback_target_id", relationship = "many-to-many") %>%
    transmute(target_id, year = year_value, pm25_bucket, population_exposed, fallback_target_id)
  bind_rows(x, imputed)
}



#3.2: Account for household fuels and clean cooking ---------------------------

#Use household exposure from the same location as the ambient estimate
add_household <- function(x, household, cooking_scenario){
  x <- x %>%
    mutate(output_id = target_id, target_id = coalesce(fallback_target_id, target_id)) %>%
    attach_household_exposure(household) %>%
    mutate(cooking_coverage = if(!is.null(cooking_scenario))
        if_else(startsWith(output_id, "city_frag_") & is.na(fallback_target_id),
                cooking_scenario$cooking_coverage, 0) else 0,
      cooking_effect = if(is.null(cooking_scenario)) 0 else cooking_scenario$cooking_effect,
      target_id = output_id)


  #Split households by cooking fuel
  fuel_groups <- lapply(c("biomass", "coal"), function(fuel){
    x %>%
      filter(.data[[paste0(fuel, "_share")]] > 0) %>%
      transmute(target_id,
                pm25_bucket = pm25_bucket + .data[[paste0(fuel, "_excess_pm25")]],
                fuel_excess = .data[[paste0(fuel, "_excess_pm25")]],
                population_exposed = population_exposed * .data[[paste0(fuel, "_share")]],
                cooking_coverage, cooking_effect)
  })


  #Combine treated and untreated exposure in bins of 0.25 micrograms per cubic metre
  bind_rows(
    transmute(x, target_id, pm25_bucket,
              population_exposed = population_exposed * pmax(1 - biomass_share - coal_share, 0)),
    lapply(fuel_groups, function(g){
      transmute(g, target_id, pm25_bucket,
                population_exposed = population_exposed * (1 - cooking_coverage))
    }),
    lapply(fuel_groups, function(g){
      g %>%
        filter(cooking_coverage > 0) %>%
        transmute(target_id, pm25_bucket = pm25_bucket - fuel_excess * cooking_effect,
                  population_exposed = population_exposed * cooking_coverage)
    })) %>%
    filter(population_exposed > 0) %>%
    mutate(pm25_bucket = round((pm25_bucket - 0.125) * 4) / 4 + 0.125)
}



#3.3: Weight each exposure group ----------------------------------------------

#Use the exposure distributions and missing values rule from 0204
get_weights <- function(x, unadapted, targets, risk_name, inputs, year_value,
                        household = NULL, cooking_scenario = NULL){
  x <- x %>% filter(year == year_value)
  unadapted <- unadapted %>% filter(year == year_value)
  bucket_name <- ifelse(risk_name == "heat", "temp_bucket", "pm25_bucket")
  weight_name <- ifelse(risk_name == "heat", "person_days", "population_exposed")
  x <- if(risk_name == "heat") fill_heat(x, unadapted, inputs, year_value) else
    fill_air(x, unadapted, targets, year_value)
  x <- x %>% filter(target_id %in% targets$exposure_id)
  if(any(!is.finite(x[[weight_name]])) || any(x[[weight_name]] < 0)){
    stop("Exposure distributions contain missing or negative population weights.")
  }
  if(risk_name == "air_pollution" &&
     any(!targets$exposure_id[targets$target_type == "city_frag"] %in% x$target_id)){
    stop("A populated uncertainty target lacks air-pollution exposure and a non-city fallback.")
  }
  if(!is.null(household)) x <- add_household(x, household, cooking_scenario)


  #Store the weights as a sparse matrix
  buckets <- if(risk_name == "heat") round(seq(6.5 + heat_bucket_width / 2,
    62 - heat_bucket_width / 2, by = heat_bucket_width), 6) else sort(unique(x[[bucket_name]]))
  column <- match(round(x[[bucket_name]], 6), round(buckets, 6))
  if(anyNA(column)) stop("Exposure buckets differ from the uncertainty calculation grid.")
  weights <- Matrix::sparseMatrix(i = match(x$target_id, targets$exposure_id), j = column,
    x = x[[weight_name]], dims = c(nrow(targets), length(buckets)))
  denominator <- if(risk_name == "heat") inputs$population$total_person_days[
    match(paste(targets$exposure_id, year_value), paste(inputs$population$target_id,
      inputs$population$year))] else as.numeric(Matrix::rowSums(weights))
  if(anyNA(denominator) || any(denominator < 0)) stop("Missing exposure denominators for the paired draws.")
  list(weights = weights, buckets = buckets, denominator = denominator)
}




################################################################################
#SECTION 4: GET EXPOSURE WITH AND WITHOUT INTERVENTIONS
################################################################################

#Average the heat exposure weights across the climate models
get_heat_weights <- function(unadapted, targets, inputs, year_value, manifest, cases){
  base <- get_weights(unadapted, unadapted, targets, "heat", inputs, year_value)
  bases <- list(no_adapt = base)
  if(year_value > baseline_year && nrow(manifest) > 0 && !is.null(heat_index)){
    available <- manifest %>% filter(year == year_value) %>%
      transmute(source_variant, adapt_scenario, intervention,
        ambition = heat_scale_factor, tree_variant, roof_coefficient) %>% distinct()
    for(k in seq_len(nrow(available))){
      current <- available[k, ]
      files <- heat_index %>% filter(year == year_value, source_variant == current$source_variant,
        adapt_scenario == current$adapt_scenario)
      if(nrow(files) != length(model_choices$model) ||
         !setequal(files$model, model_choices$model) || !all(file.exists(files$file))) next
      basis <- base
      basis$weights <- base$weights * 0
      for(f in files$file){
        x <- readRDS(f) %>% mutate(target_id = paste0("city_frag_", fragment_id))
        basis$weights <- basis$weights + get_weights(x, unadapted, targets,
          "heat", inputs, year_value)$weights / nrow(files)
      }
      bases[[paste(current$source_variant, current$adapt_scenario, sep = "__")]] <- basis
      cases <- bind_rows(cases, current)
    }
  }
  list(cases = cases, ambient = bases)
}


#Calculate ambient and combined exposure for each air pollution intervention
get_air_weights <- function(unadapted, targets, inputs, year_value, manifest, cases,
                            household, household_scenarios){
  bases <- list(no_adapt = get_weights(unadapted, unadapted, targets, "air_pollution",
                                      inputs, year_value))
  joint <- list(no_adapt = get_weights(unadapted, unadapted, targets, "air_pollution",
                                      inputs, year_value, household))
  adapted_file <- file.path(air_folder, "air_city_frag_adapt.rds")
  if(year_value > baseline_year && nrow(manifest) > 0 && file.exists(adapted_file)){
    adapted <- readRDS(adapted_file) %>% filter(year == year_value) %>%
      mutate(target_id = paste0("city_frag_", fragment_id))
    available <- manifest %>% filter(year == year_value) %>%
      transmute(source_variant, adapt_scenario, intervention = adapt_intervention,
        ambition = airpoll_scale_factor, tree_variant = "none", roof_coefficient = 0)
    for(k in seq_len(nrow(available))){
      current <- available[k, ]
      x <- adapted %>% filter(source_variant == current$source_variant,
                              adapt_scenario == current$adapt_scenario)
      case_key <- paste(current$source_variant, current$adapt_scenario, sep = "__")
      bases[[case_key]] <-
        get_weights(x, unadapted, targets, "air_pollution", inputs, year_value)
      cooking_case <- household_scenarios %>%
        filter(source_variant == current$source_variant,
               year == year_value, adapt_scenario == current$adapt_scenario)
      joint[[case_key]] <- get_weights(
        x, unadapted, targets, "air_pollution", inputs, year_value, household,
        if(nrow(cooking_case) == 1) cooking_case else NULL)
      cases <- bind_rows(cases, current)
    }
  }
  list(cases = cases, ambient = bases, joint = joint)
}




################################################################################
#SECTION 5: CALCULATE EXCESS RISK AND CALIBRATE HEALTH BURDENS
################################################################################

#5.1: Apply the sampled exposure-response curves ------------------------------

#Evaluate each sampled curve once for each exposure group
get_responses <- function(risk_name, cause, inputs, targets, buckets){
  choices <- inputs$draw_choices
  if(risk_name == "air_pollution"){
    curves <- inputs$airpoll_rr %>% filter(cause_id == cause)
    response <- vapply(draw_ids, function(j){
      rr <- curves[[choices$airpoll_curve[j]]]
      tmrel <- inputs$airpoll_tmrel$tmrel_ugm3[choices$airpoll_tmrel_row[j]]
      reference <- approx(curves$pm25_ugm3, rr, xout = tmrel, rule = 2)$y
      pmax(approx(curves$pm25_ugm3, rr, xout = pmax(buckets, tmrel), rule = 2)$y / reference - 1, 0)
    }, numeric(length(buckets)))
    return(list(list(rows = seq_len(nrow(targets)), response = response)))
  }


  #Match each location to its temperature category and minimum risk temperature
  parameters <- inputs$heat_parameters[match(targets$exposure_id, inputs$heat_parameters$target_id), ]
  if(anyNA(parameters$annual_temp_category) || anyNA(parameters$tmrel_ihme_loc_id)){
    stop("Uncertainty targets lack fixed heat categories or TMREL locations.")
  }
  groups <- split(seq_len(nrow(targets)), paste(parameters$annual_temp_category,
    parameters$tmrel_ihme_loc_id, sep = "_"))
  lapply(groups, function(rows){
    category <- parameters$annual_temp_category[rows[1]]
    location <- parameters$tmrel_ihme_loc_id[rows[1]]
    curves <- inputs$heat_rr %>% filter(cause_id == cause, annual_temp_c == category) %>%
      arrange(daily_temp_c)
    tmrel <- inputs$heat_tmrel %>% filter(ihme_loc_id == location, annual_temp_c == category)
    if(nrow(tmrel) != 1 || nrow(curves) < 2) stop("Missing sampled heat curve or TMREL.")
    response <- vapply(draw_ids, function(j){
      curve <- data.frame(daily_temp_c = curves$daily_temp_c, rr_central = curves[[choices$heat_curve[j]]])
      curve <- curve[is.finite(curve$daily_temp_c) & is.finite(curve$rr_central) & curve$rr_central > 0, ]
      threshold <- tmrel[[choices$heat_tmrel[j]]]
      if(!is.finite(threshold) || nrow(curve) < 2) stop("Invalid sampled heat curve or TMREL.")
      pmax(ifelse(buckets > threshold,
        expm1(interpolate_heat_log_rr(buckets, curve) - interpolate_heat_log_rr(threshold, curve)), 0), 0)
    }, numeric(length(buckets)))
    list(rows = rows, response = response)
  })
}


#Multiply saved exposure weights by response kernels
apply_responses <- function(basis, responses){
  er <- matrix(0, nrow(basis$weights), n_draws)
  for(group in responses){
    er[group$rows, ] <- as.matrix(basis$weights[group$rows, , drop = FALSE] %*% group$response)
  }
  er <- er / pmax(basis$denominator, 1e-300)
  er[basis$denominator == 0, ] <- 0
  er
}


#Reuse a curve only for interventions with the same exposure categories
get_excess_risk <- function(bases, risk_name, cause, inputs, targets){
  buckets <- map(bases, "buckets")
  estimates <- vector("list", length(bases))
  for(grid in unique(buckets)){
    responses <- get_responses(risk_name, cause, inputs, targets, grid)
    for(k in which(map_lgl(buckets, identical, grid))){
      estimates[[k]] <- apply_responses(bases[[k]], responses)
    }
  }
  estimates
}



#5.2: Match the sampled totals for each IHME location -------------------------

#Calculate one adjustment per location and draw for all interventions
calibrate_burden <- function(allocated, er, risk_health, cause_health, measure_name,
                             cause, year_value, risk_name){
  parent <- allocated$parent
  scores <- allocated$burden * er[[1]]
  h <- risk_health %>% filter(measure == measure_name, cause_id == cause, risk == risk_name)
  parent_ids <- unique(parent)
  score_total <- rowsum(scores, parent, reorder = FALSE)
  burden_total <- rowsum(allocated$burden, parent, reorder = FALSE)
  h <- h[match(parent_ids, as.character(h$ihme_loc_id)), ]
  missing <- is.na(h$value)
  if(any(missing & rowSums(burden_total) > 0)) stop("Missing scenario-specific risk totals.")
  for(column in c("value", "value_low", "value_high")) h[[column]][missing] <- 0


  #Use paired national projections for SSP3-7.0 and retain the original reference draws
  if(climate == "ssp370" && year_value > baseline_year){
    paired <- project_national_draws(reference, risk_health, cause_health, parent_ids,
                                     measure_name, cause, year_value, risk_name, n_draws)
    totals <- paired$totals
    cause_totals <- paired$cause_totals
    bounded <- paired$bounded
  } else {
    set.seed(seed_choice + 100000L + cause + match(measure_name, c("deaths", "dalys")) * 1000L + year_value)
    totals <- sample_health_rows(h, n_draws)


    #Use the same cause-burden draw for both risks in a parent
    total_health <- cause_health %>% filter(measure == measure_name, cause_id == cause)
    total_health <- total_health[match(parent_ids, as.character(total_health$ihme_loc_id)), ]
    missing_total <- is.na(total_health$value)
    if(any(missing_total & h$value_high > 0)) stop("Missing total burden for an attributed health estimate.")
    for(column in c("value", "value_low", "value_high")) total_health[[column]][missing_total] <- 0
    set.seed(seed_choice + 200000L + cause + match(measure_name, c("deaths", "dalys")) * 1000L + year_value)
    cause_totals <- sample_health_rows(total_health, n_draws)
    bounded <- sum(totals > cause_totals)
  }


  #Apply a common adjustment to all interventions
  totals <- pmin(totals, cause_totals)
  denominator <- ifelse(score_total > 0, score_total, burden_total)
  rows <- match(parent, parent_ids)
  factor <- (totals / pmax(denominator, 1e-300))[rows, , drop = FALSE]
  zero <- (score_total <= 0)[rows, , drop = FALSE]
  list(factor = factor, zero = zero, bounded = bounded, tested = sum(!missing) * n_draws)
}




################################################################################
#SECTION 6: SUMMARISE HEALTH BURDENS AND INTERVENTION IMPACTS
################################################################################

#6.1: Get summary statistics --------------------------------------------------

#Select the main intervention for each risk
main_source_variants <- c(air_pollution = "gbd_maps_cooking_med", heat = "mcdonald_roofs")


#Use the same intervals for health burdens, changes and avoided deaths or DALYs
draw_statistics <- function(values){
  q <- quantile(values, c(0.025, 0.25, 0.75, 0.975), na.rm = TRUE)
  tibble(mean = mean(values, na.rm = TRUE), median = median(values, na.rm = TRUE),
         q025 = q[1], q25 = q[2], q75 = q[3], q975 = q[4], iqr = q[3] - q[2])
}


#Save both quartiles and their difference, alongside the mean and 95% interval
summarise_uncertainty_matrix <- function(x, name){
  answer <- t(vapply(seq_len(nrow(x)), function(i){
    values <- x[i, is.finite(x[i, ])]
    if(length(values) == 0) return(rep(NA_real_, 7))
    q <- as.numeric(quantile(values, c(0.5, 0.025, 0.25, 0.75, 0.975)))
    c(mean(values), q, q[4] - q[3])
  }, numeric(7)))
  colnames(answer) <- paste0(name, c("_mean", "_median", "_q025", "_q25", "_q75", "_q975", "_iqr"))
  as.data.frame(answer)
}



#6.2: Get global and archetype totals -----------------------------------------

#Keep the baseline and the selected interventions
get_main_health_draws <- function(totals, climate, baseline_year = 2023,
                                  source_variants = main_source_variants,
                                  scenarios = c("no_adapt", "adapt_med"), group_vars = character()){
  main_draws <- totals %>%
    filter(risk %in% names(source_variants), year %in% c(baseline_year, 2030, 2050),
           (year == baseline_year & climate_scenario == "shared" & adapt_scenario == "no_adapt") |
             (year > baseline_year & climate_scenario == climate &
                (adapt_scenario == "no_adapt" |
                   (adapt_scenario %in% scenarios & source_variant == source_variants[risk])))) %>%
    transmute(across(all_of(group_vars)), draw, risk, measure, year, scenario = adapt_scenario,
              value, across(any_of("avoided")))


  #Sum the two risks before taking differences, ratios or quantiles
  combined_draws <- main_draws %>%
    group_by(across(all_of(group_vars)), draw, measure, year, scenario) %>%
    filter(n_distinct(risk) == length(source_variants)) %>%
    summarise(value = sum(value), .groups = "drop") %>%
    mutate(risk = "cumulative")
  bind_rows(main_draws, combined_draws)
}


#Compare trajectories to 2023 and interventions to the same year without adaptation
summarise_main_health_draws <- function(main_draws, group_vars = character(), baseline_year = 2023){
  no_adapt <- main_draws %>% filter(scenario == "no_adapt")
  baseline <- no_adapt %>% filter(year == baseline_year) %>%
    select(all_of(group_vars), draw, risk, measure, baseline = value)

  main_draws %>%
    left_join(no_adapt %>% select(all_of(group_vars), draw, risk, measure, year, without_adaptation = value),
              by = c(group_vars, "draw", "risk", "measure", "year"), relationship = "many-to-one") %>%
    left_join(baseline, by = c(group_vars, "draw", "risk", "measure"), relationship = "many-to-one") %>%
    mutate(
      estimate = if_else(scenario == "no_adapt", value, value - without_adaptation),
      reference = if_else(scenario == "no_adapt", baseline, without_adaptation),
      percent_change = if_else(year > baseline_year & reference > 0,
                               100 * (value - reference) / reference, NA_real_)) %>%
    group_by(across(all_of(group_vars)), risk, measure, year, scenario) %>%
    summarise(draw_statistics(estimate),
              rename_with(draw_statistics(percent_change), ~ paste0("percent_", .x)),
              .groups = "drop")
}



#6.3: Get country and city totals ---------------------------------------------

#Sum the same set of causes by country or archetype
add_causes <- function(values, ids, previous, cause){
  draws <- rowsum(values, ids, reorder = FALSE)
  colnames(draws) <- as.character(draw_ids)
  if(is.null(previous)) return(draws)
  if(cause %in% previous$cause_ids || !setequal(rownames(previous$value), rownames(draws))){
    stop("Causes or locations differ across draws.")
  }
  previous$value + draws[rownames(previous$value), , drop = FALSE]
}


#Match the two risks within each draw before calculating intervals
summarise_country_health_draws <- function(country_totals, climate,
                                           source_variants = main_source_variants,
                                           baseline_year = 2023,
                                           group_var = "country_id",
                                           scenarios = c("no_adapt", "adapt_low", "adapt_med", "adapt_high"),
                                           years = c(baseline_year, 2030, 2050),
                                           available_only = FALSE){

  if(length(country_totals) == 0){
    stop("Run 0402_propagate_uncertainty.R to save country-level uncertainty draws.")
  }


  #Select one matrix for each risk, preserving country and draw identities
  get_country_draws <- function(measure_name, year_value, scenario_name){
    selected <- lapply(names(source_variants), function(risk_name){
      matches <- vapply(country_totals, function(x){
        x$measure == measure_name && x$risk == risk_name && x$year == year_value &&
          x$climate_scenario == ifelse(year_value == baseline_year, "shared", climate) &&
          x$adapt_scenario == scenario_name &&
          x$source_variant == ifelse(scenario_name == "no_adapt", "reference", source_variants[[risk_name]])
      }, logical(1))
      if(sum(matches) == 0 && available_only) return(NULL)
      if(sum(matches) != 1){
        stop("Country uncertainty draws are incomplete for ", climate, ", ", risk_name,
             ", ", measure_name, ", ", year_value, ", ", scenario_name, ". Rerun 0402.")
      }
      selected <- country_totals[[which(matches)]]
      if(!is.null(selected$value)) selected$value else readRDS(selected$file)
    })
    if(any(vapply(selected, is.null, logical(1)))) return(NULL)
    countries <- Reduce(union, lapply(selected, rownames))
    draws <- colnames(selected[[1]])
    aligned <- lapply(selected, function(x){
      if(is.null(draws) || anyDuplicated(draws) || is.null(rownames(x)) ||
         anyDuplicated(rownames(x)) || !setequal(colnames(x), draws) ||
         any(!is.finite(x)) || any(x < 0)){
        stop("Country uncertainty matrices lack valid paired country and draw identities.")
      }
      answer <- matrix(NA_real_, length(countries), length(draws), dimnames = list(countries, draws))
      answer[rownames(x), ] <- x[, draws, drop = FALSE]
      answer
    })
    Reduce(`+`, aligned)
  }


  #Keep countries without a positive reference burden as missing in percentage maps
  compare_draws <- function(value, reference, percent = FALSE){
    answer <- value * NA_real_
    common <- intersect(rownames(value), rownames(reference))
    if(!setequal(colnames(value), colnames(reference))){
      stop("Country comparisons must use the same uncertainty draws.")
    }
    reference <- reference[common, colnames(value), drop = FALSE]
    change <- value[common, , drop = FALSE] - reference
    if(percent){
      change <- 100 * change / reference
      change[reference <= 0] <- NA_real_
    }
    answer[common, ] <- change
    answer
  }

  result <- list()
  for(measure_name in c("deaths", "dalys")){
    baseline <- get_country_draws(measure_name, baseline_year, "no_adapt")
    if(is.null(baseline)) next
    for(year_value in years){
      no_adapt <- if(year_value == baseline_year) baseline else
        get_country_draws(measure_name, year_value, "no_adapt")
      if(is.null(no_adapt)) next
      for(scenario_name in if(year_value == baseline_year) "no_adapt" else scenarios){
        value <- if(scenario_name == "no_adapt") no_adapt else
          get_country_draws(measure_name, year_value, scenario_name)
        if(is.null(value)) next
        result[[length(result) + 1L]] <- cbind(
          data.frame(country_id = rownames(value), measure = measure_name,
                     year = year_value, scenario = scenario_name, row.names = NULL),
          summarise_uncertainty_matrix(value, "value"),
          summarise_uncertainty_matrix(compare_draws(value, baseline, percent = TRUE), "percent_baseline"),
          summarise_uncertainty_matrix(compare_draws(value, no_adapt), "change_intervention"),
          summarise_uncertainty_matrix(-compare_draws(value, no_adapt, percent = TRUE), "percent_reduction"))
      }
    }
  }
  if(length(result) == 0) return(data.frame())
  answer <- do.call(rbind, result)
  names(answer)[names(answer) == "country_id"] <- group_var
  answer
}




################################################################################
#SECTION 7: SAVE AND RESUME PAIRED DRAWS
################################################################################

#Identify the inputs and settings used to calculate each set of draws
uncertainty_checkpoint_signatures <- function(settings, input_files, code_files){
  inputs <- sort(unique(normalizePath(input_files, winslash = "/", mustWork = FALSE)))
  info <- file.info(inputs)
  signature <- tempfile()
  on.exit(unlink(signature))
  saveRDS(list(settings = settings, code = tools::md5sum(code_files), inputs = inputs,
               bytes = info$size, modified = as.numeric(info$mtime)), signature)
  unname(tools::md5sum(signature))
}


#Reuse completed draws only if the inputs and city files still match
read_uncertainty_checkpoint <- function(folder, signatures){
  markers <- list.files(folder, pattern = "^cp-[[:alnum:]]+[.]ok$", full.names = TRUE)
  for(marker in markers){
    manifest <- sub("[.]ok$", ".rds", marker)
    if(!file.exists(manifest)) next
    checkpoint <- tryCatch(readRDS(manifest), error = function(e) NULL)
    if(is.null(checkpoint) || !isTRUE(checkpoint$signature %in% signatures) ||
       length(checkpoint$city_results) == 0L) next
    files <- file.path(folder, vapply(checkpoint$city_results, `[[`, character(1), "file"))
    if(!all(file.exists(files)) ||
       !identical(unname(tools::md5sum(files)), checkpoint$city_file_hashes)) next
    checkpoint$city_results <- Map(function(result, file){
      result$file <- file
      result
    }, checkpoint$city_results, files)
    return(checkpoint)
  }
  NULL
}


#Mark the checkpoint as complete once all city files are on disk
save_uncertainty_checkpoint <- function(checkpoint, checkpoint_prefix){
  folder <- dirname(checkpoint_prefix)
  files <- file.path(folder, vapply(checkpoint$city_results, `[[`, character(1), "file"))
  checkpoint$city_file_hashes <- unname(tools::md5sum(files))
  if(length(files) == 0L || anyNA(checkpoint$city_file_hashes)){
    stop("Could not verify the city draws for the uncertainty checkpoint: ", folder)
  }
  saveRDS(checkpoint, paste0(checkpoint_prefix, ".rds"))
  if(!file.create(paste0(checkpoint_prefix, ".ok"))){
    stop("Could not mark the uncertainty checkpoint as complete: ", folder)
  }
}
