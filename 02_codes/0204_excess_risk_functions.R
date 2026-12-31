################################################################################
#NAME:         0204_excess_risk_functions.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Define the functions for combining ambient and household PM2.5
#              exposure and calculating excess relative risk from PM2.5 and heat
#RUNNING TIME: Under 1 sec to load. Calculations are included in 0204 and 0402.
################################################################################




################################################################################
#SECTION 1: AIR POLLUTION
################################################################################

#Add household exposure by fuel and uptake of clean cooking
attach_household_exposure <- function(exposure, household, cooking_scenarios = NULL){
  exposure <- exposure %>%
    left_join(select(household, -country_id, -ldi), by = c("target_id", "year"), relationship = "many-to-one")
  stopifnot(!anyNA(exposure$biomass_share), !anyNA(exposure$coal_share))
  if(is.null(cooking_scenarios)) return(mutate(exposure, cooking_coverage = 0, cooking_effect = 0))
  exposure %>%
    left_join(cooking_scenarios, by = c("adapt_scenario", "source_variant", "year"),
              relationship = "many-to-one") %>%
    mutate(across(c(cooking_coverage, cooking_effect), ~ coalesce(.x, 0)))
}


#Interpolate each cause-specific curve at the observed and minimum-risk concentrations
calculate_airpoll_er <- function(exposure, scenario_columns = character(),
                                 rr = airpoll_rr_central, tmrel = airpoll_tmrel_central){
  groups <- c("target_id", "year", scenario_columns)
  map_dfr(sort(unique(rr$cause_id)), function(id){
    curve <- rr %>% filter(cause_id == id) %>% arrange(pm25_ugm3)
    risk_at <- function(pm25){
      approx(curve$pm25_ugm3, curve$rr_central, xout = pmax(pm25, tmrel), rule = 2)$y
    }
    ambient <- risk_at(exposure$pm25_bucket)
    risk <- ambient


    #Add the household contribution separately for coal and biomass, excluding dementia
    if(id != 543 && "biomass_share" %in% names(exposure)){
      for(fuel in c("biomass", "coal")){
        share <- exposure[[paste0(fuel, "_share")]]
        excess <- exposure[[paste0(fuel, "_excess_pm25")]]
        rows <- which(share > 0 & excess > 0)
        if(!length(rows)) next
        household <- risk_at(exposure$pm25_bucket[rows] + excess[rows])


        #Weight risks for households switching to clean cooking and those retaining the original fuel
        coverage <- exposure$cooking_coverage[rows]
        switched <- which(coverage > 0)
        if(length(switched)){
          i <- rows[switched]
          pm25 <- exposure$pm25_bucket[i] + excess[i] * (1 - exposure$cooking_effect[i])
          household[switched] <- (1 - coverage[switched]) * household[switched] +
            coverage[switched] * risk_at(pm25)
        }
        risk[rows] <- risk[rows] + share[rows] * (household - ambient[rows])
      }
    }


    #Weight excess relative risk by the population in each PM2.5 interval
    reference <- risk_at(tmrel)
    exposure %>%
      mutate(excess_rr = pmax(.env$risk / reference - 1, 0)) %>%
      group_by(across(all_of(groups))) %>%
      summarise(excess_rr = sum(population_exposed * excess_rr) / sum(population_exposed), .groups = "drop") %>%
      mutate(cause_id = id, risk = "air_pollution")
  })
}




################################################################################
#SECTION 2: HEAT
################################################################################

#Interpolate log relative risks and extend the upper tail if specified in 00
interpolate_heat_log_rr <- function(temperature, rr_curve){
  curve_max_temp <- max(rr_curve$daily_temp_c)
  curve_log_rr <- log(rr_curve$rr_central)
  result <- approx(rr_curve$daily_temp_c, curve_log_rr,
                    xout = pmin(temperature, curve_max_temp),
                    method = "linear", rule = 2)$y
  if(heat_tail_method == "extrapolate"){
    tail_rows <- rr_curve$daily_temp_c >= curve_max_temp - heat_extrapolation_interval_c
    tail_slope <- coef(lm(curve_log_rr[tail_rows] ~ rr_curve$daily_temp_c[tail_rows]))[2]
    above_curve <- temperature > curve_max_temp
    result[above_curve] <- tail(curve_log_rr, 1) +
      tail_slope * (temperature[above_curve] - curve_max_temp)
  }
  result
}


#Match minimum-risk temperatures by location and baseline annual temperature
calculate_heat_er <- function(exposure, denominators, scenario_columns = character(),
                              rr = heat_rr_central, tmrel = NULL){
  if(!is.null(tmrel)){
    exposure <- exposure %>%
      select(-any_of("tmrel_c")) %>%
      left_join(tmrel, by = c("tmrel_ihme_loc_id", "annual_temp_category"),
                relationship = "many-to-one")
  }
  stopifnot(all(is.finite(exposure$tmrel_c)))
  groups <- c("target_id", "year", scenario_columns)
  by_temperature <- split(exposure, exposure$annual_temp_category)


  #Calculate excess risk above the TMREL for each cause and annual temperature category
  map_dfr(sort(unique(rr$cause_id)), function(id){
    by_temperature %>%
      map_dfr(function(x){
        category <- unique(x$annual_temp_category)
        curve <- rr %>%
          filter(cause_id == id, annual_temp_c == category,
                 is.finite(daily_temp_c), is.finite(rr_central), rr_central > 0) %>%
          arrange(daily_temp_c)
        reference <- interpolate_heat_log_rr(x$tmrel_c, curve)
        risk <- interpolate_heat_log_rr(x$temp_bucket, curve)
        excess <- ifelse(x$temp_bucket > x$tmrel_c, pmax(expm1(risk - reference), 0), 0)
        x %>%
          mutate(excess_person_days = person_days * excess) %>%
          group_by(across(all_of(groups))) %>%
          summarise(excess_person_days = sum(excess_person_days), .groups = "drop")
      }) %>%
      group_by(across(all_of(groups))) %>%
      summarise(excess_person_days = sum(excess_person_days), .groups = "drop") %>%
      right_join(denominators, by = groups) %>%
      mutate(excess_rr = ifelse(total_person_days > 0, replace_na(excess_person_days, 0) / total_person_days, NA),
             cause_id = id, risk = "heat") %>%
      select(-excess_person_days, -total_person_days)
  })
}
