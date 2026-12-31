################################################################################
#NAME:         0202_heat_functions.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Allocate tree planting by city and year for heat exposure in
#              0202c and population-weighted cooling in 0501
################################################################################




################################################################################
#SECTION 1: ALLOCATE TREE PLANTING
################################################################################

#Allocate new planting to the densest available cells while retaining all trees
#through boundary contraction. Trees outside the current polygon remain in the
#ledger, cease to affect current exposure, and become active again if the city
#later expands over them. The planting target only rises when current maximum
#potential exceeds the city's previous maximum.
calculate_heat_rollout <- function(cooling_cells, annual_population, annual_population_density,
                                   scenarios, allocation_ledger,
                                   city_peak_potential, year, policy_active) {

  #Prepare annual population, density and tree potential
  cooling_cells <- cooling_cells %>%
    mutate(
      annual_population = ifelse(
        is.finite(annual_population) & annual_population >= 0,
        annual_population,
        pmax(replace_na(Landscan_pop, 0), 0)
      ),
      annual_population_density = ifelse(
        is.finite(annual_population_density) & annual_population_density >= 0,
        annual_population_density,
        annual_population / pmax(cell_area_m2 / 1000000, 1e-9)
      ),
      tree_potential_m2 = pmax(
        replace_na(area_new_tree_cover_max_m2, 0),
        0))


  #Update the historical maximum tree potential by city
  current_city_potential <- cooling_cells %>%
    group_by(city_id) %>%
    summarise(
      current_tree_potential_m2 = sum(tree_potential_m2, na.rm = TRUE),
      .groups = "drop")
  city_peak_potential <- full_join(
    city_peak_potential,
    current_city_potential,
    by = "city_id") %>%
    mutate(
      peak_tree_potential_m2 = pmax(
        replace_na(peak_tree_potential_m2, 0),
        replace_na(current_tree_potential_m2, 0) * policy_active)) %>%
    select(city_id, peak_tree_potential_m2)


  #Allocate planting under each scale scenario
  allocation_results <- map(seq_len(nrow(scenarios)), function(scenario_index) {

    #Select scenario and existing allocation ledger
    scenario <- scenarios[scenario_index, ]
    scenario_ledger <- allocation_ledger %>%
      filter(adapt_scenario == scenario$adapt_scenario)


    #Calculate each city's planting target and additional required area
    planted_before <- scenario_ledger %>%
      group_by(city_id) %>%
      summarise(
        planted_before_m2 = sum(allocated_tree_m2, na.rm = TRUE),
        .groups = "drop")
    city_targets <- current_city_potential %>%
      left_join(city_peak_potential, by = "city_id") %>%
      left_join(planted_before, by = "city_id") %>%
      mutate(
        planted_before_m2 = replace_na(planted_before_m2, 0),
        target_tree_m2 = scenario$heat_scale_factor *
          peak_tree_potential_m2 * policy_active,
        additional_tree_m2 = pmax(target_tree_m2 - planted_before_m2, 0))


    #Allocate new planting to the highest-density available cells
    allocated <- cooling_cells %>%
      left_join(
        scenario_ledger %>% select(cell_id, allocated_tree_m2),
        by = "cell_id") %>%
      mutate(
        allocated_tree_m2 = replace_na(allocated_tree_m2, 0),
        remaining_capacity_m2 = pmax(
          tree_potential_m2 - allocated_tree_m2,
          0)) %>%
      left_join(
        city_targets %>% select(city_id, additional_tree_m2),
        by = "city_id") %>%
      group_by(city_id) %>%
      arrange(
        desc(annual_population_density),
        desc(remaining_capacity_m2),
        .by_group = TRUE) %>%
      mutate(
        capacity_before_m2 = cumsum(remaining_capacity_m2) -
          remaining_capacity_m2,
        added_tree_m2 = pmin(
          pmax(additional_tree_m2 - capacity_before_m2, 0),
          remaining_capacity_m2
        ),
        allocated_tree_m2 = allocated_tree_m2 + added_tree_m2,
        allocation_fraction = ifelse(
          tree_potential_m2 > 0,
          pmin(allocated_tree_m2 / tree_potential_m2, 1),
          0)) %>%
      ungroup()


    #Report cities without enough active unplanted capacity
    allocation_shortfall <- allocated %>%
      group_by(city_id) %>%
      summarise(
        requested_m2 = first(additional_tree_m2),
        added_m2 = sum(added_tree_m2, na.rm = TRUE),
        .groups = "drop") %>%
      filter(requested_m2 - added_m2 > 1)
    if(nrow(allocation_shortfall) > 0){
      warning(
        nrow(allocation_shortfall), " cities lacked enough active unplanted ",
        "capacity to meet the persistent tree target in ", year, ".")
    }


    #Update the persistent allocation ledger
    current_ledger <- allocated %>%
      transmute(
        cell_id, city_id,
        adapt_scenario = scenario$adapt_scenario,
        allocated_tree_m2)
    updated_ledger <- bind_rows(
      scenario_ledger %>% anti_join(current_ledger, by = "cell_id"),
      current_ledger) %>%
      filter(allocated_tree_m2 > 0) %>%
      arrange(city_id, cell_id)


    #Retain the active cell allocation for spatial exposure calculations
    cell_allocation <- allocated %>%
      filter(allocation_fraction > 0) %>%
      transmute(
        cell_id,
        adapt_scale = scenario$adapt_scale,
        adapt_scenario = scenario$adapt_scenario,
        heat_scale_factor = scenario$heat_scale_factor,
        allocation_fraction)


    #Summarise planted tree area by city
    total_planted_after <- updated_ledger %>%
      group_by(city_id) %>%
      summarise(
        total_planted_tree_m2 = sum(allocated_tree_m2, na.rm = TRUE),
        .groups = "drop")
    active_planted <- allocated %>%
      group_by(city_id) %>%
      summarise(
        planted_inside_boundary_m2 = sum(
          pmin(allocated_tree_m2, tree_potential_m2),
          na.rm = TRUE
        ),
        newly_planted_tree_m2 = sum(added_tree_m2, na.rm = TRUE),
        .groups = "drop")
    city_summary <- city_targets %>%
      left_join(total_planted_after, by = "city_id") %>%
      left_join(active_planted, by = "city_id") %>%
      mutate(
        year = year,
        adapt_scale = scenario$adapt_scale,
        adapt_scenario = scenario$adapt_scenario,
        heat_scale_factor = scenario$heat_scale_factor,
        total_planted_tree_m2 = replace_na(total_planted_tree_m2, 0),
        planted_inside_boundary_m2 = replace_na(
          planted_inside_boundary_m2, 0
        ),
        newly_planted_tree_m2 = replace_na(newly_planted_tree_m2, 0),
        planted_outside_boundary_m2 = pmax(
          total_planted_tree_m2 - planted_inside_boundary_m2,
          0
        ),
        boundary_below_historical_max =
          current_tree_potential_m2 < peak_tree_potential_m2 - 1) %>%
      select(
        city_id, year, adapt_scale, adapt_scenario, heat_scale_factor,
        current_tree_potential_m2, peak_tree_potential_m2,
        target_tree_m2, total_planted_tree_m2,
        planted_inside_boundary_m2, planted_outside_boundary_m2,
        newly_planted_tree_m2, boundary_below_historical_max)


    #Return results for this scale scenario
    list(
      cell = cell_allocation,
      ledger = updated_ledger,
      city = city_summary)
  })


  #Combine results across scale scenarios
  list(
    cell = map_dfr(allocation_results, "cell"),
    ledger = map_dfr(allocation_results, "ledger"),
    city = map_dfr(allocation_results, "city"),
    city_peak_potential = city_peak_potential)
}
