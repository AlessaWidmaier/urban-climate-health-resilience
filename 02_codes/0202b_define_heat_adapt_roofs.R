################################################################################
#NAME:         0202b_define_heat_adapt_roofs.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get baseline roof albedo and the cooling potential of reflective
#              roofs in each city grid cell
#RUNNING TIME: 2-12 min
################################################################################




################################################################################
#SECTION 1: LOAD DATA
################################################################################

#Display starting message
cat(green("\n\nDefining heat adaptation pathway for cool roofs started."))


#Read roof coverage and albedo from the first band of each U-Surf map
roof_dir <- file.path(path$adapt, "heat")
usurf_dir <- file.path(path$raw, "07_adapt/heat/USurf_1km_geotiff_v1.1/USurf_1km_geotiff_v1.1")
roof_coverage <- rast(file.path(usurf_dir, "global_WTLUNIT_ROOF_1km_masked_QC_v1.1.tif"))[[1]]
roof_albedo <- rast(file.path(usurf_dir, "global_ALB_ROOF_1km_masked_gapfilled_QC_v1.1.tif"))[[1]]


#Align city fragments with U-Surf and use the same 1 km grid as for trees
city_frag <- terra::vect(file.path(path$geo, "city_frag.gpkg")) %>%
  st_as_sf() %>%
  st_make_valid() %>%
  st_transform(terra::crs(roof_albedo))
city_grid <- rast(population_raster_path(2020))
roof_cells <- readRDS(file.path(roof_dir, "cooling_cells.rds")) %>%
  select(cell_id, grid_row, fragment_id, boundary_year)




################################################################################
#SECTION 2: GET ROOF COVERAGE AND ALBEDO
################################################################################

#2.1: Estimates by city and fragment ------------------------------------------

#Weight albedo by roof area within each polygon
get_albedo <- function(areas){
  exactextractr::exact_extract(roof_albedo, areas, fun = "weighted_mean", weights = roof_coverage,
                              coverage_area = TRUE, default_weight = 0, progress = FALSE)
}


#Get baseline albedo for each city fragment
cat(green("\nGetting roof albedo by city fragment."))
city_roofs <- st_drop_geometry(city_frag) %>%
  mutate(roof_albedo_baseline = get_albedo(city_frag))


#Combine fragments within each country for cities crossing national borders
cat(green("\nGetting roof coverage and albedo by city and boundary year."))
cities <- city_frag %>%
  select(city_id, city_name, country_id, boundary_year) %>%
  st_transform(6933) %>%
  group_by(city_id, country_id, boundary_year) %>%
  summarise(city_name = first(city_name), .groups = "drop") %>%
  st_transform(terra::crs(roof_albedo))


#Get city averages to fill gaps in the fragment and grid cell data
roof_city_source <- st_drop_geometry(cities) %>%
  mutate(roof_coverage_city = exactextractr::exact_extract(roof_coverage, cities, fun = "mean",
                                                          coverage_area = TRUE, progress = FALSE),
         roof_albedo_city = get_albedo(cities))



#2.2: Missing roof data -------------------------------------------------------

#Use only cities with observations for both roof coverage and albedo
points <- st_geometry(cities) %>% st_transform(6933) %>% st_point_on_surface() %>% st_transform(crs_choice)
observed <- is.finite(roof_city_source$roof_coverage_city) & is.finite(roof_city_source$roof_albedo_city)
rows <- seq_len(nrow(cities))
donor <- rep(NA_integer_, length(rows))


#Find the closest city in the same year, looking outside the country only if necessary
by_country <- split(rows, list(cities$country_id, cities$boundary_year), drop = TRUE)
by_year <- split(rows, cities$boundary_year)
for(group in c(by_country, by_year)){
  gaps <- group[!observed[group] & is.na(donor[group])]
  available <- group[observed[group]]
  if(!length(gaps) || !length(available)) next
  donor[gaps] <- available[st_nearest_feature(points[gaps], points[available])]
}
stopifnot(all(observed | !is.na(donor)))


#Record the distance to the matched city and fill only the missing values
gaps <- which(!observed)
distance_km <- rep(NA_real_, length(rows))
distance_km[gaps] <- as.numeric(st_distance(points[gaps], points[donor[gaps]], by_element = TRUE)) / 1000
roof_city_source <- roof_city_source %>%
  mutate(donor_city_id = city_id[donor], donor_city_name = city_name[donor],
         donor_country_id = country_id[donor], donor_distance_km = distance_km,
         method = ifelse(country_id == donor_country_id, "nearest_city_same_country",
                         "nearest_city_other_country"),
         roof_coverage_city_method = ifelse(is.finite(roof_coverage_city), "within_city", method),
         roof_albedo_city_method = ifelse(is.finite(roof_albedo_city), "within_city", method),
         roof_coverage_city = coalesce(roof_coverage_city, roof_coverage_city[donor]),
         roof_albedo_city = coalesce(roof_albedo_city, roof_albedo_city[donor])) %>%
  select(-method)


#Retain observed albedo and use the city estimate for missing fragments
city_roofs <- city_roofs %>%
  left_join(roof_city_source %>%
              select(city_id, country_id, boundary_year, roof_albedo_city, roof_albedo_city_method),
            by = c("city_id", "country_id", "boundary_year"), relationship = "many-to-one") %>%
  mutate(roof_albedo_observed = roof_albedo_baseline,
         roof_albedo_matching_method = ifelse(is.finite(roof_albedo_baseline), "observed",
                                              roof_albedo_city_method),
         roof_albedo_baseline = coalesce(roof_albedo_baseline, roof_albedo_city),
         roof_albedo_increase_max = pmax(roof_albedo_target - roof_albedo_baseline, 0)) %>%
  select(-roof_albedo_city, -roof_albedo_city_method)




################################################################################
#SECTION 3: GET COOLING FROM COOL ROOFS
################################################################################

#3.1: Change in neighbourhood albedo ------------------------------------------

#Average roof coverage over the 1 km population grid
cat(green("\nMapping roof coverage to the population grid."))
coverage_grid <- terra::project(roof_coverage, city_grid, method = "average")
grid_rows <- sort(unique(roof_cells$grid_row))
coverage <- terra::extract(coverage_grid, grid_rows, raw = TRUE)[, 1]


#Weight the potential increase in roof albedo by the share of each grid cell covered by roofs
roof_cooling_cells <- roof_cells %>%
  mutate(roof_coverage = coverage[match(grid_row, grid_rows)]) %>%
  left_join(city_roofs %>% select(fragment_id, boundary_year, city_id, city_name, country_id,
                                  roof_albedo_matching_method, roof_albedo_increase_max),
            by = c("fragment_id", "boundary_year"), relationship = "many-to-one") %>%
  left_join(roof_city_source %>% select(city_id, country_id, boundary_year,
                                        roof_coverage_city, roof_coverage_city_method),
            by = c("city_id", "country_id", "boundary_year"), relationship = "many-to-one") %>%
  mutate(roof_data_observed = is.finite(roof_coverage) & roof_albedo_matching_method == "observed",
         roof_coverage_matching_method = ifelse(is.finite(roof_coverage), "observed", roof_coverage_city_method),
         roof_coverage = coalesce(roof_coverage, roof_coverage_city),
         roof_data_available = is.finite(roof_coverage) & is.finite(roof_albedo_increase_max),
         roof_neighbourhood_albedo_increase_max = roof_coverage * roof_albedo_increase_max)


#Record where roof data came from for each city and boundary year
other_cities <- c("nearest_city_same_country", "nearest_city_other_country")
roof_matching_tracker <- roof_cooling_cells %>%
  group_by(city_id, city_name, country_id, boundary_year) %>%
  summarise(cell_boundary_rows = n(),
            roof_coverage_within_city_rows = sum(roof_coverage_matching_method == "within_city"),
            roof_coverage_across_city_rows = sum(roof_coverage_matching_method %in% other_cities),
            roof_coverage_across_country_rows = sum(roof_coverage_matching_method == "nearest_city_other_country"),
            roof_albedo_within_city_rows = sum(roof_albedo_matching_method == "within_city"),
            roof_albedo_across_city_rows = sum(roof_albedo_matching_method %in% other_cities),
            roof_albedo_across_country_rows = sum(roof_albedo_matching_method == "nearest_city_other_country"),
            across_city_matching = roof_coverage_across_city_rows + roof_albedo_across_city_rows > 0,
            across_country_matching = roof_coverage_across_country_rows + roof_albedo_across_country_rows > 0,
            unresolved_rows = sum(!roof_data_available), .groups = "drop") %>%
  left_join(roof_city_source, by = c("city_id", "city_name", "country_id", "boundary_year"),
            relationship = "one-to-one")



#3.2: Maximum daytime cooling -------------------------------------------------

#Vary uptake for the central estimate and cooling effectiveness at medium uptake
roof_adapt_scenarios <- crossing(adapt_scale = names(heat_scale_factors),
                                  roof_variant = names(roof_cooling_coefficients)) %>%
  filter(roof_variant == "med" | adapt_scale == "med") %>%
  mutate(source_variant = ifelse(roof_variant == "med", "roofs", paste0("roofs_", roof_variant)),
         adapt_scenario = paste0("adapt_", adapt_scale),
         heat_scale_factor = as.numeric(heat_scale_factors[adapt_scale]),
         roof_coefficient = as.numeric(roof_cooling_coefficients[roof_variant]),
         roof_target_albedo = roof_albedo_target,
         daytime_to_mean_factor = heat_day_to_mean_factor)


#Apply the Krayenhoff et al. (2021) coefficients per 0.1 increase in neighbourhood albedo
roof_cooling_cells <- roof_cooling_cells %>%
  select(cell_id, fragment_id, boundary_year, roof_data_available, roof_data_observed,
         roof_coverage_matching_method, roof_albedo_matching_method, roof_neighbourhood_albedo_increase_max)
effects <- filter(roof_adapt_scenarios, adapt_scale == "med")
for(variant in names(roof_cooling_coefficients)){
  coefficient <- effects$roof_coefficient[effects$roof_variant == variant]
  roof_cooling_cells[[paste0("cooling_roofs_day_c_", variant)]] <-
    roof_cooling_cells$roof_neighbourhood_albedo_increase_max * coefficient / 0.10
}




################################################################################
#SECTION 4: SAVE AND CLOSE
################################################################################

#Save baseline albedo, cooling potential and the record of matched cities
saveRDS(city_roofs, file.path(roof_dir, "roof_albedo_baseline.rds"))
saveRDS(roof_cooling_cells, file.path(roof_dir, "roof_cooling_cells.rds"))
write_csv(roof_matching_tracker, file.path(roof_dir, "roof_matching_tracker.csv"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nDefining heat adaptation pathway for cool roofs complete."))
