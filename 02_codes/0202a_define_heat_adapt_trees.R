################################################################################
#NAME:         0202a_define_heat_adapt_trees.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Estimate the scope for additional tree cover and the associated
#              cooling in each 1 km city grid cell
#RUNNING TIME: 45 min to 3 hours
################################################################################




################################################################################
#SECTION 1: MISCELLANEOUS
################################################################################

#Display starting message
cat(green("\n\nDefining heat adaptation pathway for urban tree cover started."))


#Define folders
heat_dir <- file.path(path$raw, "07_adapt/heat")
tree_dir <- file.path(heat_dir, "DataDryadArchive_McDonald_et_al_final/Data/R")
output_dir <- file.path(path$adapt, "heat")
dir_create(output_dir)




################################################################################
#SECTION 2: LOAD MCDONALD DATA
################################################################################

#2.1: Temperature, elevation, land cover and population ------------------------

#Read only the columns needed from each of the McDonald files
read_tree_csv <- function(file, columns){
  data.table::fread(file.path(tree_dir, file), select = columns, showProgress = FALSE)
}


#Identify the grid cells and functional urban areas (FUAs)
cat(green("\nReading McDonald grid cells."))
tree_data <- read_tree_csv("Area_km.csv", c("system:index", "Area", "eFUA_ID", "fid"))
inputs <- list(AT_km.csv = "AT_day_summer", DEM_km.csv = "DEM",
               LC_km.csv = c("ESABuilt", "ESAGrass", "ESATree"),
               ESA_km_other.csv = c("ESABare", "ESACrop", "ESAHerb", "ESAMang",
                                    "ESAShrub", "ESASnow", "ESAWater"),
               Pop_km.csv = "Landscan_pop")


#Add the data one file at a time after checking the order of the grid cells
for(file in names(inputs)){
  columns <- inputs[[file]]
  values <- read_tree_csv(file, c("system:index", columns))
  stopifnot(identical(tree_data[["system:index"]], values[["system:index"]]))
  tree_data[, (columns) := values[, columns, with = FALSE]]
  rm(values)
}
tree_data[, "system:index" := NULL]


#Check the order of the coordinates by FUA and feature ID and add aridity by point ID
coords <- read_tree_csv("EVI_km_global.csv", c("OID_", "eFUA_ID", "fid", "Latitude", "Longitude"))
stopifnot(identical(as.numeric(tree_data$eFUA_ID), as.numeric(coords$eFUA_ID)),
          identical(as.numeric(tree_data$fid), as.numeric(coords$fid)))
tree_data[, `:=`(OID_ = coords$OID_, Latitude = coords$Latitude, Longitude = coords$Longitude)]
aridity <- read_tree_csv("EVI_kn_AI_and_Koppen.csv",
                         c("EVI_km_point", "ai_v3_yr_water_as_noData_awi_pm_sr_yr"))
tree_data[aridity, on = .(OID_ = EVI_km_point), AI := i.ai_v3_yr_water_as_noData_awi_pm_sr_yr / 10000]
rm(coords, aridity)



#2.2: Land cover and aridity --------------------------------------------------

#Keep functional urban areas with at least ten grid cells
tree_data[, FUA_n := .N, by = eFUA_ID]
tree_data <- tree_data[FUA_n >= 10]


#Use the original denominators for tree and water cover until the model has been fitted
tree_data[, ESA_total := ESABuilt + ESAGrass + ESATree + ESABare + ESACrop + ESAHerb +
                          ESAMang + ESAShrub + ESASnow + ESAWater]
tree_data <- tree_data[, .(eFUA_ID, Latitude, Longitude, Landscan_pop, AT_day_summer, DEM, AI,
                           Imp.fraq = ESABuilt / ESA_total,
                           Bare.fraq = ESABare / ESA_total,
                           Crop.fraq = ESACrop / ESA_total,
                           Low.veg.fraq = (ESAShrub + ESAHerb + ESAGrass) / ESA_total,
                           Tree.fraq = (ESATree + ESAMang) / Area,
                           Water.fraq = (ESAWater + ESASnow) / Area)]
landcover <- c("Imp.fraq", "Bare.fraq", "Crop.fraq", "Low.veg.fraq", "Tree.fraq", "Water.fraq")
tree_data[, landcover_total := rowSums(.SD), .SDcols = landcover]


#Group cells by aridity
aridity_labels <- c("Arid", "Semi-Arid", "Dry subhumid", "Humid")
tree_data[, AI.cat := cut(AI, breaks = c(0, 0.20, 0.50, 0.65, 7), labels = aridity_labels,
                          include.lowest = TRUE)]




################################################################################
#SECTION 3: ESTIMATE COOLING FROM ADDITIONAL TREE COVER
################################################################################

#3.1: McDonald daytime air temperature model ----------------------------------

#Get deviations from the FUA mean for each variable in the model
mean_or_na <- function(x){
  if(all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}
predictors <- c("Tree.fraq", "Water.fraq", "Bare.fraq", "Imp.fraq", "DEM")
anomalies <- c("AT.day.anom", paste0(predictors, ".anom"))
tree_data[, (anomalies) := lapply(.SD, function(x) x - mean_or_na(x)),
          by = eFUA_ID, .SDcols = c("AT_day_summer", predictors)]


#Draw 100,000 cells and retain those about 3 km or more apart
set.seed(10301)
candidates <- which(complete.cases(tree_data[, .(Latitude, Longitude)]))
sample_rows <- sample(candidates, min(100000L, length(candidates)))
sample_cells <- tree_data[sample_rows]
window <- spatstat.geom::owin(xrange = range(sample_cells$Longitude), yrange = range(sample_cells$Latitude))
points <- spatstat.geom::ppp(sample_cells$Longitude, sample_cells$Latitude,
                             window = window, checkdup = FALSE)
distance <- spatstat.geom::nndist(points)


#Estimate the effect of land cover and elevation separately for each aridity group
final_day_at <- lm(AT.day.anom ~ AI.cat:(Tree.fraq.anom + Water.fraq.anom + Bare.fraq.anom +
                                          Imp.fraq.anom + DEM.anom) - 1,
                   data = sample_cells[distance >= 3 / 111], na.action = na.exclude, model = FALSE)
stopifnot(!anyNA(coef(final_day_at)))
tree_data[, (anomalies) := NULL]



#3.2: Scope for increasing tree cover -----------------------------------------

#Keep the original shares for prediction and rescale the six land cover shares to sum to one
model_cover <- predictors[1:4]
tree_data[, (paste0("Model.", model_cover)) := .SD, .SDcols = model_cover]
tree_data[is.finite(landcover_total) & landcover_total > 0,
          (landcover) := lapply(.SD, `/`, landcover_total), .SDcols = landcover]


#Get the 90th percentile of tree cover in cells with similar aridity and impervious cover
tree_data[, Imp.cat := cut(Imp.fraq, breaks = seq(0, 1, 0.125), include.lowest = TRUE)]
tree_data[!is.na(AI.cat) & !is.na(Imp.cat), tree_target := quantile(Tree.fraq, 0.9, na.rm = TRUE),
          by = .(AI.cat, Imp.cat)]


#Limit additional tree cover to the area available for planting
tree_data[, plantable := 1 - Imp.fraq - Water.fraq - Crop.fraq]
tree_data[, tree_target := pmax(Tree.fraq, pmin(tree_target, plantable))]
tree_data[, tree_increase_max := tree_target - Tree.fraq]


#Get the mix of low vegetation, impervious surfaces and bare ground in each cell and FUA
get_mix <- function(low, imp, bare){
  total <- low + imp + bare
  list(fifelse(total > 0, low / total, 1), fifelse(total > 0, imp / total, 0),
       fifelse(total > 0, bare / total, 0))
}
tree_data[, c("cell_low", "cell_imp", "cell_bare") := get_mix(Low.veg.fraq, Imp.fraq, Bare.fraq)]
tree_data[, c("fua_low", "fua_imp", "fua_bare") := get_mix(mean_or_na(Low.veg.fraq),
                                                          mean_or_na(Imp.fraq), mean_or_na(Bare.fraq)),
          by = eFUA_ID]


#Give the FUA mix more weight in cells with higher initial tree cover
tree_data[, `:=`(low = Tree.fraq * fua_low + (1 - Tree.fraq) * cell_low,
                imp = Tree.fraq * fua_imp + (1 - Tree.fraq) * cell_imp,
                bare = Tree.fraq * fua_bare + (1 - Tree.fraq) * cell_bare)]
tree_data[, total := low + imp + bare]


#Replace land cover with trees and rescale the resulting shares
tree_data[, `:=`(New.Tree.fraq = tree_target, New.Water.fraq = Water.fraq, New.Crop.fraq = Crop.fraq,
                New.Imp.fraq = pmax(Imp.fraq - tree_increase_max * (imp / total), 0),
                New.Bare.fraq = pmax(Bare.fraq - tree_increase_max * (bare / total), 0),
                New.Low.veg.fraq = pmax(Low.veg.fraq - tree_increase_max * (low / total), 0))]
new_cover <- paste0("New.", landcover)
tree_data[, new_total := rowSums(.SD), .SDcols = new_cover]
tree_data[is.finite(new_total) & new_total > 0,
          (new_cover) := lapply(.SD, `/`, new_total), .SDcols = new_cover]



#3.3: Daytime cooling at maximum tree cover -----------------------------------

#Express changes on the scale used to fit the model and hold elevation fixed
changes <- paste0("Delta.", predictors)
tree_data[, `:=`(Delta.Tree.fraq = New.Tree.fraq * landcover_total - Model.Tree.fraq,
                Delta.Water.fraq = New.Water.fraq * landcover_total - Model.Water.fraq,
                Delta.Bare.fraq = New.Bare.fraq * landcover_total - Model.Bare.fraq,
                Delta.Imp.fraq = New.Imp.fraq * landcover_total - Model.Imp.fraq,
                Delta.DEM = 0)]
tree_data[is.finite(tree_increase_max) & abs(tree_increase_max) <= 1e-12, (changes) := 0]


#Apply the coefficients for each aridity group
tree_data[, cooling_tasmax_c := NA_real_]
for(group in aridity_labels){
  rows <- which(tree_data$AI.cat == group)
  coefficients <- coef(final_day_at)[paste0("AI.cat", group, ":", predictors, ".anom")]
  change <- as.matrix(tree_data[rows, ..changes])
  tree_data[rows, cooling_tasmax_c := -as.numeric(change %*% coefficients)]
}


#Calibrate population-weighted cooling to McDonald et al. before matching cells to project cities
mean_cooling <- tree_data[is.finite(cooling_tasmax_c) & is.finite(Landscan_pop) & Landscan_pop > 0,
                          weighted.mean(cooling_tasmax_c, Landscan_pop)]
stopifnot(is.finite(mean_cooling), mean_cooling > 0)
calibration <- tree_max_cool_popweight / mean_cooling
tree_data <- tree_data[, .(eFUA_ID, Latitude, Longitude, Landscan_pop, Imp.fraq, AI.cat,
                           tree_cover_current = Tree.fraq, tree_cover_target_max = New.Tree.fraq,
                           tree_cover_increase_max = tree_increase_max,
                           cooling_tasmax_c = cooling_tasmax_c * calibration)]
rm(change, sample_cells)
gc()




################################################################################
#SECTION 4: CONVERT ZHAO SURFACE COOLING TO AIR TEMPERATURE COOLING
################################################################################

#4.1: Aridity in cells with missing observations ------------------------------

#Find the most common aridity group by population, giving cells equal weight if unpopulated
weighted_mode_or_na <- function(x, weights){
  valid_values <- !is.na(x)
  if(!any(valid_values)) return(NA_character_)
  x <- as.character(x[valid_values])
  weights <- weights[valid_values]
  weights[!is.finite(weights) | weights < 0] <- 0
  if(sum(weights) == 0) weights <- rep(1, length(weights))
  category_weights <- tapply(weights, x, sum)
  names(category_weights)[which.max(category_weights)]
}


#Use population weights for the FUA centres and cooling estimates
get_weights <- function(pop){
  valid <- is.finite(pop) & pop > 0
  if(any(valid)) fifelse(valid, pop, 0) else rep(1, length(pop))
}


#Match points by geographical distance
get_nearest <- function(from, to){
  as_points <- function(x) st_as_sf(as.data.frame(x), coords = c("Longitude", "Latitude"), crs = 4326)
  st_nearest_feature(as_points(from), as_points(to))
}


#Group cells by the share of impervious land in McDonald et al., Table 1
tree_data[, impervious_band := cut(Imp.fraq, breaks = c(0, 0.25, 0.50, 0.75, Inf),
                                   labels = c("0-25", "25-50", "50-75", "75-100"), right = FALSE)]
tree_data[, zhao_ai_cat := as.character(AI.cat)]


#Use the nearest cell with known aridity in the same FUA
cat(green("\nMatching cells with missing aridity data."))
has_coords <- is.finite(tree_data$Longitude) & is.finite(tree_data$Latitude)
needs_group <- !is.na(tree_data$impervious_band) & !is.na(tree_data$eFUA_ID)
missing_rows <- which(needs_group & has_coords & is.na(tree_data$AI.cat))
donor_rows <- which(has_coords & !is.na(tree_data$AI.cat) &
                      tree_data$eFUA_ID %in% tree_data$eFUA_ID[missing_rows])
missing_by_fua <- split(missing_rows, tree_data$eFUA_ID[missing_rows])
donors_by_fua <- split(donor_rows, tree_data$eFUA_ID[donor_rows])
for(fua in intersect(names(missing_by_fua), names(donors_by_fua))){
  missing <- missing_by_fua[[fua]]
  donors <- donors_by_fua[[fua]]
  nearest <- get_nearest(tree_data[missing, .(Longitude, Latitude)],
                         tree_data[donors, .(Longitude, Latitude)])
  tree_data[missing, zhao_ai_cat := tree_data$zhao_ai_cat[donors[nearest]]]
}


#Use the FUA's most common aridity group where coordinates are missing
fua_aridity <- tree_data[!is.na(AI.cat) & !is.na(eFUA_ID),
                         .(group = weighted_mode_or_na(zhao_ai_cat, Landscan_pop)), by = eFUA_ID]
missing_rows <- which(needs_group & is.na(tree_data$zhao_ai_cat))
tree_data[missing_rows, zhao_ai_cat := fua_aridity$group[match(eFUA_ID, fua_aridity$eFUA_ID)]]


#Get the population-weighted centre of each FUA
fua_points <- tree_data[has_coords & !is.na(eFUA_ID), {
  weights <- get_weights(Landscan_pop)
  list(Longitude = weighted.mean(Longitude, weights, na.rm = TRUE),
       Latitude = weighted.mean(Latitude, weights, na.rm = TRUE))
}, by = eFUA_ID]


#Use the closest FUA where aridity is missing throughout the FUA
missing_rows <- which(needs_group & is.na(tree_data$zhao_ai_cat))
missing_fuas <- fua_points[eFUA_ID %in% tree_data$eFUA_ID[missing_rows]]
donor_fuas <- merge(fua_points, fua_aridity, by = "eFUA_ID", sort = FALSE)
if(nrow(missing_fuas) > 0 && nrow(donor_fuas) > 0){
  nearest <- get_nearest(missing_fuas, donor_fuas)
  tree_data[missing_rows, zhao_ai_cat := donor_fuas$group[nearest][match(eFUA_ID, missing_fuas$eFUA_ID)]]
}



#4.2: Ratio of air to surface temperature cooling -----------------------------

#Get the ratios by aridity and impervious cover from McDonald et al., Table 1
zhao_lstat_lookup <- tribble(
  ~zhao_ai_cat,     ~impervious_band, ~lst_tce_c, ~at_tce_c,
  "Arid",           "0-25",                 0.95,       0.27,
  "Arid",           "25-50",                0.94,       0.27,
  "Arid",           "50-75",                0.90,       0.26,
  "Arid",           "75-100",               0.85,       0.25,
  "Semi-Arid",      "0-25",                 0.56,       0.12,
  "Semi-Arid",      "25-50",                0.60,       0.13,
  "Semi-Arid",      "50-75",                0.62,       0.13,
  "Semi-Arid",      "75-100",               0.64,       0.14,
  "Dry subhumid",   "0-25",                 0.51,       0.09,
  "Dry subhumid",   "25-50",                0.61,       0.10,
  "Dry subhumid",   "50-75",                0.67,       0.11,
  "Dry subhumid",   "75-100",               0.73,       0.12,
  "Humid",          "0-25",                 0.42,       0.08,
  "Humid",          "25-50",                0.62,       0.09,
  "Humid",          "50-75",                0.73,       0.10,
  "Humid",          "75-100",               0.82,       0.12) %>%
  mutate(zhao_surface_to_air_factor = at_tce_c / lst_tce_c)


#Use the global ratio only where no local estimate is available
tree_data[as.data.table(zhao_lstat_lookup), on = .(zhao_ai_cat, impervious_band),
          zhao_surface_to_air_factor := i.zhao_surface_to_air_factor]
tree_data[!is.finite(zhao_surface_to_air_factor),
          zhao_surface_to_air_factor := zhao_global_surface_to_air_factor]
tree_cooling_grid <- tree_data[, .(eFUA_ID, Latitude, Longitude, Landscan_pop, tree_cover_current,
                                   tree_cover_target_max, tree_cover_increase_max, cooling_tasmax_c,
                                   zhao_surface_to_air_factor, mcd_grid_row = .I)]
rm(tree_data)




################################################################################
#SECTION 5: MATCH TREE COVER AND COOLING TO CITIES
################################################################################

#5.1: City grid by boundary year ----------------------------------------------

#Read the city fragments for each boundary year
city_frag <- st_read(file.path(path$geo, "city_frag.gpkg"), quiet = TRUE) %>%
  select(fragment_id, boundary_year, city_id, country_id, ihme_loc_id) %>%
  st_make_valid() %>%
  st_transform(4326)
fragments <- st_drop_geometry(city_frag) %>% as_tibble()


#Use the same 2020 population grid for all years
cat(green("\nGetting the area and population of each grid cell within the city boundaries."))
city_grid_template <- terra::rast(population_raster_path(2020))
terraOptions(memfrac = 0.6, todisk = TRUE, progress = 0)
grid <- c(city_grid_template, terra::cellSize(city_grid_template, unit = "m"))
names(grid) <- c("population", "area")
polygons <- st_transform(city_frag, terra::crs(city_grid_template)) %>% terra::vect()


#Weight population and area by the fraction of each cell inside the fragment
city_grid_cells <- terra::extract(grid, polygons, cells = TRUE, xy = TRUE, exact = TRUE, ID = TRUE) %>%
  as_tibble() %>%
  rename(cell_coverage_fraction = any_of(c("fraction", "weight"))) %>%
  filter(is.finite(cell_coverage_fraction), cell_coverage_fraction > 0) %>%
  mutate(fragment_id = fragments$fragment_id[ID]) %>%
  left_join(fragments, by = "fragment_id", relationship = "many-to-one") %>%
  transmute(cell_id = paste(city_id, country_id, ihme_loc_id, cell, sep = "_"), grid_row = cell,
            fragment_id, boundary_year, city_id, Longitude = x, Latitude = y, cell_coverage_fraction,
            Landscan_pop = pmax(replace_na(population, 0), 0) * cell_coverage_fraction,
            cell_area_m2 = area * cell_coverage_fraction)
stopifnot(!anyDuplicated(city_grid_cells[c("cell_id", "boundary_year")]))
rm(grid, polygons)



#5.2: Cells with McDonald data ------------------------------------------------

#Match McDonald cell centres to city fragments in groups of 250,000
cat(green("\nMatching McDonald cells to city fragments."))
valid <- which(has_coords & is.finite(tree_cooling_grid$cooling_tasmax_c) &
                 is.finite(tree_cooling_grid$tree_cover_increase_max))
chunks <- split(valid, ceiling(seq_along(valid) / 250000))
fragment_matches <- map(chunks, function(rows){
  tree_cooling_grid[rows, .(mcd_grid_row, Longitude, Latitude)] %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) %>%
    st_join(select(city_frag, fragment_id), join = st_intersects, left = FALSE) %>%
    st_drop_geometry() %>%
    as.data.table()
}) %>%
  rbindlist()


#Get the corresponding cell on the 2020 population grid
source_points <- tree_cooling_grid[has_coords, .(Longitude, Latitude)] %>%
  terra::vect(geom = c("Longitude", "Latitude"), crs = "EPSG:4326") %>%
  terra::project(terra::crs(city_grid_template))
tree_cooling_grid[, city_grid_row := NA_integer_]
tree_cooling_grid[has_coords, city_grid_row := terra::cellFromXY(city_grid_template,
                                                                terra::crds(source_points))]
rm(source_points)


#Weight tree cover and cooling by the population in each McDonald cell
source_columns <- c("tree_cover_current", "tree_cover_target_max", "cooling_tasmax_c",
                    "zhao_surface_to_air_factor")
get_source_means <- function(data, by_columns){
  data[is.finite(cooling_tasmax_c), {
    weights <- get_weights(Landscan_pop)
    lapply(.SD, weighted.mean, w = weights, na.rm = TRUE)
  }, by = by_columns, .SDcols = source_columns] %>%
    as_tibble()
}


#Get the mean for each grid cell within the fragment
matched <- tree_cooling_grid[fragment_matches, on = "mcd_grid_row", nomatch = 0]
direct <- get_source_means(matched, c("fragment_id", "city_grid_row"))


#Count each source cell once per city across all boundary years
covered <- matched %>%
  as_tibble() %>%
  left_join(select(fragments, fragment_id, city_id), by = "fragment_id") %>%
  arrange(city_id, mcd_grid_row) %>%
  distinct(city_id, mcd_grid_row, .keep_all = TRUE) %>%
  as.data.table() %>%
  get_source_means(c("city_id", "city_grid_row"))
rm(matched, fragment_matches)
gc()



#5.3: Cells without McDonald data in partially covered cities -----------------

#Get the row and column of each grid cell and identify gaps within cities
grid_rows <- sort(unique(city_grid_cells$grid_row))
positions <- terra::rowColFromCell(city_grid_template, grid_rows)
grid_positions <- tibble(city_grid_row = grid_rows, grid_y = positions[, 1], grid_x = positions[, 2])
uncovered <- city_grid_cells %>%
  distinct(city_id, city_grid_row = grid_row) %>%
  semi_join(covered, by = "city_id") %>%
  anti_join(covered, by = c("city_id", "city_grid_row")) %>%
  left_join(grid_positions, by = "city_grid_row")


#Find the closest covered cells in the same city, allowing for up to eight ties
cat(green("\nFinding the nearest cells with tree cover data in each city."))
by_city <- covered %>%
  left_join(grid_positions, by = "city_grid_row") %>%
  split(.$city_id)
get_nearby <- function(cells){
  donors <- by_city[[as.character(cells$city_id[1])]]
  window <- spatstat.geom::owin(xrange = range(c(cells$grid_x, donors$grid_x)) + c(-0.5, 0.5),
                                 yrange = range(c(cells$grid_y, donors$grid_y)) + c(-0.5, 0.5))
  from <- spatstat.geom::ppp(cells$grid_x, cells$grid_y, window = window, checkdup = FALSE)
  to <- spatstat.geom::ppp(donors$grid_x, donors$grid_y, window = window, checkdup = FALSE)
  k <- seq_len(min(8L, nrow(donors)))
  distances <- as.matrix(spatstat.geom::nncross(from, to, what = "dist", k = k))
  index <- as.matrix(spatstat.geom::nncross(from, to, what = "which", k = k))
  closest <- abs(distances - distances[, 1]) < 1e-8


  #Average across equally close neighbours
  nearby <- select(cells, city_id, city_grid_row)
  for(column in source_columns){
    estimates <- matrix(donors[[column]][index], nrow = nrow(cells))
    nearby[[column]] <- rowSums(estimates * closest) / rowSums(closest)
  }
  nearby
}


#Combine observed and imputed cells within each city
nearby <- split(uncovered, uncovered$city_id) %>% map(get_nearby)
local_cells <- bind_rows(covered, bind_rows(nearby))
stopifnot(nrow(local_cells) == nrow(covered) + nrow(uncovered))
rm(by_city, nearby)



#5.4: Cities without McDonald data --------------------------------------------

#Keep only FUAs with valid cooling estimates
fua_source <- get_source_means(tree_cooling_grid, "eFUA_ID") %>%
  filter(!is.na(eFUA_ID), if_all(all_of(source_columns), is.finite))
fua_centres <- fua_points %>%
  as_tibble() %>%
  semi_join(fua_source, by = "eFUA_ID") %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)


#Get one point inside each city using the boundary closest to 2020
city_points <- st_read(file.path(path$geo, "cities.gpkg"), quiet = TRUE) %>%
  group_by(city_id) %>%
  slice_min(abs(boundary_year - 2020), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  st_transform(6933)
st_geometry(city_points) <- st_point_on_surface(st_geometry(city_points))
city_points <- st_transform(city_points, 4326)


#Match each city to the closest FUA for cells without a local estimate
transfer <- tibble(city_id = city_points$city_id,
                   eFUA_ID = fua_centres$eFUA_ID[st_nearest_feature(city_points, fua_centres)]) %>%
  left_join(fua_source, by = "eFUA_ID") %>%
  select(-eFUA_ID)




################################################################################
#SECTION 6: GET COOLING BY CITY GRID CELL
################################################################################

#6.1: Zhao cooling efficiencies -----------------------------------------------

#Assign each city the cooling efficiencies of the nearest city in Zhao et al.
efficiencies <- c("tce.10.20", "tce.10.25", "tce.20.25", "tce.30.25", "tce.10.30")
zhao <- data.table::fread(file.path(heat_dir, "Zhao_et_al_2023/tree_cooling_efficiency.csv"),
                          select = c("lon", "lat", efficiencies)) %>%
  as_tibble() %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326)
zhao_city <- st_drop_geometry(zhao)[st_nearest_feature(city_points, zhao), ] %>%
  mutate(city_id = city_points$city_id)


#Interpolate cooling at 25 degrees using the midpoint of current and potential tree cover
calculate_zhao_cooling <- function(tree_cover_current, tree_cover_target, air_temperature,
                                   tce_10_20, tce_10_25, tce_20_25, tce_30_25, tce_10_30,
                                   surface_to_air_factor){
  midpoint <- 50 * (tree_cover_current + tree_cover_target)
  tce_at_25 <- case_when(
    midpoint <= 10 ~ tce_10_25,
    midpoint <= 20 ~ tce_10_25 + (midpoint - 10) / 10 * (tce_20_25 - tce_10_25),
    midpoint <= 30 ~ tce_20_25 + (midpoint - 20) / 10 * (tce_30_25 - tce_20_25),
    TRUE ~ tce_30_25)


  #Adjust for temperature and convert surface cooling to air cooling
  slope <- (tce_10_30 - tce_10_20) / 10
  increase <- 100 * pmax(tree_cover_target - tree_cover_current, 0)
  increase * pmax(tce_at_25 + slope * (air_temperature - 25), 0) * surface_to_air_factor
}



#6.2: Maximum additional tree cover and cooling -------------------------------

#Fill gaps first from the same city and then from the nearest FUA
cat(green("\nCalculating cooling under all three tree cover models."))
cooling <- city_grid_cells %>%
  left_join(direct, by = c("fragment_id", "grid_row" = "city_grid_row"), relationship = "many-to-one") %>%
  left_join(local_cells, by = c("city_id", "grid_row" = "city_grid_row"),
            suffix = c("", "_city"), relationship = "many-to-one") %>%
  left_join(transfer, by = "city_id", suffix = c("", "_fua"), relationship = "many-to-one")
for(column in source_columns){
  cooling[[column]] <- coalesce(cooling[[column]], cooling[[paste0(column, "_city")]],
                                cooling[[paste0(column, "_fua")]])
}


#Get the additional area covered by trees and cooling under McDonald and Krayenhoff
cooling <- cooling %>%
  select(all_of(names(city_grid_cells)), all_of(source_columns)) %>%
  left_join(zhao_city, by = "city_id", relationship = "many-to-one") %>%
  mutate(tree_cover_increase_max = pmax(tree_cover_target_max - tree_cover_current, 0),
         area_new_tree_cover_max_m2 = cell_area_m2 * tree_cover_increase_max,
         cooling_mcdonald_day_c_20 = cooling_tasmax_c,
         cooling_mcdonald_day_c_25 = cooling_tasmax_c,
         cooling_mcdonald_day_c_30 = cooling_tasmax_c,
         cooling_krayenhoff_day_c = tree_krayenhoff_coefficient * tree_cover_increase_max / 0.10)


#Get Zhao cooling at 20, 25 and 30 degrees
for(temp in c(20, 25, 30)){
  cooling[[paste0("cooling_zhao_day_c_", temp)]] <- with(cooling,
    calculate_zhao_cooling(tree_cover_current, tree_cover_target_max, temp,
                           tce.10.20, tce.10.25, tce.20.25, tce.30.25, tce.10.30,
                           zhao_surface_to_air_factor))
}




################################################################################
#SECTION 7: SAVE AND CLOSE
################################################################################

#Keep the grid, additional tree cover and cooling estimates for each boundary year
heat_cooling_city_cells <- cooling %>%
  select(all_of(names(city_grid_cells)), tree_cover_increase_max, area_new_tree_cover_max_m2,
         starts_with("cooling_mcdonald_day_c_"), cooling_krayenhoff_day_c,
         starts_with("cooling_zhao_day_c_")) %>%
  arrange(boundary_year, city_id, grid_row)
stopifnot(all(fragments$fragment_id %in% heat_cooling_city_cells$fragment_id),
          all(is.finite(cooling$cell_area_m2) & cooling$cell_area_m2 > 0),
          all(is.finite(cooling$area_new_tree_cover_max_m2) & cooling$area_new_tree_cover_max_m2 >= 0),
          all(vapply(select(heat_cooling_city_cells, starts_with("cooling_")),
                     function(x) all(is.finite(x)), logical(1))))
saveRDS(heat_cooling_city_cells, file.path(output_dir, "cooling_cells.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nDefining heat adaptation pathway for urban tree cover complete."))
