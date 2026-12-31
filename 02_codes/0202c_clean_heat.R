################################################################################
#NAME:         0202c_clean_heat.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get population exposure to daily temperatures with and without
#              tree planting and cool roofs
#RUNNING TIME: 2-5 days per scenario for five models and three periods with
#              local inputs and no checkpoints
################################################################################




################################################################################
#SECTION 1: SAVE AND RESUME COMPLETED MODEL YEARS
################################################################################

#Identify the exposure files for each model year
heat_checkpoint_files <- function(result, output_dir){
  file.path(output_dir, result$adapt_files$file)
}


#Mark a model year as complete once all its files have been written
save_heat_checkpoint <- function(result, signature, prefix, output_dir){
  files <- heat_checkpoint_files(result, output_dir)
  sizes <- file.size(files)
  hashes <- unname(tools::md5sum(files))
  if(length(files) == 0L || anyNA(sizes) || any(sizes == 0) || anyNA(hashes)){
    stop("Could not verify the heat model files for checkpoint ", basename(prefix), ".")
  }
  saveRDS(list(signature = signature, result = result, sizes = sizes, hashes = hashes),
          paste0(prefix, ".rds"))
  if(!file.create(paste0(prefix, ".ok"))){
    stop("Could not mark the heat checkpoint as complete: ", prefix)
  }
}


#Reuse results only if the inputs, code and saved files still match
read_heat_checkpoint <- function(folder, signature, output_dir){
  markers <- list.files(folder, pattern = "^cp.*\\.ok$", full.names = TRUE)
  for(marker in markers[order(file.mtime(markers), decreasing = TRUE)]){
    checkpoint <- tryCatch(readRDS(sub("\\.ok$", ".rds", marker)),
                           error = function(e) NULL, warning = function(w) NULL)
    if(is.null(checkpoint) || !identical(checkpoint$signature, signature)) next
    files <- heat_checkpoint_files(checkpoint$result, output_dir)
    if(!identical(file.size(files), checkpoint$sizes) ||
       !identical(unname(tools::md5sum(files)), checkpoint$hashes)) next
    return(checkpoint$result)
  }
  NULL
}


#Match the population pathway and output folder to the selected climate scenario
run_heat_scenario <- function(scenario){
  expected_pathway <- c(ssp245 = "SSP2", ssp370 = "SSP3")[[scenario]]
  stopifnot(identical(expected_pathway, socioeconomic_pathway), identical(basename(path$heat), scenario))


  #Use the same annual planting allocation as the manuscript estimates
  source(file.path(code_dir, "0202_heat_functions.R"), local = TRUE)


  #Display starting message
  cat(green("\n\nCleaning temperature data for ", scenario, " started."))




  ################################################################################
  #SECTION 2: LOAD DATA
  ################################################################################

  #2.1: City fragments and areas outside cities ---------------------------------

  #Read the boundaries and their allocation to each year
  city_frag_file <- file.path(path$geo, "city_frag.gpkg")
  noncity_file <- file.path(path$geo, "noncity.gpkg")
  boundary_years_file <- file.path(path$geo, "boundary_years.csv")
  city_frag_id_columns <- c("fragment_id", "boundary_year", "city_id", "city_name", "country_id", "ihme_loc_id")
  noncity_id_columns <- c("boundary_year", "country_id", "region_id", "ihme_loc_id")
  city_frag <- terra::vect(city_frag_file) %>% tidyterra::select(all_of(city_frag_id_columns))
  noncity <- terra::vect(noncity_file) %>% tidyterra::select(all_of(noncity_id_columns))
  ghsl_boundary_years <- read_csv(boundary_years_file, show_col_types = FALSE)


  #Use 2019-2023 for the baseline and five years centred on each projection year
  heat_time_slices <- bind_rows(
    tibble(year = heat_baseline_year, climate_year = heat_baseline_years),
    crossing(year = setdiff(years_heat, heat_baseline_year), offset = heat_slice_offsets) %>%
      transmute(year, climate_year = year + offset))
  years_heat_download <- sort(unique(heat_time_slices$climate_year))
  years_heat_rollout <- sort(unique(c(years_heat, heat_policy_start_year)))
  n_time_slice_years <- length(heat_slice_offsets)


  #Include the start of planting even if it falls between two projection years
  ghsl_boundary_years <- filter(ghsl_boundary_years, year %in% years_heat_rollout)
  stopifnot(setequal(ghsl_boundary_years$year, years_heat_rollout), !anyDuplicated(ghsl_boundary_years$year))


  #Create paths to annual population rasters used to measure heat exposure
  population_files <- set_names(
    vapply(years_heat_rollout, population_raster_path, character(1)), years_heat_rollout)



  #2.2: Read urban heat island (UHI) data ----------------------------------------

  #Read Yang city locations and identify the 2015-centred monthly SAT files
  uhi_dir <- file.path(path$raw, "05_heat/UHI_baseline")
  uhi_city_file <- file.path(uhi_dir, "CityInfo.csv")
  uhi_city <- read_csv(uhi_city_file)
  uhi_files <- crossing(year = 2013:2017, month = 1:12) %>%
    mutate(day_file = file.path(uhi_dir, "UHII_dataset", glue("SAT_Day_{year}_{month}.csv")),
           night_file = file.path(uhi_dir, "UHII_dataset", glue("SAT_Nig_{year}_{month}.csv")))


  #Identify the Huang maps for summer and winter, by day and night
  huang_uhi_dir <- file.path(path$raw, "05_heat/UHI_projections")
  huang_uhi_files <- function(pathway){
    suffixes <- c(summer_day = "day_sum", summer_night = "nig_sum",
                  winter_day = "day_win", winter_night = "nig_win")
    setNames(file.path(huang_uhi_dir, paste0("urban-", tolower(pathway), "_", suffixes, ".tif")),
             names(suffixes))
  }


  #Read changes in the urban heat island between 2015 and 2050
  read_huang_uhi <- function(pathway){
    files <- huang_uhi_files(pathway)
    uhi <- terra::rast(files)
    names(uhi) <- names(files)
    uhi
  }



  #2.3: Read heat adaptation data ------------------------------------------------

  #Match roof potential to the tree grid and apply the Krayenhoff coefficient from 00
  heat_tree_file <- file.path(path$adapt, "heat/cooling_cells.rds")
  heat_roof_file <- file.path(path$adapt, "heat/roof_cooling_cells.rds")
  heat_cooling_city_cells <- readRDS(heat_tree_file) %>%
    mutate(cooling_krayenhoff_day_c = tree_krayenhoff_coefficient * tree_cover_increase_max / 0.10) %>%
    left_join(readRDS(heat_roof_file) %>%
                select(cell_id, fragment_id, boundary_year, roof_neighbourhood_albedo_increase_max),
              by = c("cell_id", "fragment_id", "boundary_year"), relationship = "one-to-one")
  if(anyNA(heat_cooling_city_cells$roof_neighbourhood_albedo_increase_max)){
    stop("Missing roof data on the tree grid. Check roof_matching_tracker.csv from 0202b.")
  }


  #Allocate trees once for each level of uptake
  heat_rollout_scenarios <- tibble(adapt_scale = names(heat_scale_factors),
                                   heat_scale_factor = as.numeric(heat_scale_factors),
                                   adapt_scenario = paste0("adapt_", adapt_scale))


  #Combine tree and roof estimates and assess each measure separately at medium uptake
  heat_variants <- crossing(tree_variant = c("mcdonald", "zhao", "krayenhoff"),
                            effect = names(roof_cooling_coefficients)) %>%
    transmute(source_variant = paste0(tree_variant, "_roofs", if_else(effect == "med", "", paste0("_", effect))),
              tree_variant, roof_coefficient = as.numeric(roof_cooling_coefficients[effect]),
              main_specification = tree_variant == "mcdonald" & effect == "med") %>%
    bind_rows(tibble(source_variant = c("mcdonald", "roofs"), tree_variant = c("mcdonald", "none"),
                     roof_coefficient = c(0, roof_cooling_coefficients[["med"]]), main_specification = TRUE)) %>%
    mutate(intervention = case_when(tree_variant == "none" ~ "roofs", roof_coefficient == 0 ~ "trees",
                                    TRUE ~ "combined"))
  heat_adapt_scenarios <- crossing(heat_rollout_scenarios, heat_variants) %>%
    filter(intervention == "combined" | adapt_scale == "med")


  #Define heat-adaptation scenario columns
  heat_scenario_columns <- c("source_variant", "heat_scale_factor", "adapt_scale",
                             "adapt_scenario", "heat_policy_active", "heat_realised_potential_share")


  #Identify whether fully mature planting is active in a year
  heat_policy_active <- function(year) as.numeric(year >= heat_policy_start_year)




  ################################################################################
  #SECTION 3: DOWNLOAD NASA TEMPERATURE DATA
  ################################################################################

  #Get daily temperatures for the five climate models
  model_choices <- as_tibble(model_choices)
  n_models <- nrow(model_choices)
  stopifnot(identical(variable, "tas"), n_models == 5, !anyDuplicated(model_choices$model))
  out_dir <- file.path(path$raw, "05_heat/temp_projections")
  heat_output_dir <- path$heat
  dir_create(out_dir)
  dir_create(heat_output_dir)


  #Keep the individual model distributions for the uncertainty analysis
  dir_create(file.path(heat_output_dir, "adapt_by_model"))
  heat_checkpoint_dir <- file.path(heat_output_dir, "checkpoints")


  #Construct NASA AWS HTTPS URL
  make_nex_url <- function(model, scenario, climate_variant, variable, grid, year){
    glue("https://nex-gddp-cmip6.s3.amazonaws.com/",
         "NEX-GDDP-CMIP6/{model}/{scenario}/{climate_variant}/{variable}/",
         "{variable}_day_{model}_{scenario}_{climate_variant}_{grid}_{year}.nc")
  }


  #Use SSP2-4.5 for the common baseline in both scenarios
  download_table <- crossing(model_choices,
                              variable = variable,
                              year = years_heat_download) %>%
    mutate(experiment = if_else(year %in% heat_baseline_years, "ssp245", scenario),
           url = pmap_chr(list(model, experiment, climate_variant, variable, grid, year), make_nex_url),
           destfile = file.path(out_dir, basename(url)))


  #Download files that are not already stored locally
  download_one <- function(url, destfile){
    if(file.exists(destfile)) return(destfile)
    message("Downloading: ", basename(destfile))
    partial <- tempfile(pattern = "tas_", tmpdir = dirname(destfile), fileext = ".partial")
    on.exit(unlink(partial), add = TRUE)
    curl_download(url, partial, mode = "wb", quiet = FALSE)
    if(!file.rename(partial, destfile)) stop("Could not save temperature file: ", destfile)
    destfile
  }
  download_table <- download_table %>%
    mutate(downloaded_file = map2_chr(url, destfile, download_one))


  #Record the inputs and settings used to calculate exposure
  huang_pathways <- unique(c("SSP2", socioeconomic_pathway))
  checkpoint_inputs <- c(city_frag_file, noncity_file, boundary_years_file,
                         heat_tree_file, heat_roof_file, unname(population_files),
                         uhi_city_file, uhi_files$day_file, uhi_files$night_file,
                         unlist(lapply(huang_pathways, huang_uhi_files), use.names = FALSE),
                         download_table$downloaded_file)
  checkpoint_input_info <- file.info(checkpoint_inputs)
  if(anyNA(checkpoint_input_info$size) || any(checkpoint_input_info$size == 0)){
    stop("A required heat input is missing or empty: ",
         paste(checkpoint_inputs[is.na(checkpoint_input_info$size) |
                                 checkpoint_input_info$size == 0], collapse = ", "))
  }
  checkpoint_signature <- list(
    scenario = scenario, pathway = socioeconomic_pathway,
    script = unname(tools::md5sum(file.path(code_dir, c("0202c_clean_heat.R", "0202_heat_functions.R")))),
    input_files = checkpoint_inputs, bytes = checkpoint_input_info$size,
    modified = as.numeric(checkpoint_input_info$mtime),
    models = model_choices, time_slices = heat_time_slices,
    policy_start = heat_policy_start_year, adaptation = heat_adapt_scenarios,
    tree_coefficient = tree_krayenhoff_coefficient, roof_albedo = roof_albedo_target,
    day_to_mean = heat_day_to_mean_factor, bucket_width = heat_bucket_width)




  ################################################################################
  #SECTION 4: PREPARE DATA
  ################################################################################

  #4.1: Set raster-processing options and align polygons with temp grid ----------

  #Write large rasters to temporary storage
  terra::terraOptions(memfrac = 0.6, todisk = TRUE, progress = 0)


  #Use the first temperature file as the spatial template
  temp_template <- terra::rast(download_table$downloaded_file[1])


  #Repair polygons in a projected CRS, then align them with the temperature grid
  heat_geometry_crs <- 6933
  city_frag_projected_sf <- city_frag %>%
    st_as_sf() %>%
    st_transform(heat_geometry_crs) %>%
    st_make_valid()
  city_frag_sf <- city_frag_projected_sf %>%
    st_transform(terra::crs(temp_template))
  noncity_sf <- noncity %>%
    st_as_sf() %>%
    st_transform(heat_geometry_crs) %>%
    st_make_valid() %>%
    st_transform(terra::crs(temp_template))



  #4.2: Match UHI cities to project cities ---------------------------------------

  #Create whole-city geometries and internal representative points
  city_sf <- city_frag_projected_sf %>%
    select(city_id) %>%
    group_by(city_id) %>%
    summarise()
  city_points_sf <- suppressWarnings(st_point_on_surface(city_sf))


  #Convert Yang city locations to spatial points
  uhi_city_sf <- uhi_city %>%
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326) %>%
    st_transform(heat_geometry_crs)


  #Match Yang locations falling within project cities
  uhi_matches_direct <- st_join(city_sf, uhi_city_sf %>% select(UrbanId), join = st_contains, left = FALSE) %>%
    st_drop_geometry() %>%
    distinct(city_id, UrbanId)


  #Assign the nearest Yang location to remaining project cities
  unmatched_city_points_sf <- city_points_sf %>%
    filter(!(city_id %in% uhi_matches_direct$city_id))
  nearest_uhi <- st_nearest_feature(
    st_transform(unmatched_city_points_sf, 4326), st_transform(uhi_city_sf, 4326))
  uhi_matches_nearest <- tibble(city_id = unmatched_city_points_sf$city_id,
                                UrbanId = uhi_city_sf$UrbanId[nearest_uhi])



  #4.3: Compute monthly city-level UHI adjustments -------------------------------

  #Average day and night estimates over 2013-2017 by month and city
  uhi_monthly <- pmap_dfr(uhi_files, function(year, month, day_file, night_file){
    inner_join(read_csv(day_file, col_select = c(UrbanId, Intensity_DEA)),
               read_csv(night_file, col_select = c(UrbanId, Intensity_DEA)),
               by = "UrbanId", suffix = c("_day", "_night")) %>%
      transmute(UrbanId, month = month, uhi = (Intensity_DEA_day + Intensity_DEA_night) / 2)
  }) %>%
    group_by(UrbanId, month) %>%
    summarise(uhi_adjustment = mean(uhi, na.rm = TRUE), .groups = "drop")


  #Assign monthly UHI adjustments to every project city
  uhi_city_monthly <- bind_rows(uhi_matches_direct, uhi_matches_nearest) %>%
    distinct(city_id, UrbanId) %>%
    inner_join(uhi_monthly, by = "UrbanId", relationship = "many-to-many") %>%
    group_by(city_id, month) %>%
    summarise(uhi_adjustment = mean(uhi_adjustment, na.rm = TRUE), .groups = "drop")



  #4.4: Prepare Huang future UHI adjustments -------------------------------------

  #Extract the four Huang changes at every stable 1 km city-cell centre
  huang_city_cells <- heat_cooling_city_cells %>%
    distinct(grid_row, Longitude, Latitude)
  get_huang_city_cell_map <- function(pathway){
    huang_uhi <- read_huang_uhi(pathway)
    points <- terra::vect(huang_city_cells, geom = c("Longitude", "Latitude"),
                         crs = "EPSG:4326") %>%
      terra::project(terra::crs(huang_uhi))
    values <- terra::extract(huang_uhi, points, ID = FALSE, cells = TRUE)
    cell_map <- bind_cols(huang_city_cells, as_tibble(values)) %>%
      transmute(grid_row, huang_grid_cell = cell, northern_hemisphere = Latitude >= 0,
                huang_summer = (summer_day + summer_night) / 2,
                huang_winter = (winter_day + winter_night) / 2)
    missing <- sum(!is.finite(cell_map$huang_summer) | !is.finite(cell_map$huang_winter))
    if(missing > 0){
      warning(missing, " city cells lack a Huang UHI change under ", pathway,
              " and will receive zero UHI change for missing values.")
    }
    cell_map %>%
      mutate(across(c(huang_summer, huang_winter), ~ replace(.x, !is.finite(.x), 0)))
  }
  huang_city_cell_maps <- setNames(lapply(huang_pathways, get_huang_city_cell_map), huang_pathways)



  #4.5: Prepare city cells and monthly adjustments -------------------------------

  #Create a monthly UHI adjustment matrix in city-fragment order
  city_uhi_matrix <- city_frag_sf %>%
    st_drop_geometry() %>%
    select(fragment_id, city_id) %>%
    left_join(uhi_city_monthly, by = "city_id", relationship = "many-to-many") %>%
    mutate(month = paste0("month_", month)) %>%
    pivot_wider(names_from = month, values_from = uhi_adjustment) %>%
    arrange(match(fragment_id, city_frag_sf$fragment_id)) %>%
    select(all_of(paste0("month_", 1:12))) %>%
    as.matrix()


  #Match every stable 1 km city cell to its climate-grid cell
  city_grid_temp_map <- huang_city_cells
  city_grid_coordinates <- city_grid_temp_map %>%
    transmute(
      longitude = ifelse(
        terra::xmin(temp_template) >= 0 & Longitude < 0,
        Longitude + 360,
        Longitude),
      latitude = Latitude) %>%
    as.matrix()
  city_grid_temp_map$direct_temp_cell <- terra::cellFromXY(temp_template, city_grid_coordinates)
  if(anyNA(city_grid_temp_map$direct_temp_cell)){
    stop("At least one city grid cell falls outside the temperature grid.")
  }


  #Use the nearest non-missing climate cell where the direct match is unavailable
  direct_temp_cells <- sort(unique(city_grid_temp_map$direct_temp_cell))
  direct_temp_points <- terra::vect(
    as.data.frame(terra::xyFromCell(temp_template, direct_temp_cells)),
    geom = c("x", "y"), crs = terra::crs(temp_template))
  nearest_temp_cells <- terra::extract(
    temp_template[[1]], direct_temp_points, ID = FALSE, cells = TRUE, search_radius = 150000)
  temp_cell_map <- tibble(direct_temp_cell = direct_temp_cells, temp_grid_cell = nearest_temp_cells$cell)
  city_grid_temp_map <- city_grid_temp_map %>%
    left_join(temp_cell_map, by = "direct_temp_cell") %>%
    select(grid_row, temp_grid_cell)
  if(anyNA(city_grid_temp_map$temp_grid_cell)){
    stop("At least one city grid cell cannot be matched to temperature data.")
  }


  #Retain all boundary vintages before selecting the active one in each year
  city_frag_sf_all <- city_frag_sf
  noncity_sf_all <- noncity_sf
  city_uhi_matrix_all <- city_uhi_matrix


  #Remove spatial objects that are no longer needed
  rm(city_frag_projected_sf, city_sf, city_points_sf, uhi_city_sf, uhi_matches_direct,
     unmatched_city_points_sf, nearest_uhi, uhi_matches_nearest, uhi_city_monthly,
     uhi_city, uhi_files, uhi_monthly, city_grid_coordinates, direct_temp_cells,
     direct_temp_points, nearest_temp_cells, temp_cell_map, huang_city_cells)




  ################################################################################
  #SECTION 5: DEFINE TEMPERATURE BUCKETS AND FUNCTIONS
  ################################################################################

  #5.1: Define temperature buckets -----------------------------------------------

  #Keep temperatures above 6.5 degrees to cover the lowest heat TMREL of 6.6 degrees
  bucket_width <- heat_bucket_width
  min_temp <- 6.5
  max_temp <- 62
  bucket_breaks <- seq(min_temp, max_temp, by = bucket_width)
  n_buckets <- length(bucket_breaks) - 1L


  #Create a lookup between raster layer names and temperature buckets
  bucket_lookup <- tibble(bucket_id = sprintf("bucket_%03d", seq_len(n_buckets)),
                          temp_bucket = head(bucket_breaks, -1) + bucket_width / 2)



  #5.2: Define temperature raster functions --------------------------------------

  #Retry if a temperature file is temporarily unavailable
  read_temperature_file <- function(file, model, year, maximum_attempts = 3L){
    for(attempt in seq_len(maximum_attempts)){
      gc()
      temperature <- tryCatch(terra::rast(file), error = identity)
      if(!inherits(temperature, "error")) return(temperature)
      if(attempt < maximum_attempts) Sys.sleep(attempt)
    }
    stop("Cannot read ", model, " in ", year, ". ", conditionMessage(temperature))
  }


  #Count annual occurrences in each bucket for every raster cell
  count_temperature_buckets <- function(x){


    #Handle individual-cell input
    if(is.null(dim(x))){
      if(all(is.na(x))) return(c(rep(NA_integer_, n_buckets + 1L), valid_days = 0L))
      bin <- findInterval(x, bucket_breaks)
      in_range <- !is.na(x) & bin > 0L & bin <= n_buckets
      return(c(
        tabulate(bin[in_range], nbins = n_buckets),
        above_max = sum(!is.na(x) & bin > n_buckets), valid_days = sum(!is.na(x))))
    }


    #Identify cells, days and temperature buckets within a raster block
    n_cells <- nrow(x)
    n_days <- ncol(x)
    x <- as.vector(x)
    bin <- findInterval(x, bucket_breaks)
    cell <- rep.int(seq_len(n_cells), times = n_days)
    valid <- !is.na(x)
    in_range <- valid & bin > 0L & bin <= n_buckets


    #Count occurrences for every cell and temperature bucket simultaneously
    encoded_bin <- (cell[in_range] - 1L) * n_buckets + bin[in_range]
    counts <- matrix(tabulate(encoded_bin, nbins = n_cells * n_buckets),
                     nrow = n_cells, ncol = n_buckets, byrow = TRUE)


    #Keep all valid days, including days below min_temp, for coverage diagnostics
    result <- cbind(counts, above_max = tabulate(cell[valid & bin > n_buckets], nbins = n_cells),
                    valid_days = tabulate(cell[valid], nbins = n_cells))


    #Retain missing values for cells without temperature data
    result[tabulate(cell[valid], nbins = n_cells) == 0L, seq_len(n_buckets + 1L)] <- NA_integer_
    result
  }


  #Sum changes in person-days across cells in each fragment and temperature bucket
  sum_values_by_temperature_bucket <- function(change, cells){
    weighted <- sweep(change, 1, cells$treated_population, "*") * day_scale
    summarise_city_bucket_values(weighted, cells$fragment_id, city_fragment_attributes, yr, "person_days_delta")
  }



  #5.3: Define population extraction function ------------------------------------

  #Extract population and valid person-days for each polygon
  extract_heat_population <- function(population_weights, valid_days_raster,
                                      polygons_sf, id_columns, year, day_scale){


    #Extract total population
    population <- exactextractr::exact_extract(population_weights, polygons_sf, fun = "sum", progress = FALSE) %>%
      unlist() %>%
      as.numeric()


    #Extract person-days with valid temperature observations
    valid_person_days <- exactextractr::exact_extract(valid_days_raster, polygons_sf, fun = "weighted_sum",
                                                      weights = population_weights, default_weight = 0, progress = FALSE) %>%
      unlist() %>%
      as.numeric()


    #Add polygon identifiers and year
    bind_cols(st_drop_geometry(polygons_sf) %>%
                as_tibble() %>%
                select(all_of(id_columns)),
              tibble(year = year, population = population,
                     valid_person_days = valid_person_days * day_scale))
  }



  #5.4: Define distribution extraction functions ---------------------------------

  #Extract person-day bucket distributions for polygons
  extract_bucket_distributions <- function(bucket_raster, population_weights, polygons_sf,
                                           id_columns, year, bucket_lookup, day_scale){


    #Sum person-days using polygon coverage and population weights
    extracted <- exactextractr::exact_extract(bucket_raster, polygons_sf, fun = "weighted_sum", weights = population_weights,
                                              default_weight = 0, progress = FALSE) %>%
      as_tibble()
    names(extracted) <- names(bucket_raster)


    #Add polygon identifiers, reshape to long format and scale leap-year person-days
    bind_cols(st_drop_geometry(polygons_sf) %>% as_tibble() %>% select(all_of(id_columns)), extracted) %>%
      mutate(year = year) %>%
      pivot_longer(cols = all_of(bucket_lookup$bucket_id), names_to = "bucket_id", values_to = "person_days") %>%
      left_join(bucket_lookup, by = "bucket_id") %>%
      mutate(person_days = person_days * day_scale) %>%
      filter(!is.na(person_days), person_days > 0) %>%
      select(all_of(id_columns), year, temp_bucket, person_days)
  }


  #Split cell groups without dividing fragments across chunks
  split_city_cell_groups <- function(cells, maximum_rows = 10000L){
    if(nrow(cells) == 0) return(list())
    fragment_chunks <- cells %>%
      count(fragment_id, name = "rows") %>%
      mutate(chunk = floor((cumsum(rows) - rows) / maximum_rows) + 1L)
    chunk_id <- fragment_chunks$chunk[match(cells$fragment_id, fragment_chunks$fragment_id)]
    split(seq_len(nrow(cells)), chunk_id)
  }


  #Reconstruct cell temperatures and add baseline and future UHI
  get_city_cell_temperatures <- function(cells, grid_daily_temp, grid_temp_cells,
                                         fragment_ids, uhi_matrix, day_month,
                                         climate_year){
    grid_rows <- match(cells$temp_grid_cell, grid_temp_cells)
    fragment_rows <- match(cells$fragment_id, fragment_ids)
    if(anyNA(grid_rows) || anyNA(fragment_rows)){
      stop("At least one city cell cannot be matched to temperature or UHI data.")
    }
    huang_summer_weights <- c(0, 0, 0.25, 0.5, 0.75, 1, 1, 1, 0.75, 0.5, 0.25, 0)
    huang_month_weights <- matrix(
      huang_summer_weights[day_month], nrow = nrow(cells), ncol = length(day_month), byrow = TRUE)
    huang_month_weights[!cells$northern_hemisphere,] <-
      1 - huang_month_weights[!cells$northern_hemisphere,]
    huang_adjustment <- sweep(
      huang_month_weights, 1, cells$huang_summer - cells$huang_winter, "*") %>%
      sweep(1, cells$huang_winter, "+")
    huang_year_factor <- pmin(pmax((climate_year - 2015) / (2050 - 2015), 0), 1)

    grid_daily_temp[grid_rows, , drop = FALSE] +
      uhi_matrix[fragment_rows, day_month, drop = FALSE] +
      huang_adjustment * huang_year_factor
  }


  #Aggregate a cell-by-bucket matrix to city fragments
  summarise_city_bucket_values <- function(values, fragment_id, fragment_attributes,
                                           year, value_name){
    values[!is.finite(values)] <- 0
    fragment_values <- rowsum(values, fragment_id, reorder = FALSE)
    value_rows <- which(abs(fragment_values) > 0.0000000001, arr.ind = TRUE)
    if(nrow(value_rows) > 0){
      result <- tibble(
        fragment_id = rownames(fragment_values)[value_rows[, "row"]],
        year = year,
        temp_bucket = bucket_lookup$temp_bucket[value_rows[, "col"]],
        value = fragment_values[value_rows])
    } else {
      result <- tibble(
        fragment_id = fragment_attributes$fragment_id[0], year = year[0],
        temp_bucket = bucket_lookup$temp_bucket[0], value = numeric())
    }
    names(result)[names(result) == "value"] <- value_name
    fragment_attributes %>%
      inner_join(result, by = "fragment_id") %>%
      select(all_of(city_frag_id_columns), year, temp_bucket, all_of(value_name))
  }


  #Calculate population-weighted annual fragment temperatures
  summarise_city_annual_temperature <- function(annual_temp_c, population, fragment_id,
                                                fragment_attributes, year){
    active_fragment_ids <- unique(fragment_id)
    annual_temperature <- tibble(fragment_id, annual_temp_c, population) %>%
      filter(is.finite(annual_temp_c), is.finite(population), population > 0) %>%
      group_by(fragment_id) %>%
      summarise(annual_temp_c = weighted.mean(annual_temp_c, population), .groups = "drop")
    fragment_attributes %>%
      semi_join(tibble(fragment_id = active_fragment_ids), by = "fragment_id") %>%
      left_join(annual_temperature, by = "fragment_id") %>%
      mutate(year = year, .before = "annual_temp_c")
  }



  #5.5: Define mean temperature extraction function ------------------------------

  #Extract population-weighted mean annual temperature for polygons
  extract_mean_temperature <- function(annual_temp_raster, population_weights, polygons_sf, id_columns, year){


    #Extract coverage- and population-weighted mean temperature
    extracted <- exactextractr::exact_extract(annual_temp_raster, polygons_sf, fun = "weighted_mean",
                                              weights = population_weights, default_weight = 0, progress = FALSE) %>%
      unlist() %>%
      as.numeric()


    #Add polygon identifiers and year
    bind_cols(
      st_drop_geometry(polygons_sf) %>%
        as_tibble() %>%
        select(all_of(id_columns)),
      tibble(annual_temp_c = extracted)) %>%
      mutate(year = year, .before = "annual_temp_c")
  }



  #5.6: Average exposure across years and models --------------------------------

  #Add one year of person-days at a time to keep the tables small
  add_year <- function(total, data, id_columns, columns, scenarios = character()){
    if(is.null(total)) return(data)
    groups <- c("model", id_columns, "year", scenarios, "temp_bucket")
    bind_rows(total, data) %>%
      group_by(across(all_of(groups))) %>%
      summarise(across(all_of(columns), sum), .groups = "drop")
  }


  #Average temperatures over the five years of each model and then across models
  average_temperatures <- function(data, id_columns, by_model = FALSE){
    groups <- c(if(by_model) "model", id_columns, "year")
    data %>%
      group_by(across(all_of(groups))) %>%
      summarise(annual_temp_c = mean(annual_temp_c), .groups = "drop")
  }


  #Keep population fixed and average the number of person-days with temperature data
  average_population <- function(data, id_columns, by_model = FALSE){
    groups <- c(if(by_model) "model", id_columns, "year")
    result <- data %>%
      group_by(across(all_of(groups))) %>%
      summarise(count = n_distinct(population), population = first(population),
                valid_person_days = mean(valid_person_days), .groups = "drop")
    stopifnot(all(result$count == 1))
    select(result, -count)
  }


  #Include models with no days in a given temperature bucket in the denominator
  average_exposure <- function(data, id_columns){
    data %>%
      group_by(across(all_of(c(id_columns, "year", "temp_bucket")))) %>%
      summarise(person_days = sum(person_days) / n_models, .groups = "drop")
  }



  #5.7: Cooling from trees and roofs ---------------------------------------------

  #Get tree and roof cooling at 20, 25 and 30 degrees for each inhabited cell
  get_treated_cells <- function(heat_scenario){
    tree_variant_name <- ifelse(heat_scenario$tree_variant == "none", "mcdonald",
                                 heat_scenario$tree_variant)
    tree_columns <- if(tree_variant_name == "krayenhoff"){
      rep("cooling_krayenhoff_day_c", 3)
    } else {
      paste0("cooling_", tree_variant_name, "_day_c_", c(20, 25, 30))
    }
    scenario_cells <- heat_cooling_city_cells_year %>%
      filter(policy_active > 0, annual_population > 0) %>%
      left_join(heat_rollout_cells %>%
                  filter(adapt_scenario == heat_scenario$adapt_scenario) %>%
                  select(cell_id, allocation_fraction),
                by = "cell_id", relationship = "one-to-one") %>%
      transmute(
        fragment_id, temp_grid_cell, huang_grid_cell, northern_hemisphere,
        huang_summer, huang_winter, annual_population,
        allocation_fraction = replace_na(allocation_fraction, 0) *
          as.numeric(heat_scenario$tree_variant != "none"),
        tree_day_c_20 = .data[[tree_columns[1]]],
        tree_day_c_25 = .data[[tree_columns[2]]],
        tree_day_c_30 = .data[[tree_columns[3]]], roof_day_c = roof_neighbourhood_albedo_increase_max *
          heat_scenario$roof_coefficient / 0.10 * heat_scenario$heat_scale_factor)


    #Apply roof cooling to everyone and tree cooling to the share reached by planting
    bind_rows(
      scenario_cells %>%
        mutate(treated_population = annual_population * allocation_fraction,
               cooling_day_c_20 = tree_day_c_20 + roof_day_c,
               cooling_day_c_25 = tree_day_c_25 + roof_day_c,
               cooling_day_c_30 = tree_day_c_30 + roof_day_c),
      scenario_cells %>%
        mutate(treated_population = annual_population * (1 - allocation_fraction),
               cooling_day_c_20 = roof_day_c,
               cooling_day_c_25 = roof_day_c,
               cooling_day_c_30 = roof_day_c)) %>%
      filter(is.finite(treated_population), treated_population > 0,
             pmax(cooling_day_c_20, cooling_day_c_25, cooling_day_c_30) > 0) %>%
      group_by(fragment_id, temp_grid_cell, huang_grid_cell,
               northern_hemisphere, huang_summer, huang_winter,
               cooling_day_c_20, cooling_day_c_25, cooling_day_c_30) %>%
      summarise(treated_population = sum(treated_population), .groups = "drop")
  }


  #Interpolate daytime cooling between 20, 25 and 30 degrees and convert to a daily mean
  get_cooling <- function(cells, temperature){
    low <- pmin(pmax((temperature - 20) / 5, 0), 1)
    high <- pmin(pmax((temperature - 25) / 5, 0), 1)
    below_25 <- sweep(low, 1, cells$cooling_day_c_25 - cells$cooling_day_c_20, "*") %>%
      sweep(1, cells$cooling_day_c_20, "+")
    above_25 <- sweep(high, 1, cells$cooling_day_c_30 - cells$cooling_day_c_25, "*") %>%
      sweep(1, cells$cooling_day_c_25, "+")
    ifelse(temperature <= 25, below_25, above_25) * heat_day_to_mean_factor * policy_active
  }


  #Get the change in daily temperatures for the people reached by the intervention
  get_cell_changes <- function(cells){
    temperature <- get_city_cell_temperatures(cells, city_grid_daily_temp, city_temp_grid_cells,
                                               city_fragment_attributes$fragment_id, city_uhi_matrix,
                                               day_month, climate_year)
    cooling <- get_cooling(cells, temperature)
    before <- count_temperature_buckets(temperature)
    after <- count_temperature_buckets(temperature - cooling)
    colnames(before) <- colnames(after) <- c(bucket_lookup$bucket_id, "above_max", "valid_days")
    stopifnot(!any(after[, "above_max"] > 0, na.rm = TRUE))


    #Measure the change in person-days in each temperature interval
    buckets <- bucket_lookup$bucket_id
    change <- after[, buckets, drop = FALSE] - before[, buckets, drop = FALSE]
    sum_values_by_temperature_bucket(change, cells)
  }


  #Combine all cells within each fragment
  get_adapted_exposure <- function(heat_scenario){
    keys <- c(city_frag_id_columns, "year", "temp_bucket")
    cells <- get_treated_cells(heat_scenario)
    chunks <- split_city_cell_groups(cells)
    changes <- if(length(chunks)){
      map_dfr(chunks, function(i) get_cell_changes(cells[i, ])) %>%
        group_by(across(all_of(keys))) %>%
        summarise(person_days_delta = sum(person_days_delta), .groups = "drop")
    } else {
      rename(temp_city_frag_model[0, ], person_days_delta = person_days)
    }


    #Add changes in person-days to the distribution without adaptation
    adapted <- temp_city_frag_model %>%
      full_join(changes, by = keys) %>%
      mutate(person_days = replace_na(person_days, 0) + replace_na(person_days_delta, 0))
    if(any(adapted$person_days < -0.000001)) stop("Negative person-days after heat adaptation.")
    adapted %>%
      filter(person_days > 0) %>%
      select(-person_days_delta) %>%
      mutate(model = model_name, source_variant = heat_scenario$source_variant,
             heat_scale_factor = heat_scenario$heat_scale_factor, adapt_scale = heat_scenario$adapt_scale,
             adapt_scenario = heat_scenario$adapt_scenario, heat_policy_active = policy_active,
             heat_realised_potential_share = heat_scenario$heat_scale_factor * policy_active, .before = year)
  }




  ################################################################################
  #SECTION 6: CALCULATE FIVE-YEAR TEMPERATURE EXPOSURES
  ################################################################################

  #6.1: Calculate annual inputs by model, climate year and target year ------------

  #Initiate lists for model-specific five-year results
  heat_model_results <- list()
  heat_tree_area_city_year <- list()
  heat_allocation_ledger <- tibble(
    cell_id = character(), city_id = integer(), adapt_scenario = character(),
    allocated_tree_m2 = numeric())
  heat_city_peak_potential <- tibble(city_id = integer(), peak_tree_potential_m2 = numeric())


  #Iterate across heat exposure and allocation years
  for(yr in years_heat_rollout){


    #Select the GHSL city and non-city boundaries assigned to this analysis year
    boundary_year_selected <- ghsl_boundary_years$boundary_year[
      ghsl_boundary_years$year == yr
    ]
    active_city_rows <- city_frag_sf_all$boundary_year == boundary_year_selected
    city_frag_sf <- city_frag_sf_all[active_city_rows,]
    noncity_sf <- noncity_sf_all %>%
      filter(boundary_year == boundary_year_selected)
    city_uhi_matrix <- city_uhi_matrix_all[active_city_rows, , drop = FALSE]
    huang_pathway <- if(yr == heat_baseline_year) "SSP2" else socioeconomic_pathway
    heat_cooling_city_cells_year <- heat_cooling_city_cells %>%
      filter(fragment_id %in% city_frag_sf$fragment_id) %>%
      left_join(city_grid_temp_map, by = "grid_row", relationship = "many-to-one") %>%
      left_join(huang_city_cell_maps[[huang_pathway]], by = "grid_row", relationship = "many-to-one")
    if(nrow(city_frag_sf) == 0 || nrow(noncity_sf) == 0 ||
       !all(city_frag_sf$fragment_id %in% heat_cooling_city_cells_year$fragment_id) ||
       anyNA(heat_cooling_city_cells_year$temp_grid_cell)){
      stop("The active GHSL geography or heat-cooling grid is incomplete for ", yr, ".")
    }


    #Read annual population counts before processing ensemble members
    population <- terra::rast(population_files[[as.character(yr)]])
    population_weights <- NULL


    #Rank maximum tree-potential cells by annual population density within each city
    heat_priority_points <- terra::vect(heat_cooling_city_cells_year, geom = c("Longitude", "Latitude"),
                                        crs = "EPSG:4326", keepgeom = TRUE)
    heat_priority_points_year <- terra::project(heat_priority_points, terra::crs(population))
    heat_priority_population <- terra::extract(population, heat_priority_points_year, ID = FALSE)[[1]] *
      heat_cooling_city_cells_year$cell_coverage_fraction
    heat_priority_cell_area <- heat_cooling_city_cells_year$cell_area_m2 / 1000000
    heat_priority_population_density <- heat_priority_population / heat_priority_cell_area
    heat_rollout_result <- calculate_heat_rollout(
      cooling_cells = heat_cooling_city_cells_year,
      annual_population = heat_priority_population,
      annual_population_density = heat_priority_population_density,
      scenarios = heat_rollout_scenarios,
      allocation_ledger = heat_allocation_ledger,
      city_peak_potential = heat_city_peak_potential, year = yr, policy_active = heat_policy_active(yr))
    heat_allocation_ledger <- heat_rollout_result$ledger
    heat_city_peak_potential <- heat_rollout_result$city_peak_potential
    heat_rollout_cells <- heat_rollout_result$cell
    heat_tree_area_city_year[[as.character(yr)]] <- heat_rollout_result$city


    #Advance allocation without processing climate data outside target years
    if(!(yr %in% years_heat)){
      rm(population, population_weights, heat_cooling_city_cells_year,
         heat_priority_points, heat_priority_points_year,
         heat_priority_population, heat_priority_cell_area,
         heat_priority_population_density, heat_rollout_cells, heat_rollout_result)
      gc()
      next
    }


    #Identify the five climate years centred on the target year
    climate_years <- heat_time_slices %>%
      filter(year == yr) %>%
      pull(climate_year)


    #Retain annual population counts for the cell-level exposure calculations
    heat_cooling_city_cells_year$annual_population <- ifelse(
      is.finite(heat_priority_population) & heat_priority_population >= 0, heat_priority_population, 0)


    #Aggregate population only where cells share the same daily temperature series
    city_temperature_cells <- heat_cooling_city_cells_year %>%
      group_by(fragment_id, temp_grid_cell, huang_grid_cell,
               northern_hemisphere, huang_summer, huang_winter) %>%
      summarise(annual_population = sum(annual_population), .groups = "drop")
    city_fragment_attributes <- city_frag_sf %>%
      st_drop_geometry() %>%
      as_tibble() %>%
      select(all_of(city_frag_id_columns))
    city_temp_grid_cells <- sort(unique(city_temperature_cells$temp_grid_cell))


    #Iterate across ensemble members
    for(model_name in model_choices$model){


      result_id <- paste(model_name, yr, sep = "_")
      checkpoint_folder <- file.path(heat_checkpoint_dir, result_id)
      model_result <- read_heat_checkpoint(checkpoint_folder, checkpoint_signature, heat_output_dir)
      if(!is.null(model_result)){
        heat_model_results[[result_id]] <- model_result
        message("Resuming from heat checkpoint: ", scenario, ", ", model_name, ", ", yr)
        next
      }


      #Initiate temporary time-slice results for the current model and target year
      temp_city_frag_sum <- NULL
      temp_city_frag_heat_adapt_sum <- list()
      temp_noncity_sum <- NULL
      annual_temp_city_frag_years <- list()
      annual_temp_noncity_years <- list()
      heat_population_city_frag_years <- list()
      heat_population_noncity_years <- list()


      #Process every climate year separately before averaging the time slice
      for(climate_year in climate_years){


        #Read one climate year at a time
        model_file <- download_table$downloaded_file[download_table$model == model_name &
                                                     download_table$year == climate_year]
        stopifnot(length(model_file) == 1)


        #Read the annual temperature file and convert from Kelvin to Celsius
        tas_k <- read_temperature_file(model_file, model_name, climate_year)
        tas_c <- tas_k - 273.15


        #Scale occurrences to a 365-day year using the model file's day count
        n_model_days <- terra::nlyr(tas_k)
        if(!(n_model_days %in% c(365, 366))){
          stop("Expected 365 or 366 daily temperature layers for ", model_name,
               " in ", climate_year, ", but found ", n_model_days, ".")
        }
        day_scale <- 365 / n_model_days


        #Extract daily temperatures for the unique city climate cells
        calendar_reference_year <- ifelse(n_model_days == 366, 2000, 2001)
        day_month <- lubridate::month(seq.Date(
          as.Date(paste0(calendar_reference_year, "-01-01")),
          by = "day", length.out = terra::nlyr(tas_c)))
        if(!terra::compareGeom(tas_c[[1]], temp_template[[1]], stopOnError = FALSE)){
          stop("Temperature grids differ across ensemble members.")
        }
        city_grid_daily_temp <- terra::extract(tas_c, city_temp_grid_cells, raw = TRUE)


        #Calculate city-fragment distributions in bounded cell-group chunks
        city_temperature_chunks <- split_city_cell_groups(city_temperature_cells)
        city_distribution_chunks <- vector("list", length(city_temperature_chunks))
        city_annual_temp_chunks <- vector("list", length(city_temperature_chunks))
        city_population_chunks <- vector("list", length(city_temperature_chunks))
        city_above_max <- 0
        for(city_chunk_index in seq_along(city_temperature_chunks)){
          city_chunk <- city_temperature_cells[
            city_temperature_chunks[[city_chunk_index]],]
          city_daily_temp <- get_city_cell_temperatures(
            city_chunk, city_grid_daily_temp, city_temp_grid_cells,
            city_fragment_attributes$fragment_id, city_uhi_matrix, day_month, climate_year)
          city_bucket_counts <- count_temperature_buckets(city_daily_temp)
          colnames(city_bucket_counts) <- c(bucket_lookup$bucket_id, "above_max", "valid_days")
          city_above_max <- max(city_above_max, city_bucket_counts[, "above_max"], na.rm = TRUE)


          #Aggregate population-weighted bucket counts within fragments
          city_person_days <- sweep(
            city_bucket_counts[, bucket_lookup$bucket_id, drop = FALSE],
            1, city_chunk$annual_population, "*") * day_scale
          city_distribution_chunks[[city_chunk_index]] <-
            summarise_city_bucket_values(
              city_person_days, city_chunk$fragment_id, city_fragment_attributes, yr, "person_days")


          #Calculate population-weighted annual temperature within fragments
          city_cell_annual_temp <- rowMeans(city_daily_temp, na.rm = TRUE)
          city_cell_annual_temp[is.nan(city_cell_annual_temp)] <- NA_real_
          city_annual_temp_chunks[[city_chunk_index]] <-
            summarise_city_annual_temperature(
              city_cell_annual_temp, city_chunk$annual_population,
              city_chunk$fragment_id, city_fragment_attributes, yr)


          #Aggregate cell population and valid temperature person-days
          city_population_chunks[[city_chunk_index]] <- tibble(
            fragment_id = city_chunk$fragment_id,
            population = city_chunk$annual_population, valid_person_days = city_chunk$annual_population *
              city_bucket_counts[, "valid_days"] * day_scale) %>%
            group_by(fragment_id) %>%
            summarise(
              population = sum(population),
              valid_person_days = sum(valid_person_days),
              .groups = "drop") %>%
            left_join(city_fragment_attributes, by = "fragment_id") %>%
            select(all_of(city_frag_id_columns), population, valid_person_days)
        }
        temp_city_frag_model <- bind_rows(city_distribution_chunks)
        annual_temp_city_frag_model <- bind_rows(city_annual_temp_chunks)
        heat_population_city_frag_model <- bind_rows(city_population_chunks)


        #Calculate mean annual non-city temperature before assigning values to buckets
        annual_temp_raster <- mean(tas_c, na.rm = TRUE)


        #Count annual non-city temperature occurrences for every raster cell
        count_file <- tempfile(
          pattern = paste0("tas_counts_", model_name, "_", climate_year, "_"), fileext = ".tif")
        bucket_counts <- terra::app(
          tas_c,
          fun = count_temperature_buckets,
          filename = count_file,
          overwrite = TRUE,
          wopt = list(
            datatype = "INT2U",
            names = c(bucket_lookup$bucket_id, "above_max", "valid_days"),
            gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2", "TILED=YES", "BIGTIFF=YES")))


        #Stop if any temperature is at or above the pre-set maximum
        above_max <- terra::global(bucket_counts[["above_max"]], fun = "max", na.rm = TRUE
        )[1, 1]
        above_max <- max(above_max, city_above_max, na.rm = TRUE)
        if(above_max > 0){
          stop(
            "At least one temperature for ", model_name, " in ", climate_year,
            " is at least ", max_temp, "C.")
        }


        #Retain coverage counts separately before selecting the temperature buckets
        valid_days_raster <- terra::rotate(bucket_counts[["valid_days"]])
        bucket_counts <- bucket_counts[[bucket_lookup$bucket_id]]


        #Rotate the longitude range from 0--360 to -180--180 to match the polygons
        bucket_counts <- terra::rotate(bucket_counts)
        annual_temp_raster <- terra::rotate(annual_temp_raster)


        #Align population counts once with the common NEX-GDDP-CMIP6 grid
        if(is.null(population_weights)){
          population_weights <- terra::resample(population, bucket_counts, method = "sum")
        } else if(!terra::compareGeom(population_weights, bucket_counts, stopOnError = FALSE
        )){
          stop("Temperature grids differ across ensemble members.")
        }


        #Calculate city-fragment population and valid person-days
        heat_population_city_frag_years[[as.character(climate_year)]] <-
          heat_population_city_frag_model %>%
          mutate(model = model_name, year = yr, climate_year = climate_year, .before = population)


        #Extract non-city population and valid person-days
        heat_population_noncity_years[[as.character(climate_year)]] <- extract_heat_population(
          population_weights, valid_days_raster, noncity_sf,
          noncity_id_columns, yr, day_scale) %>%
          mutate(model = model_name, climate_year = climate_year, .before = year)


        #Add annual person-days to the five-year totals inside and outside cities
        temp_city_frag_sum <- add_year(temp_city_frag_sum,
                                       mutate(temp_city_frag_model, model = model_name, .before = year),
                                       city_frag_id_columns, "person_days")
        temp_noncity_sum <- add_year(
          temp_noncity_sum,
          extract_bucket_distributions(bucket_counts, population_weights, noncity_sf, noncity_id_columns,
                                       yr, bucket_lookup, day_scale) %>%
            mutate(model = model_name, .before = year), noncity_id_columns, "person_days")


        #Keep the annual fragment averages for this model
        annual_temp_city_frag_years[[as.character(climate_year)]] <- annual_temp_city_frag_model %>%
          mutate(model = model_name, climate_year = climate_year, .before = year)


        #Add the annual changes in exposure for each intervention
        policy_active <- heat_policy_active(yr)
        for(i in seq_len(nrow(heat_adapt_scenarios))){
          case <- heat_adapt_scenarios[i, ]
          id <- paste(case$source_variant, case$adapt_scenario, sep = "_")
          temp_city_frag_heat_adapt_sum[[id]] <- add_year(
            temp_city_frag_heat_adapt_sum[[id]], get_adapted_exposure(case),
            city_frag_id_columns, "person_days", heat_scenario_columns)
        }


        #Extract population-weighted non-city mean annual temperatures
        annual_temp_noncity_years[[as.character(climate_year)]] <- extract_mean_temperature(
          annual_temp_raster = annual_temp_raster,
          population_weights = population_weights,
          polygons_sf = noncity_sf,
          id_columns = noncity_id_columns,
          year = yr) %>%
          mutate(model = model_name, climate_year = climate_year, .before = year)


        #Remove model-year raster data and its temporary file
        rm(list = intersect(
          c("tas_k", "tas_c", "annual_temp_raster", "bucket_counts",
            "valid_days_raster", "above_max", "day_month", "n_model_days",
            "calendar_reference_year", "city_grid_daily_temp",
            "city_temperature_chunks", "city_distribution_chunks",
            "city_annual_temp_chunks", "city_population_chunks",
            "temp_city_frag_model", "annual_temp_city_frag_model",
            "heat_population_city_frag_model", "city_above_max",
            "city_chunk_index", "city_chunk", "city_daily_temp",
            "city_bucket_counts", "city_person_days", "city_cell_annual_temp"), ls()))
        gc()
        file.remove(count_file)


        #Display climate-year progress
        message("Completed ", climate_year, " temperature distribution for ",
                model_name, " and target year ", yr)
      }


      #Confirm complete climate-year coverage for the current model time slice
      annual_temp_city_frag_time_slice <- bind_rows(annual_temp_city_frag_years)
      annual_temp_noncity_time_slice <- bind_rows(annual_temp_noncity_years)
      check_years <- function(data, id_columns){
        coverage <- data %>%
          group_by(across(all_of(id_columns))) %>%
          summarise(complete = n() == length(climate_years) && setequal(climate_year, climate_years),
                    .groups = "drop")
        stopifnot(all(coverage$complete))
      }
      check_years(annual_temp_city_frag_time_slice, city_frag_id_columns)
      check_years(annual_temp_noncity_time_slice, noncity_id_columns)


      #Average accumulated unadapted distributions within the current model
      model_result <- list(
        temp_city_frag = temp_city_frag_sum %>% mutate(person_days = person_days / n_time_slice_years),
        temp_noncity = temp_noncity_sum %>% mutate(person_days = person_days / n_time_slice_years),
        annual_temp_city_frag = average_temperatures(
          annual_temp_city_frag_time_slice, city_frag_id_columns, by_model = TRUE),
        annual_temp_noncity = average_temperatures(
          annual_temp_noncity_time_slice, noncity_id_columns, by_model = TRUE),
        heat_population_city_frag = average_population(
          bind_rows(heat_population_city_frag_years), city_frag_id_columns, by_model = TRUE),
        heat_population_noncity = average_population(
          bind_rows(heat_population_noncity_years), noncity_id_columns, by_model = TRUE))


      #Give each run its own filenames in case the previous one was interrupted
      dir_create(checkpoint_folder)
      checkpoint_prefix <- tempfile("cp", tmpdir = checkpoint_folder)
      checkpoint_id <- basename(checkpoint_prefix)
      n_cases <- nrow(heat_adapt_scenarios)
      adapt_files <- vector("list", n_cases)


      #Average adapted results separately for every model and scenario
      for(heat_scenario_index in seq_len(n_cases)){
        heat_scenario <- heat_adapt_scenarios[heat_scenario_index, ]
        source_variant_name <- heat_scenario$source_variant
        heat_scenario_id <- paste(source_variant_name, heat_scenario$adapt_scenario, sep = "_")
        chunk_file <- paste0(checkpoint_id, "-", heat_scenario_index, ".rds")
        heat_adapt_model_file <- file.path("adapt_by_model", paste0(result_id, "-", chunk_file))
        saveRDS(temp_city_frag_heat_adapt_sum[[heat_scenario_id]] %>%
                  mutate(person_days = person_days / n_time_slice_years),
                file.path(heat_output_dir, heat_adapt_model_file))
        adapt_files[[heat_scenario_index]] <- tibble(
          model = model_name, year = yr, source_variant = source_variant_name,
          adapt_scenario = heat_scenario$adapt_scenario, file = heat_adapt_model_file)
        temp_city_frag_heat_adapt_sum[[heat_scenario_id]] <- NULL
      }


      #Save the model year once all intervention results are complete
      model_result$adapt_files <- bind_rows(adapt_files)
      save_heat_checkpoint(model_result, checkpoint_signature, checkpoint_prefix, heat_output_dir)
      heat_model_results[[result_id]] <- model_result
      message("Saved heat checkpoint: ", scenario, ", ", model_name, ", ", yr)


      #Remove annual time-slice objects before starting the next climate model
      rm(temp_city_frag_sum, temp_city_frag_heat_adapt_sum, temp_noncity_sum,
         annual_temp_city_frag_years, annual_temp_noncity_years, annual_temp_city_frag_time_slice,
         annual_temp_noncity_time_slice, heat_population_city_frag_years, heat_population_noncity_years)
      gc()
    }


    #Remove population data after completing all models for the year
    rm(population, population_weights, heat_cooling_city_cells_year,
       heat_priority_points, heat_priority_points_year,
       heat_priority_population, heat_priority_cell_area,
       heat_priority_population_density, heat_rollout_cells,
       heat_rollout_result, city_temperature_cells, city_fragment_attributes, city_temp_grid_cells)
    gc()
  }


  #Combine annual tree-area summaries
  heat_tree_area_city_year <- bind_rows(heat_tree_area_city_year) %>%
    arrange(adapt_scenario, city_id, year)



  #6.2: Combine model-specific results -------------------------------------------

  #Combine and arrange model-specific results from this session and its checkpoints
  bind_heat_model_results <- function(field) bind_rows(lapply(heat_model_results, `[[`, field))
  temp_city_frag_by_model <- bind_heat_model_results("temp_city_frag") %>%
    arrange(model, year, fragment_id, temp_bucket)
  temp_noncity_by_model <- bind_heat_model_results("temp_noncity") %>%
    arrange(model, year, country_id, region_id, temp_bucket)
  annual_temp_city_frag_by_model <- bind_heat_model_results("annual_temp_city_frag") %>%
    arrange(model, year, fragment_id)
  annual_temp_noncity_by_model <- bind_heat_model_results("annual_temp_noncity") %>%
    arrange(model, year, country_id, region_id)
  heat_population_city_frag_by_model <- bind_heat_model_results("heat_population_city_frag") %>%
    arrange(model, year, fragment_id)
  heat_population_noncity_by_model <- bind_heat_model_results("heat_population_noncity") %>%
    arrange(model, year, country_id, region_id)
  heat_adapt_files <- bind_heat_model_results("adapt_files") %>%
    mutate(file = file.path(heat_output_dir, file))
  rm(model_result, heat_model_results, bind_heat_model_results)


  #Check that each area has results from all models in each analysis year
  check_models <- function(data, id_columns){
    coverage <- data %>%
      group_by(across(all_of(c(id_columns, "year")))) %>%
      summarise(count = n_distinct(model), .groups = "drop")
    stopifnot(setequal(coverage$year, years_heat), all(coverage$count == n_models))
  }
  check_models(annual_temp_city_frag_by_model, city_frag_id_columns)
  check_models(annual_temp_noncity_by_model, noncity_id_columns)


  #Average the five climate models one year and intervention at a time
  average_files <- function(files, columns){
    cases <- with(files, paste(year, source_variant, adapt_scenario, sep = "__"))
    groups <- c(city_frag_id_columns, heat_scenario_columns, "year", "temp_bucket")
    split(files$file, cases) %>%
      map_dfr(function(paths){
        data <- map_dfr(paths, readRDS)
        stopifnot(n_distinct(data$model) == n_models)
        data %>%
          group_by(across(all_of(groups))) %>%
          summarise(across(all_of(columns), ~ sum(.x) / n_models), .groups = "drop") %>%
          select(all_of(city_frag_id_columns), source_variant, adapt_scenario, year, temp_bucket, all_of(columns))
      })
  }
  temp_city_frag_heat_adapt <- average_files(heat_adapt_files, "person_days")



  #6.3: Calculate equally weighted ensemble means --------------------------------

  #Average person-days in each temperature bucket
  temp_city_frag <- average_exposure(temp_city_frag_by_model, city_frag_id_columns) %>%
    arrange(year, fragment_id, temp_bucket)
  temp_noncity <- average_exposure(temp_noncity_by_model, noncity_id_columns) %>%
    arrange(year, country_id, region_id, temp_bucket)


  #Average annual temperatures across climate models
  annual_temp_city_frag <- average_temperatures(annual_temp_city_frag_by_model, city_frag_id_columns) %>%
    arrange(year, fragment_id)
  annual_temp_noncity <- average_temperatures(annual_temp_noncity_by_model, noncity_id_columns) %>%
    arrange(year, country_id, region_id)


  #Get population and average valid person-days across models
  heat_population_city_frag <- average_population(heat_population_city_frag_by_model, city_frag_id_columns) %>%
    arrange(year, fragment_id)
  heat_population_noncity <- average_population(heat_population_noncity_by_model, noncity_id_columns) %>%
    arrange(year, country_id, region_id)




  ################################################################################
  #SECTION 7: SAVE AND CLOSE
  ################################################################################

  #7.1: Save temperature exposures -----------------------------------------------

  #Save ensemble-mean temperature distributions
  saveRDS(temp_city_frag, file.path(heat_output_dir, "temp_city_frag.rds"))
  saveRDS(temp_noncity, file.path(heat_output_dir, "temp_noncity.rds"))


  #Save the distributions with adaptation and the model index used for uncertainty estimates
  saveRDS(heat_adapt_files, file.path(heat_output_dir, "temp_city_frag_adapt_by_model.rds"))
  saveRDS(temp_city_frag_heat_adapt, file.path(heat_output_dir, "temp_city_frag_adapt.rds"))


  #Save ensemble-mean annual temperatures
  saveRDS(annual_temp_city_frag, file.path(heat_output_dir, "annual_temp_city_frag.rds"))
  saveRDS(annual_temp_noncity, file.path(heat_output_dir, "annual_temp_noncity.rds"))


  #Save ensemble population denominators and valid-day coverage
  saveRDS(heat_population_city_frag, file.path(heat_output_dir, "heat_pop_city_frag.rds"))
  saveRDS(heat_population_noncity, file.path(heat_output_dir, "heat_pop_noncity.rds"))


  #Save the population-prioritised allocation used by the heat scenarios
  saveRDS(heat_tree_area_city_year, file.path(heat_output_dir, "tree_area_city_year.rds"))


  #Save the heat-adaptation scenario manifest and annual policy status
  heat_adapt_scenario_manifest <- crossing(
    heat_adapt_scenarios,
    year = years_heat_rollout) %>%
    mutate(
      heat_policy_start_year = heat_policy_start_year,
      heat_policy_active = heat_policy_active(year),
      heat_realised_potential_share = heat_scale_factor * heat_policy_active,
      heat_day_eligibility = "all_valid_days",
      daytime_to_mean_factor = heat_day_to_mean_factor,
      roof_target_albedo = roof_albedo_target,
      roof_baseline_rule = "fragment_roof_area_weighted_mean",
      combined_cooling_rule = "additive_within_the_same_population_group",
      boundary_rule = paste("Planting follows the historical maximum city potential; contraction",
                            "retains trees and re-expansion reactivates them before new planting.")) %>%
    arrange(source_variant, adapt_scenario, year)
  saveRDS(heat_adapt_scenario_manifest, file.path(heat_output_dir, "heat_scenarios.rds"))
}



#7.2: Run the selected scenario -----------------------------------------------

#Get temperature exposure and clear the workspace
run_heat_scenario(scenario_choice)
clean_workspace()


#Display completion message
cat(green("\nCleaning temperature data for ", scenario_choice, " complete."))
