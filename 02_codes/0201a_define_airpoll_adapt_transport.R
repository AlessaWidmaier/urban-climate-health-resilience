################################################################################
#NAME:         0201a_define_airpoll_adapt_transport.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Get the transport share of PM2.5 and the scope for reducing
#              transport emissions
#RUNNING TIME: 1-8 min with both transport maps in place, 20 min to 2 hours to
#              build them
################################################################################




################################################################################
#SECTION 1: MISCELLANEOUS
################################################################################

#Display starting message
cat(green("\n\nDefining transport air-pollution adaptation started."))


#Define folders and compression settings for the global maps
ambient_dir <- file.path(path$raw, "07_adapt/airpoll/ambient")
airpoll_dir <- file.path(path$adapt, "airpoll")
dir_create(airpoll_dir)
gdal_options <- c("COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES", "BIGTIFF=YES")




################################################################################
#SECTION 2: GET THE SHARE OF PM2.5 ATTRIBUTABLE TO TRANSPORT
################################################################################

#2.1: Share of ambient PM2.5 from road transport (GBD-MAPS) --------------------

#Read the road shares in bands of 100 rows as the full grid has 648 million cells
get_road_share <- function(){
  cat(green("\nGetting road transport shares from GBD-MAPS."))
  prefix <- file.path(ambient_dir, "GBD-MAPS_Gridded_Fractional_Contributions_")
  road <- file(paste0(prefix, "ROAD.csv"), "rt")
  on.exit(close(road))


  #Check that the grid starts in the south-west corner and runs from west to east
  coords <- readLines(paste0(prefix, "LatLon.csv"), n = 3)
  stopifnot(identical(coords, c("Lat,Lon", "-89.995,-179.995", "-89.995,-179.985")),
            identical(readLines(road, n = 1), "ROAD"))


  #Write to a temporary file so an interrupted run does not leave an incomplete map
  grid <- terra::rast(nrows = 18000, ncols = 36000, crs = "EPSG:4326")
  names(grid) <- "road_fraction"
  temp <- tempfile(fileext = ".tif")
  terra::writeStart(grid, filename = temp, datatype = "FLT4S", NAflag = -9999, gdal = gdal_options)
  finished <- FALSE
  on.exit(if(!finished) terra::writeStop(grid), add = TRUE)


  #Limit road shares to 0-1 and reverse the row order as terra starts in the north
  for(last in seq(nrow(grid), 100, by = -100)){
    share <- scan(road, what = double(), nmax = 100 * ncol(grid), quiet = TRUE)
    stopifnot(length(share) == 100 * ncol(grid))
    share[!is.finite(share)] <- NA_real_
    band <- matrix(pmin(pmax(share, 0), 1), nrow = ncol(grid))
    terra::writeValues(grid, as.vector(band[, 100:1]), start = last - 99, nrows = 100)
  }


  #Save the map once all rows have been read
  terra::writeStop(grid)
  finished <- TRUE
  stopifnot(!length(scan(road, what = double(), nmax = 1, quiet = TRUE)))
  fs::file_move(temp, road_file)
}


#Use the existing road shares if already calculated
road_file <- file.path(airpoll_dir, "airpoll_road_fraction_1km.tif")
if(!file.exists(road_file)) get_road_share()



#2.2: Share of PM2.5 emissions from transport (EDGAR) --------------------------

#Reuse the transport shares if they match the EDGAR grid
edgar_dir <- file.path(ambient_dir, "EDGAR_2025_1km_PM2.5_2024")
edgar_file <- file.path(airpoll_dir, "airpoll_transport_fraction_edgar_1km.tif")
edgar_grid <- terra::rast(file.path(edgar_dir, "PM2.5_2024_Transport.tif"))
if(!file.exists(edgar_file) || !terra::compareGeom(edgar_grid, terra::rast(edgar_file), stopOnError = FALSE)){

  #Read in 2024 emissions from all six sectors, including residential heating and cooking
  cat(green("\nGetting transport shares from EDGAR."))
  sectors <- c("Agriculture", "Energy", "Industry", "International", "Residential", "Transport")
  edgar <- terra::rast(file.path(edgar_dir, paste0("PM2.5_2024_", sectors, ".tif")))
  names(edgar) <- tolower(sectors)


  #Calculate the share before writing to disk to avoid rounding total emissions
  get_transport_share <- function(x){
    total <- rowSums(x, na.rm = TRUE)
    transport <- x[, "transport"]
    share <- ifelse(total > 0 & !is.na(transport), transport / total, 0)
    share[rowSums(!is.na(x)) == 0] <- NA_real_
    pmin(pmax(share, 0), 1)
  }


  #Save the transport share once all grid cells have been processed
  temp <- tempfile(fileext = ".tif")
  terra::app(edgar, fun = get_transport_share, filename = temp,
             wopt = list(names = "transport_fraction", datatype = "FLT4S", gdal = gdal_options))
  fs::file_move(temp, edgar_file)
}




################################################################################
#SECTION 3: GET POTENTIAL REDUCTIONS IN TRANSPORT EMISSIONS
################################################################################

#3.1: Read in monthly PM2.5 emissions from GAINS -------------------------------

#Read the transport layer and get the year of each monthly observation
read_gains_transport <- function(file){
  for(layer in c("3:Transportation", "Transportation", 'Transportation"')){
    transport <- tryCatch(terra::rast(file, subds = layer), error = function(e) NULL)
    if(is.null(transport)) next
    dates <- terra::time(transport)
    if(length(dates) && !anyNA(dates)) return(list(raster = transport, date = dates, year = year(dates)))
  }


  #Read the NetCDF dimensions directly if terra treats latitude as the time dimension
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  variable <- grep("^([0-9]+:)?Transportation$", names(nc$var), value = TRUE)
  axes <- nc$var[[variable]]$dim
  stopifnot(identical(vapply(axes, function(x) x$name, ""), c("time", "lon", "lat")))
  dates <- as.Date(axes[[1]]$vals, origin = sub("^days since ", "", axes[[1]]$units))


  #Use the outer edges of the GAINS grid cells as the map extent
  lon <- axes[[2]]$vals
  lat <- axes[[3]]$vals
  dx <- diff(lon[1:2]) / 2
  dy <- diff(lat[1:2]) / 2
  grid <- terra::rast(ncols = length(lon), nrows = length(lat), crs = "EPSG:4326",
                      xmin = min(lon) - dx, xmax = max(lon) + dx,
                      ymin = min(lat) - dy, ymax = max(lat) + dy)
  list(raster = grid, date = dates, year = year(dates), file = file, nc_variable = variable)
}


#Read in emissions under current legislation (CLE) and maximum technically feasible reduction (MTFR)
gains_transport_cle <- read_gains_transport(file.path(ambient_dir, "LRTAP_Baseline_v5_PM25_monthly.nc"))
gains_transport_mtfr <- read_gains_transport(file.path(ambient_dir, "LRTAP_MTFR_v5a_PM25_monthly.nc"))
gains_transport_years <- c(2030, 2040, 2050)



#3.2: Get annual emissions and reduction potential -----------------------------

#Weight monthly emissions by the number of days in each month
calculate_gains_annual_mean <- function(gains_data, year){
  months <- which(gains_data$year == year)
  dates <- gains_data$date[months]
  stopifnot(length(months) == 12, setequal(month(dates), 1:12))
  weights <- days_in_month(dates)
  grid <- gains_data$raster
  if(is.null(gains_data$nc_variable)){
    return(terra::weighted.mean(grid[[months]], w = weights, na.rm = TRUE))
  }


  #Read the same months in latitude bands when working directly with the NetCDF file
  nc <- ncdf4::nc_open(gains_data$file)
  on.exit(ncdf4::nc_close(nc))
  annual <- matrix(NA_real_, ncol(grid), nrow(grid))
  for(first in seq(1, nrow(grid), by = 360)){
    rows <- first:min(first + 359, nrow(grid))
    emissions <- ncdf4::ncvar_get(nc, gains_data$nc_variable, start = c(min(months), 1, first),
                                  count = c(diff(range(months)) + 1, ncol(grid), length(rows)),
                                  collapse_degen = FALSE)
    emissions <- matrix(emissions[months - min(months) + 1, , , drop = FALSE], nrow = 12)
    observed <- is.finite(emissions)
    emissions[!observed] <- 0
    annual[, rows] <- crossprod(weights, emissions) / crossprod(weights, observed)
  }


  #Reverse the latitude bands to match the row order in terra
  terra::setValues(grid, as.vector(annual[, nrow(grid):1]))
}


#Get the share of transport emissions that can be avoided relative to current legislation
gains_transport_reductions <- lapply(gains_transport_years, function(yr){
  cat(green(paste0("\nGetting potential reductions in transport emissions for ", yr, ".")))
  cle <- calculate_gains_annual_mean(gains_transport_cle, yr)
  mtfr <- calculate_gains_annual_mean(gains_transport_mtfr, yr)
  terra::ifel(is.na(cle), NA, terra::ifel(cle > 0, 1 - mtfr / cle, 0)) %>%
    terra::clamp(lower = 0, upper = 1, values = TRUE)
}) %>% terra::rast()
names(gains_transport_reductions) <- paste0("y", gains_transport_years)




################################################################################
#SECTION 4: DEFINE INTERVENTION SCENARIOS AND SAVE DATA
################################################################################

#Save the maximum technically feasible reduction for each year
writeRaster(gains_transport_reductions, file.path(airpoll_dir, "transport_mtfr_reduction.tif"),
            overwrite = TRUE, datatype = "FLT4S", gdal = gdal_options)


#Get the low, medium and high shares of the reduction potential specified in 00
transport_scenarios <- tibble(adapt_scale = names(airpoll_scale_factors),
                              airpoll_scale_factor = as.numeric(airpoll_scale_factors),
                              adapt_scenario = paste0("adapt_", adapt_scale),
                              reduction_potential = "gains_cle_to_mtfr")
saveRDS(transport_scenarios, file.path(airpoll_dir, "transport_scenarios.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nDefining transport air-pollution adaptation complete.\n"))
