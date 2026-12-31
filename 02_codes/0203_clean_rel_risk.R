################################################################################
#NAME:         0203_clean_rel_risk.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Prepare relative risk curves and minimum risk exposure levels for
#              heat and PM2.5, including uncertainty draws
#RUNNING TIME: 30 sec to 4 min
################################################################################




################################################################################
#SECTION 1: SET UP RELATIVE RISK DRAWS
################################################################################

#Display starting message
cat(green("\n\nCleaning relative risk data started."))


#Use the same draw numbers for heat and PM2.5
rr_dir <- file.path(path$raw, "06_rr")
draw_names <- paste0("draw_", 1:1000)
tmrel_names <- paste0("tmrel_", 1:100)


#Order the draws numerically and allow for numbering starting at zero or one
order_numbered_names <- function(x, prefix){
  columns <- grep(paste0("^", prefix, "[0-9]+$"), x, value = TRUE)
  index <- as.integer(sub(prefix, "", columns))
  n_draws <- if(prefix == "draw_") 1000L else 100L
  stopifnot(identical(sort(index), 0:(n_draws - 1L)) || identical(sort(index), seq_len(n_draws)))
  columns[order(index)]
}




################################################################################
#SECTION 2: CLEAN HEAT RELATIVE RISKS
################################################################################

#2.1: Heat exposure-response curves -------------------------------------------

#Match the heat curves to GBD causes
heat_causes <- tribble(
  ~curve_name,       ~cause_id,
  "ckd",             589,
  "cvd_cmp",         499,
  "cvd_htn",         498,
  "cvd_ihd",         493,
  "cvd_stroke",      494,
  "diabetes",        587,
  "inj_animal",      709,
  "inj_disaster",    729,
  "inj_drowning",    698,
  "inj_homicide",    724,
  "inj_mech",        704,
  "inj_othunintent", 716,
  "inj_suicide",     718,
  "inj_trans_other", 695,
  "inj_trans_road",  689,
  "lri",             322,
  "resp_copd",       509) %>%
  left_join(select(health_cause_scope, cause_id, cause_name), by = "cause_id", relationship = "many-to-one")


#Read the 1,000 samples for each cause and convert log relative risks to relative risks
heat_rr_list <- vector("list", nrow(heat_causes))
for(i in seq_len(nrow(heat_causes))){
  cat(green("\nReading heat curves for ", heat_causes$cause_name[i], "."))
  file <- file.path(rr_dir, "heat_rr/ERF", paste0(heat_causes$curve_name[i], "_curve_samples.csv"))
  heat_rr <- data.table::fread(file, data.table = FALSE)
  old_draw_names <- order_numbered_names(names(heat_rr), "draw_")
  names(heat_rr)[match(old_draw_names, names(heat_rr))] <- draw_names
  heat_rr[draw_names] <- lapply(heat_rr[draw_names], exp)


  #Match daily temperatures to the 0.1 degree intervals in 0202c
  heat_rr <- heat_rr %>%
    mutate(cause_id = heat_causes$cause_id[i], cause_name = heat_causes$cause_name[i],
           daily_temp_c = round(daily_temperature, 1)) %>%
    select(cause_id, cause_name, annual_temp_c = annual_temperature, daily_temp_c, all_of(draw_names)) %>%
    arrange(annual_temp_c, daily_temp_c)
  heat_rr_list[[i]] <- heat_rr
}


#Combine the curves and release memory before reading the PM2.5 files
heat_rr <- data.table::rbindlist(heat_rr_list, use.names = TRUE) %>% as.data.frame()
saveRDS(heat_rr, file.path(path$rr, "heat_rr.rds"))
rm(heat_rr, heat_rr_list)
gc()



#2.2: Theoretical minimum risk exposure levels (TMRELs) -----------------------

#Read the 100 minimum-risk temperature draws for each location
files <- list.files(file.path(rr_dir, "heat_rr/TMRELs"), pattern = "^tmrel_[0-9]+[.]csv$", full.names = TRUE)
heat_tmrel <- map_dfr(files, data.table::fread, data.table = FALSE)
old_tmrel_names <- order_numbered_names(names(heat_tmrel), "tmrel_")
names(heat_tmrel)[match(old_tmrel_names, names(heat_tmrel))] <- tmrel_names


#Keep the draws by location, year and mean annual temperature
heat_tmrel <- heat_tmrel %>%
  select(ihme_loc_id = location_id, year = year_id, annual_temp_c = meanTempCat, all_of(tmrel_names)) %>%
  arrange(ihme_loc_id, year, annual_temp_c)
saveRDS(heat_tmrel, file.path(path$rr, "heat_tmrel.rds"))




################################################################################
#SECTION 3: CLEAN AIR POLLUTION RELATIVE RISKS
################################################################################

#3.1: PM2.5 exposure-response curves ------------------------------------------

#Use the type 2 diabetes curve for diabetes mellitus to avoid counting both causes
airpoll_causes <- tribble(
  ~file_name,                     ~cause_id, ~input_scale,
  "COPD",                         509,       "rr",
  "DEMENTIA",                     543,       "log_rr",
  "DIABETES",                     587,       "rr",
  "LUNG_CANCER",                  426,       "rr",
  "ISCHEMIC_HEART_DISEASE",       493,       "log_rr",
  "STROKE",                       494,       "log_rr",
  "LOWER_RESPIRATORY_INFECTIONS", 322,       "log_rr") %>%
  left_join(select(health_cause_scope, cause_id, cause_name), by = "cause_id", relationship = "many-to-one") %>%
  select(file_name, cause_id, cause_name, input_scale)


#Read the PM2.5 curves and convert only those supplied on the log scale
airpoll_dir <- file.path(rr_dir, "airpoll_rr/IHME_GBD_2023_AIR_POLLUTION_1990_2021_RR_CURVES")
airpoll_rr_list <- vector("list", nrow(airpoll_causes))
for(i in seq_len(nrow(airpoll_causes))){
  pattern <- paste0("_PM_RR_", airpoll_causes$file_name[i], "_DRAWS_.*[.]CSV$")
  file <- list.files(airpoll_dir, pattern = pattern, full.names = TRUE)
  stopifnot(length(file) == 1)
  airpoll_rr <- data.table::fread(file, data.table = FALSE)
  old_draw_names <- order_numbered_names(names(airpoll_rr), "draw_")
  names(airpoll_rr)[match(old_draw_names, names(airpoll_rr))] <- draw_names
  if(airpoll_causes$input_scale[i] == "log_rr"){
    airpoll_rr[draw_names] <- lapply(airpoll_rr[draw_names], exp)
  }


  #Order the draws by PM2.5 concentration for each cause
  airpoll_rr_list[[i]] <- airpoll_rr %>%
    mutate(cause_id = airpoll_causes$cause_id[i], cause_name = airpoll_causes$cause_name[i]) %>%
    select(cause_id, cause_name, pm25_ugm3 = exposure, all_of(draw_names)) %>%
    arrange(pm25_ugm3)
}


#Combine and save the PM2.5 curves
airpoll_rr <- data.table::rbindlist(airpoll_rr_list, use.names = TRUE) %>% as.data.frame()
saveRDS(airpoll_rr, file.path(path$rr, "air_rr.rds"))



#3.2: PM2.5 TMRELs ------------------------------------------------------------

#Use the GBD 2019 draws as the 2.4-5.9 ug/m3 range was retained in GBD 2023
file <- file.path(rr_dir, "airpoll_rr/GBD_2019/IHME_GBD_2019_PM_RISK_TMREL_DRAWS_Y2021M01D06.csv")
airpoll_tmrel <- read.csv(file) %>%
  rename(tmrel_ugm3 = x) %>%
  mutate(draw = 1:n(), .before = 1)
saveRDS(airpoll_tmrel, file.path(path$rr, "air_tmrel.rds"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nCleaning relative risk data complete."))
