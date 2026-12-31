################################################################################
#NAME:         0302_downscale_health_baseline.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Fit the baseline models and allocate risk-deleted deaths and
#              DALYs to city fragments and non-city areas
#RUNNING TIME: 2-9 days to fit all 38 outcomes, 1-10 min with complete matching
#              checkpoints
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nDownscaling baseline health burden started."))




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Read in baseline health data ---------------------------------------------

#Read risk-deleted baseline health burden
health_ihme <- readRDS(file.path(path$health, "baseline/health_rd.rds"))


#Keep one risk-deleted estimate per location, year and outcome
stopifnot(!anyDuplicated(health_ihme[c("ihme_loc_id", "year", "cause_id", "measure")]))



#2.2: Read in covariate data ---------------------------------------------------

#Read baseline covariates by spatial unit
cov_ihme <- readRDS(file.path(path$cov, "cov_ihme.rds"))
cov_city_frag <- readRDS(file.path(path$cov, "cov_city_frag.rds"))
cov_noncities <- readRDS(file.path(path$cov, "cov_noncity.rds"))




################################################################################
#SECTION 3: TIDY DATA
################################################################################

#3.1: Change covariates to wide format -----------------------------------------

#Use log1p to retain zero values of GDP per capita, travel time and population density
get_predictors <- function(x){
  x %>%
    mutate(share_u5 = if_else(pop > 0, pop_u5 / pop, NA_real_),
           share_o65 = if_else(pop > 0, pop_o65 / pop, NA_real_),
           log_gdp_pc = log1p(gdp_pc), log_travel_time = log1p(travel_time), log_pop_dens = log1p(pop_dens))
}


#Get one observation per area and year
cov_to_wide <- function(x){
  x %>%
    pivot_wider(names_from = variable, values_from = value) %>%
    rename(gdp_pc = `gdp/capita`, travel_time = hc_travel_time_popweight) %>%
    get_predictors()
}


#Reshape covariates for each spatial unit
cov_ihme_wide <- cov_to_wide(cov_ihme)
cov_city_frag_wide <- cov_to_wide(cov_city_frag)
cov_noncities_wide <- cov_to_wide(cov_noncities)


#Identify IHME unit-years without population-raster coverage
missing_population_keys <- cov_ihme_wide %>%
  filter(!is.finite(pop) | pop <= 0) %>%
  distinct(country_id, ihme_loc_id, year)
if(nrow(missing_population_keys) > 0){


  #Use national data only where the country consists of one non-city unit
  keys <- c("country_id", "ihme_loc_id", "year")
  noncity_counts <- cov_noncities_wide %>%
    semi_join(missing_population_keys, by = keys) %>%
    count(country_id, ihme_loc_id, year)
  countries <- semi_join(cov_ihme_wide, missing_population_keys, by = c("country_id", "year"))
  stopifnot(nrow(countries) == nrow(missing_population_keys),
            !nrow(semi_join(cov_city_frag_wide, missing_population_keys, by = c("country_id", "year"))),
            nrow(noncity_counts) == nrow(missing_population_keys), all(noncity_counts$n == 1))


  #Read national population and age counts from UN WPP
  age_columns <- c(paste0(seq(0, 95, 5), "-", seq(4, 99, 5)), "100+")
  o65_columns <- tail(age_columns, 8)
  wpp_fallback <- read_excel(
    file.path(path$raw, "03_covariates/demographics",
              "WPP2024_POP_F02_1_POPULATION_5-YEAR_AGE_GROUPS_BOTH_SEXES.xlsx"),
    sheet = "Estimates",
    skip = 16,
    col_types = "text") %>%
    mutate(Year = as.numeric(Year),
           across(all_of(age_columns), as.numeric)) %>%
    filter(Type == "Country/Area", Year %in% years_baseline) %>%
    mutate(country_id = as.character(`ISO3 Alpha-code`),
           year = Year,
           wpp_pop = rowSums(pick(all_of(age_columns)), na.rm = TRUE) * 1000,
           wpp_pop_u5 = `0-4` * 1000,
           wpp_pop_o65 = rowSums(pick(all_of(o65_columns)), na.rm = TRUE) * 1000) %>%
    select(c(country_id, year, wpp_pop, wpp_pop_u5, wpp_pop_o65)) %>%
    semi_join(missing_population_keys, by = c("country_id", "year"))


  #Match each missing year to the corresponding UN population estimate
  stopifnot(!nrow(anti_join(missing_population_keys, wpp_fallback, by = c("country_id", "year"))))


  #Use annual medians for the remaining predictors in these countries
  neutral_predictors <- cov_ihme_wide %>%
    filter(is.finite(pop), pop > 0) %>%
    group_by(year) %>%
    summarise(across(c(gdp_pc, travel_time, pop_dens), ~ median(.x[is.finite(.x)]),
                     .names = "fallback_{.col}"), .groups = "drop")


  #Define function to apply population and neutral predictor fallbacks
  apply_population_fallback <- function(x){
    x %>%
      left_join(wpp_fallback, by = c("country_id", "year")) %>%
      left_join(neutral_predictors, by = "year") %>%
      mutate(use_wpp_fallback = !is.na(wpp_pop),
             pop = if_else(use_wpp_fallback, wpp_pop, pop),
             pop_u5 = if_else(use_wpp_fallback, wpp_pop_u5, pop_u5),
             pop_o65 = if_else(use_wpp_fallback, wpp_pop_o65, pop_o65),
             gdp_pc = if_else(use_wpp_fallback, fallback_gdp_pc, gdp_pc),
             travel_time = if_else(use_wpp_fallback, fallback_travel_time, travel_time),
             pop_dens = if_else(use_wpp_fallback, fallback_pop_dens, pop_dens)) %>%
      get_predictors() %>%
      select(-c(wpp_pop, wpp_pop_u5, wpp_pop_o65,
                fallback_gdp_pc, fallback_travel_time, fallback_pop_dens, use_wpp_fallback))
  }


  #Apply the same population to the IHME location and its non-city area
  cov_ihme_wide <- apply_population_fallback(cov_ihme_wide)
  cov_noncities_wide <- apply_population_fallback(cov_noncities_wide)
}


#Remove targets without positive population
cov_city_frag_wide <- cov_city_frag_wide %>% filter(pop > 0)
cov_noncities_wide <- cov_noncities_wide %>% filter(pop > 0)



#3.2: Prepare the IHME training data ------------------------------------------

#Use only between-location differences in travel time as the underlying map is fixed
base_predictors <- c("log_gdp_pc", "log_travel_time", "log_pop_dens", "share_u5", "share_o65")
model_predictors <- c("log_gdp_pc_between", "log_gdp_pc_within", "log_travel_time_between",
                      "log_pop_dens_between", "log_pop_dens_within", "share_u5_between",
                      "share_u5_within", "share_o65_between", "share_o65_within")


#Define Mundlak decomposition for between- and within-location variation
add_mundlak <- function(x, id_variable){
  x %>%
    group_by(across(all_of(id_variable))) %>%
    mutate(across(all_of(base_predictors),
                  list(between = ~ mean(.x, na.rm = TRUE),
                       within = ~ .x - mean(.x, na.rm = TRUE)),
                  .names = "{.col}_{.fn}")) %>%
    ungroup()
}


#Construct Mundlak training predictors
cov_ihme_wide <- add_mundlak(cov_ihme_wide, "ihme_loc_id")


#Get rates per 100,000 people and infer standard errors from the 95% intervals on the log scale
training_data <- health_ihme %>%
  left_join(cov_ihme_wide, by = c("ihme_loc_id", "year")) %>%
  mutate(rate_rd = value_rd / pop * 100000, log_rate_rd = log(rate_rd),
         se_log_rate_rd = (log(value_rd_high / pop * 100000) - log(value_rd_low / pop * 100000)) /
           (2 * qnorm(0.975)))



#3.3: Prepare the city fragments and non-city areas ---------------------------

#Combine city-fragment and non-city targets
city_targets <- cov_city_frag_wide %>%
  mutate(target_type = "city_frag", target_id = paste0("city_frag_", fragment_id))
noncity_targets <- cov_noncities_wide %>%
  mutate(target_type = "noncity", target_id = paste0("noncity_", ihme_loc_id))
target_data <- bind_rows(city_targets, noncity_targets)


#Construct Mundlak target predictors
target_data <- add_mundlak(target_data, "target_id")


#Save reference means for future within-location changes
target_reference_means <- target_data %>%
  distinct(target_id, across(all_of(paste0(base_predictors, "_between"))))



#3.4: Standardise predictors using the IHME means and standard deviations -----

#Derive predictor means and standard deviations from training data
predictor_means <- sapply(cov_ihme_wide[model_predictors], mean, na.rm = TRUE)
predictor_sds <- sapply(cov_ihme_wide[model_predictors], sd, na.rm = TRUE)
z_predictors <- paste0("z_", model_predictors)


#Standardise training and target predictors
for(i in seq_along(model_predictors)){
  predictor <- model_predictors[i]
  z_predictor <- z_predictors[i]
  training_data[[z_predictor]] <- (training_data[[predictor]] - predictor_means[predictor]) / predictor_sds[predictor]
  target_data[[z_predictor]] <- (target_data[[predictor]] - predictor_means[predictor]) / predictor_sds[predictor]
}



#3.5: Match location and year effects -----------------------------------------
#Define shared location and year factor levels
location_levels <- sort(unique(as.character(training_data$ihme_loc_id)))
baseline_years <- sort(unique(training_data$year))


#Apply shared factor levels to training and target data
training_data <- training_data %>%
  mutate(ihme_loc_factor = factor(as.character(ihme_loc_id), levels = location_levels),
         year_factor = factor(year, levels = baseline_years))
target_data <- target_data %>%
  mutate(ihme_loc_factor = factor(as.character(ihme_loc_id), levels = location_levels),
         year_factor = factor(year, levels = baseline_years))


#Make sure all areas can be linked to the model and have finite predictors
stopifnot(!anyNA(target_data$ihme_loc_factor), setequal(location_levels, as.character(target_data$ihme_loc_id)),
          all(baseline_years %in% target_data$year), all(is.finite(as.matrix(target_data[z_predictors]))),
          all(is.finite(as.matrix(training_data[z_predictors]))), all(is.finite(training_data$log_rate_rd)),
          all(is.finite(training_data$se_log_rate_rd) & training_data$se_log_rate_rd > 0))




################################################################################
#SECTION 4: FIT THE BAYESIAN DOWNSCALING MODEL
################################################################################

#4.1: Set up the outcome models -----------------------------------------------

#Prepare outcome keys and result lists
model_keys <- training_data %>%
  distinct(measure, cause_id, cause_name) %>%
  arrange(measure, cause_id)
expected_model_keys <- crossing(
  measure = c("deaths", "dalys"),
  health_cause_scope %>% select(cause_id, cause_name))
stopifnot(dplyr::setequal(model_keys, expected_model_keys))
health_city_fragments_list <- vector("list", nrow(model_keys))
health_noncities_list <- vector("list", nrow(model_keys))
allocation_models_list <- vector("list", nrow(model_keys))
diagnostics_weak_list <- vector("list", nrow(model_keys))
residual_variance_list <- vector("list", nrow(model_keys))


#Keep one checkpoint per outcome and finish writing it before replacing a previous run
checkpoint_folder <- file.path(path$model, "checkpoints")
dir_create(checkpoint_folder)
save_checkpoint <- function(checkpoint, checkpoint_file){
  tmp <- tempfile(tmpdir = checkpoint_folder)
  saveRDS(checkpoint, tmp)
  fs::file_move(tmp, checkpoint_file)
}


#Fit each health outcome model
for(model_position in seq_len(nrow(model_keys))){


  #Keep the location-years with a positive risk-deleted burden in 0301
  model_key <- model_keys[model_position, ]
  model_data <- training_data %>%
    semi_join(model_key, by = c("measure", "cause_id", "cause_name")) %>%
    arrange(ihme_loc_factor, year_factor)
  if(anyDuplicated(model_data[c("ihme_loc_id", "year")])){
    stop("The selected model contains duplicate IHME location-years.")
  }
  outcome_years <- sort(unique(model_data$year))
  outcome_parent_keys <- model_data %>%
    distinct(ihme_loc_id, year)
  outcome_target_data <- target_data %>%
    semi_join(outcome_parent_keys, by = c("ihme_loc_id", "year")) %>%
    mutate(year_factor = factor(year, levels = outcome_years))
  stopifnot(!nrow(anti_join(outcome_parent_keys, outcome_target_data, by = c("ihme_loc_id", "year"))))
  outcome_target_keys <- outcome_target_data %>%
    transmute(key = ifelse(
      target_type == "city_frag",
      paste(target_type, target_id, city_id, ihme_loc_id, year, sep = "|"),
      paste(target_type, target_id, ihme_loc_id, year, sep = "|"))) %>%
    distinct() %>%
    pull(key)


  #Compare the areas and IHME totals with the previous run before reusing a model
  checkpoint_file <- file.path(checkpoint_folder,
                               paste0("downscaling_", model_key$measure, "_", model_key$cause_id, ".rds"))
  if(file.exists(checkpoint_file)){
    checkpoint <- readRDS(checkpoint_file)
    fragments <- checkpoint$health_city_fragments
    other <- checkpoint$health_noncities
    if(!is.null(fragments) && !is.null(other) && !is.null(checkpoint$allocation_model)){
      saved_keys <- c(with(fragments, paste("city_frag", paste0("city_frag_", fragment_id), city_id,
                                            ihme_loc_id, year, sep = "|")),
                      with(other, paste("noncity", paste0("noncity_", ihme_loc_id), ihme_loc_id, year, sep = "|")))
      totals <- bind_rows(fragments, other) %>%
        group_by(ihme_loc_id, year) %>%
        summarise(saved = sum(value_rd), .groups = "drop") %>%
        full_join(select(model_data, ihme_loc_id, year, value_rd), by = c("ihme_loc_id", "year"))
      current <- with(totals, is.finite(saved) & is.finite(value_rd) &
                        abs(saved - value_rd) <= 1e-8 * pmax(abs(value_rd), 1))


      #Skip completed outcomes whose estimates still add up to the IHME totals
      if(setequal(saved_keys, outcome_target_keys) && nrow(totals) == nrow(model_data) && all(current)){
        health_city_fragments_list[[model_position]] <- fragments
        health_noncities_list[[model_position]] <- other
        allocation_models_list[[model_position]] <- checkpoint$allocation_model
        next
      }
    }
  }


  #Display progress for the models that need fitting
  cat(paste0("\nRunning ", model_key$measure, " from ", model_key$cause_name,
             " (", model_position, " of ", nrow(model_keys), ").\n"))


  #Centre the outcome-specific response and drop unused factor levels
  response_center <- mean(model_data$log_rate_rd)
  model_data <- model_data %>%
    mutate(log_rate_rd_c = log_rate_rd - response_center,
           ihme_loc_factor = droplevels(ihme_loc_factor), year_factor = droplevels(year_factor))


  #Define model formula and prior inputs
  fixed_formula <- log_rate_rd_c ~ z_log_gdp_pc_between + z_log_gdp_pc_within +
                                   z_log_travel_time_between + z_log_pop_dens_between +
                                   z_log_pop_dens_within + z_share_u5_between +
                                   z_share_u5_within + z_share_o65_between +
                                   z_share_o65_within + year_factor
  n_beta <- ncol(model.matrix(fixed_formula, data = model_data))
  beta_prior_mean <- rep(0, n_beta)
  beta_prior_variance <- diag(c(2.5^2, rep(1, n_beta - 1)))
  residual_variance_scale <- median(model_data$se_log_rate_rd^2, na.rm = TRUE)


  #Combine fixed effects and variance estimates from the four chains
  make_chains <- function(model_fits){
    coda::mcmc.list(
      lapply(model_fits, function(model_fit){
        fixed_draws <- as.matrix(model_fit$Sol)
        variance_draws <- as.matrix(model_fit$VCV)
        variance_draws <- variance_draws[, !grepl("meta", colnames(variance_draws)), drop = FALSE]
        colnames(variance_draws) <- paste0("var_", colnames(variance_draws))
        coda::mcmc(cbind(fixed_draws, variance_draws))
      }))
  }


  #Get the scale reduction factor and effective sample size for each coefficient
  diagnose_chains <- function(model_chains){
    model_variables <- colnames(model_chains[[1]])
    rhat <- coda::gelman.diag(model_chains, multivariate = FALSE, autoburnin = FALSE)$psrf
    if(is.matrix(rhat)){
      rhat <- rhat[, 1]
    }
    ess <- coda::effectiveSize(model_chains)
    tibble(variable = model_variables,
           rhat = as.numeric(rhat),
           ess = as.numeric(ess)) %>%
      arrange(desc(rhat))
  }


  #Define residual-variance summary
  summarise_residual_variance <- function(model_chains, model_name){
    residual_draws <- unlist(lapply(model_chains, function(chain){
      as.matrix(chain)[, "var_units"]
    }))
    tibble(model = model_name,
           variance_median = median(residual_draws),
           variance_low = quantile(residual_draws, 0.025),
           variance_high = quantile(residual_draws, 0.975),
           sd_median = sqrt(variance_median),
           sd_low = sqrt(variance_low), sd_high = sqrt(variance_high))
  }



#4.2: Estimate the model with a weak prior on residual variance ---------------

  #Define weak-prior specification and chain seeds
  prior_weak <- list(B = list(mu = beta_prior_mean, V = beta_prior_variance),
                     G = list(G1 = list(V = 1, nu = 3, alpha.mu = 0, alpha.V = 1)),
                     R = list(V = residual_variance_scale, nu = 0.002))
  chain_seeds_weak <- (1234:1237) + (model_position - 1) * 10


  #Fit four independent weak-prior chains
  model_fits_weak <- lapply(chain_seeds_weak, function(chain_seed){
    set.seed(chain_seed)
    MCMCglmm::MCMCglmm(fixed = fixed_formula, random = ~ ihme_loc_factor, rcov = ~ units,
                       family = "gaussian", mev = model_data$se_log_rate_rd^2, data = model_data,
                       prior = prior_weak, nitt = 102000, burnin = 2000, thin = 50,
                       pr = FALSE, DIC = FALSE, verbose = FALSE)
  })


  #Check weak-prior convergence and mixing
  model_chains_weak <- make_chains(model_fits_weak)
  diagnostics_weak_outcome <- diagnose_chains(model_chains_weak)
  diagnostics_weak_list[[model_position]] <- diagnostics_weak_outcome %>%
    mutate(measure = model_key$measure,
           cause_id = model_key$cause_id, cause_name = model_key$cause_name, .before = 1)
  residual_variance_list[[model_position]] <- summarise_residual_variance(model_chains_weak, "Weak residual prior") %>%
    mutate(measure = model_key$measure, cause_id = model_key$cause_id, cause_name = model_key$cause_name, .before = 1)
  rhat <- filter(diagnostics_weak_outcome, variable != "var_units")$rhat
  if(any(!is.finite(rhat) | rhat > 1.02)) stop("Coefficient chains did not converge.")


  #Retain posterior coefficient draws
  fixed_draws <- do.call(rbind, lapply(model_fits_weak, function(model_fit){
      as.matrix(model_fit$Sol)
    }))
  n_prediction_draws <- min(1000, nrow(fixed_draws))
  prediction_draw_rows <- round(seq(1, nrow(fixed_draws), length.out = n_prediction_draws))
  fixed_draws <- fixed_draws[prediction_draw_rows, , drop = FALSE]


  #Save coefficient draws for future allocation
  allocation_models_list[[model_position]] <- list(
    measure = model_key$measure, cause_id = model_key$cause_id,
    cause_name = model_key$cause_name,
    risk = first(model_data$risk), coefficient_draws = fixed_draws[, z_predictors, drop = FALSE])




################################################################################
#SECTION 5: ALLOCATE THE BASELINE BURDEN
################################################################################

#5.1: Match the model matrix to the coefficient draws -------------------------

  #Construct and align target model matrix
  target_matrix <- model.matrix(delete.response(terms(fixed_formula)), data = outcome_target_data)
  if(!setequal(colnames(target_matrix), colnames(fixed_draws))){
    stop("Training and target model matrices contain different predictors.")
  }
  target_matrix <- target_matrix[, colnames(fixed_draws), drop = FALSE]



#5.2: Allocate each IHME burden across city fragments and non-city areas ------

  #Prepare annual result lists
  city_fragment_estimates <- vector("list", length(outcome_years))
  interval <- function(draws, p) unname(apply(draws, 1, quantile, p))
  noncity_estimates <- vector("list", length(outcome_years))


  #Allocate each baseline year separately
  set.seed(4321 + model_position)
  for(year_position in seq_along(outcome_years)){


    #Select year-specific targets
    target_year_value <- outcome_years[year_position]
    target_rows <- which(outcome_target_data$year == target_year_value)
    target_year <- outcome_target_data[target_rows, ]
    target_matrix_year <- target_matrix[target_rows, , drop = FALSE]


    #Initialise annual burden storage
    burden_draws_year <- matrix(NA_real_, nrow = nrow(target_year), ncol = n_prediction_draws)
    burden_central_year <- rep(NA_real_, nrow(target_year))
    parent_groups <- split(seq_len(nrow(target_year)), target_year$ihme_loc_id)


    #Allocate burden within each IHME parent
    for(parent_rows in parent_groups){


      #Match parent health burden
      parent_id <- target_year$ihme_loc_id[parent_rows[1]]
      parent_health <- model_data %>%
        filter(ihme_loc_id == parent_id & year == target_year_value)
      if(nrow(parent_health) != 1){
        stop("Each target parent must match one IHME health observation.")
      }


      #Weight the relative rates by population as the common parent effect cancels
      linear_predictor <- target_matrix_year[parent_rows, , drop = FALSE] %*% t(fixed_draws)
      linear_predictor <- sweep(linear_predictor, 2, apply(linear_predictor, 2, max), "-")
      allocation_draws <- sweep(exp(linear_predictor), 1, target_year$pop[parent_rows], "*")
      allocation_draws <- sweep(allocation_draws, 2, colSums(allocation_draws), "/")


      #Propagate reported IHME uncertainty and reconcile every draw to its parent burden
      parent_burden_draws <- exp(rnorm(n_prediction_draws,
                                       mean = log(parent_health$value_rd),
                                       sd = parent_health$se_log_rate_rd))
      burden_draws_year[parent_rows, ] <- sweep(allocation_draws, 2, parent_burden_draws, "*")
      burden_central_year[parent_rows] <- rowMeans(allocation_draws) * parent_health$value_rd


      #Check reconciliation to the parent burden
      if(abs(sum(burden_central_year[parent_rows]) - parent_health$value_rd) >
         1e-8 * parent_health$value_rd){
        stop("Downscaled estimates do not reconcile to the IHME parent burden.")
      }
    }


    #Get the point estimate and 95% interval for each city fragment
    city_rows <- which(target_year$target_type == "city_frag")
    city_fragment_draws <- burden_draws_year[city_rows, , drop = FALSE]
    city_fragment_details <- target_year[city_rows, ]
    city_fragment_estimates[[year_position]] <- city_fragment_details %>%
      transmute(fragment_id, city_id, city_name, country_id, ihme_loc_id,
                measure = model_key$measure, cause_id = model_key$cause_id,
                cause_name = model_key$cause_name, year,
                risk = first(model_data$risk),
                value_rd = burden_central_year[city_rows],
                value_rd_low = interval(city_fragment_draws, 0.025),
                value_rd_high = interval(city_fragment_draws, 0.975))


    #Summarise non-city regions directly because each has one IHME parent
    noncity_rows <- which(target_year$target_type == "noncity")
    noncity_draws <- burden_draws_year[noncity_rows, , drop = FALSE]
    noncity_details <- target_year[noncity_rows, ]
    noncity_estimates[[year_position]] <- noncity_details %>%
      transmute(country_id, region_id, ihme_loc_id,
                measure = model_key$measure, cause_id = model_key$cause_id,
                cause_name = model_key$cause_name, year,
                risk = first(model_data$risk),
                value_rd = burden_central_year[noncity_rows],
                value_rd_low = interval(noncity_draws, 0.025),
                value_rd_high = interval(noncity_draws, 0.975))
  }


  #Combine annual estimates for the current outcome
  health_city_fragments_list[[model_position]] <- bind_rows(city_fragment_estimates)
  health_noncities_list[[model_position]] <- bind_rows(noncity_estimates)


  #Save completed outcome checkpoint
  checkpoint <- list(
    health_city_fragments = health_city_fragments_list[[model_position]],
    health_noncities = health_noncities_list[[model_position]],
    allocation_model = allocation_models_list[[model_position]],
    diagnostics_weak = diagnostics_weak_list[[model_position]],
    residual_variance = residual_variance_list[[model_position]])
  save_checkpoint(checkpoint, checkpoint_file)


  #Release the chains before fitting the next model
  rm(model_fits_weak, model_chains_weak, fixed_draws, target_matrix)
  gc()
}


#Combine deaths and DALYs across causes
health_city_fragments <- bind_rows(health_city_fragments_list)
health_noncities <- bind_rows(health_noncities_list)


#Prepare baseline target prediction data
target_prediction_data <- target_data %>%
  select(any_of(c("target_id", "target_type", "fragment_id", "city_id",
                  "city_name", "country_id", "region_id", "ihme_loc_id",
                  "year", "pop")), all_of(z_predictors))


#Bundle allocation models and standardisation inputs
allocation_model_bundle <- list(
  outcome_models = allocation_models_list,
  base_predictors = base_predictors,
  model_predictors = model_predictors,
  z_predictors = z_predictors,
  predictor_means = predictor_means,
  predictor_sds = predictor_sds,
  target_reference_means = target_reference_means,
  target_prediction_data = target_prediction_data,
  baseline_years = baseline_years, allocation_parent = "ihme_loc_id")




################################################################################
#SECTION 6: SAVE AND CLOSE
################################################################################

#Save downscaled baseline burden and allocation models
saveRDS(health_city_fragments, file.path(path$health, "baseline/health_rd_city.rds"))
saveRDS(health_noncities, file.path(path$health, "baseline/health_rd_noncity.rds"))
dir_create(path$model)
saveRDS(allocation_model_bundle, file.path(path$model, "allocation.rds"))


#Remove data that is no longer needed
clean_workspace()


#Display completion message
cat(green("\n\nDownscaling baseline health burden complete."))
