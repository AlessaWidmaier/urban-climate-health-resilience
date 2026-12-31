################################################################################
#NAME:         0101_clean_geographies.R
#AUTHOR:       Alessa Widmaier and co-authors
#DESCRIPTION:  Match GHSL city boundaries to IHME locations and delineate the
#              remaining non-city areas
#RUNNING TIME: 5-25 min
################################################################################




################################################################################
#SECTION 1: INITIATE
################################################################################

#Display starting message
cat(green("\n\nCleaning geographical data started."))


#Use the 2020 boundaries throughout the baseline and the nearest GHSL year thereafter
ghsl_boundary_years <- tibble(year = c(years_baseline, years_future),
                              boundary_year = ifelse(year <= 2023, 2020, round(year / 5) * 5))
boundary_years <- sort(unique(ghsl_boundary_years$boundary_year))




################################################################################
#SECTION 2: LOAD DATA
################################################################################

#2.1: Read in GHSL cities and IHME locations -----------------------------------

#Read in the city outlines and corresponding city names and country codes
geo_raw_dir <- file.path(path$raw, "01_geographies")
ghsl_file <- file.path(geo_raw_dir, "GHSL_cities/GHS_WUP_MTUC_MT_GLOBE_R2025A_v1_1")
ghsl_cities <- terra::vect(paste0(ghsl_file, ".shp"))
ghsl_city_metadata <- read_excel(paste0(ghsl_file, ".xlsx"), sheet = "UC_STATS",
                                 col_types = c("text", "numeric", "text", "numeric", "text",
                                               "skip", "numeric", rep("skip", 8)))


#Read in the IHME location hierarchy
ihme_locations <- read_excel(file.path(geo_raw_dir, "IHME_hierarchies/IHME_hierarchies.xlsx"),
                             sheet = "All Location Hierarchies") %>%
  select(c(ihme_loc_id = 2, ihme_loc_name = 3, parent_loc_id = 4, admin_level = 5))



#2.2: Read in national and subnational boundaries ------------------------------

#Read in the three administrative levels from the World Bank
wb_file <- file.path(geo_raw_dir, "WB_countries/World Bank Official Boundaries - Admin ")
wb_countries <- terra::vect(paste0(wb_file, "0_all_layers.gpkg")) %>%
  select(c(country_id = ISO_A3, country_name = NAM_0)) %>%
  project(crs_choice)
wb_admin1 <- terra::vect(paste0(wb_file, "1.gpkg")) %>%
  select(c(country_id = ISO_A3, region_id = ADM1CD_c, region_name = NAM_1)) %>%
  project(crs_choice)
wb_admin2 <- terra::vect(paste0(wb_file, "2.gpkg")) %>%
  select(c(country_id = ISO_A3, region_id = ADM2CD_c, region_name = NAM_2)) %>%
  project(crs_choice)


#Add separate outlines for Taiwan and the provinces missing in Iran and Pakistan
individual_dir <- file.path(geo_raw_dir, "individual_country_boundaries")
twn_map <- terra::vect(file.path(geo_raw_dir, "WB_countries/world-administrative-boundaries.shp")) %>%
  filter(English_Nam == "Taiwan") %>%
  select(c(country_id = ISO_3_terri, country_name = English_Nam)) %>%
  project(crs_choice)
irn_map <- terra::vect(file.path(individual_dir, "gadm41_IRN.gpkg"), layer = "ADM_ADM_1")
pak_map <- terra::vect(file.path(individual_dir, "pak_admin_boundaries/pak_admin1.shp"))




################################################################################
#SECTION 3: CLEAN CITY BOUNDARIES
################################################################################

#3.1: Match city names and country codes to GHSL polygons -----------------------

#Include the French overseas departments in France and Hong Kong and Macao in China
france_ids <- c("FRA", "GLP", "GUF", "MTQ", "MYT", "REU")
ghsl_city_metadata <- ghsl_city_metadata %>%
  filter(Year %in% boundary_years) %>%
  transmute(mtuc_id = as.character(ID_MTUC), boundary_year = as.integer(Year),
            city_id = as.integer(ID_UC_G0),
            city_name = ifelse(is.na(UCname) | UCname == "N/A", paste0("GHSL city ", ID_UC_G0), UCname),
            country_id = countrycode(as.integer(UNLocID), "un", "iso3c",
                                     custom_match = c("158" = "TWN", "412" = "XKX", "1910" = "PSE")),
            country_id = case_when(country_id %in% france_ids ~ "FRA",
                                   country_id %in% c("HKG", "MAC") ~ "CHN",
                                   TRUE ~ country_id)) %>%
  distinct()
stopifnot(!anyDuplicated(ghsl_city_metadata$mtuc_id), !anyNA(ghsl_city_metadata$country_id))


#Correct the country codes for three cities in Colombia, Bolivia and India
ghsl_cities <- ghsl_cities %>%
  filter(Year %in% boundary_years) %>%
  select(c(mtuc_id = ID_MTUC, boundary_year = Year, city_id = ID_UC_G0)) %>%
  left_join(ghsl_city_metadata, by = c("mtuc_id", "boundary_year", "city_id")) %>%
  mutate(country_id = recode(as.character(city_id), "1448" = "COL", "1555" = "BOL",
                             "3145" = "IND", .default = country_id)) %>%
  project(crs_choice) %>%
  terra::makeValid()
stopifnot(!anyNA(ghsl_cities$city_name), !anyNA(ghsl_cities$country_id))



#3.2: Keep the same cities over time -------------------------------------------

#Keep cities observed in 2020 except Caleta Sanitaria, which has no population data
city_ids <- setdiff(ghsl_cities$city_id[ghsl_cities$boundary_year == 2020], 1904)
ghsl_cities <- ghsl_cities %>%
  filter(city_id %in% city_ids) %>%
  mutate(boundary_source_year = boundary_year)


#Carry forward the last available outline where a city disappears from GHSL
city_years <- as.data.frame(ghsl_cities)
carried <- lapply(boundary_years, function(yr){
  missing_ids <- setdiff(city_ids, city_years$city_id[city_years$boundary_year == yr])
  if(!length(missing_ids)) return(NULL)


  #Find the most recent boundary for each missing city
  previous <- city_years %>%
    filter(city_id %in% missing_ids, boundary_year < yr) %>%
    group_by(city_id) %>%
    slice_max(boundary_year, n = 1, with_ties = FALSE)


  #Update the year and identifier only
  ghsl_cities[match(previous$mtuc_id, ghsl_cities$mtuc_id), ] %>%
    mutate(boundary_year = yr, mtuc_id = paste0(city_id, "_", yr))
})
carried <- purrr::compact(carried)
if(length(carried)) ghsl_cities <- rbind(ghsl_cities, do.call(rbind, carried))



#3.3: Remove overlaps with carried-forward boundaries ---------------------------

#Keep the older outline wherever two cities would otherwise cover the same area
city_attributes <- c("mtuc_id", "boundary_year", "city_id", "city_name", "country_id", "boundary_source_year")
city_boundaries <- lapply(boundary_years, function(yr){
  cities <- ghsl_cities %>%
    filter(boundary_year == yr) %>%
    project("EPSG:6933") %>%
    terra::makeValid()


  #Skip the overlay where all cities have an observed boundary
  source_years <- sort(unique(cities$boundary_source_year))
  if(length(source_years) == 1) return(cities)


  #Subtract all earlier outlines before adding the next set of cities
  earlier <- NULL
  for(source_year in source_years){
    current <- cities[cities$boundary_source_year == source_year, ]
    if(!is.null(earlier)) current <- terra::erase(current, terra::aggregate(earlier))
    current <- terra::aggregate(current, by = city_attributes)
    if(source_year == yr) return(rbind(current, earlier))
    earlier <- if(is.null(earlier)) current else rbind(earlier, current)
  }
  earlier
})


#Reproject all four sets of boundaries to the common coordinate system
ghsl_cities <- do.call(rbind, city_boundaries) %>%
  terra::makeValid() %>%
  project(crs_choice) %>%
  terra::makeValid() %>%
  select(c(mtuc_id, boundary_year, city_id, city_name, country_id))
stopifnot(nrow(ghsl_cities) == length(city_ids) * length(boundary_years),
          !anyDuplicated(ghsl_cities$mtuc_id))
rm(city_boundaries, city_years, carried, ghsl_city_metadata)




################################################################################
#SECTION 4: MATCH IHME LOCATIONS TO WORLD BANK BOUNDARIES
################################################################################

#4.1: Match countries ----------------------------------------------------------

#Assign ISO codes where country names differ between IHME and the World Bank
ihme_harm <- c(
  "American Samoa" = "ASM", "Bahamas" = "BHS", "Bermuda" = "BMU",
  "Bolivia (Plurinational State of)" = "BOL", "Cook Islands" = "COK", "Czechia" = "CZE",
  "Democratic People's Republic of Korea" = "PRK", "Democratic Republic of the Congo" = "COD",
  "Egypt" = "EGY", "Gambia" = "GMB", "Greenland" = "GRL", "Guam" = "GUM",
  "Iran (Islamic Republic of)" = "IRN", "Kyrgyzstan" = "KGZ",
  "Micronesia (Federated States of)" = "FSM", "Niue" = "NIU", "Northern Mariana Islands" = "MNP",
  "Palestine" = "PSE", "Puerto Rico" = "PRI", "Republic of Moldova" = "MDA",
  "Sao Tome and Principe" = "STP", "Slovakia" = "SVK", "Taiwan" = "TWN", "Tokelau" = "TKL",
  "United Republic of Tanzania" = "TZA", "United States Virgin Islands" = "VIR",
  "Venezuela (Bolivarian Republic of)" = "VEN", "Yemen" = "YEM")
ihme_countries <- ihme_locations %>%
  filter(admin_level == 3) %>%
  select(c(ihme_loc_id, ihme_loc_name)) %>%
  left_join(distinct(as.data.frame(wb_countries)), by = c("ihme_loc_name" = "country_name")) %>%
  mutate(country_id = recode(ihme_loc_name, !!!ihme_harm, .default = country_id),
         country_id = ifelse(country_id %in% france_ids, "FRA", country_id)) %>%
  select(c(country_id, ihme_loc_id)) %>%
  distinct()


#Combine the French territories and separate Taiwan from China before adding Hong Kong and Macao
wb_countries <- wb_countries %>%
  mutate(country_id = ifelse(country_id %in% france_ids, "FRA", country_id))
chn_map <- wb_countries %>%
  filter(country_id == "CHN") %>%
  terra::erase(twn_map)
chn_map <- rbind(chn_map, filter(wb_countries, country_id == "HKG"),
                 filter(wb_countries, country_id == "MAC")) %>%
  terra::aggregate()
values(chn_map) <- data.frame(country_id = "CHN", country_name = "China")
wb_countries <- rbind(wb_countries[!wb_countries$country_id %in% c("CHN", "HKG", "MAC"), ], chn_map, twn_map)



#4.2: Harmonise subnational names ----------------------------------------------

#Correct names imported with the wrong character encoding
fix_subnational <- function(x){
  y <- iconv(x, from = "UTF-8", to = "WINDOWS-1252")
  y <- iconv(y, from = "UTF-8", to = "UTF-8")
  ifelse(is.na(y), x, y)
}


#Remove accents, spaces and punctuation before matching
fix_ascii <- function(x){
  x %>%
    stringi::stri_trans_general("Latin-ASCII") %>%
    str_to_lower() %>%
    str_replace_all("[^a-z0-9]+", "")
}
wb_admin1$region_name <- fix_ascii(fix_subnational(wb_admin1$region_name))
wb_admin2$region_name <- fix_ascii(fix_subnational(wb_admin2$region_name))


#Align alternative spellings and former province names with the World Bank
subnational_harm <- c(
  "lubelskie" = "lubeiskie", "malopolskie" = "malopolske", "aichi" = "aiti", "chiba" = "tiba",
  "fukui" = "hukui", "fukuoka" = "hukuoka", "fukushima" = "hukusima", "hiroshima" = "hirosima",
  "hokkaido" = "hokkaidoo", "hyogo" = "hyoogo", "ishikawa" = "isikawa", "kagoshima" = "kagosima",
  "kochi" = "kooti", "kyoto" = "kyooto", "oita" = "ooita", "osaka" = "oosaka", "shiga" = "siga",
  "shimane" = "simane", "shizuoka" = "sizuoka", "tochigi" = "totigi", "tokushima" = "tokusima",
  "tokyo" = "tookyoo", "yamaguchi" = "yamaguti", "yamanashi" = "yamanasi", "abruzzo" = "abruzzi",
  "provinciaautonomadibolzano" = "bolzano", "provinciaautonomaditrento" = "trento",
  "coahuila" = "coahuiladezaragoza", "mexicocity" = "ciudaddemexico",
  "chaharmahaalandbakhtiari" = "chaharmahalobakhtiyar", "hamadan" = "hamedan",
  "isfahan" = "esfahan", "kohgiluyehandboyerahmad" = "kohgiluyehvaboyerahma",
  "kurdistan" = "kordestan", "sistanandbaluchistan" = "sistanobaluchestan",
  "jakarta" = "dkijakarta", "eastjava" = "jawatimur", "westjava" = "jawabarat",
  "centraljava" = "jawatengah", "southsulawesi" = "sulawesiselatan",
  "northsulawesi" = "sulawesiutara", "centralsulawesi" = "sulawesitengah",
  "westsulawesi" = "sulawesibarat", "southeastsulawesi" = "sulawesitenggara",
  "northsumatra" = "sumaterautara", "westsumatra" = "sumaterabarat",
  "southsumatra" = "sumateraselatan", "eastkalimantan" = "kalimantantimur",
  "westkalimantan" = "kalimantanbarat", "centralkalimantan" = "kalimantantengah",
  "southkalimantan" = "kalimantanselatan", "northkalimantan" = "kalimantanutara",
  "eastnusatenggara" = "nusatenggaratimur", "westnusatenggara" = "nusatenggarabarat",
  "riauislands" = "kepulauanriau", "northmaluku" = "malukuutara", "westpapua" = "papuabarat",
  "bangkabelitungislands" = "kepulauanbangkabelitung", "yogyakarta" = "daerahistimewayogyakarta",
  "samarwesternsamar" = "samar", "qom" = "ghom", "qazvin" = "ghazvin",
  "cotabatonorthcotabato" = "cotabato", "benishangulgumuz" = "benishangulgumz",
  "gambella" = "gambela", "southwest" = "southwestethiopia",
  "southernnationsnationalitiesandpeoples" = "snnp", "akwaibom" = "akwalbom",
  "fctabuja" = "federalcapitalterritory", "islamabadcapitalterritory" = "federalcapitalterritory",
  "nasarawa" = "nassarawa", "moreogromsdal" = "moereogromsdal", "davaodeoro" = "compostelavalley")


#Keep the most detailed IHME locations and identify their parent countries
ihme_subnational <- ihme_locations %>%
  filter(admin_level > 3) %>%
  transmute(ihme_loc_id, ihme_loc_name = fix_ascii(fix_subnational(ihme_loc_name)), parent_loc_id)
ihme_subnational <- ihme_subnational %>%
  left_join(ihme_subnational, by = c("parent_loc_id" = "ihme_loc_id")) %>%
  filter(!ihme_loc_name.x %in% ihme_loc_name.y) %>%
  transmute(ihme_loc_id,
            ihme_loc_name = recode(ihme_loc_name.x, !!!subnational_harm, .default = ihme_loc_name.x),
            parent_loc_id = coalesce(parent_loc_id.y, parent_loc_id)) %>%
  left_join(ihme_countries, by = c("parent_loc_id" = "ihme_loc_id")) %>%
  select(c(ihme_loc_id, ihme_loc_name, country_id)) %>%
  distinct()



#4.3: Match locations by name within each country ------------------------------

#Match provinces first and use the second level for the remaining Italian and Philippine locations
match_regions <- function(regions, locations){
  regions %>%
    left_join(locations, by = c("country_id", "region_name" = "ihme_loc_name")) %>%
    filter(!is.na(ihme_loc_id), !is.na(region_id)) %>%
    select(c(country_id, region_id, ihme_loc_id))
}
admin1 <- match_regions(wb_admin1, ihme_subnational)
admin2 <- ihme_subnational %>%
  filter(country_id %in% c("ITA", "PHL"), !ihme_loc_id %in% admin1$ihme_loc_id) %>%
  match_regions(wb_admin2, .)


#Use national boundaries for countries without subnational estimates
national <- wb_countries %>%
  filter(!is.na(country_id)) %>%
  terra::aggregate(by = "country_id")
values(national) <- as.data.frame(national) %>%
  select(country_id) %>%
  left_join(ihme_countries, by = "country_id")
national <- national %>%
  mutate(region_id = NA_character_) %>%
  select(c(country_id, region_id, ihme_loc_id)) %>%
  filter(!is.na(ihme_loc_id), !country_id %in% c(admin1$country_id, admin2$country_id))




################################################################################
#SECTION 5: ADJUST BOUNDARIES WHERE IHME AND WORLD BANK REGIONS DIFFER
################################################################################

#5.1: Group smaller administrative units to match IHME -------------------------

#Keep the provinces and districts still to be matched
remaining1 <- wb_admin1 %>%
  filter(country_id %in% c("IND", "IDN", "NOR"), !region_id %in% admin1$region_id)
remaining2 <- wb_admin2 %>%
  filter(country_id %in% c("PHL", "GBR"), !region_id %in% admin2$region_id)


#Assign three Philippine cities to their respective provinces
phl <- remaining2 %>%
  filter(country_id == "PHL") %>%
  mutate(region_name = recode(region_name, cityofisabela = "basilan", zamboangacity = "zamboangadelsur",
                              cotabatocity = "maguindanao", .default = NA_character_))


#Group the smaller Indian union territories and add Jammu and Kashmir
ind <- remaining1 %>%
  filter(country_id == "IND") %>%
  mutate(region_name = ifelse(region_name %in% c("chandigarh", "damananddiu", "dadraandnagarhaveli",
                                                 "lakshadweep", "puducherry", "andamanandnicobarislands"),
                              "otherunionterritories", NA_character_))
jammu <- wb_countries %>%
  filter(country_name == "Jammu and Kashmir") %>%
  mutate(country_id = "IND", region_id = "IND999", region_name = "jammukashmirandladakh") %>%
  select(c(country_id, region_id, region_name))


#Recombine the new Indonesian provinces into Papua and West Papua
idn <- remaining1 %>%
  filter(country_id == "IDN") %>%
  mutate(region_name = case_when(region_name %in% c("papuaselatan", "papuatengah", "papuapegunungan") ~ "papua",
                                 region_name == "papuabaratdaya" ~ "papuabarat"))


#Group English counties into the nine IHME regions
gbr <- remaining2 %>%
  filter(country_id == "GBR", str_sub(region_id, 1, 6) == "GBR002") %>%
  mutate(region_name = case_when(
    region_name %in% c("derbyshire", "leicestershire", "lincolnshire", "northamptonshire",
                       "nottinghamshire") ~ "eastmidlands",
    region_name %in% c("bedfordshire", "cambridgeshire", "essex", "hertfordshire",
                       "norfolkshire", "suffolk") ~ "eastofengland",
    region_name %in% c("cleveland", "durham", "northumberland", "tyneandwear") ~ "northeastengland",
    region_name %in% c("cheshire", "cumbria", "greatermanchest", "lancashire", "merseyside") ~ "northwestengland",
    region_name %in% c("berkshire", "buckinghamshire", "eastsussex", "hampshire", "isleofwight",
                       "kent", "oxfordshire", "surrey", "westsussex") ~ "southeastengland",
    region_name %in% c("avon", "cornwall", "devonshire", "dorsetshire", "gloucestershire",
                       "somersetshire", "wiltshire") ~ "southwestengland",
    region_name %in% c("herefordandwor", "salop", "staffordshire", "warwickshire", "westmidlands") ~ "westmidlands",
    region_name %in% c("humberside", "northyorkshire", "southyorkshire", "westyorkshire") ~ "yorkshireandthehumber",
    region_name == "greaterlondon" ~ "greaterlondon"))


#Combine Norwegian counties following the 2020 reform
nor <- remaining1 %>%
  filter(country_id == "NOR") %>%
  mutate(region_name = case_when(
    region_name %in% c("austagder", "vestagder") ~ "agder",
    region_name %in% c("hedmark", "oppland") ~ "innlandet",
    region_name %in% c("troms", "finnmark") ~ "tromsogfinnmark",
    region_name %in% c("nordtroendelag", "soertroendelag") ~ "trondelag",
    region_name %in% c("vestfold", "telemark") ~ "vestfoldogtelemark",
    region_name %in% c("hordaland", "sognogfjordane") ~ "vestland",
    region_name %in% c("akershus", "buskerud", "oestfold") ~ "viken"))



#5.2: Split World Bank regions in Iran and Pakistan ----------------------------

#Clip the provinces to the World Bank outline and fill gaps within 10 km of each province
fill_wb_gaps <- function(provinces, outline){
  parts <- terra::intersect(provinces, outline) %>%
    select(c(gadm_id, gadm_name))
  gap <- terra::erase(outline, terra::aggregate(parts))
  for(i in seq_len(nrow(parts))){
    add <- terra::intersect(terra::buffer(parts[i, ], width = 10000), gap)
    if(!nrow(add)) next
    values(add) <- values(parts[i, ])[rep(1, nrow(add)), ]
    parts <- rbind(parts, add)
    gap <- terra::erase(gap, add)
  }
  terra::aggregate(parts, by = c("gadm_id", "gadm_name"))
}


#Split Tehran into two provinces and Khorasan into three
irn_map <- irn_map %>%
  project(crs_choice) %>%
  select(c(gadm_id = GID_1, gadm_name = NAME_1)) %>%
  mutate(gadm_name = fix_ascii(gadm_name))
tehran <- fill_wb_gaps(filter(irn_map, gadm_name %in% c("tehran", "alborz")),
                       filter(wb_admin1, region_name == "tehran"))
khorasan <- fill_wb_gaps(filter(irn_map, gadm_name %in% c("northkhorasan", "southkhorasan", "razavikhorasan")),
                         filter(wb_admin1, region_name == "khorasan"))
irn <- rbind(tehran, khorasan) %>%
  mutate(country_id = "IRN",
         region_name = ifelse(gadm_name == "razavikhorasan", "khorasanerazavi", gadm_name)) %>%
  select(c(country_id, region_id = gadm_id, region_name))


#Separate Azad Jammu and Kashmir from Gilgit-Baltistan
pak_map <- pak_map %>%
  project(crs_choice) %>%
  select(c(gadm_id = adm1_pcode, gadm_name = adm1_name)) %>%
  mutate(gadm_name = fix_ascii(gadm_name)) %>%
  filter(gadm_name %in% c("gilgitbaltistan", "azadkashmir"))
pak <- fill_wb_gaps(pak_map, filter(wb_countries, country_name == "Gilgit Baltistan")) %>%
  mutate(country_id = "PAK", region_id = ifelse(gadm_name == "azadkashmir", "PAK998", "PAK999"),
         region_name = ifelse(gadm_name == "azadkashmir", "azadjammukashmir", gadm_name)) %>%
  select(c(country_id, region_id, region_name))



#5.3: Combine the national and subnational boundaries --------------------------

#Match the remaining regions to IHME and add them to the other administrative units
adjusted <- rbind(phl, ind, jammu, idn, irn, pak, gbr, nor) %>%
  left_join(ihme_subnational, by = c("country_id", "region_name" = "ihme_loc_name")) %>%
  select(c(country_id, region_id, ihme_loc_id))
wb_units <- rbind(national, admin1, admin2, adjusted)
rm(wb_admin1, wb_admin2, remaining1, remaining2, admin1, admin2, national, adjusted)


#Add Soku to Rivers and Itanagar to Arunachal Pradesh where the World Bank outlines omit them
additions <- ghsl_cities %>%
  filter(city_id %in% c(7291, 12900)) %>%
  mutate(ihme_loc_id = ifelse(city_id == 7291, 25350, 4842)) %>%
  terra::aggregate(by = c("city_id", "country_id", "ihme_loc_id")) %>%
  mutate(region_id = NA_character_) %>%
  select(c(country_id, region_id, ihme_loc_id))
wb_units <- rbind(wb_units, additions)


#Keep the World Bank region codes belonging to each IHME location
region_ids <- wb_units %>%
  as.data.frame() %>%
  group_by(country_id, ihme_loc_id) %>%
  summarise(region_id = na_if(paste(sort(unique(region_id[!is.na(region_id) & region_id != ""])),
                                    collapse = "_"), ""), .groups = "drop")


#Dissolve internal boundaries within each IHME location
wb_units <- wb_units %>%
  terra::makeValid() %>%
  terra::aggregate(by = c("country_id", "ihme_loc_id")) %>%
  select(c(country_id, ihme_loc_id))
values(wb_units) <- as.data.frame(wb_units) %>%
  left_join(region_ids, by = c("country_id", "ihme_loc_id")) %>%
  select(c(country_id, region_id, ihme_loc_id))


#Remove Alborz from the original Tehran outline in the local UTM projection
tehran <- wb_units %>%
  filter(ihme_loc_id == 44892) %>%
  project("EPSG:32639") %>%
  terra::makeValid()
alborz <- wb_units %>%
  filter(ihme_loc_id == 44864) %>%
  project("EPSG:32639") %>%
  terra::makeValid()
tehran <- terra::erase(tehran, alborz) %>%
  terra::makeValid() %>%
  project(crs_choice) %>%
  terra::makeValid()
wb_units <- rbind(wb_units[wb_units$ihme_loc_id != 44892, ], tehran)


#Check that each subnational location is represented once
stopifnot(!anyDuplicated(wb_units$ihme_loc_id), all(ihme_subnational$ihme_loc_id %in% wb_units$ihme_loc_id))


#Check the Tehran boundary after reprojecting it to longitude and latitude
if(!terra::is.valid(tehran)) stop("Check the Tehran boundary (IHME 44892) after removing Alborz.")




################################################################################
#SECTION 6: DELINEATE NON-CITY AREAS AND CITY FRAGMENTS
################################################################################

#6.1: Obtain non-city areas and national boundaries -----------------------------

#Subtract all city footprints before restricting the sample to countries covered by all three sources
non_cities <- lapply(sort(unique(ghsl_cities$boundary_year)), function(yr){
  urban <- ghsl_cities %>%
    filter(boundary_year == yr) %>%
    terra::aggregate()
  non_city <- terra::erase(wb_units, urban)
  non_city$boundary_year <- yr
  non_city
}) %>%
  do.call(rbind, args = .)


#Keep countries covered by the World Bank, GHSL and IHME
country_ids <- Reduce(base::intersect, list(wb_units$country_id, ghsl_cities$country_id,
                                            ihme_countries$country_id))
wb_units <- wb_units %>% filter(country_id %in% country_ids)
ghsl_cities <- ghsl_cities %>% filter(country_id %in% country_ids)
non_cities <- non_cities %>% filter(country_id %in% country_ids)


#Check that each city has one outline per boundary year
city_panel <- as.data.frame(ghsl_cities)
stopifnot(!anyDuplicated(city_panel[c("city_id", "boundary_year")]),
          all(table(city_panel$city_id) == length(boundary_years)))


#Combine the IHME polygons belonging to each country
wb_countries <- wb_units %>%
  select(country_id) %>%
  terra::aggregate(by = "country_id") %>%
  left_join(ihme_countries, by = "country_id") %>%
  select(c(country_id, ihme_loc_id)) %>%
  terra::makeValid()
stopifnot(!anyNA(wb_countries$ihme_loc_id), !anyDuplicated(wb_countries$ihme_loc_id))



#6.2: Assign city areas extending beyond national boundaries -------------------

#Use an equal-area projection to compare the two sets of outlines
project_boundaries <- function(x){
  x %>%
    sf::st_as_sf() %>%
    sf::st_transform(6933) %>%
    sf::st_make_valid()
}
fragment_units <- wb_units[, c("country_id", "ihme_loc_id")]
cities_sf <- project_boundaries(ghsl_cities)
units_sf <- project_boundaries(fragment_units)


#Combine all boundary years to identify the full extent of cities within each country
country_outlines <- function(x){
  x %>%
    select(country_id) %>%
    group_by(country_id) %>%
    summarise() %>%
    sf::st_make_valid()
}
urban <- country_outlines(cities_sf)
national <- country_outlines(units_sf)


#Match each uncovered polygon to the nearest IHME location in the same country
nearest_unit <- function(x, country){
  units <- units_sf[units_sf$country_id == country, ]
  points <- suppressWarnings(sf::st_point_on_surface(x))
  x$ihme_loc_id <- units$ihme_loc_id[sf::st_nearest_feature(points, units)]
  x
}
additions <- lapply(urban$country_id, function(country){
  gap <- sf::st_difference(sf::st_geometry(urban[urban$country_id == country, ]),
                           sf::st_geometry(national[national$country_id == country, ])) %>%
    sf::st_make_valid()
  if(!inherits(gap, c("sfc_POLYGON", "sfc_MULTIPOLYGON"))){
    gap <- sf::st_collection_extract(gap, "POLYGON", warn = FALSE)
  }
  if(!length(gap) || all(sf::st_is_empty(gap))) return(NULL)


  #Match each part of the gap separately
  sf::st_sf(country_id = country, geometry = gap) %>%
    sf::st_cast("POLYGON", warn = FALSE) %>%
    nearest_unit(country)
})


#Extend the IHME outlines for the city intersection only
additions <- purrr::compact(additions)
if(length(additions)){
  extra <- do.call(rbind, additions) %>%
    sf::st_transform(crs_choice) %>%
    terra::vect()
  fragment_units <- rbind(fragment_units, extra) %>%
    terra::aggregate(by = c("country_id", "ihme_loc_id")) %>%
    terra::makeValid()
}



#6.3: Split cities across IHME locations ---------------------------------------

#Keep only the fragments in the country assigned to each city by GHSL
names(fragment_units)[names(fragment_units) == "country_id"] <- "unit_country_id"
city_frag <- terra::intersect(ghsl_cities, fragment_units)
city_frag <- city_frag[city_frag$country_id == city_frag$unit_country_id, ]
city_frag <- city_frag[, c(names(ghsl_cities), "ihme_loc_id")]


#Assign any city without an intersection to the nearest location in its country
missing_ids <- setdiff(ghsl_cities$mtuc_id, city_frag$mtuc_id)
if(length(missing_ids)){
  missing_cities <- cities_sf[cities_sf$mtuc_id %in% missing_ids, ]
  extra <- lapply(unique(missing_cities$country_id), function(country){
    nearest_unit(missing_cities[missing_cities$country_id == country, ], country)
  }) %>%
    do.call(rbind, args = .) %>%
    sf::st_transform(crs_choice) %>%
    terra::vect()
  city_frag <- rbind(city_frag, extra)
}


#Round the intersection coordinates to six decimal places and repair the polygons in the same plane
city_frag <- sf::st_as_sf(city_frag)
sf::st_geometry(city_frag) <- city_frag %>%
  sf::st_geometry() %>%
  sf::st_set_precision(1e6) %>%
  sf::st_as_binary() %>%
  sf::st_as_sfc() %>%
  sf::st_make_valid() %>%
  sf::st_set_crs(crs_choice)
city_frag <- terra::vect(city_frag)


#Identify each fragment by city, IHME location and boundary year
city_frag$fragment_id <- paste(city_frag$city_id, city_frag$ihme_loc_id, city_frag$boundary_year, sep = "_")
city_frag <- city_frag[, c("fragment_id", names(ghsl_cities), "ihme_loc_id")]
stopifnot(all(ghsl_cities$mtuc_id %in% city_frag$mtuc_id), !anyNA(city_frag$ihme_loc_id),
          !anyDuplicated(city_frag$fragment_id))




################################################################################
#SECTION 7: SAVE AND CLOSE
################################################################################

#Write the complete GeoPackage locally before moving it to Sync
save_map <- function(x, filename){
  output <- file.path(path$geo, paste0(filename, ".gpkg"))
  local_file <- tempfile(fileext = ".gpkg")
  terra::writeVector(x, local_file)
  if(any(file.exists(paste0(output, c("-journal", "-wal", "-shm"))))) stop("Close and check ", output)
  fs::file_move(local_file, output)
}


#Save the IHME and country boundaries
save_map(wb_units, "ihme_spatial_units")
save_map(wb_countries, "countries")


#Save city, city fragment and non-city boundaries and the corresponding years
save_map(ghsl_cities, "cities")
save_map(city_frag, "city_frag")
save_map(non_cities, "noncity")
write_csv(ghsl_boundary_years, file.path(path$geo, "boundary_years.csv"))


#Clear the workspace and display completion message
clean_workspace()
cat(green("\nCleaning geographical data complete."))
