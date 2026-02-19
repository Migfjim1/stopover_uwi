# pull census data at the tract level

###############
#### Notes ####
###############

# 1. This code could have been abstracted out A LOT to reduce
#      it's length. But since this was a 'one and done' analysis
#      I've kept it as is. 

# 2. There is some GIS data that is hardcoded in here, as I am
#      not storing GIS data in the repo. That being said,
#      the county data is easy to find.


library(dplyr)
library(tidycensus)
library(sf)
sf::sf_use_s2(FALSE)

open_urls <- FALSE

# Note: you need to get an api from the census website 

# input api key
# tidycensus::census_api_key(
#   key = "{PLACE YOUR API KEY HERE}",
#   overwrite = TRUE,
#   install = TRUE
# )

# The first that needs to be done is pulling in all US counties.
#  This is because we have to determine which counties to query in
#  the census data. 

if(open_urls){
  browseURL(
    "https://www.census.gov/geographies/mapping-files/time-series/geo/carto-boundary-file.html"
  )
}


# make a list that stores the correct tables
#  to query for each dataset.

# load in a table of variables

all_years <- c(
  2015, 2019, 2023
)

if(
  file.exists("./data/census_data/var_tables.RDS")
){
  my_vars <- readRDS(
    "./data/census_data/var_tables.RDS"
  )
} else {
  my_vars <- vector(
    "list",
    length = length(all_years)
  )
  names(my_vars) <- paste0(
    "year_", all_years
  )

  for(i in 1:length(all_years)){
    my_vars[[i]] <- tidycensus::load_variables(
        all_years[i],
        "acs5"
      )

  }
  
  saveRDS(
    my_vars,
    "./data/census_data/var_tables.RDS"
  )

}

# start figuring out the tables we need
# this has leading zeroes, so we need to figure
#  out the exact "name" for each table
#  we need tables P1 and P5.


my_vars$year_2015[
  my_vars$year_2015$name == "B03002_001",
]




# start looking for elements to add to this


race <- list(
  year = all_years,
  census = "acs",
  vars = c(
    "Total" = "B03002_001",
    "White" = "B03002_003",
    "Black" = "B03002_004",
    "Asian" = "B03002_006",
    "Latino" = "B03002_012"
  )
)

# get race data


# read in the county data
counties <- sf::read_sf(
  "D:/GIS/counties/cb_2020_us_county_500k"
)
# read in spatial data, and reproject to counties crs
cities <- sf::read_sf(
  "./data/top_250_cities/top_250_cities.shp"
)
  

cities <- sf::st_transform(
  cities,
  sf::st_crs(counties)
)


# get just the counties that intersect these coordinates
my_counties_idx <- unique(
  sort(
    unlist(
      sf::st_intersects(
        cities,
        counties,
      )
    )
  )
)
# subset down to just the counties we need
counties <- counties[my_counties_idx,]

counties <- data.frame(
  counties[,c("STATEFP", "COUNTYFP", "NAME", "STUSPS")]
)[,1:4]


counties <- split(
  counties,
  factor(counties$STUSPS)
)

my_results <- vector(
  "list",
  length = length(all_years)
)

for(year in 1:length(all_years)){
  my_results[[year]] <- vector(
    "list",
    length = length(counties)
  )
for(i in 1:length(counties)){
  # split counties by state
  longshot <- TRUE
  mc <- 1
  while(longshot){
    # CT does not do counties for 2023 acs, 
    #  just regions
    is_ct_2023 <- year == 3 &&
      names(counties)[i] == "CT"
    if(is_ct_2023){
      my_counties <- NULL
    } else {
      my_counties <- counties[[i]]$COUNTYFP
    }

    tmp <- try(
      get_acs(
        geography = "tract",
        variables = race$vars[-1],
        year = race$year[year],
        summary_var = race$vars[1],
        state = unique(counties[[i]]$STATEFP),
        county = my_counties,
        geometry = TRUE,
        show_call = TRUE
      ),
      silent = TRUE
    )
    if(any(class(tmp) == "sf")){
      longshot <- FALSE
    } else {
      mc <- mc+1
    }
    if(mc>10){
      stop("badness.")
    }
  }
  my_results[[year]][[i]] <- tmp
}}

for(year in 1:length(all_years)){
saveRDS(
  my_results[[year]],
  paste0(
    "./data/census_data/race/race_",
    race$year[year],
    ".RDS"
  )
)
}

