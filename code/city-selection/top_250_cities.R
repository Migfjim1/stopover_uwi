# filter down to the largest 250 cities
#  in the tiger shapefiles

library(sf)
library(purrr)
library(dplyr)
library(tidycensus)
sf_use_s2(FALSE)

# cache some stuff for the future

# this script assumes you have already
#  downloaded the tiger shape files
#  and have them on your local
#  computer. Modify this
#  filepath to where this
#  file exists.

tiger_path <- "D:/GIS/tiger_urban_areas/tl_2024_us_uac20.shp"

if(!file.exists(tiger_path)){
  stop("tiger_path file does not exist, update your file path and try again.")
}

# read in data
all_cities <- read.csv(
  "./data/tiger_cov_all_possible_cities.csv"
)

# step 1, only get cities that are fully
#  covered by radar


# and read in the tiger shape files

cities_sf <- sf::read_sf(
  tiger_path
)

cities_sf <- dplyr::inner_join(
  cities_sf,
  all_cities[,c("GEOIDFQ20", "prop_covered")],
  by = "GEOIDFQ20"
)

# subset down to just the cities that are >0.80 covered

cities_sf <- cities_sf |> 
  dplyr::filter(prop_covered >= 0.8)


# and get the population of these

# get state names
all_cities <- all_cities |>
  mutate(
    state = stringr::str_extract(NAME20, "[A-Z]{2}$")
  )

my_states <- unique(all_cities$state)

# reduce down to the 50

states_50 <- c(
  "AL","AK","AZ","AR","CA","CO","CT","DE","FL","GA",
  "HI","ID","IL","IN","IA","KS","KY","LA","ME","MD",
  "MA","MI","MN","MS","MO","MT","NE","NV","NH","NJ",
  "NM","NY","NC","ND","OH","OK","OR","PA","RI","SC",
  "SD","TN","TX","UT","VT","VA","WA","WV","WI","WY"
)

my_states <- intersect(my_states, states_50)

# getting all the tracts across states,
#  will take a while.
tract_pop <- purrr::map_dfr(
  my_states,
  ~ tidycensus::get_decennial(
    geography = "tract",
    variables = "P1_001N",
    year = 2020,
    sumfile = "pl",
    state = .x,
    geometry = TRUE
  )
)

# get area of cities
cities_sf <- cities_sf |>
  mutate(
    urban_area = as.numeric(st_area(geometry))
  )

tract_pop <- tract_pop |> 
  mutate(
    tract_area = as.numeric(sf::st_area(geometry))
  )

# add geoID20 to the tracts
city_tracts <- sf::st_intersection(
  tract_pop |>
    select(tract_geoid = GEOID, value, tract_area),
  cities_sf |>
    select(ua_geoid = GEOID20)
)

# and then do some areal interpolation
city_tracts <- city_tracts |>
  mutate(
    intersect_area = as.numeric(st_area(geometry)),
    prop = intersect_area / tract_area,
    pop_weighted = value * prop
  )

# and then aggregate / summarise
city_pop <- city_tracts |>
  st_drop_geometry() |>
  group_by(ua_geoid) |>
  summarize(
    population = sum(pop_weighted, na.rm = TRUE),
    .groups = "drop"
  )

cities_sf <- inner_join(
  cities_sf,
  city_pop,
  by = c("GEOID20" = "ua_geoid")
)

cities_sf$pop_dens <- cities_sf$population / (cities_sf$ALAND20/1e6)
cities_sf <- cities_sf[order(cities_sf$pop_dens, decreasing = TRUE),]

top_250 <- head(cities_sf, 250)

# add name of state
top_250 <- top_250 |>
  mutate(
    state = stringr::str_extract(NAME20, "[A-Z]{2}$")
  )

sf::write_sf(
  top_250,
  "./data/top_250_cities/top_250_cities.shp"
)



