library(dplyr)
library(tidycensus)
library(sf)
library(terra)
library(stringr)
sf::sf_use_s2(FALSE)


# read in the top 250 cities
cities <- sf::read_sf(
  "./data/top_250_cities/top_250_cities.shp"
)
# read in the nexrad data
nrd <- terra::rast(
  "./data/top_250_cities/tigbound_nexrad_grid.tif"
)

cities <- sf::st_transform(
  cities,
  crs = sf::st_crs(nrd)
)

cities$cityID <- paste0(
  "city_",
  stringr::str_pad(
    1:nrow(cities),
    3,
    pad = "0"
  )
)

city_poly <- vector(
  "list",
  length = nrow(cities)
)
pb <- txtProgressBar(max = length(city_poly))
for(i in 1:nrow(cities)){
  setTxtProgressBar(pb, i)
  tmp <- terra::vect(cities[i,])
  # crop to bounding box first (fast)
  nrd_crop <- terra::crop(nrd, tmp)
  # mask keeps only cells inside polygon
  nrd_masked <- terra::mask(nrd_crop, tmp)
  # convert to a spatial polygon
  nrd_poly <- terra::as.polygons(
    nrd_masked,
    aggregate = FALSE
  )
  nrd_poly <- sf::st_as_sf(nrd_poly)

  nrd_poly$cellID <- paste0(
    tmp$cityID,
    "-",
    stringr::str_pad(
      1:nrow(nrd_poly),
      nchar(nrow(nrd_poly)),
      pad = "0"
    )
  )
 city_poly[[i]] <- nrd_poly
}
# loop through and 

# read in the race data
race_files <- lapply(
  list.files(
    "./data/census_data/race/",
    full.names = TRUE
  ),
  readRDS
)

# bind all the different states data together
race_files <- list(
  yr_2015 = dplyr::bind_rows(race_files[[1]]),
  yr_2019 = dplyr::bind_rows(race_files[[2]]),
  yr_2023 = dplyr::bind_rows(race_files[[3]])
)
# get just the ones that intersect with Chicago

# reproject the Census data
race_files <- lapply(
  race_files,
  function(x){
    sf::st_transform(
      x,
      crs = sf::st_crs(city_poly[[1]])
    )
  }
)
# get cell area of the census data
for(j in 1:length(race_files)){
  race_files[[j]]$cell_area <- sf::st_area(race_files[[j]])
}

results <- race_files
for(i in 1:length(results)){
  results[[i]] <- vector(
    "list",
    length = length(city_poly)
  )
}

# loop through each city
for(i in 1:length(city_poly)){
  one_city <- city_poly[[i]]
  cat("city", i, "\n")
  # and through each year.
  for(j in 1:length(race_files)){

    if(!is.null(results[[j]][[i]])){
      next
    }
# we want to see which 'raster' cells intersect
#  with the Chicago data. Basically this is a way
#  to create new geometries that link the census
#  data to the cell ID we generated above.
the_intersection <- sf::st_intersection(
  race_files[[j]],
  one_city
)
# the area of the intersections
the_intersection$area <- sf::st_area(the_intersection)
# get the proportion of each area then
the_intersection$prop <- the_intersection$area / 
  the_intersection$cell_area

# and then summarise it
ppl_by_cell <- the_intersection |> 
  dplyr::group_by(cellID, variable) |> 
  dplyr::summarise(
    estimate_aw = sum(
      estimate * prop, na.rm = TRUE
    ),
    total_pop = sum(
      summary_est * prop, na.rm = TRUE
    ),
    .groups = "drop_last"
  )
  results[[j]][[i]] <- ppl_by_cell

  }
}

saveRDS(
  results,
  "./data/top_250_cities/top_250_race_raster.RDS"
)
