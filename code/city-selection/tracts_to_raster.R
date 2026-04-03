library(dplyr)
library(tidycensus)
library(sf)
library(terra)
library(stringr)
sf::sf_use_s2(FALSE)


# read in the raster file
chicago <- terra::rast(
  "./data/stopover_chi_2015_fa.tif"
)
# make it a spatial polygon instead
chicago_poly <- terra::as.polygons(chicago)
chicago_poly <- sf::st_as_sf(chicago_poly)

# add an ID to each poly
chicago_poly$ID <- paste0(
  "Chicago_", stringr::str_pad(
    1:nrow(chicago_poly),
    width = nchar(nrow(chicago_poly)),
    pad = "0"
  ) 
)
# read in the race data
race_files <- lapply(
  list.files(
    "./data/census_data/race/",
    full.names = TRUE
  ),
  readRDS
)

# for now, figure out which one is Illinois
for(i in 1:length(race_files[[1]])){
  if(any(grepl("Illinois", race_files[[1]][[i]]$NAME))){
    if(any(grepl("Cook County", race_files[[1]][[i]]$NAME))){
      stop("found")
    }
  }
}

# get just the Chicago data
chicago <- list(
  yr_2015 = dplyr::bind_rows(race_files[[1]]),
  yr_2019 = dplyr::bind_rows(race_files[[2]]),
  yr_2023 = dplyr::bind_rows(race_files[[3]])
)
# get just the ones that intersect with Chicago

# reproject the Census data
chicago <- lapply(
  chicago,
  function(x){
    sf::st_transform(
      x,
      crs = sf::st_crs(chicago_poly)
    )
  }
)
for(i in 1:length(chicago)){
  chicago_poly$cell_area <- sf::st_area(chicago_poly)
  # we want to see which 'raster' cells intersect
  #  with the Chicago data. Basically this is a way
  #  to create new geometries that link the census
  #  data to the cell ID we generated above.
  the_intersection <- sf::st_intersection(
    chicago_poly,
    chicago[[i]]
  )
  # the area of the intersections
  the_intersection$area <- sf::st_area(the_intersection)
  # get the proportion of each area then
  the_intersection$prop <- the_intersection$area / 
    the_intersection$cell_area
  
  # and then summarise it
  ppl_by_cell <- the_intersection |> 
    dplyr::group_by(ID, variable) |> 
    dplyr::summarise(
      estimate_aw = sum(
        estimate * prop, na.rm = TRUE
      ),
      total_pop = sum(
        summary_est * prop, na.rm = TRUE
      ),
      .groups = "drop_last"
    )
}