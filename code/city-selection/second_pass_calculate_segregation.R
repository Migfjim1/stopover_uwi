library(sf)
sf::sf_use_s2(FALSE)
library(segregation)
library(dplyr)

# This script is almost identical to the first pass
#  segregation calculation, but some of the objects
#  that get sourced are different.

# going from long/lat to utm crs
longlat_to_utm <- function(longlat) {
  if("sf" %in% class(longlat)){
    longlat <- c(
      mean(sf::st_bbox(longlat)[c("xmin", "xmax")]),
      mean(sf::st_bbox(longlat)[c("ymin", "ymax")])
    )
  }
  utm <- (floor((longlat[1] + 180) / 6) %%60) + 1
  if(longlat[2] > 0) {
    utm <- utm + 32600
  } else{
    utm <- utm + 32700
  }
  return(as.numeric(utm))
}


# map of Census tracts ####

race <- readRDS("./data/second_pass_seg_processing/10_cities_race_raster.RDS")

among_city_seg <- within_city_seg <- vector(
  "list",
  length = length(race)
)


# calculate within city segregation
for(year in 1:length(race)){
  #for(city in 1:length(race[[year]])){
  tmp <- dplyr::bind_rows(race[[year]])
  tmp <- sf::st_drop_geometry(tmp)
  tmp$city <- sapply(
    strsplit(
      tmp$cellID,
      "-"
    ),
    "[[",
    1
  )
  city_names <- dplyr::distinct(
    tmp[,c("city_name", "city")]
  )
  tmp$total_pop <- as.numeric(tmp$total_pop)
  tmp$estimate_aw <- as.numeric(tmp$estimate_aw)
  to_go <- which(tmp$total_pop == 0)
  if(length(to_go)>0){
    tmp <- tmp[-to_go,]
  }
  
  among_city_seg[[year]] <- mutual_within(
    tmp,
    "variable",
    "cellID",
    within = "city_name",
    weight = "estimate_aw",
    wide = TRUE
  )
  
  # add total population in too
  tmp_pop <- tmp[!duplicated(tmp$cellID),] |> 
    dplyr::group_by(city_name) |> 
    dplyr::summarise(
      total_pop = sum(total_pop)
    )
  among_city_seg[[year]]$total_pop <- tmp_pop$total_pop
  
  tmp_city <- split(
    tmp,
    factor(tmp$city_name)
  )
  within_city_seg[[year]] <- dplyr::bind_rows(
    lapply(
      tmp_city,
      function(x){
        mutual_local(
          x,
          "variable",
          "cellID",
          weight = "estimate_aw",
          wide = TRUE
        )
      }
    )
  )
  
}

# add the seg stuff onto the race files
seg_maps <- race
for(year in 1:length(seg_maps)){
  for(city in 1:length(race[[year]])){
    tmp <- seg_maps[[year]][[city]]
    tmp <- tmp[!duplicated(tmp$cellID),]
    tmp <- tmp[,-which(colnames(tmp) %in% 
                       "estimate_aw",
                      "total_pop")]
    tmp <- dplyr::inner_join(
      tmp,
      within_city_seg[[year]],
      by = "cellID"
    )
    seg_maps[[year]][[city]] <- tmp
  }
}

saveRDS(
  seg_maps,
  "./data/second_pass_seg_processing/segregation_maps.RDS"
)
# get the average coords of each city

city_center <- lapply(
  race[[1]],
  function(x){
    x <- sf::st_transform(
      x,
      crs = 4326
    )
    x <- sf::st_centroid(
      sf::st_union(x)
    )
    data.frame(x)
  }
)


city_center <- dplyr::bind_rows(city_center)

city_center <- sf::st_coordinates(city_center$geometry)

city_center <- as.data.frame(city_center)
colnames(city_center) <- c("x","y")
# add on segregation
city_center$seg <- among_city_seg[[2]]$H
city_center$seg_diff <- among_city_seg[[2]]$H - 
  among_city_seg[[1]]$H
city_center$city <- sapply(
  race[[2]],
  function(x){
    unique(x$city_name)
  }
)


# assign migratory flyway to each city
city_center_spatial <- sf::st_as_sf(
  city_center,
  coords = c("x", "y"),
  crs = 4326
)
flyways <- sf::read_sf(
  "./data/flyway_boundaries/Waterfowl_Flyways.shp"
)
flyways <- sf::st_transform(
  flyways,
  crs = sf::st_crs(
    city_center_spatial
  )
)

city_center$total_pop <- log(
  among_city_seg[[2]]$total_pop
)

city_center_spatial <- sf::st_join(
  city_center_spatial,
  flyways
)

city_center$flyway <- factor(city_center_spatial$NAME)




write.csv(
  city_center,
  "./data/second_pass_seg_processing/city_level_segregation.csv",
  row.names = FALSE
)

# rasterize the segregation maps too
city_map <- read.csv(
  "./data/seg_mods_data/covariates/nexrad_to_city_map.csv"
)


# read in the tif files
nrd_files <- list.files(
  "./data/seg_mods_data/mj_output/",
  pattern = "_spring\\.tif",
  full.names = TRUE,
  recursive = TRUE
)

nrd <- lapply(
  nrd_files,
  terra::rast
)
# name them
names(nrd) <- sapply(
  strsplit(
    nrd_files,
    "/"  
  ),
  "[[",
  5
)

for(i in 1:nrow(city_map)){
  one_raster <- nrd[[i]]
  raster_name <- names(nrd)[i]
  city_name <- city_map$city_name[
    city_map$raster == raster_name
  ]
  seg_map_2009 <- seg_maps[[1]][[
    which(city_center$city == city_name)
  ]]
  seg_map_2009$total_pop <- as.numeric(
    seg_map_2009$total_pop
  )
  seg_map_2023 <- seg_maps[[2]][[
    which(city_center$city == city_name)
  ]]
  seg_map_2023$total_pop <- as.numeric(
    seg_map_2023$total_pop
  )
  total_pop_2009 <- terra::rasterize(
    terra::vect(
      seg_map_2009
    ),
    one_raster,
    field = "total_pop"
  )
  seg_map_2009 <- terra::rasterize(
    terra::vect(
      seg_map_2009
    ),
    one_raster,
    field = "ls"
  )
  total_pop_2023 <- terra::rasterize(
    terra::vect(
      seg_map_2023
    ),
    one_raster,
    field = "total_pop"
  )
  seg_map_2023 <- terra::rasterize(
    terra::vect(
      seg_map_2023
    ),
    one_raster,
    field = "ls"
  )
  terra::writeRaster(
    total_pop_2009,
    paste0(
      "./data/seg_mods_data/covariates/total_population/2009/",
      raster_name, ".tif"
    ),
    overwrite = TRUE
  )
  terra::writeRaster(
    total_pop_2023,
    paste0(
      "./data/seg_mods_data/covariates/total_population/2023/",
      raster_name, ".tif"
    ),
    overwrite = TRUE
  )
  terra::writeRaster(
    seg_map_2009,
    paste0(
      "./data/seg_mods_data/covariates/segregation/2009/",
      raster_name, ".tif"
    ),
    overwrite = TRUE
  )
  terra::writeRaster(
    seg_map_2023,
    paste0(
      "./data/seg_mods_data/covariates/segregation/2023/",
      raster_name, ".tif"
    ),
    overwrite = TRUE
  )
  
}

