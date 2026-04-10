library(sf)
sf::sf_use_s2(FALSE)
library(segregation)
library(dplyr)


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

race <- readRDS("./data/top_485_cities/top_485_race_raster.RDS")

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
      within = "city",
      weight = "estimate_aw",
      wide = TRUE
    )
    
    # add total population in too
    tmp_pop <- tmp[!duplicated(tmp$cellID),] |> 
      dplyr::group_by(city) |> 
      dplyr::summarise(
        total_pop = sum(total_pop)
      )
    among_city_seg[[year]]$total_pop <- tmp_pop$total_pop

    tmp_city <- split(
      tmp,
      factor(tmp$city)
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
city_center$city <- paste0(
  "city_",
  stringr::str_pad(
    1:nrow(city_center),
    3,
    pad = "0"
  )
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




# add on state as well so we can reduce sampling
#  of states with high frequencies
cities <- sf::read_sf(
  "./data/top_485_cities/top_485_cities.gpkg"
)

city_center$state <- strsplit(
  cities$NAME20,
  ", "
) |> 
  sapply(
    "[[",
    2
  )


write.csv(
  city_center,
  "./data/top_485_cities/city_level_segregation.csv",
  row.names = FALSE
)
