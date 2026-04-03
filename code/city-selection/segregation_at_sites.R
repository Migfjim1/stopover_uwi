# calculate segregation at each site.
library(sf)
sf::sf_use_s2(FALSE)
library(dplyr)
library(stringr)

# load some functions
sapply(
  list.files(
    "./R/functions",
    full.names = TRUE
  ),
  source
)

# read in the census tracts
tr <- readRDS(
  "./data/census_data/tracts.RDS"
)

# read in the local data

within_covs_loc <- list.files(
  "./data/segregation_metrics/",
  pattern = "local",
  full.names = TRUE
)

within_covs <- lapply(
  within_covs_loc,
  read.csv
)

type <- c("education", "income", "race")
for(i in 1:length(within_covs)){
  within_covs[[i]]$GEOID <- as.character(within_covs[[i]]$GEOID)
  within_covs[[i]]$GEOID <- stringr::str_pad(
    within_covs[[i]]$GEOID,
    11,
    side = "left",
    pad = "0"
  )
  colnames(within_covs[[i]])[2] <- type[i]
  within_covs[[i]] <- within_covs[[i]][,-3]
  tr <- dplyr::inner_join(
    tr,
    within_covs[[i]],
    by = c("GEOID", "City")
  )
}

# read in site coordinates
coords <- read.csv("./data/all_coordinates.csv")

# make into spatial object
coords <- sf::st_as_sf(
  coords,
  coords = c("Long", "Lat"),
  crs =  4326
)

# split by utm, after figuring out what the utms are
coords <- split(
  coords,
  factor(
    longlat_to_utm(
      coords
    )
  )
)

# convert to utm, buffer out 1km, then back to wgs84
for(i in 1:length(coords)){
  coords[[i]] <- sf::st_transform(
    coords[[i]],
    crs = as.numeric(
      names(
        coords
      )
    )[i]
  )
  coords[[i]] <- sf::st_buffer(
    coords[[i]],
    1000
  )
  coords[[i]] <- sf::st_transform(
    coords[[i]],
    crs = 4326
  )
}

# make one big data set
coords <- dplyr::bind_rows(coords)
coords <- cbind(
  coords,
  data.frame(
    education = rep(NA, nrow(coords)),
    income = rep(NA, nrow(coords)),
    race = rep(NA, nrow(coords))
  )
)

# do spatial interpolation to get the segregation score at 
#  each site.


for(i in 1:nrow(coords)){
  my_coords <- coords[i,]

  tmp1 <- sf::st_intersects(
    tr,
    my_coords,
    sparse = FALSE
  )
  total_area <- sf::st_area(
    tr[which(tmp1[,1]),]
  )
  suppressWarnings(
    tmp2 <- sf::st_intersection(
      tr,
      my_coords
    )
  )
  
  ins_area <- sf::st_area(
    tmp2
  )
  if(length(ins_area) == 0){
    stop("ins_area = NA")
  }
  if(length(total_area) == 0){
    stop("total_area = NA")
  }
  census_weight <- ins_area / total_area
  
  coords$education[i] <- as.numeric(sum(
    tmp2$education * census_weight,
    na.rm = TRUE
  ))
  coords$income[i] <- as.numeric(sum(
    tmp2$income * census_weight,
    na.rm = TRUE
  ))
  coords$race[i] <- as.numeric(sum(
    tmp2$race * census_weight,
    na.rm = TRUE
  ))
}

coords <- data.frame(coords)

coords <- coords[,-which(colnames(coords) == "geometry"),]

imperv <- read.csv(
  "./data/site_covariates.csv"
)

coords <- dplyr::inner_join(
  coords,
  imperv,
  by = c("City", "Site")
)

write.csv(
  coords,
  "./data/segregation_covariates.csv",
  row.names = FALSE
)


