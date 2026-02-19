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

race <- readRDS("./data/census_data/race/race_2020.RDS")


race <- lapply(
  race,
  function(x){
    sf::st_transform(
      x,
      crs = 4326
    )
  }
)

coords <- read.csv(
  "./data/all_coordinates.csv"
)

coords <- sf::st_as_sf(
  coords,
  coords = c("Long", "Lat"),
  crs = 4326
)


city_result <- vector("list", length = length(race))


# # add the city to each Census tract
unq_city <- unique(coords$City)
city_dict <- vector(
  "list",
  length = length(race)
)

# map each element of the list to a given city
for(i in 1:length(race)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    
    tmp <- suppressMessages(
      sf::st_intersection(
        race[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# The national capital is three places combined, so we may
#  as well combine them and remap.
has_naca <- which(
  sapply(city_dict, function(x) any(x == "naca"))
)
naca_stuff <- bind_rows(race[c(has_naca)])
race <- race[-has_naca]
race <- append(
  race,
  list(naca_stuff)
)



# remap
city_dict <- vector(
  "list",
  length = length(race)
)

# map each element of the list to a given city
for(i in 1:length(race)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    tmp <-suppressMessages(
      sf::st_intersection(
        race[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# also there was one element in the list with no overlapping
#  sites, remove it

city_data <- vector(
  "list",
  length = length(unq_city)
)
names(city_data) <- unq_city
for(i in 1:length(race)){
  
  # get utms
  my_utms <- longlat_to_utm(
    c(
      mean(st_bbox(race[[i]])[c("xmin","xmax")]),
      mean(st_bbox(race[[i]])[c("ymin","ymax")])
    )
  )
  
  tmp <- coords[
    coords$City %in% city_dict[[i]] ,
  ]
  tmp <- sf::st_transform(
    tmp,
    crs = my_utms
  )
  tmp <- split(
    tmp,
    factor(tmp$City)
  )
  for(j in 1:length(tmp)){
    
    my_bbox <- st_bbox(
      tmp[[j]]
    ) + c(-500, -500, 500, 500) 
    
    area_cropped <- sf::st_crop(
      sf::st_transform(
        race[[i]],
        crs = my_utms
      ),
      my_bbox
    )
    area_cropped$City <- names(tmp)[j]
    my_city <- which(
      names(city_data) == names(tmp)[j]
    )
    city_data[names(tmp)[j]] <- list(
      sf::st_transform(
        area_cropped,
        4326
      )
    )
  }
}
for(i in 1:length(city_data)){
  city_data[[i]] <- dplyr::distinct(
    city_data[[i]]["GEOID"]
  )
  city_data[[i]]$City <- names(city_data)[i]
}

city_data <- dplyr::bind_rows(city_data)
saveRDS(
  city_data,
  "./data/census_data/tracts.RDS"
)

# race ####

race <- readRDS("./data/census_data/race/race_2020.RDS")

race <- lapply(
  race,
  function(x){
    sf::st_transform(
      x,
      crs = 4326
    )
  }
)

coords <- read.csv(
  "./data/all_coordinates.csv"
)

coords <- sf::st_as_sf(
  coords,
  coords = c("Long", "Lat"),
  crs = 4326
)


city_result <- vector("list", length = length(race))

gvals <- rep(NA, length(race))

# # add the city to each Census tract
unq_city <- unique(coords$City)
city_dict <- vector(
  "list",
  length = length(race)
)

# map each element of the list to a given city
for(i in 1:length(race)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    
    tmp <- suppressMessages(
      sf::st_intersection(
        race[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# The national capital is three places combined, so we may
#  as well combine them and remap.
has_naca <- which(
  sapply(city_dict, function(x) any(x == "naca"))
)
naca_stuff <- bind_rows(race[c(has_naca)])
race <- race[-has_naca]
race <- append(
  race,
  list(naca_stuff)
)



# remap
city_dict <- vector(
  "list",
  length = length(race)
)

# map each element of the list to a given city
for(i in 1:length(race)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    tmp <-suppressMessages(
      sf::st_intersection(
        race[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# also there was one element in the list with no overlapping
#  sites, remove it

city_data <- vector(
  "list",
  length = length(unq_city)
)
names(city_data) <- unq_city
for(i in 1:length(race)){
  
  # get utms
  my_utms <- longlat_to_utm(
    c(
      mean(st_bbox(race[[i]])[c("xmin","xmax")]),
      mean(st_bbox(race[[i]])[c("ymin","ymax")])
    )
  )
  
  tmp <- coords[
    coords$City %in% city_dict[[i]] ,
  ]
  tmp <- sf::st_transform(
    tmp,
    crs = my_utms
  )
  tmp <- split(
    tmp,
    factor(tmp$City)
  )
  for(j in 1:length(tmp)){
    
    my_bbox <- st_bbox(
      tmp[[j]]
    ) + c(-500, -500, 500, 500) 
    
    area_cropped <- sf::st_crop(
      sf::st_transform(
        race[[i]],
        crs = my_utms
      ),
      my_bbox
    )
    area_cropped$City <- names(tmp)[j]
    my_city <- which(
      names(city_data) == names(tmp)[j]
    )
    city_data[names(tmp)[j]] <- list(
      sf::st_transform(
        area_cropped,
        4326
      )
    )
  }
}
# combine, and then split by city
allrace <- dplyr::bind_rows(city_data)

to_go <- which(allrace$summary_est == 0)
if(length(to_go)>0){
  allrace <- allrace[-to_go,]
}


cityrace <- split(
  allrace,
  factor(allrace$City)
)


total_seg <- mutual_total(
  allrace,
  "variable",
  "GEOID",
  weight = "estimate"
)

between_seg <- mutual_total(
  allrace,
  "variable",
  "City",
  weight = "estimate"
)

within_seg <- mutual_total(
  allrace,
  "variable",
  "GEOID",
  within = "City",
  weight = "estimate"
)

# amount of segregation within cities, vs among.
#  In other words, differnces in the racial composition among
#  the cities accounts for 1 - this metric. 
within_seg$est[1] / total_seg$est[1]


within <- mutual_within(
  allrace,
  "variable",
  "GEOID",
  within = "City",
  weight = "estimate",
  wide = TRUE
)

write.csv(
  within,
  "./data/segregation_metrics/city-level-race.csv",
  row.names = FALSE
)

within_nested <- mutual_total_nested(
  allrace,
  "variable",
  c("City", "GEOID"),
  weight = "estimate"
)

write.csv(
  within_nested,
  "./data/segregation_metrics/city-tract-comparison-race.csv",
  row.names = FALSE
)


local_seg <- lapply(
  cityrace,
  function(x){
    mutual_local(
      x,
      "variable",
      "GEOID",
      weight = "estimate",
      wide = TRUE
    )
  }
)

for(i in 1:length(local_seg)){
  local_seg[[i]]$City <- names(local_seg)[i]
}
local_seg <- dplyr::bind_rows(
  local_seg
)

write.csv(
  local_seg,
  "./data/segregation_metrics/local-race.csv",
  row.names = FALSE
)

who_seg <- lapply(
  cityrace,
  function(x){
    mutual_local(
      x,
      "GEOID",
      "variable",
      weight = "estimate",
      wide = TRUE
    )
  }
)

for(i in 1:length(who_seg)){
  who_seg[[i]]$City <- names(who_seg)[i]
}
who_seg <- dplyr::bind_rows(who_seg)

write.csv(
  who_seg,
  "./data/segregation_metrics/who-race.csv",
  row.names = FALSE
)

# income ####

income <- readRDS("./data/census_data/income/income_2020.RDS")

income <- lapply(
  income,
  function(x){
    sf::st_transform(
      x,
      crs = 4326
    )
  }
)

coords <- read.csv(
  "./data/all_coordinates.csv"
)

coords <- sf::st_as_sf(
  coords,
  coords = c("Long", "Lat"),
  crs = 4326
)


city_result <- vector("list", length = length(income))


# # add the city to each Census tract
unq_city <- unique(coords$City)
city_dict <- vector(
  "list",
  length = length(income)
)

# map each element of the list to a given city
for(i in 1:length(income)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    
    tmp <- suppressMessages(
      sf::st_intersection(
        income[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# The national capital is three places combined, so we may
#  as well combine them and remap.
has_naca <- which(
  sapply(city_dict, function(x) any(x == "naca"))
)
naca_stuff <- bind_rows(income[c(has_naca)])
income <- income[-has_naca]
income <- append(
  income,
  list(naca_stuff)
)



# remap
city_dict <- vector(
  "list",
  length = length(income)
)

# map each element of the list to a given city
for(i in 1:length(income)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    tmp <-suppressMessages(
      sf::st_intersection(
        income[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# also there was one element in the list with no overlapping
#  sites, remove it

city_data <- vector(
  "list",
  length = length(unq_city)
)
names(city_data) <- unq_city
for(i in 1:length(income)){
  
  # get utms
  my_utms <- longlat_to_utm(
    c(
      mean(st_bbox(income[[i]])[c("xmin","xmax")]),
      mean(st_bbox(income[[i]])[c("ymin","ymax")])
    )
  )
  
  tmp <- coords[
    coords$City %in% city_dict[[i]] ,
  ]
  tmp <- sf::st_transform(
    tmp,
    crs = my_utms
  )
  tmp <- split(
    tmp,
    factor(tmp$City)
  )
  for(j in 1:length(tmp)){
    
    my_bbox <- st_bbox(
      tmp[[j]]
    ) + c(-500, -500, 500, 500) 
    
    area_cropped <- sf::st_crop(
      sf::st_transform(
        income[[i]],
        crs = my_utms
      ),
      my_bbox
    )
    area_cropped$City <- names(tmp)[j]
    my_city <- which(
      names(city_data) == names(tmp)[j]
    )
    city_data[names(tmp)[j]] <- list(
      sf::st_transform(
        area_cropped,
        4326
      )
    )
  }
}
# combine, and then split by city
allincome <- dplyr::bind_rows(city_data)

to_go <- which(allincome$summary_est == 0)
if(length(to_go)>0){
  allincome <- allincome[-to_go,]
}

# do the same thing with median income
# 
# med_income <- readRDS("./data/census_data/med_income/med_income_2020.RDS")
# 
# med_income <- lapply(
#   med_income,
#   function(x){
#     sf::st_transform(
#       x,
#       crs = 4326
#     )
#   }
# )
# 
# coords <- read.csv(
#   "./data/all_coordinates.csv"
# )
# 
# coords <- sf::st_as_sf(
#   coords,
#   coords = c("Long", "Lat"),
#   crs = 4326
# )
# 
# 
# city_result <- vector("list", length = length(med_income))
# 
# 
# # # add the city to each Census tract
# unq_city <- unique(coords$City)
# city_dict <- vector(
#   "list",
#   length = length(med_income)
# )
# 
# # map each element of the list to a given city
# for(i in 1:length(med_income)){
#   cat(paste("\n",i,"\n"))
#   pb <- txtProgressBar(max = length(unq_city))
#   for(j in 1:length(unq_city)){
#     setTxtProgressBar(pb, j)
#     found_cities <- unlist(city_dict)
#     if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
#       next
#     }
#     
#     tmp <- suppressMessages(
#       sf::st_intersection(
#         med_income[[i]],
#         coords[coords$City == unq_city[j],]
#       )
#     )
#     if(nrow(tmp)> 0){
#       if(length(city_dict[[i]]) > 0){
#         city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
#       } else {
#         city_dict[[i]] <- unq_city[j]
#       }
#     }
#   }
# }
# 
# # The national capital is three places combined, so we may
# #  as well combine them and remap.
# has_naca <- which(
#   sapply(city_dict, function(x) any(x == "naca"))
# )
# naca_stuff <- bind_rows(med_income[c(has_naca)])
# med_income <- med_income[-has_naca]
# med_income <- append(
#   med_income,
#   list(naca_stuff)
# )
# 
# 
# 
# # remap
# city_dict <- vector(
#   "list",
#   length = length(med_income)
# )
# 
# # map each element of the list to a given city
# for(i in 1:length(med_income)){
#   cat(paste("\n",i,"\n"))
#   pb <- txtProgressBar(max = length(unq_city))
#   for(j in 1:length(unq_city)){
#     setTxtProgressBar(pb, j)
#     found_cities <- unlist(city_dict)
#     if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
#       next
#     }
#     tmp <-suppressMessages(
#       sf::st_intersection(
#         med_income[[i]],
#         coords[coords$City == unq_city[j],]
#       )
#     )
#     if(nrow(tmp)> 0){
#       if(length(city_dict[[i]]) > 0){
#         city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
#       } else {
#         city_dict[[i]] <- unq_city[j]
#       }
#     }
#   }
# }
# 
# # also there was one element in the list with no overlapping
# #  sites, remove it
# 
# city_data <- vector(
#   "list",
#   length = length(unq_city)
# )
# names(city_data) <- unq_city
# for(i in 1:length(med_income)){
#   
#   # get utms
#   my_utms <- longlat_to_utm(
#     c(
#       mean(st_bbox(med_income[[i]])[c("xmin","xmax")]),
#       mean(st_bbox(med_income[[i]])[c("ymin","ymax")])
#     )
#   )
#   
#   tmp <- coords[
#     coords$City %in% city_dict[[i]] ,
#   ]
#   tmp <- sf::st_transform(
#     tmp,
#     crs = my_utms
#   )
#   tmp <- split(
#     tmp,
#     factor(tmp$City)
#   )
#   for(j in 1:length(tmp)){
#     
#     my_bbox <- st_bbox(
#       tmp[[j]]
#     ) + c(-500, -500, 500, 500) 
#     
#     area_cropped <- sf::st_crop(
#       sf::st_transform(
#         med_income[[i]],
#         crs = my_utms
#       ),
#       my_bbox
#     )
#     area_cropped$City <- names(tmp)[j]
#     my_city <- which(
#       names(city_data) == names(tmp)[j]
#     )
#     city_data[names(tmp)[j]] <- list(
#       sf::st_transform(
#         area_cropped,
#         4326
#       )
#     )
#   }
# }
# # combine, and then split by city
# allmed_income <- dplyr::bind_rows(city_data)
# 
# to_go <- which(allmed_income$summary_est == 0)
# if(length(to_go)>0){
#   allmed_income <- allmed_income[-to_go,]
# }
# 
# citymed_income <- split(
#   allmed_income,
#   factor(allmed_income$City)
# )
city_income <- split(
  allincome,
  factor(allincome$City)
)

# Figure out income bands for middle income in 
#  each city
# inc_bands <- data.frame(
#   city = names(citymed_income),
#   lower_cutoff = NA,
#   med = NA,
#   upper_cutoff = NA
# )
# for(i in 1:length(citymed_income)){
#   inc_bands$med[i] <- mean(
#     citymed_income[[i]]$estimate,
#     na.rm = TRUE
#   )
#   inc_bands$lower_cutoff[i] <- quantile(
#     citymed_income[[i]]$estimate,
#     0.25,
#     na.rm = TRUE
#   )
#   inc_bands$upper_cutoff[i] <-quantile(
#     citymed_income[[i]]$estimate,
#     0.75,
#     na.rm = TRUE
#   )
#   
# }
# 
# # figure out what those income bands should be.
# my_ineqs <- matrix(
#   c(
#     NA, 10,
#     10, 14,
#     15, 20,
#     20, 25,
#     25, 30,
#     30, 35,
#     35, 40,
#     40, 45,
#     45, 50,
#     50, 60,
#     60, 75,
#     75, 100,
#     100, 125,
#     125, 150,
#     150, 200,
#     200, NA
#   ),
#   ncol = 2,
#   nrow = length(unique(allincome$variable)),
#   byrow = TRUE
# )
# 
# # clean the income bands
# clean_bands <- inc_bands
# clean_bands$lower_cutoff <- clean_bands$lower_cutoff / 1000
# clean_bands$med <- clean_bands$med / 1000
# clean_bands$upper_cutoff <- clean_bands$upper_cutoff / 1000
# clean_bands$lower_name <- NA
# clean_bands$upper_name <- NA
# 
# find_closest <- function(x, ref_values) {
#   ref_values[which.min(abs(ref_values - x))]
# }
# 
# 
# upper_band <- sapply(
#   clean_bands$upper_cutoff,
#   find_closest,
#   ref_values = my_ineqs[,2]
# )
# upper_band <- upper_band - 1
# lower_band <- sapply(
#   clean_bands$lower_cutoff,
#   find_closest,
#   ref_values = my_ineqs[,1]
# )
# tmp <- unique(allincome$variable)
# for(i in 1:nrow(clean_bands)){
#   clean_bands$lower_name[i] <- tmp[
#     grep(paste0("_",lower_band[i],"_"), tmp)
#   ]
#   clean_bands$upper_name[i] <- tmp[
#     grep(paste0("_",upper_band[i]), tmp)
#   ]
# }

# now, reclassify the income bands for each city
inc_cats <- unique(allincome$variable)
# for(i in 1:length(city_income)){
#   med_income <- unique(
#       grep(
#         clean_bands$lower_name[i],
#         inc_cats
#       ):grep(
#         clean_bands$upper_name[i],
#         inc_cats
#       )
#     )
#   low_income <- seq(1, min(med_income)-1, 1)
#   hi_income <- seq(max(med_income)+1, length(inc_cats),1)
#   tmp_df <- data.frame(
#     variable = inc_cats,
#     new = NA
#   )
#   tmp_df$new <- c(
#     rep(
#       "low income",
#       length(low_income)
#     ),
#     rep(
#       "medium income",
#       length(med_income)
#     ),
#     rep(
#       "hi income",
#       length(hi_income)
#     )
#   )
#   city_income[[i]] <- dplyr::inner_join(
#     city_income[[i]],
#     tmp_df,
#     by = "variable"
#   )
#   city_income[[i]] <- data.frame(city_income[[i]]) %>% 
#     dplyr::group_by(GEOID, summary_est, City, new) %>% 
#     dplyr::summarise(estimate = sum(estimate, na.rm = TRUE))
#   
# }

allincome <- dplyr::bind_rows(
  city_income
)

# from here, we can reduce the number of categories per city
#  based on those bands.

total_seg <- mutual_total(
  allincome,
  "variable",
  "GEOID",
  weight = "estimate"
)

between_seg <- mutual_total(
  allincome,
  "variable",
  "City",
  weight = "estimate"
)

within_seg <- mutual_total(
  allincome,
  "variable",
  "GEOID",
  within = "City",
  weight = "estimate"
)

# amount of segregation within cities, vs among.
#  In other words, differnces in the racial composition among
#  the cities accounts for 1 - this metric. 
within_seg$est[1] / total_seg$est[1]


within <- mutual_within(
  allincome,
  "variable",
  "GEOID",
  within = "City",
  weight = "estimate",
  wide = TRUE
)

write.csv(
  within,
  "./data/segregation_metrics/city-level-income.csv",
  row.names = FALSE
)

within_nested <- mutual_total_nested(
  allincome,
  "variable",
  c("City", "GEOID"),
  weight = "estimate"
)

write.csv(
  within_nested,
  "./data/segregation_metrics/city-tract-comparison-income.csv",
  row.names = FALSE
)


local_seg <- lapply(
  city_income,
  function(x){
    mutual_local(
      x,
      "variable",
      "GEOID",
      weight = "estimate",
      wide = TRUE
    )
  }
)

for(i in 1:length(local_seg)){
  local_seg[[i]]$City <- names(local_seg)[i]
}
local_seg <- dplyr::bind_rows(
  local_seg
)

write.csv(
  local_seg,
  "./data/segregation_metrics/local-income.csv",
  row.names = FALSE
)

who_seg <- lapply(
  city_income,
  function(x){
    mutual_local(
      x,
      "GEOID",
      "variable",
      weight = "estimate",
      wide = TRUE
    )
  }
)

for(i in 1:length(who_seg)){
  who_seg[[i]]$City <- names(who_seg)[i]
  who_seg[[i]]$variable <- factor(
    who_seg[[i]]$variable,
    levels = inc_cats
  )
  who_seg[[i]] <- who_seg[[i]][order(who_seg[[i]]$variable),]
}
who_seg <- dplyr::bind_rows(who_seg)



write.csv(
  who_seg,
  "./data/segregation_metrics/who-income.csv",
  row.names = FALSE
)

# education ####
education <- readRDS("./data/census_data/education/education_2020.RDS")

education <- lapply(
  education,
  function(x){
    sf::st_transform(
      x,
      crs = 4326
    )
  }
)

coords <- read.csv(
  "./data/all_coordinates.csv"
)

coords <- sf::st_as_sf(
  coords,
  coords = c("Long", "Lat"),
  crs = 4326
)


city_result <- vector("list", length = length(education))

gvals <- rep(NA, length(education))

# # add the city to each Census tract
unq_city <- unique(coords$City)
city_dict <- vector(
  "list",
  length = length(education)
)

# map each element of the list to a given city
for(i in 1:length(education)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    
    tmp <- suppressMessages(
      sf::st_intersection(
        education[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# The national capital is three places combined, so we may
#  as well combine them and remap.
has_naca <- which(
  sapply(city_dict, function(x) any(x == "naca"))
)
naca_stuff <- bind_rows(education[c(has_naca)])
education <- education[-has_naca]
education <- append(
  education,
  list(naca_stuff)
)



# remap
city_dict <- vector(
  "list",
  length = length(education)
)

# map each element of the list to a given city
for(i in 1:length(education)){
  cat(paste("\n",i,"\n"))
  pb <- txtProgressBar(max = length(unq_city))
  for(j in 1:length(unq_city)){
    setTxtProgressBar(pb, j)
    found_cities <- unlist(city_dict)
    if(unq_city[j] %in% found_cities & unq_city[j] != "naca"){
      next
    }
    tmp <-suppressMessages(
      sf::st_intersection(
        education[[i]],
        coords[coords$City == unq_city[j],]
      )
    )
    if(nrow(tmp)> 0){
      if(length(city_dict[[i]]) > 0){
        city_dict[[i]] <- c(city_dict[[i]], unq_city[j])
      } else {
        city_dict[[i]] <- unq_city[j]
      }
    }
  }
}

# also there was one element in the list with no overlapping
#  sites, remove it

city_data <- vector(
  "list",
  length = length(unq_city)
)
names(city_data) <- unq_city
for(i in 1:length(education)){
  
  # get utms
  my_utms <- longlat_to_utm(
    c(
      mean(st_bbox(education[[i]])[c("xmin","xmax")]),
      mean(st_bbox(education[[i]])[c("ymin","ymax")])
    )
  )
  
  tmp <- coords[
    coords$City %in% city_dict[[i]] ,
  ]
  tmp <- sf::st_transform(
    tmp,
    crs = my_utms
  )
  tmp <- split(
    tmp,
    factor(tmp$City)
  )
  for(j in 1:length(tmp)){
    
    my_bbox <- st_bbox(
      tmp[[j]]
    ) + c(-500, -500, 500, 500) 
    
    area_cropped <- sf::st_crop(
      sf::st_transform(
        education[[i]],
        crs = my_utms
      ),
      my_bbox
    )
    area_cropped$City <- names(tmp)[j]
    my_city <- which(
      names(city_data) == names(tmp)[j]
    )
    city_data[names(tmp)[j]] <- list(
      sf::st_transform(
        area_cropped,
        4326
      )
    )
  }
}
# combine, and then split by city
alleducation <- dplyr::bind_rows(city_data)

to_go <- which(alleducation$summary_est == 0)
if(length(to_go)>0){
  alleducation <- alleducation[-to_go,]
}
# condense no school with no diploma
alleducation$variable <- gsub(
  "total::_no schooling completed",
  "no hs diploma",
  alleducation$variable
)
# and some college with hs diploma
alleducation$variable <- gsub(
  "some college",
  "hs diploma",
  alleducation$variable
)

alleducation <- data.frame(alleducation) %>% 
  dplyr::group_by(GEOID, summary_est, City, variable) %>% 
  dplyr::summarise(value = sum(value))

cityeducation <- split(
  alleducation,
  factor(alleducation$City)
)


total_seg <- mutual_total(
  alleducation,
  "variable",
  "GEOID",
  weight = "value"
)

between_seg <- mutual_total(
  alleducation,
  "variable",
  "City",
  weight = "value"
)

within_seg <- mutual_total(
  alleducation,
  "variable",
  "GEOID",
  within = "City",
  weight = "value"
)

# amount of segregation within cities, vs among.
#  In other words, differnces in the racial composition among
#  the cities accounts for 1 - this metric. 
within_seg$est[1] / total_seg$est[1]


within <- mutual_within(
  alleducation,
  "variable",
  "GEOID",
  within = "City",
  weight = "value",
  wide = TRUE
)

write.csv(
  within,
  "./data/segregation_metrics/city-level-education.csv",
  row.names = FALSE
)

within_nested <- mutual_total_nested(
  alleducation,
  "variable",
  c("City", "GEOID"),
  weight = "value"
)

write.csv(
  within_nested,
  "./data/segregation_metrics/city-tract-comparison-education.csv",
  row.names = FALSE
)


local_seg <- lapply(
  cityeducation,
  function(x){
    mutual_local(
      x,
      "variable",
      "GEOID",
      weight = "value",
      wide = TRUE
    )
  }
)

for(i in 1:length(local_seg)){
  local_seg[[i]]$City <- names(local_seg)[i]
}
local_seg <- dplyr::bind_rows(
  local_seg
)

write.csv(
  local_seg,
  "./data/segregation_metrics/local-education.csv",
  row.names = FALSE
)

who_seg <- lapply(
  cityeducation,
  function(x){
    mutual_local(
      x,
      "GEOID",
      "variable",
      weight = "value",
      wide = TRUE
    )
  }
)

for(i in 1:length(who_seg)){
  who_seg[[i]]$City <- names(who_seg)[i]
}
who_seg <- dplyr::bind_rows(who_seg)

write.csv(
  who_seg,
  "./data/segregation_metrics/who-education.csv",
  row.names = FALSE
)


