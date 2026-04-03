library(sf)
sf::sf_use_s2(FALSE)
library(segregation)
library(dplyr)
library(BalancedSampling)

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

race <- readRDS("./data/top_250_cities/top_250_race_raster.RDS")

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
    x
  }
)



city_center <- matrix(
  unlist(city_center),
  ncol = 2,
  nrow = 250,
  byrow = TRUE

)
city_center <- as.data.frame(city_center)
colnames(city_center) <- c("x","y")
# add on segregation
city_center$seg <- among_city_seg[[3]]$H
city_center$seg_diff <- among_city_seg[[3]]$H - 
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
  among_city_seg[[3]]$total_pop
)

city_center_spatial <- sf::st_join(
  city_center_spatial,
  flyways
)

city_center$flyway <- factor(city_center_spatial$NAME)

# add on state as well so we can reduce sampling
#  of states with high frequencies
cities <- sf::read_sf(
  "./data/top_250_cities/top_250_cities.shp"
)

city_center$state <- strsplit(
  cities$NAME20,
  ", "
) |> 
  sapply(
    "[[",
    2
  )

sort(table(city_center$state))

sample_ward <- function(
    x,
    n,
    coord_names,
    covar_names,
    my_groups,
    seed = NULL
){
  x <- x[
    complete.cases(x),
  ]
  
  
  # If it's numeric just do the subset
  if(is.numeric(coord_names)){
    x_coord <- as.matrix(x[,coord_names])
  }
  # If it's characters
  if(is.character(coord_names)){
    if(!all(coord_names %in% colnames(x))){
      err <- covar_names[which(!coord_names %in% colnames(x))]
      warning(paste0("Column name: '", err, "' not in x."))
    }
    x_coord <- as.matrix(x[,which(colnames(x) %in% coord_names)])
  }
  
  # If it's numeric just do the subset
  if(is.numeric(covar_names)){
    x_cov <- as.matrix(x[,covar_names])
  }
  # If it's characters
  if(is.character(covar_names)){
    if(!all(covar_names %in% colnames(x))){
      err <- covar_names[which(!covar_names %in% colnames(x))]
      warning(paste0("Column name: '", err, "' not in x."))
    }
    x_cov <- as.matrix(x[,which(colnames(x) %in% covar_names)])
  }
  
  
  
  
  if(ncol(x_cov) > 3){
    stop("x can only have a maximum of 3 columns.
         Either specify which columns you want to use
         with 'covar_names' or subset the input to
         x before.")
  }
  
  # calculate the density within this multivariate space
  mv_density <- ks::kde(
    x = x_cov
  )
  
  # calculate the density at the specific points we have
  data_density <- ks::kde(
    x=x_cov,
    eval.points = x_cov
  )
  
  # calculate the inverse of this density to increase rare points
  inverse_density <- 1 / data_density$estimate
  
  
  # convert to inclusion probability. Divide by sum and then multiply by
  #  number of samples we want.
  
  #inc_prob <- n * (inverse_density / sum(inverse_density))
  inc_prob <- n * (inverse_density / 
                     sum(inverse_density))
  # take sample, starting with all NA
  our_sample <- rep(
    NA,
    n
  )
  
  # Doing this in iterations to make certain
  #  we have an appropriate number of samples.
  iter <- 1
  while(
    any(
      is.na(
        our_sample
      )
    )
  ){
    # set seed for reproducibility
    my_seed <- as.numeric(
      Sys.time()
    )
    if(!is.null(seed) & iter == 1) {
      my_seed <- seed
    }
    set.seed(
      my_seed
    )
    
    # collect sample based on multivariate
    #  inclusion probabilities
    our_sample <- BalancedSampling::cubestratified(
      inc_prob,
      cbind(x_coord, x_cov),
      integerStrata = as.numeric(my_groups)
    )[1:n]
    
    iter <- iter+1
    if(
      iter > 1e8
    ){
      stop("Cannot find balanced sample.")
    }
  }
  
  to_return <- list(row_indices = our_sample,
                    seed = my_seed)
  
  return(to_return)
  
}




 my_sample <- sample_ward(
  x = city_center,
  n = 50,
  coord_names = c("x", "y"),
  covar_names = c("seg", "total_pop"),
  my_groups = city_center$flyway,
  seed = 1800
)
 
 hist(city_center$seg[my_sample$row_indices])
 hist(city_center$total_pop[my_sample$row_indices])
 

 
sort(cities$NAME20[my_sample$row_indices])



plot(city_center$y ~ city_center$x)
points(city_center$y[my_sample$row_indices] ~ city_center$x[my_sample$row_indices],
       pch = 19, col = "gray30")

tmp <- sort(cities$NAME20[my_sample$row_indices])
tmp <- strsplit(
  tmp,
  ","
) |> 
  sapply(
    FUN = "[[", 2
  )

tmp2 <- sort(cities$NAME20)
tmp2 <- strsplit(
  tmp2,
  ","
) |> 
  sapply(
    FUN = "[[", 2
  )


ack <- sf::st_distance(
  city_center_spatial
)


# grep("polis", cities$NAME20)
# 
# cities$NAME20[92]
# test <- results[[3]][[167]]
# test <- test[test$variable == "Asian",] 
#  
# test <- inner_join(
#   test,
#   within_city_seg[[3]],
#   by = "cellID"
# )
# plot(test["ls"])
