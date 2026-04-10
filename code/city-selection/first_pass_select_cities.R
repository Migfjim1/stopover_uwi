library(BalancedSampling)
library(sf)

city_center <- read.csv(
  "./data/top_485_cities/city_level_segregation.csv"
)
city_center$flyway <- factor(
  city_center$flyway
)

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
  seed = 3132020
)
hist(city_center$seg)
hist(city_center$seg[my_sample$row_indices])
hist(city_center$total_pop)
hist(city_center$total_pop[my_sample$row_indices])



sort(cities$NAME20[my_sample$row_indices])

sort(table(city_center$state[my_sample$row_indices]))


plot(city_center$y ~ city_center$x)
points(city_center$y[my_sample$row_indices] ~ city_center$x[my_sample$row_indices],
       pch = 19, col = "gray30")

# subset the 485 cities down to what we want
#  to use.
cities <- sf::read_sf(
  "./data/top_485_cities/top_485_cities.gpkg"
)

cities <- cities[my_sample$row_indices,]

sf::write_sf(
  cities,
  "./data/cities_for_analysis.gpkg"
)
