library(MCMCvis)
library(ggplot2)
library(sf)
library(nimble)
library(patchwork)
library(gstat)
library(sp)
library(dplyr)


source("./code/simulation/make_landscape_multiple.R")
source("./code/simulation/blur_landscape_multiple.R")

# start with all the mapping we need to do
#  The focal global ids are the cell IDS of just
#  the focal cells. So basically the IDs of
#  all the IDS that are not the buffered
#  edge we added. This actually just
#  needs to get done for one of the 
#  radar maps, as almost all the bits
#  are going to be identical save for
#  covariates and the response variable.


latent_ids <- sim_list$focal_neighbors[[1]][,1]         

# get the blurred values
y <- sim_list$coords[[1]]$blurred

# the number of focal cells
n_focal <- length(latent_ids)

# start the mapping!
source_index <- integer()
dest_index   <- integer()
neighbor_col <- integer()

for (i in seq_along(latent_ids)) {
  tmp <- sim_list$incoming_positions[[1]][[i]]
  # map global id → latent row index
  rows <- id_to_row[as.character(tmp$incoming_cell)]  
  keep <- which(!is.na(rows))
  if (length(keep) == 0L) next
  
  source_index <- c(source_index, rows[keep])     # row indices for source latent cells
  dest_index   <- c(dest_index, rep(i, length(keep)))  # destination cell is row i of latent vector
  neighbor_col <- c(neighbor_col, tmp$neighbor_col[keep])
}

blur_structure <- data.frame(
  dest_index   = dest_index,
  source_index = source_index,
  neighbor_col = neighbor_col
)
# check this is correct for the simulation,
#  we won't use this for the actual data
#  because we won't have this info. But
#  helpful here.

holdover_check <- numeric(length(latent_ids))
for (i in seq_along(holdover_check)) {
  idx <- which(blur_structure$dest_index == i)
  if (length(idx) == 0L) next
  
  n_vals <- sim_list$wind_df[[1]]$z[latent_ids[blur_structure$source_index[idx]]]
  n_vals[is.na(n_vals)] <- 0
  p_vals <- sim_list$transition_probs[[1]][cbind(blur_structure$source_index[idx],
                                   blur_structure$neighbor_col[idx])]
  holdover_check[i] <- sum(n_vals * p_vals)
}

all.equal(holdover_check, sim_list$holdover[[1]])


# start
counts <- tabulate(blur_structure$dest_index, nbins = length(latent_ids))
starts <- cumsum(c(1, head(counts, -1)))  # start index in blur_structure for each dest cell


# set up adjacency structure for the car model
polys <- sim_list$wind_df[[1]] %>%
  rowwise() %>%
  mutate(
    geometry = list(
      st_polygon(list(rbind(
        c(col - 0.5, row - 0.5),
        c(col - 0.5, row + 0.5),
        c(col + 0.5, row + 0.5),
        c(col + 0.5, row - 0.5),
        c(col - 0.5, row - 0.5)
      )))
    )
  ) %>%
  st_as_sf()

# determine neighbors, a bit easier with a spatial
#  object.
nb <- spdep::poly2nb(
  polys, row.names =row.names(polys),
  queen = TRUE
)

## Determine neighborhood info
# adj = the neighbors
# weight = spatial weight, keep it at 1
# num = number of neighbors
nb_info <- spdep::nb2WB(nb)

# and then the directional vectors for wind stuff
dir_vecs_array <- array(NA, dim = c(length(latent_ids), 9, 2))

for (i in seq_len(length(latent_ids))) {
  neighbors <- sim_list$focal_neighbors[[1]][i, ]
  focal_idx <- neighbors[1]
  for (j in seq_along(neighbors)) {
    neighbor_idx <- neighbors[j]
    dir_vecs_array[i, j, 1] <- sim_list$wind_df[[1]]$col[neighbor_idx] - sim_list$wind_df[[1]]$col[focal_idx]
    dir_vecs_array[i, j, 2] <- sim_list$wind_df[[1]]$row[neighbor_idx] - sim_list$wind_df[[1]]$row[focal_idx]
  }
}

observed_reflectivity <- lapply(
  sim_list$coords,
  function(x) x["blurred"]
) |> 
  dplyr::bind_cols() |> 
  as.matrix()

u_mat <- lapply(
  sim_list$wind_df,
  function(x) x["u"]
) |> 
  dplyr::bind_cols() |> 
  as.matrix()

#u_mat[] <- (u_mat - mean(u_mat)) / sd(u_mat)

v_mat <- lapply(
  sim_list$wind_df,
  function(x) x["v"]
) |> 
  dplyr::bind_cols() |> 
  as.matrix()

# for testing
# latent <- lapply(
#   sim_list$wind_df,
#   function(x) x["z"]
# ) |> 
#   dplyr::bind_cols() |> 
#   as.matrix()
# latent[is.na(latent)] <- 5
## -----------------------------
## DATA LIST
## Observed values and fixed covariates
## -----------------------------
data_list <- list(
  # observed blurred values (only for focal cells)
  blurred_obs = observed_reflectivity,
  #testing
  #latent = latent,
  # covariate values for all cells (global grid, including border)
  wind_u = u_mat ,
  wind_v = v_mat,
  dir_vec = matrix(
    c(
      0,0,
      -1,1,
      0,1,
      1,1,
      -1,0,
      1,0,
      -1,-1,
      0,-1,
      1,-1
    ),
    ncol = 2,
    nrow = 9,
    byrow = TRUE
  ),
  north_vec = c(0,0,1,0,0,0,0,0,0)
)

dir_vec_norm <- data_list$dir_vec
lens <- sqrt(rowSums(data_list$dir_vec^2))
lens[lens == 0] <- 1      # avoid division by zero for focal
data_list$dir_vec <- data_list$dir_vec / lens

## -----------------------------
## CONSTANTS LIST
## Sizes and indexing structure
## -----------------------------
constant_list <- list(
  # indices linking sources → destinations and neighbors (focal cells only)
  source_index = blur_structure$source_index,
  #dest_index   = blur_structure$dest_index,
  neighbor_col = blur_structure$neighbor_col,
  latent_ids = latent_ids,
  focal_nb_ids = sim_list$focal_neighbors[[1]],
  # adjacent cells in latent state
  adj = nb_info$adj,
  # the weights
  wts = nb_info$weights,
  # the number of neighbors
  latent_n_count = nb_info$num,
  # number of focal cells (latent variables)
  N = nrow(sim_list$focal_neighbors[[1]]),
  # number of global cells (including border)
  n_global = nrow(wind_df),
  # total number of contributions (rows of blur_structure)
  #n_source = length(blur_structure$source_index),
  # number of neighbors per cell (9 for all focal cells)
  n_neighbors = max(blur_structure$neighbor_col),
  #car_max = sum(nb_info$num),
  # start index for each destination cell in blur_structure
  starts = starts,
  # number of incoming neighbors for each destination cell
  counts = counts,
  n_scans = ncol(observed_reflectivity)
)


# a function to grab the correct elements in 
#  transition probs
# extract_elements <- nimbleFunction(
#   run = function(mat = double(2), rows = integer(1), cols = integer(1)) {
#     returnType(double(1))
#     n <- length(rows)
#     out <- numeric(n)
#     for(i in 1:n) {
#       out[i] <- mat[rows[i], cols[i]]
#     }
#     return(out)
#   }
# )

init_transition_prob <- array(
  0,
  dim = c(
    nrow(constant_list$focal_nb_ids),
    9,
    constant_list$n_scans)
)

for (i in 1:nrow(constant_list$focal_nb_ids)) {
  for(k in 1:constant_list$n_scans){
  init_transition_prob[i,1,k] <- 0.7
  # remaining 0.3 spread randomly among columns 2:9
  remainder <- 0.3
  rand_weights <- runif(9 - 1)
  init_transition_prob[i, 2:9,k] <- remainder * rand_weights / sum(rand_weights)
  }
}


inits_func <- function() {
  list(
    latent= matrix(
      rnorm(
        constant_list$n_global * constant_list$n_scans,
        data_list$blurred_obs, 0.05),
      nrow = constant_list$n_global ,
      ncol = constant_list$n_scans
    ),
    #latent_spatial= matrix(
    #  rnorm(
    #    constant_list$n_global * constant_list$n_scans, 0, 1),
    #  nrow = constant_list$n_global ,
    #  ncol = constant_list$n_scans
    #),
    b0 = rnorm(1),
    #latent_b0 = rnorm(1),
    #blurred = rnorm(constant_list$N, 0,1),
    transition_prob = init_transition_prob,
    tmp_mu = array(
      rnorm(prod(dim(init_transition_prob))),
      dim = dim(init_transition_prob)
    ),
    sd_latent = runif(1, 0.5, 2),             # positive
    sd_obs = runif(1, 0.5, 2),                # positive
    alpha_wind = rnorm(1, 0, 0.3),              # length-2 vector
    #alpha_north = rnorm(1, 0, 1),
    tau = runif(constant_list$n_scans, 0.5, 2)                    # CAR precision
  )
}
softmax <- nimbleFunction(
  run = function(scores = double(1)) {
    returnType(double(1))
    max_s <- max(scores)
    exp_s <- exp(scores - max_s)  # numerical stability
    return(exp_s / sum(exp_s))
  }
)


source(
  "./code/simulation/nimble/nexrad_multiple.R"
)
model <- nimbleModel(
  code = nimble_code,
  constants = constant_list,
  data = data_list,
  inits = inits_func()
)

conf <- configureMCMC(
  model,
  monitors = c(
    "alpha_wind", #"alpha_north",
    "sd_obs", "latent",
    "b0",#, "latent_b0",
    "tau"
  )
)

# remove individual samplers (if present)
conf$removeSamplers(c("alpha_wind", "b0", "tau"))#, "latent_b0"))

conf$addSampler(target = c("alpha_wind", "b0", "tau"), type = "AF_slice")


# build/compile/run MCMC
mcmc <- buildMCMC(conf)
Cmodel <- compileNimble(model)

Csoftmax<- compileNimble(softmax, project = model)
Cmcmc <- compileNimble(mcmc, project = model)

next_try <- runMCMC(Cmcmc, niter = 40000, nburnin = 10000, nchains = 3)

saveRDS(next_try, "nimble_out.RDS")


next_try <- readRDS("nimble_out.RDS")

# first_try <- nimbleMCMC(
#   nimble_code,
#   data = data_list,
#   monitor = c("alpha_wind", "alpha_north",
#               "sd_obs", "latent",
#               "b0",
#                "transition_prob"),
#   constants = constant_list,
#   niter = 50000,
#   nburnin = 25000,
#   nchains = 2,
#   thin = 2,
#   inits = inits_func(),
#   dimensions = list(
#     transition_probs = c(420,9)
#   )
# )
samples2 <- MCMCvis::MCMCsummary(next_try, params = c("alpha_wind", "tau", "b0" ))#"latent_b0"))
round(samples2, 2)
samples <- MCMCvis::MCMCchains(next_try)

pairs(samples[, c( "b0", "tau[1]", "tau[2]", "tau[3]", "tau[4]")])

hm <- cor(samples[, c("alpha_wind", "b0","sd_obs", "latent[307, 2]", "latent[226, 2]", "latent[123, 2]", "tau[1]", "tau[2]", "tau[3]", "tau[4]")])
round(hm,2)
kk <- MCMCvis::MCMCsummary(next_try, params = "latent")

X_u <- data_list$dir_vec[,1] * data_list$wind_u[,2]
X_v <- dir_vec_norm[,2] * wind_v_vec
X_north <- dir_vec_norm[,2]  # or whatever you use for the northward bias term

cor(cbind(X_u, X_v, X_north))

kk$map <- rep(1:4, each = 506)
kk <- split(
  kk,
  factor(kk$map)
)
wind_df <- sim_list$wind_df[[4]]
wind_df$est <- kk[[4]][,4] 
to_plot <- wind_df[!is.na(wind_df$z),]
# 
p4 <- ggplot(to_plot, aes(row, col, fill = est)) +
  geom_raster() +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  ggtitle("Estimated Landscape") +
  coord_fixed(expand = FALSE) +
  theme_minimal()
p4  

jj <- MCMCvis::MCMCsummary(
  next_try,
  params = c("alpha_wind","alpha_north", "b0", "sd_obs", "tau"))
round(jj,2)
kk <- summary(first_try$chain1)


please <- kk <- MCMCvis::MCMCsummary(first_try)
## -----------------------------
## 3. INITIAL VALUES
## -----------------------------
nimble_inits <- list(
  alpha = rep(0, nimble_constants$Nneighbors),
  sigma = 1,
  latent = rep(0, nimble_constants$N)
)


test <- inner_join(
  wind_df[,c("id", "z", "est")],
  coords[,c("cell_id", "blurred")],
  by = c("id" = "cell_id")
)

dput(round(test,2))

