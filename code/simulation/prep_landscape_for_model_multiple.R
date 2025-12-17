library(MCMCvis)
library(ggplot2)
library(sf)
library(nimble)
library(patchwork)
library(gstat)
library(sp)
library(dplyr)
library(parallel)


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

test <- spdep::nb2mat(nb)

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

# Build the adjacency matrix
A <- matrix(
  0,
  ncol = nrow(u_mat),
  nrow = nrow(u_mat)
)
for(i in 1:nrow(A)){
  tmp_neighbors <- nb[[i]]
  A[i,tmp_neighbors] <- 1
}
# make it symmetric
A <- 1 * ((A + t(A)) > 0)
# make diagonal zero
diag(A) <- 0 

# derive some variables to compute the generalized
#  moran operator.
n <- nrow(A)
Q <- diag(rowSums(A)) - A

# total weight of adjacency matrix


S0 <- sum(A)

#max number of eigenvectors to supply to the model
mmax <- 50

# make orthogonal basis of the covariate matrix
M_night <-  array(
  NA,
  dim = c(nrow(u_mat), mmax, length(sim_list$landscape))
)
Q_night <- array(
  NA,
  dim = c(mmax, mmax, length(sim_list$landscape))
)
for(night in 1:length(sim_list$landscape)){
  
  X <- cbind(
    1, u_mat[,night], v_mat[,night]
  )
  # 
  XtX_inv <- solve(crossprod(X))           # (X'X)^{-1}
  P <- X %*% (XtX_inv %*% t(X))            # n x n - low rank
  P_perp <- diag(n) - P                     # n x n
  # and compute the Moran operator
  M <- P_perp %*% A %*% P_perp
  # matrix decomposition
  night_eig <- eigen(M, symmetric = TRUE)
  
  keep <- which(night_eig$values > 1e-6)   # threshold to remove zeros/negative
  M_basis <- night_eig$vectors[, keep, drop=FALSE]
  M_night[,,night] <- M_basis[,1:mmax]
  Q_night[,,night] <- t(M_basis[,1:mmax]) %*% Q %*% M_basis[,1:mmax]

}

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
  north_vec = c(0,0,1,0,0,0,0,0,0),
  M_night = M_night,
  Q_night = Q_night,
  zeroes = rep(0, dim(Q_night)[1])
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
  n_scans = ncol(observed_reflectivity),
  n_basis = dim(M_night)[2]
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


t1 <- eigen(Q_night[,,4])
min(t1$values)
seed = 1
data = data_list
cons = constant_list
itp = init_transition_prob

run_MCMC_allcode <- function(seed, data, cons,itp) {
  # packages
  library(nimble)
  
  softmax <- nimbleFunction(
    run = function(scores = double(1)) {
      returnType(double(1))
      max_s <- max(scores)
      exp_s <- exp(scores - max_s)  # numerical stability
      return(exp_s / sum(exp_s))
    }
  )
  assign('softmax', softmax, envir = .GlobalEnv)

  inits_func <- function() {
    list(
      latent= matrix(
        rnorm(
          cons$n_global * cons$n_scans,
          data$blurred_obs, 0.05),
        nrow = cons$n_global ,
        ncol = cons$n_scans
      ),
      Q_tmp = data$Q_night,
      delta = matrix(
        rnorm(
           cons$n_basis * cons$n_scans
        ),
        nrow = cons$n_basis,
        ncol = cons$n_scans
      ),
      b0 = rnorm(1),
      transition_prob = itp,
      tmp_mu = array(
        rnorm(prod(dim(itp))),
        dim = dim(itp)
      ),
      sd_delta = runif(cons$n_scans, 0.95, 1.05),             # positive
      sd_obs = runif(1, 0.5, 2),                # positive
      alpha_wind = rnorm(1, 0, 0.3)              # length-2 vector
      #alpha_north = rnorm(1, 0, 1),
    )
  }
  source(
    "./code/simulation/nimble/nexrad_multiple.R"
  )
  set.seed(seed)
  core_inits <- inits_func()
  model <- nimbleModel(
    code = nimble_code,
    constants = cons,
    data = data,
    inits = core_inits
  )
  
  conf <- configureMCMC(
    model,
    monitors = c(
      "alpha_wind", 
      "sd_obs",
      "b0", "delta",
      "sd_delta"
    )
  )
  
  # remove individual samplers (if present)
  conf$removeSamplers(c("alpha_wind",
                        "b0"))#, "delta"))
  
  conf$addSampler(target = c("alpha_wind",
                             "b0"), type = "AF_slice")
  for(night in 1:cons$n_scans){
    conf$addSampler(target = paste0(
      "delta[",1:cons$n_basis, ",",night,"]"
    ), type = "AF_slice")
  }

  
  # build/compile/run MCMC
  mcmc <- buildMCMC(conf)
  Cmodel <- compileNimble(model)
  
  Csoftmax<- compileNimble(softmax, project = model)
  Cmcmc <- compileNimble(mcmc, project = model)
  
  results <- runMCMC(
    Cmcmc,
    niter = 20000,
    nburnin = 10000,
    nchains = 1,
    inits = core_inits,
    progressBar = TRUE
    )

  return(results)
  
}



my_cluster <- makeCluster(6)

#clusterExport(cl = my_cluster, "softmax")

chain_output <- parLapply(cl = my_cluster, X = 1:6, 
                          fun = run_MCMC_allcode, 
                          data = data_list, cons = constant_list,
                          itp = init_transition_prob)

# It's good practice to close the cluster when you're done with it.
stopCluster(my_cluster)


saveRDS(chain_output, "nimble_out.RDS")



samples2 <- MCMCvis::MCMCsummary(chain_output, params = c("alpha_wind", "b0", "sd_obs", "sd_delta"))
round(samples2, 2)
samples <- MCMCvis::MCMCchains(chain_output, params = "delta")

source("./code/simulation/split_mcmc.R")

#

samples <- split_mcmc(samples)

plot(samples[,"tau[1]"], type = "l")

pairs(samples[, c( "b0", "tau[1]", "tau[2]", "tau[3]", "tau[4]")])

hm <- cor(samples[, c("alpha_wind", "b0","sd_obs", "latent[307, 2]", "latent[226, 2]", "latent[123, 2]", "tau[1]", "tau[2]", "tau[3]", "tau[4]")])
round(hm,2)
kk <- MCMCvis::MCMCsummary(chain_output, params = "latent")

X_u <- data_list$dir_vec[,1] * data_list$wind_u[,2]
X_v <- dir_vec_norm[,2] * wind_v_vec
X_north <- dir_vec_norm[,2]  # or whatever you use for the northward bias term

cor(cbind(X_u, X_v, X_north))

kk$map <- rep(1:constant_list$n_scans, each = 506)
kk <- split(
  kk,
  factor(kk$map)
)

test <- samples$delta[,,1] %*% t(data_list$M_night[,,1])
test <- apply(test, 2, median)

wind_df <- sim_list$wind_df[[1]]
wind_df$est <- test

#wind_df$est <- kk[[1]][,4] 
to_plot <- wind_df[!is.na(wind_df$z),]
# 
p4 <- ggplot(to_plot, aes(row, col, fill = est)) +
  geom_raster() +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  ggtitle("M basis stuff") +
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

