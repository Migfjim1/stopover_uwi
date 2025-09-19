source("./code/simulation/make_landscape.R")
source("./code/simulation/blur_landscape.R")

# start with all the mapping we need to do
#  The focal global ids are the cell IDS of just
#  the focal cells. So basically the IDs of
#  all the IDS that are not the buffered
#  edge we added.
latent_ids <- focal_global_ids          

# get the blurred values
y <- coords$blurred

# the number of focal cells
n_focal <- length(latent_ids)

# start the mapping!
source_index <- integer()
dest_index   <- integer()
neighbor_col <- integer()

for (i in seq_along(focal_global_ids)) {
  tmp <- incoming_positions[[i]]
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

holdover_check <- numeric(length(focal_global_ids))
for (i in seq_along(holdover_check)) {
  idx <- which(blur_structure$dest_index == i)
  if (length(idx) == 0L) next
  
  n_vals <- wind_df$z[focal_global_ids[blur_structure$source_index[idx]]]
  n_vals[is.na(n_vals)] <- 0
  p_vals <- transition_probs[cbind(blur_structure$source_index[idx],
                                   blur_structure$neighbor_col[idx])]
  holdover_check[i] <- sum(n_vals * p_vals)
}

all.equal(holdover_check, holdover)


# start
counts <- tabulate(blur_structure$dest_index, nbins = length(latent_ids))
starts <- cumsum(c(1, head(counts, -1)))  # start index in blur_structure for each dest cell


# set up adjacency structure for the car model
polys <- wind_df %>%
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
nb <- spdep::poly2nb(polys, row.names =row.names(wsf))

## Determine neighborhood info
# adj = the neighbors
# weight = spatial weight, keep it at 1
# num = number of neighbors
nb_info <- spdep::nb2WB(nb)

# and then the directional vectors for wind stuff
dir_vecs_array <- array(NA, dim = c(length(latent_ids), 9, 2))

for (i in seq_len(length(latent_ids))) {
  neighbors <- focal_neighbors[i, ]
  focal_idx <- neighbors[1]
  for (j in seq_along(neighbors)) {
    neighbor_idx <- neighbors[j]
    dir_vecs_array[i, j, 1] <- wind_df$col[neighbor_idx] - wind_df$col[focal_idx]
    dir_vecs_array[i, j, 2] <- wind_df$row[neighbor_idx] - wind_df$row[focal_idx]
  }
}


## -----------------------------
## DATA LIST
## Observed values and fixed covariates
## -----------------------------
data_list <- list(
  # observed blurred values (only for focal cells)
  y = coords$blurred,
  # indices linking sources → destinations and neighbors (focal cells only)
  source_index = blur_structure$source_index,
  dest_index   = blur_structure$dest_index,
  neighbor_col = blur_structure$neighbor_col,
  latent_ids = latent_ids,
  focal_nb_ids = focal_neighbors,
  # covariate values for all cells (global grid, including border)
  wind_u = wind_df$u,
  wind_v = wind_df$v,
  dir_vec = dir_vecs_array[1,,],
  # start index for each destination cell in blur_structure
  starts = starts,
  # number of incoming neighbors for each destination cell
  counts = counts
)

## -----------------------------
## CONSTANTS LIST
## Sizes and indexing structure
## -----------------------------
 constant_list <- list(
  # adjacent cells in latent state
  adj = nb_info$adj,
  # the weights
  wts = nb_info$weights,
  # the number of neighbors
  latent_n_count = nb_info$num,
  # number of focal cells (latent variables)
  N = length(focal_global_ids),
  # number of global cells (including border)
  n_global = nrow(wind_df),
  # total number of contributions (rows of blur_structure)
  n_source = length(blur_structure$source_index),
  # number of neighbors per cell (9 for all focal cells)
  n_neighbors = max(blur_structure$neighbor_col)

)


# a function to grab the correct elements in 
#  transition probs
extract_elements <- nimbleFunction(
  run = function(mat = double(2), rows = integer(1), cols = integer(1)) {
    returnType(double(1))
    n <- length(rows)
    out <- numeric(n)
    for(i in 1:n) {
      out[i] <- mat[rows[i], cols[i]]
    }
    return(out)
  }
)

source(
  "./code/simulation/nimble/nexrad.R"
)
first_try <- nimbleMCMC(
  nimble_code,
  data = data_list,
  constants = constant_list,
  niter = 30
)


## -----------------------------
## 3. INITIAL VALUES
## -----------------------------
nimble_inits <- list(
  alpha = rep(0, nimble_constants$Nneighbors),
  sigma = 1,
  latent = rep(0, nimble_constants$N)
)
