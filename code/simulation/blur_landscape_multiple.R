
library(patchwork)
library(gstat)
library(sp)
# make the smiley landscape and get the
#  appropriate indexing vectors.
source("./code/simulation/make_landscape_multiple.R")


sim_list$wind_df <- vector(
  "list",
  length = n_landscapes
)
sim_list$u_mat <- vector(
  "list",
  length = n_landscapes
)
sim_list$v_mat <- vector(
  "list",
  length = n_landscapes
)

# function to generate wind fields
generate_wind_field <- function(nrow, ncol, calm = FALSE) {
  # Domain grid
  x <- seq(0, 1, length.out = ncol)
  y <- seq(0, 1, length.out = nrow)
  grid <- expand.grid(x = x, y = y)
  coordinates(grid) <- ~x + y
  
  # Mean wind speed and dominant direction
  if (calm) {
    base_speed <- 0.1
  } else {
    base_speed <- runif(1, 0.8, 3)   # m/s
  }
  theta <- runif(1, 0, 2 * pi)       # radians
  
  # Base components
  u_mean <- base_speed * cos(theta)
  v_mean <- base_speed * sin(theta)
  
  # Generate correlated deviations in *direction and magnitude*
  # Using variogram to simulate smooth spatial fields
  gstat_u <- gstat(formula = z ~ 1, locations = ~x + y,
                   dummy = TRUE, beta = 0,
                   model = vgm(psill = base_speed * 0.05, range = 0.2, model = "Exp"),
                   nmax = 20)
  gstat_v <- gstat(formula = z ~ 1, locations = ~x + y,
                   dummy = TRUE, beta = 0,
                   model = vgm(psill = base_speed * 0.05, range = 0.2, model = "Exp"),
                   nmax = 20)
  
  u_noise <- predict(gstat_u, grid, nsim = 1)$sim1
  v_noise <- predict(gstat_v, grid, nsim = 1)$sim1
  
  # Combine base + smooth noise
  u <- matrix(u_mean + u_noise, nrow = nrow, ncol = ncol)
  v <- matrix(v_mean + v_noise, nrow = nrow, ncol = ncol)
  
  # Normalize local vectors so wind speed stays realistic
  wind_speed <- sqrt(u^2 + v^2)
  scale_factor <- pmax(0.2, wind_speed / mean(wind_speed))
  u <- u / scale_factor
  v <- v / scale_factor
  
  list(u = u, v = v, speed = sqrt(u^2 + v^2), direction = atan2(v, u))
}

set.seed(165495)

# Make the u and v wind fields
# -----------------------------
# 1. Wind field: easterly stronger in south,
#  northern winds stronger in west
# -----------------------------
for(k in 1:n_landscapes){

nrow_land <- nrow(sim_list$landscape[[k]])
ncol_land <- ncol(sim_list$landscape[[k]])

wind_speed <- generate_wind_field(
  nrow_land,
  ncol_land,
  calm = k == 1
)

u_mat <- wind_speed$u
v_mat <- wind_speed$v


wind_df <- expand.grid(row = 1:nrow(u_mat), col = 1:ncol(u_mat)) %>%
  mutate(
    id = row_number(),
    u = as.vector(u_mat),
    v = as.vector(v_mat),
    mag = sqrt(u^2 + v^2),
    angle = atan2(v, u)  # angle in radians,
  ) |> 
  mutate(
    xend = col + u * 0.5,
    yend = row + v * 0.5
  )

wind_df$z <- as.numeric(sim_list$landscape[[k]])
sim_list$wind_df[[k]] <- wind_df
sim_list$u_mat[[k]] <- u_mat
sim_list$v_mat[[k]] <- v_mat
}

# get range of magnitudes
mag <- sapply(
  sim_list$wind_df,
  function(x){
    range(x$mag)
  }
)

for(k in 1:n_landscapes){

sim_list$plot2[[k]] <- ggplot(sim_list$wind_df[[k]], aes(col, row)) +
  geom_tile(aes(fill = mag)) +          # optional: color by magnitude
  geom_segment(aes(xend = xend, yend = yend),
               arrow = arrow(length = unit(0.2, "cm")),
               color = "black") +
  scale_fill_viridis_c(option = "plasma", limits = c(0, max(mag))) +
  coord_fixed() +
  theme_minimal() +
  ggtitle("Wind Vectors")

}
sim_list$plot2[[1]]
sim_list$plot2[[2]]
sim_list$plot2[[3]]
sim_list$plot2[[4]]

# -----------------------------
# 3. Adding blur
# -----------------------------

wind_df$u <- wind_df$u / max(wind_df$u)
wind_df$v <- wind_df$v / max(wind_df$v)
# setting focal prob to three. Why?
# The idea here is we need a probability of staying
#  local. What should that be? The probability you stay
#  if we assume no wind at all (but assume northward bias)
#  would be

#p_stay <- exp(b_stay) / (
#  exp(b_stay) + 3 * exp(1) + 2* exp(0) + 3*exp(-1)
#)

# so let's set p_stay to 0.7, and the solve for b_stay
#0.7 = exp(x) / (exp(x) + 11.25848)

# x = 30.6946. We then log it and we are good to go! 

non_focal_intercept <- -1.0
alpha_wind <- 0.5     # effect of wind
alpha_north <- 0.75  # effect of northward bias

# Assuming coords df has row, col for each cell
wind_df$flow_x <- alpha_wind * scale(wind_df$u)
wind_df$flow_y <- alpha_wind * scale(wind_df$v)  # northward is positive y
wind_df$nf_int <- non_focal_intercept


compute_probs <- function(
    cell_index,
    fn = focal_neighbors,
    w = wind_df
) {
  neighbors <- fn[cell_index,]
  idx <-  neighbors[1]
  fx <- w$flow_x[idx]
  fy <- w$flow_y[idx]
  
  # direction vectors to neighbors
  #dir_vecs <- t(sapply(neighbors, function(n) {
  #  c(
  #    w$col[n] - w$col[idx],  # Δx: positive east
  #    w$row[n] - w$row[idx]   # Δy: positive south (or north, just be consistent)
  #  )
  #}))
  
  # dir_vecs <- t(sapply(neighbors, function(n) {
  #   c(
  #     w$col[n] - w$col[idx],  # Δx: positive east (unchanged)
  #     w$row[idx] - w$row[n]   # Δy: positive north (FIXED)
  #   )
  # }))
  
  
  dir_vecs <- matrix(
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
  )
  
  
  # project flow onto neighbor directions
  scores <- dir_vecs %*% c(fx, fy)
  scores[2:9] <- scores[2:9] + w$nf_int[1]
  scores[2:4] <- scores[3] + alpha_north
  # normalize to get probabilities
  probs <- exp(scores) / sum(exp(scores))
  return(probs)
}

transition_probs <- lapply(
  1:nrow(focal_neighbors),
  function(x){
    compute_probs(x)
  }
)

transition_probs <- matrix(
  unlist(
    transition_probs
  ),
  ncol = 9,
  nrow = nrow(focal_neighbors),
  byrow = TRUE
)
#transition_probs[,1]
row.names(transition_probs) <- focal_neighbors[,1]
# Blur the landscape!
# To do this we need to have a secondary landscape to hold
#  where all the other values go.
holdover <- landscape
holdover[!is.na(holdover)] <- 0
coords$cell_id <- wind_df$id[match(paste(coords$row, coords$col),
                                   paste(wind_df$row, wind_df$col))] 



focal_global_ids <- focal_neighbors[, 1]
# names are the global ids (as strings)
id_to_row <- setNames(seq_len(length(focal_global_ids)),  
                      as.character(focal_global_ids))     

# --- allocate output (compressed, one per kept focal cell) ---
holdover <- numeric(length(focal_global_ids))

# --- main loop: iterate rows of transition_probs / focal_neighbors ---
for (i in seq_along(holdover)) {
  # data.frame with columns incoming_cell (global id) and neighbor_col
  tmp <- incoming_positions[[i]]   
  
  # map incoming global ids -> rows of transition_probs (NA for ghost / removed)
  rows <- id_to_row[as.character(tmp$incoming_cell)]
  rows <- as.integer(rows)         # convert from named vector slice to integer (NAs remain NA)
  
  # keep only contributors that are present in transition_probs
  keep <- which(!is.na(rows))
  if (length(keep) == 0L) {
    holdover[i] <- 0
    next
  }
  
  # source values (use wind_df$z or landscape as global-indexed values)
  n_vals <- wind_df$z[tmp$incoming_cell[keep]]
  n_vals[is.na(n_vals)] <- 0
  
  # probability values: use matrix indexing with cbind(row_index, col_index)
  p_vals <- transition_probs[cbind(rows[keep], tmp$neighbor_col[keep])]
  
  holdover[i] <- sum(n_vals * p_vals)
}

coords$blurred <- as.vector(holdover)

# need to flip the x axis to look correct
p3 <-  ggplot(coords, aes(x = row, y = col, fill = blurred)) +
  geom_raster() +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  scale_x_reverse() +   # row 1 at top
  ggtitle("Blurred Landscape") +
  coord_fixed(expand = FALSE) +
  theme_minimal()

p3
# p1+p2+p3


# 
# ack <- coords$blurred - coords$z
# ack2 <- coords$blurred - to_plot$est
