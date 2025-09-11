
# make the smiley landscape and get the
#  appropriate indexing vectors.
source("./code/simulation/make_landscape.R")


# Make the u and v wind fields
# -----------------------------
# 1. Wind field: easterly stronger in south,
#  northern winds stronger in west
# -----------------------------

nrow_land <- nrow(landscape)
ncol_land <- ncol(landscape)

# Stronger easterly in the south
u_mat <- matrix(
  rep(seq(
    0.1,
    2.5,
    length.out = ncol_land
  ),
  each = nrow_land),
  nrow = nrow_land,
  ncol = ncol_land,
  byrow = TRUE
)
v_mat <- matrix(
  rep(seq(
    0.1,
    2.5,
    length.out = ncol_land
  ),
  each = nrow_land),
  nrow = nrow_land,
  ncol = ncol_land
)


# Stronger northerly on the western side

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

wind_df$z <- as.numeric(landscape)

ggplot(wind_df, aes(col, row)) +
  geom_tile(aes(fill = mag)) +          # optional: color by magnitude
  geom_segment(aes(xend = xend, yend = yend),
               arrow = arrow(length = unit(0.2, "cm")),
               color = "black") +
  scale_fill_viridis_c(option = "plasma") +
  coord_fixed() +
  theme_minimal() +
  ggtitle("Wind Vectors")

# -----------------------------
# 3. Adding blur
# -----------------------------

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

focal_prob <- 3.268
alpha_wind <- 1     # effect of wind
alpha_north <- 0.75  # effect of northward bias

# Assuming coords df has row, col for each cell
wind_df$flow_x <- alpha_wind * wind_df$u
wind_df$flow_y <- alpha_wind * wind_df$v + alpha_north  # northward is positive y
wind_df$focal_prob <- focal_prob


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
  dir_vecs <- t(sapply(neighbors, function(n) {
    c( w$row[n] -w$row[idx], 
       w$col[idx] -  w$col[n] )
  }))
  
  # project flow onto neighbor directions
  scores <- pmax(0, dir_vecs %*% c(fx, fy))
  scores[1] <- wind_df$focal_prob[idx]
  scores[7:9] <- scores[7:9] - 1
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

row.names(transition_probs) <- focal_neighbors[,1]
# Blue the landscape!
# To do this we need to have a secondary landscape to hold
#  where all the other values go.
holdover <- landscape
holdover[!is.na(holdover)] <- 0
coords$cell_id <- wind_df$id[match(paste(coords$row, coords$col),
                                   paste(wind_df$row, wind_df$col))] 
id_to_row <-cbind(
  seq_len(nrow(coords)),
  coords$cell_id
)

colnames(id_to_row) <- c("transition", "landscape")

holdover <- numeric(nrow(coords))  # initialize output

for (i in seq_len(nrow(transition_probs))) {
  tmp_idx <- incoming_positions[[i]]
  # 24:483 is all the interiors in this example.
  #  will need to modify later.
  focal_neighbors[which(focal_neighbors[,1] %in% tmp_idx[,1]),]
  transition_locs <- as.matrix(
    wind_df[which(wind_df$id %in% tmp_idx[,1]),1:3]
  )
  # Extract values for contributing cells
  n_vals <- landscape[tmp_idx$incoming_cell]
  if(any(is.na(n_vals))){
    n_vals[is.na(n_vals)] <- 0  
  }
  
  
  p_vals <- transition_probs[transition_locs]
  
  holdover[i] <- sum(n_vals * p_vals)
}

for(i in 1:nrow(transition_probs)){
  tmp_idx <- as.matrix(incoming_positions[[i]])
  
  n_vals <- landscape[tmp_idx[,1]]
  if(any(is.na(n_vals))){
    n_vals[is.na(n_vals)] <- 0   
  }
  p_vals <- transition_probs[tmp_idx]
  holdover[wind_df$id] <- sum(n_vals * p_vals)
  
}



land_blur <- softmax_blur(landscape, u_field, v_field, beta = c(0,0.5,0.5), scale_factor = 10)

# -----------------------------
# 4. Prepare for plotting
# -----------------------------

df_blur <- coords; df_blur$z <- as.vector(land_blur)
df_wind <- coords; df_wind$u <- as.vector(u_field); df_wind$v <- as.vector(v_field)

# -----------------------------
# 5. Plots
# -----------------------------
p1 <- ggplot(df_land, aes(x, y, fill = z)) +
  geom_tile(color = NA) +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  ggtitle("Original Smiley Landscape") +
  coord_fixed() +
  theme_minimal()

p2 <- ggplot(df_wind, aes(x, y)) +
  geom_tile(fill = "white") +
  geom_segment(aes(xend = x + u, yend = y + v),
               arrow = arrow(length = unit(0.15, "cm")),
               color = "red") +
  ggtitle("Wind Field with Spring Bias") +
  coord_fixed() +
  theme_minimal()

p3 <- ggplot(df_blur, aes(x, y, fill = z)) +
  geom_tile(color = NA) +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  ggtitle("Blurred by Wind + Spring Bias (Softmax Multinomial)") +
  coord_fixed() +
  theme_minimal()

# Display plots
p1+ p2+ p3