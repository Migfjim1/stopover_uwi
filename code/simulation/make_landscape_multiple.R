#library(ggplot2)
#library(dplyr)


n_landscapes <- 4

sim_list <- list(
  landscape = vector(
    "list",
    length = n_landscapes
  ),
  coords = vector(
    "list",
    length = n_landscapes
  ),
  focal_neighbors = vector(
    "list",
    length = n_landscapes
  ),
  incoming_positions = vector(
    "list",
    length = n_landscapes
  ),
  plot1 = vector(
    "list",
    length = n_landscapes
  ),
  plot2 = vector(
    "list",
    length = n_landscapes
  ),
  plot3 = vector(
    "list",
    length = n_landscapes
  )
)


n <- 21
x <- seq(1, n)
y <- seq(1, n)

# -----------------------------
# 1. Create smiley face landscape
# -----------------------------

cx <- n/2
cy <- n/2
r_face <- n/2 - 1
offset <- 2
mouth_positions <- list(
  list(cx, cy - offset, "down"),  # bottom
  list(cx - offset, cy, "left"),  # left
  list(cx, cy + offset, "up"),    # top
  list(cx + offset, cy, "right")  # right
)

for(k in 1:n_landscapes){

landscape <- matrix(5, n, n)


# Face outline
for(i in 1:n){
  for(j in 1:n){
    if((i - cx)^2 + (j - cy)^2 <= r_face^2){
      landscape[i,j] <- 10
    }
  }
}

# Eyes
eye_r <- 2
tmp_k <- rep(1:4, n_landscapes / 4)[k]
eye1 <- c(cx - c(4,-4,-4,4)[tmp_k], cy + c(4,4,-4,-4)[tmp_k])
eye2 <- c(cx + c(4,4,-4,-4)[tmp_k], cy + c(4,-4,-4,4)[tmp_k])
for(eye in list(eye1, eye2)){
  for(i in 1:n){
    for(j in 1:n){
      if((i - eye[1])^2 + (j - eye[2])^2 <= eye_r^2){
        landscape[i,j] <- 30
      }
    }
  }
}

# Mouth (arc)
mouth_cx <- mouth_positions[[tmp_k]][[1]]
mouth_cy <- mouth_positions[[tmp_k]][[2]]
mouth_r <- 5
orient <- mouth_positions[[tmp_k]][[3]]

for (i in 1:n) {
  for (j in 1:n) {
    d2 <- (i - mouth_cx)^2 + (j - mouth_cy)^2
    if (d2 <= mouth_r^2) {
      if (
        (orient == "down"  && j < mouth_cy) ||
        (orient == "up"    && j > mouth_cy) ||
        (orient == "left"  && i < mouth_cx) ||
        (orient == "right" && i > mouth_cx)
      ) {
        landscape[i, j] <- 20
      }
    }
  }
}

sim_list$landscape[[k]] <- landscape[-c(ncol(landscape)),]

}
# -----------------------------
# 2. Add ghost border FIRST
# -----------------------------
ghost_border <- function(x){
  x <- cbind(NA, x, NA)
  x <- rbind(NA, x, NA)
  x
}

sim_list$landscape <- lapply(
  sim_list$landscape,
  ghost_border
)

for(k in 1:n_landscapes){

landscape <- sim_list$landscape[[k]]
coords <- which(!is.na(landscape)|is.na(landscape), arr.ind = TRUE)

# -----------------------------
# 3. Build focal neighbors (index-based)
# -----------------------------
get_focal_neighbors <- function(mat) {
  coords <- which(!is.na(mat)|is.na(mat), arr.ind = TRUE)
  n <- nrow(coords)
  focal_neighbors <- matrix(NA, nrow = n, ncol = 9)
  
  for (i in 1:n) {
    x <- coords[i, 1]
    y <- coords[i, 2]
    neigh <- expand.grid(dx = -1:1, dy = -1:1)
    neigh_x <- x + neigh$dx
    neigh_y <- y + neigh$dy
    
    ids <- match(
      paste(neigh_x, neigh_y),
      paste(coords[, 1], coords[, 2])
    )
    center_index <- which(neigh$dx == 0 & neigh$dy == 0)
    ids <- c(ids[center_index], ids[-center_index])
    focal_neighbors[i,1:length(ids[!is.na(ids)])] <- ids[!is.na(ids)]
  }
  return(focal_neighbors)
}

focal_neighbors <- get_focal_neighbors(landscape)
sim_list$focal_neighbors[[k]] <- focal_neighbors

n_neighbors <- rowSums(!is.na(focal_neighbors))

coords <- data.frame(coords)

coords$nn <- n_neighbors


# ggplot(coords, aes(x = row, y = col, fill = nn)) +
#   geom_tile(color = "white") +
#   scale_fill_viridis_c(option = "plasma", na.value = "grey80") +
#   coord_fixed() +
#   theme_minimal() +
#   labs(title = "Number of Neighbors per Cell",
#        x = "Column", y = "Row")

# -----------------------------
# 4. Filter out cells with missing neighbors
# -----------------------------
# keep <- apply(!is.na(focal_neighbors), 1, all)
# focal_neighbors <- focal_neighbors[keep, , drop = FALSE]
# coords <- coords[keep, , drop = FALSE]

# -----------------------------
# 5. Build incoming neighbors
# -----------------------------
incoming_neighbors <- matrix(NA, nrow = nrow(focal_neighbors), ncol = 8)
for (j in 2:9) { # skip focal (col 1)
  incoming_neighbors[, j-1] <- focal_neighbors[, j]
}

# Initialize list to hold the positions
incoming_positions <- vector("list", nrow(focal_neighbors))

for (f in seq_len(nrow(focal_neighbors))) {
  # focal cell ID
  focal_id <- focal_neighbors[f, 1]
  
  # find all cells that have focal_id in their focal_neighbors row
  incoming_ids <- which(apply(focal_neighbors, 1, function(x) focal_id %in% x))
  
  # For each incoming cell, find which column contributes
  positions <- sapply(incoming_ids, function(in_id) {
    which(focal_neighbors[in_id, ] == focal_id)
  })
  
  # Store as a data frame: incoming cell ID + column contributing to focal_id
  incoming_positions[[f]] <- data.frame(
    incoming_cell = incoming_ids,
    neighbor_col = positions
  )
  incoming_positions[[f]] <- incoming_positions[[f]][
    order(incoming_positions[[f]]$neighbor_col),
  ]
}


# now we just need to drop the cells that don't have 8 focal
#  neighbors
to_go <- apply(
  focal_neighbors,
  1,
  function(x){
    sum(is.na(x))>0
  }
)

focal_neighbors <- focal_neighbors[-which(to_go),]
incoming_neighbors <- incoming_neighbors[-which(to_go),]
incoming_positions <- incoming_positions[-which(to_go)]
coords <- coords[-which(to_go),]
coords$z <- landscape[focal_neighbors[,1]]

sim_list$focal_neighbors[[k]] <- focal_neighbors
sim_list$coords[[k]] <- coords
sim_list$incoming_positions[[k]] <- incoming_positions
# get the landscape in a way we can plot / manipulate



sim_list$plot1[[k]] <- ggplot(coords, aes(row, col, fill = z)) +
  geom_tile(color = NA) +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  ggtitle("Original Smiley Landscape") +
  coord_fixed(expand = FALSE) +
  theme_minimal()

}


rm(cx, cy, d2, eye, eye_r, eye1, eye2, i, j, mouth_cx, mouth_cy,
   r_face, mouth_r,f, focal_id, incoming_ids,
   n, positions,n_neighbors, to_go, x, y, mouth_positions,
   offset, orient, focal_neighbors, incoming_positions,
   incoming_neighbors, coords, landscape, k)
