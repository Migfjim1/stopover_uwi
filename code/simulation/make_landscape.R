#library(ggplot2)
library(dplyr)
#library(viridis)

n <- 21
x <- seq(1, n)
y <- seq(1, n)

# -----------------------------
# 1. Create smiley face landscape
# -----------------------------
landscape <- matrix(5, n, n)
cx <- n/2; cy <- n/2; r_face <- n/2 - 1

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
eye1 <- c(cx - 4, cy + 4)
eye2 <- c(cx + 4, cy + 4)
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
mouth_r <- 5
mouth_cx <- cx
mouth_cy <- cy - 2
for(i in 1:n){
  for(j in 1:n){
    d2 <- (i - mouth_cx)^2 + (j - mouth_cy)^2
    if(d2 <= mouth_r^2 && j < mouth_cy){
      landscape[i,j] <- 20
    }
  }
}

landscape <- landscape[-c(ncol(landscape)),]

# -----------------------------
# 2. Add ghost border FIRST
# -----------------------------
landscape <- cbind(NA, landscape, NA)
landscape <- rbind(NA, landscape, NA)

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

n_neighbors <- rowSums(!is.na(focal_neighbors))

coords <- data.frame(coords)

coords$nn <- n_neighbors

# ggplot(coords, aes(x = col, y = row, fill = nn)) +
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
# get the landscape in a way we can plot / manipulate



p1 <- ggplot(coords, aes(row, col, fill = z)) +
  geom_tile(color = NA) +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  ggtitle("Original Smiley Landscape") +
  coord_fixed(expand = FALSE) +
  theme_minimal()
p1

coords$col2 <- as.numeric(factor(coords$col, levels = sort(unique(coords$col))))
coords$row2 <- as.numeric(factor(coords$row, levels = sort(unique(coords$row))))

ggplot(coords, aes(x = col2, y = row2, fill = z)) +
  geom_tile(color = NA) +
  scale_fill_viridis_c(option = "plasma", name = "Value") +
  scale_y_reverse() +           # flip to match matrix orientation
  coord_fixed() +
  theme_minimal() +
  ggtitle("Smiley Landscape (fixed)")

rm(cx, cy, d2, eye, eye_r, eye1, eye2, i, j, mouth_cx, mouth_cy,
   r_face, mouth_r,f, focal_id, incoming_ids,
   n, positions,n_neighbors, to_go, x, y)
