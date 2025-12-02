##### Very preliminary set of code I'm using to produce final, averaged stopover raster
# will use to troubleshoot, then make this better for final pipeline

# run setup script to install necessary packages
source("code/setup.R")

# folder with .tif scans
nexrad_proc_fold <- "data/nexrad/KLOT/stopover/processed"
# read in peak df
peak_df <- read.csv("data/nexrad/KLOT/stopover/dfs/peak_df.csv")
# folder containing the single shapefile
shp_dir <- "data/urban_bounds/Cook"
shp_file <- list.files(shp_dir, pattern = "\\.shp$", full.names = TRUE)
# mask raster
mask <- st_read("data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter.gpkg")

# need to figure out a way to identify good curves, until then these are manually picked out nights
# keep_ids <- c(13, 26, 29, 30, 37, 44, 46, 48, 49, 54, 55,
#                56, 61, 62, 63, 65, 67, 68, 70, 73, 81, 85,
#                91, 94)
# 
# peak_df <- peak_df[peak_df$samplingperiod %in% keep_ids, ]

peak_files <- peak_df$filename

ras_list <- list()
idx <- 1  # manual counter

for (f in peak_files) {
  
  # skip NA filenames
  if (is.na(f)) {
    message("Skipping NA filename")
    next
  }
  
  # build the path
  tif_path <- file.path(nexrad_proc_fold, paste0(f, ".tif"))
  
  # check if file exists
  if (!file.exists(tif_path)) {
    message("File not found, skipping: ", tif_path)
    next
  }
  
  # read only the eta layer
  r <- rast(tif_path)$eta

  # store it
  ras_list[[idx]] <- r
  idx <- idx + 1
}

ras_stack <- rast(ras_list)

eta_mean <- app(ras_stack, mean, na.rm = TRUE)

# read in shp
cook <- st_read(shp_file)

# crop eta raster
cook_proj <- st_transform(cook, crs(eta_mean))
cook_vect <- vect(cook_proj)
eta_cook <- crop(eta_mean, cook_vect) |> mask(cook_vect)
# crop mask
# reproject cook to match mask
cook_mask_crs <- st_transform(cook, st_crs(mask))
# crop mask to cook county
mask_cook <- st_intersection(mask, cook_mask_crs)
# reproject mask to raster CRS
mask_proj <- st_transform(mask_cook, crs(eta_mean))

# plots
ggplot(mask_cook) +
  geom_sf(aes(fill = clutter), color = NA) +
  scale_fill_viridis_c(option = "magma") +
  theme_minimal() +
  labs(fill = "clutter")

eta_df <- as.data.frame(eta_cook, xy = TRUE)  # keep x/y coords
names(eta_df)[3] <- "eta"                     # rename layer if needed

ggplot(eta_df) +
  geom_raster(aes(x = x, y = y, fill = eta)) +
  scale_fill_viridis_c(option = "magma") +
  coord_equal() +
  theme_minimal()


eta_mean_sub <- eta_cook
eta_mean_sub[eta_mean_sub <= 4000] <- NA
plot(eta_mean_sub)

writeRaster(eta_cook, "data/nexrad/KLOT/stopover/averaged/stopover_cook.tif", overwrite = TRUE)


# #######################################################
# ########### Horton ####################################
# horton <- rast("/Users/mikkojimenez/Library/Mobile Documents/com~apple~CloudDocs/Desktop/csu/phd/projects/urban stopover/urbanstopover_git/urbanstopover/data/stopover_tifs/spring_stopover_2500_v9.tif")
# 
# cook_proj_hort <- st_transform(cook, crs(horton))
# cook_vect_hort <- vect(cook_proj_hort)
# cook_horton <- crop(horton, cook_vect_hort) |> mask(cook_vect_hort)
# 
# plot(cook_horton)

