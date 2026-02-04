##### Very preliminary set of code I'm using to produce final, averaged stopover raster
# will use to troubleshoot, then make this better for final pipeline

# run setup script to install necessary packages
source("code/setup.R")

# folder with .tif scans
nexrad_proc_fold <- "/Volumes/Expansion/stopover_uwi/data/nexrad/KLOT/stopover/processed/2015/fall"
# read in peak df
peak_df <- read.csv("/Volumes/Expansion/stopover_uwi/data/nexrad/KLOT/stopover/dfs/peak_df_2015.csv")
# folder containing the single shapefile
shp_dir <- "data/urban_bounds/Cook"
shp_file <- list.files(shp_dir, pattern = "\\.shp$", full.names = TRUE)
# mask raster
mask <- st_read("data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter.gpkg")

# TEMPORARY SEASON BREAK
peak_sp <- peak_df %>% 
  filter(season == "spring")

peak_fa <- peak_df %>% 
  filter(season == "fall")

# need to figure out a way to identify good curves, until then these are manually picked out nights
# keep_ids <- c(13, 26, 29, 30, 37, 44, 46, 48, 49, 54, 55,
#                56, 61, 62, 63, 65, 67, 68, 70, 73, 81, 85,
#                91, 94)
# 
# peak_df <- peak_df[peak_df$samplingperiod %in% keep_ids, ]
# 
peak_files <- peak_fa$filename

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
  r <- rast(tif_path)

  eta <- r$eta_sum
  rcf <- r$rcf
  
  r_masked <- mask(eta, rcf == 1, maskvalues = 0)

  # store it
  ras_list[[idx]] <- r_masked
  idx <- idx + 1
}

ras_stack <- rast(ras_list)

eta_mean <- app(ras_stack, mean, na.rm = TRUE)

################ CHANGE TO TIGER BOUNDS ################ 
# read in shp
tig_bounds <- st_read("/Volumes/Expansion/stopover_uwi/data/city_bounds/tl_2025_us_uac20.shp")
chi_bounds <- tig_bounds %>%
  dplyr::filter(GEOID20 == "16264")

################ CHANGE TO TIGER BOUNDS ################ 

# crop eta raster
chi_bounds <- st_transform(chi_bounds, crs(eta_mean))
chi_vect <- vect(chi_bounds)
eta_cook <- crop(eta_mean, chi_vect) |> mask(chi_vect)

plot(eta_cook)

################ MAKE CLUTTER NA ################ 
# crop mask
# reproject cook to match mask
cook_mask_crs <- st_transform(chi_bounds, st_crs(mask))
# crop mask to cook county
mask_cook <- st_intersection(mask, cook_mask_crs)
# reproject mask to raster CRS
mask_proj <- st_transform(mask_cook, crs(eta_mean))
################ MAKE CLUTTER NA ################ 


writeRaster(eta_cook, "data/nexrad/KLOT/stopover/averaged/stopover_cook.tif", overwrite = TRUE)

# #######################################################
# ########### Horton ####################################
horton <- rast("/Users/mjimenez/Library/Mobile Documents/com~apple~CloudDocs/Desktop/csu/phd/projects/urban stopover/urbanstopover_git/urbanstopover/data/stopover_tifs/spring_stopover_2500_v9.tif")

cook_proj_hort <- st_transform(cook, crs(horton))
cook_vect_hort <- vect(cook_proj_hort)
cook_horton <- crop(horton, cook_vect_hort) |> mask(cook_vect_hort)

plot(cook_horton)

