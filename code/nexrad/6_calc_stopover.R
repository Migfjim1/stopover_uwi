##### Very preliminary set of code I'm using to produce final, averaged stopover raster
# will use to troubleshoot, then make this better for final pipeline

# run setup script to install necessary packages
source("code/setup.R")

# folder with .tif scans
nexrad_proc_fold <- "/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/processed/2015/spring"
# read in peak df
peak_df <- read.csv("/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/dfs/peak_df_2015.csv")
# folder containing the single shapefile
shp_dir <- "data/urban_bounds/Cook"
shp_file <- list.files(shp_dir, pattern = "\\.shp$", full.names = TRUE)
# mask raster
mask <- st_read("/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_2015.gpkg")# read in data
radar_meta <- read.csv("/Volumes/malort1/stopover_uwi/data/nexrad_site_list_with_utm.csv") # read in radar metadata

# TEMPORARY SEASON BREAK
peak_sp <- peak_df %>% 
  filter(season == "spring")

peak_fa <- peak_df %>% 
  filter(season == "fall")
 
# # need to figure out a way to identify good curves, until then these are manually picked out nights
keep_ids <- c(10, 12, 23, 24, 26, 27, 28, 31,
              32, 34, 35, 40, 43, 44, 45, 49,
              51, 52, 53, 54, 56, 57, 58, 60,
              62, 63, 64, 66, 67, 68, 69, 70,
              75, 76, 77, 78, 82, 85, 88)

peak_sp <- peak_sp[peak_sp$samplingperiod %in% keep_ids, ]
 
peak_files <- peak_sp$filename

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

# # trying idea where I weight the avg by overall scan density
# weights <- peak_sp$median_eta[match(peak_files, peak_sp$filename)]
# # multiply each layer by its weight
# weighted_stack <- ras_stack * weights
# # sum across layers
# num <- sum(weighted_stack, na.rm = TRUE)
# # divide by total weight
# den <- sum(weights, na.rm = TRUE)
# eta_mean <- num / den

################ CHANGE TO TIGER BOUNDS ################ 
# read in shp
radar_meta <- read.csv("/Volumes/malort1/stopover_uwi/data/nexrad_site_list_with_utm.csv") # read in radar metadata
tig_bound <- vect("/Volumes/malort1/stopover_uwi/data/city_bounds/tl_2025_us_uac20.shp")
city_id <-16264
tig_bound <- tig_bound[tig_bound$GEOID20 == city_id, ]
tig_bound <- st_as_sf(tig_bound)
tig_bound <- st_transform(tig_bound, st_crs(mask))
tig_bound <- st_geometry(tig_bound)
#clip mask to tig_bound
mask <- st_intersection(mask, tig_bound)
# make mask a vector
mask_v <- vect(mask)

# mask to tiger
eta_chi <- crop(eta_mean, mask_v) |> mask(mask_v)
plot(eta_chi)
################ MAKE CLUTTER NA ################ 
# rasterize polygon fields to raster grid
clutter_r <- rasterize(mask_v, eta_chi, field="clutter")
pblock_r  <- rasterize(mask_v, eta_chi, field="pblock")
# combine with the original scan stack
eta_chi <- c(eta_chi, clutter_r, pblock_r)
names(eta_chi) <- c("eta", "clutter", "pblock")
# create eta_masked layer
eta_masked <- eta_chi[["eta"]]              
eta_masked <- ifel(eta_chi[["clutter"]] == 1, NA, eta_masked)
# combine all layers
eta_chi2 <- c(eta_chi, eta_masked)
#names(eta_chi) <- c("eta", "rcf", "clutter", "pblock", "eta_chi")
plot(eta_chi2)

writeRaster(eta_chi2, "/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/averaged/stopover_cook_sp.tif", overwrite = TRUE)

# #######################################################
# # ########### Horton ####################################
# horton <- rast("/Users/mjimenez/Library/Mobile Documents/com~apple~CloudDocs/Desktop/csu/phd/projects/urban stopover/urbanstopover_git/urbanstopover/data/stopover_tifs/spring_stopover_2500_v9.tif")
# 
# cook_proj_hort <- st_transform(cook, crs(horton))
# cook_vect_hort <- vect(cook_proj_hort)
# cook_horton <- crop(horton, cook_vect_hort) |> mask(cook_vect_hort)
# 
# plot(cook_horton)

