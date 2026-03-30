# run setup script to install necessary packages
source("code/setup.R")

# set szns for loop
seasons <- c("spring", "fall")

# one time env sets
base_dir <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/processed" # base dir
mask <- st_read("/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_quantiles.gpkg") # clutter/blockage mask
tig_bound <- vect("/Volumes/malort2/stopover_uwi/data/city_bounds/tl_2025_us_uac20.shp") # tiger boundaries

# clip mask to tiger boundary
city_id <- 16264

tig_bound <- tig_bound[tig_bound$GEOID20 == city_id, ]
tig_bound <- st_as_sf(tig_bound)
tig_bound <- st_transform(tig_bound, st_crs(mask))
tig_bound <- st_geometry(tig_bound)

mask <- st_intersection(mask, tig_bound)

# make mask a vector
mask_v <- vect(mask)

for (season in seasons) {
  
  # set a recursive processed folder only for specific season
  nexrad_proc_fold <- list.dirs(base_dir, recursive = TRUE, full.names = TRUE)
  nexrad_proc_fold_season <- nexrad_proc_fold[
    grepl(paste0("/", season, "$"), nexrad_proc_fold)
  ]
  
  # read in peak df
  peak_df <- read.csv(
    file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/dfs",
      season,
      "peak",
      paste0("peak_df_", season, ".csv")
    )
  )
  
  peak_files <- peak_df$filename[peak_df$curve == "good"]
  
  ras_list <- list()
  idx <- 1
  
  for (f in peak_files) {
    
    # skip NA filenames
    if (is.na(f)) {
      next
    }
    
    # extract year from filename
    yr <- substr(f, 5, 8)
    
    # build the path
    tif_path <- file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/processed",
      yr,
      season,
      paste0(f, ".tif")
    )
    
    # check if file exists
    if (!file.exists(tif_path)) {
      next
    }
    
    # read raster
    r <- rast(tif_path)
    
    eta <- r$eta_sum
    rcf <- r$rcf
    
    r_masked <- mask(eta, rcf == 1, maskvalues = 0)
    
    ras_list[[idx]] <- r_masked
    idx <- idx + 1
  }
  
  ras_stack <- rast(ras_list)
  
  eta_mean <- app(ras_stack, mean, na.rm = TRUE)
  
  # mask to tiger
  eta_chi <- crop(eta_mean, mask_v) |> mask(mask_v)
  
  ################ MAKE CLUTTER NA ################
  
  clutter_r <- rasterize(mask_v, eta_chi, field = "clutter")
  pblock_r  <- rasterize(mask_v, eta_chi, field = "pblock")
  
  eta_chi <- c(eta_chi, clutter_r, pblock_r)
  names(eta_chi) <- c("eta", "clutter", "pblock")
  
  eta_masked <- eta_chi[["eta"]]
  eta_masked <- ifel(eta_chi[["clutter"]] == 1, NA, eta_masked)
  
  eta_chi2 <- c(eta_chi, eta_masked)
  names(eta_chi2) <- c("eta", "clutter", "blockage", "eta_masked")
  
  writeRaster(
    eta_chi2,
    file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/averaged",
      paste0("stopover_cook_", season, ".tif")
    ),
    overwrite = TRUE
  )
}
