source("code/setup.R")
################################## parameters to set ##################################
# radar
radar <- "KLOT"
# set seasons
seasons <- c("spring", "fall")
base_dir <- file.path("/Volumes/malort2/stopover_uwi/data/nexrad", radar)
##########################################################################################
for (season in seasons) {
  
  peak_df <- read.csv(
    file.path(
      base_dir, "stopover/dfs",
      season,
      paste0("peak_df_", season, ".csv")
    )
  )
  
  peak_files <- peak_df$filename[peak_df$curve == "good"]
  
  # load mask to crop to (moved outside inner loop since it's constant)
  mask_v <- vect(file.path(base_dir, "clutter/masks", paste0(radar, "_100km_super_grid_clutter_clipped.gpkg")))
  
  out_dir <- file.path(base_dir, "stopover/peak_scans", season)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (f in peak_files) {
    
    if (is.na(f)) next
    
    yr <- substr(f, 5, 8)
    
    tif_path <- file.path(
      base_dir, "stopover/processed",
      yr,
      season,
      paste0(f, ".tif")
    )
    
    if (!file.exists(tif_path)) next
    
    r <- rast(tif_path)
    
    eta  <- r$eta_sum
    rcf  <- r$rcf
    estv <- r$estv
    
    r_masked <- mask(eta, (rcf != -99) & (estv != -99), maskvalues = FALSE)
    
    # crop and mask to vector extent
    eta_chi <- crop(r_masked, mask_v) |> mask(mask_v)
    
    clutter_r <- rasterize(mask_v, eta_chi, field = "clutter")
    pblock_r  <- rasterize(mask_v, eta_chi, field = "pblock")
    
    eta_chi        <- c(eta_chi, clutter_r, pblock_r)
    names(eta_chi) <- c("eta", "clutter", "pblock")
    
    eta_masked <- eta_chi[["eta"]]
    eta_masked <- ifel(eta_chi[["clutter"]] == -99, NA, eta_masked)
    
    eta_chi2        <- c(eta_chi, eta_masked)
    names(eta_chi2) <- c("eta", "clutter", "blockage", "eta_masked")
    
    writeRaster(
      eta_chi2,
      file.path(out_dir, paste0(f, ".tif")),
      overwrite = TRUE
    )
  }
}