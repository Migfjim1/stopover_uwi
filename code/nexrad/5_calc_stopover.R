source("code/setup.R")

################################## parameters to set ##################################
# radar
radar <- "KDTX"

# set seasons
seasons <- c("spring", "fall")
base_dir <- file.path("/Volumes/malort2/stopover_uwi/data/nexrad", radar, "stopover/processed")

# --- mask base directory ---
mask_dir <- file.path("/Volumes/malort2/stopover_uwi/data/nexrad", radar, "clutter/masks")

##########################################################################################

for (season in seasons) {
  
  peak_df <- read.csv(
    file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad", radar, "stopover/dfs",
      season,
      # "peak",
      paste0("peak_df_", season, ".csv")
    )
  )
  
  peak_files <- peak_df$filename[peak_df$curve == "good"]
  
  ras_list <- list()
  idx <- 1
  
  for (f in peak_files) {
    
    if (is.na(f)) next
    
    yr <- substr(f, 5, 8)
    
    tif_path <- file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad", radar, "stopover/processed",
      yr,
      season,
      paste0(f, ".tif")
    )
    
    if (!file.exists(tif_path)) next
    
    r <- rast(tif_path)
    
    eta <- r$eta_sum
    rcf <- r$rcf
    
    r_masked <- mask(eta, rcf == 1, maskvalues = 0)
    
    ras_list[[idx]] <- r_masked
    idx <- idx + 1
  }
  
  ras_stack <- rast(ras_list)
  eta_mean  <- app(ras_stack, mean, na.rm = TRUE)
  
  # load mask to crop to
  mask_v <- vect(file.path(mask_dir, paste0(radar, "_100km_super_grid_clutter_clipped.gpkg")))
  
  eta_chi <- crop(eta_mean, mask_v) |> mask(mask_v)
  
  clutter_r <- rasterize(mask_v, eta_chi, field = "clutter")
  pblock_r  <- rasterize(mask_v, eta_chi, field = "pblock")
  
  eta_chi        <- c(eta_chi, clutter_r, pblock_r)
  names(eta_chi) <- c("eta", "clutter", "pblock")
  
  eta_masked <- eta_chi[["eta"]]
  eta_masked <- ifel(eta_chi[["clutter"]] == 1, NA, eta_masked)
  
  eta_chi2        <- c(eta_chi, eta_masked)
  names(eta_chi2) <- c("eta", "clutter", "blockage", "eta_masked")
  
  out_dir <- file.path(
    "/Volumes/malort2/stopover_uwi/data/nexrad", radar, "stopover/averaged"
  )
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  writeRaster(
    eta_chi2,
    file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad", radar, "stopover/averaged",
      paste0("stopover_", radar,"_", season, ".tif")
    ),
    overwrite = TRUE
  )
}
out_dir <- file.path(
  "/Volumes/malort2/stopover_uwi/data/nexrad", radar, "stopover/averaged"
)