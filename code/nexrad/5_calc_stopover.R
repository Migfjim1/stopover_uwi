source("code/setup.R")

# set seasons
seasons <- c("spring", "fall")

base_dir <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/processed"

# --- year-specific clipped masks ---
clipmask_path_2019 <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_quantiles_2019_clipped.gpkg"
clipmask_path_2020 <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_quantiles_2020_clipped.gpkg"

for (season in seasons) {
  
  peak_df <- read.csv(
    file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/dfs",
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
      "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/processed",
      yr,
      season,
      paste0(f, ".tif")
    )
    
    if (!file.exists(tif_path)) next
    
    # load the correct year's mask
    mask_v <- vect(if (yr == "2019") clipmask_path_2019 else clipmask_path_2020)
    
    r <- rast(tif_path)
    
    eta <- r$eta_sum
    rcf <- r$rcf
    
    r_masked <- mask(eta, rcf == 1, maskvalues = 0)
    
    ras_list[[idx]] <- r_masked
    idx <- idx + 1
  }
  
  ras_stack <- rast(ras_list)
  eta_mean  <- app(ras_stack, mean, na.rm = TRUE)
  
  # for the final crop/mask and clutter rasterization, use 2019 mask as reference
  # (or whichever year is dominant — both are clipped to the same city boundary)
  # if your stack spans both years you may want to pick one; here we use 2019 as default
  # adjust if needed
  mask_v_final <- vect(clipmask_path_2019)
  
  eta_chi <- crop(eta_mean, mask_v_final) |> mask(mask_v_final)
  
  clutter_r <- rasterize(mask_v_final, eta_chi, field = "clutter")
  pblock_r  <- rasterize(mask_v_final, eta_chi, field = "pblock")
  
  eta_chi        <- c(eta_chi, clutter_r, pblock_r)
  names(eta_chi) <- c("eta", "clutter", "pblock")
  
  eta_masked <- eta_chi[["eta"]]
  eta_masked <- ifel(eta_chi[["clutter"]] == 1, NA, eta_masked)
  
  eta_chi2        <- c(eta_chi, eta_masked)
  names(eta_chi2) <- c("eta", "clutter", "blockage", "eta_masked")
  
  out_dir <- file.path(
    "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/averaged"
  )
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  writeRaster(
    eta_chi2,
    file.path(
      "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/averaged",
      paste0("stopover_cook_", season, ".tif")
    ),
    overwrite = TRUE
  )
}

out_dir <- file.path(
  "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/averaged"
)