library(future)
library(furrr)
library(terra)
library(sf)

source("code/setup.R")

base_dir <- "/Volumes/malort2/stopover_uwi/data"
out_dir  <- file.path(base_dir, "nexrad/KLOT/stopover/dfs")
radar_meta <- read.csv(file.path(base_dir, "nexrad_site_list_with_utm.csv"))

years   <- c("2019", "2020", "2021", "2022", "2023")
seasons <- c("spring", "fall")

# set number of cores 
n_workers <- parallel::detectCores() - 15
plan(multisession, workers = n_workers)

process_file <- function(s, radar_meta) {
  
  mask   <- st_read("/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_quantiles.gpkg")
  mask_v <- vect(mask)
  
  filename <- sub("\\.tif$", "", basename(s))
  
  scan      <- rast(s)
  scan_crop <- crop(scan, mask_v)
  scan_crop <- mask(scan_crop, mask_v)
  
  clutter_r <- rasterize(mask_v, scan_crop, field = "clutter")
  pblock_r  <- rasterize(mask_v, scan_crop, field = "pblock")
  
  scan_crop        <- c(scan_crop, clutter_r, pblock_r)
  names(scan_crop) <- c("eta", "rcf", "clutter", "pblock")
  
  eta_masked        <- scan_crop[["eta"]]
  eta_masked        <- ifel(scan_crop[["clutter"]] == 1, NA, eta_masked)
  scan_crop         <- c(scan_crop, eta_masked)
  names(scan_crop)  <- c("eta", "rcf", "clutter", "pblock", "eta_masked")
  
  datetime <- as.POSIXct(
    paste0(substr(filename, 5, 12), substr(filename, 14, 19)),
    format = "%Y%m%d%H%M%S",
    tz = "UTC"
  )
  
  date <- as.Date(datetime)
  site <- substr(filename, 2, 4)
  
  radar_loc <- subset(radar_meta, SITE == site)
  lat <- radar_loc$LATITUDE_N
  lon <- radar_loc$LONGITUDE_W
  
  sunset_time  <- sunset(date - 1, lon, lat, tz = "UTC", force_tz = TRUE)
  sunrise_time <- sunrise(date,     lon, lat, tz = "UTC", force_tz = TRUE)
  
  hour_after_sunset <- as.numeric(difftime(datetime, sunset_time, units = "hours"))
  
  df              <- as.data.frame(scan_crop)
  max_pixels      <- length(df$eta)
  pixels_not_rain <- sum(df$clutter != 1, na.rm = TRUE)
  mean_eta        <- mean(df$eta_masked,   na.rm = TRUE)
  median_eta      <- median(df$eta_masked, na.rm = TRUE)
  
  data.frame(
    filename          = filename,
    datetime          = datetime,
    mean_eta          = mean_eta,
    median_eta        = median_eta,
    max_pixels        = max_pixels,
    pixels_not_rain   = pixels_not_rain,
    sunset            = sunset_time,
    sunrise           = sunrise_time,
    hour_after_sunset = hour_after_sunset
  )
}

for (y in years) {
  for (season in seasons) {
    
    season_dir <- file.path(base_dir, paste0("nexrad/KLOT/stopover/processed/", y, "/", season))
    loop_files <- list.files(season_dir, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
    
    if (length(loop_files) == 0) {
      message("No files for ", y, " ", season)
      next
    }
    
    out_season_dir <- file.path(out_dir, season)
    dir.create(out_season_dir, recursive = TRUE, showWarnings = FALSE)
    
    # parallelize over files within each season
    gam_df <- future_map_dfr(
      loop_files,
      process_file,
      radar_meta = radar_meta,
      .options   = furrr_options(seed = TRUE)
    )
    
    write.csv(
      gam_df,
      file.path(out_season_dir, paste0("gam_df_", y, ".csv")),
      row.names = FALSE
    )
    
    message("Finished ", y, " ", season)
  }
}

plan(sequential)  # reset after done