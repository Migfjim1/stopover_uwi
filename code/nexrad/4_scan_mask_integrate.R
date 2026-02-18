# run setup script to install necessary packages
source("code/setup.R")

# set base directory
base_dir <- "/Volumes/malort1/stopover_uwi/data"
# set output dir
out_dir <- file.path(base_dir, "nexrad/KLOT/stopover/dfs")
# read in radar metadata
radar_meta <- read.csv(file.path(base_dir, "nexrad_site_list_with_utm.csv"))
# set year (if doing year by year)
years <- c("2015", "2019", "2023")
seasons <- c("spring", "fall")

for (y in years) {
  for (season in seasons) {
    
    season_dir <- file.path(base_dir,
                            paste0("nexrad/KLOT/stopover/processed/", y, "/", season))
    
    loop_files <- list.files(
      season_dir,
      pattern = "\\.tif$",
      recursive = TRUE,
      full.names = TRUE
    )
    
    # skip empty seasons safely
    if (length(loop_files) == 0) {
      message("No files for ", y, " ", season)
      next
    }
    
    # ensure output directory exists
    out_season_dir <- file.path(out_dir, season)
    dir.create(out_season_dir, recursive = TRUE, showWarnings = FALSE)
    
    mask <- st_read(
      file.path(base_dir,
                paste0("nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_", y, ".gpkg")),
      quiet = TRUE
    )
    
    mask_v <- vect(mask)
    
    gam_df <- data.frame(
      filename = character(),
      datetime = as.POSIXct(character(), tz="UTC"),
      mean_eta = numeric(),
      median_eta = numeric(),
      max_pixels = numeric(),
      pixels_not_rain = numeric(),
      sunset = as.POSIXct(character(), tz="UTC"),
      sunrise = as.POSIXct(character(), tz="UTC"),
      hour_after_sunset = numeric()
    )
    
    for (s in loop_files) {
      
      filename <- sub("\\.tif$", "", basename(s))
      
      scan <- rast(s)
      scan_crop <- crop(scan, mask_v)
      scan_crop <- mask(scan_crop, mask_v)
      
      clutter_r <- rasterize(mask_v, scan_crop, field="clutter")
      pblock_r  <- rasterize(mask_v, scan_crop, field="pblock")
      
      scan_crop <- c(scan_crop, clutter_r, pblock_r)
      names(scan_crop) <- c("eta", "rcf", "clutter", "pblock")
      
      eta_masked <- scan_crop[["eta"]]
      eta_masked <- ifel(scan_crop[["clutter"]] == 1, NA, eta_masked)
      
      scan_crop <- c(scan_crop, eta_masked)
      names(scan_crop) <- c("eta", "rcf", "clutter", "pblock", "eta_masked")
      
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
      
      sunset_time  <- sunset(date - 1, lon, lat, tz="UTC", force_tz=TRUE)
      sunrise_time <- sunrise(date, lon, lat, tz="UTC", force_tz=TRUE)
      
      hour_after_sunset <- as.numeric(difftime(datetime, sunset_time, units="hours"))
      
      df <- as.data.frame(scan_crop)
      
      max_pixels      <- length(df$eta)
      pixels_not_rain <- sum(df$clutter != 1, na.rm=TRUE)
      
      mean_eta   <- mean(df$eta_masked, na.rm=TRUE)
      median_eta <- median(df$eta_masked, na.rm=TRUE)
      
      row <- data.frame(
        filename = filename,
        datetime = datetime,
        mean_eta = mean_eta,
        median_eta = median_eta,
        max_pixels = max_pixels,
        pixels_not_rain = pixels_not_rain,
        sunset = sunset_time,
        sunrise = sunrise_time,
        hour_after_sunset = hour_after_sunset
      )
      
      gam_df <- rbind(gam_df, row)
    }
    
    write.csv(
      gam_df,
      file.path(out_season_dir, paste0("gam_df_", y, ".csv")),
      row.names = FALSE
    )
    
    message("Finished ", y, " ", season)
  }
}
