source("code/setup.R")

################################## parameters to set ##################################
# set city with GEOID20 - this should be the only thing you have to change from now on!
geoid20 <- 51445

# read metadata sheet
tig_meta <- read.csv("data/tig_nexrad_metadata.csv")
city_row <- tig_meta[tig_meta$GEOID20 == geoid20, ]
print(unique(na.omit(c(city_row$NAME20)))) # check the city is correct

radar <- paste0("K", unique(na.omit(city_row$radar2)))
base_dir   <- "/Volumes/malort2/stopover_uwi/data"
out_dir    <- file.path(base_dir, "nexrad_grnd_corr", radar, "stopover/dfs")
radar_meta <- read.csv(file.path(base_dir, "nexrad_site_list_with_utm.csv"))
terraOptions(tempdir = "/Volumes/malort2/tmp")

years   <- c("2019", "2020", "2021", "2022", "2023") 
seasons <- c("spring", "fall")

# set num of workers
parallel::detectCores()
n_workers <- 10
plan(multisession, workers = n_workers)

# set up time zone based on lat/lon
radar_3l <- substr(radar, 2, 4)
radar_row <- radar_meta[radar_meta$SITE == radar_3l, ]
local_tz <- tz_lookup_coords(
  lat  = radar_row$LATITUDE_N,
  lon  = radar_row$LONGITUDE_W,
  method = "accurate"
)

mask_dir <- file.path(base_dir, "nexrad_grnd_corr", radar, "clutter/masks")

##########################################################################################

# wrote a function for grabbing relevant info from each scan
process_scan <- function(s, radar_meta, mask_list, fullmask_list, local_tz = local_tz) {
  tryCatch({
    
    scan     <- rast(s)
    filename <- sub("\\.tif$", "", basename(s))
    
    year <- substr(filename, 5, 8)
    
    mask_v     <- vect(mask_list[[year]])
    fullmask_v <- vect(fullmask_list[[year]])
    
    # crop to full mask, grab metrics
    # scan_full       <- crop(scan, fullmask_v)
    # scan_full       <- mask(scan_full, fullmask_v)
    # df_full         <- as.data.frame(scan_full)
    # max_pixels      <- nrow(df_full)
    # pixels_not_rain <- sum(df_full$weather != -99, na.rm = TRUE)
    # prop_clear      <- pixels_not_rain / max_pixels
    
    # crop to city mask, grab metrics
    scan_crop <- crop(scan, mask_v)
    scan_crop <- mask(scan_crop, mask_v)
    df_full         <- as.data.frame(scan_crop)
    max_pixels      <- nrow(df_full)
    pixels_not_rain <- sum(df_full$weather != -99, na.rm = TRUE)
    prop_clear      <- pixels_not_rain / max_pixels
    
    clutter_r <- rasterize(mask_v, scan_crop, field = "clutter")
    pblock_r  <- rasterize(mask_v, scan_crop, field = "pblock")
    
    scan_crop        <- c(scan_crop, clutter_r, pblock_r)
    names(scan_crop) <- c("eta", "rcf", "estv", "weather", "clutter", "pblock")
    
    eta_masked       <- scan_crop[["eta"]]
    eta_masked <- ifel(scan_crop[["clutter"]] == -99 | scan_crop[["rcf"]] == -99 | scan_crop[["estv"]] == -99 | scan_crop[["weather"]] == -99, NA, eta_masked)
    scan_crop        <- c(scan_crop, eta_masked)
    names(scan_crop) <- c("eta", "rcf", "estv", "weather", "clutter", "pblock", "eta_masked")
    
    df         <- as.data.frame(scan_crop)
    mean_eta   <- mean(df$eta_masked,   na.rm = TRUE)
    median_eta <- median(df$eta_masked, na.rm = TRUE)
    
    # datetime matching
    datetime <- as.POSIXct(
      paste0(substr(filename, 5, 12), substr(filename, 14, 19)),
      format = "%Y%m%d%H%M%S",
      tz = "UTC"
    )
    
    datetime_local <- with_tz(datetime, tzone = local_tz)
    date_local     <- as.Date(datetime_local)
    
    night_date <- if (as.numeric(format(datetime_local, "%H")) < 18) {
      date_local - 1
    } else {
      date_local
    }
    
    site      <- substr(filename, 2, 4)
    radar_loc <- subset(radar_meta, SITE == site)
    lat       <- radar_loc$LATITUDE_N
    lon       <- radar_loc$LONGITUDE_W
    
    # okay this was a whole thing - getting all times relative to nearest sunset event
    candidate_sunsets <- c(
      sunset(date_local - 1, lon, lat, tz = local_tz, force_tz = FALSE),
      sunset(date_local,     lon, lat, tz = local_tz, force_tz = FALSE),
      sunset(date_local + 1, lon, lat, tz = local_tz, force_tz = FALSE)
    )
    candidate_sunsets_utc <- with_tz(candidate_sunsets, tzone = "UTC")
    
    diffs             <- as.numeric(difftime(datetime, candidate_sunsets_utc, units = "hours"))
    reference_sunset  <- candidate_sunsets_utc[which.min(abs(diffs))]
    hour_after_sunset <- diffs[which.min(abs(diffs))]
    
    sunrise_time <- with_tz(
      sunrise(as.Date(reference_sunset, tz = local_tz) + 1, lon, lat, tz = local_tz, force_tz = FALSE),
      tzone = "UTC"
    )
    
    data.frame(
      filename          = filename,
      datetime          = datetime,
      mean_eta          = mean_eta,
      median_eta        = median_eta,
      max_pixels        = max_pixels,
      pixels_not_rain   = pixels_not_rain,
      prop_clear        = prop_clear,
      sunset            = reference_sunset,
      sunrise           = sunrise_time,
      hour_after_sunset = hour_after_sunset
    )
    
  }, error = function(e) {
    message("Error in file: ", s)
    message("Error message: ", e$message)
    return(NULL)
  })
}

# create mask list for clipped nasks
mask_list <- setNames(
  lapply(years, function(y) st_read(file.path(mask_dir, paste0(radar, "_100km_super_grid_clutter_clipped_", y, ".gpkg")), quiet = TRUE)),
  years
)

# create mask list for full (unclipped) masks
fullmask_list <- setNames(
  lapply(years, function(y) st_read(file.path(mask_dir, paste0(radar, "_100km_super_grid_clutter_", y, ".gpkg")), quiet = TRUE)),
  years
)

# LOOPTY LOOP
for (y in years) {
  for (season in seasons) {
    
    season_dir <- file.path(base_dir, "nexrad_grnd_corr", radar, "stopover/processed_ground", y, season)
    loop_files <- list.files(season_dir, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)
    
    if (length(loop_files) == 0) {
      message("No files for ", y, " ", season)
      next
    }
    
    out_season_dir <- file.path(out_dir, season)
    dir.create(out_season_dir, recursive = TRUE, showWarnings = FALSE)
    
    gam_df <- future_map_dfr(
      loop_files,
      process_scan,
      radar_meta     = radar_meta,
      mask_list     = mask_list,
      fullmask_list = fullmask_list,
      local_tz       = local_tz,
      .options       = furrr_options(seed = TRUE)
    )
    
    write.csv(
      gam_df,
      file.path(out_season_dir, paste0("gam_df_", y, ".csv")),
      row.names = FALSE
    )
    
    message("Finished ", y, " ", season)
  }
}

plan(sequential)