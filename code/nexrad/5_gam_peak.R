# run setup script to install necessary packages
source("code/setup.R")

# parallel processing
plan(multisession, workers = parallel::detectCores() - 1)

# set env
base_dir <- "/Volumes/malort1/stopover_uwi/data/" # set base directory
out_dir <- file.path(base_dir, "nexrad/KLOT/stopover/dfs") # set output dir
y <- "2015" # set year (if doing year by year)
city_id <-16264

# blockage/clutter layers
mask <- st_read(file.path(
  base_dir,
  paste0("nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_", y, ".gpkg")
))  

# read in data
radar_meta <- read.csv(file.path(base_dir, "nexrad_site_list_with_utm.csv")) # read in radar metadata
tig_bound <- vect(file.path(base_dir, "city_bounds/tl_2025_us_uac20.shp"))
tig_bound <- tig_bound[tig_bound$GEOID20 == city_id, ]
tig_bound <- st_as_sf(tig_bound)
tig_bound <- st_transform(tig_bound, st_crs(mask))
tig_bound <- st_geometry(tig_bound)

## create file list for loop
loop_files <- list.files(
  file.path(paste0(base_dir, "nexrad/KLOT/stopover/processed/", y)),
  pattern = "\\.tif$",
  recursive = TRUE,
  full.names = TRUE
)

#clip mask to tig_bound
mask <- st_intersection(mask, tig_bound)
# make mask a vector
mask_v <- vect(mask)

# create empty df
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
  # write filename
  filename <- sub("\\.tif$", "", basename(s))
  # read in scan raster
  scan <- rast(s)
  # crop and mask
  scan_crop <- crop(scan, mask_v)
  scan_crop <- mask(scan_crop, mask_v)
  # rasterize polygon fields to raster grid
  clutter_r <- rasterize(mask_v, scan_crop, field="clutter")
  pblock_r  <- rasterize(mask_v, scan_crop, field="pblock")
  # combine with the original scan stack
  scan_crop <- c(scan_crop, clutter_r, pblock_r)
  names(scan_crop) <- c("eta", "rcf", "clutter", "pblock")
  # create eta_masked layer
  eta_masked <- scan_crop[["eta"]]              # start with eta
  eta_masked <- ifel(scan_crop[["clutter"]] == 1, NA, eta_masked)
  # combine all layers
  scan_crop <- c(scan_crop, eta_masked)
  names(scan_crop) <- c("eta", "rcf", "clutter", "pblock", "eta_masked")
  
  # create datetime and sep into date and time
  datetime <- as.POSIXct(substr(filename, 5, 12) |> paste0(substr(filename, 14, 19)), format = "%Y%m%d%H%M%S", tz = "UTC")
  date <- as.Date(datetime)
  time <- format(datetime, format = "%H:%M:%S")
  # calculate sunset and sunrise for site
  site <- substr(filename,2,4)
  radar_loc <- subset(radar_meta,SITE==site)
  lat <- radar_loc$LATITUDE_N
  lon <- radar_loc$LONGITUDE_W
  sunset_time <- sunset(date-1, lon, lat, tz = "UTC", force_tz = TRUE) # local sunset time in UTC
  sunrise_time <- sunrise(date, lon, lat, tz = "UTC", force_tz = TRUE) # local sunset time in UTC
  hour_after_sunset <- as.numeric(difftime(datetime,sunset_time, units = "hours"))
  # convert to df
  df <- as.data.frame(scan_crop)
  # count pixels removed
  max_pixels <- length(df$eta)
  pixels_not_rain <- sum(df$clutter != 1, na.rm=TRUE)
  # get mean/median eta values
  mean_eta <- mean(df$eta_masked, na.rm = TRUE) 
  median_eta <- median(df$eta_masked, na.rm = TRUE)
  # create one-row df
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
  
  # add row to full dataset
  gam_df <- rbind(gam_df, row)
}

write.csv(gam_df, paste0(out_dir, "/gam_df_", y,".csv"), row.names = FALSE)
