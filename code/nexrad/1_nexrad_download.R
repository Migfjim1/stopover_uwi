# run setup script to install necessary packages
source("code/setup.R")

############################################
# USER SETTINGS
############################################

  # --- File paths & site settings ---
  filestart   <- "data/nexrad"     # base folder containing NEXRAD data structure
  radar       <- "LOT"                                        # 3-letter NEXRAD site code 
  stopover_dir <- paste0(filestart, "/K", radar, "/stopover/")        # folder for clutter summary files
  stopover_raw <- paste0(stopover_dir, "raw/")                 # folder for raw downloaded radar files
  
  # Load NEXRAD site metadata and extract this station
  nexrad_n    <- "data/nexrad_site_list_with_utm.csv"
  nexrad      <- read.csv(nexrad_n, header = TRUE)
  site        <- subset(nexrad, SITE == radar)     # get metadata row for chosen radar
  lat         <- site$LATITUDE_N                   # site latitude
  lon         <- site$LONGITUDE_W                  # site longitude
  
  # --- Create output folders if they don't exist ---
  if (!dir.exists(stopover_raw)) dir.create(stopover_raw, recursive = TRUE)
  
  # Set number of workers for parallel execution (leave 1 core free)
  n_workers <- parallel::detectCores() - 1
  plan(multisession, workers = n_workers) # start the parallel multisession


############################################
# SELECT ANALYSIS DATES
############################################
{
  # Target years for clutter analysis
  years <- c(2018)              # can add more years as needed (e.g., c(2015, 2020, 2025))
  dates <- as.Date(character()) # Initialize empty vector for dates
  
  # Loop through years and seasons
  for (y in years) {
    # spring = march 15 - june 15
    spring <- seq(as.Date(paste0(y, "-03-14")),
                   as.Date(paste0(y, "-06-15")),
                   by = "day")

    # # fall = august 15 - november 15
    # fall <- seq(as.Date(paste0(y, "-10-03")),
    #           as.Date(paste0(y, "-10-05")),
    #           by = "day")
    dates <- c(spring)
  }
  
  # Convert to POSIXct in UTC
  dates <- as.POSIXct(dates, tz = "UTC")
}

###############################################
# DOWNLOAD RADAR DATA (250s/1000 file)
###############################################
# --- Function to download a single day's PVOL data in midday window ---
download_nexrad <- function(d) {
  # Compute download time window relative to sunset 
  sunset_time <- sunset(d, lon, lat, force_tz = TRUE) # local sunset time in UTC
  start_time  <- sunset_time               
  end_time    <- sunset_time + 2.5 * 3600               
  
  # Download Level-II polar volume data
  download_pvolfiles(
    date_min  = start_time,
    date_max  = end_time,
    radar     = paste0("K", radar),
    directory = stopover_raw,
    directory_tree = FALSE
  )
}

# Download radar data for all selected days in parallel
future_map(dates, download_nexrad, .progress = TRUE)
