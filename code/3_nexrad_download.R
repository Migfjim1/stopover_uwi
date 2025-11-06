# run setup script to install necessary packages
source("code/setup.R")

############################################
# USER SETTINGS
############################################

  # --- File paths & site settings ---
  filestart   <- "data/RadarData"     # base folder containing NEXRAD data structure
  radar       <- "LOT"                                        # 3-letter NEXRAD site code 
  stopover_dir <- paste0(filestart, "/K", radar, "/stopover/")        # folder for clutter summary files
  stopover_raw <- paste0(stopover_dir, "raw/")                 # folder for raw downloaded radar files
  
  # Load NEXRAD site metadata and extract this station
  nexrad_n    <- "data/nexrad_site_list_with_utm.csv"
  nexrad      <- read.csv(nexrad_n, header = TRUE)
  site        <- subset(nexrad, SITE == radar)     # get metadata row for chosen radar
  lat         <- site$LATITUDE_N                   # site latitude
  lon         <- site$LONGITUDE_W                  # site longitude
  
  # Basegrid shapefile: radar polar grid with DEM info
  basegrid    <- paste0("data/Basegrids_dem/K", radar, "_100km_super_grid_dem.gpkg")
  base_dir    <- "data/Basegrids_clutter/"   # folder to store clutter-classified basegrid
  base_plot <- "data/Basegrids_plot/"     # Basegrid plot directory
  
  # --- Create output folders if they don't exist ---
  if (!dir.exists(stopover_raw)) dir.create(stopover_raw, recursive = TRUE)
  if (!dir.exists(base_dir)) dir.create(base_dir, recursive = TRUE)
  
  # Set number of workers for parallel execution (leave 1 core free)
  n_workers <- parallel::detectCores() - 1
  plan(multisession, workers = n_workers) # start the parallel multisession
  #plan(sequential)  # Explicitly stop using parallelism afterwards


############################################
# SELECT ANALYSIS DATES (WINTER)
############################################
{
  # Target years for clutter analysis
  years <- c(2020)              # can add more years as needed (e.g., c(2015, 2020, 2025))
  dates <- as.Date(character()) # Initialize empty vector for dates
  
  # Loop through years and add winter periods
  for (y in years) {
    # January 1 to February 15 (mid-winter)
    spring <- seq(as.Date(paste0(y, "-03-14")),
                   as.Date(paste0(y, "-03-16")),
                   by = "day")
    dates <- c(dates, spring)
    
    # December 1 to December 31 (early winter)
    #fall <- seq(as.Date(paste0(y, "-09-01")),
    #           as.Date(paste0(y, "-09-02")),
    #           by = "day")
    #dates <- c(dates, fall)
  }
  
  # Convert to POSIXct in UTC
  dates <- as.POSIXct(dates, tz = "UTC")
}

###############################################
# DOWNLOAD RADAR DATA (250s/1000 file)
###############################################
# --- Function to download a single day's PVOL data in midday window ---
download_for_day <- function(d) {
  # Compute download time window relative to sunset 
  sunset_time <- sunset(d, lon, lat, force_tz = TRUE) # local sunset time in UTC
  start_time  <- sunset_time - 1 * 3600               # 8 hrs before sunset 
  end_time    <- sunset_time + 3 * 3600               # 5 hrs before sunset
  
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
future_map(dates, download_for_day, .progress = TRUE)
