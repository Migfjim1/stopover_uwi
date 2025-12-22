# run setup script to install necessary packages
source("code/setup.R")

############################################
# USER SETTINGS
############################################

  # --- File paths & site settings ---
  filestart   <- "/Volumes/Expansion/stopover_uwi/data/nexrad"     # base folder containing NEXRAD data structure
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
  
# define helper for seasons
get_season <- function(date) {
  mmdd <- format(date, "%m-%d")
  if (mmdd >= "03-15" & mmdd <= "06-15") return("spring")
  if (mmdd >= "08-15" & mmdd <= "11-15") return("fall")
  return(NA)
}
  
years <- c(2015, 2019, 2023)
  
date_list <- lapply(years, function(y) {
  spring <- seq(as.Date(paste0(y, "-03-15")), as.Date(paste0(y, "-06-15")), "day")
  fall   <- seq(as.Date(paste0(y, "-08-15")), as.Date(paste0(y, "-11-15")), "day")
  dates  <- c(spring, fall)
  data.frame(
    date   = dates,
    year   = y,
    season = sapply(dates, get_season),
    stringsAsFactors = FALSE
  )
})
  
dates_df <- do.call(rbind, date_list)
  
# convert to POSIXct
dates_df$datetime <- as.POSIXct(dates_df$date, tz = "UTC")

###############################################
# DOWNLOAD RADAR DATA (250s/1000 file)
###############################################
download_nexrad <- function(row) {
  
  d      <- row$datetime
  year   <- row$year
  season <- row$season
  
  # build output directory
  out_dir <- file.path(stopover_raw, year, season)
  
  # create folder if needed
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  # Compute download time window relative to sunset 
  sunset_time <- sunset(d, lon, lat, force_tz = TRUE)
  start_time  <- sunset_time               
  end_time    <- sunset_time + 2.5 * 3600               
  
  # Download Level-II data
  download_pvolfiles(
    date_min  = start_time,
    date_max  = end_time,
    radar     = paste0("K", radar),
    directory = out_dir,
    directory_tree = FALSE
  )
}

# Download radar data for all selected days in parallel
future_map(split(dates_df, seq_len(nrow(dates_df))), 
           download_nexrad, 
           .progress = TRUE)

# ~ 30min for one radar
