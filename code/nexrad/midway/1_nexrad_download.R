# run setup script to install necessary packages
source("code/setup.R")

################################## parameters to set ##################################
# radar(s) of interest
radars       <- c("TLX", "LOT") # NEED TO CHANGE TO REMAINING RADARS

# set directories + workers
filestart   <- "data/nexrad_sample"     # point to where we want to store raw data
if (!dir.exists(filestart)) dir.create(filestart, recursive = TRUE) # create folder if not exist
parallel::detectCores() #check how many cores you have free
n_workers <- 20 # set cores you want to use - make sure sum doesn't exceed number above
plan(multisession, workers = n_workers)
options(future.rng.onMisuse = "ignore") # silence RNG warning - no reproducibility-sensitive randomness used here
terraOptions(tempdir = "/Volumes/malort2/tmp") # set a tmp folder in case it runs away
# Load NEXRAD site metadata
nexrad_n    <- "data/nexrad_site_list_with_utm.csv"
nexrad      <- read.csv(nexrad_n, header = TRUE)
# set years you want to download
years <- c(2019) # NEED TO CHANGE TO 2019-2023

#############################################################################################
# SELECT ANALYSIS DATES - mostly set for now
# define helper for seasons
get_season <- function(date) {
  mmdd <- format(date, "%m-%d")
  if (mmdd >= "03-15" & mmdd <= "06-15") return("spring")
  if (mmdd >= "08-15" & mmdd <= "11-15") return("fall")
  return(NA)
}

# NEED TO CHANGE TO ORIGINAL DATES USED
date_list <- lapply(years, function(y) {
  spring <- seq(as.Date(paste0(y, "-03-15")), as.Date(paste0(y, "-03-16")), "day")
  fall   <- seq(as.Date(paste0(y, "-08-15")), as.Date(paste0(y, "-08-16")), "day")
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

# build a combined table: every (radar x date) row, with its own lat/lon
site_tables <- lapply(radars, function(r) {
  site <- subset(nexrad, SITE == r)
  if (nrow(site) == 0) stop("No metadata found for radar site: ", r)
  
  df        <- dates_df
  df$radar  <- r
  df$lat    <- site$LATITUDE_N
  df$lon    <- site$LONGITUDE_W
  df
})

all_df <- do.call(rbind, site_tables)

# download
download_nexrad <- function(row) {
  
  d      <- row$datetime
  r      <- row$radar
  lat    <- row$lat
  lon    <- row$lon
  
  # one subfolder per radar, flat otherwise - no year/season nesting
  out_dir <- filestart
  
  # Compute download time window relative to sunset
  # NEED TO CHANGE TO ORIGINAL 
  sunset_time <- sunset(d, lon, lat, force_tz = TRUE)
  start_time  <- sunset_time
  end_time    <- sunset_time + 1800
  
  # Download Level-II data
  download_pvolfiles(
    date_min  = start_time,
    date_max  = end_time,
    radar     = paste0("K", r),
    directory = out_dir,
    directory_tree = FALSE
  )
}

# Download radar data for all selected days x all radars in parallel
future_map(split(all_df, seq_len(nrow(all_df))),
           download_nexrad,
           .progress = TRUE)