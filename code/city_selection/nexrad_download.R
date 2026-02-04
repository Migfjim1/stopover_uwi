# run setup script to install necessary packages
source("code/setup.R")

# set parallel plan
n_workers <- parallel::detectCores() - 1
plan(multisession, workers = n_workers)  # start the parallel multisession

# set base folder containing NEXRAD data structure
filestart   <- "/Volumes/Expansion/stopover_uwi/data/city_selection"     

# create radar list
radar_list <- c(
  "ABR","ABX","AKQ","AMA","AMX","APX","ARX","ATX","BBX","BGM","BHX","BIS","BLX","BMX","BOX","BRO",
  "BUF","BYX","CAE","CBW","CBX","CCX","CLE","CLX","CRP","CXX","CYS","DAX","DDC","DFX","DIX","DLH",
  "DMX","DOX","DTX","DVN","DYX","EAX","EMX","ENX","EOX","EPZ","ESX","EVX","EWX","EYX","FCX","FDR",
  "FDX","FFC","FSD","FSX","FTG","FWS","GGW","GJX","GLD","GRB","GRK","GRR","GSP","GWX","GYX","HDX",
  "HGX","HNX","HPX","HTX","ICT","ICX","ILN","ILX","IND","INX","IWA","IWX","JAX","JGX","JKL","LBB",
  "LCH","LIX","LNX","LOT","LRX","LSX","LTX","LVX","LWX","LZK","MAF","MAX","MBX","MHX","MKX","MLB",
  "MOB","MPX","MQT","MRX","MSX","MTX","MUX","MVX","MXX","NKX","NQA","OAX","OHX","OKX","OTX","PAH",
  "PBZ","PDT","POE","PUX","RAX","RGX","RIW","RLX","RTX","SFX","SGF","SHV","SJT","SOX","SRX","TBW",
  "TFX","TLH","TLX","TWX","TYX","UDX","UEX","VAX","VBX","VNX","VTX","YUX","DGX","LGX","VWX","PLA",
  "JAN"
)

# load NEXRAD site metadata
nexrad_n <- "data/nexrad_site_list_with_utm.csv"
nexrad   <- read.csv(nexrad_n, header = TRUE)

# create helper function to get season
get_season <- function(date) {
  mmdd <- format(date, "%m-%d")
  if (mmdd >= "03-15" & mmdd <= "06-15") return("spring")
  if (mmdd >= "08-15" & mmdd <= "11-15") return("fall")
  return(NA)
}

# set years of interest
years <- c(2020)

# write function to generate dates for all years
generate_dates <- function(years) {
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
  dates_df$datetime <- as.POSIXct(dates_df$date, tz = "UTC")
  return(dates_df)
}

dates_df <- generate_dates(years)

############################################
# FUNCTION TO DOWNLOAD RADAR DATA FOR A SITE
############################################
download_nexrad_site <- function(radar_code) {
  
  message("Processing radar site: ", radar_code)
  
  # --- site-specific folders ---
  stopover_dir <- file.path(filestart, paste0("K", radar_code))
  
  if (!dir.exists(stopover_dir)) dir.create(stopover_dir, recursive = TRUE)
  
  # extract site metadata
  site <- subset(nexrad, SITE == radar_code)
  if (nrow(site) == 0) {
    warning("No metadata found for site: ", radar_code)
    return(NULL)
  }
  lat <- site$LATITUDE_N
  lon <- site$LONGITUDE_W
  
  # helper to download for a single date row
  download_nexrad <- function(row) {
    d      <- row$datetime
    year   <- row$year
    season <- row$season
    
    out_dir <- file.path(stopover_dir, year, season)
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    
    # compute download window relative to sunset
    sunset_time <- sunset(d, lon, lat, force_tz = TRUE)
    start_time  <- sunset_time
    end_time    <- sunset_time + 0.5 * 3600
    
    # download Level-II files
    download_pvolfiles(
      date_min  = start_time,
      date_max  = end_time,
      radar     = paste0("K", radar_code),
      directory = out_dir,
      directory_tree = FALSE
    )
  }
  
  # --- run in parallel for all dates ---
  future_map(split(dates_df, seq_len(nrow(dates_df))),
             download_nexrad,
             .progress = TRUE)
  
  message("Finished radar site: ", radar_code)
}

# run loop on radar list
for (r in radar_list) {
  tryCatch(
    download_nexrad_site(r),
    error = function(e) {
      warning("Failed for radar site ", r, ": ", e$message)
    }
  )
}
