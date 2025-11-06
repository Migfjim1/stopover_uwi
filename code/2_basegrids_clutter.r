# run setup script to install necessary packages
source("code/setup.R")

############################################
# USER SETTINGS
############################################

# --- File paths & site settings ---
filestart   <- "data/RadarData"     # base folder containing NEXRAD data structure
radar       <- c("LOT")                                        # 3-letter NEXRAD site code 
clutter_dir <- paste0(filestart, "/K", radar, "/clutter/")        # folder for clutter summary files
clutter_raw <- paste0(clutter_dir, "raw/")                 # folder for raw downloaded radar files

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
if (!dir.exists(clutter_raw)) dir.create(clutter_raw, recursive = TRUE)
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
  jan_feb <- seq(as.Date(paste0(y, "-01-01")),
                 as.Date(paste0(y, "-02-15")),
                 by = "day")
  dates <- c(dates, jan_feb)
  
  # December 1 to December 31 (early winter)
  dec <- seq(as.Date(paste0(y, "-12-01")),
             as.Date(paste0(y, "-12-31")),
             by = "day")
  dates <- c(dates, dec)
}

# Convert to POSIXct in UTC
dates <- as.POSIXct(dates, tz = "UTC")


###############################################
# DOWNLOAD RADAR DATA (250s/1000 file)
###############################################
# --- Function to download a single day's PVOL data in midday window ---
download_for_day <- function(d) {
  # Compute download time window relative to sunset 
  sunset_time <- sunset(d, lon, lat, force_tz = TRUE) # local sunset time in UTC
  start_time  <- sunset_time - 8 * 3600               # 8 hrs before sunset 
  end_time    <- sunset_time - 5 * 3600               # 5 hrs before sunset
  
  # Download Level-II polar volume data
  download_pvolfiles(
    date_min  = start_time,
    date_max  = end_time,
    radar     = paste0("K", radar),
    directory = clutter_raw,
    directory_tree = FALSE
  )
}

# Download radar data for all selected days in parallel
future_map(dates, download_for_day, .progress = TRUE)

################################################################################
# LOAD BASEGRID & READ SCANS (336s/1000files)/ (816s/1000files mistnet)
################################################################################
# --- Load basegrid ---
## TRying with geopackage:
base <- st_read(basegrid) %>% 
  st_drop_geometry() %>%  # optional: just keep the attribute table
  rename_with(tolower)
# Get min and max range (m) from basegrid for filtering
min_r <- min(base$range)
max_r <- max(base$range)

# --- List downloaded radar files ---
files <- list.files(clutter_raw, full.names = TRUE)

# --- Sample files at 10min interval ---
{
# 1. Drop _MDM files
files <- files[!grepl("_MDM", files)]
# 2. Extract timestamps and convert
timestamps <- stringr::str_extract(files, "\\d{8}_\\d{6}")
datetimes <- lubridate::ymd_hms(gsub("_", "", timestamps))
# 3. Make dataframe
df <- data.frame(file = files, time = datetimes)
# 4. Create fixed 10-minute marks 
start_time <- floor_date(min(df$time), "10 minutes")
end_time   <- ceiling_date(max(df$time), "10 minutes")
marks <- seq(start_time, end_time, by = "10 mins")
# 5. For each mark, find nearest file
nearest_df <- do.call(rbind, lapply(marks, function(t) {
  df[which.min(abs(difftime(df$time, t, units = "secs"))), ]
}))
# Step 6: Return as character vector of file paths
files <- as.character(nearest_df$file)%>%unique()
}

# --- Process each radar file in parallel ---
# cache processed scans (to avoid re-reading PVOL files if already processed)
cache_file <- paste0(clutter_dir, radar, "_all_scans_cache_mistnet_10min.rds")
if (file.exists(cache_file)) {
  message("Loading cached scan data...")
  all_scans_list <- readRDS(cache_file)
} else {
  # Process each file in parallel and return list of data.tables
  all_scans_list <- future_map(files, function(f) {
    tryCatch({
      # Apply MistNet and initial precipitation mask (assuming no bird in rain, DBZH = -Inf, eta = 0)
      pvol <- apply_mistnet(f) %>%
        calculate_param(DBZH = if_else(c(CELL) >= 1, -Inf, c(DBZH)))
      # Extra RHOHV filter if available (assuming no bird in rain, DBZH = -Inf, eta = 0)
      if ("RHOHV" %in% names(pvol$scans)) {
        pvol <- pvol %>%
          calculate_param(DBZH = if_else(c(RHOHV) >= 0.95, -Inf, c(DBZH)))}
      # Get lowest sweep (0.5° elevation)
      scan <- get_scan(pvol, elev = 0.5)
      # Convert scan to spatial coordinates
      df <- as.data.frame(scan_to_spatial(scan))
      # Filter by range and select relevant columns
      df <- df[df$range >= min_r & df$range <= max_r, c("range", "azim", "DBZH")]
      # Fix missing values
      df$DBZH[df$DBZH < -999] <- NA
      # Convert to data.table
      setDT(df)
      df
    },
    error = function(e) {
      message("Skipping file due to error: ", f)
      NULL
    })
  }, .progress = TRUE) %>% compact()   # Remove NULL entries
  # Save the processed list of scans to a cache file
  saveRDS(all_scans_list, cache_file)
}


# Combine list of scan data.tables into one big table
all_scans <- rbindlist(all_scans_list, use.names = TRUE, fill = TRUE)
rm(all_scans_list) # free RAM
n_files <- length(files) # total number of radar scans

####################################################
# COMPUTE CLUTTER METRICS (26s/1000 files)
####################################################
# --- Count clutter occurrences across scans ---
clutter_counts <- all_scans %>%
  group_by(range, azim) %>%
  summarise(
    ntotal       = sum(!is.na(DBZH)),                           # scans with any valid return
    n30total     = sum(DBZH >= 30, na.rm = TRUE),               # scans with return >= 30 dBZ
    meaneta      = mean(dbz_to_eta(DBZH, 10.7), na.rm = TRUE),  # mean radar reflectivity (linear eta)
    #meandbz     = mean(DBZH, na.rm = TRUE),                    # mean dBZ (geometric mean)
    .groups = "drop"
  ) %>%
  filter(!is.nan(meaneta)) %>%
  mutate(
    propz        = ntotal / n_files,                            # fraction with >0 dBZ
    pclutterz    = n30total / n_files,                          # fraction with >30 dBZ
    meandbz      = eta_to_dbz(meaneta, 10.7)                    # mean dBZ converted from linear eta
  ) %>%
  rename(azimuth = azim)                                        # rename to match with basegrid

# --- Calculate local z-scores for propz by range window (±250 m) ---
clutter_counts <- clutter_counts%>%
  #left_join(base%>%dplyr::select(range, azimuth, pblock), by = c("range","azimuth"))%>% # append pblock column
  as.data.table()                                               # convert to data.table
unique_ranges  <- unique(clutter_counts$range)                  # unique range bin values
# Rolling neighborhood means for propz
range_means <- sapply(unique_ranges, function(r)
  mean(clutter_counts[abs(range - r) <= 250]$propz, na.rm = TRUE))
# Rolling neighborhood standard deviations for propz
range_sds <- sapply(unique_ranges, function(r)
  sd(clutter_counts[abs(range - r) <= 250]$propz, na.rm = TRUE))
# Table of neighborhood stats
range_stats <- data.table(range     = unique_ranges,
                          meanpropz = range_means,
                          sdpropz   = range_sds)

# Merge stats into clutter_counts and compute z-scores (zpropz)
clutter_sum <- clutter_counts %>%
  left_join(range_stats, by = "range") %>%
  mutate(zpropz = (propz - meanpropz) / sdpropz)

summary(clutter_sum)

#############################
# CLASSIFY CLUTTER 
#############################
# --- Classify clutter using z-score and proportion thresholds ---
clutter_sum <- clutter_sum %>%
  mutate(
    clutter = ifelse(zpropz >= 2 |            # unusually high persistence
                     zpropz <= -2 |           # unusually low (edge cases)
                     pclutterz >= 0.03,       # > 3% strong returns
                     1, 0)                    # mark as clutter (1) or not (0)
  )

# # --- Alternative: adjusting z-score thresholds ---
# clutter_sum <- clutter_sum %>%
#   mutate(
#     clutter = ifelse(zpropz >= quantile(clutter_sum$zpropz,0.975) |            # unusually high persistence
#                      zpropz <= quantile(clutter_sum$zpropz,0.025),            # unusually low (edge cases)
#                      #pclutterz >= 0.03,       # > 3% strong returns
#                      1, 0)                    # mark as clutter (1) or not (0)
#   )

summary(clutter_sum)

#############################
# JOIN & EXPORT GIS OUTPUTS
#############################
# --- Join Clutter Classification with Basegrid Shape ---
baseshape <- read_sf(basegrid) # load basegrid shapefile

# Load clutter_sum attribute table
#clutter_sum<-read.dbf(paste0(clutter_dir, "K", radar, "_2025_clutter_summary.dbf"))

base_clutter <- baseshape %>%
  left_join(clutter_sum %>% dplyr::select(azimuth, range, clutter),
            by = c("azimuth", "range"))

# --- Export to GIS formats ---
# Save shapefile with clutter classification
st_write(base_clutter, paste0(base_dir, "/K", radar, "_100km_super_grid_clutter.gpkg"), delete_dsn = TRUE)  # overwrites cleanly
}

