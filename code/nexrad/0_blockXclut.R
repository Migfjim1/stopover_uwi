# run setup script to install necessary packages
source("code/setup.R")

# set base directory
base_dir   <- "/Volumes/malort2/stopover_uwi/data/nexrad"   
# set a tmp folder in case it runs away 
terraOptions(tempdir = "/Volumes/malort2/tmp")

# set list of radars
radar_list <- c("LOT")

# set years for clutter mask est
clut_years <- c(2020)

# NEXRAD site identifier (e.g. LOT = KLOT (aka Chicago radar))
nexrad_n  <- read.csv("data/nexrad_site_list_with_utm.csv") %>% # Radar site metadata
  filter(AGENCY%in%c("FAA","NWS","AFWA"))           # filter to NEXRAD tri-agency radar only

# clipping to extent function mikko wrote
fill_holes <- function(geom) {
  polys <- lapply(st_geometry(geom), function(g) {
    if (inherits(g, "MULTIPOLYGON")) {
      parts <- lapply(g, function(part) st_polygon(list(part[[1]])))
      st_multipolygon(parts)
    } else {
      st_polygon(list(g[[1]]))
    }
  })
  st_sfc(polys, crs = st_crs(geom))
}


# load and clip city boundary
tig_shp      <- st_read("/Volumes/malort2/stopover_uwi/data/city_select/city_bounds/tl_2025_us_uac20.shp") # POINT TO WHEREVER TIG SHP IS STORED
clip_union    <- st_union(tig_shp[tig_shp$GEOID20 == "16264", ]) # look up city GEOID in tiger file csv
clip_geom     <- fill_holes(st_as_sf(clip_union))

# set number of workers for parallel goo
parallel::detectCores() #check how many cores you have free
n_workers <- 10 # set cores you want to use - just make sure sum doesn't exceed number above 
plan(multisession, workers = n_workers)

############ everything below is adapted from freda ############ 

############### CLUTTER ############### 
##--- Function to Create NEXRAD Basegrid (19s) -------------
make_nexrad_grid <- function(lon_origin, lat_origin, utm_zone,
                             step = 0.5,       # azimuth step (deg)
                             depth = 250,      # range gate width (m)
                             minrange = 2000,  # min range from radar center (m)
                             maxrange = 99750, # max range (m)
                             theta = 0.5       # elevation angle (deg)
) {
  # Conversion factor: degrees -> radians
  deg2rad <- pi / 180
  
  # 1. Create azimuths and slant ranges
  azimuths  <- seq(0, 360 - step, by = step)        # seq (0, 359.5, by = 0.5),  n = 750
  ranges    <- seq(minrange, maxrange, by = depth)  # seq (2000, 99750, by = 250), n = 392
  distances <- ranges * cos(theta * deg2rad)        # flatten slant range to ground distance
  
  # 2. Grid points for bin "edges"
  grid <- expand.grid(azimuth = azimuths, dist = distances)
  grid$az_mid    <- rep(azimuths + step/2, times = length(ranges)) # bin center azimuth, repeat the whole azimuth sequence once for every range value 
  grid$range_mid <- rep(ranges  + depth/2, each  = length(azimuths)) # bin center range, repeat each range midpoint value once for every azimuth
  
  # 3. Corner offsets for each bin (Corners go: near-left -> far-left -> far-right -> near-right -> close)
  corner_dtheta <- c(0, 0, step, step, 0) # angle offsets
  corner_ddist  <- c(0, depth*cos(theta*deg2rad), depth*cos(theta*deg2rad), 0, 0) # distance offsets
  
  # 4. Repeat each bin definition to have 5 rows (one per corner)
  grid_rep <- grid[rep(seq_len(nrow(grid)), each = 5), ]
  grid_rep$bearing  <- grid_rep$azimuth + rep(corner_dtheta, times = nrow(grid)) # Calculate bearing (direction) for each corner
  grid_rep$distance <- grid_rep$dist    + rep(corner_ddist, times = nrow(grid))  # Calculate distance for each corner
  
  # 5. Calculate corner coordinates using great-circle destination
  coords <- geosphere::destPoint(p = cbind(lon_origin, lat_origin),  # starting point (lon & lat, in degrees)
                                 b = grid_rep$bearing,               # bearing in degrees
                                 d = grid_rep$distance)              # distance in meters
  
  # 6. Group corners into polygon geometries (one polygon per radar bin)
  ids <- rep(seq_len(nrow(grid)), each = 5)
  poly_list <- lapply(
    # 1 - SPLIT: Break the big coordinate table into one chunk per bin
    split(data.frame(lon = coords[,1], lat = coords[,2], id = ids), # build a simple data frame with columns lon, lat, id
          ids), #divide the df into a list of smaller data frames, where each list element contains only rows for one id
    # 2 - Lapply: For each chunk (one per bin), build an sf::st_polygon()
    function(df) {
      sf::st_polygon(list(as.matrix(df[, c("lon", "lat")]))) #create a polygon from a list of coord matrix
    }
  )
  
  # 7. Build sf object in WGS84 (EPSG:4326)
  sf_grid <- sf::st_sf(                           # create sf object
    id      = seq_len(nrow(grid)),                # unique id
    azimuth = grid$az_mid,                        # center azimuth
    range   = grid$range_mid,                     # center range
    geometry = sf::st_sfc(poly_list, crs = 4326)  # "simple feature column" constructor
  )
  
  # 8. Reproject to UTM zone for area calculations
  sf_grid_utm <- sf::st_transform(sf_grid,
                                  paste0("+proj=utm +zone=", utm_zone,
                                         " +ellps=GRS80 +datum=NAD83 +units=m +no_defs"))
  
  return(sf_grid_utm)
}

##--- Function to Add DEM Ground Height (113s)----------------
add_groundht <- function(basegrid, z = 12) { #z = zoom/resolution (higher = finer, e.g., z=12 ≈ 30m, z=13 ≈ 10m)
  # --- Download DEM as a terra raster ---
  dem <- elevatr::get_elev_raster(basegrid, z = z, clip = "locations")%>% #clip to the bounding box of basegrid
    terra::rast() #convert to SpatRaster
  # --- Match CRS if needed ---
  if (st_crs(basegrid) != crs(dem)) { 
    basegrid <- st_transform(basegrid, crs = crs(dem)) 
  }
  # --- Rasterize polygons and compute zonal mean  ---
  zones <- terra::rasterize(
    terra::vect(basegrid),  # Convert sf to terra vector
    dem,                    # Match resolution, extent, and CRS of DEM
    field = "id"            # Assign each polygon's 'id' to matching DEM pixels
  )
  zstats <- zonal(dem, zones, fun = "mean", na.rm = TRUE)%>%
    as.data.frame()%>%
    dplyr::rename(
      id       = 1,   # First column = polygon ID
      groundht = 2    # Second column = mean height (m)
    ) 
  # --- Join to basegrid and fill gaps with 0 (for ocean facing radars) ---
  basegrid %>%
    dplyr::left_join(zstats, by = "id") %>%
    dplyr::mutate(
      groundht = dplyr::case_when(
        is.na(groundht) | groundht < 0 ~ 0,     # replace NA and negative values with 0
        TRUE ~ round(groundht, -1)              # round to nearest 10 m
      )
    )
}

##--- Function to Compute Partial Beam Blockage (pblock)----------------
beam_block <- function(basegrid, angle, antht, lat) {
  # --- 1. Set parameters ---
  # Conversion factor for degrees → radians
  deg2rad <- pi / 180                                          # constant to convert degrees to radians (pi/180)
  halfbeam    <- 0.008464847                                   # 0.485 degree half power radar beam width of 3 dB beam in radians
  earthe      <- 6378137	 	                                   # Earth equatorial radius (m)
  earth  <- (earthe*(1 - (0.0033493*(sin(lat*deg2rad))**2)))   # Earth radius to sea level at radar latitude
  eartha <- (earth+antht)                                      # Earth radius at antenna height
  earthr <- 4*eartha/3                                         # Equivalent earth radius in a standard atmosphere
  
  # --- 2. Get beam heights  ---
  basegrid %>% # 720 azimuth * 392 range
    mutate(
      # Compute beam heights above sea level (ASL): determined by range
      mbeamasl = sqrt(earthr^2 + range^2 + (2 * range * earthr * sin(deg2rad * angle))) - earthr + antht, #angle = 0.5
      bbeamasl = mbeamasl - (range * halfbeam * cos(deg2rad * angle)),
      tbeamasl = mbeamasl + (range * halfbeam * cos(deg2rad * angle)),
      # Compute beam heights above ground level (AGL): subtract groundht
      mbeam = mbeamasl - groundht,
      bbeam = bbeamasl - groundht,
      tbeam = tbeamasl - groundht,
      # Vertical diameter of the beam at this range
      beam_diam = 2 * range * halfbeam * cos(deg2rad * angle),
      # ---- 3. Instantaneous blockage fraction ----
      block = case_when(
        # CASE A: FULL blockage
        # The very top of the beam is below or at ground level → 100% blocked
        tbeam <= 0 ~ 1,
        # CASE B: Most of beam blocked (bottom + middle below ground)
        # Only uppermost part above ground. Blockage = 1 - fraction visible at the top 
        bbeam < 0 & mbeam < 0 ~ (1 - (tbeam / beam_diam)),
        # CASE C: Partial blockage (bottom below ground, middle above ground)
        # Terrain cuts into lower portion. Blockage = fraction of beam height obscured 
        bbeam < 0 & mbeam >= 0 ~ ((-bbeam) / beam_diam),
        # CASE D: Clear line of sight, entire beam is above ground
        TRUE ~ 0
      )
    ) %>%
    # --- 4. Persistent blockage calculation ---
    # Group by azimuth (beam direction) to accumulate blockage outward from radar
    group_by(azimuth) %>%
    # Arrange by range within each azimuth so we accumulate front to back
    arrange(range, .by_group = TRUE) %>%
    # Persistent blockage = cumulative max of instantaneous blockage (%)
    mutate(pblock = cummax(pmax(block, 0))) %>%
    ungroup()%>% 
    arrange(id)%>% #arrange by id
    dplyr::select(id:groundht, pblock) # Only return original basegrid columns plus pblock
}

##--- Loop over Selected Radar Sites Only --------------------
# run only for the radars specified in the parameter chunk above

for (r in radar_list) {
  message("Processing site: ", r) 
  
  # make directories
  clutter_dir <- paste0(base_dir, "/K", r, "/clutter/")        # folder for clutter summary files
  
  # --- Create output folders if they don't exist ---
  if (!dir.exists(clutter_dir)) dir.create(clutter_dir, recursive = TRUE)
  
  # extract site info for this radar
  site   <- subset(nexrad_n, SITE == r)
  antht  <- site$ANT_HT_M
  lat    <- site$LATITUDE_N
  lon    <- site$LONGITUDE_W
  
  # create basegrid
  basegrid <- make_nexrad_grid(
    lon_origin = lon,
    lat_origin = lat,
    utm_zone   = (floor((lon + 180)/6) %% 60) + 1
  )
  
  # calculate area in hectares
  basegrid$hectares <- as.numeric(sf::st_area(basegrid)) / 10000
  
  # add ground height
  basegrid <- add_groundht(basegrid, z = 12)
  
  # add beam blockage
  basegrid <- beam_block(basegrid, angle = 0.5, antht = antht, lat = lat)
  
  ############### CLUTTER ###############
  
  for (y in clut_years) {
    
    message("Processing clutter for year: ", y)
    
    # year-specific raw folder
    clutter_raw <- paste0(clutter_dir, "raw/", y)
    if (!dir.exists(clutter_raw)) dir.create(clutter_raw, recursive = TRUE)
    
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
        radar     = paste0("K", r),
        directory = clutter_raw,
        directory_tree = FALSE
      )
    }
    
    dates <- c(
      seq(as.Date(paste0(y, "-01-02")), as.Date(paste0(y, "-02-15")), by = "day"),
      seq(as.Date(paste0(y, "-12-01")), as.Date(paste0(y, "-12-30")), by = "day")
    )
    dates <- as.POSIXct(dates, tz = "UTC")
    
    # Download radar data for all selected days in parallel
    future_map(dates, download_for_day, .progress = TRUE)
    
    ################################################################################
    # LOAD BASEGRID & READ SCANS (336s/1000files)/ (816s/1000files mistnet)
    ################################################################################
    
    # Get min and max range (m) from basegrid for filtering
    min_r <- min(basegrid$range)
    max_r <- max(basegrid$range)
    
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
    cache_file <- paste0(clutter_dir, r, "_all_scans_cache_mistnet_10min_", y, ".rds")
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
              calculate_param(DBZH = if_else(c(RHOHV) >= 0.95, -Inf, c(DBZH)))
          }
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
    clutter_sum <- all_scans %>%
      group_by(range, azim) %>%
      summarise(
        ntotal       = sum(!is.na(DBZH)),                           # scans with any valid return
        n30total     = sum(DBZH >= 30, na.rm = TRUE),               # scans with return >= 30 dBZ
        meaneta      = mean(dbz_to_eta(DBZH, 10.7), na.rm = TRUE),  # mean radar reflectivity (linear eta)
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
    clutter_sum <- clutter_sum %>%
      as.data.table()                                               # convert to data.table
    unique_ranges  <- unique(clutter_sum$range)                     # unique range bin values
    # Rolling neighborhood means for propz
    range_means <- sapply(unique_ranges, function(r)
      mean(clutter_sum[abs(range - r) <= 250]$propz, na.rm = TRUE))
    # Rolling neighborhood standard deviations for propz
    range_sds <- sapply(unique_ranges, function(r)
      sd(clutter_sum[abs(range - r) <= 250]$propz, na.rm = TRUE))
    # Table of neighborhood stats
    range_stats <- data.table(range     = unique_ranges,
                              meanpropz = range_means,
                              sdpropz   = range_sds)
    
    # Merge stats into clutter_sum and compute z-scores (zpropz)
    clutter_sum <- clutter_sum %>%
      left_join(range_stats, by = "range") %>%
      mutate(zpropz = (propz - meanpropz) / sdpropz)
    
    #############################
    # CLASSIFY CLUTTER 
    #############################
    # --- Classify clutter using z-score and proportion thresholds ---
    clutter_sum <- clutter_sum %>%
      mutate(
        clutter = ifelse(
          zpropz >= quantile(clutter_sum$zpropz, 0.99) | # unusually high detection rate (>= 99%)
            zpropz <= quantile(clutter_sum$zpropz, 0.01) | # unusually low detection rate  (<= 1%)
            zpropz >= 2.25  |                              # unusually high detection rate
            zpropz <= -2.25 |                              # unusually low detection rate
            pclutterz >= 0.03 |                            # > 3% strong returns > 30dBZ
            meandbz >= 20 |                                # meandbz >= 20dBZ
            is.na(meandbz),                                # meandbz = NA (not sampled)
          1, 0))                                         # mark as clutter (1) or not (0)
    
    #############################
    # JOIN & EXPORT GIS OUTPUTS
    #############################
    base_clutter <- basegrid %>%
      left_join(clutter_sum %>% dplyr::select(azimuth, range, clutter),
                by = c("azimuth", "range")) %>%
      st_transform(crs = 4326) # converts from UTM -> lon/lat
    
    # --- Export to GIS formats ---
    # build output directory
    out_dir <- paste0(base_dir, "/K", r, "/clutter/testmasks")
    
    # create directories if they don't exist
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE)
    }
    
    # write gpkg
    st_write(
      base_clutter,
      paste0(out_dir, "/K", r, "_100km_super_grid_clutter_quantiles_", y, "_full.gpkg"),
      delete_dsn = TRUE
    )
    
    clip_proj <- st_transform(clip_geom, st_crs(base_clutter))
    clipped   <- st_intersection(base_clutter, clip_proj)
    
    st_write(
      clipped,
      paste0(out_dir, "/K", r, "_100km_super_grid_clutter_quantiles_", y, "_clipped.gpkg"),
      driver     = "GPKG",
      delete_dsn = TRUE
    )
    
    message("Finished clutter masks for year: ", y)
    
  }
}