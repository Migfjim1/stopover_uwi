# run setup script to install necessary packages
source("code/setup.R")

###################################################################################################
# set city with GEOID20 - this should be the only thing you have to change from now on!
geoid20 <- 62677
###################################################################################################

# set base directory
base_dir   <- "/Volumes/malort2/stopover_uwi/data/nexrad_grnd_corr"   
tig_shp      <- st_read("data/cities_for_analysis.gpkg")
nexrad_n  <- read.csv("data/nexrad_site_list_with_utm.csv") %>%
  filter(AGENCY%in%c("FAA","NWS","AFWA"))
# set num of workers
parallel::detectCores()
n_workers <- 10
plan(multisession, workers = n_workers)
# set a tmp folder in case it starts running away
terraOptions(tempdir = "/Volumes/malort2/tmp")

############ city-specific params ############ 
## check correct city ##
city_row   <- tig_shp[tig_shp$GEOID20 == geoid20, ]
print(unique(na.omit(c(city_row$NAME20)))) # check the city is correct

radar_list <- unique(na.omit(c(city_row$radar1)))
clip_union <- st_union(city_row)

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
clip_geom     <- fill_holes(st_as_sf(clip_union))
####################################################

# set years of interest
clut_years <- c(2019, 2020, 2021, 2022, 2023)

#############################################################################################

############ BELOW ADAPTED FROM FREDA GUO ############ 
############### CLUTTER ############### 
##--- Function to Create NEXRAD Basegrid -------------
make_nexrad_grid <- function(lon_origin, lat_origin, utm_zone,
                             step = 0.5,
                             depth = 250,
                             minrange = 2000,
                             maxrange = 99750,
                             theta = 0.5
) {
  deg2rad <- pi / 180
  azimuths  <- seq(0, 360 - step, by = step)
  ranges    <- seq(minrange, maxrange, by = depth)
  distances <- ranges * cos(theta * deg2rad)
  grid <- expand.grid(azimuth = azimuths, dist = distances)
  grid$az_mid    <- rep(azimuths + step/2, times = length(ranges))
  grid$range_mid <- rep(ranges  + depth/2, each  = length(azimuths))
  corner_dtheta <- c(0, 0, step, step, 0)
  corner_ddist  <- c(0, depth*cos(theta*deg2rad), depth*cos(theta*deg2rad), 0, 0)
  grid_rep <- grid[rep(seq_len(nrow(grid)), each = 5), ]
  grid_rep$bearing  <- grid_rep$azimuth + rep(corner_dtheta, times = nrow(grid))
  grid_rep$distance <- grid_rep$dist    + rep(corner_ddist, times = nrow(grid))
  coords <- geosphere::destPoint(p = cbind(lon_origin, lat_origin),
                                 b = grid_rep$bearing,
                                 d = grid_rep$distance)
  ids <- rep(seq_len(nrow(grid)), each = 5)
  poly_list <- lapply(
    split(data.frame(lon = coords[,1], lat = coords[,2], id = ids), ids),
    function(df) { sf::st_polygon(list(as.matrix(df[, c("lon", "lat")]))) }
  )
  sf_grid <- sf::st_sf(
    id      = seq_len(nrow(grid)),
    azimuth = grid$az_mid,
    range   = grid$range_mid,
    geometry = sf::st_sfc(poly_list, crs = 4326)
  )
  sf_grid_utm <- sf::st_transform(sf_grid,
                                  paste0("+proj=utm +zone=", utm_zone,
                                         " +ellps=GRS80 +datum=NAD83 +units=m +no_defs"))
  return(sf_grid_utm)
}

##--- Function to Add DEM Ground Height ----------------
add_groundht <- function(basegrid, z = 12) {
  dem <- elevatr::get_elev_raster(basegrid, z = z, clip = "locations") %>%
    terra::rast()
  if (st_crs(basegrid) != crs(dem)) {
    basegrid <- st_transform(basegrid, crs = crs(dem))
  }
  zones <- terra::rasterize(terra::vect(basegrid), dem, field = "id")
  zstats <- zonal(dem, zones, fun = "mean", na.rm = TRUE) %>%
    as.data.frame() %>%
    dplyr::rename(id = 1, groundht = 2)
  basegrid %>%
    dplyr::left_join(zstats, by = "id") %>%
    dplyr::mutate(
      groundht = dplyr::case_when(
        is.na(groundht) | groundht < 0 ~ 0,
        TRUE ~ round(groundht, -1)
      )
    )
}

##--- Function to Compute Partial Beam Blockage (pblock) ----------------
beam_block <- function(basegrid, angle, antht, lat) {
  deg2rad <- pi / 180
  halfbeam    <- 0.008464847
  earthe      <- 6378137
  earth  <- (earthe*(1 - (0.0033493*(sin(lat*deg2rad))**2)))
  eartha <- (earth+antht)
  earthr <- 4*eartha/3
  basegrid %>%
    mutate(
      mbeamasl = sqrt(earthr^2 + range^2 + (2 * range * earthr * sin(deg2rad * angle))) - earthr + antht,
      bbeamasl = mbeamasl - (range * halfbeam * cos(deg2rad * angle)),
      tbeamasl = mbeamasl + (range * halfbeam * cos(deg2rad * angle)),
      mbeam = mbeamasl - groundht,
      bbeam = bbeamasl - groundht,
      tbeam = tbeamasl - groundht,
      beam_diam = 2 * range * halfbeam * cos(deg2rad * angle),
      block = case_when(
        tbeam <= 0 ~ 1,
        bbeam < 0 & mbeam < 0 ~ (1 - (tbeam / beam_diam)),
        bbeam < 0 & mbeam >= 0 ~ ((-bbeam) / beam_diam),
        TRUE ~ 0
      )
    ) %>%
    group_by(azimuth) %>%
    arrange(range, .by_group = TRUE) %>%
    mutate(pblock = cummax(pmax(block, 0))) %>%
    ungroup() %>%
    arrange(id) %>%
    dplyr::select(id:groundht, pblock)
}

##--- Helper: classify, write full + clipped masks, then free spatial RAM ----------------
write_clutter_masks <- function(clutter_sum, basegrid, clip_geom, out_dir, radar, year = NULL) {
  
  # Build file suffix: "_YEAR" for year-specific, "" for all-years
  suffix <- if (!is.null(year)) paste0("_", year) else ""
  
  # Classify clutter
  clutter_sum <- clutter_sum %>%
    mutate(
      clutter = ifelse(
        zpropz >= quantile(zpropz, 0.99, na.rm = TRUE) |
          zpropz <= quantile(zpropz, 0.01, na.rm = TRUE) |
          zpropz >= 2.25  |
          zpropz <= -2.25 |
          pclutterz >= 0.03 |
          meandbz >= 15 |
          is.na(meandbz),
        -99, 1))
  
  # Join clutter flag to basegrid and reproject to WGS84
  base_clutter <- basegrid %>%
    left_join(clutter_sum %>% dplyr::select(azimuth, range, clutter),
              by = c("azimuth", "range")) %>%
    st_transform(crs = 4326) %>%
    st_make_valid()
  
  # Write full mask
  st_write(
    base_clutter,
    paste0(out_dir, "/K", radar, "_100km_super_grid_clutter", suffix, ".gpkg"),
    delete_dsn = TRUE
  )
  
  # Clip and write clipped mask
  clip_proj <- clip_geom %>%
    st_transform(st_crs(base_clutter)) %>%
    st_make_valid()
  
  clipped <- base_clutter %>%
    st_filter(clip_proj) %>%
    st_intersection(clip_proj)
  rm(base_clutter); gc()
  
  st_write(
    clipped,
    paste0(out_dir, "/K", radar, "_100km_super_grid_clutter_clipped", suffix, ".gpkg"),
    driver     = "GPKG",
    delete_dsn = TRUE
  )
  
  message("Written masks for: K", radar, suffix)
}

##--- Helper: compute z-scores from a clutter_sum with propz column ----------------
add_zscores <- function(clutter_sum) {
  clutter_dt    <- as.data.table(clutter_sum)
  unique_ranges <- unique(clutter_dt$range)
  range_means <- sapply(unique_ranges, function(rv)
    mean(clutter_dt[abs(range - rv) <= 250]$propz, na.rm = TRUE))
  range_sds <- sapply(unique_ranges, function(rv)
    sd(clutter_dt[abs(range - rv) <= 250]$propz, na.rm = TRUE))
  range_stats <- data.table(range     = unique_ranges,
                            meanpropz = range_means,
                            sdpropz   = range_sds)
  clutter_dt %>%
    left_join(range_stats, by = "range") %>%
    mutate(zpropz = (propz - meanpropz) / sdpropz)
}

##--- Loop over Selected Radar Sites --------------------
for (r in radar_list) {
  message("Processing site: ", r)
  
  clutter_dir <- paste0(base_dir, "/K", r, "/clutter/")
  if (!dir.exists(clutter_dir)) dir.create(clutter_dir, recursive = TRUE)
  
  out_dir <- paste0(base_dir, "/K", r, "/clutter/masks")
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  site   <- subset(nexrad_n, SITE == r)
  antht  <- site$ANT_HT_M
  lat    <- site$LATITUDE_N
  lon    <- site$LONGITUDE_W
  
  # Build basegrid (fixed, shared across all years)
  basegrid <- make_nexrad_grid(
    lon_origin = lon,
    lat_origin = lat,
    utm_zone   = (floor((lon + 180)/6) %% 60) + 1
  )
  basegrid$hectares <- as.numeric(sf::st_area(basegrid)) / 10000
  basegrid <- add_groundht(basegrid, z = 12)
  basegrid <- beam_block(basegrid, angle = 0.5, antht = antht, lat = lat)
  
  min_r <- min(basegrid$range)
  max_r <- max(basegrid$range)
  
  ############### CLUTTER — YEAR-BY-YEAR ACCUMULATION ###############
  
  clutter_acc <- NULL  # accumulator for raw counts across all years
  total_files <- 0     # running total of files processed
  
  for (y in clut_years) {
    
    message("Processing clutter for year: ", y)
    
    clutter_raw <- paste0(clutter_dir, "raw/", y)
    if (!dir.exists(clutter_raw)) dir.create(clutter_raw, recursive = TRUE)
    
    ###############################################
    # DOWNLOAD RADAR DATA
    ###############################################
    download_for_day <- function(d) {
      sunset_time <- sunset(d, lon, lat, force_tz = TRUE)
      start_time  <- sunset_time - 8 * 3600
      end_time    <- sunset_time - 5 * 3600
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
    future_map(dates, download_for_day, .progress = TRUE)
    
    ###############################################
    # SAMPLE FILES AT 10-MIN INTERVAL
    ###############################################
    files <- list.files(clutter_raw, full.names = TRUE)
    {
      files      <- files[!grepl("_MDM", files)]
      timestamps <- stringr::str_extract(files, "\\d{8}_\\d{6}")
      datetimes  <- lubridate::ymd_hms(gsub("_", "", timestamps))
      df         <- data.frame(file = files, time = datetimes)
      start_time <- floor_date(min(df$time), "10 minutes")
      end_time   <- ceiling_date(max(df$time), "10 minutes")
      marks      <- seq(start_time, end_time, by = "10 mins")
      nearest_df <- do.call(rbind, lapply(marks, function(t) {
        df[which.min(abs(difftime(df$time, t, units = "secs"))), ]
      }))
      files <- as.character(nearest_df$file) %>% unique()
    }
    
    ###############################################
    # READ SCANS (with per-year cache)
    ###############################################
    cache_file <- paste0(clutter_dir, r, "_all_scans_cache_mistnet_10min_", y, ".rds")
    if (file.exists(cache_file)) {
      message("Loading cached scan data for ", y, "...")
      all_scans_list <- readRDS(cache_file)
    } else {
      all_scans_list <- future_map(files, function(f) {
        tryCatch({
          pvol <- apply_mistnet(f) %>%
            calculate_param(DBZH = if_else(c(CELL) >= 1, -Inf, c(DBZH)))
          if ("RHOHV" %in% names(pvol$scans)) {
            pvol <- pvol %>%
              calculate_param(DBZH = if_else(c(RHOHV) >= 0.95, -Inf, c(DBZH)))
          }
          scan <- get_scan(pvol, elev = 0.5)
          df   <- as.data.frame(scan_to_spatial(scan))
          rm(pvol, scan)
          df   <- df[df$range >= min_r & df$range <= max_r, c("range", "azim", "DBZH")]
          df$DBZH[df$DBZH < -999] <- NA
          setDT(df)
          df
        },
        error = function(e) {
          message("Skipping file due to error: ", f)
          NULL
        })
      }, .progress = TRUE) %>% compact()
      saveRDS(all_scans_list, cache_file)
    }
    
    all_scans <- rbindlist(all_scans_list, use.names = TRUE, fill = TRUE)
    rm(all_scans_list); gc()
    
    ###############################################
    # SUMMARISE THIS YEAR — store sums not means
    ###############################################
    clutter_y <- all_scans %>%
      group_by(range, azim) %>%
      summarise(
        ntotal   = sum(!is.na(DBZH)),
        n30total = sum(DBZH >= 30, na.rm = TRUE),
        sumeta   = sum(dbz_to_eta(DBZH, 10.7), na.rm = TRUE),
        .groups  = "drop"
      ) %>%
      rename(azimuth = azim) %>%
      as.data.table()
    
    rm(all_scans); gc()
    
    n_files_y   <- length(files)
    total_files <- total_files + n_files_y
    
    #################################################
    # WRITE YEAR-SPECIFIC MASKS BEFORE ACCUMULATING
    #################################################
    clutter_sum_y <- clutter_y %>%
      filter(ntotal > 0) %>%
      mutate(
        propz     = ntotal   / n_files_y,
        pclutterz = n30total / n_files_y,
        meaneta   = sumeta   / ntotal,
        meandbz   = eta_to_dbz(meaneta, 10.7)
      ) %>%
      add_zscores()
    
    write_clutter_masks(
      clutter_sum = clutter_sum_y,
      basegrid    = basegrid,
      clip_geom   = clip_geom,
      out_dir     = out_dir,
      radar       = r,
      year        = y
    )
    
    rm(clutter_sum_y); gc()
    
    ###############################################
    # ACCUMULATE INTO ALL-YEARS RUNNING TOTAL
    ###############################################
    if (is.null(clutter_acc)) {
      clutter_acc <- clutter_y
    } else {
      clutter_acc <- merge(clutter_acc, clutter_y, by = c("range", "azimuth"), all = TRUE)
      clutter_acc[, ntotal   := fcoalesce(ntotal.x,   0L) + fcoalesce(ntotal.y,   0L)]
      clutter_acc[, n30total := fcoalesce(n30total.x, 0L) + fcoalesce(n30total.y, 0L)]
      clutter_acc[, sumeta   := fcoalesce(sumeta.x,   0)  + fcoalesce(sumeta.y,   0)]
      clutter_acc[, c("ntotal.x","ntotal.y","n30total.x","n30total.y",
                      "sumeta.x","sumeta.y") := NULL]
    }
    
    rm(clutter_y, files, nearest_df, df, timestamps, datetimes, dates); gc()
    message("Finished accumulating year: ", y)
  }
  
  ####################################################
  # COMPUTE & WRITE ALL-YEARS COMBINED MASK
  ####################################################
  clutter_sum_all <- clutter_acc %>%
    filter(ntotal > 0) %>%
    mutate(
      propz     = ntotal   / total_files,
      pclutterz = n30total / total_files,
      meaneta   = sumeta   / ntotal,
      meandbz   = eta_to_dbz(meaneta, 10.7)
    ) %>%
    add_zscores()
  
  rm(clutter_acc); gc()
  
  write_clutter_masks(
    clutter_sum = clutter_sum_all,
    basegrid    = basegrid,
    clip_geom   = clip_geom,
    out_dir     = out_dir,
    radar       = r,
    year        = NULL   # omit for no suffix
  )
  
  rm(clutter_sum_all, basegrid); gc()
  
  message("Finished all masks for site: ", r,
          " | years: ", paste(clut_years, collapse = ", "))
}