# run setup script to install necessary packages
source("code/setup.R")

##--- Set User Parameters -----------------------------

# NEXRAD site identifier (e.g. LOT = KLOT (aka Chicago radar))
radar_list     <- c("LOT")
nexrad_n  <- read.csv("data/nexrad_site_list_with_utm.csv")%>% # Radar site metadata
  filter(AGENCY%in%c("FAA","NWS","AFWA"))           # filter to NEXRAD tri-agency radar only
base_dir  <- "data/Basegrids_dem"      # Basegrid directory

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
    geometry = sf::st_sfc(poly_list, crs = 4326)  # “simple feature column” constructor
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

  # export as geopackage
  st_write(
    basegrid,
    paste0(base_dir, "/K", r, "_100km_super_grid_dem.gpkg"),
    delete_dsn = TRUE
  )
}
