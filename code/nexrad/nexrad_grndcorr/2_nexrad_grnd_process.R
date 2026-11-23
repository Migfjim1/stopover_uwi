# ---- one-time installs (run manually once, in a fresh R session, then leave commented) ----
# install.packages("pak")
# pak::pak("adokter/bioRad", dependencies = TRUE)
# devtools::install_github("adokter/vol2birdR", ref = "inversion")   # needs: brew install gsl

# run setup script to install necessary packages
source("code/setup.R")

################################## parameters to set ##################################
# set city with GEOID20 - this should be the only thing you have to change from now on!
geoid20 <- 51445

# read metadata sheet
tig_meta <- read.csv("data/tig_nexrad_metadata.csv")
city_row <- tig_meta[tig_meta$GEOID20 == geoid20, ]
print(unique(na.omit(c(city_row$NAME20)))) # check the city is correct

# radar, years, seasons
radar   <- paste0("K", unique(na.omit(city_row$radar2)))
years   <- c(2019, 2020, 2021, 2022, 2023)
seasons <- c("spring", "fall")

# set up env
base_dir   <- "/Volumes/malort2/stopover_uwi/data" # set base data folder (ext drive) - FOR SAMPLE, USE PROJECT DATA FOLDER
radar_meta <- read.csv(paste0(base_dir, "/nexrad_site_list_with_utm.csv"))
nexrad_dir <- paste0(base_dir, "/nexrad_grnd_corr")

# set tmp directory (everything temp goes here, including the parallel workers) + set worker count
tmp_dir <- "/Volumes/malort2/tmp"
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(TMPDIR = tmp_dir)            # set BEFORE workers start so their tempdir() lands here too
terraOptions(tempdir = tmp_dir)
raster::rasterOptions(tmpdir = tmp_dir)
debug_one <- FALSE                      # TRUE = run the first file sequentially with a real traceback, then stop
parallel::detectCores() # check how many cores you have free
n_workers     <- 5      # just make sure sum of all sessions doesn't exceed above
restart_every <- 20     # files per chunk; workers restart between chunks

# output raster resolution multiplier
mltplry <- 4

# ---- inverse vertical profile settings (ground reference) ----
n_layer           <- 60                  # 60 x 50 m = 3 km. Go higher for high-elevation radars (CO etc.)
h_layer           <- 50
range_min         <- 5000
inv_range_max     <- 80000
inv_lambda_smooth <- 50
sd_vvp_threshold  <- 0

# DEM settings (still needed: HGHT param is required by the inverse method)
dem_radius_m <- 80000                    # DEM clipped to this radius around the radar
#############################################################################################

# grab radar meta data from csv
radar_loc <- subset(radar_meta, SITE == gsub("^K", "", radar))
lat <- radar_loc$LATITUDE_N
lon <- -radar_loc$LONGITUDE_W

# raster that ppi is integrated onto (explicit WGS84)
r1 <- raster(
  nrows = 105 * mltplry,
  ncols = 105 * mltplry,
  xmn = -lon - 2,
  xmx = -lon + 2,
  ymn = lat - 2,
  ymx = lat + 2,
  crs = "EPSG:4326"
)

# ==========================================================
# DEM: built ONCE per radar, cached to disk, reloaded by workers
# ==========================================================
dem_file <- file.path(nexrad_dir, radar, "stopover", paste0(radar, "_dem_200m.tif"))
dir.create(dirname(dem_file), recursive = TRUE, showWarnings = FALSE)

dem_ok <- tryCatch(
  file.exists(dem_file) && is.finite(terra::global(terra::rast(dem_file), "max", na.rm = TRUE)[1, 1]),
  error = function(e) FALSE
)

if (!dem_ok) {
  message("building DEM for ", radar, " (one-time)...")
  dem_raw <- st_sfc(st_point(c(-lon, lat)), crs = 4326) |>
    st_transform(crs = 5070) |>          # CONUS Albers - change for non-CONUS radars
    st_buffer(dist = dem_radius_m) |>
    st_as_sf() |>
    get_elev_raster(z = 9, clip = "locations")
  dem_200m <- raster::aggregate(dem_raw, fact = 2, fun = mean) # ~200 m resolution
  raster::writeRaster(dem_200m, dem_file, overwrite = TRUE)
  rm(dem_raw, dem_200m)
} else {
  message("using cached DEM: ", dem_file)
}

# DEM resampled onto the output grid (r1). integrate_to_ppi() gets THIS as its raster, because
# (like myrast in the exploration script) it needs a raster that actually holds values;
# the empty r1 template has none -> ".readCells ... no data on disk or in memory"
elev_file <- file.path(dirname(dem_file), paste0(radar, "_dem_r1grid.tif"))
if (!dem_ok || !file.exists(elev_file)) {
  message("building DEM on output grid: ", elev_file)
  # dem_file is in EPSG:5070 (metres); r1 is lon/lat, so reproject rather than resample
  r1_elev <- terra::project(terra::rast(dem_file), terra::rast(r1), method = "bilinear")
  terra::writeRaster(r1_elev, elev_file, overwrite = TRUE)
  message("r1-grid DEM range (m): ",
          paste(round(unlist(terra::global(r1_elev, "range", na.rm = TRUE))), collapse = " to "))
  rm(r1_elev)
}

# helper: restart workers between chunks (memory management)
restart_workers <- function() {
  plan(sequential)
  gc(full = TRUE, reset = TRUE)
  Sys.sleep(2)
  plan(multisession, workers = n_workers)
}

# ==========================================================
# Helper functions
# ==========================================================

# silence both stdout and stderr/message output from noisy compiled code
quiet <- function(expr) {
  zz <- file(nullfile(), open = "wt")
  sink(zz); sink(zz, type = "message")
  on.exit({ sink(type = "message"); sink(); close(zz) }, add = TRUE)
  suppressMessages(force(expr))
}

# inverse vertical profile, ground reference
# pvol_file must be a pvol .h5 that already contains the HGHT param
make_vp_inverse <- function(pvol_file) {
  conf <- vol2bird_config()
  conf$profileMethod     <- "inverse"
  conf$heightReference   <- "ground"
  conf$layerThickness    <- h_layer
  conf$nLayers           <- n_layer
  conf$regularization    <- "smoothness"
  conf$lambda_smoothness <- inv_lambda_smooth
  conf$stdDevMinBird     <- sd_vvp_threshold
  conf$rangeMin          <- range_min
  conf$rangeMax          <- inv_range_max
  
  vp_file <- tempfile(tmpdir = tmp_dir, fileext = ".h5")
  on.exit(unlink(vp_file), add = TRUE)
  quiet(vol2bird(pvol_file, conf, vpfile = vp_file))
  read_vpfiles(vp_file)
}

# ppi -> 4-layer stack (same layout as the original script)
build_stack <- function(ppi, r_weather_binary) {
  r <- terra::rast(ppi$data)             # = ppi_ground_rast
  r <- r[[c("VIR", "R", "eta_sum_to_VIR")]]
  r[is.infinite(r)] <- NA
  
  r_eta  <- r$VIR
  r_rcf  <- terra::ifel(r$R > 10, -99, 1)               # spatial/range correction filter
  r_estv <- terra::ifel(r$eta_sum_to_VIR >= 15, -99, 1) # multiplicative factor filter
  r_w    <- terra::resample(r_weather_binary, r_eta, method = "near")
  
  out <- c(r_eta, r_rcf, r_estv, r_w)
  names(out) <- c("eta_sum", "rcf", "estv", "weather")
  out
}

# process a single pvol file -> one ground-corrected raster stack
process_one <- function(f, dir_processed) {
  file_name <- basename(f)
  
  # workers: keep all temp files on the external drive
  Sys.setenv(TMPDIR = tmp_dir)
  terra::terraOptions(tempdir = tmp_dir)
  raster::rasterOptions(tmpdir = tmp_dir)
  
  dem     <- raster::raster(dem_file)   # cached DEM (native grid) for HGHT
  r1_elev <- raster::raster(elev_file)  # cached DEM on the r1 grid, template for integrate_to_ppi
  
  mistnet_pvol <- apply_mistnet(
    file = f,
    verbose = FALSE,
    mistnet_elevations = c(0.5, 1.5, 2.5, 3.5, 4.5)
  )
  
  # ---- weather layer ----
  r1_terra <- rast(r1)
  weather_scans <- Filter(function(s) "WEATHER" %in% names(s$params), mistnet_pvol$scans)
  if (length(weather_scans) == 0) stop("no WEATHER param in any scan after MistNet")
  
  weather_layers <- lapply(weather_scans, function(s) {
    sp <- scan_to_spatial(s)
    v  <- vect(sp)
    v  <- project(v, crs(r1_terra))
    rasterize(v, r1_terra, field = "WEATHER", fun = "max")
  })
  weather_layers <- Filter(terra::hasValues, weather_layers)
  if (length(weather_layers) == 0) stop("all weather layers empty")
  
  r_weather_raw <- if (length(weather_layers) == 1) {
    weather_layers[[1]]
  } else {
    do.call(mosaic, c(weather_layers, fun = "max"))
  }
  r_weather_binary <- ifel(r_weather_raw > 0.45, -99, 1)
  
  # ---- add ground height (HGHT) from the shared DEM ----
  pvol_dem <- add_param(mistnet_pvol, dem, "HGHT")
  
  # lowest elevation only for the integration step
  pvol_low <- pvol_dem
  pvol_low$scans <- list(get_scan(pvol_dem, 0.5))
  
  # inverse method needs the pvol (with HGHT) on disk
  pvol_tmp <- tempfile("pvol_", tmpdir = tmp_dir, fileext = ".h5")
  on.exit(unlink(pvol_tmp), add = TRUE)
  write_pvolfile(pvol_dem, pvol_tmp, overwrite = TRUE)
  
  # ---- inverse vp -> ppi -> raster stack (ground) ----
  vp  <- make_vp_inverse(pvol_tmp)
  ppi <- integrate_to_ppi(pvol_low, vp, height_reference = "ground", raster = r1_elev)
  
  r_stack <- build_stack(ppi, r_weather_binary)
  
  writeRaster(
    r_stack,
    filename = file.path(dir_processed, paste0(file_name, ".tif")),
    overwrite = TRUE
  )
  
  # free memory
  rm(vp, ppi, r_stack, mistnet_pvol, pvol_dem, pvol_low, weather_scans,
     weather_layers, r_weather_raw, r_weather_binary, r1_terra, dem, r1_elev)
  gc(full = TRUE, reset = TRUE)
  
  # move raw file to 'graveyard' only after success
  graveyard_dir <- file.path(nexrad_dir, radar, "stopover", "raw", "graveyard")
  dir.create(graveyard_dir, recursive = TRUE, showWarnings = FALSE)
  file.rename(from = f, to = file.path(graveyard_dir, file_name))
  
  message("finished: ", file_name)
}

# ==========================================================
# run loop on years x seasons
# ==========================================================
for (yr in years) {
  for (ssn in seasons) {
    
    dir_raw <- file.path(nexrad_dir, radar, "stopover", "raw", yr, ssn)
    if (!dir.exists(dir_raw)) {
      message("skipping missing dir: ", dir_raw)
      next
    }
    
    # output folder: processed_ground/yr/ssn
    dir_processed <- file.path(nexrad_dir, radar, "stopover", "processed_ground", yr, ssn)
    dir.create(dir_processed, recursive = TRUE, showWarnings = FALSE)
    
    radar_files <- list.files(dir_raw, full.names = TRUE)
    radar_files <- radar_files[!grepl("_MDM", radar_files)]
    
    if (debug_one) {   # no workers, no tryCatch: errors stop here with a traceback
      process_one(radar_files[1], dir_processed)
      stop("debug_one finished")
    }
    
    chunks <- split(radar_files, ceiling(seq_along(radar_files) / restart_every))
    
    for (chunk_i in seq_along(chunks)) {
      chunk <- chunks[[chunk_i]]
      message("=== chunk ", chunk_i, "/", length(chunks), " | ", yr, " ", ssn, " ===")
      
      restart_workers()
      
      tryCatch({
        future_walk(chunk, function(f) {
          message("processing: ", radar, " | ", yr, " | ", ssn, " | ", basename(f))
          
          tryCatch({
            process_one(f, dir_processed)
          }, error = function(e) {
            message("skipped: ", basename(f),
                    " | error: ", conditionMessage(e),
                    " | call: ", paste(deparse(conditionCall(e)), collapse = " "))
          })
        }, .options = furrr_options(
          seed = TRUE,
          packages = c("bioRad", "vol2birdR", "terra", "raster", "sf")
        ))
      }, error = function(e) {
        message("SWAP FILE LIMIT ERROR:", e$message)
        plan(sequential)
        gc(full = TRUE, reset = TRUE)
      })
    }
  }
}

plan(sequential)