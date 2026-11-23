# run setup script to install necessary packages
source("code/setup.R")

################################## parameters to set ##################################
# set city with GEOID20 - this should be the only thing you have to change from now on!
geoid20 <- 62677

# read metadata sheet
tig_meta <- read.csv("data/tig_nexrad_metadata.csv")
city_row <- tig_meta[tig_meta$GEOID20 == geoid20, ]
print(unique(na.omit(c(city_row$NAME20)))) # check the city is correct

# radar, years, seasons
radar   <- paste0("K", unique(na.omit(city_row$radar1)))
years   <- c(2019, 2020, 2021, 2022, 2023)
seasons <- c("spring", "fall")
### FOR SAMPLE, USE NEXRAD_DIR DIRECTORY BELOW ###
#nexrad_dir <- paste0(base_dir, "/nexrad_sample") 

# set up env
base_dir <- "/Volumes/malort2/stopover_uwi/data" # set base data folder (ext drive) - FOR SAMPLE, USE PROJECT DATA FOLDER
radar_meta <- read.csv(paste0(base_dir, "/nexrad_site_list_with_utm.csv"))
nexrad_dir <- paste0(base_dir, "/nexrad")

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
#############################################################################################

# grab radar meta data from csv
radar_loc <- subset(radar_meta, SITE == gsub("^K", "", radar))
lat <- radar_loc$LATITUDE_N
lon <- -radar_loc$LONGITUDE_W

# create raster to write to
r1 <- raster(
  nrows = 105 * mltplry,
  ncols = 105 * mltplry,
  xmn = -lon - 2,
  xmx = -lon + 2,
  ymn = lat - 2,
  ymx = lat + 2
)

dimx <- dim(r1)[1]
dimy <- dim(r1)[2]

# hlper function from memory R help resources, basically breaks data into chunks to process
restart_workers <- function() {
  plan(sequential)
  gc(full = TRUE, reset = TRUE)
  Sys.sleep(2)
  plan(multisession, workers = n_workers)
}

# run loop on yearsXszns
for (yr in years) {
  for (ssn in seasons) {
    
    dir_raw <- file.path(
      nexrad_dir, radar, "stopover", "raw", yr, ssn
    )
    
    if (!dir.exists(dir_raw)) {
      message("skipping missing dir: ", dir_raw)
      next
    }
    
    dir_processed_base <- file.path(
      nexrad_dir, radar, "stopover", "processed"
    )
    
    dir_processed <- file.path(
      dir_processed_base, yr, ssn
    )
    
    dir.create(dir_processed, recursive = TRUE, showWarnings = FALSE)
    
    radar_files <- list.files(dir_raw, full.names = TRUE)
    radar_files <- radar_files[!grepl("_MDM", radar_files)]
    
    # split into chunks
    chunks <- split(radar_files, ceiling(seq_along(radar_files) / restart_every))
    
    for (chunk_i in seq_along(chunks)) {
      chunk <- chunks[[chunk_i]]
      message("=== chunk ", chunk_i, "/", length(chunks), " | ", yr, " ", ssn, " ===")
      
      restart_workers()
      
      tryCatch({
        future_walk(chunk, function(f) {

          file_name <- basename(f)
          message("processing: ", radar, " | ", yr, " | ", ssn, " | ", file_name)
          
          tryCatch({
            
            mistnet_pvol <- apply_mistnet(
              file = f,
              verbose = FALSE,
              mistnet_elevations = c(0.5, 1.5, 2.5, 3.5, 4.5)
            )
            
            # get weather layer + filter to mistnet elevations
            r1_terra <- rast(r1)
            weather_scans <- Filter(function(s) "WEATHER" %in% names(s$params), mistnet_pvol$scans)
            
            #convert to spatial
            weather_layers <- lapply(weather_scans, function(s) {
              sp <- scan_to_spatial(s)
              v  <- vect(sp)
              v  <- project(v, crs(r1_terra))
              r  <- rasterize(v, r1_terra, field = "WEATHER", fun = "max")
              return(r)
            })
            
            # combine and classify weather using 0.45 threshold
            r_weather_raw <- do.call(mosaic, c(weather_layers, fun = "max"))
            r_weather_binary <- ifel(r_weather_raw > 0.45, -99, 1)
            
            # # calc vp - CO RADAR TOO HIGH, CHANGE n_layer
            # example_vp <- calculate_vp(
            #   f,
            #   n_layer = 70,
            #   h_layer = 50,
            #   mistnet = TRUE
            # )
            
            # calc vp - NON HIGH ALT RADARS
            example_vp <- calculate_vp(
              f,
              n_layer = 30,
              h_layer = 50,
              mistnet = TRUE
            )
            
            # integrate vp with ppi to get corrected values + correction values
            my_corrected_ppi <- integrate_to_ppi(
              mistnet_pvol,
              example_vp,
              raster = r1
            )
            
            # grab spatial adjustment factor (r)
            my_corrected_ppi$data$Range_Correction_Filter <- ifelse(
              my_corrected_ppi$data$R > 10, -99, 1
            )
            
            # grab multiplicative factor (eta_sum_to_vir), basically vir/eta_sum_expected
            my_corrected_ppi$data$eta_sum_to_VIR_Filter <- ifelse(
              my_corrected_ppi$data$eta_sum_to_VIR >= 15, -99, 1
            )
            
            # ok thischunk turned into a whole thing, but need to rasterize each layer the same way
            # ended up writing a function to do so, come back to this if breaking
            eta <- my_corrected_ppi$data$VIR
            rcf <- my_corrected_ppi$data$Range_Correction_Filter
            estv <- my_corrected_ppi$data$eta_sum_to_VIR_Filter
            
            config_rast <- function(x) {
              dim(x) <- c(dimy, dimx)
              x <- t(apply(x, 2, rev))[, c(dimy:1)]
              r <- rast(x)
              ext(r) <- ext(my_corrected_ppi$data)
              crs(r) <- "+proj=longlat +datum=WGS84 +no_defs"
              r
            }
            
            layers <- lapply(list(r_eta = eta, r_rcf = rcf, r_estv = estv), config_rast)
            list2env(layers, envir = environment())
            
            # reproject weather layer to match
            r_weather <- project(r_weather_binary, r_eta)
            r_weather <- resample(r_weather, r_eta, method = "near")
            
            # combine and write
            r_stack <- rast(list(r_eta, r_rcf, r_estv, r_weather))
            names(r_stack) <- c("eta_sum", "rcf", "estv", "weather")
            
            # write the raster stack
            writeRaster(
              r_stack,
              filename = file.path(dir_processed, paste0(file_name, ".tif")),
              overwrite = TRUE
            )
            
            # I kept having RAM/swap space issue so aggresivley removed temp files after each loop
            # get rid of scan-specific objects to free memory after writing output
            rm(mistnet_pvol, example_vp, my_corrected_ppi,
               eta, rcf, r_eta, r_rcf, r_estv, r_stack,
               weather_scans, weather_layers, r_weather_raw,
               r_weather_binary, r_weather, r1_terra)
            gc(full = TRUE, reset = TRUE)
            
            # to keep track if code breaks, move raw files to 'graveyard' after processing
            graveyard_dir <- file.path(nexrad_dir, radar, "stopover", "raw", "graveyard")
            dir.create(graveyard_dir, recursive = TRUE, showWarnings = FALSE)
            
            file.rename(
              from = f,
              to   = file.path(graveyard_dir, file_name)
            )
            
            message("finished: ", file_name)
            
          }, error = function(e) {
            message(
              "skipped: ", file_name,
              " — error: ", e$message
            )
          })
        }, .options = furrr_options(seed = TRUE))
      }, error = function(e) {
        message("SWAP FILE LIMIT ERROR:", e$message)
        plan(sequential)
        gc(full = TRUE, reset = TRUE)
      })
    }
  }
}

plan(sequential)
