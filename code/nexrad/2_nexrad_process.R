# run setup script to install necessary packages
source("code/setup.R")

# loading from github for updated integrate_to_ppo function
#devtools::install_github("adokter/bioRad", ref = "integrate_to_ppi_ground")

# update docker
update_docker(mistnet=TRUE)
terraOptions(tempdir = "/Volumes/malort2/tmp")
parallel::detectCores() #check how many cores you have free
n_workers <- 10 # set cores you want to use - just make sure sum of all sessions doesn't exceed above 
plan(multisession, workers = n_workers)

#this is the raster that it extracts to
mltplry=4

# set up env
base_dir <- "/Volumes/malort2/stopover_uwi/data"
radar_meta <- read.csv(paste0(base_dir, "/nexrad_site_list_with_utm.csv"))
nexrad_dir <- paste0(base_dir, "/nexrad")
raw_folder <- file.path(nexrad_dir, "KLOT/stopover/raw") 

# set parameters for forloop
radar_sites <- c("KLOT")
years <- c(2020)
seasons <- c("spring", "fall")

# run forloop
for (r in radar_sites) {
  
  radar_loc <- subset(radar_meta, SITE == gsub("^K", "", r))
  lat <- radar_loc$LATITUDE_N
  lon <- -radar_loc$LONGITUDE_W
  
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
  
  for (yr in years) {
    for (ssn in seasons) {
      
      dir_raw <- file.path(
        nexrad_dir, r, "stopover", "raw", yr, ssn
      )
      
      if (!dir.exists(dir_raw)) {
        message("skipping missing dir: ", dir_raw)
        next
      }
      
      dir_processed_base <- file.path(
        nexrad_dir, r, "stopover", "processed"
      )
      
      dir_processed <- file.path(
        dir_processed_base, yr, ssn
      )
      
      dir.create(dir_processed, recursive = TRUE, showWarnings = FALSE)
      
      radar_files <- list.files(dir_raw, full.names = TRUE)
      radar_files <- radar_files[!grepl("_MDM", radar_files)]
      
      future_walk(radar_files, function(f) {

        file_name <- basename(f)
        message("processing: ", r, " | ", yr, " | ", ssn, " | ", file_name)
        
        tryCatch({
          
          mistnet_pvol <- apply_mistnet(
            file = f,
            verbose = FALSE,
            mistnet_elevations = c(0.5, 1.5, 2.5, 3.5, 4.5)
          )
          
          # get weather layer
          r1_terra <- rast(r1)  
          # filt to mistnet_elevations (w/ WEATHER)
          weather_scans <- Filter(function(s) "WEATHER" %in% names(s$params), mistnet_pvol$scans)
          
          #convert to spatial
          weather_layers <- lapply(weather_scans, function(s) {
            sp <- scan_to_spatial(s)
            v  <- vect(sp)
            v  <- project(v, crs(r1_terra))  # reproject to match r1_terra
            r  <- rasterize(v, r1_terra, field = "WEATHER", fun = "max")
            return(r)
          })
          
          # combine and classify weather using 0.45 threshold
          r_weather_raw <- do.call(mosaic, c(weather_layers, fun = "max"))
          r_weather_binary <- ifel(r_weather_raw > 0.45, 1, 0)
          
          example_vp <- calculate_vp(
            f,
            n_layer = 25,
            mistnet = TRUE
          )
          
          my_corrected_ppi <- integrate_to_ppi(
            mistnet_pvol,
            example_vp,
            raster = r1
          )
          
          # # test
          # length(my_corrected_ppi$data$eta_sum_to_VIR)
          # sum(my_corrected_ppi$data$eta_sum_to_VIR >= 15, na.rm = TRUE)
          # #
          
          my_corrected_ppi$data$Range_Correction_Filter <- ifelse(
            my_corrected_ppi$data$R > 10, -99, 1
          )
          
          eta <- my_corrected_ppi$data$VIR
          rcf <- my_corrected_ppi$data$Range_Correction_Filter
          
          dim(eta) <- c(dimy, dimx)
          dim(rcf) <- c(dimy, dimx)
          
          rotate <- function(x) t(apply(x, 2, rev))
          eta <- rotate(eta)[, c(dimy:1)]
          rcf <- rotate(rcf)[, c(dimy:1)]
          
          r_eta <- rast(eta)
          r_rcf <- rast(rcf)
          
          ext(r_eta) <- ext(my_corrected_ppi$data)
          ext(r_rcf) <- ext(my_corrected_ppi$data)
          crs(r_eta) <- "+proj=longlat +datum=WGS84 +no_defs"
          crs(r_rcf) <- "+proj=longlat +datum=WGS84 +no_defs"
          
          # reproject weather layer to match
          r_weather <- project(r_weather_binary, r_eta)
          r_weather <- resample(r_weather, r_eta, method = "near")
          
          # combine and write
          r_stack <- rast(list(r_eta, r_rcf, r_weather))
          names(r_stack) <- c("eta_sum", "rcf", "weather")
          
          writeRaster(
            r_stack,
            filename = file.path(dir_processed, paste0(file_name, ".tif")),
            overwrite = TRUE
          )
          
          # clean up large objects from memory after writing output
          rm(mistnet_pvol, example_vp, my_corrected_ppi,
             eta, rcf, r_eta, r_rcf, r_stack)
          gc()
          
          graveyard_dir <- file.path(nexrad_dir, r, "stopover", "raw", "graveyard")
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
    }
  }
}
