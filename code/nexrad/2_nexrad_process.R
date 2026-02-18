# run setup script to install necessary packages
source("code/setup.R")

# update docker
update_docker(mistnet=TRUE)

#this is the raster that it extracts to
mltplry=4

# set up env
base_dir <- "/Volumes/malort2/stopover_uwi/data"
radar_meta <- read.csv(paste0(base_dir, "/nexrad_site_list_with_utm.csv"))
nexrad_dir <- paste0(base_dir, "/nexrad")
raw_folder <- file.path(nexrad_dir, "KLOT/stopover/raw/2023/spring")
city_id <- 16264 # set this based on the GEOID20 field in tig_df

############ set range and azimuth based on tiger bounds ###############
# read in single pvol to format, convert to spatial scan
pvol <- raw_folder %>%
  list.files(full.names = TRUE) %>%
  .[!str_detect(., "_MDM$")] %>%   
  .[1] %>%                         
  read_pvolfile()

scan<-get_scan(pvol, 0.5)
scan_sp<-scan_to_spatial(scan)

# tig bound subset
tig_bound <- vect("/Volumes/malort1/stopover_uwi/data/city_bounds/tl_2025_us_uac20.shp")
tig_bound <- tig_bound[tig_bound$GEOID20 == 16264, ]
city_range <- vect(scan_sp)[project(tig_bound, crs(scan_sp)), ]

# set b
tig_range_min <- min(city_range$range)
tig_range_max <- max(city_range$range)
tig_azim_min <- min(city_range$azim)
tig_azim_max <- max(city_range$azim)
#######################################################################

# set parameters for forloop
radar_sites <- c("KLOT")
years <- c(2019, 2020, 2021, 2022, 2023)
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
      
      for (f in radar_files) {
        
        file_name <- basename(f)
        message("processing: ", r, " | ", yr, " | ", ssn, " | ", file_name)
        
        tryCatch({
          
          mistnet_pvol <- apply_mistnet(
            file = f,
            verbose = FALSE,
            mistnet_elevations = c(0.5, 1.5, 2.5, 3.5, 4.5)
          )
          
          example_vp <- calculate_vp(
            f,
            range_min = tig_range_min,
            range_max = tig_range_max,
            azim_min = tig_azim_min,
            azim_max = tig_azim_max,
            n_layer = 25,
            mistnet = TRUE
          )
          
          my_corrected_ppi <- integrate_to_ppi(
            mistnet_pvol,
            example_vp,
            raster = r1
          )
          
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
          
          # combine and write
          r_stack <- rast(list(r_eta, r_rcf))
          names(r_stack) <- c("eta_sum", "rcf")
          
          writeRaster(
            r_stack,
            filename = file.path(dir_processed, paste0(file_name, ".tif")),
            overwrite = TRUE
          )
          
          graveyard_dir <- file.path(nexrad_dir, r, "stopover", "raw", "graveyard") # create gravyard for processed files, this is to keep track if script gets stopped for some reason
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
      }
    }
  }
}