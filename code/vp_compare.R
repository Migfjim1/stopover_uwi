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
raw_folder <- file.path(nexrad_dir, "KLOT/stopover/raw/graveyard")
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
for (r in radar_sites) {}
  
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
  
  for (yr in years) {}
    for (ssn in seasons) {}
      
      dir_raw <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/raw/graveyard"
      
      if (!dir.exists(dir_raw)) {
        message("skipping missing dir: ", dir_raw)
        next
      }
    
      
      radar_files <- list.files(dir_raw, full.names = TRUE)
      radar_files <- radar_files[!grepl("_MDM", radar_files)]
      
      for (f in radar_files) {}
        
        file_name <- basename(f)
        message("processing: ", r, " | ", yr, " | ", ssn, " | ", file_name)
          
          mistnet_pvol <- apply_mistnet(
            file = f,
            verbose = FALSE,
            mistnet_elevations = c(0.5, 1.5, 2.5, 3.5, 4.5)
          )
          
          example_vp <- calculate_vp(
            f,
            n_layer = 25,
            h_layer = 200,
            mistnet = TRUE
          )
          
          example_vp_tig <- calculate_vp(
            f,
            range_min = tig_range_min,
            range_max = tig_range_max,
            azim_min = tig_azim_min,
            azim_max = tig_azim_max,
            n_layer = 25,
            h_layer = 200,
            mistnet = TRUE
          )
          
          plot(example_vp, main="vp_default")
          plot(example_vp_tig, main="vp_chicago_polygon")
          plot(example_vp, xlim=c(0,1.7), main="vp_default_subset")
          