# run setup script to install necessary packages
source("code/setup.R")

# update docker
update_docker(mistnet=TRUE)

#this is the raster that it extracts to
mltplry=4

# set up env
radar_meta=read.csv("/Users/mjimenez/Desktop/stopover_uwi/data/nexrad_site_list_with_utm.csv")
dir_raw="/Users/mjimenez/Desktop/stopover_uwi/data/nexrad/KLOT/stopover/raw"
dir_processed="/Users/mjimenez/Desktop/stopover_uwi/data/nexrad/KLOT/stopover/processed"
radar_sites       <- c("LOT")                                        # 3-letter NEXRAD site code 

for(r in radar_sites){
  radar_loc=subset(radar_meta,SITE==r)
  lat=radar_loc$LATITUDE_N
  lon=-radar_loc$LONGITUDE_W
  r1 <- raster(nrows=105*mltplry, ncols=105*mltplry, xmn=-lon-2, xmx=-lon+2, ymn=lat-2, ymx=lat+2)
  dimx=dim(r1)[1]
  dimy=dim(r1)[2]
  
  # create list of radar files, drop _MDM files
  radar_files <- list.files(dir_raw, full.names = TRUE)
  radar_files <- radar_files[!grepl("_MDM", radar_files)] # drop MDM files
  
  for(f in radar_files){
    
    file_name <- basename(f)
    message("processing: ", file_name)
    
    tryCatch({
      # apply mistnet algorithm (screen out precipitation)
      mistnet_pvol <- apply_mistnet(file=f, verbose = FALSE,
                                    mistnet_elevations = c(0.5, 1.5, 2.5, 3.5, 4.5))
      
      # calculate vertical profile and apply range correction on ppi
      # question 1: When/how to apply range correction based on R filter? Same re: 0.5 angle scan?
      # question 2: Am I missing a step re: eta conversion? (I'm taking that value from integrate_to_ppi)
      # question 3: Guo vs. Horton - range limit?
      example_vp <- calculate_vp(f, mistnet = TRUE, n_layer = 25) 
      my_corrected_ppi <- integrate_to_ppi(mistnet_pvol, example_vp, raster = r1) 

      # create a filter for voxels with adjustment factors less than 10
      # maybe arbitrary 
      my_corrected_ppi$data$Range_Correction_Filter <- ifelse(
        my_corrected_ppi$data$R > 10, -99, 1
      )
      
      # extract eta from the SpatialGridDataFrame
      eta <- my_corrected_ppi$data$eta_sum
      
      # reshape to matrix form
      dim(eta) <- c(dimy, dimx)
      
      # rotation helper
      rotate <- function(x) t(apply(x, 2, rev))
      
      # rotate and flip
      eta <- rotate(eta)[, c(dimy:1)]
      
      # turn matrices into terra rasters
      r_eta_t <- rast(eta)
      
      # set extent
      ext <- ext(my_corrected_ppi$data)
      ext(r_eta_t) <- ext
      
      # set crs
      crs(r_eta_t) <- "+proj=longlat +datum=WGS84 +no_defs"
      
      # make a SpatRaster with two layers
      r_stack <- c(r_eta_t)
      
      # apply layer names
      names(r_stack) <- c("eta")
      
      # write with terra
      writeRaster(
        r_stack,
        file.path(dir_processed, paste0(file_name, ".tif")),
        overwrite = TRUE
      )
      
      message("finished: ", file_name)
      
    }, error = function(e) {
      message("skipped: ", file_name, " — error: ", e$message)
    })
  }
}