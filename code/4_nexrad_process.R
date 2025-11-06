# run setup script to install necessary packages
source("code/setup.R")

# update docker
update_docker(mistnet=TRUE)

#this is the raster that it extracts to
mltplry=4

# set up env
radar_meta=read.csv("/Users/mjimenez/Desktop/stopover_uwi/data/nexrad_site_list_with_utm.csv")
dir="/Users/mjimenez/Desktop/stopover_uwi/data/RadarData/KLOT/stopover/raw"
dir_output="/Users/mjimenez/Desktop/stopover_uwi/data/exodus_sweeps"
filestart   <- "data/RadarData"     # base folder containing NEXRAD data structure
radar_sites       <- c("LOT")                                        # 3-letter NEXRAD site code 
stopover_dir <- paste0(filestart, "/K", radar, "/stopover/")        # folder for clutter summary files
stopover_raw <- paste0(stopover_dir, "raw")                 # folder for raw downloaded radar files


for(r in radar_sites){
  radar_loc=subset(radar_meta,SITE==r)
  lat=radar_loc$LATITUDE_N
  lon=-radar_loc$LONGITUDE_W
  r1 <- raster(nrows=105*mltplry, ncols=105*mltplry, xmn=-lon-2, xmx=-lon+2, ymn=lat-2, ymx=lat+2)
  dimx=dim(r1)[1]
  dimy=dim(r1)[2]
  
  radar_files <- list.files(stopover_raw, full.names = TRUE)
  radar_files <- radar_files[!grepl("_MDM", radar_files)] # drop MDM files

  for(f in radar_files){
    
    file_name <- basename(f)
    
    mistnet_pvol <- apply_mistnet(file=f, verbose = F,
                                  mistnet_elevations = c(0.5, 1.5, 2.5, 3.5, 4.5))
    
    
    # print summary info for the segmented elevation scan at 0.5 degree,
    # verify new parameters BIOLOGY, WEATHER, BACKGROUND and CELL have been added:
    my_scan <- get_scan(mistnet_pvol, 0.5)
    
    my_ppi <- project_as_ppi(my_scan, raster=r1)
    
    # look into differences in range corrected w Guo vs. Horton
    example_vp=calculate_vp(f,mistnet = T,  n_layer = 25) 
    my_corrected_ppi <- integrate_to_ppi(mistnet_pvol, example_vp,  raster=r1)
    range(my_corrected_ppi$data$R,  na.rm = T)
    
    # converting eta 
    # check wavelengths + K values
    my_ppi$data$ETA= dbz_to_eta(my_ppi$data$DBZH, wavelength= 10.7, K = 0.93)
    plot(my_ppi, param = "ETA")
    my_ppi$data$CELL=ifelse(my_ppi$data$CELL>0, 0 , 1)
    
    # clean up
    # consistency with <- vs. = 
    my_corrected_ppi$data$Range_Correction_Filter=ifelse(my_corrected_ppi$data$R>10, -99 , 1)
    my_ppi$data$bio_only=my_ppi$data$CELL*my_corrected_ppi$data$VIR
    my_ppi$data$bio_only_eta=my_ppi$data$CELL*my_ppi$data$ETA
    my_ppi$data$Range_Correction_Filter=my_ppi$data$CELL*my_corrected_ppi$data$Range_Correction_Filter
    my_ppi$data$Range_Correction_Filter=ifelse(my_ppi$data$Range_Correction_Filter==-99, NA , my_ppi$data$Range_Correction_Filter)
    my_ppi$data$bio_only=my_ppi$data$Range_Correction_Filter*my_ppi$data$bio_only
    
    # plots to check
    plot(my_ppi, param = "DBZH") 
    plot(my_ppi, param = "bio_only")
    plot(my_ppi, param = "bio_only_eta")
    
    #formats range corrected raster
    z=(my_ppi$data$bio_only) 
    dim(z) <- c(dimy, dimx)  ## (rows, cols)
    rotate <- function(x) t(apply(x, 2, rev))
    z=rotate(((z)))
    z<-z[,c(dimy:1)]
    raster_for_eta_range <- raster(z)
    extent(raster_for_eta_range) <-my_ppi$data@bbox
    
    raster_for_eta_range@data@values=ifelse(raster_for_eta_range@data@values==0, -99,raster_for_eta_range@data@values)
    
    crs(raster_for_eta_range) <- "+proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0" 
    writeRaster(raster_for_eta_range, paste(dir_output,paste(file_name, ".tif", sep = ""),sep="/"), format="GTiff", overwrite=TRUE)
  }
}
