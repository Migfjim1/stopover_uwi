# ORIGINALLY THIS SCRIPT WAS TO DOWNLOAD A SINGLE PVOL FROM EVERY RADAR AND MAKE A RASTER OF RADAR COVERAGE
# COULD NOT MATCH STOPOVER OUTPUT RESOLUTION/CRS SO ABANDONED THIS IDEA - SCRIPT SHOULD RUN BUT DID NOT USE OUTPUT
# run setup script to install necessary packages
source("code/setup.R")

# create list of radar codes
radar_codes <- c(
  "ABR","ABX","AKQ","AMA","AMX","APX","ARX","ATX","BBX","BGM","BHX","BIS","BLX","BMX","BOX","BRO",
  "BUF","BYX","CAE","CBW","CBX","CCX","CLE","CLX","CRP","CXX","CYS","DAX","DDC","DFX","DIX","DLH",
  "DMX","DOX","DTX","DVN","DYX","EAX","EMX","ENX","EOX","EPZ","ESX","EVX","EWX","EYX","FCX","FDR",
  "FDX","FFC","FSD","FSX","FTG","FWS","GGW","GJX","GLD","GRB","GRK","GRR","GSP","GWX","GYX","HDX",
  "HGX","HNX","HPX","HTX","ICT","ICX","ILN","ILX","IND","INX","IWA","IWX","JAX","JGX","JKL","LBB",
  "LCH","LIX","LNX","LOT","LRX","LSX","LTX","LVX","LWX","LZK","MAF","MAX","MBX","MHX","MKX","MLB",
  "MOB","MPX","MQT","MRX","MSX","MTX","MUX","MVX","MXX","NKX","NQA","OAX","OHX","OKX","OTX","PAH",
  "PBZ","PDT","POE","PUX","RAX","RGX","RIW","RLX","RTX","SFX","SGF","SHV","SJT","SOX","SRX","TBW",
  "TFX","TLH","TLX","TWX","TYX","UDX","UEX","VAX","VBX","VNX","VTX","YUX","DGX","LGX","VWX")

radar_codes <- c("LOT")

# set base folder, year/season, initialize a raster and template
base_folder <- "/Volumes/Expansion/stopover_uwi/data/city_selection"
year <- 2020
season <- "fall"
merged_raster <- NULL

# make an empty template with your desired res and crs
template <- rast(
  xmin = -130, xmax = -60,
  ymin = 20,  ymax = 55,
  resolution = 0.00952381,
  crs = "EPSG:4326"
)

for (radar_code in radar_codes) {
  
  path <- file.path(base_folder, paste0("K", radar_code), year, season)
  if (!dir.exists(path)) next
  
  files <- list.files(path, pattern = "_V06$", full.names = TRUE)
  if (length(files) == 0) next
  
  cat("processing:", radar_code, "\n")
  
  r <- tryCatch({
    
    pvol <- read_pvolfile(files[1])
    scan <- get_scan(pvol, 0.5)
    
    r_native <- terra::rast(scan_to_raster(scan))
    
    # KEY STEP — project from AEQD → EPSG:4326
    terra::project(r_native, template, method = "near")
    
  }, error=function(e) NULL)
  
  if (is.null(r)) next
  
  if (is.null(merged_raster)) {
    merged_raster <- r
  } else {
    merged_raster <- terra::mosaic(merged_raster, r, fun="max")
  }
}

plot(merged_raster)

writeRaster(merged_raster, "/Users/mjimenez/Desktop/seg_tifs/seg3.tif", overwrite=TRUE)



merged_raster <- NULL
output_res <- 5997  # approximate native resolution in meters

for (radar_code in radar_codes) {
  
  path <- file.path(base_folder, paste0("K", radar_code), year, season)
  cat("processing:", radar_code, "\n")
  
  if (!dir.exists(path)) next
  
  files <- list.files(path, pattern = "_V06$", full.names = TRUE)
  if (length(files) == 0) next
  
  rast_layer <- tryCatch({
    pvol <- read_pvolfile(files[1])
    scan <- get_scan(pvol, 0.5)
    r <- terra::rast(scan_to_raster(scan))
    
    # make sure resolution is close to native
    r <- terra::resample(r, r, method = "near") # essentially keeps native grid
    
    r
  }, error = function(e) {
    cat("  failed\n")
    return(NULL)
  })
  
  if (is.null(rast_layer)) next
  
  # ----------------------------
  # mosaic while keeping native extent
  # ----------------------------
  if (is.null(merged_raster)) {
    merged_raster <- rast_layer
  } else {
    merged_raster <- terra::mosaic(
      merged_raster, 
      rast_layer, 
      fun = "max"
    )
  }
}

# optional: project to WGS84 lat/lon if needed
merged_raster <- terra::project(merged_raster, "EPSG:4326")

