source("code/setup.R")

in_dir<-"data/nexrad_scans"
raster_dir<-"data/rasters"
csv_dir<-"data/csvs"

# download nexrad pvols
#download_pvolfiles(date_min = ymd_hms("20231005 200000"),
#                   date_max = ymd_hms("20231006 030000"),
#                   radar = "KLOT",
#                   directory = "data/nexrad_scans")

# convert to rasters/csvs and save
file_list <- list.files(
  c("data/nexrad_scans/2023/10/05/KLOT", 
    "data/nexrad_scans/2023/10/06/KLOT"), 
  full.names = TRUE
)

for (file in file_list) {
  # extract filename without directory
  base <- tools::file_path_sans_ext(basename(file))
  
  # read polar volume
  pvol <- read_pvolfile(file)
  scan <- get_scan(pvol, 1)
  raster_scan <- scan_to_raster(scan, nx = 300, ny = 300, param = "DBZH")
  
  # convert to dataframe and filter
  scan_df <- as.data.frame(raster_scan, xy = TRUE)
  scan_df_filtered <- scan_df %>%
    filter(!is.na(DBZH))
  
  # save as csv
  rast_file <- file.path(raster_dir, paste0(base, ".tif"))
  csv_file <- file.path(csv_dir, paste0(base, ".csv"))
  write.csv(scan_df_filtered, csv_file, row.names = FALSE)
  writeRaster(raster_scan, rast_file)
  
  message("saved: ", out_file)
}