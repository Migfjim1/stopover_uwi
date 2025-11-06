# run setup script to install necessary packages
source("code/setup.R")

#setup env
radar_meta=read.csv("/Users/mjimenez/Desktop/stopover_uwi/data/nexrad_site_list_with_utm.csv")

## create file list for loop
dirs <- list.dirs("/Users/mjimenez/Desktop/stopover_uwi/data/exodus_sweeps")
loop_files=list.files(dirs, pattern = ".tif", full.names = T)

gam_df <- data.frame()  # start with empty df

# loop through all corrected nexrad files
for(i in loop_files) {
  rast <- rast(i)
  # write filename
  filename <- sub("\\.tif$", "", basename(i))
  # create datetime and sep into date and time
  datetime <- as.POSIXct(substr(filename, 5, 12) |> paste0(substr(filename, 14, 19)), format = "%Y%m%d%H%M%S", tz = "UTC")
  date <- as.Date(datetime)
  time <- format(datetime, format = "%H:%M:%S")
  # calculate sunset and sunrise for site
  site <- substr(filename,2,4)
  radar_loc=subset(radar_meta,SITE==site)
  lat=radar_loc$LATITUDE_N
  lon=-radar_loc$LONGITUDE_W
  # count pixels removed
  max_pixels <- as.numeric(global(!is.na(rast), sum))
  num_removed <-  as.numeric(global(rast == -99, sum, na.rm = TRUE))
  pixels_not_rain <- max_pixels-num_removed
  # make a version with no -99s
  rast_clean <- rast
  rast_clean[rast_clean == -99] <- NA
  # get mean/median eta values
  mean_eta <- as.numeric(global(rast_clean, mean, na.rm = TRUE))
  median_eta <- as.numeric(global(rast_clean, median, na.rm = TRUE))
  
  # create one-row df
  row <- data.frame(
    filename = filename,
    mean_eta = mean_eta,
    median_eta = median_eta,
    max_pixels = max_pixels,
    pixels_not_rain = pixels_not_rain
  )
  
  # append to gam_df
  gam_df <- rbind(gam_df, row)
}
    
  ### LEFT OFF HERE - WTF THESE SUNSET/SUNRISE TIMES DON'T WORK
  sunset_time <- sunset(date, lon, lat, tz = "UTC", force_tz = TRUE) # local sunset time in UTC
  sunrise_time <- sunrise(date-1, lon, lat, tz = "UTC", force_tz = TRUE) # local sunset time in UTC
  # count number of removed pixels
  rast$layer_rem<-ifelse(rast$layer==-99, 1, 0)
  removed_sum<-radar_extract%>%group_by(ID)%>%summarise(sum_rem=sum(layer_rem))
  # calculate mean and sample size for each buffer
  radar_extract$layer<-ifelse(radar_extract$layer==-99, 0, radar_extract$layer)
  buffer_sum_i<-radar_extract%>%group_by(ID)%>%summarise(mean_eta_corrected=mean(layer, na.rm=TRUE), sample_size=n())
  # merge fields into corrected dataframe
  buffer_sum_i<-merge(buffer_sum_i,removed_sum,by="ID")
  buffer_sum_i<-cbind(datetime_adj,date, site,buffer_sum_i)
  corrected_df<-rbind(corrected_df,buffer_sum_i)
}