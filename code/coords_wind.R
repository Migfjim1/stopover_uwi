# run setup script to install necessary packages
source("code/setup.R")

# set compiled data folder path
comp_fold<-"/Users/mjimenez/Desktop/stopover_uwi/data/wind/compiled"

# load wind data
dir_100<-read.csv(file.path(comp_fold, "direction_100m.csv"))
speed_100<-read.csv(file.path(comp_fold, "speed_100m.csv"))

# combine into one df
wind_100 <- dplyr::left_join(
  dir_100,
  dplyr::select(speed_100, longitude, latitude, height, datetime, speed),
  by = c("longitude", "latitude", "height", "datetime")
)

# convert to u and v components
wind_100 <- wind_100 %>%
  mutate(
    dir_rad = direction * pi / 180,  # convert degrees to radians
    u = -speed * sin(dir_rad),
    v = -speed * cos(dir_rad)
  ) %>%
  dplyr::select(-dir_rad)

# write a coord-based df 
write.csv(wind_100, "/Users/mjimenez/Desktop/stopover_uwi/data/wind/wind_coords.csv")



