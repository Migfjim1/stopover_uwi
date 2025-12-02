# run setup script to install necessary packages
source("code/setup.R")

# set compiled data folder path
comp_fold<-"/Users/mjimenez/Desktop/stopover_uwi/data/wind/compiled"

# set variable
variable<-"direction"

# read in dfs
var_10<-read.csv(file.path(comp_fold, paste0(variable,"_10m.csv")))
var_100<-read.csv(file.path(comp_fold, paste0(variable,"_100m.csv")))
var_200<-read.csv(file.path(comp_fold, paste0(variable,"_200m.csv")))

################## correlation across altitudes ################## 
# need to merge into mega df
assign(
  paste0("merged_", variable),
  var_10 %>%
    dplyr::select(datetime, longitude, latitude, variable) %>%
    dplyr::rename(var_10 = variable) %>%
    dplyr::inner_join(
      var_100 %>%
        dplyr::select(datetime, longitude, latitude, variable) %>%
        dplyr::rename(var_100 = variable),
      by = c("datetime", "longitude", "latitude")
    ) %>%
    dplyr::inner_join(
      var_200 %>%
        dplyr::select(datetime, longitude, latitude, variable) %>%
        dplyr::rename(var_200 = variable),
      by = c("datetime", "longitude", "latitude")
    )
)

# calc simple correlations
cor(
  get(paste0("merged_", variable))[, c("var_10", "var_100", "var_200")],
  use = "pairwise.complete.obs"
)

# correlation viz
corrplot(cor(get(paste0("merged_", variable))[, c("var_10", "var_100", "var_200")], use = "pairwise.complete.obs"),
         method = "color", addCoef.col = "black", number.cex = 0.8)

################## mean/spread of values during migration ##################
# NOTE: need both speed and direction data here, so loading both. Treat as a new section
# moving forward using 100m
dir_100<-read.csv(file.path(comp_fold, "direction_100m.csv"))
speed_100<-read.csv(file.path(comp_fold, "speed_100m.csv"))

# create a wind df
wind_100 <- dplyr::left_join(
  dir_100,
  dplyr::select(speed_100, longitude, latitude, height, datetime, speed),
  by = c("longitude", "latitude", "height", "datetime")
)

# subset to migration seasons
wind_100$datetime <- as.POSIXct(wind_100$datetime, format = "%Y-%m-%d %H:%M:%S", tz = "UTC") # datetime was a character, conv to date

# add season field
wind_100_szn <- wind_100 %>%
  mutate(
    season = case_when(
      # spring: mar 15 – jun 16
      (month(datetime) == 3 & day(datetime) >= 15) |
        (month(datetime) %in% 4:5) |
        (month(datetime) == 6 & day(datetime) <= 16) ~ "spring",
      
      # fall: aug 15 – nov 16
      (month(datetime) == 8 & day(datetime) >= 15) |
        (month(datetime) %in% 9:10) |
        (month(datetime) == 11 & day(datetime) <= 16) ~ "fall",
      
      TRUE ~ NA_character_   # anything outside these ranges
    )
  ) %>%
  filter(!is.na(season))

# create u and v dims
wind_100_szn <- wind_100_szn %>%
  mutate(
    dir_rad = direction * pi / 180,  # convert degrees to radians
    u = -speed * sin(dir_rad),
    v = -speed * cos(dir_rad)
  ) %>%
  dplyr::select(-dir_rad)  

wind_summary <- wind_100_szn %>%
  group_by(season, datetime) %>%
  summarise(
    mean_u   = mean(u, na.rm = TRUE),
    sd_u   = sd(u, na.rm = TRUE),
    mean_v   = mean(v, na.rm = TRUE),
    sd_v   = sd(v, na.rm = TRUE),
    mean_dir   = mean(direction, na.rm = TRUE),
    sd_dir     = sd(direction, na.rm = TRUE),
    mean_speed = mean(speed, na.rm = TRUE),
    sd_speed   = sd(speed, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(wind_summary, "/Users/mjimenez/Desktop/stopover_uwi/data/wind/wind_summary.csv", row.names = FALSE)

# basic hist just to give a sense of data spread per season
ggplot(wind_summary, aes(x = mean_speed, fill = season)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 50) +
  labs(x = "mean wind speed (m/s)", y = "count") +
  theme_minimal()

ggplot(wind_summary, aes(x = mean_dir, fill = season)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 50) +
  labs(x = "mean wind direction (m/s)", y = "count") +
  theme_minimal()
