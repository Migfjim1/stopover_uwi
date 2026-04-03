# run setup script to install necessary packages
source("code/setup.R")

library(dplyr)
library(purrr)
library(stringr)
library(lubridate)

seasons <- c("spring", "fall")

for (season in seasons) {
  
  gam_df_fold <- file.path(
    "/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/dfs",
    season
  )
  
  files <- list.files(
    gam_df_fold,
    pattern = "^gam_df_.*\\.csv$",
    full.names = TRUE
  )
  
  gam_df <- map_dfr(files, function(f) {
    read.csv(f) %>%
      mutate(year = as.integer(str_extract(f, "[0-9]{4}")))
  })
  
  # ensure datetime fields are correct
  gam_df <- gam_df %>%
    mutate(
      sunset   = ymd_hms(sunset, tz = "UTC"),
      sunrise  = ymd_hms(sunrise, tz = "UTC"),
      datetime = ymd_hms(datetime, tz = "UTC")
    )
  
  # recreate samplingperiod exactly as in original script
  gam_df <- gam_df %>%
    group_by(sunset, sunrise) %>%
    mutate(samplingperiod = factor(cur_group_id())) %>%
    ungroup()
  
  # output file
  out_folder <- file.path(
    "/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/gam_inputs"
  )
  
  dir.create(out_folder, recursive = TRUE, showWarnings = FALSE)
  
  saveRDS(
    gam_df,
    file.path(out_folder, paste0("gam_inputs_", season, ".rds"))
  )
}
