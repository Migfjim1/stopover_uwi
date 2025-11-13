# run setup script to install necessary packages
source("code/setup.R")

# define parent directory
parent_dir <- "/Users/mjimenez/Desktop/stopover_uwi/data/wind"
out_dir <- "/Users/mjimenez/Desktop/stopover_uwi/data/wind/compiled"

# define the subfolder you want to start with
subfolder <- "direction_100m"

# construct full folder path
folder_path <- file.path(parent_dir, subfolder)

# extract variable and height from folder name
variable <- ifelse(grepl("speed", subfolder), "speed", "direction")
height   <- gsub(".*_(\\d+)m.*", "\\1", subfolder)

# list all csv files in that folder
csv_files <- list.files(folder_path, pattern = "\\.csv$", full.names = TRUE)

# loop through files, clean each, and combine
all_data <- lapply(csv_files, function(f) {
  
  df <- read.csv(f, header = FALSE, stringsAsFactors = FALSE)
  
  # extract metadata
  metadata <- df[1, ]
  
  # delete row 1, make row 2 header, remove cols 7–10
  names(df) <- df[2, ]
  df <- df[-c(1, 2), -c(7:10)]
  
  # add lat/lon, variable, height
  df$longitude <- metadata[, 8]
  df$latitude  <- metadata[, 10]
  df$height    <- height
  
  df
})

# bind all dfs into one big df
final_df <- bind_rows(all_data)

# create datetime field
final_df$datetime <- as.POSIXct(
  paste(
    final_df$Year,
    final_df$Month,
    final_df$Day,
    sprintf("%02d", as.numeric(final_df$Hour)),
    sprintf("%02d", as.numeric(final_df$Minute)),
    sep = "-"
  ),
  format = "%Y-%m-%d-%H-%M",
  tz = "UTC"
)

final_df$datetime <- format(final_df$datetime, "%Y-%m-%d %H:%M:%S") # for some reason need to format this again

# drop the original columns
final_df <- final_df[, !(names(final_df) %in% c("Year","Month","Day","Hour","Minute"))]

# rename variable value field
names(final_df)[1] <- variable

# save df
write.csv(final_df, file.path(out_dir, paste0(subfolder, ".csv")), row.names = FALSE)
