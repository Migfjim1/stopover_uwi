# run setup script to install necessary packages
source("code/setup.R")

# read in tiger .shp 
tiger<-st_read("/Users/mjimenez/Downloads/tl_2025_us_uac20/tl_2025_us_uac20.shp")
# convert to terra vect for easier raster extraction
tiger_v <- vect(tiger)

# read in nexrad clutter masks and combine into one stack
folder <- "/Volumes/Mikko2/csu/phd/imac/downloads/raster_all_lowest_eta_less"

tifs <- list.files(folder, pattern = "\\.tif$", full.names = TRUE)

r_list <- lapply(tifs, rast)

# THIS is the one command you want
m <- do.call(merge, r_list)


# make sure CRS match
if (st_crs(tiger)$epsg != crs(m, proj=TRUE)) {
  tiger <- st_transform(tiger, crs(m))
}

# extract raster values per polygon as a list
vals <- terra::extract(m, tiger_v)

# extract returns a dataframe: first column ID, then raster values
# calculate proportion of zeros for each polygon
prop_covered <- sapply(split(vals[, -1], vals$ID), function(x) {
  valid_cells <- !is.na(x)       # ignore NA
  if (sum(valid_cells) == 0) return(NA)  # no valid data
  sum(x[valid_cells] == 0) / sum(valid_cells)
})

# attach to tiger
tiger$prop_covered <- prop_covered

tiger_df_clean <- tiger %>%
  st_drop_geometry() %>%   # remove geometry column completely
  as.data.frame()          # ensure it’s a plain df

# write CSV with explicit options
write.csv(tiger_df_clean,
          "/Users/mjimenez/Desktop/tiger_cov.csv",
          row.names = FALSE,
          na = "")              