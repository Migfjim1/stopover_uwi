# run setup script to install necessary packages
source("code/setup.R")

# read data
r <- rast("/Volumes/Expansion/fromkyle/fall_stopover_2500_v9.tif")
v <- vect("/Volumes/Expansion/stopover_uwi/data/city_bounds/tl_2025_us_uac20.shp")

# reproject polygons to match raster if needed
v <- project(v, crs(r))

# keep only needed fields
v <- v[, c("NAME20", "GEOID20")]

# rasterize each field
name_r  <- rasterize(v, r, field = "NAME20",  touches = TRUE)
geoid_r <- rasterize(v, r, field = "GEOID20", touches = TRUE)

# stack together
out <- c(name_r, geoid_r)
names(out) <- c("NAME20", "GEOID20")

# make it a spatial polygon instead
out_poly <- terra::as.polygons(out)
out_poly <- sf::st_as_sf(out_poly)

st_write(
  out_poly,
  "/Users/mjimenez/Desktop/seg_tifs/tigbound_nexrad_grid.gpkg",
  delete_dsn = TRUE
)

writeRaster(out, "/Users/mjimenez/Desktop/seg_tifs/tigbound_nexrad_grid.tif", overwrite=TRUE)
