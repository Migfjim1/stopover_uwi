library(sf)
library(terra)
library(dplyr)

# load rds file
rds <- readRDS("chicago_seg.rds")

# pull seg field, convert to vect -> raster
# need to ask Mason why not just output raster to begin with? Is this an unneccesary step?
rds_clean <- rds %>%
  mutate(
    segregation = as.numeric(ls),
  ) %>%
  ungroup()

vect_obj <- vect(rds_clean)

r_template <- rast(vect_obj, resolution = 1000)  # this creates temp raster to write to
r_seg <- rasterize(vect_obj, r_template, field = "segregation", fun = "mean") # this writes seg vector to that temp

# quick plot to make sure looks right
plot(r_seg, main = "segregation")

# write raster
writeRaster(r_seg, "data/seg_mods_data/chicago_seg.tif", overwrite=TRUE) 
