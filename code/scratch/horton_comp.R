source("code/setup.R")

# ── Read data ──────────────────────────────────────────────────────────────────
r <- rast("/Users/mjimenez/Downloads/spring_stopover_2500_v9(1).tif")
v <- vect("/Volumes/malort2/stopover_uwi/data/city_select/city_bounds/tl_2025_us_uac20.shp")

# ── Align CRS ──────────────────────────────────────────────────────────────────
v <- project(v, crs(r))
v <- v[, c("NAME20", "GEOID20")]

# ── Subset to specific GEOID20 ─────────────────────────────────────────────────
target_geoid <- "16264"          # ← change this
v <- v[v$GEOID20 == target_geoid, ]

# ── Crop & mask raster to polygon extent ──────────────────────────────────────
r_crop <- crop(r, v)          # clip to bounding box of all polygons
r_mask <- mask(r_crop, v)     # set cells outside polygons to NA

# ── Save outputs ──────────────────────────────────────────────────────────────
writeRaster(r_mask,
            "/Users/mjimenez/Desktop/horton_comps/fall_stopover_horton_chicago.tif",
            overwrite = TRUE)
