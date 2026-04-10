# SCRIPT I USED TO COOKIE CUT TO CITY BUT AVOID HOLES
# NEED OT ADD TO blockxclut script

library(sf)

fill_holes <- function(geom) {
  polys <- lapply(st_geometry(geom), function(g) {
    if (inherits(g, "MULTIPOLYGON")) {
      parts <- lapply(g, function(part) {
        st_polygon(list(part[[1]]))
      })
      st_multipolygon(parts)
    } else {
      st_polygon(list(g[[1]]))
    }
  })
  st_sfc(polys, crs = st_crs(geom))
}

# --- Paths ---
base <- "/Volumes/malort2/stopover_uwi/data"

input_files <- c(
  file.path(base, "nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_quantiles_2019.gpkg"),
  file.path(base, "nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_quantiles_2020.gpkg")
)

boundary_path <- file.path(base, "city_select/city_bounds/tl_2025_us_uac20.shp")
output_dir    <- file.path(base, "nexrad/KLOT/clutter/masks")

# --- Load, subset, union, and fill holes ---
boundary   <- st_read(boundary_path)
clip_union <- st_union(boundary[boundary$GEOID20 == "16264", ])
clip_geom  <- fill_holes(st_as_sf(clip_union))

# --- Clip each file ---
for (fp in input_files) {
  gdf <- st_read(fp)
  
  clip_proj <- st_transform(clip_geom, st_crs(gdf))
  clipped   <- st_intersection(gdf, clip_proj)
  
  year     <- sub(".*_(\\d{4})\\.gpkg$", "\\1", basename(fp))
  out_path <- file.path(output_dir, paste0("KLOT_100km_super_grid_clutter_quantiles_", year, "_clipped.gpkg"))
  
  st_write(clipped, out_path, driver = "GPKG", delete_dsn = TRUE)
  cat("Saved:", out_path, "\n")
}

cat("Done.\n")