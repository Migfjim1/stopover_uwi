library(bioRad)
library(sf)
library(terra)
library(rhdf5)

radar_id <- "KLOT"

# Representative radar file used only as a geometry template
template_file <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/stopover/raw/graveyard/KLOT20190315_231848_V06"

# Clutter geopackage
gpkg_file <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/clutter/masks/KLOT_100km_super_grid_clutter_quantiles_2015.gpkg"

# Name of the clutter-value column in the geopackage
clutter_col <- "clutter"

# Output clutter map
out_h5 <- "/Volumes/malort2/stopover_uwi/data/nexrad/KLOT/clutter/KLOT_clutter_2015.h5"

# Fill value for gates outside clutter polygons
outside_value <- 0

# ODIM metadata values
nodata_value <- -9999
undetect_value <- -9999
gain_value <- 1.0
offset_value <- 0.0

# ── HELPER FUNCTIONS ──────────────────────────────────────────────────────────

stop_if_missing <- function(x, label) {
  if (!file.exists(x)) stop(sprintf("Missing %s: %s", label, x), call. = FALSE)
}

polar_to_lonlat <- function(scan, radar_lat, radar_lon) {
  # Extract scan geometry
  attrs  <- scan$attributes$where
  rscale <- attrs$rscale
  nbins  <- attrs$nbins
  nrays  <- attrs$nrays
  elev   <- attrs$elangle
  
  # Midpoint of each gate along beam
  ranges_m <- (seq_len(nbins) - 0.5) * rscale
  
  # Mid-azimuth of each ray
  azims_deg <- (seq_len(nrays) - 0.5) * 360 / nrays
  
  # Approximate ground range
  gr_m <- ranges_m * cos(elev * pi / 180)
  
  # Gate index grid (ray-major)
  idx <- expand.grid(ray = seq_len(nrays), bin = seq_len(nbins))
  
  az <- azims_deg[idx$ray]
  gr <- gr_m[idx$bin]
  
  # Local tangent-plane approximation
  dx <- gr * sin(az * pi / 180)  # east
  dy <- gr * cos(az * pi / 180)  # north
  
  lat_deg_per_m <- 1 / 111320
  lon_deg_per_m <- 1 / (111320 * cos(radar_lat * pi / 180))
  
  lon_pts <- radar_lon + dx * lon_deg_per_m
  lat_pts <- radar_lat + dy * lat_deg_per_m
  
  data.frame(
    ray = idx$ray,
    bin = idx$bin,
    lon = lon_pts,
    lat = lat_pts
  )
}

patch_odim_for_vol2bird <- function(h5file, n_scans,
                                    quantity = "CLUT",
                                    gain = 1.0,
                                    offset = 0.0,
                                    nodata = -9999,
                                    undetect = -9999) {
  
  message("Patching ODIM metadata for vol2bird...")
  
  # Top-level object type
  if ("/what/object" %in% h5ls(h5file)$full_name) {
    h5write("CLUTTERMAP", h5file, "/what/object")
  }
  
  # Patch each dataset's first data field
  for (i in seq_len(n_scans)) {
    base <- sprintf("/dataset%d/data1/what", i)
    
    existing <- h5ls(h5file)$full_name
    
    # Only patch if the path exists
    if (base %in% existing || any(grepl(sprintf("^/dataset%d/data1/what", i), existing))) {
      
      qpath <- paste0(base, "/quantity")
      gpath <- paste0(base, "/gain")
      opath <- paste0(base, "/offset")
      npath <- paste0(base, "/nodata")
      upath <- paste0(base, "/undetect")
      
      # Overwrite existing values if present
      try(h5write(quantity,  h5file, qpath), silent = TRUE)
      try(h5write(gain,      h5file, gpath), silent = TRUE)
      try(h5write(offset,    h5file, opath), silent = TRUE)
      try(h5write(nodata,    h5file, npath), silent = TRUE)
      try(h5write(undetect,  h5file, upath), silent = TRUE)
    }
  }
}

# ── PRECHECKS ─────────────────────────────────────────────────────────────────

stop_if_missing(template_file, "template_file")
stop_if_missing(gpkg_file, "gpkg_file")

message("Reading template polar volume...")
pvol_template <- read_pvolfile(template_file)

if (is.null(pvol_template$scans) || length(pvol_template$scans) == 0) {
  stop("Template radar file contains no scans.", call. = FALSE)
}

radar_lat <- pvol_template$attributes$where$lat
radar_lon <- pvol_template$attributes$where$lon

message(sprintf("Radar location: lat=%.6f lon=%.6f", radar_lat, radar_lon))
message(sprintf("Template has %d scans.", length(pvol_template$scans)))

message("Reading clutter geopackage...")
clutter_sf <- st_read(gpkg_file, quiet = TRUE)

if (!(clutter_col %in% names(clutter_sf))) {
  stop(sprintf("Column '%s' not found in geopackage.\nAvailable columns: %s",
               clutter_col,
               paste(names(clutter_sf), collapse = ", ")),
       call. = FALSE)
}

# Force WGS84 because gate coordinates are generated in lon/lat
clutter_sf <- st_transform(clutter_sf, 4326)

# Keep only clutter column + geometry
clutter_sf <- clutter_sf[, c(clutter_col, attr(clutter_sf, "sf_column"))]

# Convert to terra vector for fast extraction
clutter_v <- terra::vect(clutter_sf)

# ── BUILD CLUTTER FIELDS ──────────────────────────────────────────────────────

message("Building clutter fields scan by scan...")

for (i in seq_along(pvol_template$scans)) {
  
  scan  <- pvol_template$scans[[i]]
  attrs <- scan$attributes$where
  nbins <- attrs$nbins
  nrays <- attrs$nrays
  elev  <- round(attrs$elangle, 2)
  
  message(sprintf("  Scan %d/%d  elev=%.2f°  rays=%d  bins=%d",
                  i, length(pvol_template$scans), elev, nrays, nbins))
  
  # Gate centers in lon/lat
  pts_df <- polar_to_lonlat(scan, radar_lat, radar_lon)
  pts_sv <- terra::vect(pts_df, geom = c("lon", "lat"), crs = "EPSG:4326")
  
  # Extract polygon attribute at each gate center
  extracted <- terra::extract(clutter_v, pts_sv)
  
  if (!(clutter_col %in% names(extracted))) {
    stop(sprintf("Column '%s' missing after terra::extract() in scan %d", clutter_col, i),
         call. = FALSE)
  }
  
  clut_vals <- extracted[[clutter_col]]
  
  # Replace outside / NA with zero clutter
  clut_vals[is.na(clut_vals)] <- outside_value
  
  # Force numeric storage
  clut_vals <- as.numeric(clut_vals)
  
  # Convert to nrays x nbins matrix
  # pts_df is ordered ray-major because expand.grid(ray, bin)
  clut_mat <- matrix(clut_vals, nrow = nrays, ncol = nbins, byrow = FALSE)
  
  # Ensure at least one parameter exists to overwrite
  if (length(scan$params) == 0) {
    stop(sprintf("Scan %d has no parameters to overwrite.", i), call. = FALSE)
  }
  
  # Use first existing parameter name as a placeholder
  first_param <- names(scan$params)[1]
  
  # Overwrite with clutter values
  pvol_template$scans[[i]]$params[[first_param]][] <- clut_mat
  
  # Keep only that one parameter
  pvol_template$scans[[i]]$params <- pvol_template$scans[[i]]$params[first_param]
}

# ── WRITE HDF5 ────────────────────────────────────────────────────────────────

message(sprintf("Writing clutter map to:\n  %s", out_h5))

if (file.exists(out_h5)) file.remove(out_h5)

write_pvolfile(pvol_template, file = out_h5, overwrite = TRUE)

# ── PATCH ODIM METADATA FOR VOL2BIRD ──────────────────────────────────────────

patch_odim_for_vol2bird(
  h5file    = out_h5,
  n_scans   = length(pvol_template$scans),
  quantity  = "CLUT",
  gain      = gain_value,
  offset    = offset_value,
  nodata    = nodata_value,
  undetect  = undetect_value
)

# ── VERIFY OUTPUT ─────────────────────────────────────────────────────────────

message("Verifying output...")
test <- read_pvolfile(out_h5)

message(sprintf("Written %d scans.", length(test$scans)))
message(sprintf("Elevations: %s",
                paste(round(get_elevation_angles(test), 2), collapse = ", ")))

# Range check
all_vals <- unlist(lapply(test$scans, function(s) {
  p <- names(s$params)[1]
  as.vector(s$params[[p]])
}))

message(sprintf("Clutter value range: %.4f – %.4f  (mean %.4f)",
                min(all_vals, na.rm = TRUE),
                max(all_vals, na.rm = TRUE),
                mean(all_vals, na.rm = TRUE)))

# HDF5 structure preview
message("Top-level HDF5 structure:")
print(h5ls(out_h5)[, c("group", "name", "otype")])

message("")
message("Done. Use in vol2bird config like this:")
message(sprintf('  config$clutterMap      <- "%s"', out_h5))
message('  config$useClutterMap   <- TRUE')
message('  config$clutterValueMin <- 0.1   # adjust to your clutter scale')

