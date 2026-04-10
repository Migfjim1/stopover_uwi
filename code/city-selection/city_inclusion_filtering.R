# THIS SCRIPT IS MESSY AS HELL - NEED TO CLEAN IT UP

library(sf)

# set data folder
setwd("/Volumes/malort2/stopover_uwi/data")

site_data <- read.csv("nexrad_site_list_with_utm.csv")


# CRITERIA 1 - PROXIMITY TO RADAR
radar_points <- site_data %>%
  filter(!is.na(LATITUDE_N), !is.na(LONGITUDE_W),
         LATITUDE_N >= 24.5, LATITUDE_N <= 49.5,
         LONGITUDE_W >= -125, LONGITUDE_W <= -66.5) %>%
  st_as_sf(coords = c("LONGITUDE_W", "LATITUDE_N"),
           crs = 4326)

st_write(st_transform(radar_points, crs = 5070), "/Volumes/malort2/stopover_uwi/data/radar_points.gpkg")

# read tig bounds
tig_bound <- vect("city_select/city_bounds/tl_2025_us_uac20.shp")
tig_sf <- st_as_sf(tig_bound) %>% st_transform(crs = st_crs(radar_points))

# run loop
range_df <- do.call(rbind, lapply(seq_len(nrow(tig_sf)), function(i) {
  
  poly <- tig_sf[i, ]
  
  # step 1: find the nearest radar site
  nearest_idx <- st_nearest_feature(poly, radar_points)
  nearest_site <- radar_points[nearest_idx, ]
  
  # step 2: extract vertices and compute distance from each to nearest site
  vertices <- st_cast(poly, "POINT")
  vertex_dists <- as.numeric(st_distance(vertices, nearest_site))
  
  # step 3: check if radar site is inside the polygon
  inside <- as.logical(st_within(nearest_site, poly, sparse = FALSE))
  min_dist <- ifelse(inside, 0, min(vertex_dists))
  max_dist <- max(vertex_dists)
  
  data.frame(
    GEOID20      = poly$GEOID20,
    NAME20       = poly$NAME20,
    nearest_site = nearest_site$SITE,
    min_dist     = min_dist/1000,
    max_dist     = max_dist/1000
  )
}))

range_sub <- range_df %>% filter(min_dist <= 40)
# join with tig
tig_sub <- tig_sf %>% filter(GEOID20 %in% range_sub$GEOID20)

st_write(tig_sub, "/Users/mjimenez/Desktop/clutter/tig_sub.gpkg")

# CRITERIA 2 - % COVERED BY 80km RADAR BUFFER
# create coverage donuts
sites_proj <- st_transform(radar_points, crs = 5070)
inner <- st_buffer(sites_proj, dist = 5000)
outer <- st_buffer(sites_proj, dist = 80000)
donuts <- st_difference(outer, inner)
donuts <- donuts %>% rename(TWR_HT_M = TOWER_HT_M)
donut_union <- st_union(donuts)
donut_union <- st_transform(donut_union, crs = st_crs(tig_sub))

st_write(donut_union, "/Users/mjimenez/Desktop/clutter/donuts.gpkg")

intersection <- st_intersection(tig_sub, donut_union)
tig_sub$area_total <- st_area(tig_sub)
intersection$area_overlap <- st_area(intersection)

# Join overlap area back and calculate proportion
tig_subsub <- tig_sub %>%
  left_join(
    st_drop_geometry(intersection) %>% dplyr::select(GEOID20, area_overlap),
    by = "GEOID20"
  ) %>%
  mutate(
    area_overlap = ifelse(is.na(area_overlap), 0, area_overlap),
    prop_covered = as.numeric(area_overlap / area_total)
  )

tig_subsub_df <- tig_subsub %>% st_drop_geometry() %>% dplyr::select(GEOID20, NAME20, prop_covered)
write.csv(tig_subsub_df, "/Users/mjimenez/Desktop/tig_subsub_df.csv")

tig_subsub <- tig_subsub %>% filter(prop_covered >= 0.7)
st_write(tig_subsub, "/Users/mjimenez/Desktop/clutter/tig_subsub.gpkg", append=TRUE)

# CRITERIA 3 - % UNCOVERED BY HORTON CLUTTER
# read in nexrad clutter masks and combine into one stack
folder <- "/Volumes/Mikko2/csu/phd/imac/downloads/raster_all_lowest_eta_less"

tifs <- list.files(folder, pattern = "\\.tif$", full.names = TRUE)

r_list <- lapply(tifs, rast)

# THIS is the one command you want
m <- do.call(merge, r_list)
m[m != 1] <- NA

m_poly <- as.polygons(m, na.rm = TRUE) %>% st_as_sf() %>% st_transform(crs = st_crs(tig_subsub))
m_union <- st_union(m_poly)


tig_subsub <- tig_subsub %>% dplyr::select(-any_of(c("area_overlap", "prop_m", "area_total", "prop_nonclut")))

tig_subsub$area_total <- as.numeric(st_area(tig_subsub))
intersection <- st_intersection(tig_subsub, m_union)
intersection$area_overlap <- as.numeric(st_area(intersection))

tig_subsubsub <- tig_subsub %>%
  left_join(
    st_drop_geometry(intersection) %>% dplyr::select(GEOID20, area_overlap),
    by = "GEOID20"
  ) %>%
  mutate(
    area_overlap = ifelse(is.na(area_overlap), 0, area_overlap),
    prop_m = area_overlap / area_total,
    prop_nonclut = 1 - prop_m
  )

tig_subsubsub_df <- tig_subsubsub %>% st_drop_geometry() %>% dplyr::select(GEOID20, NAME20, prop_covered, prop_nonclut)
write.csv(tig_subsubsub_df, "/Users/mjimenez/Desktop/tig_subsubsub_df.csv")

tig_subsubsub <- tig_subsubsub %>% filter(prop_nonclut >= 0.7)

st_write(tig_subsubsub, "/Users/mjimenez/Desktop/stopover_uwi/data/top_250_cities/top_485/top_485.gpkg")
