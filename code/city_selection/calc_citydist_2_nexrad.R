library(sf)

# read in site data
site_data<-read.csv("nexrad_site_list_with_utm.csv")

sites_sf <- site_data %>%
  filter(!is.na(LATITUDE_N), !is.na(LONGITUDE_W),
         LATITUDE_N >= 24.5, LATITUDE_N <= 49.5,
         LONGITUDE_W >= -125, LONGITUDE_W <= -66.5) %>%
  st_as_sf(coords = c("LONGITUDE_W", "LATITUDE_N"),
           crs = 4326)

# read tig bounds
tig_bound <- vect("city_bounds/tl_2025_us_uac20.shp")
tig_sf <- st_as_sf(tig_bound) %>% st_transform(crs = st_crs(sites_sf))

# run loop
range_df <- do.call(rbind, lapply(seq_len(nrow(tig_sf)), function(i) {
  
  poly <- tig_sf[i, ]
  
  # step 1: find the nearest radar site
  nearest_idx <- st_nearest_feature(poly, sites_sf)
  nearest_site <- sites_sf[nearest_idx, ]
  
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

write.csv(range_df, "/Users/mjimenez/Desktop/clutter/range_df.csv")