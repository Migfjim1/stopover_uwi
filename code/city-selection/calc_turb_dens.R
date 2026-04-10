library(sf)

# read in site data
turb_data<-read.csv("/Users/mjimenez/Downloads/uswtdb_V8_3_20260325.csv")

# create turbine layer
turb_sf <- turb_data %>%
  filter(!is.na(ylat), !is.na(xlong),
         ylat >= 24.5, ylat <= 49.5,
         xlong >= -125, xlong <= -66.5) %>%
  st_as_sf(coords = c("xlong", "ylat"),
           crs = 4326)

# read tig bounds
tig_bound <- vect("city_bounds/tl_2025_us_uac20.shp")
tig_sf <- st_as_sf(tig_bound) %>% st_transform(crs = st_crs(turb_sf))

# run loop
turb_df <- do.call(rbind, lapply(seq_len(nrow(tig_sf)), function(i) {
  
  poly <- tig_sf[i, ]
  
  # count turbines within polygon
  n_turbs <- length(st_intersects(poly, turb_sf)[[1]])
  
  # area in km2
  area_km2 <- as.numeric(st_area(poly)) / 1e6
  
  # density (turbines per km2)
  density <- n_turbs / area_km2
  
  data.frame(
    GEOID20   = poly$GEOID20,
    NAME20    = poly$NAME20,
    n_turbs   = n_turbs,
    area_km2  = area_km2,
    density   = density
  )
}))

write.csv(turb_df, "/Users/mjimenez/Desktop/clutter/turb_df.csv")
