# run setup script to install necessary packages
source("code/setup.R")
#BiocManager::install("rhdf5")

# pvol to scan_sp
pvol<-read_pvolfile("/Users/mikkojimenez/Desktop/stopover_uwi/data/nexrad/KLOT/stopover/raw/2015/fall/KLOT20151020_230558_V06.gz")
scan<-get_scan(pvol, 0.5)
scan_sp<-scan_to_spatial(scan)

# tig bound subset
tig_bound <- vect("/Users/mikkojimenez/Downloads/tl_2025_us_uac20/tl_2025_us_uac20.shp")
tig_bound <- tig_bound[tig_bound$GEOID20 == 16264, ]

city_range <- vect(scan_sp)[project(tig_bound, crs(scan_sp)), ]
range(city_range$range, na.rm = TRUE)
range(city_range$azim, na.rm = TRUE)

range(scan_sp$range, na.rm = TRUE)
range(scan_sp$azim,  na.rm = TRUE)

