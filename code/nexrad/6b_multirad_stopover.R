source("code/setup.R")

################################## parameters to set ##################################
# set city (GEOID20 value)
GEOID20 <- 77770

# base directory to work from
base_dir <- "/Volumes/malort2/stopover_uwi/data/nexrad"
# read in metadata sheet
metadata <- read.csv("/Users/mjimenez/Desktop/stopover_uwi/data/tig_nexrad_metadata.csv")
# get radars 
radars <- c(metadata$radar1[metadata$GEOID20 == GEOID20], metadata$radar2[metadata$GEOID20 == GEOID20])
radars <- radars[!is.na(radars)]
# set seasons
seasons <- c("spring", "fall")
##########################################################################################
################################## city specific stuff ##################################
city_name <- metadata$NAME20[metadata$GEOID20 == GEOID20]
city_name_clean <- gsub("[/\\\\]", "_", city_name) # clean up name a little
# create out dir
out_dir <- file.path("/Volumes/malort2/stopover_uwi/data/estimates", city_name_clean)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# merge raster for each season 
for (season in seasons) {
  
  out_file <- file.path(out_dir, paste0("stopover_", GEOID20, "_", season, ".tif"))
  
  if (length(radars) == 1) {
    
    path <- file.path(
      base_dir,
      paste0("K", radars),
      "stopover", "averaged",
      paste0("stopover_K", radars, "_", season, ".tif")
    )
    
    single <- rast(path)
    writeRaster(single, out_file, overwrite = TRUE)
    
  } else {
    
    paths <- file.path(
      base_dir,
      paste0("K", radars),
      "stopover", "averaged",
      paste0("stopover_K", radars, "_", season, ".tif")
    )
    
    rasts <- lapply(paths, rast)
    
    compareGeom(rasts[[1]], rasts[[2]], stopOnError = FALSE)
    
    # align grids if needed before mosaicking
    if (!compareGeom(rasts[[1]], rasts[[2]], stopOnError = FALSE)) {
      rasts[[2]] <- c(
        resample(rasts[[2]][["eta"]], rasts[[1]], method = "bilinear"),
        resample(rasts[[2]][["clutter"]], rasts[[1]], method = "near"),
        resample(rasts[[2]][["blockage"]], rasts[[1]], method = "bilinear"),
        resample(rasts[[2]][["eta_masked"]], rasts[[1]], method = "bilinear")
      )
      names(rasts[[2]]) <- c("eta", "clutter", "blockage", "eta_masked")
    }
    
    merged_mean <- mosaic(rasts[[1]][[c("eta", "eta_masked")]],
                          rasts[[2]][[c("eta", "eta_masked")]],
                          fun = "mean")
    
    merged_clutter <- mosaic(rasts[[1]][["clutter"]],
                             rasts[[2]][["clutter"]],
                             fun = "max")
    
    merged_blockage <- mosaic(rasts[[1]][["blockage"]],
                              rasts[[2]][["blockage"]],
                              fun = "max")
    
    merged <- c(merged_mean[["eta"]], merged_clutter, merged_blockage, merged_mean[["eta_masked"]])
    names(merged) <- c("eta", "clutter", "blockage", "eta_masked")
    
    writeRaster(merged, out_file, overwrite = TRUE)
  }
}