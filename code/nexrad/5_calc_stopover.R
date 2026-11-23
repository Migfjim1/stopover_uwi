# run setup script to install necessary packages
source("code/setup.R")

################################## parameters to set ##################################
# set city with GEOID20 - this should be the only thing you have to change from now on!
geoid20 <- 62677

# set dirs
base_dir <- "/Volumes/malort2/stopover_uwi/data/nexrad"
metadata <- read.csv("data/tig_nexrad_metadata.csv")
city_row <- metadata[metadata$GEOID20 == geoid20, ] 
print(unique(na.omit(city_row$NAME20))) # check city is correct
# set radars
radars <- c(city_row$radar1, city_row$radar2)
radars <- radars[!is.na(radars)]
# seasons
seasons <- c("spring", "fall")
# city-specific output directory
city_name <- city_row$NAME20[1]
city_name_clean <- gsub("[/\\\\]", "_", city_name)
out_dir <- file.path("/Volumes/malort2/stopover_uwi/data/estimates", city_name_clean)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


###########################processing##########################
for (radar in radars) {
  radar_dir <- file.path(
    base_dir,
    paste0("K", radar),
    "stopover"
  )
  
  for (season in seasons) {
    
    peak_df <- read.csv(
      file.path(
        radar_dir,
        "dfs",
        season,
        paste0("peak_df_", season, ".csv")
      )
    )
    
    peak_files <- peak_df$filename[peak_df$curve == "good"]
    
    ras_list <- list()
    idx <- 1
    
    for (f in peak_files) {
      
      if (is.na(f)) next
      
      yr <- substr(f, 5, 8)
      
      tif_path <- file.path(
        base_dir,
        paste0("K", radar),
        "stopover",
        "processed",
        yr,
        season,
        paste0(f, ".tif")
      )
      
      if (!file.exists(tif_path)) next
      
      r <- rast(tif_path)
      
      eta <- r$eta_sum
      rcf <- r$rcf
      estv <- r$estv
      weather <- r$weather
      
      r_masked <- mask(
        eta,
        (rcf != -99) & (estv != -99) & (weather != -99),
        maskvalues = FALSE
      )
      
      ras_list[[idx]] <- r_masked
      idx <- idx + 1
    }
    
    # skip if no valid rasters were found
    if (length(ras_list) == 0) {
      warning(
        "No valid rasters found for radar ",
        radar, " - ", season
      )
      next
    }
    
    # Calculate seasonal mean
    ras_stack <- rast(ras_list)
    eta_mean <- app(ras_stack, mean, na.rm = TRUE)
    
    # Load radar-specific clutter mask
    mask_v <- vect(
      file.path(
        base_dir,
        paste0("K", radar),
        "clutter",
        "masks",
        paste0("K", radar, "_100km_super_grid_clutter_clipped.gpkg")
      )
    )
    
    eta_chi <- crop(eta_mean, mask_v) |> mask(mask_v)
    
    clutter_r <- rasterize(mask_v, eta_chi, field = "clutter")
    pblock_r <- rasterize(mask_v, eta_chi, field = "pblock")
    
    eta_chi <- c(eta_chi, clutter_r, pblock_r)
    
    names(eta_chi) <- c("eta", "clutter", "blockage")
    
    # apply clutter mask
    eta_masked <- ifel(
      eta_chi[["clutter"]] == -99,
      NA,
      eta_chi[["eta"]]
    )
    
    eta_chi2 <- c(eta_chi, eta_masked)
    
    names(eta_chi2) <- c(
      "eta",
      "clutter",
      "blockage",
      "eta_masked"
    )
    
    # save radar-specific seasonal raster
    radar_out_dir <- file.path(
      radar_dir,
      "averaged"
    )
    
    dir.create(
      radar_out_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    writeRaster(
      eta_chi2,
      file.path(
        radar_out_dir,
        paste0("stopover_K", radar, "_", season, ".tif")
      ),
      overwrite = TRUE
    )
    
  }
}

########################## if multi ############################
for (season in seasons) {
 
  out_file <- file.path(
    out_dir,
    paste0(
      "stopover_",
      geoid20,
      "_",
      season,
      ".tif"
    )
  )
  
  # Get radar-specific raster paths
  paths <- file.path(
    base_dir,
    paste0("K", radars),
    "stopover",
    "averaged",
    paste0("stopover_K", radars, "_", season, ".tif")
  )
  
  # Check that files exist
  if (!all(file.exists(paths))) {
    warning(
      "Missing radar raster(s) for ",
      season,
      ". Skipping final output."
    )
    next
  }
  
  # radar2 = NA
  if (length(radars) == 1) {
    
    message("Only one radar: ", radars[1])
    
    single <- rast(paths[1])
    
    writeRaster(
      single,
      out_file,
      overwrite = TRUE
    )
    
  } else {
    
    # there are two radars
    message(
      "Two radars: ",
      paste(radars, collapse = " and ")
    )
    
    rasts <- lapply(paths, rast)
    
    # check geom
    same_geom <- compareGeom(
      rasts[[1]],
      rasts[[2]],
      stopOnError = FALSE
    )
    
    # align second raster if needed
    if (!same_geom) {
      rasts[[2]] <- c(
        resample(
          rasts[[2]][["eta"]],
          rasts[[1]][["eta"]],
          method = "bilinear"
        ),
        resample(
          rasts[[2]][["clutter"]],
          rasts[[1]][["clutter"]],
          method = "near"
        ),
        resample(
          rasts[[2]][["blockage"]],
          rasts[[1]][["blockage"]],
          method = "bilinear"
        ),
        resample(
          rasts[[2]][["eta_masked"]],
          rasts[[1]][["eta_masked"]],
          method = "bilinear"
        )
      )
      
      names(rasts[[2]]) <- c(
        "eta",
        "clutter",
        "blockage",
        "eta_masked"
      )
    }
    
    # avg eta and eta_masked
    merged_mean <- mosaic(
      rasts[[1]][[c("eta", "eta_masked")]],
      rasts[[2]][[c("eta", "eta_masked")]],
      fun = "mean"
    )
    
    # clutter and blockage
    merged_clutter <- mosaic(
      rasts[[1]][["clutter"]],
      rasts[[2]][["clutter"]],
      fun = "max"
    )
    
    merged_blockage <- mosaic(
      rasts[[1]][["blockage"]],
      rasts[[2]][["blockage"]],
      fun = "max"
    )
    
    # Combine layers
    merged <- c(
      merged_mean[["eta"]],
      merged_clutter,
      merged_blockage,
      merged_mean[["eta_masked"]]
    )
    
    names(merged) <- c(
      "eta",
      "clutter",
      "blockage",
      "eta_masked"
    )
    
    writeRaster(
      merged,
      out_file,
      overwrite = TRUE
    )
  }
}

message("Final outputs saved to: ", out_dir)
