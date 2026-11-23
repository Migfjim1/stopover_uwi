# run setup script to install necessary packages
source("code/setup.R")

################################## parameters to set ##################################
# set city with GEOID20 - this should be the only thing you have to change from now on!
geoid20 <- 62677

# read metadata sheet
tig_meta <- read.csv("data/tig_nexrad_metadata.csv")
city_row <- tig_meta[tig_meta$GEOID20 == geoid20, ]
print(unique(na.omit(c(city_row$NAME20)))) # check the city is correct

# set up env
radar <- paste0("K", unique(na.omit(city_row$radar1)))
nexrad_dir <- "/Volumes/malort2/stopover_uwi/data/nexrad"
seasons <- c("spring", "fall")

rf_model <- readRDS(
  "./data/rf_gam_classifier_good_vs_inspect.rds")
##########################################################################################

for (season in seasons)
{
  
  gam_df_fold <- file.path(
    nexrad_dir, radar, "stopover/dfs",
    paste0(season)
  )
  
  files <- list.files(
    gam_df_fold,
    pattern = "^gam_df_.*\\.csv$",
    full.names = TRUE
  )
  
  gam_df <- map_dfr(files, function(f) {
    read.csv(f) %>%
      mutate(year = as.integer(str_extract(f, "[0-9]{4}")))
  })
  
  gam_df <- gam_df %>%
    mutate(
      sunset   = ymd_hms(sunset, tz = "UTC"),
      sunrise  = ymd_hms(sunrise, tz = "UTC"),
      datetime = ymd_hms(datetime, tz = "UTC")
    )
  
  # remove scans where weather >0.3
  gam_df <- gam_df %>% filter(prop_clear > 0.7)
  
  # restrict to -1 to 1.5 hours after sunset
  gam_df <- gam_df %>%
    filter(hour_after_sunset >= -1 & hour_after_sunset <= 1.5)
  
  gam_df <- gam_df %>%
    group_by(sunset, sunrise) %>%
    mutate(samplingperiod = factor(cur_group_id())) %>%
    ungroup()
  
  # write function that fits gam and finds peak increase
  find_peak_increase <- function(df, k = 10, n_grid = 400) {
    
    if (nrow(df) < 6 || length(unique(df$hour_after_sunset)) < 3) {
      return(tibble(
        samplingperiod = unique(df$samplingperiod),
        n_obs = nrow(df),
        peak_hour = NA_real_,
        peak_slope = NA_real_,
        gam_model = list(NULL),
        grid = list(NULL),
        preds = list(NULL)
      ))
    }
    
    mod <- try(
      mgcv::gam(mean_eta ~ s(hour_after_sunset, k = k),
                data = df, method = "REML"),
      silent = TRUE
    )
    
    if (inherits(mod, "try-error")) {
      return(tibble(
        samplingperiod = unique(df$samplingperiod),
        n_obs = nrow(df),
        peak_hour = NA_real_,
        peak_slope = NA_real_,
        gam_model = list(NULL),
        grid = list(NULL),
        preds = list(NULL)
      ))
    }
    
    hmin <- min(df$hour_after_sunset, na.rm = TRUE)
    hmax <- max(df$hour_after_sunset, na.rm = TRUE)
    
    grid <- seq(hmin, hmax, length.out = n_grid)
    newd <- tibble(hour_after_sunset = grid)
    
    preds <- predict(mod, newdata = newd, type = "response")
    
    deriv <- diff(preds) / diff(grid)
    
    if (all(is.na(deriv))) {
      peak_idx <- NA_integer_
    } else {
      peak_idx <- which.max(deriv)
    }
    
    peak_hour  <- if (!is.na(peak_idx)) grid[peak_idx] else NA_real_
    peak_slope <- if (!is.na(peak_idx)) deriv[peak_idx] else NA_real_
    
    tibble(
      samplingperiod = unique(df$samplingperiod),
      n_obs = nrow(df),
      peak_hour = peak_hour,
      peak_slope = peak_slope,
      gam_model = list(mod),
      grid = list(grid),
      preds = list(preds)
    )
  }
  
  peak_results <- gam_df %>%
    mutate(samplingperiod = as.factor(as.character(samplingperiod))) %>%
    group_by(samplingperiod) %>%
    group_split() %>%
    map_dfr(~ find_peak_increase(.x, k = 10, n_grid = 500))

# function to calculate features for each GAM.
  
  calculate_gam_features <- function(my_gams, class = NULL) {
    
    gam_features <- vector("list", length(my_gams))
    
    for (i in seq_along(my_gams)) {
      
      tmp <- my_gams[[i]]
      x <- unlist(tmp$grid)
      y_raw <- unlist(tmp$preds)
      n <- length(y_raw)
      
      # scaled version for shape-only metrics
      y_scaled <- (y_raw - min(y_raw)) / (max(y_raw) - min(y_raw) + 1e-8)
      
      start_idx <- 1:max(1, floor(n * 0.05))
      end_idx   <- max(1, ceiling(n * 0.95)):n
      
      ####################################################
      # ---- GAM FEATURES -------------------------------
      ####################################################
      
      # if this is around 1 then it means we have a 
      #  pretty straight line
      gam_edf <- summary(tmp$gam_model[[1]])$s.table[,"edf"]
      
      gam_dev_expl <- summary(tmp$gam_model[[1]])$dev.expl
      
      
      ####################################################
      # ---- AMPLITUDE FEATURES (raw y) -----------------
      ####################################################
      
      amp_range_of_y  <- max(y_raw) - min(y_raw)
      amp_auc         <- sum(y_raw)
      amp_start_to_peak <- max(y_raw) - y_raw[1]
      amp_start_to_end  <- y_raw[1] - y_raw[n]
      
      amp_peak_magnitude <- (max(y_raw) - mean(y_raw)) / (sd(y_raw) + 1e-8)
      # coefficient of variation
      cv_y <- sd(y_raw) / mean(abs(y_raw))
      range_to_noise <- (max(y_raw) - min(y_raw)) / sd(diff(y_raw))
      peak_sharpness <- max(diff(y_raw)) - min(diff(y_raw))
      p <- abs(y_raw) / sum(abs(y_raw))
      entropy <- -sum(p * log(p + 1e-10))
      
      noise_sd <- sd(diff(y_raw))
      peak_prominence <- (max(y_raw) - median(y_raw)) / (noise_sd + 1e-8)
      smoothness_ratio <- var(y_raw) / (var(diff(y_raw)) + 1e-8)
      slope <- diff(y_raw)
      sign_changes <- sum(diff(sign(slope)) != 0)
      sign_change_ratio <- sign_changes / length(slope)
      background <- median(y_raw)
      peak_vs_background <- (max(y_raw) - background) / (sd(y_raw) + 1e-8)
      peak_region <- y_raw > (0.75 * max(y_raw))
      mass_near_peak <- sum(y_raw[peak_region]) / (sum(y_raw) + 1e-8)
      peak_idx <- which.max(y_raw)
      left <- max(1, peak_idx - floor(0.1 * n))
      right <- min(n, peak_idx + floor(0.1 * n))
      
      local_mass <- sum(y_raw[left:right])
      global_mass <- sum(y_raw)
      
      peak_localization <- local_mass / (global_mass + 1e-8)
      ####################################################
      # ---- SHAPE FEATURES (scaled y) ------------------
      ####################################################
      
      shape_start_slope   <- mean(diff(y_scaled[start_idx]))
      shape_end_slope     <- mean(diff(y_scaled[end_idx]))
      shape_overall_slope <- mean(diff(y_scaled))
      
      shape_curve_strength <- mean(abs(diff(diff(y_scaled))))
      shape_slope_variance <- var(diff(y_scaled))
      
      # peak detection on scaled curve
      
      is_peak <- diff(sign(diff(y_scaled))) == -2
      peak_vals <- y_scaled[which(is_peak) + 1]
      n_strong_peaks <- sum(peak_vals > (mean(y_scaled) + 1 * sd(y_scaled)))
      n_peaks <- length(peak_vals)
      
      
      if(n_peaks > 0){
        shape_max_peak_to_all_ratio <- max(peak_vals) / sum(peak_vals)
      } else {
        shape_max_peak_to_all_ratio <- 0
      }
      
      
      if(n_peaks > 1){
        sorted_peaks <- sort(peak_vals, decreasing = TRUE)
        peak_dominance <- (sorted_peaks[1] - sorted_peaks[2]) / (sorted_peaks[1] + 1e-8)
      } else {
        peak_dominance <- 1
      }
      
      max_peak_loc <- which.max(y_scaled)
      relative_peak_position <- x[max_peak_loc] / max(x)
      
      shape_peak_width <- sum(y_scaled > 0.5)
      
      ####################################################
      # ---- Combine ------------------------------------
      ####################################################
      
      gam_features[[i]] <- data.frame(
        
        # amplitude
        amp_range_of_y,
        amp_auc,
        amp_start_to_peak,
        amp_start_to_end,
        amp_peak_magnitude,
        entropy,
        cv_y,
        range_to_noise,
        peak_sharpness,
        peak_prominence,
        smoothness_ratio,
        sign_change_ratio,
        peak_vs_background,
        mass_near_peak,
        peak_localization,
        # shape
        shape_start_slope,
        shape_end_slope,
        shape_overall_slope,
        shape_curve_strength,
        shape_slope_variance,
        shape_max_peak_to_all_ratio,
        shape_peak_width,
        n_peaks,
        relative_peak_position,
        gam_edf,
        gam_dev_expl,
        n_strong_peaks
      )
      
      if(!is.null(class)){
        gam_features[[i]]$class <- class[i]
      }
    }
    
    dplyr::bind_rows(gam_features)
  }

  peak_results_list <- split(
    peak_results,
    factor(peak_results$samplingperiod)
  )
  
  # MJ: code adapted from Mason to remove null rows/models
  to_go <- sapply(
    peak_results_list,
    function(x) is.null(x$gam_model[[1]])
  )
  
  peak_results_list <- peak_results_list[!to_go]
  
  gam_features <- calculate_gam_features(
    peak_results_list
  )
  
  gam_features$samplingperiod <- names(peak_results_list) # MJ added step to bind sampling period to gam_features, helps with join later
  
  # get the predicted probs
  rf_preds <- predict(
    rf_model,
    newdata = gam_features,
    type = "prob"
  )
  # the threshold that we found
  #  maximizes TP and TN
  my_threshold <- 0.40
  pred_df <- gam_features %>%
    mutate(
      curve = ifelse(rf_preds[, "good"] >= my_threshold,
                     "good",
                     "inspect")
    ) %>%
    dplyr::select(samplingperiod, curve)
  
  pred_df$samplingperiod<-as.factor(pred_df$samplingperiod)
  
  # add the class onto here 
  # MJ: instead of adding here, I think I can just join via samplingperiod where I join to peak_df below, before writing
  # peak_results$class <- pred_class_thresh

  # peak_df
  gam_df_peak <- gam_df %>%
    left_join(
      peak_results %>%
        dplyr::select(samplingperiod, peak_hour) %>%
        rename(gam_hour_after_sunset = peak_hour),
      by = "samplingperiod"
    )
  
  peak_df <- gam_df_peak %>%
    group_by(samplingperiod) %>%
    group_modify(~ {
      df <- .
      if (all(is.na(df$gam_hour_after_sunset))) {
        tibble(
          samplingperiod = df$samplingperiod[1],
          gam_hour_after_sunset = NA_real_,
          hour_after_sunset = NA_real_,
          datetime = as.POSIXct(NA)
        )
      } else {
        df %>% slice_min(abs(hour_after_sunset - gam_hour_after_sunset), n = 1)
      }
    }) %>%
    ungroup()
  
  peak_df <- peak_df %>%
    left_join(pred_df, by = "samplingperiod")
  
  # peak_dir <- paste0(gam_df_fold, "/peak")
  # 
  # if (!dir.exists(peak_dir)) {
  #   dir.create(peak_dir, recursive = TRUE)
  # }
  
  write.csv(
    peak_df,
    paste0(gam_df_fold,"/peak_df_",paste0(season), ".csv")
  )
  
  # CREATE PLOTS FOR VISUALIZING NIGHTLY PEAKS
  # plot data + save peak df
  out_folder <- file.path(
    "/Volumes/malort2/stopover_uwi/data/nexrad", radar, "stopover/plots",
    paste0(season)
  )
  
  dir.create(out_folder, showWarnings = FALSE)
  
  for(i in seq_len(nrow(peak_results))) {
    
    gam_model <- peak_results$gam_model[[i]]
    if(is.null(gam_model)) next
    
    sp <- peak_results$samplingperiod[i]
    
    df_sp <- gam_df %>% filter(samplingperiod == sp)
    
    grid  <- peak_results$grid[[i]]
    preds <- peak_results$preds[[i]]
    
    peak_hour  <- peak_results$peak_hour[i]
    peak_slope <- peak_results$peak_slope[i]
    
    # identical positive-slope rule
    deriv <- diff(preds) / diff(grid)
    
    if(all(deriv <= 0, na.rm = TRUE)) {
      draw_lines <- FALSE
    } else {
      draw_lines <- TRUE
    }
    
    pred_df <- data.frame(hour_after_sunset = grid, mean_eta = preds)
    
    p <- ggplot(df_sp, aes(x = hour_after_sunset, y = mean_eta)) +
      geom_point(alpha = 0.5) +
      geom_line(data = pred_df,
                aes(x = hour_after_sunset, y = mean_eta),
                color = "blue", linewidth = 1)
    
    if(draw_lines && !is.na(peak_hour)) {
      p <- p +
        geom_vline(xintercept = peak_hour,
                   linetype = "dashed", color = "red") +
        geom_hline(
          yintercept = predict(gam_model,
                               newdata = data.frame(hour_after_sunset = peak_hour)),
          linetype = "dashed", color = "red"
        )
    }
    
    title_text <- if(draw_lines && !is.na(peak_hour)) {
      paste0("samplingperiod ", sp,
             " | peak slope = ", round(peak_slope, 2))
    } else {
      paste0("samplingperiod ", sp,
             " | no positive peak slope")
    }
    
    p <- p +
      labs(title = title_text,
           x = "hours after sunset",
           y = "mean_eta") +
      theme_minimal()
    
    ggsave(
      filename = file.path(out_folder, paste0("samplingperiod_", sp, ".png")),
      plot = p, width = 6, height = 4, dpi = 300
    )
  }
}
