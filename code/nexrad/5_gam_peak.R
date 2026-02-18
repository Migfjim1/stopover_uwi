# run setup script to install necessary packages
source("code/setup.R")

seasons <- c("spring", "fall")

for (season in seasons)
{
  
  gam_df_fold <- file.path(
    "/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/dfs",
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
    map_dfr(~ find_peak_increase(.x, k = 10, n_grid = 400))

  # plot data + save peak df
  out_folder <- file.path(
    "/Volumes/malort1/stopover_uwi/data/nexrad/KLOT/stopover/plots",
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

  # peak_df (COMPLETELY UNCHANGED)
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
  
  peak_dir <- paste0(gam_df_fold, "/peak")
  
  if (!dir.exists(peak_dir)) {
    dir.create(peak_dir, recursive = TRUE)
  }
  
  write.csv(
    peak_df,
    paste0(gam_df_fold,"/peak/peak_df_",paste0(season), ".csv")
  )
}
