# run setup script to install necessary packages
source("code/setup.R")

# set output dir
out_dir <- "/Volumes/Expansion/stopover_uwi/data/nexrad/KLOT/stopover/dfs"
# read in gam df
gam_df <- read.csv("/Volumes/Expansion/stopover_uwi/data/nexrad/KLOT/stopover/dfs/gam_df_2015.csv")
# set year
y <- "2015"

# ensure datetime fields are correct data class
gam_df <- gam_df %>%
  mutate(
    # convert existing timestamp strings to POSIXct
    sunset   = ymd_hms(sunset, tz = "UTC"),
    sunrise  = ymd_hms(sunrise, tz = "UTC"),
    datetime = ymd_hms(datetime, tz = "UTC")
  )

# TEMPORARY - ADD THIS TO THE FORLOOP
# create factored field called sampling period = a 'night' of data
gam_df <- gam_df %>%
  group_by(sunset, sunrise) %>%
  mutate(samplingperiod = factor(cur_group_id())) %>%
  ungroup()

# function to fit gam and find peak derivative for one group's data
find_peak_increase <- function(df, k = 10, n_grid = 400) {
  # df: data.frame for one samplingperiod
  # k: basis dimension for the smooth (adjust if you expect very wiggly curves)
  # n_grid: how fine the grid for derivative estimation should be
  
  # handle too-small groups
  if (nrow(df) < 6 || length(unique(df$hour_after_sunset)) < 3) {
    return(tibble(
      samplingperiod = unique(df$samplingperiod),
      n_obs = nrow(df),
      peak_hour = NA_real_,
      peak_slope = NA_real_
    ))
  }
  
  # fit gam (simple gaussian; change family if needed)
  mod <- try(mgcv::gam(mean_eta ~ s(hour_after_sunset, k = k),
                       data = df, method = "REML"),
             silent = TRUE)
  if (inherits(mod, "try-error")) {
    return(tibble(
      samplingperiod = unique(df$samplingperiod),
      n_obs = nrow(df),
      peak_hour = NA_real_,
      peak_slope = NA_real_
    ))
  }
  
  # define prediction grid over observed hour range
  hmin <- min(df$hour_after_sunset, na.rm = TRUE)
  hmax <- max(df$hour_after_sunset, na.rm = TRUE)
  grid <- seq(hmin, hmax, length.out = n_grid)
  newd <- tibble(hour_after_sunset = grid)
  
  # predicted smooth (on response scale)
  preds <- predict(mod, newdata = newd, type = "response")
  
  # numerical derivative (forward/backward central approx via diff)
  deriv <- diff(preds) / diff(grid)   # length n_grid-1
  
  # find index of maximum derivative (peak rate of increase)
  if (all(is.na(deriv))) {
    peak_idx <- NA_integer_
  } else {
    peak_idx <- which.max(deriv)
  }
  
  # map index back to hour (choose left grid point of the interval)
  peak_hour <- if (!is.na(peak_idx)) grid[peak_idx] else NA_real_
  peak_slope <- if (!is.na(peak_idx)) deriv[peak_idx] else NA_real_
  
  tibble(
    samplingperiod = unique(df$samplingperiod),
    n_obs = nrow(df),
    peak_hour = peak_hour,
    peak_slope = peak_slope,
    gam_model = list(mod)   # keep model for later inspection if you want
  )
}

# apply over groups and collect results
peak_results <- gam_df %>%
  # ensure samplingperiod is a factor/character grouping variable
  mutate(samplingperiod = as.factor(as.character(samplingperiod))) %>%
  group_by(samplingperiod) %>%
  group_split() %>%
  map_dfr(~ find_peak_increase(.x, k = 10, n_grid = 400))

# view results
peak_results

out_folder <- "/Users/mjimenez/Desktop/stopover_uwi/plots/exodus_plots"
dir.create(out_folder, showWarnings = FALSE)

for(i in seq_len(nrow(peak_results))) {
  gam_model <- peak_results$gam_model[[i]]
  
  if(is.null(gam_model)) next  # skip if no model
  
  sp <- peak_results$samplingperiod[i]
  
  # subset data
  df_sp <- gam_df %>% filter(samplingperiod == sp)
  
  # prediction grid
  grid <- seq(min(df_sp$hour_after_sunset, na.rm = TRUE),
              max(df_sp$hour_after_sunset, na.rm = TRUE), length.out = 400)
  preds <- predict(gam_model, newdata = data.frame(hour_after_sunset = grid))
  
  # numerical derivative
  deriv <- diff(preds) / diff(grid)
  
  # only consider positive slopes
  if(all(deriv <= 0, na.rm = TRUE)) {
    peak_hour <- NA
    peak_slope <- NA
    draw_lines <- FALSE
  } else {
    peak_idx <- which.max(deriv)
    peak_hour <- grid[peak_idx]
    peak_slope <- deriv[peak_idx]
    draw_lines <- TRUE
  }
  
  pred_df <- data.frame(hour_after_sunset = grid, mean_eta = preds)
  
  # base plot
  p <- ggplot(df_sp, aes(x = hour_after_sunset, y = mean_eta)) +
    geom_point(alpha = 0.5) +
    geom_line(data = pred_df, aes(x = hour_after_sunset, y = mean_eta),
              color = "blue", linewidth = 1)
  
  # add lines only if a positive peak exists
  if(draw_lines) {
    p <- p +
      geom_vline(xintercept = peak_hour, linetype = "dashed", color = "red") +
      geom_hline(yintercept = predict(gam_model, newdata = data.frame(hour_after_sunset = peak_hour)),
                 linetype = "dashed", color = "red")
  }
  
  # add title with peak slope info
  title_text <- if(draw_lines) {
    paste0("samplingperiod ", sp, " | peak slope = ", round(peak_slope, 2))
  } else {
    paste0("samplingperiod ", sp, " | no positive peak slope")
  }
  
  p <- p + labs(title = title_text,
                x = "hours after sunset",
                y = "mean_eta") +
    theme_minimal()
  
  # save plot
  ggsave(filename = file.path(out_folder, paste0("samplingperiod_", sp, ".png")),
         plot = p, width = 6, height = 4, dpi = 300)
}

### Create peak df
# step 1: join GAM-derived peak hour to original gam_df
gam_df_peak <- gam_df %>%
  left_join(
    peak_results %>%
      dplyr::select(samplingperiod, peak_hour) %>%
      rename(gam_hour_after_sunset = peak_hour),
    by = "samplingperiod"
  )

# step 2: for each samplingperiod, select row closest to gam_hour_after_sunset
peak_df <- gam_df_peak %>%
  group_by(samplingperiod) %>%
  group_modify(~ {
    df <- .
    # if no gam positive peak, return a row with na
    if (all(is.na(df$gam_hour_after_sunset))) {
      tibble(
        samplingperiod = df$samplingperiod[1],
        gam_hour_after_sunset = NA_real_,
        hour_after_sunset = NA_real_,
        datetime = as.POSIXct(NA)
      )
    } else {
      # select row with hour_after_sunset closest to gam peak hour
      df %>% slice_min(abs(hour_after_sunset - gam_hour_after_sunset), n = 1)
    }
  }) %>%
  ungroup() %>%
  mutate(
    date = as.Date(datetime),
    year = year(date),
    season = case_when(
      date >= as.Date(paste0(year, "-03-15")) &
        date <= as.Date(paste0(year, "-06-15")) ~ "spring",
      date >= as.Date(paste0(year, "-08-15")) &
        date <= as.Date(paste0(year, "-11-15")) ~ "fall",
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::select(-date, -year)

# write file
write.csv(peak_df, paste0(out_dir,"/peak_df_", y, ".csv"))
