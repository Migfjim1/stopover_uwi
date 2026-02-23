library(mgcv)
library(dplyr)
library(randomForest)

data <- readRDS(
  "./data/samplingperiod_curve_cat.rds"
)

data <- split(
  data,
  factor(data$samplingperiod)
)

# get the classes from each GAM
gam_classes <- sapply(
  data,
  function(x){
    unique(x$curve_cat)
  }
)



# I modifi
find_peak_increase <- function(df, k = 10, n_grid = 500) {
  
  df <- df[complete.cases(df),]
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

my_gams <- vector(
  "list",
  length = length(data)
)
for(i in 1:length(my_gams)){
  one_df <- data[[i]]
  my_gams[[i]] <- find_peak_increase(
    one_df
  )
}

# drop gams that had errors being fit to the data
to_go <- sapply(
  my_gams,
  function(x){
    nrow(x) ==1 && is.na(x$peak_hour)
  }
)
if(any(to_go)){
  my_gams <- my_gams[!to_go]
  gam_classes <- gam_classes[!to_go]
}

# generate some new gam classes to do this in two steps
step_1_classes <- dplyr::case_when(
  gam_classes %in% c("no_peak", "missed_peak") ~ "inspect",
  gam_classes == "good" ~ "good"
)
step_1_classes <- factor(step_1_classes)

# classify metrics about each gam to generate our dataset

# my_gams = output from find_peak_increase
# class = class of GAM if available (i.e., you will
#   have the class to train the model. For predictions
#   with new data you will not).
# scale_y = do you want to 
# calculate_gam_features <- function(my_gams, class = NULL, scale_y = FALSE) {
#   # what we are storing this in
#   gam_features <- vector("list", length(my_gams))
#   # loop through everything
#   for (i in 1:length(my_gams)) {
#     tmp <- my_gams[[i]]
#     x <- unlist(tmp$grid)
#     y <- unlist(tmp$preds)
#     n <- length(y)
#     
#     # Optionally scale y to 0-1
#     if(scale_y) {
#       y <- (y - min(y)) / (max(y) - min(y))
#     }
#     
#     # slope indices (at least 1 point)
#     start_idx <- 1:max(1, floor(n * 0.05))
#     end_idx   <- max(1, ceiling(n * 0.95)):n
#     
#     # slopes
#     start_slope   <- mean(diff(y[start_idx]))
#     end_slope     <- mean(diff(y[end_idx]))
#     overall_slope <- mean(diff(y))
#     
#     # start and end means
#     start_mean <- mean(y[start_idx])
#     end_mean   <- mean(y[end_idx])
#     
#     # peak info
#     max_peak <- which.max(y)
#     peak_hour <- x[max_peak]
#     relative_peak_position <- peak_hour / max(x)
#     
#     # number of peaks
#     is_peak <- diff(sign(diff(y))) == -2
#     peak_vals <- y[which(is_peak) + 1]
#     n_peaks <- length(peak_vals)
#     
#     # peak prominence
#     if(n_peaks > 0){
#       max_peak_to_all_ratio <- max(peak_vals) / sum(peak_vals)
#     } else {
#       max_peak_to_all_ratio <- 0
#     }
#     # another version of this
#     peak_magnitude <- (
#       max(y) - mean(y)
#     ) / sd(y)
#     
#     if(n_peaks > 1){
#       sorted_peaks <- sort(peak_vals, decreasing = TRUE)
#       peak_ratio_1_2 <- sorted_peaks[1] / sorted_peaks[2]
#     } else {
#       peak_ratio_1_2 <- 0
#     }
#     
#     # start/end comparisons
#     start_val <- y[1]
#     end_val   <- y[n]
#     start_to_peak <- max(y) - start_val
#     start_to_end  <- start_val - end_val
#     
#     # curvature
#     deriv2 <- diff(diff(y))
#     curve_strength <- mean(abs(deriv2))
#     
#     # variance in slope
#     slope_variance = var(diff(y))
#     
#     # area under curve
#     auc <- sum(y)
#     
#     # how much of the data is above half the peak size?
#     peak_width <- sum(y > max(y) * 0.5)
#     
#     # store features
#     gam_features[[i]] <- data.frame(
#       range_of_y           = max(y) - min(y),
#       start_slope          = start_slope,
#       end_slope            = end_slope,
#       overall_slope        = overall_slope,
#       relative_peak_position = relative_peak_position,
#       n_peaks              = n_peaks,
#       max_peak_to_all_ratio = max_peak_to_all_ratio,
#       start_to_peak        = start_to_peak,
#       start_to_end         = start_to_end,
#       curve_strength       = curve_strength,
#       auc = auc,
#       peak_magnitude = peak_magnitude,
#       slope_variance = slope_variance,
#       peak_ratio_1_2 = peak_ratio_1_2,
#       peak_width = peak_width
#     )
#     if(!is.null(class)){
#       gam_features[[i]]$class <- class[i]
#     }
#   }
#   
#   # combine into a single data frame
#   dplyr::bind_rows(gam_features)
# }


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
    
<<<<<<< HEAD
=======

    if(n_peaks > 1){
      sorted_peaks <- sort(peak_vals, decreasing = TRUE)
      peak_dominance <- (sorted_peaks[1] - sorted_peaks[2]) / (sorted_peaks[1] + 1e-8)
    } else {
      peak_dominance <- 1
    }
    
>>>>>>> 2d602ed0000fc8218f7504779055e94a97c6fc11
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

gam_features <- calculate_gam_features(
  my_gams = my_gams,
  class = step_1_classes
)
gam_features$class <- factor(gam_features$class)

rf_model <- randomForest(
  class ~ .,
  data = gam_features,
  ntree = 1000,
  importance = TRUE
)
rf_model

# look at importance here
hm <-importance(rf_model)
hm

# figure out the threshold to use
pred_probs <- predict(
  rf_model,
  newdata = gam_features,
  type = "prob"
)

thresholds <- seq(0.1, 0.9, by = 0.01)
results <- data.frame(
  threshold = thresholds,
  TP = NA,
  TN = NA,
  FP = NA,
  FN = NA,
  sensitivity = NA,
  specificity = NA,
  accuracy = NA
)


for (i in 1:length(thresholds)) {
  t <- thresholds[i]
  
  pred_class <- ifelse(pred_probs[,"good"] >= t, "good", "inspect")
  
  cm <- table(pred_class, step_1_classes) # or your recoded binary class
  TP <- cm["good","good"]
  TN <- cm["inspect","inspect"]
  FP <- cm["good","inspect"]
  FN <- cm["inspect","good"]
  
  results$TP[i] <- TP
  results$TN[i] <- TN
  results$FP[i] <- FP
  results$FN[i] <- FN
  results$sensitivity[i] <- TP / (TP + FN)
  results$specificity[i] <- TN / (TN + FP)
  results$accuracy[i] <- (TP + TN) / sum(cm)
}
# and the scores for each class per model
threshold <- 0.40  # your chosen threshold
pred_class <- ifelse(pred_probs[,"good"] >= threshold, "good", "inspect")
conf_matrix <- table(Predicted = pred_class, Actual = step_1_classes)
conf_matrix

saveRDS(
  rf_model,
  "./data/rf_gam_classifier_good_vs_inspect.rds"
)
