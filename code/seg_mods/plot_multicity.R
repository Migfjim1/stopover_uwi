library(brms)
#library(marginaleffects)
library(bayesplot)
library(ggplot2)
library(sf)
library(terra)
library(dplyr)
library(tidyr)
#library(tidybayes)


# check out spring
options(mc.cores = 4, brms.backend = 'cmdstanr')

mod <- readRDS("./results/spring_fall_pilot_rirs.RDS")

mod_sum <- summary(mod)
betas <- coef(mod)



spring <- TRUE
source("./code/seg_mods/prep_multi_city.R")
tmp_df <- model_df
tmp_df$season <- "spring"
spring <- FALSE
source("./code/seg_mods/prep_multi_city.R")
model_df$season <- "fall"

model_df <- dplyr::bind_rows(
  tmp_df,
  model_df
)

model_df$season <- factor(
  model_df$season
)


city_map <- read.csv(
  "./data/seg_mods_data/covariates/nexrad_to_city_map.csv"
)
city_level <- read.csv(
  "./data/second_pass_seg_processing/city_level_segregation.csv"
)

city_level <- dplyr::inner_join(
  city_level,
  city_map,
  by = c("city" = "city_name")
)
city_level$city[
  city_level$city == "Washington--Arlington, DC--VA--MD"
] <- "Washington DC"

city_level$city[
  city_level$city == "Chicago, IL--IN"
] <- "Chicago, IL"

city_level$city[
  city_level$city == "Portland, OR--WA"
] <- "Portland, OR"

city_level$pretty_city <- factor(
  city_level$city,
  levels = city_level$city[
    order(city_level$seg)
  ]
)
pred_df <- model_df |> 
  dplyr::select(
    city, seg_s, total_pop_s,
    season
  ) |> 
  dplyr::distinct()

pred_df$ls_gmc <- 0
pred_df$total_pop_gmc <- 0
pred_df$openness <- log(1)

mod_post <- as_draws_df(mod)


mod_preds <- pred_df |> 
  dplyr::select(
    city, season
  )
mod_preds$est <- NA
mod_preds$lower <- NA
mod_preds$upper <- NA
for(city in 1:nrow(city_map)){
  my_city <- city_map$raster[city]
  city_mm <- pred_df[
    pred_df$city == my_city,
  ]
  # fall preds (reference category)
  mod_post_fall <- c(
    "b_ls_gmc",
    "b_ls_gmc:seg_s",
    "b_ls_gmc:total_pop_s",
    paste0(
      "r_city[", my_city, ",ls_gmc]"
    )
  )
  mod_post_fall <- as.matrix(
    mod_post[,mod_post_fall]
  )
  tmp_pred_fall <- mod_post_fall[,1] +
    mod_post_fall[,2] * city_mm$seg_s[1] +
    mod_post_fall[,3] * city_mm$total_pop_s[1] +
    mod_post_fall[,4]
  
  mod_post_spring <- c(
    "b_ls_gmc",
    "b_ls_gmc:seg_s",
    "b_ls_gmc:seasonspring",
    "b_ls_gmc:seg_s:seasonspring",
    "b_ls_gmc:total_pop_s",
    "b_ls_gmc:seasonspring:total_pop_s",
    paste0(
      "r_city[", my_city, ",ls_gmc]"
    )
  )
  mod_post_spring <- as.matrix(
    mod_post[,mod_post_spring]
  )
  
  tmp_pred_spring <- mod_post_spring[,1] +
    mod_post_spring[,2] * city_mm$seg_s[2] +
    mod_post_spring[,3]  +
    mod_post_spring[,4] * city_mm$seg_s[2] +
    mod_post_spring[,5] * city_mm$total_pop_s[2] +
    mod_post_spring[,6] * city_mm$total_pop_s[2] +
    mod_post_spring[,7]
  
  mod_preds$est[
    mod_preds$city == my_city &
      mod_preds$season == "fall"
  ] <-  median(exp(tmp_pred_fall))
  mod_preds$lower[
    mod_preds$city == my_city &
      mod_preds$season == "fall"
  ] <- quantile(exp(tmp_pred_fall), probs = c(0.05))
  mod_preds$upper[
    mod_preds$city == my_city &
      mod_preds$season == "fall"
  ] <- quantile(exp(tmp_pred_fall), probs = c(0.95))
  
  mod_preds$est[
    mod_preds$city == my_city &
      mod_preds$season == "spring"
  ] <-  median(exp(tmp_pred_spring))
  mod_preds$lower[
    mod_preds$city == my_city &
      mod_preds$season == "spring"
  ] <- quantile(exp(tmp_pred_spring), probs = c(0.05))
  mod_preds$upper[
    mod_preds$city == my_city &
      mod_preds$season == "spring"
  ] <- quantile(exp(tmp_pred_spring), probs = c(0.95))
  
  
}



mod_preds <- dplyr::inner_join(
  mod_preds,
  city_level[,c("raster", "pretty_city")],
  by = c("city" = "raster")
)




city_order <- levels(mod_preds$pretty_city)

bg <- data.frame(
  city = city_order[seq(2, length(city_order), by = 2)],
  ymin = seq(2, length(city_order), by = 2) - 0.5,
  ymax = seq(2, length(city_order), by = 2) + 0.5
)

p1 <- ggplot(mod_preds, 
       aes(x = est, y = pretty_city, color = season)) +
  geom_rect(
    data = bg,
    aes(
      xmin = -Inf,
      xmax = Inf,
      ymin = ymin,
      ymax = ymax
    ),
    inherit.aes = FALSE,
    fill = "grey90"
  ) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbarh(
    aes(xmin = lower, xmax = upper),
    height = 0.2,
    position = position_dodge(width = 0.5)
  ) +
  geom_point(
    size = 3,
    position = position_dodge(width = 0.5)
  ) +
  scale_color_manual(
    values = c(
      spring = "#F9564F",
      fall = "#52489C"
    )
  ) + 
  theme_classic(base_size = 14) +
  labs(
    x = "Marginal effect of local segregation on migratory bird stopover",
    y = NULL,
    color = "Season"
  )

  ggsave(
    filename = "./plots/pilot_analysis_marg_effect_local_seg.tiff",
    plot = p1,
    width = 8,
    height = 6,
    compression  = "lzw"
  )

# Plot out the average reflectivity across seasons
  # for each city.
  
  avg_pred <- pred_df
  avg_pred$est <- NA
  avg_pred$lower <- NA
  avg_pred$upper <- NA
  for(city in 1:nrow(city_map)){
    my_city <- city_map$raster[city]
    city_mm <- pred_df[
      pred_df$city == my_city,
    ]
    # fall preds (reference category)
    mod_post_fall <- c(
      "Intercept",
      "b_seg_s",
      "b_total_pop_s",
      paste0(
        "r_city[", my_city, ",Intercept]"
      )
    )
    mod_post_fall <- as.matrix(
      mod_post[,mod_post_fall]
    )
    tmp_pred_fall <- mod_post_fall[,1] +
      mod_post_fall[,2] * city_mm$seg_s[1] +
      mod_post_fall[,3] * city_mm$total_pop_s[1] +
      mod_post_fall[,4]
    if(city == 1){
      city_avg_fall <- exp(mod_post_fall[,1])
    }

    
    mod_post_spring <- c(
      "Intercept",
      "b_seasonspring",
      "b_seg_s",
      "b_seg_s:seasonspring",
      "b_total_pop_s",
      "b_seasonspring:total_pop_s",
      paste0(
        "r_city[", my_city, ",Intercept]"
      )
    )
    mod_post_spring <- as.matrix(
      mod_post[,mod_post_spring]
    )
    
    tmp_pred_spring <- mod_post_spring[,1] +
      mod_post_spring[,2] + 
      mod_post_spring[,3] * city_mm$seg_s[2] +
      mod_post_spring[,4] * city_mm$seg_s[2] +
      mod_post_spring[,5] * city_mm$total_pop_s[2] +
      mod_post_spring[,6] * city_mm$total_pop_s[2] +
      mod_post_spring[,7]
    if(city == 1){
      city_avg_spring <- exp(mod_post_spring[,1] +
                               mod_post_spring[,2])
    }
    
    avg_pred$est[
      avg_pred$city == my_city &
        avg_pred$season == "fall"
    ] <-  median(exp(tmp_pred_fall))
    avg_pred$lower[
      avg_pred$city == my_city &
        avg_pred$season == "fall"
    ] <- quantile(exp(tmp_pred_fall), probs = c(0.05))
    avg_pred$upper[
      avg_pred$city == my_city &
        avg_pred$season == "fall"
    ] <- quantile(exp(tmp_pred_fall), probs = c(0.95))
    
    avg_pred$est[
      avg_pred$city == my_city &
        avg_pred$season == "spring"
    ] <-  median(exp(tmp_pred_spring))
    avg_pred$lower[
      avg_pred$city == my_city &
        avg_pred$season == "spring"
    ] <- quantile(exp(tmp_pred_spring), probs = c(0.05))
    avg_pred$upper[
      avg_pred$city == my_city &
        avg_pred$season == "spring"
    ] <- quantile(exp(tmp_pred_spring), probs = c(0.95))
    
  }
  
  global_average <- data.frame(
    season = factor(c("fall", "spring")),
    est = c(
      median(city_avg_fall),
      median(city_avg_spring)
    ),
    lower = c(
      quantile(
        city_avg_fall,
        0.05),
      quantile(
        city_avg_spring,
        0.05)
    ),
    upper = c(
      quantile(
        city_avg_fall,
        0.95),
      quantile(
        city_avg_spring,
        0.95)
    )
  )
  
  
  # for plotting purposes
  global_average <- global_average |>
    mutate(
      x = ifelse(season == "spring", 1, 2),
      xmin = x - 0.35,
      xmax = x + 0.35
    )
  # global_average$x <- c(1, 2)   # or match the factor order
  # global_average$xmin <- global_average$x - 0.35
  # global_average$xmax <- global_average$x+ 0.35
  
  avg_pred <- dplyr::inner_join(
    avg_pred,
    city_level[,c("raster", "pretty_city")],
    by = c("city" = "raster")
  )
  
  

  
  city_order <- avg_pred |>
    filter(season == "fall") |>
    arrange(est) |>
    pull(pretty_city)
  
  avg_pred <- avg_pred |>
    mutate(pretty_city = factor(pretty_city, levels = city_order))
  
  windows(6,6)
  pos <- position_jitter(
    width = 0.08,
    height = 0,
    seed = 123
  )
  
 p2 <-  ggplot() +
    geom_rect(
      data = global_average,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = lower,
        ymax = upper
      ),
      inherit.aes = FALSE,
      fill = "grey80",
      alpha = 0.6
    ) +
    geom_segment(
      data = global_average,
      aes(
        x = xmin,
        xend = xmax,
        y = est,
        yend = est
      ),
      linewidth = 1
    ) +
    geom_line(
      data = avg_pred,
      aes(
        x = season,
        y = est,
        group = pretty_city
      ),
      color = "grey40",
      alpha = 0.4,
      linewidth = 0.4
    ) +
    geom_point(
      data = avg_pred,
      aes(
        x = season,
        y = est,
        fill = pretty_city
      ),
      shape = 21,
      color = "black",
      position = pos,
      size = 4
    ) +
    scale_x_discrete(
      limits = c("spring", "fall")
    ) +
    scale_fill_viridis_d(
      option = "D",
      end = 0.9,
      guide = guide_legend(reverse = TRUE)
    ) +
    labs(
      x = NULL,
      y = "Average reflectivity",
      fill = "City"
    ) +
    theme_classic(base_size = 20) +
    theme(legend.title = element_text(hjust = 0.4),
          legend.key.height = unit(1.3, "cm"))
  
 ggsave(
   filename = "./plots/average_reflectivity_among_cities.tiff",
   plot = p2,
   width = 6,
   height = 6,
   compression  = "lzw"
 )
 
  