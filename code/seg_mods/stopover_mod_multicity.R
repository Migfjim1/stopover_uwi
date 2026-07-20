library(sf)
library(terra)
library(dplyr)
library(brms)
sf::sf_use_s2(FALSE)

options(mc.cores = 4, brms.backend = 'cmdstanr')
# fit spring only
# Spring or Fall analysis?
spring <- TRUE

source(
  "./code/seg_mods/prep_multi_city.R"
)

# The priors
priors <- c(
  prior(normal(0, 1), class = "b"),
  prior(normal(0, 2), class = "Intercept"),
  prior(exponential(1), class = "sd"),
  # prior(lkj(2), class = "cor"),
  prior(exponential(1), class = "shape")
)

# the formula for the log-linear predictor
form <- bf(
  eta_masked ~
    ls_gmc * seg_s+
    ls_gmc * total_pop_s+
    total_pop_gmc * seg_s+
    total_pop_gmc * total_pop_s+
    offset(log(openness)) +
    (1  + ls_gmc + total_pop_gmc || city),
  family = Gamma(link = "log")
)

# fit the model
fit <- brm(
  formula = form,
  data = model_df,
  family = Gamma(link = "log"),
  prior = priors,
  chains = 4,
  cores = 4,
  iter = 4000,
  warmup = 2000,
  seed = 36125
)


saveRDS(
  fit,
  "./results/spring_only_pilot_rirs.RDS"
)
# Spring or Fall analysis?
spring <- FALSE

source(
  "./code/seg_mods/prep_multi_city.R"
)


# The priors
priors <- c(
  prior(normal(0, 1), class = "b"),
  prior(normal(0, 2), class = "Intercept"),
  prior(exponential(1), class = "sd"),
  # prior(lkj(2), class = "cor"),
  prior(exponential(1), class = "shape")
)

# the formula for the log-linear predictor
form <- bf(
  eta_masked ~
    ls_gmc * seg_s+
    ls_gmc * total_pop_s+
    total_pop_gmc * seg_s+
    total_pop_gmc * total_pop_s+
    offset(log(openness)) +
    (1  + ls_gmc + total_pop_gmc || city),
  family = Gamma(link = "log")
)

# fit the model
fit <- brm(
  formula = form,
  data = model_df,
  family = Gamma(link = "log"),
  prior = priors,
  chains = 4,
  cores = 4,
  iter = 4000,
  warmup = 2000,
  seed = 36125
)

saveRDS(
  fit,
  "./results/fall_only_pilot_rirs.RDS"
)



# fit a combined spring / fall model
spring <- TRUE

source(
  "./code/seg_mods/prep_multi_city.R"
)

model_df_spring <- model_df
model_df_spring$season <- "spring"

spring <- FALSE

source(
  "./code/seg_mods/prep_multi_city.R"
)
model_df_fall <- model_df
model_df_fall$season <- "fall"


model_df <- dplyr::bind_rows(
  model_df_spring,
  model_df_fall
)
model_df$season <- factor(
  model_df$season
)
# The priors
priors <- c(
  prior(normal(0, 1), class = "b"),
  prior(normal(0, 2), class = "Intercept"),
  prior(exponential(1), class = "sd"),
 # prior(lkj(2), class = "cor"),
  prior(exponential(1), class = "shape")
)

# the formula for the log-linear predictor
form <- bf(
  eta_masked ~
    ls_gmc * seg_s *season+
    ls_gmc * total_pop_s *season+
    total_pop_gmc * seg_s *season+
    total_pop_gmc * total_pop_s *season+
    offset(log(openness)) +
    (1  + ls_gmc + total_pop_gmc || city),
  family = Gamma(link = "log")
)

# fit the model
fit <- brm(
  formula = form,
  data = model_df,
  family = Gamma(link = "log"),
  prior = priors,
  chains = 4,
  cores = 4,
  iter = 4000,
  warmup = 2000,
  seed = 36188
)

saveRDS(
  fit,
  "./results/spring_fall_pilot_rirs.RDS"
)


# run same sets of checks/summary yada yada
# summarize, plot model
# summary(fit_gamma)
# plot(fit_gamma)

# # run posterior predictive check
# pp_check(fit_gamma, ndraws = 100)
# 
# # conditional effect of log_seg on stopover
# conditional_effects(fit_gamma)

