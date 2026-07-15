library(sf)
library(terra)
library(dplyr)
library(brms)

# load rasters of seg (predictor) and stopover (response)
r_seg <- rast(
  "data/seg_mods_data/chicago_seg.tif"
)
r_stopover <- rast(
  "data/seg_mods_data/fall_stopover_horton_chicago.tif"
)

plot(r_stopover)

# double check they are exactly the same crs, res, ext.
# OH. maybe the rds/tif thing is that bc mason is basing seg tifs on my tifs, I don't need to match? prob, ask him.
crs(r_seg) == crs(r_stopover)
res(r_seg) == res(r_stopover)
ext(r_seg) == ext(r_stopover)

# create raster stack->df for model fitting
r_stack <- c(r_seg, r_stopover)
names(r_stack) <- c("seg", "stopover") # keeping field names just so model syntax is clear
model_df <- as.data.frame(r_stack, na.rm = TRUE)

# check the data, make sure it looks right, inspect distributions, etc.
head(model_df)
summary(model_df)
nrow(model_df)
hist(model_df$seg)
hist(model_df$stopover)

# i think it maybe makes sense to log trans seg
model_df$log_seg <- log(model_df$seg)
hist(model_df$log_seg, main = "log(seg)", xlab = "")

model_df$seg_scaled <- scale(
  model_df$seg
)

# should talk to mason about priors, my initial choices:
# intercept prior centered = stopover mean (~150)
# slope prior centered at 0
# exponential dist on sigma bc idk? - strictly positive
# i.e. weakly informed priors 
priors <- c(
  prior(normal(150, 30), class = Intercept),
  prior(normal(0, 10),   class = b),
  prior(exponential(1),  class = sigma)
)

# model fit - hyperparameters adapted from previous models, can prob tune with diff warmup, iter, etc.
fit <- brm(
  stopover ~ seg_scaled,
  data   = model_df,
  family = gaussian(),
  prior  = priors,
  chains = 4,
  iter   = 2000,
  warmup = 1000,
  cores  = 4,
  seed   = 42
)

# summarize, plot model
summary(fit)
plot(fit)

# run posterior predictive check
pp_check(fit, ndraws = 100)

# conditional effect of log_seg on stopover
conditional_effects(fit)

# WHAT IF I TRY THIS AS A GAMMA REG
# i think I just need to change the priors to reflect log scale
# priors
priors_gamma <- c(
  prior(normal(5, 1),  class = Intercept),  
  prior(normal(0, 1),  class = b),
  prior(exponential(1), class = shape)      
)

# and obv change the model family 
fit_gamma <- brm(
  stopover ~ log_seg,
  data   = model_df,
  family = Gamma(link = "log"),
  prior  = priors_gamma,
  chains = 4,
  iter   = 2000,
  warmup = 1000,
  cores  = 4,
  seed   = 42
)

# run same sets of checks/summary yada yada
# summarize, plot model
summary(fit_gamma)
plot(fit_gamma)

# run posterior predictive check
pp_check(fit_gamma, ndraws = 100)

# conditional effect of log_seg on stopover
conditional_effects(fit_gamma)

