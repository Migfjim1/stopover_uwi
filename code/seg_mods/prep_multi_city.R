
raster_list_to_df <- function(raster_list,
                              include_xy = TRUE,
                              na.rm = TRUE) {
  
  df_list <- vector("list", length(raster_list))
  
  for(i in seq_along(raster_list)) {
    
    tmp <- terra::as.data.frame(
      raster_list[[i]],
      xy = include_xy,
      na.rm = na.rm,
      cells = TRUE
    )
    # Add city name from the list names
    tmp$city <- names(raster_list)[i]
    
    df_list[[i]] <- tmp
  }
  
  dplyr::bind_rows(df_list)
}

if(spring){
  season <- "spring"
} else {
  season <- "fall"
}

# load rasters of seg (predictor) and stopover (response)
nrd_files <- list.files(
  "./data/seg_mods_data/mj_output/",
  pattern = paste0("_",season,"\\.tif"),
  full.names = TRUE,
  recursive = TRUE
)

nrd <- lapply(
  nrd_files,
  terra::rast
)
# name them
names(nrd) <- sapply(
  strsplit(
    nrd_files,
    "/"  
  ),
  "[[",
  5
)

nrd <- raster_list_to_df(
  raster_list = nrd,
  include_xy = TRUE,
  na.rm = TRUE
)

# segregation
seg_files <- list.files(
  "./data/seg_mods_data/covariates/segregation/2023/",
  pattern = "\\.tif",
  full.names = TRUE,
  recursive = TRUE
)

seg <- lapply(
  seg_files,
  terra::rast
)
# name them
names(seg) <- sapply(
  strsplit(
    seg_files,
    "/"  
  ),
  "[[",
  7
)
names(seg) <- gsub(
  "\\.tif",
  "",
  names(seg)
)

seg <- raster_list_to_df(
  raster_list = seg,
  include_xy = TRUE,
  na.rm = TRUE
)

# total population
tp_files <- list.files(
  "./data/seg_mods_data/covariates/total_population/2023/",
  pattern = "\\.tif",
  full.names = TRUE,
  recursive = TRUE
)

tp <- lapply(
  tp_files,
  terra::rast
)
# name them
names(tp) <- sapply(
  strsplit(
    tp_files,
    "/"  
  ),
  "[[",
  7
)
names(tp) <- gsub(
  "\\.tif",
  "",
  names(tp)
)

tp <- raster_list_to_df(
  raster_list = tp,
  include_xy = TRUE,
  na.rm = TRUE
)


# join all of them together now
model_df <- dplyr::inner_join(
  nrd,
  seg,
  by = c("city", "cell", "x", "y")
) |> dplyr::inner_join(
  tp,
  by = c("city", "cell", "x", "y")
)

model_df$total_pop <- log(
  model_df$total_pop
)

# group mean center the covariates
model_df <- model_df |> 
  group_by(city) |> 
  mutate(
    across(
      c(ls, total_pop),
      ~ .x - mean(.x, na.rm = TRUE),
      .names = "{.col}_gmc"
    )
  ) |> 
  ungroup() |> 
  mutate(
    ls_gmc = ls_gmc / sd(ls_gmc),
    total_pop_gmc = total_pop_gmc / sd(total_pop_gmc)
  )
  


# read in some city-level covariates
city_level <- read.csv(
  "./data/second_pass_seg_processing/city_level_segregation.csv"
)

city_level$seg_s <- scale(city_level$seg) |> 
  as.numeric()
city_level$total_pop_s <- scale(
  city_level$total_pop
) |> 
  as.numeric()

# read in way to map city_level to original data
city_map <- read.csv(
  "./data/seg_mods_data/covariates/nexrad_to_city_map.csv"
)

city_level <- dplyr::inner_join(
  city_level,
  city_map,
  by = c("city" = "city_name")
)

model_df <- dplyr::inner_join(
  model_df,
  city_level[,c("raster", "flyway",
                "seg_s", "total_pop_s")],
  by = c("city" = "raster")
)


model_df$city <- factor(model_df$city)
model_df$flyway <- factor(model_df$flyway)
model_df$openness <- 1 - model_df$blockage




to_report <- paste0(
  "The following objects are present in your\n",
  "working directory:\n",
  "1. city_level: Raw city-level covariates.\n",
  "2. city_map: Key-value pairs for nexrad\n\t     code to city name.\n",
  "3. model_df: The data.frame for analysis."
) 
cat(to_report)

rm(nrd, seg, tp, nrd_files, seg_files, tp_files, season,
   raster_list_to_df, to_report)
