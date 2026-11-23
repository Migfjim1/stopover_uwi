### setup script - call in other scripts to install/load necessary packages

## define the packageLoad function
packageLoad <- function(x) {
  for (i in seq_along(x)) {
    pkg <- x[i]
    tryCatch({
      if (!pkg %in% rownames(installed.packages())) {
        install.packages(pkg)
      }
      library(pkg, character.only = TRUE)
    }, error = function(e) {
      message("Skipping ", pkg, ": ", conditionMessage(e))
    })
  }
}

# create a string of package names 
packages <- c('bioRad',
              'corrplot',
              'data.table',
              'devtools',
              'dplyr',
              'elevatr',
              'foreign',
              'furrr',
              'future',
              'geosphere',
              'getRad',
              'ggplot2',
              'lubridate',
              'lutz',
              'mapview',
              'mgcv',
              'patchwork',
              'purrr',
              'radar',
              'randomForest',
              'raster',
              'RColorBrewer',
              'rhdf5',
              'sf',
              'stringr',
              'terra',
              'tibble',
              'tidyr',
              'viridis',
              'vol2birdR',
              'webshot',
              'zoo')

# radar specific installs - RUN IF BIORAD IS NEW TO COMP
#devtools::install_github("adokter/bioRad")

#if (!requireNamespace("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("rhdf5")

# mistnet
vol2birdR::install_mistnet()
vol2birdR::install_mistnet_model()

# run packageLoad function on packages string
packageLoad(packages)
