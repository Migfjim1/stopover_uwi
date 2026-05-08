# Linking Avian Migratory Stopover to Legacies of Urban Inequity
This repo contains the scripts and codebase for data downloading, processing, and analysis for a research project focused on understanding the relationships between urban stopover and legacies of social segregation in cities. The project is led by Mikko Jimenez and Mason Fidino, both based at the Urban Wildlife Institute.  

Please direct inquiries to Mikko Jimenez (Mjimenez [at] lpzoo.org). 

# Repo structure
The repository is organized as an R project with folders for 'code' and 'data.' 

The code folder contains subfolders:
- **city-selection:** Contains all scripts used to select focal cities to include in analysis
- **nexrad:** Contains all scripts used in pipeline for estimating stopover densities with NEXRAD weather surveillance radar data
- **wind:** Contains scripts used to estimate wind vectors (did not end up using)
- **scratch:** Contains draft scripts that Mikko wants to keep in case they become useful/for future reference

## Description of scripts
### nexrad
- **0_blockXclut.R:** This script creates a raster stack with blockage and clutter layers as measures of potential bias to be addressed further downstream. It also produces these rasters as a mask of city-specific boundaries, which will be used downstream to clip radar output. 
- **1_nexrad_download.R:** This script downloads raw, levell II weather radar data from AWS bucket. Currently set up to loop through years and seasons of interest for a single radar station. 
- **2_nexrad_process.R:** This script takes raw levell II files and processes them into rasters. Key steps include: running MistNet to remove preceiptation, applying range-corrective factors to integrate information across different scans/distances from radar, and collecting sampling process values per cell to be used in masking problem cells downstream. 
- **3_scan_mask_integrate.R:** This script integrates processed rasters and the masks produced in 0_blockXclut.R, creating a stacked raster to be used to fit GAMs in next step.
- **4_gam_peak.R:** This script fits GAM using all available scans for each night of migration, and uses GAM to identify the point of peak increase in reflectivity. This point is matched to a scan and each nights peak scan is recorded into a df.
- **5_calc_stopover.R:** This script identifies peak scans from previous step, reads in those scans, and produces an 'averaged' raster, representing the mean value for each cell across all peak scans. 

The data folder contains subfolders:
- **nexrad_sample:** This is a sample data folder of 50 raw radar scans to be used in testing the processing script. 

# Recommended workflow 
Given the large amounts of spatial data needed to produce stopover estimates (approx ~250GB per radar station), we have set up our workflow to store and run all intermediate files on an external hard drive. Thus, our file organization starts from a base 'data' folder stored on said external drive (see diagram below). The nexrad scripts are numbered and written to be run sequentially (including writing necessary filepaths/folders). Note that data split into years and seasons at several points in the script and final output is written as spring and fall rasters that represent the average across all years interest at a the specied radar station. 

*Bailey - For running sample data to test the processing script, we've included 50 raw radar scans in the repos data/nexrad_sample folder (it includes several subfolders to remain consistent with our workflow). If running multiple times, you will just need to take the raw files from the 'graveyard' and put the back in the 'spring' folder. 

All scripts have been tested on Apple M2 Ultra (64 GB, Tahoe 26.4.1) R Version 2025.05.1+513 (2025.05.1+513). Printed sessionInfo() below.

```r
sessionInfo()
R version 4.5.1 (2025-06-13)
Platform: aarch64-apple-darwin20
Running under: macOS Tahoe 26.4.1

Matrix products: default
BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: America/Chicago
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] zoo_1.8-14           webshot_0.5.5        vol2birdR_1.2.1      tidyr_1.3.2          tibble_3.3.1        
 [6] terra_1.9-11         stringr_1.6.0        sf_1.1-0             rhdf5_2.54.1         RColorBrewer_1.1-3  
[11] raster_3.6-32        sp_2.2-1             randomForest_4.7-1.2 radar_1.0.0          purrr_1.2.1         
[16] patchwork_1.3.2      mgcv_1.9-3           nlme_3.1-168         mapview_2.11.4       lutz_0.3.2          
[21] lubridate_1.9.5      ggplot2_4.0.2        geosphere_1.5-20     furrr_0.3.1          future_1.67.0       
[26] foreign_0.8-90       elevatr_0.99.1       dplyr_1.2.0          devtools_2.4.5       usethis_3.2.1       
[31] data.table_1.17.8    corrplot_0.95        bioRad_0.11.0.9000  

loaded via a namespace (and not attached):
 [1] tidyselect_1.2.1    farver_2.1.2        S7_0.2.1            fastmap_1.2.0       leaflet_2.2.3      
 [6] promises_1.4.0      digest_0.6.39       timechange_0.4.0    mime_0.13           lifecycle_1.0.5    
[11] ellipsis_0.3.2      magrittr_2.0.4      compiler_4.5.1      rlang_1.1.7         tools_4.5.1        
[16] htmlwidgets_1.6.4   pkgbuild_1.4.8      classInt_0.4-11     pkgload_1.5.1       KernSmooth_2.23-26 
[21] miniUI_0.1.2        withr_3.0.2         grid_4.5.1          stats4_4.5.1        urlchecker_1.0.1   
[26] profvis_0.4.0       leafem_0.2.5        xtable_1.8-4        e1071_1.7-17        Rhdf5lib_1.32.0    
[31] progressr_0.17.0    globals_0.18.0      scales_1.4.0        dichromat_2.0-0.1   cli_3.6.5          
[36] generics_0.1.4      remotes_2.5.0       otel_0.2.0          rstudioapi_0.17.1   sessioninfo_1.2.3  
[41] DBI_1.3.0           cachem_1.1.0        proxy_0.4-29        splines_4.5.1       assertthat_0.2.1   
[46] parallel_4.5.1      base64enc_0.1-6     vctrs_0.7.2         Matrix_1.7-4        listenv_0.9.1      
[51] crosstalk_1.2.2     units_1.0-1         glue_1.8.0          parallelly_1.45.1   codetools_0.2-20   
[56] stringi_1.8.7       gtable_0.3.6        later_1.4.4         pillar_1.11.1       rhdf5filters_1.22.0
[61] htmltools_0.5.9     satellite_1.0.6     R6_2.6.1            shiny_1.11.1        lattice_0.22-7     
[66] png_0.1-9           memoise_2.0.1       httpuv_1.6.16       class_7.3-23        Rcpp_1.1.1         
[71] fs_2.0.1            pkgconfig_2.0.3
```

### 📁 Data Folder Structure
```text
data/
├── nexrad_site_list_with_utm.csv         # metadata for nexrad stations
├── tig_df.csv                            # metadata for tiger city boundaries
├── city_select                           # data used in city selection criteria
│   ├── city_bounds/tl_2025_us_uac20.shp
├── nexrad                                # all data used in nexrad stopover pipeline
│   ├── NEXRADSITE (e.g. KLOT, KDTX, etc) # subfolder for each radar station
│       ├──clutter                        # data used to produced clutter masks
│           ├──raw                        # raw data
│           ├──mask                       # mask output
│       ├──stopover                       # data used to estimate stopover
│           ├──raw                        # raw data
│           ├──processed                  # processed data
│           ├──dfs                        # intermediate dfs for GAMs and peaks
│           ├──plots                      # plots of GAM curves
│           ├──averaged                   # final output for each stationXseason across all years of interest
```
