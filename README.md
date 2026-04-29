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

## Recommended workflow 
Given the large amounts of spatial data needed to produce stopover estimates (approx ~250GB per radar station), we have set up our workflow to store and run all intermediate files on an external hard drive. Thus, our file organization starts from a base 'data' folder stored on said external drive (see diagram below). The nexrad scripts are numbered and written to be run sequentially (including writing necessary filepaths/folders). Note that data split into years and seasons at several points in the script and final output is written as spring and fall rasters that represent the average across all years interest at a the specied radar station. 

*Bailey - For running sample data to test the processing script, we've included 50 raw radar scans in the repos data/nexrad_sample folder (it includes several subfolders to remain consistent with our workflow). If running multiple times, you will just need to take the raw files from the 'graveyard' and put the back in the 'spring' folder. 

All scripts have been tested on Apple M2 Ultra (64 GB, Tahoe 26.4.1) R Version 2025.05.1+513 (2025.05.1+513). 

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
