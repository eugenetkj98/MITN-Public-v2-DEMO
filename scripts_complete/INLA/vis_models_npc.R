# Set working directory
setwd("/mnt/efs/userdata/etan/map-itn")

# Set timeout to allow enough time to install INLA
options(timeout=3600)

# Install required packages in case not in DockerImage by default
install.packages("tidyverse")
install.packages("raster")
install.packages("sf")
install.packages("lattice")
install.packages("grideExtra")
install.packages("tomledit")
install.packages("remotes")
library(remotes)
remotes::install_version("INLA", version = "24.12.11",
repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)

# Load all packages
library(INLA)
library(raster)
library(tidyverse)
library(sf)
library(terra)
library(matrixStats)
library(tomledit)

# Load custom transformation functions
source("scripts/INLA/transforms.R")

# Load TOML Config file
model_config = from_toml(read_toml("scripts/awsbatch/configs/model_config.toml"))
dir_config = from_toml(read_toml("scripts/awsbatch/configs/dir_config.toml"))

# Get INLA output file paths
npc_gap_file_path <- paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                              dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR,
                              "INLA/",
                              "model1_npc_complete_logmodel_ratio.RData"), collapse = "")

npc_gap_residuals_file_path <- paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                              dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                              "INLA/",
                              "model1_npc_complete_logmodel_res.RData"), collapse = "")

ref_image_filepath <- paste(c(dir_config$base$BASE_DIR, 
                              dir_config$input_rel_dirs$BASEDIR_REL_RAW_DATASET_DIR,
                              "INLA/",
                              "MAP_Regions_Unclipped_5k.tif"), collapse = "")
# Import Models
load(npc_gap_file_path)
load(npc_gap_residuals_file_path)

# Check summary
summary(m1)
summary(m1_res)

# Load provided arguments in script
args <- commandArgs(trailingOnly = TRUE)
year <- strtoi(args[1])

##############################
# Select desired year and month to do predictions on
##############################

# Define number of posterior samples
n_samples <- 1 # Number of samples to calculate sample mean raster
n_samples_saved <- 100 # Number of sample means to draw

# Get raster image for coordinates to predict on (i.e. only restrict predictions to Africa)
reference_image <- raster(ref_image_filepath)

# Filter and only extract coordinates from African region
in_country <- which( (!is.na(getValues(reference_image))) & (getValues(reference_image) == 1) )
reference_coordinates <- coordinates(reference_image)[in_country,]

# Get Africa Geometry
sf_use_s2(FALSE)
global_shp <- read_sf(dir_config$input_admin_shapefiles$ADMIN0_SHAPEFILE)

# Filter for required countries
ISO_list <- model_config$ISO_LIST
exclusion_ISOs <- model_config$EXCLUSION_ISOS
filt_ISOs <- setdiff(ISO_list, exclusion_ISOs)

test <- global_shp[global_shp$ISO %in% filt_ISOs,]

africa_geometry <- st_union(test$geometry)

# Convert prediction coordinates to points
pred.points <- SpatialPoints(reference_coordinates, proj4string = crs(africa_geometry))

# Type 1 Covariates: Static/Non Time Varying

## Accessibility needs to be aggregated to 5km by 5km grid
access_raster <- raster(
                        paste(c(dir_config$input_static_cov_raw_dirs$ACCESSIBILITY_RASTER_DIR, 
                              dir_config$input_static_cov_raw_dirs$ACCESSIBILITY_COV_FILENAME), collapse = "")
                        )
access_agg_raster <- aggregate(access_raster, 5, fun = sum)
cov_ACCESS <- raster::extract(access_agg_raster, pred.points, df = TRUE)
cov_ACCESS[,2] <- log(cov_ACCESS[,2] + 1e-5)

cov_PET <- raster::extract(raster(
                                  paste(c(dir_config$input_static_cov_raw_dirs$COV_PET_DIR, 
                                          dir_config$input_static_cov_raw_dirs$COV_PET_FILENAME), collapse = "")
                                  ), pred.points, df = TRUE)
cov_ARID <- raster::extract(raster(
                                  paste(c(dir_config$input_static_cov_raw_dirs$COV_ARID_DIR, 
                                          dir_config$input_static_cov_raw_dirs$COV_ARID_FILENAME), collapse = "")
                                  ), pred.points, df = TRUE)
cov_ARID[,2] <- sqrt(cov_ARID[,2])

cov_NTL <- raster::extract(raster(
                                  paste(c(dir_config$input_static_cov_raw_dirs$COV_NTL_DIR, 
                                          dir_config$input_static_cov_raw_dirs$COV_NTL_FILENAME), collapse = "")
                                  ), pred.points, df = TRUE)
cov_ELEV <- raster::extract(raster(
                                  paste(c(dir_config$input_static_cov_raw_dirs$COV_ELEV_DIR, 
                                          dir_config$input_static_cov_raw_dirs$COV_ELEV_FILENAME), collapse = "")
                                  ), pred.points, df = TRUE)
cov_SLP <- raster::extract(raster(
                                  paste(c(dir_config$input_static_cov_raw_dirs$COV_SLP_DIR, 
                                          dir_config$input_static_cov_raw_dirs$COV_SLP_FILENAME), collapse = "")
                                  ), pred.points, df = TRUE)

start_year <- model_config$YEAR_NAT_START
# end_year <- 2023

# for (year in start_year:end_year) {


  # print(str_glue("Analysing for y-{year} out of y-{end_year}"))
  
  # Adjust year string as needed
  adj_year <- max(min(year, 2021),2002)
  
  # Get string interpolate for year
  year_str <- str_glue("{adj_year}")
  
  ##############################
  # Extract required covariates (Annual)
  ##############################
  print("Extracting annual covariates...")
  # Type 2 Covariates: Annual varying

  cov_LAND01_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND01_DIR,
                                  str_glue('IGBP_Landcover_Class-01_Evergreen_Needleleaf_Forest.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND02_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND02_DIR,
                                  str_glue('IGBP_Landcover_Class-02_Evergreen_Broadleaf_Forest.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND03_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND03_DIR,
                                  str_glue('IGBP_Landcover_Class-03_Deciduous_Needleleaf_Forest.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND04_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND04_DIR,
                                  str_glue('IGBP_Landcover_Class-04_Deciduous_Broadleaf_Forest.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND05_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND05_DIR,
                                  str_glue('IGBP_Landcover_Class-05_Mixed_Forest.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND06_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND06_DIR,
                                  str_glue('IGBP_Landcover_Class-06_Closed_Shrublands.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND07_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND07_DIR,
                                  str_glue('IGBP_Landcover_Class-07_Open_Shrublands.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND08_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND08_DIR,
                                  str_glue('IGBP_Landcover_Class-08_Woody_Savannas.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND09_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND09_DIR,
                                  str_glue('IGBP_Landcover_Class-09_Savannas.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND10_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND10_DIR,
                                  str_glue('IGBP_Landcover_Class-10_Grasslands.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND11_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND11_DIR,
                                  str_glue('IGBP_Landcover_Class-11_Permanent_Wetlands.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND12_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND12_DIR,
                                  str_glue('IGBP_Landcover_Class-12_Croplands.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND13_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND13_DIR,
                                  str_glue('IGBP_Landcover_Class-13_Urban_And_Built_Up.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND14_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND14_DIR,
                                  str_glue('IGBP_Landcover_Class-14_Cropland_Natural_Vegetation_Mosaic.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND15_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND15_DIR,
                                  str_glue('IGBP_Landcover_Class-15_Snow_And_Ice.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND16_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND16_DIR,
                                  str_glue('IGBP_Landcover_Class-16_Barren_Or_Sparsely_Populated.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")
  cov_LAND17_filepath <- paste(c(dir_config$input_annual_cov_raw_dirs$COV_LAND17_DIR,
                                  str_glue('IGBP_Landcover_Class-17_Water.{year_str}.Annual.Data.5km.fraction.tif')
                                ), collapse = "")

  # cov_LAND00 <- raster::extract(raster(str_glue('/mnt/s3/mastergrids/MODIS_Global/MCD12Q1_v061_Annual_Landcover/IGBP_Landcover_Class00/5km/Annual/IGBP_Landcover_Class-00_Unclassified.{year_str}.Annual.Data.5km.fraction.tif')), pred.points, df = TRUE)
  cov_LAND01 <- raster::extract(raster(cov_LAND01_filepath), pred.points, df = TRUE)
  cov_LAND02 <- raster::extract(raster(cov_LAND02_filepath), pred.points, df = TRUE)
  # cov_LAND03 <- raster::extract(raster(cov_LAND03_filepath), pred.points, df = TRUE)
  cov_LAND04 <- raster::extract(raster(cov_LAND04_filepath), pred.points, df = TRUE)
  cov_LAND05 <- raster::extract(raster(cov_LAND05_filepath), pred.points, df = TRUE)
  cov_LAND06 <- raster::extract(raster(cov_LAND06_filepath), pred.points, df = TRUE)
  cov_LAND07 <- raster::extract(raster(cov_LAND07_filepath), pred.points, df = TRUE)
  cov_LAND08 <- raster::extract(raster(cov_LAND08_filepath), pred.points, df = TRUE)
  cov_LAND09 <- raster::extract(raster(cov_LAND09_filepath), pred.points, df = TRUE)
  cov_LAND10 <- raster::extract(raster(cov_LAND10_filepath), pred.points, df = TRUE)
  cov_LAND11 <- raster::extract(raster(cov_LAND11_filepath), pred.points, df = TRUE)
  cov_LAND12 <- raster::extract(raster(cov_LAND12_filepath), pred.points, df = TRUE)
  cov_LAND13 <- raster::extract(raster(cov_LAND13_filepath), pred.points, df = TRUE)
  cov_LAND14 <- raster::extract(raster(cov_LAND14_filepath), pred.points, df = TRUE)
  # cov_LAND15 <- raster::extract(raster(cov_LAND15_filepath), pred.points, df = TRUE)
  cov_LAND16 <- raster::extract(raster(cov_LAND16_filepath), pred.points, df = TRUE)
  cov_LAND17 <- raster::extract(raster(cov_LAND17_filepath), pred.points, df = TRUE)
  
  ##############################
  # Preprocess Covariate Values
  ##############################
  # Normalise all covariates and write as new variables

  cov_norm_constants <- read.csv(
                                  paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                                          dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                                          dir_config$output_rel_dirs$OUTPUTDIR_REL_DATAPREP_DIR,
                                          "INLA/",
                                          "covariate_normalisation_constants.csv"), collapse = "")
                                )
  norm_cov_var_names <- c()
  
  for (i in 1:(length(cov_norm_constants$cov)-6)){
    cov_name <- cov_norm_constants$cov[i]
    norm_var_string <- paste("norm_", cov_name, sep = "")
    mu <- cov_norm_constants$mean[i]
    sigma <- cov_norm_constants$std[i]
    # assign(norm_var_string, (get(cov_name)[,2]  - mu) / sigma)
    assign(norm_var_string, (get(cov_name)[,2]) / sigma)
    norm_cov_var_names[i] <- norm_var_string
    print(norm_var_string)
  }
  
  # Combine all normalised covariates into a single matrix
  norm_cov_matrix <- as.matrix(do.call("rbind", as.list(lapply(norm_cov_var_names, get))))
  

  # Import projection matrix to covariates and calculated values for reduced proj_matrix
  M_proj_raw <- read.csv(
                          paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                                  dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                                  dir_config$output_rel_dirs$OUTPUTDIR_REL_DATAPREP_DIR,
                                  "INLA/",
                                  "proj_matrix.csv"), collapse = "")
                        )
  M_proj <- as.matrix(M_proj_raw[1:(dim(M_proj_raw)[1]-2),2:(dim(M_proj_raw)[2]-6)])
  
  proj_cov_datavalues <- M_proj %*% norm_cov_matrix
  
  # Write projected data into a list dataset
  proj_cov_names <- M_proj_raw$raw_cov[1:dim(M_proj)[1]]
  
  proj_cov_dataset <- as.data.frame(t(proj_cov_datavalues))
  colnames(proj_cov_dataset) <- proj_cov_names
  
  ###########################################
  # Start Extracting required coefficients
  ###########################################
  
  print("Prediction...")
  
  yearidx = year-start_year+1
  
  # Define current groupid slice
  groupid <- replace(rep(0,dim(reference_coordinates)[1]), c(1:dim(reference_coordinates)[1]), yearidx)
  
  # Get interpolation tensor matrix A
  Aprediction <- inla.spde.make.A(mesh = africa_spde, loc = reference_coordinates,
                                  group = groupid,
                                  group.mesh = temporal_mesh_annual)
  
  # ##########################################
  # ####### Direct formula method to get mean raster
  # ##########################################
  # # Calculate spatial structure
  # sfield_nodes <- m1$summary.random$field['mean']
  # field <- (Aprediction %*% as.data.frame(sfield_nodes)[, 1])
  # 
  # # Calculate Predicted values using regression formula
  # pred_mean <- #m1$summary.fixed['Intercept', 'mean'] +
  #               m1$summary.fixed['static_1', 'mean'] * proj_cov_dataset$static_1 +
  #               m1$summary.fixed['static_2', 'mean'] * proj_cov_dataset$static_2 +
  #               m1$summary.fixed['static_3', 'mean'] * proj_cov_dataset$static_3 +
  #               m1$summary.fixed['annual_1', 'mean'] * proj_cov_dataset$annual_1 +
  #               m1$summary.fixed['annual_2', 'mean'] * proj_cov_dataset$annual_2 +
  #               m1$summary.fixed['annual_3', 'mean'] * proj_cov_dataset$annual_3 +
  #               m1$summary.fixed['annual_4', 'mean'] * proj_cov_dataset$annual_4 +
  #               m1$summary.fixed['annual_5', 'mean'] * proj_cov_dataset$annual_5 +
  #               m1$summary.fixed['annual_6', 'mean'] * proj_cov_dataset$annual_6 +
  #               m1$summary.fixed['annual_7', 'mean'] * proj_cov_dataset$annual_7 +
  #               m1$summary.fixed['annual_8', 'mean'] * proj_cov_dataset$annual_8 +
  #               m1$summary.fixed['annual_9', 'mean'] * proj_cov_dataset$annual_9 +
  #               m1$summary.fixed['annual_10', 'mean'] * proj_cov_dataset$annual_10 +
  #               m1$summary.fixed['annual_11', 'mean'] * proj_cov_dataset$annual_11 +
  #               m1$summary.fixed['annual_12', 'mean'] * proj_cov_dataset$annual_12 +
  #               m1$summary.fixed['annual_13', 'mean'] * proj_cov_dataset$annual_13 +
  #               m1$summary.fixed['annual_14', 'mean'] * proj_cov_dataset$annual_14 +
  #               m1$summary.fixed['annual_15', 'mean'] * proj_cov_dataset$annual_15 +
  #               field
  # 

  ###########################################
  # ####### Joint posterior draws
  ###########################################
  # Formula to evaluate when drawing posteriors
  inla_model_eval_fun_ratios <- function(){
    return(
      #Intercept +
        exp(
          static_1 * proj_cov_dataset$static_1 +
        static_2 * proj_cov_dataset$static_2 +
        static_3 * proj_cov_dataset$static_3 +
        # static_4 * proj_cov_dataset$static_4 +
        annual_1 * proj_cov_dataset$annual_1 +
        annual_2 * proj_cov_dataset$annual_2 +
        annual_3 * proj_cov_dataset$annual_3 +
        annual_4 * proj_cov_dataset$annual_4 +
        annual_5 * proj_cov_dataset$annual_5 +
        annual_6 * proj_cov_dataset$annual_6 +
        annual_7 * proj_cov_dataset$annual_7 +
        annual_8 * proj_cov_dataset$annual_8 +
        annual_9 * proj_cov_dataset$annual_9 +
        annual_10 * proj_cov_dataset$annual_10 +
        annual_11 * proj_cov_dataset$annual_11 +
        annual_12 * proj_cov_dataset$annual_12 +
        annual_13 * proj_cov_dataset$annual_13 +
        annual_14 * proj_cov_dataset$annual_14 +
        annual_15 * proj_cov_dataset$annual_15
        )# +
        # Aprediction %*% field
    )
  }
  
  inla_model_eval_fun_residuals <- function(){
    return(
      Aprediction %*% field
    )
  }
  
  ###########################################
  # Generate draws of sample mean rasters
  ###########################################
  for (j in 1:n_samples_saved){
  
    print(str_glue("Extracting sample mean {j} of {n_samples_saved}..."))
    
    # Generate samples
    ratio_samples <- inla.posterior.sample(n = n_samples, m1, verbose = TRUE)
    residuals_samples <- inla.posterior.sample(n = n_samples, m1_res, verbose = TRUE)
    eval_samples <- inla.posterior.sample.eval(inla_model_eval_fun_ratios, ratio_samples)
    eval_residuals_samples <- inla.posterior.sample.eval(inla_model_eval_fun_residuals, residuals_samples)
    
    # Calculate the posterior raster values and inverse transform as appropriate
    numeric_ratio_samples <- matrix(0, nrow = dim(Aprediction)[1], ncol = n_samples)
    numeric_residual_samples <- matrix(0, nrow = dim(Aprediction)[1], ncol = n_samples)
    for (i in 1:n_samples){
      # print(str_glue("Extracting sample {i} of {n_samples}..."))
      numeric_ratio_samples[,i] <- as.numeric(eval_samples[,i])
      numeric_residual_samples[,i] <- eval_residuals_samples[,i][[1]]@x
    }
    
    
    # Calculate the average and standard deviation raster
    z_ratio_mean <- apply(numeric_ratio_samples, c(1), mean)
    z_residuals_mean <- apply(numeric_residual_samples, c(1), mean)
    
    ###########################################
    # Save output sample mean raster
    ###########################################
    
    print("Saving...")
    # write results as a raster
    x <- as.matrix(reference_coordinates)
    
    ratio_raster <- rasterFromXYZ(cbind(x, z_ratio_mean), crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs")
    residuals_raster <- rasterFromXYZ(cbind(x, z_residuals_mean), crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs")
    
    # Save Raster
    if (!dir.exists(paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                                      dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                                      dir_config$output_rel_dirs$OUTPUTDIR_REL_RASTERS_DIR,
                                      "inla_logmodel_npc/"), collapse = ""))){
      
      dir.create(paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                                      dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                                      dir_config$output_rel_dirs$OUTPUTDIR_REL_RASTERS_DIR,
                                      "inla_logmodel_npc/"), collapse = ""),recursive = TRUE) 
    }
    
    save_filename_ratio_mean = paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                                      dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                                      dir_config$output_rel_dirs$OUTPUTDIR_REL_RASTERS_DIR,
                                      str_glue("inla_logmodel_npc/NPC_RATIO_logmodel_{year}_sample_{j}.tif")), collapse = "")
    save_filename_residuals_mean = paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                                      dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                                      dir_config$output_rel_dirs$OUTPUTDIR_REL_RASTERS_DIR,
                                      str_glue("inla_logmodel_npc/NPC_RESIDUAL_logmodel_{year}_sample_{j}.tif")), collapse = "")
    writeRaster(ratio_raster, save_filename_ratio_mean, NAflag = -9999, overwrite = TRUE)
    writeRaster(residuals_raster, save_filename_residuals_mean, NAflag = -9999, overwrite = TRUE)
  }
  
  # # Save sample draws for calculating quantiles later
  # for (i in 1:n_samples_saved){
  #   pr.mdg.out_sample <- rasterFromXYZ(cbind(x, z_samples[,i]), crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs")
  #   save_filename_sample = str_glue("/mnt/efs/userdata/etan/mitn_outputs/outputs/INLA/rasters/inla_logmodel_npc/NPC_logmodel_{year}_sample_{i}.tif")
  #   writeRaster(pr.mdg.out_sample, save_filename_sample, NAflag = -9999, overwrite = TRUE)
  # }


# }

print("HURRAH! I FINISHED THE R SCRIPT THANK GOD")
