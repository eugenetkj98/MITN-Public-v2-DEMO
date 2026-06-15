# Set working directory
setwd("./")

# Set timeout to allow enough time to install INLA
options(timeout=600)

# # Install required packages in case not in DockerImage by default
# install.packages("tidyverse")
# install.packages("sf")
# install.packages("terra")
# install.packages("raster")
# install.packages("lattice")
# install.packages("gridExtra")
# install.packages("tomledit")
# install.packages("remotes")
# library(remotes)
# remotes::install_version("INLA", version = "24.12.11",
# repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)


# Load all packages
library(renv)
library(INLA)
library(raster)
library(tidyverse)
library(sf)
library(lattice)     
library(gridExtra)
library(tomledit)

# Load custom transformation functions
source("scripts_test/INLA/transforms.R")

# Load TOML Config file
model_config = from_toml(read_toml("scripts_test/configs/model_config.toml"))
dir_config = from_toml(read_toml("scripts_test/configs/dir_config.toml"))

# Get filepaths    
inla_input_path <- paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                dir_config$output_rel_dirs$OUTPUTDIR_REL_DATAPREP_DIR,
                "INLA/",
                dir_config$filenames$INLA_REDUCED_DATAPREP_FILENAME), collapse = "")

# Define save filepaths
if (!dir.exists(paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                              dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR,
                              "INLA/"), collapse = ""))){
  
  dir.create(paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                              dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR,
                              "INLA/"), collapse = ""),recursive = TRUE) 
}

npc_gap_save_path <- paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                              dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR,
                              "INLA/",
                              "model1_npc_complete_logmodel_ratio.RData"), collapse = "")

npc_gap_residuals_save_path <- paste(c(dir_config$base$OUTPUT_BASE_DIR, 
                              dir_config$output_rel_dirs$BASEDIR_REL_OUTPUT_DIR, 
                              "INLA/",
                              "model1_npc_complete_logmodel_res.RData"), collapse = "")

# Random fix
sf_use_s2(FALSE)

# Get year bounds
start_year = model_config$YEAR_NAT_START
end_year = model_config$YEAR_NAT_END
n_years = (end_year-start_year+1)

# load INLA regression data
inla_data <- read.csv(inla_input_path)
# inla_data <- inla_data[seq(1,dim(inla_data)[1],2),]
# inla_data <- inla_data[sample(dim(inla_data)[1], 25000, replace = FALSE),]
inla_data$yearidx <- ((inla_data$monthidx-1) %/% 12)+1#*12

# Need to replicate most recent year and append to allow INLA to extrapolate to final year
latest_data <- inla_data[which(inla_data$yearidx == max(inla_data$yearidx)),]
latest_data$yearidx <- n_years
inla_data <- rbind(inla_data, latest_data)

# load Africa shapefile
global_shp <- read_sf(dir_config$input_admin_shapefiles$ADMIN0_SHAPEFILE)

print("I got here :D")

# Filter for required countries
ISO_list <- model_config$ISO_LIST
exclusion_ISOs <- model_config$EXCLUSION_ISOS
filt_ISOs <- setdiff(ISO_list, exclusion_ISOs)

test <- global_shp[global_shp$ISO %in% filt_ISOs,]

africa_geometry <- st_union(test$geometry)

coords <- cbind(inla_data$longitude, inla_data$latitude)
africa_mesh <- inla.mesh.2d(loc = coords,
                            boundary = africa_geometry,
                            max.edge = c(2,5),
                            offset = c(0.5,5),
                            cutoff = 0.6)

africa_spde <- inla.spde2.matern(mesh = africa_mesh)

plot(africa_mesh)

# generate temporal mesh
temporal_mesh_annual <- inla.mesh.1d(seq(1,n_years+1,by=1),interval=c(1, n_years+1),degree=2)

# Make projection matrices
A_proj_annual <- inla.spde.make.A(mesh = africa_spde, loc = coords,
                                  group = inla_data$yearidx,
                                  group.mesh = temporal_mesh_annual)
S_index_annual <- inla.spde.make.index(name = "field",
                                       n.spde = africa_mesh$n,
                                       n.group = temporal_mesh_annual$m)

# Construct INLA stack for spatial
# Calculate NPC metric
epsilon <- 0.001
inla_data$npc_subnat <- inla_data$npc - inla_data$npc_gap
npc_gap_ratio <- (inla_data$npc + epsilon)/(inla_data$npc_subnat + epsilon)
res_npc_gap <- log(npc_gap_ratio)

# Setup response data
response_data <- list(res_npc_gap = res_npc_gap)

cov_data <- list(yearidx = inla_data$yearidx,
                 monthidx = inla_data$monthidx,
                 static_1 = inla_data$static_1
                   # static_2 = inla_data$static_2,
                   # static_3 = inla_data$static_3,
                   # annual_1 = inla_data$annual_1,
                   # annual_2 = inla_data$annual_2,
                   # annual_3 = inla_data$annual_3,
                   # annual_4 = inla_data$annual_4,
                   # annual_5 = inla_data$annual_5,
                   # annual_6 = inla_data$annual_6,
                   # annual_7 = inla_data$annual_7,
                   # annual_8 = inla_data$annual_8,
                   # annual_9 = inla_data$annual_9,
                   # annual_10 = inla_data$annual_10,
                   # annual_11 = inla_data$annual_11,
                   # annual_12 = inla_data$annual_12,
                   # annual_13 = inla_data$annual_13,
                   # annual_14 = inla_data$annual_14,
                   # annual_15 = inla_data$annual_15
)

effects_data_annual <- list(c(S_index_annual, list(Intercept = 1)),cov_data)

africa_stack_annual <- inla.stack(data = response_data,
                                  A = list(A_proj_annual,1),
                                  effects = effects_data_annual,
                                  tag = "npc.data")

#############################
# Fit NPC GAP model
#############################
print("Fitting NPC gap spatio-temporal model...")
m1 <- inla(res_npc_gap ~ -1 + 
             static_1 +
             # static_2 +
             # static_3 +
             # annual_1 +
             # annual_2 +
             # annual_3 +
             # annual_4 +
             # annual_5 +
             # annual_6 +
             # annual_7 +
             # annual_8 +
             # annual_9 +
             # annual_10 +
             # annual_11 +
             # annual_12 +
             # annual_13 +
             # annual_14 +
             # annual_15# +
             # annual_16 +
             # annual_17 +
             # annual_18 +
             f(field, model = spde, group = field.group,
               control.group = list(model = 'ar1'))
               ,
           data = inla.stack.data(africa_stack_annual, spde = africa_spde),
           family = "gaussian",
           control.predictor = list(A = inla.stack.A(africa_stack_annual), compute = TRUE),
           control.compute = list(cpo = TRUE, dic = TRUE, config = TRUE), 
           control.inla = list(strategy = "adaptive", int.strategy = "eb"),
           verbose = TRUE)

print("Saving NPC gap model outputs...")

save(africa_mesh, africa_spde, temporal_mesh_annual, m1, epsilon, file = npc_gap_save_path)

print("Saved NPC gap model")

summary(m1)

#############################
# Fit NPC GAP Residuals Random Field
#############################
print("Fitting NPC gap spatio-temporal model residuals...")
pred_ratio <- exp(
                  m1$summary.fixed['static_1', 'mean'] * cov_data$static_1# +
                  # m1$summary.fixed['static_2', 'mean'] * cov_data$static_2 +
                  # m1$summary.fixed['static_3', 'mean'] * cov_data$static_3 +
                  # m1$summary.fixed['annual_1', 'mean'] * cov_data$annual_1 +
                  # m1$summary.fixed['annual_2', 'mean'] * cov_data$annual_2 +
                  # m1$summary.fixed['annual_3', 'mean'] * cov_data$annual_3 +
                  # m1$summary.fixed['annual_4', 'mean'] * cov_data$annual_4 +
                  # m1$summary.fixed['annual_5', 'mean'] * cov_data$annual_5 +
                  # m1$summary.fixed['annual_6', 'mean'] * cov_data$annual_6 +
                  # m1$summary.fixed['annual_7', 'mean'] * cov_data$annual_7 +
                  # m1$summary.fixed['annual_8', 'mean'] * cov_data$annual_8 +
                  # m1$summary.fixed['annual_9', 'mean'] * cov_data$annual_9 +
                  # m1$summary.fixed['annual_10', 'mean'] * cov_data$annual_10 +
                  # m1$summary.fixed['annual_11', 'mean'] * cov_data$annual_11 +
                  # m1$summary.fixed['annual_12', 'mean'] * cov_data$annual_12 +
                  # m1$summary.fixed['annual_13', 'mean'] * cov_data$annual_13 +
                  # m1$summary.fixed['annual_14', 'mean'] * cov_data$annual_14 +
                  # m1$summary.fixed['annual_15', 'mean'] * cov_data$annual_15
                  )

response_data$npc_residuals <-  inla_data$npc - pred_ratio*inla_data$npc_subnat

effects_data_annual <- list(c(S_index_annual, list(Intercept = 1)),cov_data)

africa_stack_annual <- inla.stack(data = response_data,
                                  A = list(A_proj_annual,1),
                                  effects = effects_data_annual,
                                  tag = "npc.data")

m1_res <- inla(npc_residuals ~ -1 + 
           f(field, model = spde, group = field.group,
             control.group = list(model = 'ar1')
              ),
              data = inla.stack.data(africa_stack_annual, spde = africa_spde),
              family = "gaussian",
              control.predictor = list(A = inla.stack.A(africa_stack_annual), compute = TRUE),
              control.compute = list(cpo = TRUE, dic = TRUE, config = TRUE), 
              control.inla = list(strategy = "adaptive", int.strategy = "eb"),
              verbose = TRUE)

print("Saving NPC residuals model outputs...")

save(africa_mesh, africa_spde, temporal_mesh_annual, m1_res, epsilon, file = npc_gap_residuals_save_path)

print("Saved NPC gap model")

summary(m1)


print("HURRAH! I FINISHED THE R SCRIPT THANK GOD")


