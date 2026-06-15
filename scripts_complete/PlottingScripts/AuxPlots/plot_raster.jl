"""
Author: Eugene Tan
Date Created: 14/10/2025
Last Updated: 14/10/2025
Script to quickly generate a plot to check raster (mostly for Amelia re: uncertainty in maps.)
"""
# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from config file
include(pwd()*"/scripts/read_toml.jl")

# %% Import Public Packages
# using DataFrames
# using JLD2
# using CSV
using ProgressBars
using GeoIO
using Rasters

# %% Maths packages
using LinearAlgebra
using StatsBase

# %% Plot packages
using LaTeXStrings
using CairoMakie

# %% Plotting Theme and general settings
set_theme!(theme_ggplot2())

# Color settings
colors = [  colorant"#0082C7", # NPC
            colorant"#E72A3D", # Access
            colorant"#538255", # Use
            colorant"#45332C", # Guidelines
            ];

# General settings
fillalpha = 0.2
la = 0.5
lw = 2
label_fontsize = 25

# Plot color and limit settings
netage_clims = (0,2)
clims = (0,1)
cbar_size = 20
netage_cmap = :roma
npc_cmap = :navia
access_cmap = :lajolla
use_cmap = :devon
util_cmap = :lipari

#######################################################
# %% Load raster file to plot
#######################################################
# raster_filename_1 = "ACCESS_pmodel_2020_sample_11.tif"
# raster_filename_2 = "ACCESS_pmodel_2020_sample_19.tif"
# raster_1 = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"inla_pmodel_access/"*raster_filename_1), missingval = NaN)
# raster_2 = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"inla_pmodel_access/"*raster_filename_2), missingval = NaN)

raster_filename_1 = "access_2023_03_sample_23.tif"
raster_filename_2 = "access_2023_mean.tif"
raster_1 = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"final_access/snf_access/"*raster_filename_1), missingval = NaN)
raster_2 = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"final_access/mean/annual/"*raster_filename_2), missingval = NaN)

#######################################################
# %% Plot Raster side-by-side
#######################################################
fig = Figure(size = (900,400))
subfig1 = fig[1,1] = GridLayout()
subfig2 = fig[1,2] = GridLayout()

# ax1 = Axis(subfig1[1,1], title = "2020, Sample 11", titlesize = 20)
# plot!(ax1, raster_1, colormap = :viridis, colorrange = (-0.3,0.3))
# Colorbar(subfig1[1,2], limits = (-0.3,0.3), label = "Access Deviation")

# ax2 = Axis(subfig2[1,1], title = "2020, Sample 19", titlesize = 20)
# plot!(ax2, raster_2, colormap = :viridis, colorrange = (-0.3,0.3))
# Colorbar(subfig2[1,2], limits = (-0.3,0.3), label = "Access Deviation")

# fig


ax1 = Axis(subfig1[1,1], title = "2023, Subnational Aggregate", titlesize = 23, backgroundcolor = (:blue, 0))
plot!(ax1, raster_1, colormap = :lajolla, colorrange = (0,1))
Colorbar(subfig1[1,2], limits = (0,1), label = "Access", colormap = :lajolla, 
        labelsize = 20, ticklabelsize = 20)

ax2 = Axis(subfig2[1,1], title = "2023, Spatial Disaggregate", titlesize = 23, backgroundcolor = (:blue, 0))
plot!(ax2, raster_2, colormap = :lajolla, colorrange = (0,1))
Colorbar(subfig2[1,2], limits = (0,1), label = "Access", colormap = :lajolla, 
        labelsize = 20, ticklabelsize = 20)

hidexdecorations!.([ax1, ax2])
hideydecorations!.([ax1, ax2])

fig


# %% Save figure
save(OUTPUT_PLOTS_DIR*"Special_Request/BV_request_MAP_Uncertainty.png", fig)
save(OUTPUT_PLOTS_DIR*"Special_Request/Access_Disaggregate_Example_ASTMH.pdf", fig)
fig

# %%

# raster_filenames = [OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2000_04_sample_6.tif",
#                         OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2000_04_sample_9.tif",
#                         OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2000_04_sample_36.tif",
#                         OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2000_04_sample_72.tif",
#                         OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2000_04_sample_75.tif"]
raster_filenames = [OUTPUT_RASTERS_DIR.*"final_use/posterior_samples/use_2000_04_sample_59.tif",
                        OUTPUT_RASTERS_DIR.*"final_use/posterior_samples/use_2000_04_sample_95.tif",
                        OUTPUT_RASTERS_DIR.*"final_use/posterior_samples/use_2000_04_sample_100.tif"]

raster_filenames = [OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2001_04_sample_8.tif",
                        OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2001_04_sample_23.tif",
                        OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2001_04_sample_26.tif",
                        OUTPUT_RASTERS_DIR.*"final_access/posterior_samples/access_2001_04_sample_29.tif"]
raster_filenames = [OUTPUT_RASTERS_DIR.*"final_use/posterior_samples/use_2001_04_sample_49.tif",
                        OUTPUT_RASTERS_DIR.*"final_use/posterior_samples/use_2001_04_sample_85.tif",
                        OUTPUT_RASTERS_DIR.*"final_use/posterior_samples/use_2001_04_sample_88.tif"]
raster_inputs = replace_missing.(Raster.(raster_filenames), missingval = NaN)
mean_raster = mean(raster_inputs)
plot(mean_raster, colorrange = (0,1), colormap = use_cmap)
