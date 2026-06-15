"""
Author: Eugene Tan
Date Created: 4/11/2025
Last Updated: 4/11/2025
Make raster plots of uncertainty
"""
# %% Prep environment and subdirectories
include(pwd()*"/scripts/plotting_init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts/read_toml.jl")

# %%
using Rasters
using GeoIO
using GeoStats
using CairoMakie
using CSV
using DateConversions
using DataFrames
using ProgressBars

# %% Plotting theme
set_theme!(theme_minimal())

# %% File paths
output_dir = OUTPUT_PLOTS_DIR*"PaperFigures/"
raster_dir = OUTPUT_RASTERS_DIR

# %%
year = 2024
month = 1
month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end

# %%
use_agg_mean_raster = replace_missing(Raster(raster_dir*"final_use/agg/monthly/use_$(year)_$(month_str)_mean.tif"), missingval = NaN)
use_agg_ci_raster = replace_missing(Raster(raster_dir*"final_use/agg/monthly/use_$(year)_$(month_str)_ci_range.tif"), missingval = NaN)

use_pixel_mean_raster = replace_missing(Raster(raster_dir*"final_use/mean/monthly/use_$(year)_$(month_str)_mean.tif"), missingval = NaN)
use_pixel_upper_raster = replace_missing(Raster(raster_dir*"final_use/upper95/monthly/use_$(year)_$(month_str)_upper.tif"), missingval = NaN)
use_pixel_lower_raster = replace_missing(Raster(raster_dir*"final_use/lower95/monthly/use_$(year)_$(month_str)_upper.tif"), missingval = NaN)
use_pixel_ci_raster = use_pixel_upper_raster .- use_pixel_lower_raster

# %% Get latitude and longitude values for plotting
# Get domain values
X_vals = Vector(lookup(use_agg_mean_raster,X))
Y_vals = Vector(lookup(use_agg_mean_raster,Y))
# Construct grid for plotting
raster_geom = RegularGrid((length(X_vals), length(Y_vals)), (X_vals[1], Y_vals[1]), (X_vals[2]-X_vals[1],Y_vals[1]-Y_vals[2]))

# %% Construct plot
fig = Figure(size = (800,700))


Label(fig[1,1], "Subnational Aggregate", fontsize = 20, tellwidth = false)
Label(fig[1,2], "Pixel Aggregate", fontsize = 20, tellwidth = false)

ax11 = Axis(fig[2,1])
viz!(ax11, raster_geom, color = Matrix(reverse(use_agg_mean_raster, dims = 2))[:],
        alpha = ((1 .- Matrix(reverse(use_agg_ci_raster, dims = 2)))[:]), colorrange = (0,1), colormap = :devon)

ax12 = Axis(fig[2,2])
viz!(ax12, raster_geom, color = Matrix(reverse(use_pixel_mean_raster, dims = 2))[:],
        alpha = ((1 .- Matrix(reverse(use_pixel_ci_raster, dims = 2)))[:]), colorrange = (0,1), colormap = :devon)

Colorbar(fig[2,3], colorrange = (0,1), colormap = :devon, label = "Mean Use", labelsize = 20, ticklabelsize = 20, tellheight = false)

ax21 = Axis(fig[3,1])
viz!(ax21, raster_geom, color = Matrix(reverse(use_agg_ci_raster, dims = 2))[:], 
            colorrange = (0,1), colormap = :buda)

ax22 = Axis(fig[3,2])
viz!(ax22, raster_geom, color = Matrix(reverse(use_pixel_ci_raster, dims = 2))[:], 
            colorrange = (0,1), colormap = :buda)

Colorbar(fig[3,3], colorrange = (0,1), colormap = :buda, label = "95% CI Width", labelsize = 20, ticklabelsize = 20, tellheight = false)
fig

hidedecorations!.([ax11,ax12,ax21,ax22])
hidespines!.([ax11,ax12,ax21,ax22])

fig   

save(output_dir*"SI_Uncertainty_Maps.png", fig)
