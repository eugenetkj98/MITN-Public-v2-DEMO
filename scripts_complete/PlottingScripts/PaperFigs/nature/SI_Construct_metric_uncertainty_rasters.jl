"""
Author: Eugene Tan
Date Created: 5/11/2025
Last Updated: 5/11/2025
Script to take aggregate subnational values and uncertainties (timeseries) and construct rasters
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

# %% File paths
output_dir = OUTPUT_RASTERS_DIR
raster_dir = OUTPUT_RASTERS_DIR

# %%
year = 2024
month = 1
month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end

######################################################
# %% Construct Subnational Quantile Range Rasters
######################################################
monthidx = monthyear_to_monthidx(month, year, YEAR_START = YEAR_NAT_START)

# Region boundaries
admin0_shapes_geoIO = GeoIO.load(ADMIN0_SHAPEFILE)
admin1_shapes_geoIO = GeoIO.load(ADMIN1_SHAPEFILE)

# Load base raster to apply mask on
raster_base = replace_missing(Raster(OUTPUT_RASTERS_DIR*"inla_logmodel_npc/NPC_RATIO_logmodel_$(2000)_sample_1.tif"), missingval = NaN)

# Load Raster Sums outputs CSV file
model_output = CSV.read(OUTPUT_DIR*"coverage_timeseries/master_extraction.csv", DataFrame)
filt_outputs = model_output[(model_output.month .== month) .&& (model_output.year .== year) .&& (model_output.category .== "Admin1"),:]

# %% Construct raster for each region in output data

# Storage Variable
subnat_mean_pieces = AbstractRaster[]
subnat_ci_pieces = AbstractRaster[]

for i in ProgressBar(1:size(filt_outputs)[1])
    # Get metadata and geometry
    area_id = filt_outputs[i,:area_id]
    admin1_geometry = admin1_shapes_geoIO[admin1_shapes_geoIO.area_id .== area_id,:].geometry

    # Get output values
    mean_val = filt_outputs[i,"raster_use_mean"]
    lower_val = filt_outputs[i,"raster_use_95lower"]
    upper_val = filt_outputs[i,"raster_use_95upper"]
    ci_range = upper_val - lower_val

    # Construct raster piece for admin1 region
    subnat_mean_piece = Rasters.trim(mask(raster_base, with = admin1_geometry); pad=0)
    subnat_mean_piece[.!isnan.(subnat_mean_piece)] .= mean_val
    subnat_ci_piece = Rasters.trim(mask(raster_base, with = admin1_geometry); pad=0)
    subnat_ci_piece[.!isnan.(subnat_ci_piece)] .= ci_range

    # Save to storage
    push!(subnat_mean_pieces, subnat_mean_piece)
    push!(subnat_ci_pieces, subnat_ci_piece)
end

# Mosaic pieces together
use_mean_raster = mosaic(first, subnat_mean_pieces..., atol = 0.01)
use_ci_raster = mosaic(first, subnat_ci_pieces..., atol = 0.01)
mkpath(output_dir*"final_use/agg/monthly/")
write(output_dir*"final_use/agg/monthly/use_$(year)_$(month_str)_mean.tif", use_mean_raster, force = true, source = :gdal,driver = "GTiff")
write(output_dir*"final_use/agg/monthly/use_$(year)_$(month_str)_ci_range.tif", use_ci_raster, force = true, source = :gdal,driver = "GTiff")