"""
Author: Eugene Tan
Date Created: 21/11/2025
Last Updated: 21/11/2025
Calculate annual average rasters for effective (penalised) ITN use
"""
# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts/read_toml.jl")

# %% Import relevant packages
using ProgressBars
using DataFrames
using CSV
using Rasters
using GeoIO
using StatsBase
using ArchGDAL

# %% File paths
raster_dir = OUTPUT_RASTERS_DIR
output_dir = OUTPUT_RASTERS_DIR

# %% Year Bounds
YEAR_START = YEAR_NAT_START
YEAR_END = YEAR_NAT_END

# %%
year = parse(Int, ARGS[1])

##################################
# %% Scenario 1: Average Rasters (full IR and age demography)
##################################
# Define all required filenames for each metric
eff_use_raster_monthly_dir = raster_dir*"efficacy/effective_use/scenario1_full/mean/monthly/"
eff_use_all_filenames = readdir(eff_use_raster_monthly_dir)
eff_use_monthly_filenames = eff_use_all_filenames[occursin.("$(year)", eff_use_all_filenames)]

# Check to make sure nonempty filename lists
if (length(eff_use_monthly_filenames) < 1)
    println("No complete sample raster sets found for $(year)...skipping. :3")
else
    # Import each set of sample rasters
    eff_use_monthly_rasters = replace_missing.(Raster.(eff_use_raster_monthly_dir.*eff_use_monthly_filenames), missingval = NaN)

    # Calculate mean raster for each metric
    eff_use_mean_raster = replace_missing(mean(eff_use_monthly_rasters), missingval = NaN)

    # Calculate penalty raster
    use_mean_raster = replace_missing.(Raster.(output_dir*"final_use/mean/annual/use_$(year)_mean.tif"), missingval = NaN)
    penalty_raster = eff_use_mean_raster./use_mean_raster
    penalty_raster[findall(use_mean_raster .== 0)] .= 1

    # Output directories
    mkpath(output_dir*"efficacy/effective_use/scenario1_full/mean/annual/")
    mkpath(output_dir*"efficacy/use_penalty/scenario1_full/annual/")

    # Write rasters
    write(output_dir*"efficacy/effective_use/scenario1_full/mean/annual/eff_use_$(year)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
    write(output_dir*"efficacy/use_penalty/scenario1_full/annual/use_penalty_$(year)_mean.tif", penalty_raster, force = true, source = :gdal,driver = "GTiff")

    # Progress message
    println("Constructed mean rasters for Scenario 1 $(year). Woohoo!")
end

# ##################################
# # %% Scenario 2: Average Rasters (no IR, full age demography)
# ##################################
# # Define all required filenames for each metric
# eff_use_raster_monthly_dir = raster_dir*"efficacy/effective_use/scenario2_noIR/mean/monthly/"
# eff_use_all_filenames = readdir(eff_use_raster_monthly_dir)
# eff_use_monthly_filenames = eff_use_all_filenames[occursin.("$(year)", eff_use_all_filenames)]

# # Check to make sure nonempty filename lists
# if (length(eff_use_monthly_filenames) < 1)
#     println("No complete sample raster sets found for $(year)...skipping. :3")
# else
#     # Import each set of sample rasters
#     eff_use_monthly_rasters = replace_missing.(Raster.(eff_use_raster_monthly_dir.*eff_use_monthly_filenames), missingval = NaN)

#     # Calculate mean raster for each metric
#     eff_use_mean_raster = replace_missing(mean(eff_use_monthly_rasters), missingval = NaN)

#     # Calculate penalty raster
#     use_mean_raster = replace_missing.(Raster.(output_dir*"final_use/mean/annual/use_$(year)_mean.tif"), missingval = NaN)
#     penalty_raster = eff_use_mean_raster./use_mean_raster
#     penalty_raster[findall(use_mean_raster .== 0)] .= 1

#     # Output directories
#     mkpath(output_dir*"efficacy/effective_use/scenario2_noIR/mean/annual/")
#     mkpath(output_dir*"efficacy/use_penalty/scenario2_noIR/annual/")

#     # Write rasters
#     write(output_dir*"efficacy/effective_use/scenario2_noIR/mean/annual/eff_use_$(year)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
#     write(output_dir*"efficacy/use_penalty/scenario2_noIR/annual/use_penalty_$(year)_mean.tif", penalty_raster, force = true, source = :gdal,driver = "GTiff")

#     # Progress message
#     println("Constructed mean rasters for Scenario 2 $(year). Woohoo!")
# end

# ##################################
# # %% Scenario 3: Average Rasters (full IR, max net age demography)
# ##################################
# for MAX_AGE_MONTHS in [24,18,12,6]
#     # Define all required filenames for each metric
#     eff_use_raster_monthly_dir = raster_dir*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/mean/monthly/"
#     eff_use_all_filenames = readdir(eff_use_raster_monthly_dir)
#     eff_use_monthly_filenames = eff_use_all_filenames[occursin.("$(year)", eff_use_all_filenames)]

#     # Check to make sure nonempty filename lists
#     if (length(eff_use_monthly_filenames) < 1)
#         println("No complete sample raster sets found for $(year)...skipping. :3")
#     else
#         # Import each set of sample rasters
#         eff_use_monthly_rasters = replace_missing.(Raster.(eff_use_raster_monthly_dir.*eff_use_monthly_filenames), missingval = NaN)

#         # Calculate mean raster for each metric
#         eff_use_mean_raster = replace_missing(mean(eff_use_monthly_rasters), missingval = NaN)

#         # Calculate penalty raster
#         use_mean_raster = replace_missing.(Raster.(output_dir*"final_use/mean/annual/use_$(year)_mean.tif"), missingval = NaN)
#         penalty_raster = eff_use_mean_raster./use_mean_raster
#         penalty_raster[findall(use_mean_raster .== 0)] .= 1

#         # Output directories
#         mkpath(output_dir*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/mean/annual/")
#         mkpath(output_dir*"efficacy/use_penalty/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/annual/")

#         # Write rasters
#         write(output_dir*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/mean/annual/eff_use_$(year)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
#         write(output_dir*"efficacy/use_penalty/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/annual/use_penalty_$(year)_mean.tif", penalty_raster, force = true, source = :gdal,driver = "GTiff")

#         # Progress message
#         println("Constructed mean rasters for Scenario 3 $(MAX_AGE_MONTHS) years $(year). Woohoo!")
#     end
# end

# ##################################
# # %% Scenario 4: Average Rasters (full IR and age demography, but no next gen nets)
# ##################################
# # Define all required filenames for each metric
# eff_use_raster_monthly_dir = raster_dir*"efficacy/effective_use/scenario4_noNextGen/mean/monthly/"
# eff_use_all_filenames = readdir(eff_use_raster_monthly_dir)
# eff_use_monthly_filenames = eff_use_all_filenames[occursin.("$(year)", eff_use_all_filenames)]

# # Check to make sure nonempty filename lists
# if (length(eff_use_monthly_filenames) < 1)
#     println("No complete sample raster sets found for $(year)...skipping. :3")
# else
#     # Import each set of sample rasters
#     eff_use_monthly_rasters = replace_missing.(Raster.(eff_use_raster_monthly_dir.*eff_use_monthly_filenames), missingval = NaN)

#     # Calculate mean raster for each metric
#     eff_use_mean_raster = replace_missing(mean(eff_use_monthly_rasters), missingval = NaN)

#     # Calculate penalty raster
#     use_mean_raster = replace_missing.(Raster.(output_dir*"final_use/mean/annual/use_$(year)_mean.tif"), missingval = NaN)
#     penalty_raster = eff_use_mean_raster./use_mean_raster
#     penalty_raster[findall(use_mean_raster .== 0)] .= 1

#     # Output directories
#     mkpath(output_dir*"efficacy/effective_use/scenario4_noNextGen/mean/annual/")
#     mkpath(output_dir*"efficacy/use_penalty/scenario4_noNextGen/annual/")

#     # Write rasters
#     write(output_dir*"efficacy/effective_use/scenario4_noNextGen/mean/annual/eff_use_$(year)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
#     write(output_dir*"efficacy/use_penalty/scenario4_noNextGen/annual/use_penalty_$(year)_mean.tif", penalty_raster, force = true, source = :gdal,driver = "GTiff")

#     # Progress message
#     println("Constructed mean rasters for Scenario 4 $(year). Woohoo!")
# end