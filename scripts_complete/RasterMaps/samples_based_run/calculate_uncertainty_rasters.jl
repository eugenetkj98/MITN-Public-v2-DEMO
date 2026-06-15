"""
Author: Eugene Tan
Date Created: 3/11/2025
Last Updated: 3/11/2025
Calculate the relative uncertainty rasters for each coverage metric based on sampled posteriors. 
"""
# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts/read_toml.jl")

# %% Import relevant packages
using ProgressBars
using DataFrames
using CSV
using Rasters, ArchGDAL
using GeoIO
using StatsBase
# using ArchGDAL

# %% File paths
raster_dir = OUTPUT_RASTERS_DIR
output_dir = OUTPUT_RASTERS_DIR

# Output directories
mkpath(raster_dir*"final_npc/std/monthly")
mkpath(raster_dir*"final_access/std/monthly")
mkpath(raster_dir*"final_use/std/monthly")
mkpath(raster_dir*"final_utilisation/std/monthly")

mkpath(raster_dir*"final_npc/uncertainty/monthly")
mkpath(raster_dir*"final_access/uncertainty/monthly")
mkpath(raster_dir*"final_use/uncertainty/monthly")
mkpath(raster_dir*"final_utilisation/uncertainty/monthly")

mkpath(raster_dir*"final_npc/upper95/monthly")
mkpath(raster_dir*"final_access/upper95/monthly")
mkpath(raster_dir*"final_use/upper95/monthly")
mkpath(raster_dir*"final_utilisation/upper95/monthly")

mkpath(raster_dir*"final_npc/lower95/monthly")
mkpath(raster_dir*"final_access/lower95/monthly")
mkpath(raster_dir*"final_use/lower95/monthly")
mkpath(raster_dir*"final_utilisation/lower95/monthly")

# %% Year Bounds
# YEAR_START = 2004 #YEAR_NAT_START
# YEAR_END = YEAR_NAT_END

# for year in YEAR_START:YEAR_END
#     for month in 1:12

year = parse(Int, ARGS[1])
month = parse(Int, ARGS[2])

        # Define month substring (Convention)
        month_str = "$(month)"
        if month < 10
            month_str = "0$(month)"
        end

        # Load previously calculated mean rasters
        npc_mean_raster = replace_missing(Raster(output_dir*"final_npc/mean/monthly/npc_$(year)_$(month_str)_mean.tif"), missingval = NaN)
        access_mean_raster = replace_missing(Raster(output_dir*"final_access/mean/monthly/access_$(year)_$(month_str)_mean.tif"), missingval = NaN)
        use_mean_raster = replace_missing(Raster(output_dir*"final_use/mean/monthly/use_$(year)_$(month_str)_mean.tif"), missingval = NaN)
        util_mean_raster = replace_missing(Raster(output_dir*"final_utilisation/mean/monthly/utilisation_$(year)_$(month_str)_mean.tif"), missingval = NaN)

        # Define all required filenames for each metric
        npc_raster_post_dir = raster_dir*"final_npc/posterior_samples/"
        access_raster_post_dir = raster_dir*"final_access/posterior_samples/"
        use_raster_post_dir = raster_dir*"final_use/posterior_samples/"
        util_raster_post_dir = raster_dir*"final_utilisation/posterior_samples/"

        npc_all_filenames = readdir(npc_raster_post_dir)
        access_all_filenames = readdir(access_raster_post_dir)
        use_all_filenames = readdir(use_raster_post_dir)
        util_all_filenames = readdir(util_raster_post_dir)

        npc_sample_filenames = npc_all_filenames[occursin.("$(year)_$(month_str)", npc_all_filenames)]
        access_sample_filenames = access_all_filenames[occursin.("$(year)_$(month_str)", access_all_filenames)]
        use_sample_filenames = use_all_filenames[occursin.("$(year)_$(month_str)", use_all_filenames)]
        util_sample_filenames = util_all_filenames[occursin.("$(year)_$(month_str)", util_all_filenames)]

        # Check to make sure nonempty filename lists
        if (length(npc_sample_filenames) < 1) || (length(access_sample_filenames) < 1) || (length(use_sample_filenames) < 1) || (length(util_sample_filenames) < 1)
            println("No complete sample raster sets found for $(year)-$(month_str)...skipping. :3")
        else
            # Create tally rasters
            global npc_sum_raster = (replace_missing(Raster(npc_raster_post_dir*npc_sample_filenames[1]), missingval = NaN) .- npc_mean_raster).^2
            global access_sum_raster = (replace_missing(Raster(access_raster_post_dir.*access_sample_filenames[1]), missingval = NaN) .- access_mean_raster).^2
            global use_sum_raster = (replace_missing(Raster(use_raster_post_dir.*use_sample_filenames[1]), missingval = NaN) .- use_mean_raster).^2
            global util_sum_raster = (replace_missing(Raster(util_raster_post_dir.*util_sample_filenames[1]), missingval = NaN) .- util_mean_raster).^2

            for sample_i in 2:length(npc_sample_filenames)
                println("Loading NPC raster $(sample_i)/$(length(npc_sample_filenames))")
                global npc_sum_raster = npc_sum_raster .+ (replace_missing(Raster(npc_raster_post_dir*npc_sample_filenames[sample_i]), missingval = NaN) .- npc_mean_raster).^2
            end

            for sample_i in 2:length(access_sample_filenames)
                println("Loading Access raster $(sample_i)/$(length(access_sample_filenames))")
                global access_sum_raster = access_sum_raster .+ (replace_missing(Raster(access_raster_post_dir*access_sample_filenames[sample_i]), missingval = NaN) .- access_mean_raster).^2
            end

            for sample_i in 2:length(use_sample_filenames)
                println("Loading Use raster $(sample_i)/$(length(use_sample_filenames))")
                global use_sum_raster = use_sum_raster .+ (replace_missing(Raster(use_raster_post_dir*use_sample_filenames[sample_i]), missingval = NaN) .- use_mean_raster).^2
            end

            for sample_i in 2:length(util_sample_filenames)
                println("Loading Utilisation raster $(sample_i)/$(length(util_sample_filenames))")
                global util_sum_raster = util_sum_raster .+ (replace_missing(Raster(util_raster_post_dir*util_sample_filenames[sample_i]), missingval = NaN) .- util_mean_raster).^2
            end
            
            # Calculate std and relative uncertainty rasters for each metric
            npc_std_raster = sqrt.(replace_missing(npc_sum_raster./(length(npc_sample_filenames)-1), missingval = NaN))
            access_std_raster = sqrt.(replace_missing(access_sum_raster./(length(access_sample_filenames)-1), missingval = NaN))
            use_std_raster = sqrt.(replace_missing(use_sum_raster./(length(use_sample_filenames)-1), missingval = NaN))
            util_std_raster = sqrt.(replace_missing(util_sum_raster./(length(util_sample_filenames)-1), missingval = NaN))

            # Calculate std and relative uncertainty rasters for each metric
            npc_rel_unc_raster = npc_std_raster./npc_mean_raster
            access_rel_unc_raster = access_std_raster./access_mean_raster
            use_rel_unc_raster = use_std_raster./use_mean_raster
            util_rel_unc_raster = util_std_raster./util_mean_raster


            # Calculate quantile rasters
            function raster_quantiles(rasterstack)
                upper_raster = deepcopy(rasterstack[1])
                lower_raster = deepcopy(rasterstack[1])
                for I in 1:size(upper_raster)[1]
                    for J in 1:size(upper_raster)[2]
                        pixel_vals = [rasterstack[i][I,J] for i in 1:length(rasterstack)]
                        pixel_vals = pixel_vals[.!isnan.(pixel_vals)]

                        if length(pixel_vals) > 1
                            upper_raster[I,J] = quantile(pixel_vals, 0.975)
                            lower_raster[I,J] = quantile(pixel_vals, 0.025)
                        else
                            upper_raster[I,J] = NaN
                            lower_raster[I,J] = NaN
                        end
                    end
                end
                return upper_raster, lower_raster
            end

            npc_rasterstack = replace_missing.(Raster.(npc_raster_post_dir.*npc_sample_filenames), missingval = NaN)
            npc_upper_raster, npc_lower_raster = raster_quantiles(npc_rasterstack)

            access_rasterstack = replace_missing.(Raster.(access_raster_post_dir.*access_sample_filenames), missingval = NaN)
            access_upper_raster, access_lower_raster = raster_quantiles(access_rasterstack)

            use_rasterstack = replace_missing.(Raster.(use_raster_post_dir.*use_sample_filenames), missingval = NaN)
            use_upper_raster, use_lower_raster = raster_quantiles(use_rasterstack)

            util_rasterstack = replace_missing.(Raster.(util_raster_post_dir.*util_sample_filenames), missingval = NaN)
            util_upper_raster, util_lower_raster = raster_quantiles(util_rasterstack)
            
            # Write rasters
            write(output_dir*"final_npc/std/monthly/npc_$(year)_$(month_str)_std.tif", npc_std_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_access/std/monthly/access_$(year)_$(month_str)_std.tif", access_std_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_use/std/monthly/use_$(year)_$(month_str)_std.tif", use_std_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_utilisation/std/monthly/utilisation_$(year)_$(month_str)_std.tif", util_std_raster, force = true, source = :gdal,driver = "GTiff")

            write(output_dir*"final_npc/uncertainty/monthly/npc_$(year)_$(month_str)_rel_unc.tif", npc_rel_unc_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_access/uncertainty/monthly/access_$(year)_$(month_str)_rel_unc.tif", access_rel_unc_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_use/uncertainty/monthly/use_$(year)_$(month_str)_rel_unc.tif", use_rel_unc_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_utilisation/uncertainty/monthly/utilisation_$(year)_$(month_str)_rel_unc.tif", util_rel_unc_raster, force = true, source = :gdal,driver = "GTiff")

            write(output_dir*"final_npc/upper95/monthly/npc_$(year)_$(month_str)_upper.tif", npc_upper_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_access/upper95/monthly/access_$(year)_$(month_str)_upper.tif", access_upper_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_use/upper95/monthly/use_$(year)_$(month_str)_upper.tif", use_upper_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_utilisation/upper95/monthly/util_$(year)_$(month_str)_upper.tif", util_upper_raster, force = true, source = :gdal,driver = "GTiff")

            write(output_dir*"final_npc/lower95/monthly/npc_$(year)_$(month_str)_lower.tif", npc_lower_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_access/lower95/monthly/access_$(year)_$(month_str)_lower.tif", access_lower_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_use/lower95/monthly/use_$(year)_$(month_str)_lower.tif", use_lower_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"final_utilisation/lower95/monthly/util_$(year)_$(month_str)_lower.tif", util_lower_raster, force = true, source = :gdal,driver = "GTiff")
            # Progress message
            println("Constructed uncertainty rasters for $(year)-$(month_str). Woohoo!")
        end

#     end
# end
