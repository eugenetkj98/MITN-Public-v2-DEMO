"""
Author: Eugene Tan
Date Created: 21/11/2025
Last Updated: 21/11/2025
Calculate monthly mean rasters for effective (penalised) ITN use, and the relevant penalty rasters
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

        # Import unpenalised use from MITN model
        mean_use_raster = replace_missing(Raster(output_dir*"final_use/mean/monthly/use_$(year)_$(month_str)_mean.tif"),missingval = NaN)

        ##################################
        # %% Scenario 1: Average Rasters (full IR and age demography)
        ##################################
        # Define all required filenames for each metric
        eff_use_raster_post_dir = raster_dir*"efficacy/effective_use/scenario1_full/posterior_samples/"
        eff_use_all_filenames = readdir(eff_use_raster_post_dir)
        eff_use_sample_filenames = eff_use_all_filenames[occursin.("$(year)_$(month_str)", eff_use_all_filenames)]

        # Check to make sure nonempty filename lists
        if (length(eff_use_sample_filenames) < 1)
            println("No complete sample raster sets found for $(year)-$(month_str)...skipping. :3")
        else
            # Create tally rasters
            global eff_use_sum_raster = replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[1]), missingval = NaN)

            for sample_i in 2:length(eff_use_sample_filenames)
                println("Loading Effective Use raster $(sample_i)/$(length(eff_use_sample_filenames))")
                global eff_use_sum_raster = eff_use_sum_raster .+ replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[sample_i]), missingval = NaN)
            end

            # Calculate mean raster for each metric
            eff_use_mean_raster = replace_missing(eff_use_sum_raster./length(eff_use_sample_filenames), missingval = NaN)

            # Calculate penalty raster
            penalty_raster = eff_use_mean_raster./mean_use_raster
            penalty_raster[findall(mean_use_raster .== 0)] .= 1

            # Output directories
            mkpath(raster_dir*"efficacy/effective_use/scenario1_full/mean/monthly/")
            mkpath(raster_dir*"efficacy/use_penalty/scenario1_full/monthly/")

            # Write rasters
            write(output_dir*"efficacy/effective_use/scenario1_full/mean/monthly/eff_use_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
            write(output_dir*"efficacy/use_penalty/scenario1_full/monthly/use_penalty_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")

            # Progress message
            println("Constructed mean rasters for Scenario 1 $(year)-$(month_str). Woohoo!")
        end

        # ##################################
        # # %% Scenario 2: Average Rasters (no IR, full age demography)
        # ##################################
        # # Define all required filenames for each metric
        # eff_use_raster_post_dir = raster_dir*"efficacy/effective_use/scenario2_noIR/posterior_samples/"
        # eff_use_all_filenames = readdir(eff_use_raster_post_dir)
        # eff_use_sample_filenames = eff_use_all_filenames[occursin.("$(year)_$(month_str)", eff_use_all_filenames)]

        # # Check to make sure nonempty filename lists
        # if (length(eff_use_sample_filenames) < 1)
        #     println("No complete sample raster sets found for $(year)-$(month_str)...skipping. :3")
        # else
        #     # Create tally rasters
        #     global eff_use_sum_raster = replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[1]), missingval = NaN)

        #     for sample_i in 2:length(eff_use_sample_filenames)
        #         println("Loading Effective Use raster $(sample_i)/$(length(eff_use_sample_filenames))")
        #         global eff_use_sum_raster = eff_use_sum_raster .+ replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[sample_i]), missingval = NaN)
        #     end

        #     # Calculate mean raster for each metric
        #     eff_use_mean_raster = replace_missing(eff_use_sum_raster./length(eff_use_sample_filenames), missingval = NaN)

        #     # Calculate penalty raster
        #     penalty_raster = eff_use_mean_raster./mean_use_raster
        #     penalty_raster[findall(mean_use_raster .== 0)] .= 1

        #     # Output directories
        #     mkpath(raster_dir*"efficacy/effective_use/scenario2_noIR/mean/monthly/")
        #     mkpath(raster_dir*"efficacy/use_penalty/scenario2_noIR/monthly/")

        #     # Write rasters
        #     write(output_dir*"efficacy/effective_use/scenario2_noIR/mean/monthly/eff_use_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
        #     write(output_dir*"efficacy/use_penalty/scenario2_noIR/monthly/use_penalty_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")

        #     # Progress message
        #     println("Constructed mean rasters for Scenario 2 $(year)-$(month_str). Woohoo!")
        # end

        # ##################################
        # # %% Scenario 3: Average Rasters (no IR, full age demography)
        # ##################################
        # for MAX_AGE_MONTHS in [24,18,12,6]
        #     # Define all required filenames for each metric
        #     eff_use_raster_post_dir = raster_dir*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/posterior_samples/"
        #     eff_use_all_filenames = readdir(eff_use_raster_post_dir)
        #     eff_use_sample_filenames = eff_use_all_filenames[occursin.("$(year)_$(month_str)", eff_use_all_filenames)]

        #     # Check to make sure nonempty filename lists
        #     if (length(eff_use_sample_filenames) < 1)
        #         println("No complete sample raster sets found for $(year)-$(month_str)...skipping. :3")
        #     else
        #         # Create tally rasters
        #         global eff_use_sum_raster = replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[1]), missingval = NaN)

        #         for sample_i in 2:length(eff_use_sample_filenames)
        #             println("Loading Effective Use raster $(sample_i)/$(length(eff_use_sample_filenames))")
        #             global eff_use_sum_raster = eff_use_sum_raster .+ replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[sample_i]), missingval = NaN)
        #         end

        #         # Calculate mean raster for each metric
        #         eff_use_mean_raster = replace_missing(eff_use_sum_raster./length(eff_use_sample_filenames), missingval = NaN)

        #         # Calculate penalty raster
        #         penalty_raster = eff_use_mean_raster./mean_use_raster
        #         penalty_raster[findall(mean_use_raster .== 0)] .= 1

        #         # Output directories
        #         mkpath(raster_dir*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/mean/monthly/")
        #         mkpath(raster_dir*"efficacy/use_penalty/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/monthly/")

        #         # Write rasters
        #         write(output_dir*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/mean/monthly/eff_use_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
        #         write(output_dir*"efficacy/use_penalty/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/monthly/use_penalty_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")

        #         # Progress message
        #         println("Constructed mean rasters for Scenario 3 Max Age $(MAX_AGE_MONTHS) years $(year)-$(month_str). Woohoo!")
        #     end
        # end


        # ##################################
        # # %% Scenario 4: Average Rasters (full IR and age demography, but no next gen nets)
        # ##################################
        # # Define all required filenames for each metric
        # eff_use_raster_post_dir = raster_dir*"efficacy/effective_use/scenario4_noNextGen/posterior_samples/"
        # eff_use_all_filenames = readdir(eff_use_raster_post_dir)
        # eff_use_sample_filenames = eff_use_all_filenames[occursin.("$(year)_$(month_str)", eff_use_all_filenames)]

        # # Check to make sure nonempty filename lists
        # if (length(eff_use_sample_filenames) < 1)
        #     println("No complete sample raster sets found for $(year)-$(month_str)...skipping. :3")
        # else
        #     # Create tally rasters
        #     global eff_use_sum_raster = replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[1]), missingval = NaN)

        #     for sample_i in 2:length(eff_use_sample_filenames)
        #         println("Loading Effective Use raster $(sample_i)/$(length(eff_use_sample_filenames))")
        #         global eff_use_sum_raster = eff_use_sum_raster .+ replace_missing(Raster(eff_use_raster_post_dir*eff_use_sample_filenames[sample_i]), missingval = NaN)
        #     end

        #     # Calculate mean raster for each metric
        #     eff_use_mean_raster = replace_missing(eff_use_sum_raster./length(eff_use_sample_filenames), missingval = NaN)

        #     # Calculate penalty raster
        #     penalty_raster = eff_use_mean_raster./mean_use_raster
        #     penalty_raster[findall(mean_use_raster .== 0)] .= 1

        #     # Output directories
        #     mkpath(raster_dir*"efficacy/effective_use/scenario4_noNextGen/mean/monthly/")
        #     mkpath(raster_dir*"efficacy/use_penalty/scenario4_noNextGen/monthly/")

        #     # Write rasters
        #     write(output_dir*"efficacy/effective_use/scenario4_noNextGen/mean/monthly/eff_use_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")
        #     write(output_dir*"efficacy/use_penalty/scenario4_noNextGen/monthly/use_penalty_$(year)_$(month_str)_mean.tif", eff_use_mean_raster, force = true, source = :gdal,driver = "GTiff")

        #     # Progress message
        #     println("Constructed mean rasters for Scenario 4 $(year)-$(month_str). Woohoo!")
        # end

        


#     end
# end
