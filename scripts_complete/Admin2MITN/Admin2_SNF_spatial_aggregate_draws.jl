"""
Author: Eugene Tan
Date Created: 6/4/2026
Last Updated: 7/5/2026
Aggregates Spatial draws at Admin2 level together with SNF estimates from subnational component
"""

# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts/read_toml.jl")

# %% Import Public Packages
using JLD2
using CSV
using DataFrames
using ProgressBars
using LinearAlgebra
using StatsBase
using Rasters, GeoIO, ArchGDAL

# %% General useful functions
using DateConversions
using NetLoss
using NetAccessPrediction
using Convolutions
using RasterLookup

#############################################
# %% Draw Settings
#############################################
# Number of samples
n_samples = SUBNAT_CROP_ACCESS_N_DRAWS

# Length of time (in years) to propagate impulse response
loss_t_vals = 0:1/12:30

ISO = "GHA"
country = "Ghana"
subnat_reg_dir = OUTPUT_REGRESSIONS_DIR*"subnational/"

# Save Directory
save_dir = OUTPUT_DRAWS_DIR*"subnational/Admin2/"
csv_output_dir = OUTPUT_DIR*"coverage_timeseries/Admin2/extraction_parts/"

# %% Year bounds
YEAR_START_NAT = YEAR_NAT_START # Start year for national model
YEAR_START = YEAR_SUBNAT_TRANS #2011 # Start year for subnational model
YEAR_END = YEAR_NAT_END

#############################################
# %% Load Input data
#############################################
# Admin1 and Admin 2 level distribution time series
dist_data = JLD2.load(OUTPUT_DATAPREP_DIR*"admin2/admin2_dist_$(ISO)_complete.jld2")

##############################################
# %% Load Admin level shapefiles and population rasters
##############################################
# Map geometries
admin2_geometries = GeoIO.load(ADMIN2_SHAPEFILE)

# Population Rasters directory
pop_dir = POPULATION_RASTER_DIR

# MITN Output Rasters directory
raster_dir = OUTPUT_RASTERS_DIR

# # %% Time bounds
year = parse(Int, ARGS[1])
month = parse(Int, ARGS[2])

monthidx = monthyear_to_monthidx(month, year, YEAR_START = YEAR_START_NAT)

#############################################
# %% Load SNF outputs
#############################################
output = JLD2.load(save_dir*"$(ISO)_Admin2_SNF_draws.jld2")
admin1_names = output["admin1_names"]
sample_draws_dict = output["admin2_draws"]

#############################################
# %% Make entries for dataframe
#############################################
df_entries = []
for admin1_i in 1:length(admin1_names)
    admin1_name = admin1_names[admin1_i]

    # Get list of admin2 names for current Admin1
    admin2_names = dist_data["admin2_dicts"][admin1_i]["admin2"]
    admin2_area_ids = dist_data["admin2_dicts"][admin1_i]["area_id"]

    ## Load SNF Datasets
    admin2_Γ_BYNET_samples = sample_draws_dict[admin1_i]["admin2_Γ_BYNET_samples"]
    admin2_Γ_TOTAL_samples = sample_draws_dict[admin1_i]["admin2_Γ_TOTAL_samples"]
    admin2_NPC_TOTAL_samples = sample_draws_dict[admin1_i]["admin2_NPC_TOTAL_samples"]
    admin2_λ_ACCESS_samples = sample_draws_dict[admin1_i]["admin2_λ_ACCESS_samples"]

    for admin2_i in 1:length(admin2_names)
        println("Compiling Data...Admin1 Region $(admin1_i)/$(length(admin1_names)), Admin2 Region $(admin2_i)/$(length(admin2_names))")
        admin2_name = admin2_names[admin2_i]
        area_id = admin2_area_ids[admin2_i]

        # Load Geometries
        admin2_geometry = admin2_geometries[admin2_geometries.area_id .== area_id,:].geometry

        # for monthidx in ProgressBar(1:size(admin2_Γ_TOTAL_samples)[3], leave = false)
            month, year_idx = monthidx_to_monthyear(monthidx)
            year = year_idx + YEAR_START_NAT -1

            # Define month substring (Convention)
            month_str = "$(month)"
            if month < 10
                month_str = "0$(month)"
            end

            ## Get Raster data
            
            # Import population raster
            pop_year = year
            if pop_year <= 2020
                population_raster = replace_missing(Raster(pop_dir*"WorldPop_UNAdj_v3_DRC_fix.$(pop_year).Annual.Data.5km.sum.tif"), missingval = NaN)
            else
                population_raster = replace_missing(Raster("/mnt/s3/mastergrids/Other_Global_Covariates/Population/WorldPop/v3/PopulationCounts_DRC_fixed_projected/5km/"*"WorldPop_UNAdj_v3_DRC_fix_projected.$(pop_year).Annual.Data.5km.sum.tif"), missingval = NaN)
            end

            pop_mask = Rasters.trim(mask(population_raster, with = admin2_geometry); pad=0)

            # Import Rasters
            npc_raster = replace_missing(Rasters.trim(mask(Raster(raster_dir*"final_npc/mean/monthly/npc_$(year)_$(month_str)_mean.tif"), with = admin2_geometry); pad = 0), missingval = NaN)
            access_raster = replace_missing(Rasters.trim(mask(Raster(raster_dir*"final_access/mean/monthly/access_$(year)_$(month_str)_mean.tif"), with = admin2_geometry); pad = 0), missingval = NaN)
            use_raster = replace_missing(Rasters.trim(mask(Raster(raster_dir*"final_use/mean/monthly/use_$(year)_$(month_str)_mean.tif"), with = admin2_geometry); pad = 0), missingval = NaN)
            eff_use_raster = replace_missing(Rasters.trim(mask(Raster(raster_dir*"efficacy/effective_use/scenario1_full/mean/monthly/eff_use_$(year)_$(month_str)_mean.tif"), with = admin2_geometry); pad = 0), missingval = NaN)

            # Weighted sum calculation
            raster_npc_mean = aggregate_raster_weighted_mean(npc_raster, pop_mask)
            raster_access_mean = aggregate_raster_weighted_mean(access_raster, pop_mask)
            raster_use_mean = aggregate_raster_weighted_mean(use_raster, pop_mask)
            raster_eff_use_mean = aggregate_raster_weighted_mean(eff_use_raster, pop_mask)
            
            ## Get SNF data
            snf_Γ_lower95 = quantile(admin2_Γ_TOTAL_samples[:, admin2_i,monthidx], 0.05)
            snf_Γ_mean = mean(admin2_Γ_TOTAL_samples[:, admin2_i,monthidx])
            snf_Γ_upper95 = quantile(admin2_Γ_TOTAL_samples[:, admin2_i,monthidx], 0.95)

            snf_NPC_lower95 = quantile(admin2_NPC_TOTAL_samples[:, admin2_i,monthidx], 0.05)
            snf_NPC_mean = mean(admin2_NPC_TOTAL_samples[:, admin2_i,monthidx])
            snf_NPC_upper95 = quantile(admin2_NPC_TOTAL_samples[:, admin2_i,monthidx], 0.95)

            snf_access_lower95 = quantile(admin2_λ_ACCESS_samples[:, admin2_i,monthidx], 0.05)
            snf_access_mean = mean(admin2_λ_ACCESS_samples[:, admin2_i,monthidx])
            snf_access_upper95 = quantile(admin2_λ_ACCESS_samples[:, admin2_i,monthidx], 0.95)
            

            push!(df_entries, DataFrame(ISO = ISO,
                    country = country,
                    admin1 = admin1_name,
                    admin2 = admin2_name,
                    area_id = area_id,
                    year = year, 
                    month = month,
                    snf_crop_lower95 = snf_Γ_lower95,
                    snf_crop_mean = snf_Γ_mean,
                    snf_crop_upper95 = snf_Γ_upper95,
                    snf_npc_lower95 = snf_NPC_lower95,
                    snf_npc_mean = snf_NPC_mean,
                    snf_npc_upper95 = snf_NPC_upper95,
                    snf_access_lower95 = snf_access_lower95,
                    snf_access_mean = snf_access_mean,
                    snf_access_upper95 = snf_access_upper95,
                    raster_npc_mean = raster_npc_mean,
                    raster_access_mean = raster_access_mean,
                    raster_use_mean = raster_use_mean,
                    raster_eff_use_mean = raster_eff_use_mean))
        # end
    end
end


#############################################
# %% Save .csv version for easier access across platforms
#############################################
output = vcat(df_entries...)

mkpath(csv_output_dir)

CSV.write(csv_output_dir*"ADMIN2_$(ISO)_mitn_timeseries_$(year)_$(month).csv", output)


#############################################
# %% Merge DataFrame Entries
#############################################

filenames = readdir(csv_output_dir)
extracted_dataframes = CSV.read.(csv_output_dir.*filenames, DataFrame)

final_output = vcat(extracted_dataframes...)

CSV.write(OUTPUT_DIR*"coverage_timeseries/Admin2/"*"ADMIN2_$(ISO)_mitn_coverage_timeseries.csv", final_output)
