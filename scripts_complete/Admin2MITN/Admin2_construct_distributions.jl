"""
Author: Eugene Tan
Date Created: 6/4/2026
Last Updated: 6/4/2026
Extension of the regular subnation AWS crop access draws to help make draws at the Admin2 level
- This code just combines Sammy's provided Ghana distribution data (Admin2 level) with that of the subnational MITN model
- Does not include adjustment scaling factors to get subnational and national net crop to match. (This has been omitted because it's too messy otherwise)
- This code is used to construct the required monthly distribution time series, to be subsequently used as input data for the forward pass of the MITN SNF model
    - i.e. to get posterior draws of Admin2 level crop and access.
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

using GeoIO
using Rasters
import ArchGDAL

using DateConversions

# %% ISO to analyse
ISO = "GHA"

##############################################
# %% GLOBAL SETTINGS (NOT COUNTRY DEPENDENT)
##############################################
# %% Define paths
# dataset_dir = RAW_SUBNAT_DATASET_DIR
dataprep_dir = OUTPUT_DATAPREP_DIR #OUTPUT_SUBNAT_DATAPREP_DIR
subnat_reg_dir = OUTPUT_REGRESSIONS_DIR*"subnational/"
save_dir = OUTPUT_DRAWS_DIR*"subnational/"

# %% Sampling settings
n_samples = SUBNAT_CROP_ACCESS_N_DRAWS

# %% Year bounds
YEAR_START_NAT = YEAR_NAT_START # Start year for national model
YEAR_START = YEAR_SUBNAT_TRANS #2011 # Start year for subnational model
YEAR_END = YEAR_NAT_END

# %% National MCMC chain (for getting monthly disaggregation ratios)
nat_cropchain_dir = OUTPUT_REGRESSIONS_DIR*"crop/$(YEAR_START_NAT)_$(YEAR_END)/"
nat_cropchain_filename = "$(ISO)_$(YEAR_START_NAT)_$(YEAR_END)_cropchains.jld2"

# Admin 2 Input Distribution Data (cleaned version of Sammy's data)
dataprep_admin2_dir = OUTPUT_DATAPREP_DIR*"/admin2/"
dataprep_admin2_filename = "admin2_dist_$(ISO).csv"

# Population Rasters directory
pop_dir = POPULATION_RASTER_DIR

##############################################
# %% Raw ITN distribution volumes (without adjustment) to be used for period prior to transitioning to subnational
##############################################
# Admin 1 level distributions
distributions_filename = SUBNAT_DISTRIBUTION_INPUT_SINGLETYPE_FILENAME#SUBNAT_DISTRIBUTION_DATA_FILENAME
master_distributions = CSV.read(dataprep_dir*distributions_filename, DataFrame)

# Admin 2 level distributions on monthly timescale (cleaned up versions of Sammy's data)
admin2_dist_data = CSV.read(dataprep_admin2_dir*dataprep_admin2_filename, DataFrame)

##############################################
# %% Load Admin level shapefiles and population rasters
##############################################
# Map geometries
admin1_geometries = GeoIO.load(ADMIN1_SHAPEFILE)
admin2_geometries = GeoIO.load(ADMIN2_SHAPEFILE)

# Population Rasters directory
pop_dir = POPULATION_RASTER_DIR


##############################################
# %% Load MCMC posterior chain for attrition parameters and adjusted distributions
##############################################
reg_data = JLD2.load(subnat_reg_dir*"$(ISO)_SUBNAT_NETCROP_$(YEAR_START_NAT)_$(YEAR_START)_$(YEAR_END)_regression.jld2")
nat_cropchain = JLD2.load(nat_cropchain_dir*nat_cropchain_filename)

##############################################
# %% Construct list of dictionaries for each Admin1 region's component distributions
##############################################
admin2_dicts = []

admin2_dicts
##############################################
# %% Construct posterior distribution time series per-capita for each Admin 1 region
##############################################
for admin1_i in 1:length(reg_data["admin1_outputs"])
    println("Processing Admin 1: $(admin1_i) of $(length(reg_data["admin1_outputs"]))")
    admin1_name = reg_data["admin1_outputs"][admin1_i]["admin1_name"]

    # Get population
    admin1_POPULATION_MONTHLY = reg_data["admin1_outputs"][admin1_i]["FULL_POPULATION_MONTHLY"]

    # Calculate distribution volumes
    annual_dist_pre_subnat = Matrix(sort(master_distributions[(master_distributions.iso .== "GHA") .&
                                                                (master_distributions.admin1 .== admin1_name) .& 
                            (master_distributions.year .< YEAR_START),:], "year")[:, ["cITN", "LLIN"]])
    annual_dist_post_subnat = reg_data["admin1_outputs"][admin1_i]["ADJ_DISTRIBUTION_ANNUAL_BYNET"]

    monthly_dist_pre_subnat = vcat([repeat(annual_dist_pre_subnat[i,:]',12,1).*repeat(nat_cropchain["monthly_p"][(12*(i-1)+1):(12*i)],1, size(annual_dist_pre_subnat)[2]) for i in 1:size(annual_dist_pre_subnat)[1]]...)
    monthly_dist_post_subnat = vcat([repeat(annual_dist_post_subnat[i,:]',12,1).*repeat(reg_data["admin1_outputs"][admin1_i]["monthly_p"][(12*(i-1)+1):(12*i)],1, size(annual_dist_post_subnat)[2]) for i in 1:size(annual_dist_post_subnat)[1]]...)
    admin1_DISTRIBUTION_MONTHLY = vcat(monthly_dist_pre_subnat, monthly_dist_post_subnat)

    admin1_DISTRIBUTION_MONTHLY[250:255,:]
    # Calculate distribution volumes per capita on monthly scale
    admin1_PERCAPITA_DISTRIBUTION_MONTHLY = admin1_DISTRIBUTION_MONTHLY./repeat(admin1_POPULATION_MONTHLY, 1, size(admin1_DISTRIBUTION_MONTHLY)[2])

    ##############################################
    # %% Construct Admin2 Distribution Timeseries
    ##############################################

    # Step 1: Get list of Admin 2 ids and geometries
    admin2_area_ids = unique(admin2_dist_data[admin2_dist_data.admin1 .== admin1_name,"area_id"])
    admin2_names = [admin2_dist_data[admin2_dist_data.area_id .== admin2_area_ids[i],"admin2"][1] for i in 1:length(admin2_area_ids)]
    admin2_geometry_list = [admin2_geometries[admin2_geometries.area_id .== admin2_area_ids[i],:].geometry for i in 1:length(admin2_area_ids)]

    # Step 2: Get annual population volumes for each admin2 region
    YEAR_VALS = YEAR_START_NAT:(YEAR_END+1)
    admin2_POPULATION_ANNUAL = zeros(length(admin2_area_ids), length(YEAR_VALS))

    for year_i in ProgressBar(1:length(YEAR_VALS), leave = false)

        year = YEAR_VALS[year_i]
        ## Import population raster
        pop_year = year
        if pop_year <= 2020
            population_raster = replace_missing(Raster(pop_dir*"WorldPop_UNAdj_v3_DRC_fix.$(pop_year).Annual.Data.5km.sum.tif"), missingval = NaN)
        else
            population_raster = replace_missing(Raster("/mnt/s3/mastergrids/Other_Global_Covariates/Population/WorldPop/v3/PopulationCounts_DRC_fixed_projected/5km/"*"WorldPop_UNAdj_v3_DRC_fix_projected.$(pop_year).Annual.Data.5km.sum.tif"), missingval = NaN)
        end

        for admin2_i in 1:length(admin2_area_ids)
            admin2_geometry = admin2_geometry_list[admin2_i]
            pop_mask_2 = Rasters.trim(mask(population_raster, with = admin2_geometry); pad=0)
            admin2_pop = sum(pop_mask_2[findall(.!isnan.(pop_mask_2))])
            admin2_POPULATION_ANNUAL[admin2_i, year_i] = admin2_pop
        end
    end

    admin2_POPULATION_ANNUAL

    # Step 3: Get monthly population volumes for each admin2 region
    admin2_POPULATION_MONTHLY = zeros(length(admin2_area_ids), size(admin1_DISTRIBUTION_MONTHLY)[1])

    for admin2_i in 1:length(admin2_area_ids)
        for i in 1:length(YEAR_VALS)-1
            admin2_POPULATION_MONTHLY[admin2_i,(12*(i-1)+1):(12*i)] = LinRange(admin2_POPULATION_ANNUAL[admin2_i,i], admin2_POPULATION_ANNUAL[admin2_i,i+1], 13)[1:12]
        end
    end

    # Step 4: Calculate unconstrained distribution volumes (i.e. not including Sammy's data yet) for each admin2 region
    admin2_DISTRIBUTION_MONTHLY = zeros(length(admin2_area_ids), size(admin1_DISTRIBUTION_MONTHLY)[1], size(admin1_DISTRIBUTION_MONTHLY)[2])
    for admin2_i in 1:length(admin2_area_ids)
        admin2_DISTRIBUTION_MONTHLY[admin2_i,:,:] = admin1_PERCAPITA_DISTRIBUTION_MONTHLY.*repeat(admin2_POPULATION_MONTHLY[admin2_i,:], 1, size(admin1_PERCAPITA_DISTRIBUTION_MONTHLY)[2])
    end

    # Step 5: Overwrite entries with Sammy's Admin2 data
    for admin2_i in 1:length(admin2_area_ids)
        area_id = admin2_area_ids[admin2_i]
        filt_dist_data = admin2_dist_data[admin2_dist_data.area_id .== area_id,:]

        for row_i in 1:size(filt_dist_data)[1]
            monthidx = monthyear_to_monthidx(filt_dist_data[row_i,"month"],filt_dist_data[row_i,"year"], YEAR_START = YEAR_START)
            dist_volumes = Vector(filt_dist_data[row_i,"Total_".*reg_data["admin1_outputs"][admin1_i]["NET_NAMES"]])
            admin2_DISTRIBUTION_MONTHLY[admin2_i, monthidx, :] .= dist_volumes
        end
    end

    # Step 5: Store to variable
    net_names = reg_data["admin1_outputs"][admin1_i]["NET_NAMES"]
    admin2_names = admin2_names
    area_id = admin2_area_ids
    DISTRIBUTION_MONTHLY = admin2_DISTRIBUTION_MONTHLY

    admin2_dict = Dict("NET_NAMES" => net_names,
                            "admin2" => admin2_names,
                            "area_id" => area_id,
                            "DISTRIBUTION_MONTHLY" => DISTRIBUTION_MONTHLY,
                            "POPULATION_MONTHLY" => admin2_POPULATION_MONTHLY)
    push!(admin2_dicts, admin2_dict)
end
    
##############################################
# %% Compile distributions in a single variable to save
##############################################

admin1_names = [reg_data["admin1_outputs"][admin1_i]["admin1_name"] for admin1_i in 1:length(reg_data["admin1_outputs"])]
admin1_populations = [reg_data["admin1_outputs"][admin1_i]["FULL_POPULATION_MONTHLY"] for admin1_i in 1:length(reg_data["admin1_outputs"])]
output = Dict("admin1" => admin1_names,
                "YEAR_START" => YEAR_START,
                "YEAR_END" => YEAR_END,
                "YEAR_NAT_START" => YEAR_NAT_START,
                "admin2_dicts" => admin2_dicts,
                "admin1_POPULATION_MONTHLY" => admin1_populations)

JLD2.save(OUTPUT_DATAPREP_DIR*"/admin2/admin2_dist_$(ISO)_complete.jld2", output)




