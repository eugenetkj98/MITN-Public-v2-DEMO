"""
Author: Eugene Tan
Date Created: 6/4/2026
Last Updated: 6/4/2026
Extension of the regular subnation AWS crop access draws to make draws at the Admin2 level
- Was originally request by Tas and Sammy to produce some initial results for Ghana
- This is a simplified version of the full national-subnational model, does not try to reconcile differences between
National and Subnational estimates
- This version just does the naive forward estimate of NPC and Access and assumes that provided ITN distribution volumes are correct
- outputs at Admin2 level, results to be used for spatial disaggregation later
- Also does weighted average of raster outputs and give mean values at Admin2 level
IMPORTANT: THIS CODE IS NOT TO BE RUN AUTOMATED INTO AWS. MANUALLY RUN IT ON A COUNTRY-BY-COUNTRY BASIS!!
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

# Regression MCMC chains for attrition parameters in each Admin 1
reg_data = JLD2.load(subnat_reg_dir*"$(ISO)_SUBNAT_NETCROP_$(YEAR_START_NAT)_$(YEAR_START)_$(YEAR_END)_regression.jld2")

# Access Model MCMC Chain
net_access_input_dict = load(OUTPUT_EXTRACTIONS_DIR*"access/pred_data/$(YEAR_START_NAT)_$(YEAR_END)/$(ISO)_$(YEAR_START_NAT)_$(YEAR_END)_accessextract.jld2")
net_access_chain = load(OUTPUT_REGRESSIONS_DIR*"access/netaccesschains.jld2")

##############################################
# %% Load Admin level shapefiles and population rasters
##############################################

# Population Rasters directory
pop_dir = POPULATION_RASTER_DIR

# MITN Output Rasters directory
raster_dir = OUTPUT_RASTERS_DIR

#############################################
# %% Generate draws for Net Crop, NPC and Access
#############################################
admin1_names = dist_data["admin1"]

sample_draws_dict = []

for admin1_i in ProgressBar(1:length(admin1_names), leave = false)
    # Load MCMC chains
    κ_chain = Matrix(reg_data["admin1_outputs"][admin1_i]["κ_chain"])
    τ_chain = Matrix(reg_data["admin1_outputs"][admin1_i]["τ_chain"])

    # Sample indexes for chain
    sample_idxs = sample(1:size(κ_chain)[1], n_samples, replace = false)

    # Get list of net types
    net_types = dist_data["admin2_dicts"][admin1_i]["NET_NAMES"]

    # Get list of admin2 names for current Admin1
    admin2_names = dist_data["admin2_dicts"][admin1_i]["admin2"]
    admin2_area_ids = dist_data["admin2_dicts"][admin1_i]["area_id"]

    # Get ITN distribution time series
    DISTRIBUTION_MONTHLY = dist_data["admin2_dicts"][admin1_i]["DISTRIBUTION_MONTHLY"]
    DISTRIBUTION_MONTHLY[findall(isnan.(DISTRIBUTION_MONTHLY))] .= 0

    # Calculate convolution to get posterior draws of Net Crop for each Admin 2
    admin2_Γ_BYNET_samples = zeros(n_samples, length(admin2_names), size(DISTRIBUTION_MONTHLY)[2], length(net_types))
    println("Sampling Net Crop...Admin1 Region $(admin1_i)/$(length(admin1_names))")
    Threads.@threads for idx in ProgressBar(1:n_samples, leave = false)
        for net_type_i in 1:length(net_types)
            τ_val = τ_chain[sample_idxs[idx],net_type_i]
            κ_val = κ_chain[sample_idxs[idx],net_type_i]
            L = net_loss_compact.(loss_t_vals, τ_val, κ_val)
            for admin2_i in 1:length(admin2_names)
                admin2_Γ_BYNET_samples[idx,admin2_i,:,net_type_i] = convolution(DISTRIBUTION_MONTHLY[admin2_i,:,net_type_i],L)[1:size(DISTRIBUTION_MONTHLY)[2]]
            end
        end
    end
    
    admin2_Γ_TOTAL_samples = sum(admin2_Γ_BYNET_samples, dims = 4)[:,:,:,1]

    # Calculate equivalent NPC from Net Crop
    admin2_NPC_TOTAL_samples = zeros(size(admin2_Γ_TOTAL_samples))
    for admin2_i in 1:length(admin2_names)
        for i in 1:n_samples
            admin2_NPC_TOTAL_samples[i,admin2_i,:] = admin2_Γ_TOTAL_samples[i,admin2_i,:]./dist_data["admin2_dicts"][admin1_i]["POPULATION_MONTHLY"][admin2_i,:]
        end
    end


    # Make random posterior draws of Net Access
    μ_chain_df = net_access_chain["μ_chain_df"]
    ρ_chain_df = net_access_chain["ρ_chain_df"]
    p_h = mean(net_access_input_dict["p_h_aggregated"], dims = 1)[:]

    admin2_λ_ACCESS_samples = zeros(size(admin2_Γ_TOTAL_samples))

    for admin2_i in 1:length(admin2_names)
        println("Sampling Access...Admin1 Region $(admin1_i)/$(length(admin1_names)), Admin2 Region $(admin2_i)/$(length(admin2_names))")
        admin2_POPULATION_MONTHLY = dist_data["admin2_dicts"][admin1_i]["POPULATION_MONTHLY"][admin2_i,:]
        admin2_λ_ACCESS_samples[:,admin2_i,:] = sample_net_access(ρ_chain_df, μ_chain_df, p_h,
                                                                    admin2_POPULATION_MONTHLY, admin2_Γ_TOTAL_samples[:,admin2_i,:];
                                                                    n_max = 20)
    end

    # Construct storage variable and save
    admin2_dict = Dict("admin2_names" => admin2_names,
                        "admin2_area_ids" => admin2_area_ids,
                        "admin2_Γ_BYNET_samples" => Float16.(admin2_Γ_BYNET_samples),
                        "admin2_Γ_TOTAL_samples" => Float16.(admin2_Γ_TOTAL_samples),
                        "admin2_NPC_TOTAL_samples" => Float16.(admin2_NPC_TOTAL_samples),
                        "admin2_λ_ACCESS_samples" => Float16.(admin2_λ_ACCESS_samples))
    push!(sample_draws_dict, admin2_dict)
end

#############################################
# %% Compile output draws and save
#############################################


for i in 1:1#length(admin1_names)
    sample_draws_dict[i]["admin2_Γ_BYNET_samples"] = Float16.(sample_draws_dict[i]["admin2_Γ_BYNET_samples"])
    sample_draws_dict[i]["admin2_Γ_TOTAL_samples"] = Float16.(sample_draws_dict[i]["admin2_Γ_TOTAL_samples"])
    sample_draws_dict[i]["admin2_NPC_TOTAL_samples"] = Float16.(sample_draws_dict[i]["admin2_NPC_TOTAL_samples"])
    sample_draws_dict[i]["admin2_λ_ACCESS_samples"] = Float16.(sample_draws_dict[i]["admin2_λ_ACCESS_samples"])
end
output = Dict("ISO" => ISO,
                "admin1_names" => admin1_names,
                "admin2_draws" => sample_draws_dict,
                "YEAR_START" => YEAR_START,
                "YEAR_END" => YEAR_END
                )
mkpath(save_dir)
JLD2.save(save_dir*"$(ISO)_Admin2_SNF_draws.jld2", output)
println("Saved!")
