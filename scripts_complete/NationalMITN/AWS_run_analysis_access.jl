"""
Author: Eugene Tan
Date Created: 2/4/2025
Last Updated: 5/5/2026
Script to run regression for net access model in SNF
"""

# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts/read_toml.jl")

###########################################
# %% Import packages
###########################################
# %% Import Public Packages
using JLD2
using CSV
using DataFrames

# %% Import Custom Packages
using DataExtractions
using DateConversions
using NetAccessModel
using NetAccessRegression

# Maths packages
using LinearAlgebra
using StatsBase

###########################################
# %% Define Directories, paths and parameters
###########################################

# %% Get ISO List
ISO_list = ISO_LIST
exclusion_ISOs = EXCLUSION_ISOS
filt_ISOs = setdiff(ISO_list, exclusion_ISOs)

# %% Run Analysis
YEAR_START = YEAR_NAT_START
YEAR_END = YEAR_NAT_END

###########################################
# %% Net Access data extraction
###########################################
for i in 1:length(filt_ISOs)
    # Select ISO
    ISO = filt_ISOs[i]

    println("Extracting access data for Country $(i) of $(length(filt_ISOs)) → $(ISO)...")
    
    if ISO ∈ exclusion_ISOs
        println("$(ISO) is on exclusion list. Moving to next country.")
        continue
    else
        # Import net crop data
        input_dict = load(OUTPUT_EXTRACTIONS_DIR*"crop/$(YEAR_START)_$(YEAR_END)/$(ISO)_$(YEAR_START)_$(YEAR_END)_cropextract.jld2")
        regression_dict = load(OUTPUT_REGRESSIONS_DIR*"crop/$(YEAR_START)_$(YEAR_END)/$(ISO)_$(YEAR_START)_$(YEAR_END)_cropchains.jld2")
        
        # Extract net access data
        extract_data_netaccess(ISO, YEAR_START, YEAR_END,
                                                    input_dict, regression_dict, reg_mode = true)
        extract_data_netaccess(ISO, YEAR_START, YEAR_END,
                                                    input_dict, regression_dict, reg_mode = false)
    end
end
println("Extracted all required net access data.")

# %% Aggregate survey data for regressing net access parameters and save .jld2
global init_variables = false

p_h_globaldata = zeros(0,10)
ρ_h_globaldata = zeros(0,10)
μ_h_globaldata = zeros(0,10)
γ_globaldata = zeros(0)

for i in 1:length(filt_ISOs)
    # Select ISO
    ISO = filt_ISOs[i]

    if ISO ∈ exclusion_ISOs
        continue
    else
        # Import extracted data
        net_access_input_dict = load(OUTPUT_EXTRACTIONS_DIR*"access/reg_data/$(YEAR_START)_$(YEAR_END)/$(ISO)_$(YEAR_START)_$(YEAR_END)_accessextract.jld2")
        
        γ_surveys = net_access_input_dict["γ_aggregated"]
        p_h = net_access_input_dict["p_h_aggregated"]
        ρ_h = net_access_input_dict["ρ_h_aggregated"]
        μ_h = net_access_input_dict["μ_h_aggregated"]
        
        h_max = size(p_h)[2]
        # Check if storage variable for aggregated global data has been made.
        if init_variables == false
            global p_h_globaldata = zeros(0,h_max)
            global ρ_h_globaldata = zeros(0,h_max)
            global μ_h_globaldata = zeros(0,h_max)
            global γ_globaldata = zeros(0)

            global init_variables = true
        end

        # Add to aggregate storage variable
        p_h_globaldata = vcat(p_h_globaldata, p_h)
        ρ_h_globaldata = vcat(ρ_h_globaldata, ρ_h)
        μ_h_globaldata = vcat(μ_h_globaldata, μ_h)
        γ_globaldata = vcat(γ_globaldata, γ_surveys)
    end
end

# %% Filter out global data with NaNs in NPC aggregates
valid_idxs = intersect(findall(.!ismissing.(γ_globaldata)), findall(.!isnan.(γ_globaldata)))
p_h_globaldata = p_h_globaldata[valid_idxs,:]
ρ_h_globaldata = ρ_h_globaldata[valid_idxs,:]
μ_h_globaldata = μ_h_globaldata[valid_idxs,:]
γ_globaldata = γ_globaldata[valid_idxs]

# Save aggregated data
mkpath(OUTPUT_EXTRACTIONS_DIR*"access/reg_data/aggregated_inputs/")
jldsave(OUTPUT_EXTRACTIONS_DIR*"access/reg_data/aggregated_inputs/netaccess_allsurvey_inputs.jld2";
            p_h_globaldata, ρ_h_globaldata, μ_h_globaldata, γ_globaldata)

###########################################
# %% Net access model regression
###########################################
# Load data
access_survey_globaldata = load(OUTPUT_EXTRACTIONS_DIR*"access/reg_data/aggregated_inputs/netaccess_allsurvey_inputs.jld2")


# # %% Default parameters for net access regression
# # Bayesian MCMC hyperparameters
# iterations = 50#NAT_ACCESS_MCMC_ITERATIONS; # Number of MCMC iterations
# n_chains = 2#min(NAT_ACCESS_N_CHAINS, Threads.nthreads()); # Number of chains
# # n_params = 5
# burn_in = 50#NAT_ACCESS_MCMC_BURNIN; # Number of iterations to discard for burn-in

# using Logit # Import Logit helper function
# using NetAccessModel
# using Turing
# using DataFrames
# using JLD2

# # Save directory for final chains
# chain_output_dir = OUTPUT_REGRESSIONS_DIR*"access/"

# # Read saved aggregate data from surveys for regressing net access model
# p_h_globaldata = access_survey_globaldata["p_h_globaldata"]
# ρ_h_globaldata = access_survey_globaldata["ρ_h_globaldata"]
# μ_h_globaldata = access_survey_globaldata["μ_h_globaldata"]
# γ_globaldata = access_survey_globaldata["γ_globaldata"]

# # Pre-process data to be in required form for model
# # emplogit_ρ_h_globaldata = emplogit.(ρ_h_globaldata) # FOR OLD BV INSPIRED MODEL
# emplogit_ρ_h_globaldata = emplogit.((ρ_h_globaldata .+ 1)./2) # FOR NEW ACCESS MODEL

# # Construct PPL models and do MCMC regression
# model_ρ = model_prop_h_nonets(emplogit_ρ_h_globaldata, γ_globaldata)
# model_μ = model_prop_h_meannets(μ_h_globaldata, γ_globaldata)

# ρ_h_chain = []
# μ_h_chain = []

# if n_chains > 1
#     ρ_h_chain = sample(model_ρ, NUTS(), MCMCThreads(), iterations, n_chains; progress = true, discard_initial = burn_in)   
#     μ_h_chain = sample(model_μ, NUTS(), MCMCThreads(), iterations, n_chains; progress = true, discard_initial = burn_in)
# else
#     ρ_h_chain = sample(model_ρ, NUTS(), iterations; discard_initial = burn_in)   
#     μ_h_chain = sample(model_μ, NUTS(), iterations; discard_initial = burn_in)
# end


# # Convert MCMC Chain to DataFrame for storage




# # Save data

# # Make filepath if it doesn't already exist
# mkpath(chain_output_dir)

# chain_output_filepath = chain_output_dir*"netaccesschains.jld2"
# jldsave(chain_output_filepath;
#             ρ_chain_df, μ_chain_df)
# println("File saved at: "*chain_output_filepath)




# Perform regression
bayes_access(access_survey_globaldata)
println("Net access regression complete.")

