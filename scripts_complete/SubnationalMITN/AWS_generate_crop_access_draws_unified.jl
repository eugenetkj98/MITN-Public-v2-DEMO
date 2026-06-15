"""
Author: Eugene Tan
Date Created: 21/5/2026
Last Updated: 25/5/2026
AWS version of the subnational MITN posterior draws code to be run using batch.
This version is a test version that extends DIC inference of monthly temporal disaggregation weights to subnational level
"""

# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts/read_toml.jl")

# %% Import Public Packages
using JLD2
using DataFrames
using ProgressBars
using LinearAlgebra
using StatsBase
using CSV

# %% Import custom packages
using DateConversions
using NetCropModel
using NetAccessModel
using NetAccessPrediction

##############################################
# %% GLOBAL SETTINGS (NOT COUNTRY DEPENDENT)
##############################################
# %% Define paths
dataset_dir = OUTPUT_DATAPREP_DIR#RAW_SUBNAT_DATASET_DIR#RAW_DATASET_DIR#RAW_SUBNAT_DATASET_DIR
subnat_reg_dir = OUTPUT_REGRESSIONS_DIR*"subnational/"
nat_access_ext_dir = OUTPUT_EXTRACTIONS_DIR*"access/pred_data/"
nat_access_reg_dir = OUTPUT_REGRESSIONS_DIR*"access/"
save_dir = OUTPUT_DRAWS_DIR*"subnational/"

# %% Sampling settings
n_samples = SUBNAT_CROP_ACCESS_N_DRAWS

# %% Year bounds
REG_YEAR_START_NAT = YEAR_NAT_START # Start year for national model
REG_YEAR_START = YEAR_SUBNAT_TRANS#YEAR_NAT_START#YEAR_SUBNAT_TRANS # Start year for subnational model
REG_YEAR_END = YEAR_NAT_END

##############################################
# %% BATCH RUN CODE BLOCK TO CALCULATE POSTERIOR DRAWS
##############################################
# %% Perform draws and save outputs. Filter out unwanted countries
exclusion_ISOs = EXCLUSION_ISOS
ISO = ARGS[1]

# %%
if ISO ∈ exclusion_ISOs
    println("$(ISO) is on exclusion list. Skipping draws.")
    flush(stdout)
else
    ##############################################
    # %% COUNTRY SPECIFIC SETTINGS
    ##############################################
    println("Currently drawing subnational posteriors for $(ISO)...")

    ##############################################
    # %% COUNTRY SPECIFIC SETTINGS
    ##############################################
    # %% Data filenames
    # Subnational Crop Regression filename
    subnat_reg_filename = "$(ISO)_SUBNAT_NETCROP_$(REG_YEAR_START_NAT)_$(REG_YEAR_START)_$(REG_YEAR_END)_regression.jld2"

    # %% Access Model MCMC Chain
    net_access_input_dict_filename = "$(REG_YEAR_START_NAT)_$(REG_YEAR_END)/$(ISO)_$(REG_YEAR_START_NAT)_$(REG_YEAR_END)_accessextract.jld2"
    net_access_chain_filename = "netaccesschains.jld2"

    ##############################################
    # %% Open relevant datasets
    ##############################################
    # Subnational Crop Regression Posterior Data
    subnat_reg_data = JLD2.load(subnat_reg_dir*subnat_reg_filename)

    # Access Model data
    net_access_input_dict = JLD2.load(nat_access_ext_dir*net_access_input_dict_filename)
    net_access_chain = JLD2.load(nat_access_reg_dir*net_access_chain_filename)
    
    # Household Survey Data
    nat_npc_monthly = CSV.read(OUTPUT_DATAPREP_DIR*HOUSEHOLD_NAT_SUMMARY_DATA_FILENAME, DataFrame)
    subnat_npc_monthly = CSV.read(OUTPUT_DATAPREP_DIR*HOUSEHOLD_SUBNAT_SUMMARY_DATA_FILENAME, DataFrame)

    ##############################################
    # %% Calculate relevant loop bounds (TIME INDEX)
    ##############################################

    # %% Get metadata
    # List of admin1 names
    admin1_names = subnat_reg_data["admin1_names"]
    n_admin1 = length(admin1_names)
    admin1_areaids = [subnat_reg_data["admin1_outputs"][i]["area_id"] for i in 1:n_admin1]

    # %% Calculate indexing bounds
    YEAR_START_NAT = REG_YEAR_START#subnat_reg_data["YEAR_START_NAT"]
    YEAR_START = YEAR_SUBNAT_TRANS #subnat_reg_data["YEAR_START"]
    YEAR_END = YEAR_NAT_END #subnat_reg_data["YEAR_END"]

    YEARS_ANNUAL = Vector(YEAR_START:1:(YEAR_END))
    MONTHS_MONTHLY = Vector(1:(YEAR_END-YEAR_START+1)*12)
    FULL_MONTHS_MONTHLY = Vector(1:(YEAR_END-YEAR_START_NAT+1)*12)

    # %% Get required dimension sizes for sampling posterior and adjusted estimates
    n_admin1 = length(admin1_names)
    n_months = length(FULL_MONTHS_MONTHLY)
    n_years = length(YEARS_ANNUAL)
    n_net_types = length(subnat_reg_data["admin1_outputs"][1]["NET_NAMES"])

    ##############################################
    # %% Load required net access posteriors
    ##############################################
    # Import National Access model parameters
    ρ_chain_df = net_access_chain["ρ_chain_df"]
    μ_chain_df = net_access_chain["μ_chain_df"]
    p_h = mean(net_access_input_dict["p_h_aggregated"], dims = 1)[:]

    ##############################################
    # %% SECTION 0: CREATE STORAGE VARIABLES FOR POSTERIOR DRAWS
    ##############################################
    FULL_POPULATION_ANNUAL = Array{Float64}(undef, n_admin1, n_years)
    FULL_POPULATION_MONTHLY = Array{Float64}(undef, n_admin1, n_months)
    FULL_DISTRIBUTION_ANNUAL_BYNET = Array{Float64}(undef, n_admin1, n_years, n_net_types)
    FULL_DISTRIBUTION_MONTHLY_BYNET = Array{Float64}(undef, n_admin1, n_months, n_net_types)
    Γ_MONTHLY_BYNET_samples = Array{Float64}(undef, n_admin1, n_samples, n_months, n_net_types)
    Γ_MONTHLY_TOTAL_samples = Array{Float64}(undef, n_admin1, n_samples, n_months)
    A_BYNET_samples = Array{Float16}(undef, n_admin1, n_samples, n_months, n_months, n_net_types)
    A_TOTAL_samples = Array{Float16}(undef, n_admin1, n_samples, n_months, n_months)
    λ_MONTHLY_ACCESS_samples = Array{Float64}(undef, n_admin1, n_samples, n_months)
    MONTHLY_WEIGHTS = Array{Float64}(undef, n_admin1, n_months)

    # %% Storage variable for results
    admin1_outputs_full = Vector{Dict}(undef, n_admin1)

    ##############################################
    # %% SECTION 1: COMPILE SURVEY DATA FOR INCLUDING IN FINAL SAVE FILE
    ##############################################
    NAT_NPC_MONTHLY = missings(Float64, n_months)
    NAT_NPC_STD_MONTHLY = missings(Float64, n_months)
    SUBNAT_NPC_MONTHLY = missings(Float64, n_admin1, n_months)
    SUBNAT_NPC_STD_MONTHLY = missings(Float64, n_admin1, n_months)

    # Extract relevant data from household surveys
    filt_nat_npc_monthly = nat_npc_monthly[(nat_npc_monthly.ISO .== ISO) .&
                                            (nat_npc_monthly.year .>= YEAR_START_NAT) .&
                                            (nat_npc_monthly.year .<= YEAR_END), :]

    for row_i in 1:size(filt_nat_npc_monthly)[1]
        month_val = filt_nat_npc_monthly[row_i,"month"]
        year_val = filt_nat_npc_monthly[row_i,"year"]
        monthidx = monthyear_to_monthidx(month_val, year_val, YEAR_START = YEAR_START_NAT)

        μ_est = filt_nat_npc_monthly[row_i,"NPC_mean"]
        σ_est = filt_nat_npc_monthly[row_i,"NPC_adj_se"]
        if (σ_est < μ_est) && σ_est>0
            NAT_NPC_MONTHLY[monthidx] = filt_nat_npc_monthly[row_i,"NPC_mean"]
            NAT_NPC_STD_MONTHLY[monthidx] = filt_nat_npc_monthly[row_i,"NPC_adj_se"]
        end
    end

    for admin1_name_i in 1:n_admin1

        # Extract relevant data from household surveys
        area_id = subnat_reg_data["admin1_outputs"][admin1_name_i]["area_id"]
        filt_subnat_npc_monthly = subnat_npc_monthly[(subnat_npc_monthly.ISO .== ISO) .&
                                        (subnat_npc_monthly.area_id .== area_id) .&
                                        (subnat_npc_monthly.year .>= YEAR_START_NAT) .&
                                        (subnat_npc_monthly.year .<= YEAR_END), :]
        
        for row_i in 1:size(filt_subnat_npc_monthly)[1]
            month_val = filt_subnat_npc_monthly[row_i,"month"]
            year_val = filt_subnat_npc_monthly[row_i,"year"]
            monthidx = monthyear_to_monthidx(month_val, year_val, YEAR_START = YEAR_START_NAT)
            μ_est = filt_subnat_npc_monthly[row_i,"NPC_mean"]
            σ_est = filt_subnat_npc_monthly[row_i,"NPC_adj_se"]
            if (σ_est < μ_est) && σ_est>0
                SUBNAT_NPC_MONTHLY[admin1_name_i,monthidx] = filt_subnat_npc_monthly[row_i,"NPC_mean"]
                SUBNAT_NPC_STD_MONTHLY[admin1_name_i,monthidx] = filt_subnat_npc_monthly[row_i,"NPC_adj_se"]
            end
        end
    end
    
    ##############################################
    # %% SECTION 2: SUBNATIONAL DRAWS FOR ADMIN 1
    ##############################################
        
    for admin1_i in 1:n_admin1
        
        println("Performing posterior draws ($(n_samples) samples), for Admin 1 region $(admin1_i) of $(n_admin1)")
        ##############################################
        # %% SECTION 2.0: LOAD REQUIRED METADATA
        ##############################################

        # Load all required data
        area_id = subnat_reg_data["admin1_outputs"][admin1_i]["area_id"]
        POPULATION_ANNUAL = subnat_reg_data["admin1_outputs"][admin1_i]["FULL_POPULATION_ANNUAL"][1:end-1]
        POPULATION_MONTHLY = subnat_reg_data["admin1_outputs"][admin1_i]["FULL_POPULATION_MONTHLY"]
        ADJ_DISTRIBUTION_ANNUAL_BYNET = subnat_reg_data["admin1_outputs"][admin1_i]["ADJ_DISTRIBUTION_ANNUAL_BYNET"]
        DISTRIBUTION_MONTHLY_BYNET = subnat_reg_data["admin1_outputs"][admin1_i]["DISTRIBUTION_MONTHLY_BYNET"]
        monthly_p = subnat_reg_data["admin1_outputs"][admin1_i]["monthly_p"]
        θ_chain = subnat_reg_data["admin1_outputs"][admin1_i]["θ_chain"]
        σ_chain = subnat_reg_data["admin1_outputs"][admin1_i]["σ_chain"]
        κ_chain = subnat_reg_data["admin1_outputs"][admin1_i]["κ_chain"]
        τ_chain = subnat_reg_data["admin1_outputs"][admin1_i]["τ_chain"]

        # Save Monthly Disaggregation Weights
        MONTHLY_WEIGHTS[admin1_i,:] = copy(monthly_p)

        # Save Population values
        FULL_POPULATION_ANNUAL[admin1_i,:] = copy(POPULATION_ANNUAL)
        FULL_POPULATION_MONTHLY[admin1_i,:] = copy(POPULATION_MONTHLY)

        # Save distribution volumes
        FULL_DISTRIBUTION_ANNUAL_BYNET[admin1_i,:,:] = copy(ADJ_DISTRIBUTION_ANNUAL_BYNET)
        FULL_DISTRIBUTION_MONTHLY_BYNET[admin1_i,:,:] = copy(DISTRIBUTION_MONTHLY_BYNET)

        ##############################################
        # %% SECTION 2.1: POSTERIOR NET CROP
        ##############################################

        # Do posterior draws of net crop
        for i in 1:n_samples
            idx = rand(1:size(κ_chain)[1])
            θ_draw = θ_chain[idx]
            σ_draw = σ_chain[idx]
            τ_draw = τ_chain[idx,:]
            κ_draw = κ_chain[idx,:]
            Γ_MONTHLY_BYNET_samples[admin1_i,i,:,:], A_BYNET_samples[admin1_i,i,:,:,:] = subnat_model_evolve_forward(
                                                                                                            ADJ_DISTRIBUTION_ANNUAL_BYNET,
                                                                                                            τ_draw, κ_draw;
                                                                                                            θ = θ_draw, σ = σ_draw,t_cutoff = SUBNAT_T_CUTOFF,
                                                                                                            monthly_p = monthly_p,return_age = true)
                                                                    
            Γ_MONTHLY_TOTAL_samples[admin1_i,i,:] = sum(Γ_MONTHLY_BYNET_samples[admin1_i,i,:,:], dims = 2)[:]
            A_TOTAL_samples[admin1_i,i,:,:] = sum(A_BYNET_samples[admin1_i,i,:,:,:], dims = 3)[:,:,1]
        end

        ##############################################
        # %% SECTION 2.2: POSTERIOR NET ACCESS
        ##############################################

        λ_MONTHLY_ACCESS_samples[admin1_i,:,:] = sample_net_access(ρ_chain_df, μ_chain_df, p_h,
                                                                    POPULATION_MONTHLY, Γ_MONTHLY_TOTAL_samples[admin1_i,:,:];
                                                                    n_max = 20)

        ##############################################
        # %% SECTION 2.3: Construct Dictionary Outputs
        ##############################################
        admin1_output_full = Dict(   "area_id" => area_id,
                                        "admin1_name" => admin1_names[admin1_i],
                                
                                "Γ_MONTHLY_BYNET_samples" => Γ_MONTHLY_BYNET_samples[admin1_i,:,:,:],
                                "Γ_MONTHLY_TOTAL_samples" => Γ_MONTHLY_TOTAL_samples[admin1_i,:,:],
                                "Γ_MONTHLY_BYNET_mean" => mean(Γ_MONTHLY_BYNET_samples[admin1_i,:,:,:], dims = 1)[1,:,:],
                                "Γ_MONTHLY_TOTAL_mean" => mean(Γ_MONTHLY_TOTAL_samples[admin1_i,:,:], dims = 1)[:],
                                "NPC_MONTHLY_BYNET_samples" => Γ_MONTHLY_BYNET_samples[admin1_i,:,:,:]./repeat(POPULATION_MONTHLY', n_samples,1,n_net_types),
                                "NPC_MONTHLY_BYNET_mean" => mean(Γ_MONTHLY_BYNET_samples[admin1_i,:,:,:]./repeat(POPULATION_MONTHLY', n_samples,1,n_net_types), dims = 1)[1,:,:],
                                "NPC_MONTHLY_TOTAL_samples" => Γ_MONTHLY_TOTAL_samples[admin1_i,:,:]./repeat(POPULATION_MONTHLY',n_samples),
                                "NPC_MONTHLY_TOTAL_mean" => mean(Γ_MONTHLY_TOTAL_samples[admin1_i,:,:], dims = 1)[:]./POPULATION_MONTHLY,
                                "COMBINED_A_BYNET_samples" => A_BYNET_samples[admin1_i,:,:,:,:],
                                "COMBINED_A_BYNET_mean" => mean(A_BYNET_samples[admin1_i,:,:,:,:], dims = 1)[1,:,:,:],
                                "COMBINED_A_TOTAL_samples" => sum(A_BYNET_samples[admin1_i,:,:,:,:], dims = 4)[:,:,:,1],
                                "COMBINED_A_TOTAL_mean" => mean(sum(A_BYNET_samples[admin1_i,:,:,:,:], dims = 4)[:,:,:,1], dims = 1)[1,:,:],
                                "λ_MONTHLY_ACCESS_samples" => λ_MONTHLY_ACCESS_samples[admin1_i,:,:],
                                "λ_MONTHLY_ACCESS_mean" => mean(λ_MONTHLY_ACCESS_samples[admin1_i,:,:], dims = 1)[:],
                                "NAT_NPC_MONTHLY" => NAT_NPC_MONTHLY,
                                "NAT_NPC_STD_MONTHLY" => NAT_NPC_STD_MONTHLY,
                                "SUBNAT_NPC_MONTHLY" => SUBNAT_NPC_MONTHLY[admin1_i,:],
                                "SUBNAT_NPC_STD_MONTHLY" => SUBNAT_NPC_STD_MONTHLY[admin1_i,:]
                                )
        admin1_outputs_full[admin1_i] = copy(admin1_output_full)
    end

    ##############################
    # %% Save outputs
    ##############################
    mkpath(save_dir)
    jldsave(save_dir*"$(ISO)_SUBNAT_draws_full.jld2";
                    YEAR_START_NAT, YEAR_START, YEAR_END,
                    admin1_outputs_full,
                    admin1_names,
                    FULL_POPULATION_ANNUAL,
                    FULL_POPULATION_MONTHLY,
                    FULL_DISTRIBUTION_ANNUAL_BYNET,
                    FULL_DISTRIBUTION_MONTHLY_BYNET,
                    Γ_MONTHLY_BYNET_samples,
                    Γ_MONTHLY_TOTAL_samples,
                    A_BYNET_samples,
                    A_TOTAL_samples,
                    λ_MONTHLY_ACCESS_samples,
                    MONTHLY_WEIGHTS)          

    println("Saved posterior draws successfully at $(save_dir*"$(ISO)_SUBNAT_draws_full.jld2")")
end