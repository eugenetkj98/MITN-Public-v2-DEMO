"""
Author: Eugene Tan
Date Created: 21/11/2025
Last Updated: 21/11/2025
Calculate penalised ITN rasters using MalariaODE model and pregenerated lookup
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
using JLD2

# Custom packages
using DateConversions

# %% Read input parameters
year = parse(Int, ARGS[1])
month = parse(Int, ARGS[2])

##################################
# %% Grab models from Nash et al. 2021 for converting bioefficacy to killing and deterrence rates
##################################
bioassay_to_killing(bioassay_death; β = 3.57, α = 0.7) = (1/(1+exp(-β*(bioassay_death - α))))
killing_to_deterrence(η_k; δ_1 = 0.36, δ_2 = 0.49, δ_3 = 2.57) = δ_1*(exp(δ_2*(1-exp(δ_3*(1-η_k)))/δ_3))

η_k_new = bioassay_to_killing(1)
η_d_new = killing_to_deterrence(η_k_new)

##################################
# %% Load Lookup Matrix
##################################
lookup_dict = JLD2.load(OUTPUT_DIR*"EIR_lookup_matrix.jld2")
EIR_mat = lookup_dict["EIR_mat"]
ξ_vals = lookup_dict["ξ_vals"]
η_d_vals = lookup_dict["η_d_vals"]
η_k_vals = lookup_dict["η_k_vals"]

##################################
# %% Define Function to calculate effective use
##################################
function lookup_eff_use(ξ, η_d, η_k, EIR_mat, ξ_vals, η_d_vals, η_k_vals; η_d_new = η_d_new, η_k_new = η_k_new)
    # Calculate reduced theoretical EIR
    i = argmin(abs.(ξ_vals .- ξ))
    j = argmin(abs.(η_d_vals .- η_d))
    k = argmin(abs.(η_k_vals .- η_k))
    EIR_reduced = EIR_mat[i,j,k]

    # Identify equivalent use rate that yields same EIR
    j_new = argmin(abs.(η_d_vals .- η_d_new))
    k_new = argmin(abs.(η_k_vals .- η_k_new))
    i_new = argmin(abs.(EIR_mat[:,j_new,k_new] .- EIR_reduced))
    ξ_eff = ξ_vals[i_new]

    return ξ_eff
end

##################################
# %% Scenario 1: Load Rasters to Analyse and Save (full IR and age demography)
##################################

month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end
n_samples = INLA_UNCERTAINTY_N_SAMPLES

η_d_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario1_full/eta_deterrence_$(year)_$(month_str)_mean.tif"), missingval = NaN)
η_k_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario1_full/eta_killing_$(year)_$(month_str)_mean.tif"), missingval = NaN)

for sample_i in ProgressBar(1:n_samples)
    use_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"final_use/posterior_samples/use_$(year)_$(month_str)_sample_$(sample_i).tif"), missingval = NaN)

    ##################################
    # %% Construct penalised effective use rasters
    ##################################
    effective_use_raster = copy(use_raster)

    nonnanidxs = findall(.!isnan.(effective_use_raster))

    for idx in nonnanidxs

        ξ = use_raster[idx]
        η_d = η_d_raster[idx]
        η_k = η_k_raster[idx]

        effective_use_raster[idx] = lookup_eff_use(ξ, η_d, η_k, EIR_mat, ξ_vals, η_d_vals, η_k_vals)
    end

    mkpath(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario1_full/posterior_samples/")
    write(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario1_full/posterior_samples/eff_use_$(year)_$(month_str)_sample_$(sample_i).tif", effective_use_raster, force = true, source = :gdal,driver = "GTiff")
end

##################################
# %% Scenario 2: Load Rasters to Analyse and Save (no IR, full age demography)
##################################

month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end
n_samples = INLA_UNCERTAINTY_N_SAMPLES

η_d_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario2_noIR/eta_deterrence_$(year)_$(month_str)_mean.tif"), missingval = NaN)
η_k_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario2_noIR/eta_killing_$(year)_$(month_str)_mean.tif"), missingval = NaN)

for sample_i in ProgressBar(1:n_samples)
    use_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"final_use/posterior_samples/use_$(year)_$(month_str)_sample_$(sample_i).tif"), missingval = NaN)

    ##################################
    # %% Construct penalised effective use rasters
    ##################################
    effective_use_raster = copy(use_raster)

    nonnanidxs = findall(.!isnan.(effective_use_raster))

    for idx in nonnanidxs

        ξ = use_raster[idx]
        η_d = η_d_raster[idx]
        η_k = η_k_raster[idx]

        effective_use_raster[idx] = lookup_eff_use(ξ, η_d, η_k, EIR_mat, ξ_vals, η_d_vals, η_k_vals)
    end

    mkpath(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario2_noIR/posterior_samples/")
    write(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario2_noIR/posterior_samples/eff_use_$(year)_$(month_str)_sample_$(sample_i).tif", effective_use_raster, force = true, source = :gdal,driver = "GTiff")
end

##################################
# %% Scenario 3: Load Rasters to Analyse and Save (full IR, restricted max age demography)
##################################

month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end

n_samples = INLA_UNCERTAINTY_N_SAMPLES


for MAX_AGE_MONTHS in [24,18,12,6]
    η_d_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/eta_deterrence_$(year)_$(month_str)_mean.tif"), missingval = NaN)
    η_k_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/eta_killing_$(year)_$(month_str)_mean.tif"), missingval = NaN)

    for sample_i in ProgressBar(1:n_samples)
        use_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"final_use/posterior_samples/use_$(year)_$(month_str)_sample_$(sample_i).tif"), missingval = NaN)

        ##################################
        # %% Construct penalised effective use rasters
        ##################################
        effective_use_raster = copy(use_raster)

        nonnanidxs = findall(.!isnan.(effective_use_raster))

        for idx in nonnanidxs

            ξ = use_raster[idx]
            η_d = η_d_raster[idx]
            η_k = η_k_raster[idx]

            effective_use_raster[idx] = lookup_eff_use(ξ, η_d, η_k, EIR_mat, ξ_vals, η_d_vals, η_k_vals)
        end

        mkpath(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/posterior_samples/")
        write(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/posterior_samples/eff_use_$(year)_$(month_str)_sample_$(sample_i).tif", effective_use_raster, force = true, source = :gdal,driver = "GTiff")
    end
end

##################################
# %% Scenario 4: Load Rasters to Analyse and Save (full IR and age demography, but no next Gen nets)
##################################

month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end
n_samples = INLA_UNCERTAINTY_N_SAMPLES

η_d_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario4_noNextGen/eta_deterrence_$(year)_$(month_str)_mean.tif"), missingval = NaN)
η_k_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario4_noNextGen/eta_killing_$(year)_$(month_str)_mean.tif"), missingval = NaN)

for sample_i in ProgressBar(1:n_samples)
    use_raster = replace_missing(Raster(OUTPUT_RASTERS_DIR*"final_use/posterior_samples/use_$(year)_$(month_str)_sample_$(sample_i).tif"), missingval = NaN)

    ##################################
    # %% Construct penalised effective use rasters
    ##################################
    effective_use_raster = copy(use_raster)

    nonnanidxs = findall(.!isnan.(effective_use_raster))

    for idx in nonnanidxs

        ξ = use_raster[idx]
        η_d = η_d_raster[idx]
        η_k = η_k_raster[idx]

        effective_use_raster[idx] = lookup_eff_use(ξ, η_d, η_k, EIR_mat, ξ_vals, η_d_vals, η_k_vals)
    end

    mkpath(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario4_noNextGen/posterior_samples/")
    write(OUTPUT_RASTERS_DIR*"efficacy/effective_use/scenario4_noNextGen/posterior_samples/eff_use_$(year)_$(month_str)_sample_$(sample_i).tif", effective_use_raster, force = true, source = :gdal,driver = "GTiff")
end
