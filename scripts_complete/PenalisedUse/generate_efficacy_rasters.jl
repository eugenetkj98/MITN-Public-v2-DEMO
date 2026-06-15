"""
Author: Eugene Tan
Date Created: 21/11/2025
Last Updated: 21/11/2025
Calculate rasters (at subnational region resolution) for itn efficacy parameters of deterrence and killing rate accounting for:
- Net Age
- Net Type
- Insecticide Resistance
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
using Shapefile
using GeoInterface
using GeoIO
using StatsBase
using ArchGDAL

# Custom packages
using DateConversions

# %% Read input parameters
year = parse(Int, ARGS[1])
month = parse(Int, ARGS[2])

#####################################
# %% Bioefficacy and conversion models definition
#####################################

# Simple fitted bioefficacy model from longitudinal studies
f_bioefficacy(t; b = 2.45, k = 3.8) = exp(-(t/b)^k)

# %% Grab models from Nash et al. 2021 for converting bioefficacy to killing and deterrence rates
bioassay_to_killing(bioassay_death; β = 3.57, α = 0.7) = (1/(1+exp(-β*(bioassay_death - α))))
killing_to_deterrence(η_k; δ_1 = 0.36, δ_2 = 0.49, δ_3 = 2.57) = δ_1*(exp(δ_2*(1-exp(δ_3*(1-η_k)))/δ_3))

#####################################
# %% Load Net Demography Data
#####################################
age_breakdown_data = CSV.read(OUTPUT_DIR*"coverage_timeseries/agebreakdown_multitype_timeseries.csv", DataFrame)
type_breakdown_data = CSV.read(OUTPUT_DIR*"coverage_timeseries/netcrop_multitype_timeseries.csv", DataFrame)

#####################################
# %% Load Shapefile data
#####################################
admin1_shapes_geoIO = GeoIO.load(ADMIN1_SHAPEFILE)

#####################################
# %% Get Admin1 Metadata
#####################################
admin1_ids = unique(age_breakdown_data.admin1_id)

#####################################
# %% Get base raster with required resolution to build from
#####################################
raster_base = replace_missing(Raster(OUTPUT_RASTERS_DIR*"inla_logmodel_npc/NPC_RATIO_logmodel_$(2000)_sample_1.tif"), missingval = NaN)

#####################################
# %% Load VAP susceptibility raster and linearly interpolate for monthly resolution
#####################################
susceptibility_raster_1 = Raster(RAW_DATASET_DIR*"VAP_susceptibility/ir_$(year)_susceptibility.tif")
susceptibility_raster_2 = Raster(RAW_DATASET_DIR*"VAP_susceptibility/ir_$(year+1)_susceptibility.tif")
susceptibility_raster = replace_missing(susceptibility_raster_1.*(1 - (month-1)/12) .+ susceptibility_raster_2.*((month-1)/12), missingval = NaN)

#####################################
# %% Scenario 1: Construct raster piece for each admin1_id (Includes age and IR)
#####################################
admin1_η_k_rasters_collection = []
admin1_η_d_rasters_collection = []

for admin1_id_i in ProgressBar(1:length(admin1_ids))
    admin1_id = admin1_ids[admin1_id_i]

    # Get SNF Demography data slice
    filt_age_breakdown = age_breakdown_data[(age_breakdown_data.admin1_id .== admin1_id) .&& 
                                            (age_breakdown_data.year .== year) .&&
                                            (age_breakdown_data.month .== month),:]
    filt_type_breakdown = type_breakdown_data[(type_breakdown_data.admin1_id .== admin1_id) .&& 
                                            (type_breakdown_data.year .== year) .&&
                                            (type_breakdown_data.month .== month),:]
    net_types = filt_age_breakdown.NET_TYPE

    # Calculate bioefficacy and distribution/composition vectors from data
    bioefficacy_age_vector = f_bioefficacy.(parse.(Float64,names(filt_age_breakdown)[10:end])./12) # Bioefficacy for each potential age bin
    type_composition = Vector(filt_type_breakdown[1,net_types])./filt_type_breakdown[1,"Total Nets"] # Composition of net crop by type
    bioefficacy_demography_dist = Matrix(filt_age_breakdown[:,string.(0:length(bioefficacy_age_vector)-1)]).*repeat(type_composition, 1,length(bioefficacy_age_vector)) # Joint distribution of net crop by age and type

    # Get susceptibility raster slice based on admin1 geometry
    admin1_geometry = admin1_shapes_geoIO[admin1_shapes_geoIO.ID_1 .== admin1_id,:geometry]
    admin1_raster_base = Rasters.trim(mask(raster_base, with = admin1_geometry); pad=0)
    admin1_susceptibility_raster = resample(Rasters.trim(mask(susceptibility_raster, with = admin1_geometry); pad=0), to = admin1_raster_base)

    ### Storage variables
    admin1_η_k = copy(admin1_raster_base)
    admin1_η_d = copy(admin1_raster_base)

    ### Calculate fallback value of IR susceptibility in case raster base and VAP IR raster mismatch
    IR_nonnanidxs = findall(.!isnan.(admin1_susceptibility_raster))
    mean_susceptibility = mean(admin1_susceptibility_raster[IR_nonnanidxs])

    ### Loop across all pixels that are not missing
    nonnanidxs = findall(.!isnan.(admin1_η_k))

    for idx in nonnanidxs
        # Temporary storage variable to calculate η_k and η_d for each age-type bin
        η_k_matrix = zeros(length(net_types), length(bioefficacy_age_vector))
        η_d_matrix = zeros(length(net_types), length(bioefficacy_age_vector))

        # Calculate η_k and η_d for each age-type bin
        for net_type_i in 1:length(net_types)
            # Breakdown susceptibility by net type
            if (net_types[net_type_i] == "cITN") || (net_types[net_type_i] == "LLIN") # Assume cITN have no efficacy
            #     IR_susceptibility = 0
            # elseif net_types[net_type_i] == "LLIN" # Assume LLIN are affected by IR
                IR_susceptibility = Float64(admin1_susceptibility_raster[idx])
                if isnan(IR_susceptibility)
                    IR_susceptibility = mean_susceptibility
                end
            else
                IR_susceptibility = 1 # Assume PBO and DAI are not affected by IR
            end

            η_k_matrix[net_type_i,:] = bioassay_to_killing.(IR_susceptibility.*bioefficacy_age_vector)
            η_d_matrix[net_type_i,:] = killing_to_deterrence.(η_k_matrix[net_type_i,:])
        end

        # Calculated weighted average for pixel
        admin1_η_k[idx] = sum(bioefficacy_demography_dist.*η_k_matrix)
        admin1_η_d[idx] = sum(bioefficacy_demography_dist.*η_d_matrix)
    end
    
    push!(admin1_η_k_rasters_collection, admin1_η_k)
    push!(admin1_η_d_rasters_collection, admin1_η_d)
end

# %% Combine rasters together and save
η_k_raster = resample(mosaic(first, admin1_η_k_rasters_collection..., atol = 0.01), to = raster_base)
η_d_raster = resample(mosaic(first, admin1_η_d_rasters_collection..., atol = 0.01), to = raster_base)

month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end

mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario1_full/")
mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario1_full/")
write(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario1_full/eta_killing_$(year)_$(month_str)_mean.tif", η_k_raster, force = true, source = :gdal,driver = "GTiff")
println("Saved η_k raster")
write(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario1_full/eta_deterrence_$(year)_$(month_str)_mean.tif", η_d_raster, force = true, source = :gdal,driver = "GTiff")
println("Saved η_d raster")


#####################################
# %% Scenario 2: Construct raster piece for each admin1_id (Includes age, excludes IR)
#####################################
admin1_η_k_rasters_collection_noIR = []
admin1_η_d_rasters_collection_noIR = []

for admin1_id_i in ProgressBar(1:length(admin1_ids))
    admin1_id = admin1_ids[admin1_id_i]

    # Get SNF Demography data slice
    filt_age_breakdown = age_breakdown_data[(age_breakdown_data.admin1_id .== admin1_id) .&& 
                                            (age_breakdown_data.year .== year) .&&
                                            (age_breakdown_data.month .== month),:]
    filt_type_breakdown = type_breakdown_data[(type_breakdown_data.admin1_id .== admin1_id) .&& 
                                            (type_breakdown_data.year .== year) .&&
                                            (type_breakdown_data.month .== month),:]
    net_types = filt_age_breakdown.NET_TYPE

    # Calculate bioefficacy and distribution/composition vectors from data
    bioefficacy_age_vector = f_bioefficacy.(parse.(Float64,names(filt_age_breakdown)[10:end])./12) # Bioefficacy for each potential age bin
    type_composition = Vector(filt_type_breakdown[1,net_types])./filt_type_breakdown[1,"Total Nets"] # Composition of net crop by type
    bioefficacy_demography_dist = Matrix(filt_age_breakdown[:,string.(0:length(bioefficacy_age_vector)-1)]).*repeat(type_composition, 1,length(bioefficacy_age_vector)) # Joint distribution of net crop by age and type

    # Get susceptibility raster slice based on admin1 geometry
    admin1_geometry = admin1_shapes_geoIO[admin1_shapes_geoIO.ID_1 .== admin1_id,:geometry]
    admin1_raster_base = Rasters.trim(mask(raster_base, with = admin1_geometry); pad=0)
    admin1_susceptibility_raster = resample(Rasters.trim(mask(susceptibility_raster, with = admin1_geometry); pad=0), to = admin1_raster_base)

    ### Storage variables
    admin1_η_k = copy(admin1_raster_base)
    admin1_η_d = copy(admin1_raster_base)

    ### Calculate fallback value of IR susceptibility in case raster base and VAP IR raster mismatch
    IR_nonnanidxs = findall(.!isnan.(admin1_susceptibility_raster))
    mean_susceptibility = mean(admin1_susceptibility_raster[IR_nonnanidxs])

    ### Loop across all pixels that are not missing
    nonnanidxs = findall(.!isnan.(admin1_η_k))

    for idx in nonnanidxs
        # Temporary storage variable to calculate η_k and η_d for each age-type bin
        η_k_matrix = zeros(length(net_types), length(bioefficacy_age_vector))
        η_d_matrix = zeros(length(net_types), length(bioefficacy_age_vector))

        # Calculate η_k and η_d for each age-type bin
        for net_type_i in 1:length(net_types)
            # Scenario assumes no IR, so susceptibility is maximum
            IR_susceptibility = 1

            η_k_matrix[net_type_i,:] = bioassay_to_killing.(IR_susceptibility.*bioefficacy_age_vector)
            η_d_matrix[net_type_i,:] = killing_to_deterrence.(η_k_matrix[net_type_i,:])
        end

        # Calculated weighted average for pixel
        admin1_η_k[idx] = sum(bioefficacy_demography_dist.*η_k_matrix)
        admin1_η_d[idx] = sum(bioefficacy_demography_dist.*η_d_matrix)
    end
    
    push!(admin1_η_k_rasters_collection_noIR, admin1_η_k)
    push!(admin1_η_d_rasters_collection_noIR, admin1_η_d)
end

# %% Combine rasters together and save
η_k_raster_noIR = resample(mosaic(first, admin1_η_k_rasters_collection_noIR..., atol = 0.01), to = raster_base)
η_d_raster_noIR = resample(mosaic(first, admin1_η_d_rasters_collection_noIR..., atol = 0.01), to = raster_base)

month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end

mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario2_noIR/")
mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario2_noIR/")
write(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario2_noIR/eta_killing_$(year)_$(month_str)_mean.tif", η_k_raster_noIR, force = true, source = :gdal,driver = "GTiff")
println("Saved η_k raster")
write(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario2_noIR/eta_deterrence_$(year)_$(month_str)_mean.tif", η_d_raster_noIR, force = true, source = :gdal,driver = "GTiff")
println("Saved η_d raster")

#####################################
# %% Scenario 3: Construct raster piece for each admin1_id (With alternative age demographies where max net age is capped)
#####################################

for MAX_AGE_MONTHS in [24,18,12,6]
    admin1_η_k_rasters_collection_capAGE = []
    admin1_η_d_rasters_collection_capAGE = []
    for admin1_id_i in ProgressBar(1:length(admin1_ids))
        admin1_id = admin1_ids[admin1_id_i]

        # Get SNF Demography data slice
        filt_age_breakdown = age_breakdown_data[(age_breakdown_data.admin1_id .== admin1_id) .&& 
                                                (age_breakdown_data.year .== year) .&&
                                                (age_breakdown_data.month .== month),:]
        filt_type_breakdown = type_breakdown_data[(type_breakdown_data.admin1_id .== admin1_id) .&& 
                                                (type_breakdown_data.year .== year) .&&
                                                (type_breakdown_data.month .== month),:]
        net_types = filt_age_breakdown.NET_TYPE

        # Calculate bioefficacy and distribution/composition vectors from data
        bioefficacy_age_vector = f_bioefficacy.(parse.(Float64,names(filt_age_breakdown)[10:end])./12) # Bioefficacy for each potential age bin
        type_composition = Vector(filt_type_breakdown[1,net_types])./filt_type_breakdown[1,"Total Nets"] # Composition of net crop by type
        age_matrix_dist = Matrix(filt_age_breakdown[:,string.(0:length(bioefficacy_age_vector)-1)])

        # Adjust the age composition of net crop for scenario testing purposes
        age_matrix_dist_redist = copy(age_matrix_dist) # Copy for storage purposes
        for net_type_i in 1:size(age_matrix_dist)[1]
            old_age_prop = sum(age_matrix_dist_redist[net_type_i, (MAX_AGE_MONTHS+2):end]) # Proportion of nets above threshold
            young_age_prop = sum(age_matrix_dist_redist[net_type_i, 1:(MAX_AGE_MONTHS+1)]) # Proportion of nets below threshold
            if young_age_prop > 0 # If there are nets below the threshold, then redistribute the ones above
                redist_ratios = age_matrix_dist_redist[net_type_i, 1:(MAX_AGE_MONTHS+1)]./sum(young_age_prop)
                redist_props = redist_ratios.*old_age_prop .+ age_matrix_dist_redist[net_type_i, 1:(MAX_AGE_MONTHS+1)]

                age_matrix_dist_redist[net_type_i, 1:(MAX_AGE_MONTHS+1)] .= redist_props
                age_matrix_dist_redist[net_type_i, (MAX_AGE_MONTHS+2):end] .= 0
            else # If there are no nets below the threshold, then set all nets to be at age threshold
                age_matrix_dist_redist[net_type_i, MAX_AGE_MONTHS+1] = 1
                age_matrix_dist_redist[net_type_i, (MAX_AGE_MONTHS+2):end] .= 0
            end
        end


        # Calculate the joint distribution for bioefficacy by age and type demography
        bioefficacy_demography_dist = age_matrix_dist_redist.*repeat(type_composition, 1,length(bioefficacy_age_vector)) # Joint distribution of net crop by age and type

        # Get susceptibility raster slice based on admin1 geometry
        admin1_geometry = admin1_shapes_geoIO[admin1_shapes_geoIO.ID_1 .== admin1_id,:geometry]
        admin1_raster_base = Rasters.trim(mask(raster_base, with = admin1_geometry); pad=0)
        admin1_susceptibility_raster = resample(Rasters.trim(mask(susceptibility_raster, with = admin1_geometry); pad=0), to = admin1_raster_base)

        ### Storage variables
        admin1_η_k = copy(admin1_raster_base)
        admin1_η_d = copy(admin1_raster_base)

        ### Calculate fallback value of IR susceptibility in case raster base and VAP IR raster mismatch
        IR_nonnanidxs = findall(.!isnan.(admin1_susceptibility_raster))
        mean_susceptibility = mean(admin1_susceptibility_raster[IR_nonnanidxs])

        ### Loop across all pixels that are not missing
        nonnanidxs = findall(.!isnan.(admin1_η_k))

        for idx in nonnanidxs
            # Temporary storage variable to calculate η_k and η_d for each age-type bin
            η_k_matrix = zeros(length(net_types), length(bioefficacy_age_vector))
            η_d_matrix = zeros(length(net_types), length(bioefficacy_age_vector))

            # Calculate η_k and η_d for each age-type bin
            for net_type_i in 1:length(net_types)
                # Breakdown susceptibility by net type
                if (net_types[net_type_i] == "cITN") || (net_types[net_type_i] == "LLIN") # Assume cITN have no efficacy
                #     IR_susceptibility = 0
                # elseif net_types[net_type_i] == "LLIN" # Assume LLIN are affected by IR
                    IR_susceptibility = Float64(admin1_susceptibility_raster[idx])
                    if isnan(IR_susceptibility)
                        IR_susceptibility = mean_susceptibility
                    end
                else
                    IR_susceptibility = 1 # Assume PBO and DAI are not affected by IR
                end

                η_k_matrix[net_type_i,:] = bioassay_to_killing.(IR_susceptibility.*bioefficacy_age_vector)
                η_d_matrix[net_type_i,:] = killing_to_deterrence.(η_k_matrix[net_type_i,:])
            end

            # Calculated weighted average for pixel
            admin1_η_k[idx] = sum(bioefficacy_demography_dist.*η_k_matrix)
            admin1_η_d[idx] = sum(bioefficacy_demography_dist.*η_d_matrix)
        end
        
        push!(admin1_η_k_rasters_collection_capAGE, admin1_η_k)
        push!(admin1_η_d_rasters_collection_capAGE, admin1_η_d)
    end

    # %% Combine rasters together and save
    η_k_raster_capAGE = resample(mosaic(first, admin1_η_k_rasters_collection_capAGE..., atol = 0.01), to = raster_base)
    η_d_raster_capAGE = resample(mosaic(first, admin1_η_d_rasters_collection_capAGE..., atol = 0.01), to = raster_base)

    month_str = "$(month)"
    if month < 10
        month_str = "0$(month)"
    end

    MAX_AGE_MONTHS = 24
    raster_test = Raster(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/eta_killing_$(year)_$(month_str)_mean.tif")

    plot(raster_test, colorrange = (0,1))
    mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/")
    mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/")
    write(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/eta_killing_$(year)_$(month_str)_mean.tif", η_k_raster_capAGE, force = true, source = :gdal,driver = "GTiff")
    println("Saved η_k raster with capped net age of $(MAX_AGE_MONTHS) months")
    write(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario3_capAGE/max_age_$(MAX_AGE_MONTHS)/eta_deterrence_$(year)_$(month_str)_mean.tif", η_d_raster_capAGE, force = true, source = :gdal,driver = "GTiff")
    println("Saved η_d raster with capped net age of $(MAX_AGE_MONTHS) months")
end

#####################################
# %% Scenario 4: Construct raster piece for case where there is full Age and IR, but no next gen net distribution i.e. purely LLINs in stead
#####################################
admin1_η_k_rasters_collection = []
admin1_η_d_rasters_collection = []

for admin1_id_i in ProgressBar(1:length(admin1_ids))
    admin1_id = admin1_ids[admin1_id_i]

    # Get SNF Demography data slice
    filt_age_breakdown = age_breakdown_data[(age_breakdown_data.admin1_id .== admin1_id) .&& 
                                            (age_breakdown_data.year .== year) .&&
                                            (age_breakdown_data.month .== month),:]
    filt_type_breakdown = type_breakdown_data[(type_breakdown_data.admin1_id .== admin1_id) .&& 
                                            (type_breakdown_data.year .== year) .&&
                                            (type_breakdown_data.month .== month),:]
    
    # Re-assign all next gen nets to LLINs
    filt_age_breakdown = filt_age_breakdown[findall([filt_age_breakdown.NET_TYPE[i] ∈ ["cITN", "LLIN"] for i in 1:size(filt_age_breakdown)[1]] .== 1),:]
    filt_type_breakdown[1,"LLIN"] = filt_type_breakdown[1,"LLIN"] + filt_type_breakdown[1,"PBO"] + filt_type_breakdown[1,"DAI"]
    filt_type_breakdown[1,"PBO"] = 0
    filt_type_breakdown[1,"DAI"] = 0
    net_types = (filt_age_breakdown.NET_TYPE)

    # Calculate bioefficacy and distribution/composition vectors from data
    bioefficacy_age_vector = f_bioefficacy.(parse.(Float64,names(filt_age_breakdown)[10:end])./12) # Bioefficacy for each potential age bin
    type_composition = Vector(filt_type_breakdown[1,net_types])./filt_type_breakdown[1,"Total Nets"] # Composition of net crop by type
    bioefficacy_demography_dist = Matrix(filt_age_breakdown[:,string.(0:length(bioefficacy_age_vector)-1)]).*repeat(type_composition, 1,length(bioefficacy_age_vector)) # Joint distribution of net crop by age and type

    # Get susceptibility raster slice based on admin1 geometry
    admin1_geometry = admin1_shapes_geoIO[admin1_shapes_geoIO.ID_1 .== admin1_id,:geometry]
    admin1_raster_base = Rasters.trim(mask(raster_base, with = admin1_geometry); pad=0)
    admin1_susceptibility_raster = resample(Rasters.trim(mask(susceptibility_raster, with = admin1_geometry); pad=0), to = admin1_raster_base)

    ### Storage variables
    admin1_η_k = copy(admin1_raster_base)
    admin1_η_d = copy(admin1_raster_base)

    ### Calculate fallback value of IR susceptibility in case raster base and VAP IR raster mismatch
    IR_nonnanidxs = findall(.!isnan.(admin1_susceptibility_raster))
    mean_susceptibility = mean(admin1_susceptibility_raster[IR_nonnanidxs])

    ### Loop across all pixels that are not missing
    nonnanidxs = findall(.!isnan.(admin1_η_k))

    for idx in nonnanidxs
        # Temporary storage variable to calculate η_k and η_d for each age-type bin
        η_k_matrix = zeros(length(net_types), length(bioefficacy_age_vector))
        η_d_matrix = zeros(length(net_types), length(bioefficacy_age_vector))

        # Calculate η_k and η_d for each age-type bin
        for net_type_i in 1:length(net_types)
            # Breakdown susceptibility by net type
            if (net_types[net_type_i] == "cITN") || (net_types[net_type_i] == "LLIN") # Assume cITN have no efficacy
            #     IR_susceptibility = 0
            # elseif net_types[net_type_i] == "LLIN" # Assume LLIN are affected by IR
                IR_susceptibility = Float64(admin1_susceptibility_raster[idx])
                if isnan(IR_susceptibility)
                    IR_susceptibility = mean_susceptibility
                end
            else
                IR_susceptibility = 1 # Assume PBO and DAI are not affected by IR
            end

            η_k_matrix[net_type_i,:] = bioassay_to_killing.(IR_susceptibility.*bioefficacy_age_vector)
            η_d_matrix[net_type_i,:] = killing_to_deterrence.(η_k_matrix[net_type_i,:])
        end

        # Calculated weighted average for pixel
        admin1_η_k[idx] = sum(bioefficacy_demography_dist.*η_k_matrix)
        admin1_η_d[idx] = sum(bioefficacy_demography_dist.*η_d_matrix)
    end
    
    push!(admin1_η_k_rasters_collection, admin1_η_k)
    push!(admin1_η_d_rasters_collection, admin1_η_d)
end

# %% Combine rasters together and save
η_k_raster = resample(mosaic(first, admin1_η_k_rasters_collection..., atol = 0.01), to = raster_base)
η_d_raster = resample(mosaic(first, admin1_η_d_rasters_collection..., atol = 0.01), to = raster_base)

month_str = "$(month)"
if month < 10
    month_str = "0$(month)"
end

mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario4_noNextGen/")
mkpath(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario4_noNextGen/")
write(OUTPUT_RASTERS_DIR*"efficacy/eta_killing/monthly/scenario4_noNextGen/eta_killing_$(year)_$(month_str)_mean.tif", η_k_raster, force = true, source = :gdal,driver = "GTiff")
println("Saved η_k raster")
write(OUTPUT_RASTERS_DIR*"efficacy/eta_deterrence/monthly/scenario4_noNextGen/eta_deterrence_$(year)_$(month_str)_mean.tif", η_d_raster, force = true, source = :gdal,driver = "GTiff")
println("Saved η_d raster")

