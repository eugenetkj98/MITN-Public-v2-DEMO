"""
Author: Eugene Tan
Date Created: 11/11/2024
Last Updated: 11/11/2024
Extract observed net crop estimates for household survey data by area_id.
"""

# %% Prep environment and subdirectories
include(pwd()*"/scripts_test/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts_test/read_toml.jl")

# %% Import Public Packages
using JLD2
using CSV
using DataFrames
using DateConversions
using ProgressBars
using LinearAlgebra
using StatsBase

using NetAccessModel

# %%
function inflation_factor(n; saturation_size = DEFAULT_INFLATION_SAT_SIZE)
    return 1 ./sqrt((min.(1, n/saturation_size)))
end

# %% Maximum household size and number of nets considered for access calculation
h_max = 10
n_max = 20

# %% Define paths
dataset_dir = RAW_DATASET_DIR
dataprep_dir = OUTPUT_DATAPREP_DIR

# Admin 1 ID Legend
id_legend_filename = ADMIN1_AREAID_LEGEND_FILENAME

# National aggregated survey data
nat_npc_monthly_data_filename = HOUSEHOLD_NAT_SUMMARY_DATA_FILENAME

# Full household survey data entries
hh_survey_data_filename = OUTPUT_DATAPREP_DIR*HOUSEHOLD_SURVEY_DATA_FILENAME #"datasets/subnational/itn_hh_surveydata_complete_subnat.csv"

# Paths to save output
output_path = OUTPUT_DATAPREP_DIR
output_filename = HOUSEHOLD_SUBNAT_SUMMARY_DATA_FILENAME

# %% Import datasets
master_id_legend = CSV.read(dataset_dir*id_legend_filename, DataFrame)
nat_npc_monthly_data = CSV.read(OUTPUT_DATAPREP_DIR*nat_npc_monthly_data_filename, DataFrame)
subnat_full_survey_data = CSV.read(hh_survey_data_filename, DataFrame)
# Exclude data entries with missing ISO
subnat_full_survey_data = subnat_full_survey_data[.!ismissing.(subnat_full_survey_data.ISO),:]

# %% Choose Country and Analysis Settings
sat_survey_size = DEFAULT_INFLATION_SAT_SIZE
YEAR_START = YEAR_NAT_START # Start year for data parsing
YEAR_END = YEAR_NAT_END # End year for data parsing

# %% Get list of countries
ISO_list = unique(subnat_full_survey_data.ISO)

# Storage variable for summarised data
dataframerows = []

# %% Select country
for ISO_idx in ProgressBar(1:length(ISO_list))
    ISO = ISO_list[ISO_idx]

    # %% Filter survey data to desired country
    
    findall(ismissing.(subnat_full_survey_data.ISO .== ISO))
    country_full_survey_data = subnat_full_survey_data[subnat_full_survey_data.ISO .== ISO,:]
    country_name = country_full_survey_data.Country[1]

    # Get list of unique surveys
    country_surveyids = unique(country_full_survey_data.SurveyId)

    # Focus on a specific survey
    for surveyid_idx in 1:length(country_surveyids)
        surveyid = country_surveyids[surveyid_idx]

        # Filter survey entries by id
        survey_entries = country_full_survey_data[(country_full_survey_data.SurveyId .== surveyid),:]

        # %% Get list of admin1 area_ids
        country_legend = master_id_legend[master_id_legend.ISO.==ISO,:]
        admin1_names = country_legend.Name_1
        n_admin1 = length(admin1_names)

        # %% For each admin1_region, find required measures
        for subnat_i in 1:n_admin1
            admin1_name = admin1_names[subnat_i]
            area_id = country_legend[country_legend.Name_1 .== admin1_name, "area_id"][1]

            # Check if there is admin1 level information
            nonmissing_idxs = findall(.!ismissing.(survey_entries.area_id))
            full_admin1_survey_entries = survey_entries[nonmissing_idxs,:]
            
            if area_id ∈ unique(full_admin1_survey_entries.area_id) # i.e. there is admin1 specific information
                filt_survey_entries = full_admin1_survey_entries[(full_admin1_survey_entries.area_id .== area_id) .&
                                                                    (full_admin1_survey_entries.interview_year .>= YEAR_START) .&
                                                                    (full_admin1_survey_entries.interview_year .<= YEAR_END),:]

                monthidx_vals = monthyear_to_monthidx.(filt_survey_entries.interview_month, filt_survey_entries.interview_year, YEAR_START = YEAR_START)
                unique_months = unique(monthidx_vals)

                # %% Calculate net crop estimates for each monthidx
                for monthidx_i in 1:length(unique_months)
                    monthidx = unique_months[monthidx_i]

                    month_val, ref_year_val = monthidx_to_monthyear(monthidx)
                    year_val = ref_year_val+ YEAR_START-1

                    #########################################
                    # Get required survey raw metrics
                    #########################################
                    monthyear_entries = filt_survey_entries[(filt_survey_entries.interview_month .== month_val) .& 
                                                            (filt_survey_entries.interview_year .== year_val),:]

                    # Get required household values
                    hh_sizes = monthyear_entries.hh_size
                    hh_weight = monthyear_entries.hh_sample_wt
                    n_itns = monthyear_entries.n_itn
                    n_slept = monthyear_entries.n_slept_under_itn

                    #########################################
                    # Calculate net crop estimate
                    #########################################

                    NPC_entries = (n_itns)./(hh_sizes)
                    NPC_month_mean = sum(NPC_entries.*(hh_weight))/sum(hh_weight)

                    weighted_std = sqrt(sum(((NPC_entries .- NPC_month_mean).^2).*(hh_weight))/sum(hh_weight))
                    weighted_stderr = weighted_std/sqrt(length(NPC_entries))
                    hh_size_mean = sum(hh_sizes.*(hh_weight))/sum(hh_weight)
                    NPC_adj_se = weighted_stderr*inflation_factor(length(NPC_entries), saturation_size = sat_survey_size)

                    #########################################
                    # Calculate access estimate
                    #########################################
                    # %% Calculate H matrix
                    # Matrix of weighted household counts
                    HH_matrix = zeros(h_max,n_max) 

                    for n in 0:size(HH_matrix)[2]-1
                        for h in 1:size(HH_matrix)[1]
                            HH_matrix[h,n+1] = sum((hh_sizes .== h).*
                                                            (n_itns .== n) .* hh_weight)
                        end
                    end

                    ρ_h = missings(Float64, h_max)
                    μ_h = missings(Float64, h_max)

                    for h in 1:length(ρ_h)

                        # Calculate proportion of households of size h with no nets
                        num_nonets_hh = sum(HH_matrix[h,:])
                        if num_nonets_hh != 0
                            ρ_h[h] = HH_matrix[h,1]/sum(HH_matrix[h,:])
                        end

                        # Get idxs for households of size h with at least one net
                        idxs = findall((hh_sizes .== h).*(n_itns .>= 1))
                        if !isempty(idxs)
                            μ_h[h] = mean(n_itns[idxs])
                        end
                    end

                    # Proportion of households with size h
                    p_h = sum(HH_matrix, dims = 2)[:]./sum(HH_matrix)

                    # Calculate H matrix for survey

                    H = HH_matrix./sum(HH_matrix)

                    # Calculate net crop per capita from model posterior draws for net crop
                    monthidx_vals = []#zeros(Int,size(hh_data_RAW)[1])
                    
                    for j in 1:size(monthyear_entries)[1]
                        idx_val = nothing 
                        
                        try # Try to see if can compute monthidx
                            idx_val = monthyear_to_monthidx(monthyear_entries.interview_month[j],
                                                                monthyear_entries.interview_year[j], YEAR_START = YEAR_START)
                        catch
                            # There was an error. Skip this entry
                            println("Skipping survey num $(survey_num), entry $(i)...")
                            continue
                        end
                        if !ismissing(idx_val)
                            push!(monthidx_vals, idx_val)
                        end
                    end

                    access_month_mean = sum(H_to_access(H))

                    #########################################
                    # Calculate use estimate
                    #########################################
                    use_month_mean = dot(hh_weight, n_slept)/dot(hh_weight, hh_sizes)

                    # Push to dataframerows but first check if sample size > 10 (FOR ERROR PROPAGATION REASONS AND AVOIDING NaNs)
                    if length(NPC_entries) > 10
                        push!(dataframerows, DataFrame(SurveyId = surveyid, Country = country_name, ISO = ISO,
                                                        admin1_name = admin1_name, area_id = area_id,
                                                        month = month_val, year = year_val,
                                                        source = "Subnational",
                                                        samplesize = length(NPC_entries),
                                                        hh_size_mean = hh_size_mean,
                                                        NPC_mean = NPC_month_mean,
                                                        NPC_adj_se = NPC_adj_se,
                                                        access_mean = access_month_mean,
                                                        use_mean = use_month_mean))
                    end
                end

            else # There is no admin1_data available, so just copy from national extraction data
                filt_npc_monthly_data = nat_npc_monthly_data[nat_npc_monthly_data.SurveyId .== surveyid,:]
                for row_i in 1:size(filt_npc_monthly_data)[1]
                    datarow = filt_npc_monthly_data[row_i,:]

                    # Extract entry from national summary data and push to list of of dataframerows
                    push!(dataframerows, DataFrame(SurveyId = surveyid, Country = country_name, ISO = ISO,
                                            admin1_name = admin1_name, area_id = area_id,
                                            month = datarow.month, year = datarow.year,
                                            source = "National",
                                            samplesize = datarow.sample_size,
                                            hh_size_mean = datarow.hh_size_mean,
                                            NPC_mean = datarow.NPC_mean,
                                            NPC_adj_se = datarow.NPC_adj_se,
                                            access_mean = missing,
                                            use_mean = datarow.use_mean))
                end
            end
        end
    end
end

# %% Join dataframe rows and save data
subnat_npc_monthly_data = vcat(dataframerows...)
mkpath(output_path)
CSV.write(output_path*output_filename, subnat_npc_monthly_data)