"""
Author: Eugene Tan
Date Created: 25/9/2025
Last Updated: 25/9/2025
Script to read compiled ITN household survey entries and tally list of sources for publication into Supplementary Info of Nature Paper
"""

# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Prep environment and subdirectories
include(pwd()*"/scripts/read_toml.jl")

###########################################
# %% Load Packages
###########################################
using CSV
using DataFrames

###########################################
# %% Load Surveys Data
###########################################
npc_monthly_data = CSV.read(OUTPUT_DATAPREP_DIR*HOUSEHOLD_NAT_SUMMARY_DATA_FILENAME, DataFrame)
subnat_data = CSV.read(RAW_SUBNAT_DATASET_DIR*SUBNAT_MULTITYPE_DISTRIBUTION_DATA_FILENAME, DataFrame)

###########################################
# %% Process and Scrape Metadata
###########################################
survey_ids = unique(npc_monthly_data.SurveyId)

df_entries = []

for survey_id in survey_ids

    filt_data = npc_monthly_data[npc_monthly_data.SurveyId .== survey_id,:]

    country_name = filt_data.Country[1]
    country_ISO = filt_data.ISO[1]
    start_year = minimum(filt_data.year)
    end_year = maximum(filt_data.year)
    start_month = minimum(filt_data.month[filt_data.year .== start_year])
    end_month = maximum(filt_data.month[filt_data.year .== end_year])
    samplesize = sum(filt_data.sample_size)

    if survey_id[1:4] == "REP_"
        type = "Report Summary"
    else
        type = "Household Survey"
    end

    df = DataFrame("ISO" => country_ISO, "Country" => country_name, "Dataset ID" => survey_id, "Data Type" => type, "Start Date" => "$(start_year)-$(start_month)", "End Date" => "$(end_year)-$(end_month)", "Sample Size" => samplesize)
    push!(df_entries, df)
end

# %% Save file as CSV
survey_metadata_df = sort(vcat(df_entries...), [order("ISO"),order("Start Date")])
CSV.write(OUTPUT_DATAPREP_DIR*"METADATA_surveys.csv", survey_metadata_df)

###########################################
# %% Get Summary for Dataset Sizes by Country
###########################################
country_isos = unique(survey_metadata_df.ISO)

df_entries = []

for iso in country_isos
    filt_data = survey_metadata_df[survey_metadata_df.ISO .== iso,:]

    country_name = filt_data.Country[1]
    country_ISO = filt_data.ISO[1]
    n_household_surveys = sum(filt_data[:,"Data Type"] .== "Household Survey")
    n_reports = sum(filt_data[:,"Data Type"] .== "Report Summary")
    n_subnational_regions = length(unique(subnat_data[subnat_data.iso .== iso, "admin1"]))

    df = DataFrame("ISO" => country_ISO, "Country" => country_name, "Num. Household Surveys" => n_household_surveys, "Num. Report Summaries" => n_reports, "Num. Subnational Regions" => n_subnational_regions)
    push!(df_entries, df)
end

# %% Save file as CSV
survey_summaries_df = sort(vcat(df_entries...), order("ISO"))
CSV.write(OUTPUT_DATAPREP_DIR*"METADATA_survey_summaries.csv", survey_summaries_df)

###########################################
# %% Get List of Subnational Distribution Cases
###########################################
filt_subnat_data = subnat_data[subnat_data.type .== "AMP data",:]

df_entries = []

for iso in intersect(unique(filt_subnat_data.iso),unique(survey_metadata_df.ISO))

    filt_data = filt_subnat_data[filt_subnat_data.iso .== iso,:]
    slice = filt_data[:, ["iso", "country", "admin1","year"]]

    df = DataFrame("ISO" => filt_data.iso, "Country" => filt_data.country, "Admin 1" => filt_data.admin1, "Year" => filt_data.year)
    push!(df_entries, df)
end

# %% Save file as CSV
subnat_dists_df = sort(vcat(df_entries...), [order("ISO"), order("Admin 1"), order("Year")])
CSV.write(OUTPUT_DATAPREP_DIR*"METADATA_subnat_dists.csv", subnat_dists_df)
