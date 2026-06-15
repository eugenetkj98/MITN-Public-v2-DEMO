"""
Author: Eugene Tan
Date Created: 6/5/2026
Last Updated: 6/5/2026
This code takes in input datasets for ITN distributions at Admin1 level and reformats them into the form required for the MITN model to ingest.
These files contain ISO, admin_ids, area_id, years, distribution volumes
Four files are output from this:
- NAT_net_distributions_input_singletype
- NAT_net_distributions_input_multitype
- SUBNAT_net_distributions_input_singletype
- SUBNAT_net_distributions_input_multitype

Limited ITN Types. Current final roster
- cITN
- LLIN
- PBO
- DAI (ROYAL + G2 + Others)

Added on 26/5/2026:
- Found that for NGA, national report values for population do not match MAP level estimates of population.
- To account for this, added code to rescale NGA level of distributions at subnational level to have the same per-capita distributions, but make it compatible with MAP estimates
"""

####################################
# %% Prep Environment and Load Packages
####################################

# %% Prep environment and subdirectories
include(pwd()*"/scripts_test/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts_test/read_toml.jl")

# %% Data Wrangling
using CSV
using DataFrames
using ProgressBars

# %% Mathematics packages
using LinearAlgebra
using Missings

####################################
# %% Define required directories
####################################
data_dir = RAW_DATASET_DIR
raw_dist_data_filename = RAW_DISTRIBUTION_DATA_FILENAME
output_dir = OUTPUT_DATAPREP_DIR

####################################
# %% Load Input Distribution Data from Mauricio's cleanup
####################################
# Load Data
raw_data = CSV.read(data_dir*raw_dist_data_filename, DataFrame)

# Get Metadata
NET_NAMES = names(raw_data)[12:end]
ISO_list = unique(raw_data.iso)
YEAR_VALS = sort(unique(raw_data.year))

####################################
# %% Dataset 1: Admin 1 level resolution with full multitype breakdown
####################################
admin1_dist_multitype = rename!(raw_data[:, ["WHO_region", "country", "iso", "admin1", "admin1_id", "admin1_area_id", "year", "type", "Total Nets",NET_NAMES...]], :admin1_area_id => "area_id")

####################################
# %% Dataset 2: Admin 1 level resolution with next-gen LLINs consolidated into LLINs category
####################################
# Use multitype dataframe as template
admin1_dist_singletype = copy(admin1_dist_multitype)


total_LLINs = sum(Matrix(admin1_dist_multitype[:, setdiff(NET_NAMES, ["cITN"])]), dims = 2)[:]

for row_i in 1:size(admin1_dist_singletype)[1]
    if !ismissing(admin1_dist_singletype[row_i,"Total Nets"])
        # Sum up LLINs and next-gen LLINs into a single value and overwrite entry
        admin1_dist_singletype[row_i,"LLIN"] = sum(admin1_dist_singletype[row_i,setdiff(NET_NAMES, ["cITN"])])
    end
end

# Delete columns corresponding to next-generation LLINs
admin1_dist_singletype = select!(admin1_dist_singletype, Not(setdiff(NET_NAMES, ["cITN","LLIN"])))

####################################
# %% Dataset 3: Admin 0 level resolution with full multitype breakdown
####################################

df_entries = []

for ISO in ISO_list
    for year in YEAR_VALS
        # Extract Data Slice
        data_slice = raw_data[(raw_data.iso .== ISO) .&&
                                (raw_data.year .== year),:]

        metadata_df = DataFrame(data_slice[:, ["WHO_region", "country", "iso", "year", "type"]][1,:])

        # Check if data is missing
        if sum(ismissing.(data_slice[:, "Total Nets"])) == 0 # No data missing, can consolidate numerical values
            # Consolidate net volumes across Admin1 regions in to national total
            total_nets = DataFrame("Total Nets" => sum(data_slice[:,"Total Nets"]))
            total_nets_bytype = DataFrame(sum(Matrix(data_slice[:,NET_NAMES]), dims = 1), NET_NAMES)
            nets_df = hcat(total_nets, total_nets_bytype)
        else
            nets_df = DataFrame("Total Nets" => missing, [NET_NAMES[i] => missing for i in 1:length(NET_NAMES)]...)
        end

        push!(df_entries, hcat(metadata_df, nets_df))
    end
end

# admin0_dist_multitype = rename!(vcat(df_entries...), :admin0_area_id => "area_id")
admin0_dist_multitype = vcat(df_entries...)
####################################
# %% Dataset 4: Admin 0 level resolution with next-gen LLINs consolidated into LLINs category
####################################

admin0_dist_singletype = copy(admin0_dist_multitype)

total_LLINs = sum(Matrix(admin0_dist_multitype[:, setdiff(NET_NAMES, ["cITN"])]), dims = 2)[:]

for row_i in 1:size(admin0_dist_singletype)[1]
    if !ismissing(admin0_dist_singletype[row_i,"Total Nets"])
        # Sum up LLINs and next-gen LLINs into a single value and overwrite entry
        admin0_dist_singletype[row_i,"LLIN"] = sum(admin0_dist_singletype[row_i,setdiff(NET_NAMES, ["cITN"])])
    end
end

# Delete columns corresponding to next-generation LLINs
admin0_dist_singletype = select!(admin0_dist_singletype, Not(setdiff(NET_NAMES, ["cITN","LLIN"])))

####################################
# %% Save Datasets
####################################
mkpath(output_dir)
CSV.write(output_dir*NAT_DISTRIBUTION_INPUT_SINGLETYPE_FILENAME, admin0_dist_singletype)
CSV.write(output_dir*NAT_DISTRIBUTION_INPUT_MULTITYPE_FILENAME, admin0_dist_multitype)
CSV.write(output_dir*SUBNAT_DISTRIBUTION_INPUT_SINGLETYPE_FILENAME, admin1_dist_singletype)
CSV.write(output_dir*SUBNAT_DISTRIBUTION_INPUT_MULTITYPE_FILENAME, admin1_dist_multitype)
