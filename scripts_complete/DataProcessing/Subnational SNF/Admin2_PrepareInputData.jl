"""
Author: Eugene Tan
Date Created: 6/4/2026
Last Updated: 6/4/2026
Take input incomplete admin2 level data and perform the following
- Calculate population fractions
- Consolidate data from Sammy and fill in missing parts
- Admin2 is to supplement existing Admin1 results
"""

# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from TOML file
include(pwd()*"/scripts/read_toml.jl")

# %% Load required packages
using GeoIO
# using GeoStats
using GeoInterface
using ProgressBars
using CSV
using DataFrames
using StringDistances
using Rasters

# %% Import datasets

# Map geometries
admin1_geometries = GeoIO.load(ADMIN1_SHAPEFILE)
admin2_geometries = GeoIO.load(ADMIN2_SHAPEFILE)

# Admin 2 Raw Distribution Data
admin2_raw_dataset_filename = "GHA_Admin2_raw.csv"
admin2_raw_data = CSV.read(RAW_DATASET_DIR*"/admin2_raw_dist/"*admin2_raw_dataset_filename, DataFrame)

# Population Rasters directory
pop_dir = POPULATION_RASTER_DIR

# %% Pre-processing and metadata

# Get Country
WHO_Region = "AFR"
country = "Ghana"
ISO = "GHA"

# Key-value lookup to convert month into Integer
monthnames = ["January", 
                "February", 
                "March", 
                "April", 
                "May", 
                "June", 
                "July", 
                "August", 
                "September", 
                "October", 
                "November", 
                "December"]
monthval_lookup = Dict("January" => 1,
                        "February" => 2,
                        "March" => 3,
                        "April" => 4,
                        "May" => 5,
                        "June" => 6,
                        "July" => 7,
                        "August" => 8,
                        "September" => 9,
                        "October" => 10,
                        "November" => 11,
                        "December" => 12)

# Get required metadata for year range
years = unique(admin2_raw_data.year)

# Get list of unique Admin2 to grab data from
admin2_names = unique(admin2_raw_data[:,"admin2"])

# Get required metadata for each admin2 region
admin2_metadata_df_entries = []

for admin2_name in admin2_names
    ## First slice to reduce number of iterates in loop
    admin2_data_slice = admin2_raw_data[admin2_raw_data.admin2 .== admin2_name,:]

    ## Get raw names for Admin1 and Admin2
    admin1_raw_name = admin2_data_slice[1,"admin1"]
    admin2_raw_name = admin2_data_slice[1,"admin2"]

    ## Filter and try and retrieve values based on MAP reference data
    admin1_geometry_matches = admin2_geometries[admin2_geometries.Name_1 .== admin1_raw_name,:]
    nearest_admin2_idx = findnearest(admin2_raw_name, admin1_geometry_matches.Name_2, TokenMax(Levenshtein()))[2] # Best string match

    admin1_name = admin1_geometry_matches[nearest_admin2_idx,"Name_1"]
    admin1_id = admin1_geometry_matches[nearest_admin2_idx,"ID_1"]
    admin2_name = admin1_geometry_matches[nearest_admin2_idx,"Name_2"]
    admin2_id = admin1_geometry_matches[nearest_admin2_idx,"ID_2"]
    area_id = admin1_geometry_matches[nearest_admin2_idx,"area_id"]

    push!(admin2_metadata_df_entries, DataFrame(admin1_raw_name = admin1_raw_name, 
                                                    admin2_raw_name = admin2_raw_name,
                                                    admin1_name = admin1_name,
                                                    admin1_id = admin1_id,
                                                    admin2_name = admin2_name,
                                                    admin2_id = admin2_id,
                                                    area_id = area_id))
end

admin2_metadata_lookup = vcat(admin2_metadata_df_entries...)

# %% Construct DataFrame Empty DataFrames
df_entries = []
for year in years

    ## Import population raster
    pop_year = year
    if pop_year <= 2020
        population_raster = replace_missing(Raster(pop_dir*"WorldPop_UNAdj_v3_DRC_fix.$(pop_year).Annual.Data.5km.sum.tif"), missingval = NaN)
    else
        population_raster = replace_missing(Raster("/mnt/s3/mastergrids/Other_Global_Covariates/Population/WorldPop/v3/PopulationCounts_DRC_fixed_projected/5km/"*"WorldPop_UNAdj_v3_DRC_fix_projected.$(pop_year).Annual.Data.5km.sum.tif"), missingval = NaN)
    end
    
    for area_id in unique(admin2_metadata_lookup[:,"area_id"])

        admin2_lookup_idx = findfirst(admin2_metadata_lookup.area_id .== area_id)

        admin1_name = admin2_metadata_lookup[admin2_lookup_idx,"admin1_name"]
        admin1_id = admin2_metadata_lookup[admin2_lookup_idx,"admin1_id"]
        admin2_name = admin2_metadata_lookup[admin2_lookup_idx,"admin2_name"]
        admin2_id = admin2_metadata_lookup[admin2_lookup_idx,"admin2_id"]

        ## Get population data
        admin1_geometry = admin1_geometries[admin1_geometries.ID_1 .== admin1_id,:].geometry
        admin2_geometry = admin2_geometries[admin2_geometries.ID_2 .== admin2_id,:].geometry
        pop_mask_1 = Rasters.trim(mask(population_raster, with = admin1_geometry); pad=0)
        pop_mask_2 = Rasters.trim(mask(population_raster, with = admin2_geometry); pad=0)

        admin1_pop = sum(pop_mask_1[findall(.!isnan.(pop_mask_1))])
        admin2_pop = sum(pop_mask_2[findall(.!isnan.(pop_mask_2))])

        monthvals = Vector(1:12)

        push!(df_entries, DataFrame(WHO_region = "AFR",
                                    country = country,
                                    ISO = ISO,
                                    admin1 = admin1_name,
                                    admin1_id = admin1_id,
                                    admin2 = admin2_name,
                                    admin2_id = admin2_id,
                                    area_id = area_id,
                                    year = year,
                                    month = monthvals,
                                    admin1_pop = admin1_pop,
                                    admin2_pop = admin2_pop,
                                    pop_fraction = admin2_pop/admin1_pop,
                                    Total_Nets = 0,
                                    Total_cITN = 0,
                                    Total_LLIN = 0,
                                    Total_PBO = 0,
                                    Total_DAI = 0,
                                    mass_cITN = 0,
                                    mass_LLIN = 0,
                                    mass_PBO = 0,
                                    mass_DAI = 0,
                                    school_cITN = 0,
                                    school_LLIN = 0,
                                    school_PBO = 0,
                                    school_DAI = 0,
                                    routine_cITN = 0,
                                    routine_LLIN = 0,
                                    routine_PBO = 0,
                                    routine_DAI = 0))
    end
end

admin2_df = vcat(df_entries...)

# %% Go through each row in raw dataset and input data into dataframe
for i in 1:size(admin2_raw_data)[1]
    ## Lookup metadata
    admin2_raw_name = admin2_raw_data[i,"admin2"] # Admin2 name from data
    admin2_lookup_idx = findfirst(admin2_metadata_lookup.admin2_raw_name .== admin2_raw_name)
    area_id = admin2_metadata_lookup[admin2_lookup_idx,"area_id"]
    year = admin2_raw_data[i,"year"]

    # Check if there was mass campaign entry
    if sum(.!ismissing.(Vector(admin2_raw_data[i,["LLIN_m","PBO_m","DAI_m"]]))) > 0
        ## Get month
        month_m = monthval_lookup[admin2_raw_data[i,"month_m"]]

        ## Find row location in dataframe to update values
        row_idx = findfirst((admin2_df.area_id .== area_id) .&& 
                    (admin2_df.year .== year) .&& 
                    (admin2_df.month .== month_m))

        ## Update values
        if !ismissing(admin2_raw_data[i,"LLIN_m"])
            admin2_df[row_idx, "mass_LLIN"] += admin2_raw_data[i,"LLIN_m"]
        end
        if !ismissing(admin2_raw_data[i,"PBO_m"])
            admin2_df[row_idx, "mass_PBO"] += admin2_raw_data[i,"PBO_m"]
        end
        if !ismissing(admin2_raw_data[i,"DAI_m"])
            admin2_df[row_idx, "mass_DAI"] += admin2_raw_data[i,"DAI_m"]
        end
    end

    # Check if there was school entry
    if sum(.!ismissing.(Vector(admin2_raw_data[i,["LLIN_s","PBO_s","DAI_s"]]))) > 0

        ## Get month
        month_s = monthval_lookup[admin2_raw_data[i,"month_s"]]

        ## Find row location in dataframe to update values
        row_idx = findfirst((admin2_df.area_id .== area_id) .&& 
                    (admin2_df.year .== year) .&& 
                    (admin2_df.month .== month_s))

        ## Update values
        if !ismissing(admin2_raw_data[i,"LLIN_s"])
            admin2_df[row_idx, "school_LLIN"] += admin2_raw_data[i,"LLIN_s"]
        end
        if !ismissing(admin2_raw_data[i,"PBO_s"])
            admin2_df[row_idx, "school_PBO"] += admin2_raw_data[i,"PBO_s"]
        end
        if !ismissing(admin2_raw_data[i,"DAI_s"])
            admin2_df[row_idx, "school_DAI"] += admin2_raw_data[i,"DAI_s"]
        end
    end

    # Check if there was routine entry
    if sum(.!ismissing.(Vector(admin2_raw_data[i,["LLIN_r","PBO_r","DAI_r"]]))) > 0

        ## Get month
        month_s = monthval_lookup[admin2_raw_data[i,"month_s"]]

        ## Find row location in dataframe to update values
        row_idx = findfirst((admin2_df.area_id .== area_id) .&& 
                    (admin2_df.year .== year) .&& 
                    (admin2_df.month .== month_s))

        ## Update values
        if !ismissing(admin2_raw_data[i,"LLIN_r"])
            admin2_df[row_idx, "routine_LLIN"] += admin2_raw_data[i,"LLIN_r"]
        end
        if !ismissing(admin2_raw_data[i,"PBO_r"])
            admin2_df[row_idx, "routine_PBO"] += admin2_raw_data[i,"PBO_r"]
        end
        if !ismissing(admin2_raw_data[i,"DAI_r"])
            admin2_df[row_idx, "routine_DAI"] += admin2_raw_data[i,"DAI_r"]
        end
    end
end


## Update totals in distribution dataframe
admin2_df[:, "Total_cITN"] = admin2_df[:, "mass_cITN"] + admin2_df[:, "school_cITN"] + admin2_df[:, "routine_cITN"]
admin2_df[:, "Total_LLIN"] = admin2_df[:, "mass_LLIN"] + admin2_df[:, "school_LLIN"] + admin2_df[:, "routine_LLIN"]
admin2_df[:, "Total_PBO"] = admin2_df[:, "mass_PBO"] + admin2_df[:, "school_PBO"] + admin2_df[:, "routine_PBO"]
admin2_df[:, "Total_DAI"] = admin2_df[:, "mass_DAI"] + admin2_df[:, "school_DAI"] + admin2_df[:, "routine_DAI"]
admin2_df[:, "Total_Nets"] = admin2_df[:, "Total_cITN"] + admin2_df[:, "Total_LLIN"] + admin2_df[:, "Total_PBO"] + admin2_df[:, "Total_DAI"]

# %% Save distribution dataset
CSV.write(OUTPUT_DATAPREP_DIR*"/admin2/admin2_dist_$(ISO).csv", admin2_df)