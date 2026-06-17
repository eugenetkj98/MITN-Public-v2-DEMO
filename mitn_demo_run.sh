#! /bin/bash
set -e

export DEFAULT_NUM_THREADS=15
export ISO="BEN"

date | tee outputs.txt
# National MITN Regression

echo "Step 0: Data Extraction and Preparation" | tee -a outputs.txt
echo "Step 0.1: Survey Cleanup" | tee -a outputs.txt
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/DataProcessing/SurveyCleaning/DataEng_SurveyDataCleanup.jl" | tee -a outputs.txt

echo "Step 0.2: Extract Household Metrics for National" | tee -a outputs.txt
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/DataProcessing/National SNF/ExtractHouseholdMetrics.jl" | tee -a outputs.txt
echo "Completed data preparation from surveys"

echo "Step 0.3: Prepare and format distribution data" | tee -a outputs.txt
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/DataProcessing/Distribution Data Cleanup/dist_data_prep.jl" | tee -a outputs.txt
echo "Completed data preparation for distributions"

echo "Step 1: Run National MITN regression" | tee -a outputs.txt
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/NationalMITN/AWS_run_analysis_crop.jl" ${ISO} | tee -a outputs.txt

echo "Step 1.2: Net Access extraction and regression"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/NationalMITN/AWS_run_analysis_access.jl" | tee -a outputs.txt

echo "Step 1.3: Perform posterior samples of National MITN"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/NationalMITN/AWS_generate_crop_access_draws.jl" ${ISO} | tee -a outputs.txt

echo "Step 1.4: Perform posterior samples of National MITN attrition parameters"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/DataProcessing/National SNF/SummariseNationalMITN_attrition.jl" | tee -a outputs.txt

echo "Step 1.5: Perform posterior samples of National MITN net age demography"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/DataProcessing/National SNF/SummariseNationalMITN_netage.jl" ${ISO} | tee -a outputs.txt
echo "Completed National MITN regression and sampling"

echo "Step 2: Run Subnational model"
echo "Step 2.1: Extract Household Metrics for Subnational"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/DataProcessing/Subnational SNF/Subnational_ExtractHouseholdMetrics.jl" | tee -a outputs.txt

echo "Step 2.2: Subnational MITN regression"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/SubnationalMITN/AWS_subnational_MITN_regression.jl" ${ISO} | tee -a outputs.txt

echo "Step 2.3: Perform posterior samples for Subnational MITN"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/SubnationalMITN/AWS_generate_crop_access_draws.jl" ${ISO} | tee -a outputs.txt
echo "Completed Subnational MITN regression and sampling"

echo "Step 2.4: Multitype posterior sampling for Net Crop"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/Summary SNF Multitype Outputs/SNF_multitype_extract_posterior_dist.jl" | tee -a outputs.txt

echo "Step 2.5: Multitype posterior sampling for Distribution"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/Summary SNF Multitype Outputs/SNF_multitype_netcrop_posterior.jl" | tee -a outputs.txt

echo "Step 2.6: Multitype posterior sampling for Net Age"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/DataProcessing/Subnational SNF/extract_netage_timeseries.jl" | tee -a outputs.txt

echo "Step 5: Construct final rasters"
echo "Step 5.1: Generate raster samples"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/RasterMaps/samples_based_run/generate_final_rasters_samples.jl" | tee -a outputs.txt
echo "Constructed raster samples."
echo "Step 5.2: Generate raster means"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/RasterMaps/samples_based_run/calculate_mean_rasters.jl" | tee -a outputs.txt
echo "Constructed raster means."
echo "Step 5.3: Generate raster uncertainties"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/RasterMaps/samples_based_run/calculate_uncertainty_rasters.jl" | tee -a outputs.txt
echo "Constructed raster uncertainties."
echo "Step 5.4: Generate raster uncertainties"
julia --threads=$DEFAULT_NUM_THREADS "scripts_test/RasterMaps/samples_based_run/calculate_annual_aggregate_rasters.jl" | tee -a outputs.txt
echo "Constructed annual rasters."

echo "COMPLETED MITN ANALYSIS :D"

