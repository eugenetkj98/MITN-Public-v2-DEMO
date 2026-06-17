# MAP ITN Model

## Overview
This repository contains the codebase to construct newly developed MITN (Multitype ITN) models using raw national and subnational ITN delivery data, household survey data and various geographical covariates. The model construction pipeline consists of three main phases:
1. Data extraction
2. Stock and flow modelling
3. Spatial disaggregation
4. Raster and map construction

In order to provide better scalability with available computational resources, phases 1,2, and 4 are written in Julia and are multithreaded where possible. Phase 3 is implemented in R to utilise the existing mature INLA package for spatial statistics.

## Documentation and Methodology
Methodological details for the MITN model including pre-processing of data, and model formulation and justification are provided in the two main pre-prints and related Supplementary Information:

Eugene Tan, Mauricio van den Berg, Camilo Vargas, Peter W. Gething, Tasmin L. Symons
medRxiv 2025.09.04.25335145; doi: https://doi.org/10.1101/2025.09.04.25335145

Eugene Tan, Mauricio van den Berg, Adam Saddler, Camilo Vargas, Daniel J. Weiss, Amelia Bertozzi-Villa, Samir Bhatt, Tasmin L. Symons, Peter W. Gething
medRxiv 2025.11.25.25341025; doi: https://doi.org/10.1101/2025.11.25.25341025

For each of the following information to run the model, please refer to the attached documentation or repository info:
- How-to-use guide (see "Running the Demo" section)
- Mathematical justification and code details (provided in the above preprint papers. SNF details the first, spatial in the second)
- Require dataset formats (see format of inputs in the ``datasets`` directory, and also the configuration files)

## Repository Structure

The repository structure contains several modules of source code with key functions in the `src` folder, and two copies of the MITN base code and scripts in the `scripts_complete` and `scripts_test` folders. For these, `scripts_complete` correspond to the full code pipeline used in the study, and `scripts_test` is a reduced version to demonstrate the running of the model end-to-end for review purposes. Due to data ownership and confidentiality purposes, a reduced and anonymised sample input data set is also included in `datasets` in this repository for users to test code in `scripts_test`. Users or testers should work off the files in `scripts_test` and modify the configuration TOML files located in `scripts_test/configs` as required.

### Input Datasets
Input datasets for the model are categorised into __ main groups
- Small datasets (typically locally stored) (`datasets/local`): These are datasets that relatively small in size, and largely pertain to either the stock-and-flow portion of the model, or contains various lookup data, and are typically .csv files. Components include
    - ISO and DHS country code lookups
    - Population volumes for regions of interest
    - Annual LLIN delivery volumes
    - Annual ITN distribution volumes at Admin 1 resolution
- Large datasets (stored in attached storage) (`datasets/storage`): These are datasets that usually large in size, or contain multiple files needed for regression in the spatial component, or help tag geolocations. A small sample of data required to run the test model has been included. Users are advised to extend the model as desired. Components include:
    - Population rasters
    - Region shapefiles
    - Spatial covariate rasters
    - Household and report survey data for model regression (*) The provided dummy data here has been shuffled and anonymised to maintain confidentiality. Regressed and predicted values from the test run are only for demonstration purposes and should not be taken as true values.

#### Outputs
Outputs for the model are saved to `mitn_outputs` and the directory can be modified by changing the corresponding entry in the config TOML files. Output files may either be intermediate components in the pipeline (e.g. data extractions, posterior draws of net parameters), or finalised model components (e.g. INLA draws, MCMC models for stock and flow mechanics, posterior draws of net crop and access). Files are generally stored in .jld2 format, with the exception of simple table data (.csv), raster files (.tiff) and INLA model outputs (.RData). The .jld2 format is based of HDF5 and should be compatible with other programming languages that support the HDF5 standard. Detail formats of each output file data type is provided in the documentation wiki.

### Model Code
#### mitn_env_2
Contains the Julia Manifest.toml and Project.toml files listing all required packages in the environment for model construction. Will be instantiated with Pkg.activate() at the start of each pipeline run. Note: The Documenter code utilises its own set of .toml environment files.

#### src
Source files containing bulk of model code. Written as modules containing functions and wrappers to be called from pipeline scripts. (Do not edit unless absolutely necessary.) More details are provided in the quoted preprints, and contained commented documentation.

#### scripts_complete (scripts_test)
Contains scripts files that procedurally run components of the pipeline (from src) used to construct the MITN model. For testing and demonstration purposes, use the local demo version of the model from the files in `scripts_test`. General overview of the subfolders:

##### DataProcessing
Scripts used in the pre-processing or raw or intermediate datasets into the required format to be input into the model. (e.g. scraping household data, aligning country boundaries, geo-labelling entries, extracting previous BV model estimates for comparison)

##### AuxAnalysis
Non-model critical analyses (e.g. homogeneity tests) and other miscellaneous experiments and exploratory analysis for the ITN model. Not required for outputs. 

##### MITN Folders: NationalMITN and SubnationalMITN
These two folders contain scripts that must be run in order to construct stock and flow model estimates on the national and subnational level with the MITN model. They primarily use functions declared in **src** and output to the **outputs** folder

##### INLA
Contains R code for running the INLA spatial disaggregation step for NPC, Access and Use. Runs via Posit (or locally) and outputs .tiff component rasters needed to construct final ITN coverage maps. 

##### RasterMaps
Script that combines stock and flow outputs, and INLA rasters to provide final ITN coverage maps. Heavily focused around the Julia Rasters.jl package and mosaic() function. 

##### RasterAggregates
Does population weighted averages of generated ITN coverage rasters, with uncertainty bounds. 

### Running the demo
The demo based on the scripts in `scripts_test` runs the MITN model from input data end-to-end to produce the required ITN coverage maps. Due to data file size constraints of population rasters, the demo does not include the final aggregation step from ITN coverage rasters into region aggregated averages. However, this may be independently run with user supplied population rasters.

Configuration paths in TOML file are by default set to run using the locally available datasets that are part of this repository. To run the demo, execute the `mitn_demo_run.sh` shell script. This script runs through the whole MITN model, with the following steps:
- Data pre-processing
- Data extraction
- National SNF Net Crop model regression
- Net Access model regression
- Subnational SNF Net Crop model regression
- Subnational SNF Net Crop and Access aggregates sampling
- INLA Spatial Disaggregation data preprocessing
- INLA Regression Net Crop, Access, and Use
- INLA sampling of deviation rasters
- Constructing final ITN Coverage rasters

Notes
Due to the large size of covariate rasters, and population rasters, the demo script only runs through a reduced version of the model with only one static covariate (PET) and does not include the annual and monthly covariates. Relevant source code for processing these covariates in `scripts_test` and `scripts_complete` can be uncommented and updated to include these covariates.

Output rasters for ITN coverage (NPC, Access, Use) are provided for a 5km x 5km grid. Code found in the `RasterAggregates` can be used to generate sampled and summary values of posterior aggregates and output as a `.csv` file, but must be weighted by population rasters.

For users planning to repurpose the code for production pipelines, code files should be executed according to the order of workflow tasks listed in the following `.py` files:

1. `scripts_complete/awsbatch/awsbatch_pipeline_1_mitn_main.py`
2. `scripts_complete/awsbatch/awsbatch_pipeline_3_ts_aggregates_base.py`
3. `scripts_complete/awsbatch/awsbatch_pipeline_4_ts_aggregates_file_validation.py`
4. `scripts_complete/awsbatch/awsbatch_pipeline_5_ts_aggregates_join.py`

## List of Changes from BV-ITN
### Mathematical/Structural Updates
- Added support for multiple simultaneous net types in stock and flow
- Added support for processing and outputting subnational level data (currently prototyping with dummy data)
- Overhauled temporal interpolation approach to use gradient descent rather than random uniform.
- Increased temporal resolution from quarterly to monthly estimates
- Streamlined linear regression model for net life parameters (see documentation for details)
- MCMC adjustment parameters updates to hew subnational stock and flow estimates to national level estimates
- Added support for multiple net attrition models

### Coding/Technical Changes
- Partial multithreading support in stock and flow model
- Usage of standard HDF5 data storage types for better future inter-compatibility with other programming languages
- Porting of stock and flow deterministic model to Julia for better performance and memory management
- Pipeline with standardised input and output formats

### Miscellaneous
- Improved documentation and code organisation



