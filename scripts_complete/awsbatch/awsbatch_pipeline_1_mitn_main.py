from awsmap.workflow import Workflow, JuliaManifest, DockerImage

def create_workflow(wf: Workflow):
    # load config.toml file. Access variables using config["value"]
    config = wf.load_toml_config("configs/batch_config.toml")
    model_config = wf.load_toml_config("configs/model_config.toml")

    wf.init(
        name = "MITN_run",
        base = JuliaManifest(manifest_path="mitn_env_2/Manifest.toml", julia_version = "1.11")
    )

    month_year_argslist = []
    for year in range(model_config["YEAR_NAT_START"], model_config["YEAR_NAT_END"]+1):
        for month in range(1,13):
            month_year_argslist.append(f"{year} {month}")

    s1_ncpus = config["step1"]["ncpus"]
    step1 = wf.add_task(
        name = "Household_Survey_Cleanup",
        memory_mb = config["step1"]["memsize"],
        vcpus = config["step1"]["ncpus"],
        is_spot = True,
        command = f"julia --threads={s1_ncpus} scripts/DataProcessing/SurveyCleaning/DataEng_SurveyDataCleanup.jl"
    )

    s2_ncpus = config["step2"]["ncpus"]
    step2 = wf.add_task(
        name = "Extract_Household_NPC_Metrics_National",
        memory_mb = config["step2"]["memsize"],
        vcpus = config["step2"]["ncpus"],
        is_spot = True,
        command = f"julia --threads={s2_ncpus} \"scripts/DataProcessing/National SNF/ExtractHouseholdMetrics.jl\" ",
        after = [step1]
    )

    step2b = wf.add_task(
        name = "Extract_and_Prep_Distribution_Data",
        memory_mb = config["step2"]["memsize"],
        vcpus = config["step2"]["ncpus"],
        is_spot = True,
        command = f"julia --threads={s2_ncpus} \"scripts/DataProcessing/Distribution Data Cleanup/dist_data_prep.jl\" ",
        after = [step2]
    )

    s3_ncpus = config["step3"]["ncpus"]
    step3 = wf.add_task(
        name = "National_NPC_SNF_Regression",
        memory_mb = config["step3"]["memsize"],
        vcpus = config["step3"]["ncpus"],
        command = f"julia --threads={s3_ncpus} scripts/NationalMITN/AWS_run_analysis_crop.jl "+"${ISO}",
        is_spot = True,
        after = [step2b],
        array_parameters = {
            "ISO": model_config["ISO_LIST"]
        }
    )

    s4_ncpus = config["step4"]["ncpus"]
    step4 = wf.add_task(
        name = "National_Access_SNF_Regression",
        memory_mb = config["step4"]["memsize"],
        vcpus = config["step4"]["ncpus"],
        command = f"julia --threads={s4_ncpus} scripts/NationalMITN/AWS_run_analysis_access.jl",
        after = [step3]
    )

    s5_ncpus = config["step5"]["ncpus"]
    step5 = wf.add_task(
        name = "National_NPC_SNF_Draws",
        memory_mb = config["step5"]["memsize"],
        vcpus = config["step5"]["ncpus"],
        command = f"julia --threads={s5_ncpus} scripts/NationalMITN/AWS_generate_crop_access_draws.jl "+"${ISO}",
        is_spot = True,
        after = [step4],
        array_parameters = {
            "ISO": model_config["ISO_LIST"]
        }
    )

    s6_ncpus = config["step6"]["ncpus"]
    step6a = wf.add_task(
        name = "National_NPC_SNF_Summarise_Attrition",
        memory_mb = config["step6"]["memsize"],
        vcpus = config["step6"]["ncpus"],
        command = f"julia --threads={s6_ncpus} \"scripts/DataProcessing/National SNF/SummariseNationalMITN_attrition.jl\" ",
        after = [step5]
    )

    step6b = wf.add_task(
        name = "National_NPC_SNF_Summarise_NetAge",
        memory_mb = config["step6b"]["memsize"],
        vcpus = config["step6b"]["ncpus"],
        command = f"julia --threads={s6_ncpus} \"scripts/DataProcessing/National SNF/SummariseNationalMITN_netage.jl\" "+"${ISO}",
        after = [step6a],
        is_spot = True,
        array_parameters = {
            "ISO": model_config["ISO_LIST"]
        }
    )

    s7_ncpus = config["step7"]["ncpus"]
    step7 = wf.add_task(
        name = "Subnational_Extract_Household_Data",
        memory_mb = config["step7"]["memsize"],
        vcpus = config["step7"]["ncpus"],
        command = f"julia --threads={s7_ncpus} \"scripts/DataProcessing/Subnational SNF/Subnational_ExtractHouseholdMetrics.jl\" ",
        is_spot = True,
        after = [step6b]
    )

    s8_ncpus = config["step8"]["ncpus"]
    step8 = wf.add_task(
        name = "Subnational_NPC_SNF_regression",
        memory_mb = config["step8"]["memsize"],
        vcpus = config["step8"]["ncpus"],
        command = f"julia --threads={s8_ncpus} scripts/SubnationalMITN/AWS_subnational_MITN_regression.jl "+"${ISO}",
        is_spot = True,
        after = [step7],
        array_parameters = {
            "ISO": model_config["ISO_LIST"]
        }
    )

    s9_ncpus = config["step9"]["ncpus"]
    step9 = wf.add_task(
        name = "Subnational_NPC_SNF_draws",
        memory_mb = config["step9"]["memsize"],
        vcpus = config["step9"]["ncpus"],
        command = f"julia --threads={s9_ncpus} scripts/SubnationalMITN/AWS_generate_crop_access_draws.jl "+"${ISO}",
        after = [step8],
        is_spot = True,
        array_parameters = {
            "ISO": model_config["ISO_LIST"]
        }
    )

    step9_admin2_dummy = wf.add_dummy_task(name="Step9_admin2-Step9b_Dummy_Intermediate", after = [step9])

    s9b_ncpus = config["step9b"]["ncpus"]
    step9b = wf.add_task(
        name = "Subnational_Mean_Net_Age_draws",
        memory_mb = config["step9b"]["memsize"],
        vcpus = config["step9b"]["ncpus"],
        command = f"julia --threads={s9b_ncpus} \"scripts/DataProcessing/Subnational SNF/extract_netage_timeseries.jl\" ",
        after = [step9_admin2_dummy]
    )

    # DO MULTITYPE PREDICTION HERE

    s9c_ncpus = config["step9c"]["ncpus"]
    step9c = wf.add_task(
        name = "SNF_Subnational_Mulitype_Distributions",
        memory_mb = config["step9c"]["memsize"],
        vcpus = config["step9c"]["ncpus"],
        command = f"julia --threads={s9c_ncpus} \"scripts/Summary SNF Multitype Outputs/SNF_multitype_extract_posterior_dist.jl\" ",
        after = [step9b]
    )

    s9d_ncpus = config["step9d"]["ncpus"]
    step9d = wf.add_task(
        name = "SNF_Subnational_Mulitype_NetCrop_Posterior",
        memory_mb = config["step9d"]["memsize"],
        vcpus = config["step9d"]["ncpus"],
        command = f"julia --threads={s9d_ncpus} \"scripts/Summary SNF Multitype Outputs/SNF_multitype_netcrop_posterior.jl\" ",
        after = [step9c]
    )

    s10_ncpus = config["step10"]["ncpus"]
    step10 = wf.add_task(
        name = "ExtractCovariates",
        memory_mb = config["step10"]["memsize"],
        vcpus = config["step10"]["ncpus"],
        command = f"julia --threads={s10_ncpus} \"scripts/DataProcessing/Spatial Disaggregation/spatial_prep_hh_data.jl\" ",
        after = [step9d]
    )

    s11_ncpus = config["step11"]["ncpus"]
    step11 = wf.add_task(
        name = "NormaliseCovariates_Collin",
        memory_mb = config["step11"]["memsize"],
        vcpus = config["step11"]["ncpus"],
        command = f"julia --threads={s11_ncpus} \"scripts/DataProcessing/Spatial Disaggregation/spatial_prep_pca_collin.jl\" ",
        after = [step10]
    )

    ##########################################
    # R-INLA MODELLING CODE
    ##########################################

    step12 = wf.add_task(
        name = "INLA_NPC_Regression",
        command = "Rscript scripts/INLA/INLA_regression_npc.R",
        base = DockerImage("rocker/geospatial:4.4.3"),
        memory_mb = config["step12"]["memsize"],
        vcpus = config["step12"]["ncpus"],
        after = [step11]
    )

    step12b = wf.add_task(
        name = "INLA_Deployment_Regression",
        command = "Rscript scripts/INLA/INLA_regression_deployment.R",
        base = DockerImage("rocker/geospatial:4.4.3"),
        memory_mb = config["step12"]["memsize"],
        vcpus = config["step12"]["ncpus"],
        after = [step11]
    )

    step12c = wf.add_task(
        name = "INLA_Use_Regression",
        command = "Rscript scripts/INLA/INLA_regression_use.R",
        base = DockerImage("rocker/geospatial:4.4.3"),
        memory_mb = config["step12"]["memsize"],
        vcpus = config["step12"]["ncpus"],
        after = [step11]
    )

    step13 = wf.add_task(
        name = "INLA_NPC_Sampling",
        command = "Rscript scripts/INLA/vis_models_npc.R ${YEAR}",
        base = DockerImage("rocker/geospatial:4.4.3"),
        memory_mb = config["step13"]["memsize"],
        vcpus = config["step13"]["ncpus"],
        after = [step12],
        array_parameters = {
            "YEAR": list(range(model_config["YEAR_NAT_START"], model_config["YEAR_NAT_END"] + 1)) 
        }
    )

    step13b = wf.add_task(
        name = "INLA_Deployment_Sampling",
        command = "Rscript scripts/INLA/vis_models_deployment.R ${YEAR}",
        base = DockerImage("rocker/geospatial:4.4.3"),
        memory_mb = config["step13"]["memsize"],
        vcpus = config["step13"]["ncpus"],
        after = [step12b],
        # after = [step13],
        array_parameters = {
            "YEAR": list(range(model_config["YEAR_NAT_START"], model_config["YEAR_NAT_END"] + 1)) 
        }
    )

    # step13b_dummy = wf.add_dummy_task(name="Step13b-Step13c_Dummy_Intermediate", after = [step13b])

    step13c = wf.add_task(
        name = "INLA_Use_Sampling",
        command = "Rscript scripts/INLA/vis_models_use.R ${monthyear_arg}",
        base = DockerImage("rocker/geospatial:4.4.3"),
        memory_mb = config["step13"]["memsize"],
        vcpus = config["step13"]["ncpus"],
        # after = [step12c],
        # after = [step13b_dummy],
        array_parameters = {
            "monthyear_arg": month_year_argslist  
        }
    )


    # ##########################################
    # # Construct Rasters
    # ##########################################


    # step13_step14_dummy = wf.add_dummy_task(name="Step13-Step14_Dummy_Intermediate", after = [step13,step13b,step13c])

    s14_ncpus = config["step14"]["ncpus"] 
    step14 = wf.add_task(
        name = "Construct_Final_ITN_Rasters",
        memory_mb = config["step14"]["memsize"],
        vcpus = config["step14"]["ncpus"],
        command = f"julia --threads={s14_ncpus} scripts/RasterMaps/samples_based_run/generate_final_rasters_samples.jl "+"${monthyear_arg}",
        # after = [step13c],
        # after = [step13_step14_dummy],
        array_parameters = {
            "monthyear_arg": month_year_argslist  
        }
    )

    s15_ncpus = config["step15"]["ncpus"] 
    step15 = wf.add_task(
        name = "Construct_Mean_Monthly_Rasters",
        memory_mb = config["step15"]["memsize"],
        vcpus = config["step15"]["ncpus"],
        command = f"julia --threads={s15_ncpus} scripts/RasterMaps/samples_based_run/calculate_mean_rasters.jl "+"${monthyear_arg}",
        after = [step14],
        array_parameters = {
            "monthyear_arg": month_year_argslist  
        }
    )

    step15b = wf.add_task(
        name = "Construct_Uncertainty_Monthly_Rasters",
        memory_mb = config["step15"]["memsize"],
        vcpus = config["step15"]["ncpus"],
        command = f"julia --threads={s15_ncpus} scripts/RasterMaps/samples_based_run/calculate_uncertainty_rasters.jl "+"${monthyear_arg}",
        after = [step15],
        array_parameters = {
            "monthyear_arg": month_year_argslist  
        }
    )

    step15_dummy = wf.add_dummy_task(name="Step15-Step16_Dummy_Intermediate", after = [step15b])

    s16_ncpus = config["step16"]["ncpus"] 
    step16 = wf.add_task(
        name = "Construct_Raster_Annual_Rasters",
        memory_mb = config["step16"]["memsize"],
        vcpus = config["step16"]["ncpus"],
        command = f"julia --threads={s16_ncpus} scripts/RasterMaps/samples_based_run/calculate_annual_aggregate_rasters.jl "+"${YEAR}",
        after = [step15_dummy],
        # is_spot = True,
        array_parameters = {
            "YEAR": list(range(model_config["YEAR_NAT_START"], model_config["YEAR_NAT_END"] + 1))
        }
    )



    
