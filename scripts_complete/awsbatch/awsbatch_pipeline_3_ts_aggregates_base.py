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


    # print("Commencing Step 17: Extract Continent level timeseries from generated rasters \n")
    step17 = wf.add_task(
        name = "Extract_Continent_Raster_Timeseries",
        memory_mb = config["step17"]["memsize"],
        vcpus = config["step17"]["ncpus"],
        command = f"julia --threads={config["step17"]["ncpus"]} scripts/RasterAggregates/raster_timeseries_aggregation_continent_samples.jl "+"${monthyear_arg}",
        is_spot = True,
        array_parameters = {
            "monthyear_arg": month_year_argslist  
        }
    )
    # print("Completed Step 17 Successfully!")

    # print("Commencing Step 18: Extract Country level timeseries from generated rasters \n")
    step18 = wf.add_task(
        name = "Extract_Country_Raster_Timeseries",
        memory_mb = config["step18"]["memsize"],
        vcpus = config["step18"]["ncpus"],
        command = f"julia --threads={config["step18"]["ncpus"]} scripts/RasterAggregates/raster_timeseries_aggregation_samples.jl "+"${monthyear_arg}",
        is_spot = True,
        array_parameters = {
            "monthyear_arg": month_year_argslist  
        }
    )
    # print("Completed Step 18 Successfully!")

    # print("Commencing Step 19: Extract admin1 timeseries from generated rasters \n")
    seq_step19_tasks = []
    filt_ISOs = sorted(list(set(model_config["ISO_LIST"]) - set(model_config["EXCLUSION_ISOS"])))[:]
    for ISO_i in range(1,len(filt_ISOs)+1):
        month_year_iso_argslist = []
        for year in range(model_config["YEAR_NAT_START"], model_config["YEAR_NAT_END"]+1):
            for month in range(1,13):
                month_year_iso_argslist.append(f"{year} {month} {filt_ISOs[ISO_i-1]}")

        taskname = f"Extract_Admin1_Raster_Timeseries_SPOT_{filt_ISOs[ISO_i-1]}"
        seq_step19_tasks.append(
            wf.add_task(
                        name = taskname,
                        memory_mb = config["step19"]["memsize"],
                        vcpus = config["step19"]["ncpus"],
                        command = f"julia --threads={config["step19"]["ncpus"]} scripts/RasterAggregates/raster_timeseries_aggregation_admin1_samples.jl "+"${monthyeariso_arg}",
                        is_spot = True,
                        array_parameters = {
                            "monthyeariso_arg": month_year_iso_argslist  
                        }
                    )
        )
    # print("Completed Step 19 Successfully!")



    
