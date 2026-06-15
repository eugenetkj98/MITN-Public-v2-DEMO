from awsmap.workflow import Workflow, JuliaManifest, DockerImage

def create_workflow(wf: Workflow):
    # load config.toml file. Access variables using config["value"]
    config = wf.load_toml_config("configs/batch_config.toml")
    model_config = wf.load_toml_config("configs/model_config.toml")

    wf.init(
        name = "MITN_run",
        base = JuliaManifest(manifest_path="mitn_env_2/Manifest.toml", julia_version = "1.11")
    )

    # print("Commencing Step 20: Aggregate raster time series .csv \n")
    step20 = wf.add_task(
        name = "Aggregate_Raster_Timeseries",
        memory_mb = config["step20"]["memsize"],
        vcpus = config["step20"]["ncpus"],
        command = f"julia --threads={config["step20"]["ncpus"]} scripts/RasterAggregates/join_timeseries_aggregates_samples.jl",
    )
    # print("Completed Step 20 Successfully!")



    
