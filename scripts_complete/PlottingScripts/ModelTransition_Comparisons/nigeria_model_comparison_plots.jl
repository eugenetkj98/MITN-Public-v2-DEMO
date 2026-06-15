"""
Author: Eugene Tan
Date Created: 7/5/2026
Last Updated: 7/5/2026
Make Admin1 NPC and Access plots to compare Nigeria with and without more accurate distribution data
"""

# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from config file
include(pwd()*"/scripts/read_toml.jl")

# %% Import Plot Font size settings
include(pwd()*"/scripts/plot_settings.jl")

#######################################
# %% Load Packages
#######################################

# %% Import Public Packages
using DataFrames
using CSV
using JLD2
using CairoMakie
using StatsBase
using Distributions
using DateConversions

using NetCropModel
using NetLoss
#######################################
# %% Basic Plot Colours
#######################################
dist_colors = [colorant"#226F54"]
scatter_colors = [colorant"#15274E",colorant"#91000A"]
npc_colors = [colorant"#0082C7"]
access_colors = [colorant"#E72A3D"]

#######################################
# %% Load posterior draws run
#######################################
ISO = "MOZ"
mitn_run2_reg_outputs = JLD2.load("/mnt/efs/userdata/etan/mitn_outputs/MITN_RUN_03/outputs/regressions/subnational/$(ISO)_SUBNAT_NETCROP_2000_2000_2024_regression.jld2")
mitn_run2_samples = JLD2.load("/mnt/efs/userdata/etan/mitn_outputs/MITN_RUN_03/outputs/draws/subnational/$(ISO)_SUBNAT_draws.jld2")
mitn_nat_run2_samples = JLD2.load("/mnt/efs/userdata/etan/mitn_outputs/MITN_RUN_03/outputs/draws/national/crop_access/$(ISO)_$(YEAR_NAT_START)_$(YEAR_NAT_END)_post_crop_access.jld2")

run2_dicts = mitn_run2_reg_outputs["admin1_outputs"]
run2_samples = mitn_run2_samples["admin1_outputs"]

# True survey data for plotting
survey_filepath = OUTPUT_DATAPREP_DIR*HOUSEHOLD_SUBNAT_SUMMARY_DATA_FILENAME
survey_data = CSV.read(survey_filepath, DataFrame)

# Used just to get population level info
subnat_reg_dir = OUTPUT_REGRESSIONS_DIR*"subnational/"
subnat_reg_filename = "$(ISO)_SUBNAT_NETCROP_$(YEAR_NAT_START)_$(YEAR_SUBNAT_TRANS)_$(YEAR_NAT_END)_regression.jld2"
subnat_reg_data = JLD2.load(subnat_reg_dir*subnat_reg_filename)

#######################################
# %% Get metadata
#######################################
admin1_names = mitn_run2_reg_outputs["admin1_names"]
n_admin1 = length(admin1_names)

YEAR_START = mitn_run2_reg_outputs["YEAR_START_NAT"]
YEAR_TRANS = mitn_run2_reg_outputs["YEAR_START"]
YEAR_END = mitn_run2_reg_outputs["YEAR_END"]
n_months = length(run2_dicts[1]["FULL_POPULATION_MONTHLY"])
n_trans_months  = 12*(YEAR_END - YEAR_TRANS + 1)
n_years = YEAR_END - YEAR_START +1

n_rows = 3#5#4
n_cols = 4#8#4

#######################################
# %% Check National Level NPC data
#######################################

fig = Figure(size = (600,400))
ax = Axis(fig[1,1],
                title = "$(ISO)",
                xlabel = "Years", 
                xticks = (1:24:n_months, string.(YEAR_START:2:YEAR_END)),
                xticklabelrotation = pi/2,
                xlabelsize = LFS,
                titlesize = TFS,
                ylabel = "Net Crop",
                ylabelsize = LFS
                )

elem_1 = lines!(ax, mitn_nat_run2_samples["Γ_MONTHLY_mean_TOTAL"]./mitn_nat_run2_samples["POPULATION_MONTHLY"], linewidth = LW)
elem_2 = lines!(ax, mean(sum([run2_samples[admin1_i]["Γ_MONTHLY_TOTAL_samples"] for admin1_i in 1:n_admin1]), dims = 1)[1,:]./mitn_nat_run2_samples["POPULATION_MONTHLY"], linewidth = LW)
Legend(fig[1,1], [elem_1, elem_2], ["National", "Subnational"], tellwidth = false, tellheight = false, halign = :left, valign = :top, margin = (5,5,5,5))

save("scripts/PlottingScripts/ModelTransition_Comparisons/$(ISO)_Nat_Subnat_NPC_Comparison.pdf", fig)

fig
# #######################################
# # %% Extract ITN Coverage data
# #######################################

survey_npc = Matrix{Union{Missing, Float64}}(undef, n_admin1, n_months)
survey_npc_std = Matrix{Union{Missing, Float64}}(undef, n_admin1, n_months)
survey_access = Matrix{Union{Missing, Float64}}(undef, n_admin1, n_months)
run2_npc = zeros(n_admin1, 3, n_months)
run2_access = zeros(n_admin1, 3, n_months)
run2_dist = zeros(n_admin1, n_years)
run2_dist_annualised = zeros(n_admin1, n_months)

for admin1_i in 1:n_admin1
    # Get admin1 id
    area_id = run2_dicts[admin1_i]["area_id"]

    # Population volumes used for transitioning
    population = subnat_reg_data["admin1_outputs"][admin1_i]["FULL_POPULATION_MONTHLY"]

    ###################################
    # Get survey observation values
    ###################################
    survey_npc_vals = survey_data[survey_data.area_id .== area_id,"NPC_mean"]
    survey_npc_std_vals = survey_data[survey_data.area_id .== area_id,"NPC_adj_se"]
    survey_access_vals = survey_data[survey_data.area_id .== area_id,"access_mean"]
    survey_idxs = monthyear_to_monthidx.(survey_data[survey_data.area_id .== area_id,"month"], survey_data[survey_data.area_id .== area_id,"year"], YEAR_START = YEAR_START)
    
    survey_npc[admin1_i,survey_idxs] = survey_npc_vals
    survey_npc_std[admin1_i,survey_idxs] = survey_npc_std_vals
    survey_access[admin1_i,survey_idxs] = survey_access_vals
    run2_crop_samples = run2_samples[admin1_i]["Γ_MONTHLY_TOTAL_samples"]
    
    run2_npc_samples = run2_samples[admin1_i]["NPC_MONTHLY_TOTAL_samples"]
    run2_access_samples = run2_samples[admin1_i]["λ_ACCESS_samples"]

    if ISO == "NGA"
        admin1_population_monthly = run2_dicts[admin1_i]["FULL_POPULATION_MONTHLY"]
        admin1_population_annual = run2_dicts[admin1_i]["FULL_POPULATION_ANNUAL"][1:25]
        DISTRIBUTION_MONTHLY_BYNET = run2_dicts[admin1_i]["DISTRIBUTION_MONTHLY_BYNET"]
        DISTRIBUTION_ANNUAL_BYNET = run2_dicts[admin1_i]["ADJ_DISTRIBUTION_ANNUAL_BYNET"]
    
        # Back-Calculate approximate values for population values used in the MITN model (because I don't want to parse data again)
        original_population_matrix = repeat(run2_dicts[admin1_i]["FULL_POPULATION_MONTHLY"],1,size(run2_crop_samples)[1])'
        
        run2_dist[admin1_i,:] = (sum(DISTRIBUTION_MONTHLY_BYNET, dims = 2)[:]./(run2_dicts[admin1_i]["FULL_POPULATION_MONTHLY"]))[1:12:end]
        run2_dist_annualised[admin1_i,:] = vcat([repeat(sum(DISTRIBUTION_ANNUAL_BYNET, dims = 2)[:][[i]],12) for i in 1:size(DISTRIBUTION_ANNUAL_BYNET)[1]]...)./original_population_matrix[1,:]
    else
        admin1_population_monthly = run2_dicts[admin1_i]["FULL_POPULATION_MONTHLY"]
        admin1_population_annual = run2_dicts[admin1_i]["FULL_POPULATION_ANNUAL"][1:25]
        DISTRIBUTION_MONTHLY_BYNET = run2_dicts[admin1_i]["DISTRIBUTION_MONTHLY_BYNET"]
        DISTRIBUTION_ANNUAL_BYNET = run2_dicts[admin1_i]["ADJ_DISTRIBUTION_ANNUAL_BYNET"]

        run2_dist[admin1_i,:] = sum(DISTRIBUTION_ANNUAL_BYNET, dims = 2)[:]./admin1_population_annual
        run2_dist_annualised[admin1_i,:] = vcat([repeat(sum(DISTRIBUTION_ANNUAL_BYNET, dims = 2)[:][[i]],12) for i in 1:size(DISTRIBUTION_ANNUAL_BYNET)[1]]...)./admin1_population_monthly
    end
    
    for t in 1:size(run2_npc_samples)[2]

        run2_npc[admin1_i,[1,3],t] = quantile(run2_npc_samples[:,t], [0.025, 0.975])
        run2_npc[admin1_i,2,t] = mean(run2_npc_samples[:,t])

        run2_access[admin1_i,[1,3],t] = quantile(run2_access_samples[:,t], [0.025, 0.975])
        run2_access[admin1_i,2,t] = mean(run2_access_samples[:,t])
    end

end

#######################################
# %% SANITY CHECK 1: Distribution response parameter
#######################################
fig = Figure(size = (1000,400))
ax1 = Axis(fig[1,1], xlabel = "Years", ylabel = "Response per month",
            title = "Distribution Impulse Response",
            xlabelsize = LFS, ylabelsize = LFS, titlesize = 0.8*TFS)
ax2 = Axis(fig[1,2], xlabel = "Years", ylabel = "Response per month (95%CI)",
            title = "Distribution Impulse Response",
            xlabelsize = LFS, ylabelsize = LFS, titlesize = 0.8*TFS)
xlims!(ax1, -0.1,2.1)
xlims!(ax2, -0.1,2.1)

for admin1_i in 1:5
    μ_chain = run2_dicts[admin1_i]["μ_chain"]
    σ_chain = run2_dicts[admin1_i]["σ_chain"]

    t_vals = 0:0.01:5

    draws = []

    for i in 1:length(μ_chain)
        idx = rand(1:length(μ_chain))
        response_curve_draw = pdf(LogNormal(μ_chain[idx], σ_chain[idx]), t_vals)
        response_sum = sum(response_curve_draw)
        if isnan(response_sum)
            response_curve_draw .= 0
            response_curve_draw[1] = 1
        else
            response_curve_draw = response_curve_draw./sum(response_curve_draw)
        end
        push!(draws, response_curve_draw)
    end

    test_samples = hcat(draws...)'

    test_quantiles = Matrix{Float64}(undef, 3, size(test_samples)[2])
    for t in 1:size(test_samples)[2]
        try quantile(test_samples[:,t], [0.025, 0.975])
            test_quantiles[[1,3],t] =  quantile(test_samples[:,t], [0.025, 0.975])
        catch error
            if isa(error, ArgumentError)
                test_quantiles[[1,3],t] .= mean(test_samples[:,t])
            else
                println("Weird Error. Please check run.")
            end
        end
        test_quantiles[2,t]= mean(test_samples[:,t])
    end

    color = Makie.wong_colors()[admin1_i]

    lines!(ax1, t_vals,test_quantiles[2,:], color = color)

    band!(ax2, t_vals,test_quantiles[1,:], test_quantiles[3,:], alpha = 0.2, color = color)
    lines!(ax2, t_vals,test_quantiles[2,:], color = color)
end
vlines!(ax1, [SUBNAT_T_CUTOFF], linestyle = :dash, color = :red, linewidth = LW)
vlines!(ax2, [SUBNAT_T_CUTOFF], linestyle = :dash, color = :red, linewidth = LW)
save("scripts/PlottingScripts/ModelTransition_Comparisons/$(ISO)_distribution_impulse_response.pdf", fig)

fig
#######################################
# %% Make NPC Comparison Plots
#######################################
fig = Figure(size = (1920,1080))
for admin1_i in 1:n_admin1
    # Get subplot coordinates
    col_i = mod(admin1_i,n_cols)
    if col_i == 0
        col_i = n_cols
    end

    row_i = (admin1_i ÷ n_cols) + 1

    if col_i == n_cols
        row_i = row_i -1
    end

    # Make plot

    ax = Axis(fig[row_i,col_i],
                title = "$(admin1_names[admin1_i]) ITN Metrics",
                xlabel = "Years", 
                xticks = (1:24:n_months, string.(YEAR_START:2:YEAR_END)),
                xticklabelrotation = pi/2,
                xlabelsize = LFS*0.5,
                titlesize = TFS*0.5,
                ylabel = "NPC",
                yticks = (0:0.2:1),
                ylabelsize = LFS*0.5
                )
    ylims!(ax,-0.05, 1.05)


    band!(ax, 1:n_months, run2_npc[admin1_i,1,:], run2_npc[admin1_i,3,:], color = npc_colors[1], alpha = 0.25)
    elem_2 = lines!(ax, 1:n_months, run2_npc[admin1_i,2,:], linewidth = 0.9*LW, color = npc_colors[1])

    band!(ax, 1:n_months, zeros(n_months), run2_dist_annualised[admin1_i,:], color = dist_colors[1], alpha = 0.25)
    lines!(ax, 1:n_months, run2_dist_annualised[admin1_i,:], color = color = dist_colors[1])

    scatter!(ax, 1:n_months, survey_npc[admin1_i,:], markersize = 7, color = (scatter_colors[1], 0.5))
    errorbars!(ax, 1:n_months, survey_npc[admin1_i,:], 2*survey_npc_std[admin1_i,:];
                        color     = scatter_colors[1],
                        linewidth = 0.4*LW,
                        alpha = 0.7,
                        whiskerwidth = 8              # horizontal caps
                    )
end

save("scripts/PlottingScripts/ModelTransition_Comparisons/$(ISO)_Admin1_NPC_Comparison.pdf", fig)

fig

#######################################
# %% Make Access Comparison Plots
#######################################
fig = Figure(size = (1920,1080))

for admin1_i in 1:n_admin1

    # Get subplot coordinates
    col_i = mod(admin1_i,n_cols)
    if col_i == 0
        col_i = n_cols
    end

    row_i = (admin1_i ÷ n_cols) + 1

    if col_i == n_cols
        row_i = row_i -1
    end

    # Make plot

    ax = Axis(fig[row_i,col_i],
                title = "$(admin1_names[admin1_i]) ITN Metrics",
                xlabel = "Years", 
                xticks = (1:24:n_months, string.(YEAR_START:2:YEAR_END)),
                xticklabelrotation = pi/2,
                xlabelsize = LFS*0.5,
                titlesize = TFS*0.5,
                ylabel = "Access",
                yticks = (0:0.2:1),
                ylabelsize = LFS*0.5
                )

    band!(ax, 1:n_months, run2_access[admin1_i,1,:], run2_access[admin1_i,3,:], color = access_colors[1], alpha = 0.25)
    elem_2 = lines!(ax, 1:n_months, run2_access[admin1_i,2,:], linewidth = 0.9*LW, color = access_colors[1])

    band!(ax, 1:n_months, zeros(n_months), run2_dist_annualised[admin1_i,:], color = dist_colors[1], alpha = 0.25)
    lines!(ax, 1:n_months, run2_dist_annualised[admin1_i,:], color = color = dist_colors[1])

    scatter!(ax, 1:n_months, survey_access[admin1_i,:], markersize = 7, color = (scatter_colors[2], 0.5))
end

save("scripts/PlottingScripts/ModelTransition_Comparisons/$(ISO)_Admin1_Access_Comparison.pdf", fig)

fig

#######################################
# %% Make Attrition Plots
#######################################
n_samples = 100
fig = Figure(size = (1920,1080))
for admin1_i in 1:n_admin1
    # Get subplot coordinates
    col_i = mod(admin1_i,n_cols)
    if col_i == 0
        col_i = n_cols
    end

    row_i = (admin1_i ÷ n_cols) + 1

    if col_i == n_cols
        row_i = row_i -1
    end

    # Make plot

    ax = Axis(fig[row_i,col_i],
                title = "$(admin1_names[admin1_i]) ITN Metrics",
                xlabel = "Years",
                xlabelsize = LFS*0.5,
                titlesize = TFS*0.5,
                ylabel = "Survival Rate",
                yticks = (0:0.2:1),
                ylabelsize = LFS*0.5
                )
    ylims!(ax,-0.05, 1.05)

    # Calculate attrition curves
    t_vals = 0:0.1:5
    κ_chain = run2_dicts[admin1_i]["κ_chain"]
    τ_chain = run2_dicts[admin1_i]["τ_chain"]

    sampled_idx = rand(1:size(κ_chain)[1], 100)

    κ_sampled = κ_chain[sampled_idx,:]
    τ_sampled = τ_chain[sampled_idx,:]
    
    attrition_curve_samples = cat(
                                    hcat([net_loss_compact.(t_vals,κ_sampled[idx,1], τ_sampled[idx,1]) for idx in 1:n_samples]...)',
                                    hcat([net_loss_compact.(t_vals,κ_sampled[idx,2], τ_sampled[idx,2]) for idx in 1:n_samples]...)',
                                    dims = 3)

    attrition_curve_vals = Array{Float64}(undef, 3, length(t_vals),2)

    for net_type_i in 1:size(attrition_curve_samples)[3]
        for t in 1:size(attrition_curve_samples)[2]
            attrition_curve_vals[[1,3],t,net_type_i] = quantile(attrition_curve_samples[:,t,net_type_i], [0.025, 0.975])
            attrition_curve_vals[2,t,net_type_i] = mean(attrition_curve_samples[:,t,net_type_i])
        end
    end
    
    colors = [access_colors[1],npc_colors[1]]
    elems = []
    for net_type_i in 1:size(attrition_curve_samples)[3]
        band!(ax, t_vals, attrition_curve_vals[1,:,net_type_i], attrition_curve_vals[3,:,net_type_i], color = colors[net_type_i], alpha = 0.25)
        push!(elems,lines!(ax, t_vals, attrition_curve_vals[2,:,net_type_i], linewidth = 0.9*LW, color = colors[net_type_i]))
    end
    
    Legend(fig[row_i,col_i], elems, ["cITN", "LLIN"], valign = :bottom, halign = :left, tellwidth = false, tellheight = false,
                margin = (5,5,5,5))
end

save("scripts/PlottingScripts/ModelTransition_Comparisons/$(ISO)_Admin1_Attrition.pdf", fig)

fig
