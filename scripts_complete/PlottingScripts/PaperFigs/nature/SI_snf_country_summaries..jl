"""
Author: Eugene Tan
Date Created: 26/9/2025
Last Updated: 26/9/2025
Make country level summaries for Supplementary Information
"""
# %% Prep environment and subdirectories
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from config file
include(pwd()*"/scripts/read_toml.jl")

# %% Import Public Packages
using DataFrames
using Missings
using JLD2
using CSV
using ProgressBars

# %% Maths packages
using LinearAlgebra
using StatsBase
using NetLoss

# %% General useful functions
using DateConversions

# %% Plot packages
using LaTeXStrings
using CairoMakie

# %% Fig save dir
output_dir = OUTPUT_PLOTS_DIR*"PaperFigures/SNF_Summaries/"



####################################################
# %% Plotting Theme and general settings
####################################################
set_theme!(theme_minimal())

# Color settings
type_colors = [  colorant"#3C6E96", # cITN
            colorant"#C1434E", # LLIN
            # colorant"#71366A", # PBO
            colorant"#E8A045", # new PBO
            # colorant"#5E6F46", # G2
            # colorant"#FDBB5F", # ROYAL
            colorant"#418C87" #new DAI
            ];

coverage_colors = [  colorant"#0082C7", # NPC
            colorant"#E72A3D", # Access
            colorant"#538255", # Use
            colorant"#45332C", # Guidelines
            ];
color_dict = Dict("cITN" => colorant"#3C6E96",
                    "LLIN" => colorant"#C1434E",
                    "PBO" => colorant"#71366A",
                    "G2" => colorant"#5E6F46",
                    "ROYAL" => colorant"#FDBB5F")

# General settings
fillalpha = 0.2
la = 0.5
lw = 2
africa_lw = 1.4
titlesize = 23
labelsize = 18

####################################################
# %% Import Timeseries Country Draws
####################################################
data = CSV.read(OUTPUT_DIR*"coverage_timeseries/master_extraction.csv", DataFrame)
cluster_summaries = CSV.read(OUTPUT_DIR*"coverage_timeseries/bv_mitn_validation_values.csv", DataFrame)
survey_reconstructions =  CSV.read(OUTPUT_DIR*"coverage_timeseries/bv_mitn_survey_reconstructions.csv", DataFrame)
hh_data = CSV.read(OUTPUT_DATAPREP_DIR*HOUSEHOLD_NAT_SUMMARY_DATA_FILENAME, DataFrame)
####################################################
# %% Import Demography Country Draws
####################################################
# Max quarters to show in demography plot
max_age_quarters = 12

# Define list of countries to plot
ISO_list = String.(CSV.read(RAW_DATASET_DIR*ISO_LIST_FILENAME, DataFrame)[:,1])
exclusion_ISOs = EXCLUSION_ISOS
filt_ISOs = setdiff(ISO_list, exclusion_ISOs)

# Storage Variables
cumulative_net_age_demographics = Vector{Matrix{Float64}}(undef, length(filt_ISOs))
net_type_demographics = Vector{Matrix{Float64}}(undef, length(filt_ISOs))
net_names = Vector{Vector{String}}(undef, length(filt_ISOs))
# %%
Threads.@threads for ISO_i in ProgressBar(1:length(filt_ISOs))
    # Import sampled data
    ISO = filt_ISOs[ISO_i]

    pred_data = JLD2.load(OUTPUT_DIR*"multitype_predictions/$(ISO)_multitype_netcrop_predictions.jld2")

    NET_NAMES = pred_data["NET_NAMES"]
    n_net_types = length(NET_NAMES)

    # Calculate average net age matrix from imported samples
    A_BYNET = pred_data["admin0_A_MONTHLY_BYNET"]
    A_BYNET_TOTAL = sum(A_BYNET, dims = 3)[:,:,1]
    
    ##### Calculate age strata matrix for nets
    mean_net_age_matrix_BYNET = zeros(size(A_BYNET)[1], max_age_quarters, n_net_types)
    for i in 1:size(A_BYNET)[1] #current time
        for j in 1:i # All possible birth times
            for n in 1:n_net_types
                age_months = i-j
                age_quarter = (i-j)÷4
                age_index = min(age_quarter + 1, max_age_quarters)

                mean_net_age_matrix_BYNET[i,age_index,n] += A_BYNET[i,j,n]
            end
        end
    end

    mean_net_age_matrix_TOTAL = sum(mean_net_age_matrix_BYNET, dims = 3)[:,:]
    
    # Calculate cumulative net age matrix
    cumulative_net_age_matrix_BYNET = zeros(size(mean_net_age_matrix_BYNET))

    
    for strata_i in 1:size(mean_net_age_matrix_BYNET)[2]
        for n in 1:n_net_types
            # cumulative_net_age_matrix_BYNET[:,strata_i,n] = sum(mean_net_age_matrix_BYNET[:,end-(strata_i-1):end,n], dims = 2)
            cumulative_net_age_matrix_BYNET[:,strata_i,n] = sum(mean_net_age_matrix_BYNET[:,1:strata_i,n], dims = 2)
        end
    end

    cumulative_net_age_matrix_TOTAL = sum(cumulative_net_age_matrix_BYNET, dims = 3)[:,:]

    # Save to variable
    cumulative_net_age_demographics[ISO_i] = cumulative_net_age_matrix_TOTAL
    net_type_demographics[ISO_i] = pred_data["admin0_Γ_MONTHLY_BYNET"]
    net_names[ISO_i] = NET_NAMES
end

####################################################
# %% Define Figure for Summary Plot
####################################################


for ISO_i in 1:length(filt_ISOs)

    # Prep Figure and load ISO code
    fig = Figure(size = (1700,350))
    subfig_0 = fig[1,1] = GridLayout()
    subfig_1 = fig[1,2] = GridLayout()
    subfig_2 = fig[1,3] = GridLayout()
    subfig_3 = fig[1,4] = GridLayout()

    ISO = filt_ISOs[ISO_i]

    ####################################################
    # %% Plot Attrition Loss Functions for cITN and LLIN
    ####################################################

    # Calculation time domain for loss functions
    t_vals = 0:0.05:5

    # Load Datasets
    input_dict = load(OUTPUT_EXTRACTIONS_DIR*"crop/$(YEAR_NAT_START)_$(YEAR_NAT_END)/$(ISO)_$(YEAR_NAT_START)_$(YEAR_NAT_END)_cropextract.jld2")
    regression_dict = load(OUTPUT_REGRESSIONS_DIR*"crop/$(YEAR_NAT_START)_$(YEAR_NAT_END)/$(ISO)_$(YEAR_NAT_START)_$(YEAR_NAT_END)_cropchains.jld2")

    # Get Metadata and define bounds
    NET_NAMES = regression_dict["NET_NAMES"]
    n_nets = length(NET_NAMES)

    # Extract chain
    τ_chain = regression_dict["chain"][:,5:2:5+(length(NET_NAMES)-1)*2]
    κ_chain = regression_dict["chain"][:,6:2:6+(length(NET_NAMES)-1)*2]

    # Construct Axis
    ax = Axis(subfig_0[1,1],
                title = "$(ISO) ITN Attrition Curve",
                xlabel = "Years", 
                xticks = 0:0.5:5,
                # xticklabelrotation = pi/2,
                xlabelsize = 20,
                titlesize = 25,
                ylabel = "Survival Rate",
                yticks = (0:0.2:1),
                ylabelsize = 20
                )

    elems = []
    for net_type_i in 1:n_nets
        NET_NAME = NET_NAMES[net_type_i]
    
        # Calculate attrition curve samples
        attrition_curves = Matrix{Float64}(undef, size(τ_chain)[1], length(t_vals))
        attrition_curves_quantiles = Matrix{Float64}(undef, length(t_vals),3)

        for i in 1:size(τ_chain)[1]
            attrition_curves[i,:] = net_loss_compact.(t_vals, τ_chain[i,net_type_i], κ_chain[i,net_type_i])
        end

        for t in 1:length(t_vals)
            attrition_curves_quantiles[t,:] = quantile(attrition_curves[:,t], [0.025,0.5,0.975])
        end

        band!(ax, t_vals, attrition_curves_quantiles[:,1], attrition_curves_quantiles[:,3],
                color = (color_dict[NET_NAME], fillalpha))
        elem = lines!(ax, t_vals, attrition_curves_quantiles[:,2],
                linewidth = lw, color = color_dict[NET_NAME])
        push!(elems,elem)
    end

    Legend(subfig_0[1,1], elems, NET_NAMES[1:n_nets],
            halign = :right, 
            valign = :top,
            margin = (10,5,10,10),
            tellwidth = false, tellheight = false,
            labelsize = 15)

    ####################################################
    # %% Make Country Level Plot for ITN Coverage
    ####################################################
    # Process Household Data
    filt_hh_data = sort(hh_data[hh_data.ISO .== ISO,:], [order("year"), order("month")])
    hh_monthidx = monthyear_to_monthidx.(filt_hh_data.month, filt_hh_data.year, YEAR_START = YEAR_NAT_START)

    # Process Survey Reconstruction Data
    filt_rec_data = sort(survey_reconstructions[(survey_reconstructions.ISO .== ISO),:], [order("interview_year"), order("interview_month")])
    rec_monthidx =  monthyear_to_monthidx.(filt_rec_data.interview_month, filt_rec_data.interview_year, YEAR_START = YEAR_NAT_START)

    filt_hh_data
    filt_data = sort(data[(data.ISO .== ISO).&&(data.category .== "Admin0"),:], [order("year"), order("month")])

    npc_data = Array(filt_data[:, ["snf_npc_95lower","snf_npc_mean","snf_npc_95upper"]])
    access_data = Array(filt_data[:, ["snf_access_95lower","snf_access_mean","snf_access_95upper"]])

    n_months = size(npc_data)[1]
    ax = Axis(subfig_1[1,1],
                title = "$(ISO) ITN Metrics",
                xlabel = "Years", 
                xticks = (1:12:n_months, string.(YEAR_NAT_START:YEAR_NAT_END)),
                xticklabelrotation = pi/2,
                xlabelsize = 20,
                titlesize = 25,
                ylabel = "Coverage Metric",
                yticks = (0:0.2:1),
                ylabelsize = 20
                )

    # xlims!(5.3*12,n_months+0.5)
    ylims!(-0.02, 1.02)

    # NPC
    band!(ax, 1:n_months, npc_data[1:n_months,1], npc_data[1:n_months,3], color = (coverage_colors[1],fillalpha))
    lines!(ax, 1:n_months, npc_data[1:n_months,2], color = coverage_colors[1], linewidth = lw)
    scatter!(ax, hh_monthidx, filt_hh_data.NPC_mean, markersize = 8, color = coverage_colors[1])
    for i in 1:size(filt_hh_data)[1]
        lines!(ax, [hh_monthidx[i], hh_monthidx[i]], [(filt_hh_data[i,"NPC_mean"] + 2*filt_hh_data[i,"NPC_adj_se"]),(filt_hh_data[i,"NPC_mean"] - 2*filt_hh_data[i,"NPC_adj_se"])], linewidth = 1.5, color = (coverage_colors[1], 0.7))
    end


    # Access
    band!(ax, 1:n_months, access_data[1:n_months,1], access_data[1:n_months,3], color = (coverage_colors[2],fillalpha))
    lines!(ax, 1:n_months, access_data[1:n_months,2], color = coverage_colors[2], linewidth = lw)
    scatter!(ax, rec_monthidx, filt_rec_data.access, markersize = 8, color = coverage_colors[2])

    # Legend
    elems = [LineElement(color = coverage_colors[1], linewidth = lw), LineElement(color = coverage_colors[2], linewidth = lw)]
    Legend(subfig_1[1,1], elems, ["NPC", "Access"],
            halign = :left, 
            valign = :top,
            margin = (10,5,10,10),
            tellwidth = false, tellheight = false,
            labelsize = 15)
    ####################################################
    # %% Make Country Level Plot for Age Demography
    ####################################################
    n_months = size(cumulative_net_age_demographics[1])[1]



    ax = Axis(subfig_2[1,1],
                title = "$(ISO) Net Age Demography",
                titlesize = titlesize,
                xlabel = "Years", xlabelsize = labelsize,
                ylabel = "Net Crop (millions)", ylabelsize = labelsize,
                xticks = (1:12:n_months, string.(YEAR_NAT_START:YEAR_NAT_END)),
                xticklabelrotation = pi/2)
    legend_elems = Vector{Any}(undef, max_age_quarters)

    for strata_i in 1:max_age_quarters
        if strata_i == 1
            # legend_elems[strata_i] = band!(ax, 1:n_months, zeros(length(cumulative_net_age_demographics[ISO_i][:, strata_i]))./1e6, 
            #     cumulative_net_age_demographics[ISO_i][:, strata_i]./1e6,
            #     color = strata_i, colorrange = (1,max_age_quarters), colormap = Makie.reverse(cgrad(:roma)), alpha = 0.8)
            legend_elems[strata_i] = band!(ax, 1:n_months, zeros(length(cumulative_net_age_demographics[ISO_i][1:n_months, strata_i]))./1e6, 
                cumulative_net_age_demographics[ISO_i][1:n_months, strata_i]./1e6,
                color = strata_i, colorrange = (1,max_age_quarters), colormap = Makie.reverse(cgrad(:roma)), alpha = 0.8)
        else
            # legend_elems[strata_i] = band!(ax, 1:n_months, cumulative_net_age_demographics[ISO_i][:, strata_i-1]./1e6, 
            #     cumulative_net_age_demographics[ISO_i][:, strata_i]./1e6,
            #     color = strata_i, colorrange = (1,max_age_quarters), colormap = Makie.reverse(cgrad(:roma)), alpha = 0.8)
            legend_elems[strata_i] = band!(ax,1:n_months, cumulative_net_age_demographics[ISO_i][1:n_months, strata_i-1]./1e6, 
                cumulative_net_age_demographics[ISO_i][1:n_months, strata_i]./1e6,
                color = strata_i, colorrange = (1,max_age_quarters), colormap = Makie.reverse(cgrad(:roma)), alpha = 0.8)
        end
    end

    Legend(subfig_2[1,1], legend_elems,
            string.(1:max_age_quarters),
            "Net Age\n(Quarters)",
            tellheight = false, tellwidth = false,
            halign = :left, 
            valign = :top,
            margin = (10,5,10,5),
            patchsize = (15,8),
            rowgap = -3.5)

    ####################################################
    # %% Make Country Level Plot for Type Demography
    ####################################################

    n_months = size(net_type_demographics[1])[1]

    net_type_demographic = net_type_demographics[ISO_i]
    type_proportion = (net_type_demographic./repeat(sum(net_type_demographic, dims = 2)[:,1],1,size(net_type_demographic)[2])).*100

    ax = Axis(subfig_3[1,1],
                title = "$(ISO) Net Type Demography",
                titlesize = titlesize,
                xlabel = "Years", xlabelsize = labelsize,
                ylabel = "Net Crop Composition (%)", ylabelsize = labelsize,
                xticks = (1:12:n_months, string.(YEAR_NAT_START:YEAR_NAT_END)),
                xticklabelrotation = pi/2,
                yticks = 0:10:100)

    n_net_types = length(net_names[ISO_i])

    legend_elems = Vector{Any}(undef, n_net_types)
    type_proportion[findall(isnan.(type_proportion))] .= 0
        
    for strata_i in 1:n_net_types
        if strata_i == 1
            # legend_elems[strata_i] = band!(ax, 1:n_months, zeros(length(type_proportion[:, strata_i])), 
            #             sum(type_proportion[:,1:strata_i], dims = 2)[:,1],
            #             color = (colors[strata_i],0.8))
            legend_elems[strata_i] = band!(ax, 1:n_months, zeros(length(type_proportion[1:n_months, strata_i])), 
                        sum(type_proportion[1:n_months,1:strata_i], dims = 2)[:,1],
                        color = (type_colors[strata_i],0.8))
        else
            # legend_elems[strata_i] = band!(ax, 1:n_months, sum(type_proportion[:,1:strata_i-1], dims = 2)[:,1],
            #             sum(type_proportion[:,1:strata_i], dims = 2)[:,1],
            #             color = (colors[strata_i], 0.8))
            legend_elems[strata_i] = band!(ax, 1:n_months, sum(type_proportion[1:n_months,1:strata_i-1], dims = 2)[:,1],
                        sum(type_proportion[1:n_months,1:strata_i], dims = 2)[:,1],
                        color = (type_colors[strata_i], 0.8))
        end
    end
    # xlims!(ax, -12,n_months+12)

    Legend(fig[1,5], legend_elems,
                net_names[ISO_i],
                "Net Type",
                tellheight = false, tellwidth = true,
                margin = (5,0,5,0),
                patchsize = (15,8),
                rowgap = 1)

    ####################################################
    # %% Save Plot
    ####################################################
    save(output_dir*"$(ISO)_SNF_Summary.pdf", fig, pdf_version = "1.4")
end
