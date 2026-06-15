# """
# Author: Eugene Tan
# Date Created: 15/1/2026
# Last Updated: 15/1/2026
# Make plots to compare country use penalty (efficiency) due to age and IR effects
# """

#######################################
# %% Load Packages and environments
#######################################

# %% Prep environment and subdirectories
# include(pwd()*"/scripts/plotting_init_env.jl")
include(pwd()*"/scripts/init_env.jl")

# %% Import filenames and directories from config file
include(pwd()*"/scripts/read_toml.jl")

# %% Import Plot Font size settings
include(pwd()*"/scripts/plot_settings.jl")

# %% Import Public Packages
using DataFrames
using CSV
using StatsBase

# %%
using JLD2

# %% General useful functions
using DateConversions

# %% Plot packages
using CairoMakie
using ColorSchemes

# %% Plotting Theme and general settings
set_theme!(theme_latexfonts())

# colors = [  colorant"#0082C7", # Full ITN Use
#             colorant"#823791", # Fully Penalised Use
#             colorant"#538255", # No IR Penalised Use
#             ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[5],
#             ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[4],
#             ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[3],
#             ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[2]
#             ]

# %% Plot save directory
output_dir = "/mnt/efs/userdata/etan/mitn_outputs/output_plots/PaperFigures/PenalisedUse/"

#######################################
# %% Load Required Data
#######################################

# Raw and penalised use time series
use_data = CSV.read(OUTPUT_DIR*"coverage_timeseries/master_extraction_counterfactual.csv", DataFrame)

# Net demography data
age_breakdown_data = CSV.read(OUTPUT_DIR*"coverage_timeseries/agebreakdown_multitype_timeseries.csv", DataFrame)
type_breakdown_data = CSV.read(OUTPUT_DIR*"coverage_timeseries/netcrop_multitype_timeseries.csv", DataFrame)

#######################################
# %% Post-process data for timeseries
#######################################
# Get country and time metadata
ISO_list = ISO_LIST
exclusion_ISOs = EXCLUSION_ISOS
filt_ISOs = setdiff(ISO_list, exclusion_ISOs)
YEAR_START = 2006
YEAR_END = YEAR_NAT_END
YEAR_VALS = YEAR_START:YEAR_END

# Prepare storage variables averaged over years
use_monthly = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS)*12)
use_annual = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS))
efficacy_monthly = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS)*12)
IR_efficacy_monthly = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS)*12) # IR Marginal Efficacy
Age_efficacy_monthly = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS)*12) # Age Marginal Efficacy
efficacy_annual = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS))
IR_efficacy_annual = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS)) # IR Marginal Efficacy
Age_efficacy_annual = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS)) # Age Marginal Efficacy
nextGen_prop = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS))
nextGen_3year_prop = Array{Float64}(undef, length(filt_ISOs), length(YEAR_VALS))
nextGen_bool = Array{Bool}(undef, length(filt_ISOs))


# # Calculate efficacy rates for each country
for year_i in 1:length(YEAR_VALS)
    year = YEAR_VALS[year_i]
    for ISO_i in 1:length(filt_ISOs)

        ISO = filt_ISOs[ISO_i]

        # Calculate Use and Efficacy Rate and store in variable
        # use_data_slice = Matrix(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), ["raster_use_mean","raster_eff_use_mean"]]) # Extract data
        use_monthly[ISO_i,(12*(year_i-1)+1):(12*(year_i-1)+12)] = (use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_use_mean"])#use_data_slice[:,1]
        use_annual[ISO_i,year_i] = mean(use_monthly[ISO_i,(12*(year_i-1)+1):(12*(year_i-1)+12)])#mean(use_data_slice[:,1])

        efficacy_monthly[ISO_i,(12*(year_i-1)+1):(12*(year_i-1)+12)] = (use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_eff_use_mean"])./(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_use_mean"]) #use_data_slice[:,2]./use_data_slice[:,1]
        IR_efficacy_monthly[ISO_i,(12*(year_i-1)+1):(12*(year_i-1)+12)] = (use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_eff_use_noIR_mean"])./(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_use_mean"]) #use_data_slice[:,2]./use_data_slice[:,1]
        Age_efficacy_monthly[ISO_i,(12*(year_i-1)+1):(12*(year_i-1)+12)] = (use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_eff_use_maxage_6_mean"])./(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_use_mean"]) #use_data_slice[:,2]./use_data_slice[:,1]
        
        efficacy_annual[ISO_i,year_i] = mean(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_eff_use_mean"])./mean(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_use_mean"])
        IR_efficacy_annual[ISO_i,year_i] = mean(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_eff_use_noIR_mean"])./mean(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_use_mean"])
        Age_efficacy_annual[ISO_i,year_i] = mean(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_eff_use_maxage_6_mean"])./mean(use_data[(use_data.ISO .== ISO) .&& (use_data.year .== year), "raster_use_mean"])

        # Calculate proportion of new nets in distribution
        type_breakdown_filt_data = type_breakdown_data[(type_breakdown_data.iso .== ISO) .&& (type_breakdown_data.year .== year),["Total Nets", "PBO", "DAI"]]
        n_total_nets = sum(type_breakdown_data[(type_breakdown_data.iso .== ISO) .&& (type_breakdown_data.year .== year),"Total Nets"])
        n_nextGen_nets = sum(Matrix(type_breakdown_data[(type_breakdown_data.iso .== ISO) .&& (type_breakdown_data.year .== year),["PBO", "DAI"]]))

        n_total_nets_3year = sum(type_breakdown_data[(type_breakdown_data.iso .== ISO) .&& (type_breakdown_data.year .>= year-2) .&& (type_breakdown_data.year .<= year),"Total Nets"])
        n_nextGen_nets_3year = sum(Matrix(type_breakdown_data[(type_breakdown_data.iso .== ISO) .&& (type_breakdown_data.year .>= year-2) .&& (type_breakdown_data.year .<= year),["PBO", "DAI"]]))
        nextGen_prop[ISO_i, year_i] = n_nextGen_nets/n_total_nets
        nextGen_3year_prop[ISO_i, year_i] = n_nextGen_nets_3year/n_total_nets_3year
        
        if isnan(nextGen_prop[ISO_i, year_i])
            nextGen_prop[ISO_i, year_i] = 0
        end

        if isnan(nextGen_3year_prop[ISO_i, year_i])
            nextGen_3year_prop[ISO_i, year_i] = 0
        end
    end
end

# Determine/categorise countries by whether they used next gen nets
for ISO_i in 1:length(filt_ISOs)
    ISO = filt_ISOs[ISO_i]
    
    # Check composition and assign bool as required
    data_slice = type_breakdown_data[type_breakdown_data.iso .== ISO,:]
    nextGen_bool[ISO_i] = sum(Matrix(data_slice[:,["PBO","DAI"]])) > 0
end

#######################################
# %% Calculate specific values for plotting
#######################################

# Reference years to calculate values from
YEAR_REF = 2018
YEAR_TEST = 2024

# Calculate required year indexes
idx_1 = (YEAR_REF - YEAR_START)+1
idx_2 = (YEAR_TEST - YEAR_START)+1

# Get required plotting values
efficacy_vals = efficacy_annual[:,idx_2]
Δ_efficacy_vals = efficacy_annual[:,idx_2] .- efficacy_annual[:,idx_1]
use_vals = use_annual[:,idx_2]
Δ_use_vals = use_annual[:,idx_2] .- use_annual[:,idx_1]

IR_efficacy_vals = IR_efficacy_annual[:,idx_2]
Age_efficacy_vals = Age_efficacy_annual[:,idx_2]
nextGen_prop_vals = nextGen_prop[:, idx_2]
nextGen_3year_prop_vals = nextGen_3year_prop[:, idx_2]

#######################################
# %% Plot 1: Scatter Plot of Country by use of next-Gen, and impact of IR
#######################################
# Color offset
red_cmap = cgrad([get(ColorSchemes.Reds_8, 0.4), get(ColorSchemes.Reds_8, 1)])
blue_cmap = cgrad([get(ColorSchemes.Blues_8, 0.4), get(ColorSchemes.Blues_8, 1)])

# Construct Axes
fig = Figure(size = (800,500))
ax = Axis(fig[1,1], 
            xlabel = L"Efficacy $(2024)$", ylabel = L"$\Delta$Efficacy $(%$(YEAR_TEST) - %$(YEAR_REF))$",
            xlabelsize = LFS, ylabelsize = LFS,
            xticklabelsize  = TLFS, yticklabelsize  = TLFS, 
            )
xlims!(ax, 0.4,1.02)
ylims!(ax, -0.4, 0.4)
hidespines!(ax, :b, :t, :r) # only top and right

hlines!(ax, 0, color = :black, linewidth = 1.3)

# Make Plots

# Plot cases with next Gen nets

scatter!(ax, efficacy_vals[findall(nextGen_bool)], Δ_efficacy_vals[findall(nextGen_bool)],
            color = use_vals[findall(nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
            colormap = red_cmap,
            markersize = 10
            )

scatter!(ax, efficacy_vals[findall(.!nextGen_bool)], Δ_efficacy_vals[findall(.!nextGen_bool)],
            color = use_vals[findall(.!nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
            colormap =  blue_cmap,
            markersize = 10
            )

# MarkerLabels
text!(efficacy_vals[findall(nextGen_bool)] .+ 0.01, Δ_efficacy_vals[findall(nextGen_bool)] .+ 0.01, 
        text = filt_ISOs[findall(nextGen_bool)], fontsize = 14,
        color = use_vals[findall(nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
        colormap = red_cmap)

text!(efficacy_vals[findall(.!nextGen_bool)] .+ 0.01, Δ_efficacy_vals[findall(.!nextGen_bool)] .+ 0.01, 
        text = filt_ISOs[findall(.!nextGen_bool)], fontsize = 14,
        color = use_vals[findall(.!nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
        colormap = blue_cmap)

scatter_markers = [MarkerElement(color = get(red_cmap, 1), marker = :circle), MarkerElement(color = get(blue_cmap, 1), marker = :circle)]

Legend(fig[1,1], scatter_markers, ["LLIN + PBO/DAI","LLIN only"], 
        margin = (5,5,5,5),
        halign = :right, valign = :bottom,
        tellwidth = false, tellheight = false,
        labelsize = LFS*0.7)

Colorbar(fig[1,2], limits = (0,ceil(maximum(use_vals), digits = 1)), colormap = red_cmap, ticklabelsvisible = false)
Colorbar(fig[1,3], limits = (0,ceil(maximum(use_vals), digits = 1)), colormap = blue_cmap,
                label = L"Use $(\xi)$", labelsize = LFS)

# Super title
Label(fig[0,:], "Efficacy Trends by Country", fontsize = TFS, tellheight = true,  tellwidth = false, padding = (0,0,0,0))

fig

# %% Save figure
save(output_dir*"national_efficacy_scatter_trend.pdf", fig, pdf_version = "1.4")

#######################################
# %% Plot 2: Bar Plot sorted by country for Adjusted Effective Use
#######################################

# Color offset
red_cmap = cgrad([get(ColorSchemes.Reds_8, 0.4), get(ColorSchemes.Reds_8, 1)])
blue_cmap = cgrad([get(ColorSchemes.Blues_8, 0.4), get(ColorSchemes.Blues_8, 1)])

# Construct Axes
fig = Figure(size = (600,500))
ax = Axis(fig[1,1], 
            xlabel = L"Efficacy$$", ylabel = L"Use $(\xi)$",
            xlabelsize = LFS, ylabelsize = LFS,
            xticklabelsize  = TLFS, yticklabelsize  = TLFS, 
            )
xlims!(ax, 0.38,1.05)
ylims!(ax, -0.02, 0.85)
# hidespines!(ax, :b, :t, :r) # only top and right

# hlines!(ax, 0, color = :black, linewidth = 1.3)

# Make Plots

# Plot cases with next Gen nets

scatter!(ax, efficacy_vals[findall(nextGen_bool)], use_vals[findall(nextGen_bool)],
            color = use_vals[findall(nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
            colormap = red_cmap,
            markersize = 10
            )

scatter!(ax, efficacy_vals[findall(.!nextGen_bool)], use_vals[findall(.!nextGen_bool)],
            color = use_vals[findall(.!nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
            colormap =  blue_cmap,
            markersize = 10
            )

# MarkerLabels
text!(efficacy_vals[findall(nextGen_bool)] .+ 0.01, use_vals[findall(nextGen_bool)] .+ 0.01, 
        text = filt_ISOs[findall(nextGen_bool)], fontsize = 14,
        color = use_vals[findall(nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
        colormap = red_cmap)

text!(efficacy_vals[findall(.!nextGen_bool)] .+ 0.01, use_vals[findall(.!nextGen_bool)] .+ 0.01, 
        text = filt_ISOs[findall(.!nextGen_bool)], fontsize = 14,
        color = use_vals[findall(.!nextGen_bool)], colorrange = (0,ceil(maximum(use_vals), digits = 1)),
        colormap = blue_cmap)

scatter_markers = [MarkerElement(color = get(red_cmap, 1), marker = :circle), MarkerElement(color = get(blue_cmap, 1), marker = :circle)]

# Super title
Label(fig[0,:], "Efficacy Trends by Country", fontsize = TFS, tellheight = true,  tellwidth = false, padding = (0,0,0,0))
fig

# %% Save fig
save(output_dir*"national_efficacy_scatter_trend_2.pdf", fig, pdf_version = "1.4")


#######################################
# %% Plot 3: Efficacy Trajectories
#######################################

# Define list of countries to plot
ISO_list = ISO_LIST
exclusion_ISOs = EXCLUSION_ISOS
filt_ISOs = setdiff(ISO_list, exclusion_ISOs)

# %% Plot 1: IR Effects
fig = Figure(size = (1920,1200))

axes = []
figwidth = 7
for i in 1:length(filt_ISOs)
    row = ((i-1)÷(figwidth))+1
    col = i - figwidth*(row-1)
    ax = Axis(fig[row, col], title = "$(filt_ISOs[i])", xlabel = L"Efficacy", ylabel = L"Use $(\xi)$")
    push!(axes, ax)
end
xlims!.(axes, 0.38, 1.05)
ylims!.(axes, -0.02, 0.98)

for i in 1:length(filt_ISOs)
    n_years = YEAR_END - YEAR_START +1
    n_months = n_years*12

    
    # band!(ax, 1:n_months, filt_data[:,"raster_use_95lower"], filt_data[:,"raster_use_95upper"],
    #         color = (colors[1], FA))
    if nextGen_bool[i]
        lines!(axes[i], efficacy_monthly[i,:], use_monthly[i,:], linewidth = LW, color = 1:n_months, colormap = red_cmap)
    else
        lines!(axes[i], efficacy_monthly[i,:], use_monthly[i,:], linewidth = LW, color = 1:n_months, colormap = blue_cmap)
    end
end
fig


# %%
save(OUTPUT_PLOTS_DIR*"PaperFigures/PenalisedUse/Admin0_Efficacy_Trajectories.pdf", fig)


#######################################
# %% Plot 4: Scatter Plot of Country separating IR and Age Effects
#######################################
# Color offset
prop_cmap = cgrad([get(ColorSchemes.Blues_8, 0.9), get(ColorSchemes.Reds_8, 0.9)])
# Construct Axes
fig = Figure(size = (800,500))
ax = Axis(fig[1,1], 
            xlabel = L"IR Marginal Efficacy $(2024)$", ylabel = L"Age Marginal Efficacy $(2024)$",
            xlabelsize = LFS, ylabelsize = LFS,
            xticklabelsize  = TLFS, yticklabelsize  = TLFS, 
            )
xlims!(ax, 0.38,1.05)
ylims!(ax, 0.68, 1.05)
# hidespines!(ax, :b, :t, :r) # only top and right

hlines!(ax, 0, color = :black, linewidth = 1.3)

# Make Plots

# Plot cases with next Gen nets

scatter!(ax, Age_efficacy_vals, IR_efficacy_vals, 
            color = nextGen_3year_prop_vals, colorrange = (0,ceil(maximum(nextGen_3year_prop_vals), digits = 1)),
            colormap = prop_cmap,
            markersize = 10
            )

# MarkerLabels
text!(Age_efficacy_vals .+ 0.01, IR_efficacy_vals .+ 0.01, 
        text = filt_ISOs, fontsize = 14,
        color = nextGen_prop_vals, colorrange = (0,ceil(maximum(nextGen_prop), digits = 1)),
        colormap = prop_cmap)

Colorbar(fig[1,2], limits = (0,ceil(maximum(nextGen_3year_prop_vals), digits = 1)), colormap = prop_cmap, 
                    label = L"3 Year DistributionProportion PBO+DAI$$", labelsize = 0.8*LFS, ticklabelsize = TLFS)
fig
# Super title
Label(fig[0,:], "Marginal Efficacy Attributions by Country", fontsize = 0.7TFS, tellheight = true,  tellwidth = false, padding = (0,0,0,0))


save(output_dir*"national_efficacy_scatter_decoupled.pdf", fig, pdf_version = "1.4")
fig

#######################################
# %% Plot 4a: Scatter Plot of Country separating IR and Age Effects from 2018-2024
#######################################
# Color offset
prop_cmap = cgrad([get(ColorSchemes.Blues_8, 0.9), get(ColorSchemes.Reds_8, 0.9)])
# Construct Axes
fig = Figure(size = (800,500))
ax = Axis(fig[1,1], 
            xlabel = L"$\Delta$ Use $(2024-2018)$", ylabel = L"$\Delta$ Efficacy $(2024-2018)$",
            xlabelsize = LFS, ylabelsize = LFS,
            xticklabelsize  = TLFS, yticklabelsize  = TLFS, 
            )
xlims!(ax, -0.55,0.55)
ylims!(ax, -0.22, 0.33)
# hidespines!(ax, :b, :t, :r) # only top and right

hlines!(ax, 0, color = :black, linewidth = 1.3)

# Make Plots

# Plot cases with next Gen nets

scatter!(ax, Δ_use_vals, Δ_efficacy_vals, 
            color = nextGen_3year_prop_vals, colorrange = (0,ceil(maximum(nextGen_3year_prop_vals), digits = 1)),
            colormap = prop_cmap,
            markersize = 10
            )

# MarkerLabels
text!(Δ_use_vals .+ rand(length(Δ_efficacy_vals)).*0.01, Δ_efficacy_vals .+ rand(length(Δ_efficacy_vals)).*0.01, 
        text = filt_ISOs, fontsize = 14,
        color = nextGen_prop_vals, colorrange = (0,ceil(maximum(nextGen_prop), digits = 1)),
        colormap = prop_cmap)

Colorbar(fig[1,2], limits = (0,ceil(maximum(nextGen_3year_prop_vals), digits = 1)), colormap = prop_cmap, 
                    label = L"3 Year DistributionProportion PBO+DAI$$", labelsize = 0.8*LFS, ticklabelsize = TLFS)
# Super title
Label(fig[0,:], "Efficacy and Use Trends", fontsize = 0.7TFS, tellheight = true,  tellwidth = false, padding = (0,0,0,0))

save(output_dir*"national_efficacy_scatter_trends.pdf", fig, pdf_version = "1.4")

fig
#######################################
# %% Plot 5: Independence of Age and IR Effects
#######################################
# Construct Axes
fig = Figure(size = (600,600))
ax = Axis(fig[1,1], 
            xlabel = L"Multiplicative Marginal Efficacy$$", ylabel = L"True Efficacy$$",
            xlabelsize = LFS, ylabelsize = LFS,
            xticklabelsize  = TLFS, yticklabelsize  = TLFS, 
            )
xlims!(ax, -0.05,1.05)
ylims!(ax, -0.05, 1.05)

# Make Plots
# Plot cases with next Gen nets
scatter!(ax, (Age_efficacy_annual.*IR_efficacy_annual)[:], efficacy_annual[:],
            markersize = 10)
lines!(ax, [0,1], [0,1], linewidth = LW, linestyle = :dash, color = :black)

# Super title
Label(fig[0,:], L"$$Independence Test for\\Age and IR Effects", fontsize = TFS, tellheight = true,  tellwidth = false, padding = (0,0,0,0))

fig

# %% Save figure
save(output_dir*"efficacy_marginals_independence.pdf", fig, pdf_version = "1.4")

#######################################
# %% Plot 6: Trajectories of Efficacy Breakdown over time
#######################################

# Define list of countries to plot
ISO_list = ISO_LIST
exclusion_ISOs = EXCLUSION_ISOS
filt_ISOs = setdiff(ISO_list, exclusion_ISOs)

# %% Plot 1: IR Effects
fig = Figure(size = (1920,1200))

axes = []
figwidth = 7
for i in 1:length(filt_ISOs)
    row = ((i-1)÷(figwidth))+1
    col = i - figwidth*(row-1)
    ax = Axis(fig[row, col], title = "$(filt_ISOs[i])", 
                xlabel = L"Years", ylabel = L"Attribution",
                xticks = (1:12:n_months+12, string.(YEAR_START:YEAR_END+1)),
                xticklabelrotation = pi/2)
    push!(axes, ax)
end
# xlims!.(axes, 0.38, 1.05)
ylims!.(axes, -0.02, 1.02)



for i in 1:length(filt_ISOs)
    n_years = YEAR_END - YEAR_START +1
    n_months = n_years*12

    true_penalty = 1 .- efficacy_monthly[i,:]
    IR_penalty = 1 .- Age_efficacy_monthly[i,:]
    Age_penalty = 1 .- IR_efficacy_monthly[i,:]
    
    lines!(axes[i], 1:n_months, IR_penalty./true_penalty, linewidth = LW, color = :red)
    lines!(axes[i], 1:n_months, Age_penalty./true_penalty, linewidth = LW, color = :blue)
end

# Add Legend
i_legend = length(filt_ISOs)+1
row_legend = ((i_legend-1)÷(figwidth))+1
col_legend = i_legend - figwidth*(row_legend-1)

Legend(fig[row_legend, col_legend],
        [LineElement(linewidth = LW, color = :red), LineElement(linewidth = LW, color = :blue)],
        ["IR Attribution", "Age Attribution"],
        tellwidth = false, tellheight = false)

fig

# %% Save figure
save(output_dir*"penalty_attributions_country.pdf", fig, pdf_version = "1.4")