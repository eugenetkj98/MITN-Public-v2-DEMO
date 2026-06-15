"""
Author: Eugene Tan
Date Created: 11/24/2025
Last Updated: 11/24/2025
Plot penalised use time series
"""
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

# %%
using JLD2


# lookup_dict = JLD2.load("datasets/EIR_lookup_matrix.jld2")
# EIR_mat = lookup_dict["EIR_mat"]

# %% Maths packages
# using LinearAlgebra
# using StatsBase

# %% General useful functions
using DateConversions
using TS_filters

# %% Plot packages
using CairoMakie
using ColorSchemes

# %% Plotting Theme and general settings
# set_theme!(theme_minimal())
set_theme!(theme_latexfonts())

colors_1 = [  colorant"#0082C7", # Full ITN Use
            colorant"#2E1E0F", # No IR Penalised Use
            colorant"#538255", # Fully Penalised Use
            colorant"#C3423F",
            colorant"#6F3C67" #All young nets (i.e. no Age effects)
            ]

colors_2 = [
            ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[5],
            ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[4],
            ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[3],
            ColorScheme(get(ColorSchemes.lajolla, range(0.0, 1.0, length=6)))[2]
            ]


# General settings
fillalpha = 0.2
la = 0.5
lw = 2
label_fontsize = 25

# %% Load Data
data = CSV.read(OUTPUT_DIR*"coverage_timeseries/master_extraction_counterfactual.csv", DataFrame)

# %% Filter data to continental
filt_data = sort!(data[(data.ISO .== "XXX").&&(data.year .>= 2006),:], [order(:year), order(:month)])
YEAR_START, YEAR_END = minimum(filt_data.year),maximum(filt_data.year)
n_years = YEAR_END - YEAR_START +1
n_months = n_years*12

# ######################################
# # %% Plot Continent Level Net Use Metrics (TAS SPECIAL REQUEST)
# ######################################

# fig = Figure(size = (600,400))
# ax = Axis(fig[1,1],
#         # title = "Continent ITN Metrics",
#         xlabel = "Years", 
#         xticks = (1:12:n_months+12, string.(YEAR_START:YEAR_END+1)),
#         xticklabelrotation = pi/2,
#         xticklabelsize = TLFS,
#         yticklabelsize = TLFS,
#         xlabelsize = LFS,
#         titlesize = TFS,
#         ylabel = "Use Metrics",
#         yticks = (0:0.1:1),
#         ylabelsize = LFS,
#         xgridvisible = true,
#         ygridvisible = true)
# # xlims!.(ax, 5*12, n_months + 12)
# ylims!(ax, -0.02, 1.02)


# # band!(ax, 1:n_months, filt_data[:,"raster_use_95lower"], filt_data[:,"raster_use_95upper"],
# #         color = (colors_1[1], FA))
# lines!(ax, 1:n_months, filt_data[:,"raster_use_mean"], color = colors_1[1], linewidth = LW)


# # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_95lower"], filt_data[:,"raster_eff_use_95upper"],
# #         color = (colors_1[2], FA))
# lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_mean"], color = colors_1[2], linewidth = LW)


# Legend(fig[1,1], [LineElement(linewidth = LW, color = colors_1[1]),
#                     LineElement(linewidth = LW, color = colors_1[2])],
#                 [L"Unadjusted ITN Use$$", 
#                 L"Efficacy Adjusted Use$$"], 
#                 tellheight = false, tellwidth = false,
#                 halign = :right, valign = :bottom,
#                 margin = (8,8,8,8), padding = (3,3,3,3),
#                 rowgap = -1)


# save(OUTPUT_PLOTS_DIR*"PaperFigures/PenalisedUse/Continent_penalised_use_TOTAL_effects.pdf", fig)

# fig

######################################
# %% Plot Continent Level Net Use Metrics
######################################

# %% Plot 1: IR Effects
fig = Figure(size = (600,400))
ax = Axis(fig[1,1],
        # title = "Continent ITN Metrics",
        xlabel = "Years", 
        xticks = (1:12:n_months+12, string.(YEAR_START:YEAR_END+1)),
        xticklabelrotation = pi/2,
        xticklabelsize = TLFS,
        yticklabelsize = TLFS,
        xlabelsize = LFS,
        titlesize = TFS,
        ylabel = "Use Metrics",
        yticks = (0:0.05:1),
        ylabelsize = LFS,
        xgridvisible = true,
        ygridvisible = true)
# xlims!.(ax, 5*12, n_months + 12)
ylims!(ax, -0.02, 0.52)


# band!(ax, 1:n_months, filt_data[:,"raster_use_95lower"], filt_data[:,"raster_use_95upper"],
#         color = (colors[1], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_use_mean"], color = colors_1[1], linewidth = LW)


# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_95lower"], filt_data[:,"raster_eff_use_95upper"],
#         color = (colors[2], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_mean"], color = colors_1[2], linewidth = LW)


# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_noNextGen_95lower"], filt_data[:,"raster_eff_use_noNextGen_95upper"],
#         color = (colors[3], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_6_mean"], color = colors_1[5], linestyle = :dot, linewidth = LW)

# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_noNextGen_95lower"], filt_data[:,"raster_eff_use_noNextGen_95upper"],
#         color = (colors[3], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_noNextGen_mean"], color = colors_1[3], linestyle = :dot, linewidth = LW)

# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_noIR_95lower"], filt_data[:,"raster_eff_use_noIR_95upper"],
#         color = (colors[3], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_noIR_mean"], color = colors_1[4], linestyle = :dot, linewidth = LW)

band!(ax,1:n_months, filt_data[:,"raster_eff_use_maxage_6_mean"], filt_data[:,"raster_use_mean"], color = (colors_1[5], 0.2))
band!(ax,1:n_months, filt_data[:,"raster_eff_use_maxage_6_mean"], filt_data[:,"raster_use_mean"],
        color = Makie.LinePattern(; direction=Vec2(-1, 1), linecolor = colors_1[5], width = 0.5))
# band!(ax,1:n_months, filt_data[:,"raster_eff_use_noIR_mean"], filt_data[:,"raster_use_mean"], color = (colors_1[4], 0.2))
band!(ax,1:n_months, filt_data[:,"raster_eff_use_noIR_mean"], filt_data[:,"raster_use_mean"], 
        color = Makie.LinePattern(; direction=Vec2(1, 1), linecolor = colors_1[4], width = 0.5))
band!(ax,1:n_months, filt_data[:,"raster_eff_use_noNextGen_mean"], filt_data[:,"raster_eff_use_mean"], color = (colors_1[3], 0.2))


Legend(fig[1,1], [LineElement(linewidth = LW, color = colors_1[1]),
                    LineElement(linewidth = LW, color = colors_1[2]),
                    [PolyElement(color = (colors_1[5], 0.2), strokecolor = colors_1[5], strokewidth = 1,
                                    points = Point2f[(0, 0.75), (1, 0.75), (1, 0.3), (0, 0.3)]),
                    PolyElement(color = Makie.LinePattern(; direction=Vec2(-1, 1), linecolor = colors_1[5], width = 0.5), 
                                    strokecolor = colors_1[5], strokewidth = 0,
                                    points = Point2f[(0, 0.75), (1, 0.75), (1, 0.3), (0, 0.3)])],
                    # LineElement(linewidth = LW, color = colors_1[5], linestyle = :dot),
                    [PolyElement(color = (colors_1[4], 0.2), strokecolor = colors_1[4], strokewidth = 1,
                                    points = Point2f[(0, 0.75), (1, 0.75), (1, 0.3), (0, 0.3)]),
                    PolyElement(color = Makie.LinePattern(; direction=Vec2(1, 1), linecolor = colors_1[4], width = 0.5), 
                                    strokecolor = colors_1[4], strokewidth = 0,
                                    points = Point2f[(0, 0.75), (1, 0.75), (1, 0.3), (0, 0.3)])],
                    # LineElement(linewidth = LW, color = colors_1[3], linestyle = :dot),
                    [PolyElement(color = (colors_1[3], 0.2), strokecolor = colors_1[3], strokewidth = 1,
                                    points = Point2f[(0, 0.75), (1, 0.75), (1, 0.3), (0, 0.3)])],

                    # LineElement(linewidth = LW, color = colors_1[3], linestyle = :dot)
                    ],
                [L"Unadjusted ITN Use$$", 
                L"Efficacy Adjusted Use$$", 
                L"$$CF 1: No Age Effects",
                L"$$CF 2: No IR",
                L"$$CF 3: No PBO/DAI"], 
                tellheight = false, tellwidth = false,
                halign = :right, valign = :bottom,
                margin = (8,8,8,8), padding = (3,3,3,3),
                rowgap = -1)

# save(OUTPUT_PLOTS_DIR*"PaperFigures/PenalisedUse/Continent_penalised_use_Counterfactuals.pdf", fig)

fig



# %% Plot 2: Age Effects
fig = Figure(size = (600,400))
ax = Axis(fig[1,1],
        # title = "Continent ITN Metrics",
        xlabel = "Years", 
        xticks = (1:12:n_months+12, string.(YEAR_START:YEAR_END+1)),
        xticklabelrotation = pi/2,
        xticklabelsize = TLFS,
        yticklabelsize = TLFS,
        xlabelsize = LFS,
        titlesize = TFS,
        ylabel = "Use Metrics",
        yticks = (0:0.05:1),
        ylabelsize = LFS,
        xgridvisible = true,
        ygridvisible = true)
# xlims!.(ax, 5*12, n_months + 12)
ylims!(ax, -0.02, 0.52)


# band!(ax, 1:n_months, filt_data[:,"raster_use_95lower"], filt_data[:,"raster_use_95upper"],
#         color = (colors[1], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_use_mean"], color = colors_1[1], linewidth = LW)

# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_95lower"], filt_data[:,"raster_eff_use_95upper"],
#         color = (colors[2], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_mean"], color = colors_1[2], linewidth = LW)

# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_6_95lower"], filt_data[:,"raster_eff_use_maxage_6_95upper"],
#         color = (colors[4], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_6_mean"], color = colors_2[1], linewidth = LW)


# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_12_95lower"], filt_data[:,"raster_eff_use_maxage_12_95upper"],
#         color = (colors[5], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_12_mean"], color = colors_2[2], linewidth = LW)


# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_18_95lower"], filt_data[:,"raster_eff_use_maxage_18_95upper"],
#         color = (colors[6], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_18_mean"], color = colors_2[3], linewidth = LW)


# band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_24_95lower"], filt_data[:,"raster_eff_use_maxage_24_95upper"],
#         color = (colors[7], FA))
lines!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_24_mean"], color = colors_2[4], linewidth = LW)

Legend(fig[1,1], [LineElement(linewidth = LW, color = colors_1[1]),
                    LineElement(linewidth = LW, color = colors_1[2]),
                    LineElement(linewidth = LW, color = colors_2[1]),
                    LineElement(linewidth = LW, color = colors_2[2]),
                    LineElement(linewidth = LW, color = colors_2[3]),
                    LineElement(linewidth = LW, color = colors_2[4])],
                [L"Unadjusted ITN Use$$", 
                L"Efficacy Adjusted Use$$", 
                L"$$Capped Net Age (6 mths)",
                L"$$Capped Net Age (12 mths)",
                L"$$Capped Net Age (18 mths)",
                L"$$Capped Net Age (24 mths)"], 
                tellheight = false, tellwidth = false,
                halign = :right, valign = :bottom, 
                margin = (8,8,8,8), padding = (3,3,3,3),
                rowgap = -1)



fig
save(OUTPUT_PLOTS_DIR*"PaperFigures/PenalisedUse/Continent_penalised_use_Age_Effects.pdf", fig)


######################################
# %% Plot Country Level Net Use Metrics
######################################


# %% Define list of countries to plot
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
    ax = Axis(fig[row, col], title = "$(filt_ISOs[i])")
    push!(axes, ax)
end

for i in 1:length(filt_ISOs)
    filt_data = sort!(data[(data.ISO .== filt_ISOs[i]).&&(data.year .>= 2006),:], [order(:year), order(:month)])
    YEAR_START, YEAR_END = minimum(filt_data.year),maximum(filt_data.year)
    n_years = YEAR_END - YEAR_START +1
    n_months = n_years*12


    # band!(ax, 1:n_months, filt_data[:,"raster_use_95lower"], filt_data[:,"raster_use_95upper"],
    #         color = (colors[1], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_use_mean"], color = colors_1[1], linewidth = LW)


    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_95lower"], filt_data[:,"raster_eff_use_95upper"],
    #         color = (colors[2], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_mean"], color = colors_1[2], linewidth = LW)

    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_noNextGen_95lower"], filt_data[:,"raster_eff_use_noNextGen_95upper"],
    #         color = (colors[3], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_noNextGen_mean"], color = colors_1[3], linestyle = :dot, linewidth = LW)

    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_noIR_95lower"], filt_data[:,"raster_eff_use_noIR_95upper"],
    #         color = (colors[3], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_noIR_mean"], color = colors_1[4], linestyle = :dot, linewidth = LW)

    band!(axes[i],1:n_months, filt_data[:,"raster_eff_use_noIR_mean"], filt_data[:,"raster_use_mean"], color = (colors_1[4], 0.2))
    band!(axes[i],1:n_months, filt_data[:,"raster_eff_use_noNextGen_mean"], filt_data[:,"raster_eff_use_mean"], color = (colors_1[3], 0.2))

    # # band!(ax, 1:n_months, filt_data[:,"raster_use_95lower"], filt_data[:,"raster_use_95upper"],
    # #         color = (colors[1], FA))
    # lines!(axes[i], 1:n_months, filt_data[:,"raster_use_mean"], color = colors[1])


    # # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_95lower"], filt_data[:,"raster_eff_use_95upper"],
    # #         color = (colors[2], FA))
    # lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_mean"], color = colors[2])


    # # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_noIR_95lower"], filt_data[:,"raster_eff_use_noIR_95upper"],
    # #         color = (colors[3], FA))
    # lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_noIR_mean"], color = colors[3])


    # # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_6_95lower"], filt_data[:,"raster_eff_use_maxage_6_95upper"],
    # #         color = (colors[4], FA))
    # lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_6_mean"], color = colors[4])


    # # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_12_95lower"], filt_data[:,"raster_eff_use_maxage_12_95upper"],
    # #         color = (colors[5], FA))
    # lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_12_mean"], color = colors[5])


    # # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_18_95lower"], filt_data[:,"raster_eff_use_maxage_18_95upper"],
    # #         color = (colors[6], FA))
    # lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_18_mean"], color = colors[6])


    # # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_24_95lower"], filt_data[:,"raster_eff_use_maxage_24_95upper"],
    # #         color = (colors[7], FA))
    # lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_24_mean"], color = colors[7])
end

i= length(filt_ISOs)
leg_row = ((i-1)÷(figwidth))+1
leg_col = i - figwidth*(row-1)+1
Legend(fig[leg_row,leg_col],[LineElement(linewidth = LW, color = colors_1[1]),
                    LineElement(linewidth = LW, color = colors_1[2]),
                    LineElement(linewidth = LW, color = colors_1[3], linestyle = :dot),
                    LineElement(linewidth = LW, color = colors_1[4], linestyle = :dot)],
                [L"Unadjusted ITN Use$$", 
                L"Efficacy Adjusted Use$$", 
                L"$$CF 1: No DAI or PBO",
                L"$$CF 2: No IR"], 
                tellheight = false, tellwidth = false,
                padding = (3,3,3,3),
                rowgap = -1)

save(OUTPUT_PLOTS_DIR*"PaperFigures/PenalisedUse/Admin0_penalised_use_IR_Effects.pdf", fig)

fig

# %% Plot 1: Age Effects
fig = Figure(size = (1920,1200))

axes = []
figwidth = 7
for i in 1:length(filt_ISOs)
    row = ((i-1)÷(figwidth))+1
    col = i - figwidth*(row-1)
    ax = Axis(fig[row, col], title = "$(filt_ISOs[i])")
    push!(axes, ax)
end

for i in 1:length(filt_ISOs)
    filt_data = sort!(data[(data.ISO .== filt_ISOs[i]).&&(data.year .>= 2006),:], [order(:year), order(:month)])
    YEAR_START, YEAR_END = minimum(filt_data.year),maximum(filt_data.year)
    n_years = YEAR_END - YEAR_START +1
    n_months = n_years*12


    # band!(ax, 1:n_months, filt_data[:,"raster_use_95lower"], filt_data[:,"raster_use_95upper"],
    #         color = (colors[1], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_use_mean"], color = colors_1[1], linewidth = LW)

    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_95lower"], filt_data[:,"raster_eff_use_95upper"],
    #         color = (colors[2], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_mean"], color = colors_1[2], linewidth = LW)

    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_6_95lower"], filt_data[:,"raster_eff_use_maxage_6_95upper"],
    #         color = (colors[4], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_6_mean"], color = colors_2[1], linewidth = LW)


    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_12_95lower"], filt_data[:,"raster_eff_use_maxage_12_95upper"],
    #         color = (colors[5], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_12_mean"], color = colors_2[2], linewidth = LW)


    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_18_95lower"], filt_data[:,"raster_eff_use_maxage_18_95upper"],
    #         color = (colors[6], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_18_mean"], color = colors_2[3], linewidth = LW)


    # band!(ax, 1:n_months, filt_data[:,"raster_eff_use_maxage_24_95lower"], filt_data[:,"raster_eff_use_maxage_24_95upper"],
    #         color = (colors[7], FA))
    lines!(axes[i], 1:n_months, filt_data[:,"raster_eff_use_maxage_24_mean"], color = colors_2[4], linewidth = LW)
end

i= length(filt_ISOs)
leg_row = ((i-1)÷(figwidth))+1
leg_col = i - figwidth*(row-1)+1
Legend(fig[leg_row,leg_col],[LineElement(linewidth = LW, color = colors_1[1]),
                    LineElement(linewidth = LW, color = colors_1[2]),
                    LineElement(linewidth = LW, color = colors_2[1]),
                    LineElement(linewidth = LW, color = colors_2[2]),
                    LineElement(linewidth = LW, color = colors_2[3]),
                    LineElement(linewidth = LW, color = colors_2[4])],
                [L"Unadjusted ITN Use$$", 
                L"Efficacy Adjusted Use$$", 
                L"$$Capped Net Age (6 mths)",
                L"$$Capped Net Age (12 mths)",
                L"$$Capped Net Age (18 mths)",
                L"$$Capped Net Age (24 mths)"], 
                tellheight = false, tellwidth = false,
                padding = (3,3,3,3),
                rowgap = -1)

save(OUTPUT_PLOTS_DIR*"PaperFigures/PenalisedUse/Admin0_penalised_use_Age_Effects.pdf", fig)

fig

