"""
Author: Eugene Tan
Date Created: 11/24/2025
Last Updated: 11/24/2025
Make continent level raster plots of penalised use
"""
# %% Prep environment and subdirectories
include(pwd()*"/scripts/plotting_init_env.jl")

# %% Import filenames and directories from config file
include(pwd()*"/scripts/read_toml.jl")

# %% Import Public Packages
using DataFrames
using JLD2
using CSV
using ProgressBars
using GeoIO
using Rasters

# %% Maths packages
using LinearAlgebra
using StatsBase

# %% General useful functions
using DateConversions
using TS_filters

# %% Plot packages
using CairoMakie

# %% Plotting Theme and general settings
set_theme!(theme_minimal())

# General settings
fillalpha = 0.2
la = 0.5
lw = 2
label_fontsize = 25

# Plot color and limit settings
netage_clims = (0,2)
clims = (0,1)
cbar_size = 20
netage_cmap = :roma
sus_cmap = :navia
use_cmap = :devon
eff_use_cmap = :devon
penalty_cmap = :amp


#######################################################
# %% Choose years to plot snapshots of (4 Years per plot for Paper Main Body)
#######################################################
year_vals = [2006, 2012, 2018, 2024]

# Define raster filenames and import
netage_raster_filenames = ["netage_$(year)_mean.tif" for year in year_vals]
sus_raster_filenames = ["ir_$(year)_susceptibility.tif" for year in year_vals]
use_raster_filenames = ["use_$(year)_mean.tif" for year in year_vals]
eff_use_raster_filenames = ["eff_use_$(year)_mean.tif" for year in year_vals]
penalty_raster_filenames = ["use_penalty_$(year)_mean.tif" for year in year_vals]

netage_rasters = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"final_netage/annual/".*netage_raster_filenames), missingval = NaN)
sus_rasters = replace_missing.(Raster.(RAW_DATASET_DIR*"VAP_susceptibility/".*sus_raster_filenames), missingval = NaN)
use_rasters = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"final_use/mean/annual/".*use_raster_filenames), missingval = NaN)
eff_use_rasters = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"efficacy/effective_use/mean/annual/".*eff_use_raster_filenames), missingval = NaN)
penalty_rasters = replace_missing.(Raster.(OUTPUT_RASTERS_DIR.*"efficacy/use_penalty/annual/".*penalty_raster_filenames), missingval = NaN)

# %% Construct snapshot plot
# Make Figure and define axes
layout_resolution = (1000,1100)#(1000,1100)
fig = Figure(size = layout_resolution)

plot_axs = Matrix{Any}(undef, 5, length(year_vals))
for i in 1:length(year_vals)
    # Raster axes
    for j in 1:5
        ax = Axis(fig[j,i])
        hidedecorations!(ax)
        hidespines!(ax)
        plot_axs[j,i] = ax
    end
end
# Colorbar Axes: Four metrics: NPC, Access, Use, Utilisation
Colorbar(fig[1,5], limits = netage_clims, colormap = Reverse(netage_cmap), size = cbar_size, 
        ticklabelsize = 15, ticks = 0:0.5:3)
Colorbar(fig[2,5], limits = clims, colormap = sus_cmap, size = cbar_size, 
        ticklabelsize = 15, ticks = 0:0.2:1)
Colorbar(fig[3,5], limits = clims, colormap = use_cmap, size = cbar_size, 
        ticklabelsize = 15, ticks = 0:0.2:1)
Colorbar(fig[4,5], limits = clims, colormap = eff_use_cmap, size = cbar_size, 
        ticklabelsize = 15, ticks = 0:0.2:1)
Colorbar(fig[5,5], limits = clims, colormap = penalty_cmap, size = cbar_size, 
        ticklabelsize = 15, ticks = 0:0.2:1)

# Add Text labels
for i in 1:length(year_vals)
    Label(fig[0,i], "$(year_vals[i])", fontsize = label_fontsize,
            padding = (0,0,-10,-10,), tellwidth = false)
end
Label(fig[1,6], "Mean Net Age\n(Years)", fontsize = label_fontsize, rotation = pi/2,
        tellheight = false,)
Label(fig[2,6], "Susceptibility", fontsize = label_fontsize, rotation = pi/2,
        tellheight = false,)
Label(fig[3,6], "Use", fontsize = label_fontsize, rotation = pi/2,
        tellheight = false,)
Label(fig[4,6], "Effective Use", fontsize = label_fontsize, rotation = pi/2,
        tellheight = false,)
Label(fig[5,6], "Penalty", fontsize = label_fontsize, rotation = pi/2,
        tellheight = false,)

# Plot NPC rasters
for i in 1:length(year_vals)
    CairoMakie.plot!(plot_axs[1,i], netage_rasters[i]./12, colormap = Reverse(netage_cmap), colorrange = netage_clims)
    CairoMakie.plot!(plot_axs[2,i], sus_rasters[i], colormap = sus_cmap, colorrange = clims)
    CairoMakie.plot!(plot_axs[3,i], use_rasters[i], colormap = use_cmap, colorrange = clims)
    CairoMakie.plot!(plot_axs[4,i], eff_use_rasters[i], colormap = eff_use_cmap, colorrange = clims)
    CairoMakie.plot!(plot_axs[5,i], 1 .- penalty_rasters[i], colormap = penalty_cmap, colorrange = clims)
end

fig
# %% Save figure
# save(OUTPUT_PLOTS_DIR*"PaperFigures/Raster_snapshots.pdf", fig, pdf_version = "1.4")
save(OUTPUT_PLOTS_DIR*"PaperFigures/Raster_penalised_use.png", fig)
# save(OUTPUT_PLOTS_DIR*"PaperFigures/SI_RasterSnapshots/Raster_snapshots_$(year_vals[1])_$(year_vals[end]).png", fig)
fig

