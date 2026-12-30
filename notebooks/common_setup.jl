# The setup code of the Smore.jl bridge paper notebooks.
#
# Everything here is specific to the paper, not to using Smore.jl: the synthetic complex model, the two reference
# methods the bridges are checked against (direct calibration and the CR overlap), the paper's tables and its figures. The
# notebooks include this file once, as `paper = include("common_setup.jl")`, and call what it provides as
# `paper.<name>`. You do not need to read it to follow the notebooks. Each file below starts with a short header
# that says what it holds.

module PaperSetup

using Smore
using CairoMakie, CSV, DataFrames, JLD2, StableRNGs, StatsBase, ForwardDiff, Distributions
using Statistics, LinearAlgebra, Printf

# what is fixed for the paper: the regimes and their θ*, the ABM's θ*, the noise SD
#   (paper.regimes, paper.abm_theta_star, paper.synthetic_sigma)
include("setup/constants.jl")

# the synthetic complex model: running it on the grid, its data, starting values of the SM fits
#   (paper.runSyntheticCM, paper.runSyntheticData, paper.startingValues)
include("setup/synthetic_cm.jl")

# the analysis: direct calibration, the CR overlap, and the four stages of each method compared with direct calibration
#   (paper.directCalibration, paper.crOverlap, paper.compare, paper.gateCounts, paper.stagesTable, paper.rankTable,
#    paper.allStages, paper.allRanks)
include("setup/analysis.jl")

# the agent-based model: its replicate trajectories, read from the PhysiCell simulations
#   (paper.abmTrajectories)
include("setup/abm.jl")

# the plot-ready tables in notebook_out/plot/ that every figure is drawn from: writing and reading them
#   (paper.writePlotTables, paper.casesDone)
include("setup/tables.jl")

# the figures; figure code only, which a notebook reader can skip
include("setup/figures/style.jl")          # palette, sizes, the case table, theme, layout and map helpers
include("setup/figures/case_figure.jl")    # Figs 4-7, one per case (paper.caseFigure)
include("setup/figures/fig3.jl")           # Fig 3, the models and the data (paper.modelsDataFigure)
include("setup/figures/fig8.jl")           # Fig 8, the summary across the cases (paper.summaryFigure)
include("setup/figures/supplement.jl")     # the supplement figures (paper.trajectoryFigure, paper.rankAgreementFigure,
                                           #   paper.sortedScoresFigure, paper.scoreVsChi2Figure)

end # module PaperSetup
