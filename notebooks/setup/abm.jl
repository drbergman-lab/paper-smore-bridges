# The agent-based model (ABM): reading its replicate trajectories from the finished PhysiCell simulations.
#
# Provides `paper.abmTrajectories`, which the ABM notebook calls after its simulations have run. The ABM itself
# is set up and run in the notebook, through PhysiCellModelManager.jl; this file only reads its output. The
# module PhysiCellModelManager is passed in as an argument, so the notebooks of the synthetic complex model do not
# load it.

"""
    abmTrajectories(pcmm, runs; obs_times) -> (times, counts, data_counts, data_at_obs)

Every replicate's live-cell count at every save time, read from the finished simulations. `pcmm` is the
PhysiCellModelManager module; `runs` holds the outputs of the grid's and the data's `run`, as `runs.grid` and
`runs.data`.

- `counts`: [save times × replicates × grid points]. The grid points are the monads of the grid's trial (one
  monad per CM parameter set, holding its replicates), in the row order of `CMSample(runs.grid)`.
- `data_counts`: [save times × replicates], the data's replicates.
- `data_at_obs`: `data_counts` at the observation times `obs_times` (hours).
- `times`: the save times, in hours.
"""
function abmTrajectories(pcmm, runs; obs_times)
	# monadsTable sorts the monads by their varied parameters, which is the row order of CMSample
	monads = pcmm.monadsTable(unique(pcmm.monadIDs(runs.grid.trial))).MonadID
	groups = [pcmm.simulationIDs(pcmm.Monad(id)) for id in monads]
	times, _ = replicateCounts(pcmm, groups[1])
	data_counts = replicateCounts(pcmm, pcmm.simulationIDs(runs.data.trial))[2]
	return (times = times, counts = cat([replicateCounts(pcmm, g)[2] for g in groups]...; dims = 3),
	        data_counts = data_counts, data_at_obs = data_counts[[findfirst(≈(τ), times) for τ in obs_times], :])
end

############ internal helpers ############

# save times (hours) and the live-cell count of each simulation in `ids`, one column per simulation
function replicateCounts(pcmm, ids)
	series = [pcmm.populationTimeSeries(pcmm.Simulation(id)) for id in ids]
	return series[1].time ./ 60, reduce(hcat, [Float64.(s["default"]) for s in series])
end
