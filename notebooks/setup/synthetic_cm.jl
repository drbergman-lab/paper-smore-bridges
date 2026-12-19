# The synthetic complex model: logistic growth plus Gaussian noise. Running it on the grid, generating the data
# of a regime, and the starting values of the SM fits.
#
# Provides `paper.runSyntheticCM`, `paper.runSyntheticData` and `paper.startingValues`, which the notebooks of
# the three regimes call (the ABM notebook calls `paper.startingValues` too). In your own project, your CM and
# your data take the place of this file.

"""
    runSyntheticCM(r_axis, K_axis; times, n_rep) -> (points, counts)

Run the synthetic CM (logistic growth plus Gaussian noise) at every combination of `r_axis` and `K_axis`.
`points` is [n_grid_points × 2], one row per grid point (r_CM varies slowest); `counts` is
[n_times × n_rep × n_grid_points].
"""
function runSyntheticCM(r_axis, K_axis; times, n_rep)
	streams = length(r_axis) == 79 ? synthetic_streams : [(rows = eachindex(r_axis), seed = 20261110, skip = 0)]
	nK = length(K_axis)
	points = [[r for r in r_axis for K in K_axis] [K for r in r_axis for K in K_axis]]
	counts = Array{Float64}(undef, length(times), n_rep, size(points, 1))
	for stream in streams
		rng = StableRNG(stream.seed)
		for _ in 1:stream.skip
			randn(rng, length(times), n_rep)
		end
		order = [(i - 1) * nK + j for i in stream.rows for j in 1:nK]
		for k in order
			counts[:, :, k] = noisyCounts(rng, points[k, :], times, n_rep)
		end
		redrawNegatives!(view(counts, :, :, order), [points[k, :] for k in order], StableRNG(stream.seed + 1), times)
	end
	return (points = points, counts = counts)
end

"""One run of the synthetic CM at the regime's θ*, for the synthetic data: [n_times × n_rep]."""
function runSyntheticData(regime; times, n_rep)
	θ, seed = regimes[regime].theta_star, regimes[regime].data_seed
	counts = noisyCounts(StableRNG(seed), θ, times, n_rep)
	redrawNegatives!(reshape(counts, size(counts)..., 1), [θ], StableRNG(seed + 1), times)
	return counts
end

"""
    startingValues(data::CMData; N0) -> Matrix

A starting guess of (r, K) for each parameter set of `data`, one row each: r from the growth up to the first
observation, K from the last observation.
"""
function startingValues(data; N0)
	guess(μ, t) = [clamp(log(max(μ[1], N0 + 1) / N0) / t[1], 0.03, 0.9), clamp(1.05 * μ[end], 25.0, 1900.0)]
	return reduce(vcat, [guess(data.μ[:, 1, 1, k], data.times)' for k in 1:n_cm_param_sets(data)])
end

############ internal helpers ############

# The paper's random streams for its 79-row r axis: rows, seed, and replicate sets drawn from the stream first
const synthetic_streams = [(rows = 19:79, seed = 20261110, skip = 1), (rows = 18:-1:1, seed = 20261140, skip = 0)]

"""The synthetic CM without noise: logistic growth from `synthetic_N0` cells at θ = (r_CM, K_CM)."""
syntheticCurve(t, θ) = θ[2] / (1 + (θ[2] / synthetic_N0 - 1) * exp(-θ[1] * t))

noisyCounts(rng, θ, times, n_rep) = syntheticCurve.(times, Ref(θ)) .+ synthetic_sigma .* randn(rng, length(times), n_rep)

# A count cannot be negative: redraw every negative one until it is ≥ 0
function redrawNegatives!(counts, θs, rng, times)
	for I in CartesianIndices(counts)
		while counts[I] < 0
			counts[I] = syntheticCurve(times[I[1]], θs[I[3]]) + synthetic_sigma * randn(rng)
		end
	end
	return counts
end
