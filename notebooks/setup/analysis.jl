# The analysis: the two reference answers the method is checked against (brute force and the CR overlap), and the
# comparison of the three methods with brute force at four stages (no filter, gate only, gate + elbow, gate +
# best τ).
#
# Provides `paper.bruteForce`, `paper.crOverlap`, `paper.compare`, `paper.gateCounts`, `paper.stagesTable` and
# `paper.rankTable`, which the case notebooks call, and `paper.allStages` and `paper.allRanks`, which the summary
# notebook calls. Read this file to see how the paper scores the method.

############ brute force ############

"""
    bruteForce(data_grid, data) -> (chi2, dchi2, accepted, best)

No surrogate: χ² of each grid point's mean CM output against the data's mean, in units of the data's SD.
A grid point is a brute-force point if Δχ² = χ² − min χ² ≤ 5.99.
"""
function bruteForce(data_grid, data)
	d, s = vec(data.μ[:, :, :, 1]), vec(data.σ[:, :, :, 1])
	chi2 = vec(sum(((reshape(data_grid.μ, length(d), :) .- d) ./ s) .^ 2; dims = 1))
	dchi2 = chi2 .- minimum(chi2)
	return (chi2 = chi2, dchi2 = dchi2, accepted = dchi2 .<= q_joint, best = argmin(chi2))
end

############ confidence region (CR) overlap ############

"""
    crOverlap(problem_grid, fit_grid, problem_data, data_profiles) -> (scores, information_data)

The confidence region (CR) overlap score of every grid point: the Jaccard index of its joint 95% confidence region
in SM-parameter space and the data's, on a 2600 × 2000 lattice over the prior range. This is the best a
region-overlap method can do. `data_profiles` is the data's `ProfileLikelihoodResult`, which holds the data's fit.
"""
function crOverlap(problem_grid, fit_grid, problem_data, data_profiles)
	lattice = smLattice(problem_grid)
	bank = smBank(problem_grid, lattice)
	cells = findall(regionMask(bank, problem_data, 1, data_profiles.log_likelihood))
	n = n_cm_param_sets(problem_grid.data)
	intersection = zeros(Int, n)
	Threads.@threads for k in 1:n
		slice = SmoreBase._sliceCmParamSet(problem_grid.data, k)
		threshold = -fit_grid.errors[k] - q_joint / 2
		intersection[k] = count(I -> logLik(bank, problem_grid, slice, I[1], I[2]) >= threshold, cells)
	end
	scores = zeros(n)
	for k in findall(>(0), intersection)     # a grid point with no cell in the data's region scores 0
		area = count(regionMask(bank, problem_grid, k, -fit_grid.errors[k]))
		scores[k] = intersection[k] / (area + length(cells) - intersection[k])
	end
	return (scores = scores, information_data = dataInformation(problem_data, data_profiles.parameters))
end

############ the comparison: four stages for each method ############

"""
    compare(key; cm_sample, problem_grid, fit, uq, problem_data, replicates, theta_star, post_box, post_trace, cr, brute)

Put one case together for the paper's tables and figures. For each method (CR overlap, box bridge, trace bridge)
it works out four stages: no filter (raw score > 0), gate only, gate + elbow (the proposed algorithm), and gate + the
threshold with the best Jaccard index against brute force. `key` is "round", "correlated", "k_unidentified" or "ABM".
"""
function compare(key; cm_sample, problem_grid, fit, uq, problem_data, replicates, theta_star, post_box, post_trace, cr, brute)
	name = key == "ABM" ? "ABM" : regimes[key].name
	open_ci = [any(openSides(u)) for u in uq]
	raw = Dict("CR overlap" => cr.scores, "box bridge" => post_box.scores, "trace bridge" => post_trace.scores)
	gate = applyGate(post_box)          # the gate uses only the CIs, so one pass mask serves all three methods
	stages = Dict(m => filterStages(raw[m], gate.pass, brute.accepted) for m in methodNames)
	stage_table, rank_table = DataFrame(), DataFrame()
	for m in methodNames
		s = stages[m]
		for stage in 1:4
			a = s.accepted[stage]
			push!(stage_table, (case = name, method = m, stage = stage, stage_name = stageNames[stage], tau = s.tau[stage],
			                    tau_to = stage == 4 ? s.sweep.best_tau_to : NaN, n_accepted = count(a),
			                    jaccard = jaccardIndex(a, brute.accepted), n_bf = count(brute.accepted),
			                    bf_found = count(a .& brute.accepted), bf_missed = count(brute.accepted .& .!a),
			                    extra = count(a .& .!brute.accepted),
			                    extra_closed = count(a .& .!brute.accepted .& .!open_ci),
			                    extra_open = count(a .& .!brute.accepted .& open_ci),
			                    max_dchi2 = count(a) == 0 ? NaN : maximum(brute.dchi2[a]),
			                    note = stage == 3 ? s.elbow.note : ""))
		end
		in_raw, in_gated = (s.raw .> 0) .| brute.accepted, (s.gated .> 0) .| brute.accepted
		push!(rank_table, (case = name, method = m, rs_raw = corspearman(s.raw[in_raw], -brute.chi2[in_raw]),
		                   n_raw = count(in_raw), rs_gated = corspearman(s.gated[in_gated], -brute.chi2[in_gated]),
		                   n_gated = count(in_gated)))
	end
	return (key = key, name = name, cm_sample = cm_sample, problem_grid = problem_grid, fit = fit, uq = uq,
	        problem_data = problem_data, replicates = replicates, theta_star = theta_star, post_box = post_box,
	        data_profiles = post_box.data_profiles, cr = cr, brute = brute, open_ci = open_ci, gate = gate,
	        stages = stages, stage_table = stage_table, rank_table = rank_table)
end

"""The stages of a case as a table for display: τ, accepted count, Jaccard index against brute force, misses and extras."""
stagesTable(case) = select(case.stage_table, :method, :stage_name => :stage, :tau => ByRow(τ -> round(τ; digits = 4)) => :tau,
                           :n_accepted => :accepted, :jaccard => ByRow(J -> round(J; digits = 3)) => :jaccard_index,
                           :n_bf => :brute_force_points, :bf_missed => :brute_force_missed,
                           :extra_closed => :extra_closed_CI, :extra_open => :extra_open_CI)

"""Rank agreement with brute force (r_s) of a case, on raw and on gated scores."""
rankTable(case) = select(case.rank_table, :method, :rs_raw => ByRow(x -> round(x; digits = 3)) => :r_s_raw_scores,
                         :n_raw => :grid_points_raw, :rs_gated => ByRow(x -> round(x; digits = 3)) => :r_s_gated_scores,
                         :n_gated => :grid_points_gated)

"""How many grid points fail the identifiability gate, and on which CI side."""
function gateCounts(case)
	open_data = openSides(case.data_profiles)
	shape = join(["$(p): " * join([open_data[q, 1] ? "open" : "bounded", open_data[q, 2] ? "open" : "bounded"], " / ")
	              for (q, p) in enumerate(["r", "K"])], "; ")
	fails = dropdims(count(case.gate.mismatch; dims = 1); dims = 1)      # [SM parameters × 2]: rows r, K; columns lower, upper
	return DataFrame(data_CI_lower_upper = shape, grid_points = length(case.gate.pass), fail_gate = count(.!case.gate.pass),
	                 fail_r_lower = fails[1, 1], fail_r_upper = fails[1, 2], fail_K_lower = fails[2, 1], fail_K_upper = fails[2, 2],
	                 brute_force_points = count(case.brute.accepted),
	                 brute_force_points_failing = count(case.brute.accepted .& .!case.gate.pass))
end

############ all four cases, from the shared tables ############

"""The stages table of every case, from the shared tables in `out_dir`."""
function allStages(out_dir)
	t = CSV.read(joinpath(summaryDir(out_dir), "stages.csv"), DataFrame; stringtype = String)
	return select(t, :case, :method, :stage_name => :stage, :tau => ByRow(τ -> round(τ; digits = 4)) => :tau, :n_accepted => :accepted,
	              :jaccard => ByRow(J -> round(J; digits = 3)) => :jaccard_index, :n_bf => :brute_force_points,
	              :bf_missed => :brute_force_missed, :extra_closed => :extra_closed_CI, :extra_open => :extra_open_CI)
end
"""Rank agreement with brute force (r_s) of every case."""
function allRanks(out_dir)
	t = CSV.read(joinpath(summaryDir(out_dir), "rank_agreement.csv"), DataFrame; stringtype = String)
	return select(t, :case, :method, :rs_raw => ByRow(x -> round(x; digits = 3)) => :r_s_raw_scores, :n_raw => :grid_points_raw,
	              :rs_gated => ByRow(x -> round(x; digits = 3)) => :r_s_gated_scores, :n_gated => :grid_points_gated)
end

############ internal helpers ############

const lattice_size = (2600, 2000)                    # SM-parameter lattice of the CR overlap

# CR overlap
# Lattice over the prior range: cell centres along each SM parameter
function smLattice(problem, n = lattice_size)
	lo, hi = SmoreBase._lowerBounds(problem.prior), SmoreBase._upperBounds(problem.prior)
	return [collect(range(lo[d], hi[d]; length = n[d])) for d in 1:2]
end

evaluateSM(problem, φ) = SmoreBase._evaluate(problem.sm, problem.data.times, φ, SmoreBase._conditions(problem.data)[1])

# SM output at every lattice cell: bank[:, :, i, j] is [n_times × n_variables] at (lattice[1][i], lattice[2][j])
function smBank(problem, lattice)
	bank = Array{Float64,4}(undef, n_times(problem.data), n_variables(problem.data), length(lattice[1]), length(lattice[2]))
	Threads.@threads for j in eachindex(lattice[2])
		for i in eachindex(lattice[1])
			bank[:, :, i, j] = evaluateSM(problem, [lattice[1][i], lattice[2][j]])
		end
	end
	return bank
end

# Log-likelihood at lattice cell (i, j): the fits' own loss
logLik(bank, problem, slice, i, j) = -SmoreBase._computeLoss(problem.loss, view(bank, :, :, i, j), slice, 1)

# Joint 95% confidence region of parameter set k on the lattice, as a mask: ℓ ≥ ℓ_max − 5.99/2, where `ℓ_max` is the
# log-likelihood of set k's fit
function regionMask(bank, problem, k, ℓ_max)
	slice = SmoreBase._sliceCmParamSet(problem.data, k)
	mask = falses(size(bank, 3), size(bank, 4))
	threshold = ℓ_max - q_joint / 2
	Threads.@threads for j in axes(mask, 2)
		for i in axes(mask, 1)
			mask[i, j] = logLik(bank, problem, slice, i, j) >= threshold
		end
	end
	return mask
end

# Observed information of the data's fit `φ̂` (used only to pick an example grid point for the figures)
function dataInformation(problem, φ̂)
	slice = SmoreBase._sliceCmParamSet(problem.data, 1)
	return ForwardDiff.hessian(φ -> SmoreBase._computeLoss(problem.loss, evaluateSM(problem, φ), slice, 1), φ̂)
end

# the stages
"""Jaccard index of two sets of grid points (Bool vectors)."""
jaccardIndex(a, b) = count(a .| b) == 0 ? NaN : count(a .& b) / count(a .| b)

# The set {score > τ} against the brute-force set at every τ where the set changes, and the best τ
function thresholdSweep(scores, brute_force)
	taus = sort(unique([0.0; scores[scores .> 0]]))
	jaccard = [jaccardIndex(scores .> τ, brute_force) for τ in taus]
	best = argmax(jaccard)
	return (tau = taus, jaccard = jaccard, best_jaccard = jaccard[best], best_tau = taus[best],
	        best_tau_to = best < length(taus) ? taus[best + 1] : 1.0)
end

# The four stages for one method, from its raw scores and the gate's pass mask
function filterStages(raw, gate_pass, brute_force)
	gated = ifelse.(gate_pass, raw, 0.0)
	elbow = elbowThreshold(raw[gate_pass])
	sweep = thresholdSweep(gated, brute_force)
	return (raw = raw, gated = gated, elbow = elbow, sweep = sweep,
	        tau = [0.0, 0.0, elbow.tau, sweep.best_tau],
	        accepted = [raw .> 0, gated .> 0, gated .> elbow.tau, gated .> sweep.best_tau])
end

# Open CI sides of every grid point, [grid points × SM parameters × 2]
openSidesGrid(uq) = stack(openSides.(uq); dims = 1)
