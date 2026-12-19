# The plot-ready tables: what a case notebook writes to `notebook_out/plot/` after its analysis, and how the
# figure code reads it back. Every figure is drawn from these tables only.
#
# Provides `paper.writePlotTables`, which each case notebook calls once its analysis is done, and
# `paper.casesDone`, which the Fig 3 and summary notebooks call to check that all four cases have written
# theirs. The tables are listed in `writePlotTables`; a notebook reader does not need the helpers below it.

"""
    writePlotTables(case, out_dir; trajectories = nothing)

Write every table the figures read for one case to `out_dir/plot/`. For the ABM, `trajectories` holds the full
replicate trajectories: `(times, counts, data_counts)`.
"""
function writePlotTables(case, out_dir; trajectories = nothing)
	abm = case.key == "ABM"
	θ = abm ? (:rate, :half_max) : (:r_CM, :K_CM)
	θ_star = abm ? ("theta_star_rate", "theta_star_half_max") : ("theta_star_r", "theta_star_K")
	dir, sdir, file, theta, uq, fit = caseDir(out_dir, case), summaryDir(out_dir), case.key, case.cm_sample.params, case.uq, case.fit
	n, nj = size(theta, 1), length(case.cm_sample.axes[2])
	bf, brute, open_sides = case.brute.accepted, case.brute, openSidesGrid(uq)
	box_lo, box_hi = case.post_box.lb_table, case.post_box.ub_table
	short = Dict("CR overlap" => "cr", "box bridge" => "box", "trace bridge" => "trace")
	obs = case.problem_data.data

	# one row per grid point: fits, CIs, scores, brute force
	gp = DataFrame(:k => 1:n, :i => (0:n - 1) .÷ nj .+ 1, :j => (0:n - 1) .% nj .+ 1, θ[1] => theta[:, 1], θ[2] => theta[:, 2],
	               :r_hat => fit.parameters[:, 1], :K_hat => fit.parameters[:, 2],
	               :r_lo => [orMissing(ciBounds(u, 1)[1]) for u in uq], :r_hi => [orMissing(ciBounds(u, 1)[2]) for u in uq],
	               :K_lo => [orMissing(ciBounds(u, 2)[1]) for u in uq], :K_hi => [orMissing(ciBounds(u, 2)[2]) for u in uq],
	               :open_ci => case.open_ci, :cr_jaccard => case.stages["CR overlap"].raw,
	               :box_jaccard => case.stages["box bridge"].raw, :trace_score => case.stages["trace bridge"].raw,
	               :chi2 => brute.chi2, :dchi2 => brute.dchi2, :bf_accepted => bf,
	               :box_r_lo => box_lo[:, 1], :box_r_hi => box_hi[:, 1], :box_K_lo => box_lo[:, 2], :box_K_hi => box_hi[:, 2])
	CSV.write(joinpath(dir, "grid_points.csv"), gp)

	# one row per grid point: the gate and the four stages of each method
	st = DataFrame(:k => 1:n, :i => gp.i, :j => gp.j, θ[1] => theta[:, 1], θ[2] => theta[:, 2])
	for (p, name) in enumerate(["r", "K"]), (side, end_name) in enumerate(["lo", "hi"])
		st[!, "$(name)_$(end_name)_open"] = open_sides[:, p, side]
	end
	st.open_ci = case.open_ci; st.gate_pass = case.gate.pass
	st.chi2 = brute.chi2; st.dchi2 = brute.dchi2; st.bf_accepted = bf
	for m in methodNames
		s = case.stages[m]
		st[!, short[m] * "_score"] = s.raw; st[!, short[m] * "_gated"] = s.gated
		for stage in 1:4
			st[!, short[m] * "_stage$stage"] = s.accepted[stage]
		end
	end
	CSV.write(joinpath(sdir, "grid_points_$(file).csv"), st)

	# the data: replicates, fit, CIs, box, trace
	reps = case.replicates
	ds = DataFrame(time = obs.times, mean = obs.μ[:, 1, 1, 1], rep_sd = vec(std(reps; dims = 2)), sigma = obs.σ[:, 1, 1, 1])
	abm || (ds.noise_free = syntheticCurve.(obs.times, Ref(case.theta_star)))
	for r in axes(reps, 2)
		ds[!, "rep_$r"] = reps[:, r]
	end
	fit_data = case.data_profiles.fit_result
	dbox_lo, dbox_hi = profileBox(case.data_profiles)
	for (name, v) in (("r_hat", fit_data.parameters[1, 1]), ("K_hat", fit_data.parameters[1, 2]), ("nll", fit_data.errors[1]),
	                  ("r_lo", ciBounds(case.data_profiles, 1)[1]), ("r_hi", ciBounds(case.data_profiles, 1)[2]),
	                  ("K_lo", ciBounds(case.data_profiles, 2)[1]), ("K_hi", ciBounds(case.data_profiles, 2)[2]),
	                  ("box_r_lo", dbox_lo[1]), ("box_r_hi", dbox_hi[1]), ("box_K_lo", dbox_lo[2]), ("box_K_hi", dbox_hi[2]),
	                  (θ_star[1], case.theta_star[1]), (θ_star[2], case.theta_star[2]))
		ds[!, name] = fill(orMissing(v), nrow(ds))
	end
	CSV.write(joinpath(dir, "data_side.csv"), ds)
	trace, from_profile = profileTrace(case.data_profiles)
	CSV.write(joinpath(dir, "data_trace.csv"), DataFrame(r = trace[:, 1], K = trace[:, 2], profile = from_profile))
	# the data's profile likelihoods over the profile range, with the 95% cutoff (`threshold`) and the peak (`reference_ll`)
	profiles = DataFrame()
	for pc in case.data_profiles.profiles
		append!(profiles, DataFrame(profile = pc.parameter_name, value = pc.profile_values, log_likelihood = pc.log_likelihoods,
		                            threshold = pc.threshold, reference_ll = pc.reference_ll))
	end
	CSV.write(joinpath(dir, "data_profiles.csv"), profiles)

	# the three examples and their confidence regions
	ex = exampleGridPoints(case)
	examples = DataFrame(:role => ex.roles, :letter => ex.letters, :k => ex.rows, θ[1] => theta[ex.rows, 1], θ[2] => theta[ex.rows, 2])
	for col in ("open_ci", "cr_jaccard", "box_jaccard", "trace_score", "chi2", "dchi2", "bf_accepted", "r_lo", "r_hi", "K_lo", "K_hi")
		examples[!, col] = gp[ex.rows, col]
	end
	CSV.write(joinpath(dir, "examples.csv"), examples)
	regions = exampleRegions(case, ex.rows)
	jldopen(joinpath(dir, "regions.jld2"), "w") do io
		io["fine/r"] = regions.r; io["fine/K"] = regions.K; io["fine/mask_data"] = regions.mask_data
		for (k, mask) in zip(ex.rows, regions.masks)
			io["fine/mask_k$k"] = mask
		end
	end

	# panel a: the counts over time
	fine_times = collect(0.0:0.25:72.0)
	smAt(φ) = vec(SmoreBase._evaluate(case.problem_grid.sm, fine_times, φ, SmoreBase._conditions(case.problem_grid.data)[1]))
	if abm
		a = ex.rows[1]
		traj = DataFrame()
		for (series, k, R) in (("grid point", a, trajectories.counts[:, :, a]), ("data", 0, trajectories.data_counts))
			block = DataFrame(series = series, k = k, time = trajectories.times, mean = vec(mean(R; dims = 2)), sd = vec(std(R; dims = 2)))
			for r in axes(R, 2)
				block[!, "rep_$r"] = R[:, r]
			end
			append!(traj, block)
		end
		CSV.write(joinpath(dir, "panel_a_trajectories.csv"), traj)
		CSV.write(joinpath(dir, "panel_a_sm_fit.csv"),
		          DataFrame(time = fine_times, sm_grid_point = smAt(fit.parameters[a, :]), sm_data = smAt(fit_data.parameters[1, :])))
	else
		CSV.write(joinpath(dir, "data_curve.csv"),
		          DataFrame(time = fine_times, sm_fit = smAt(fit_data.parameters[1, :]),
		                    noise_free_cm = syntheticCurve.(fine_times, Ref(case.theta_star))))
	end

	# supplement: ribbons of the mean CM trajectories of the accepted and rejected grid points, and of those removed at a
	# stage (accepted at the stage before). synthetic complex model: the noise-free curve on a fine time axis; ABM: the replicate mean.
	traj_times = abm ? trajectories.times : fine_times
	mean_traj = abm ? dropdims(mean(trajectories.counts; dims = 2); dims = 2) :      # [times × grid points]
	                  [syntheticCurve(t, theta[k, :]) for t in fine_times, k in 1:n]
	function ribbon(method, stage, set, members)
		M = mean_traj[:, members]
		q(p) = [quantile(view(M, t, :), p) for t in axes(M, 1)]
		DataFrame(method = method, stage = stage, set = set, n = count(members), time = traj_times,
		          min = vec(minimum(M; dims = 2)), q025 = q(0.025), median = q(0.5), q975 = q(0.975), max = vec(maximum(M; dims = 2)))
	end
	ribbons = DataFrame()
	for m in methodNames, stage in 1:3
		a = case.stages[m].accepted[stage]
		sets = [("accepted", a), ("rejected", .!a)]
		stage > 1 && push!(sets, ("removed", case.stages[m].accepted[stage - 1] .& .!a))
		for (set, members) in sets
			any(members) && append!(ribbons, ribbon(m, stage, set, members))
		end
	end
	CSV.write(joinpath(dir, "trajectory_ribbons.csv"), ribbons)

	# the gated scores in rank order, and the accepted set against brute force at every threshold
	sorted, curves = DataFrame(), DataFrame()
	for m in methodNames
		s = case.stages[m]
		order = findall(>(0), s.gated)
		order = order[sortperm(s.gated[order]; rev = true)]
		v, np = s.gated[order], length(order)
		below = (np < 3 || v[1] == v[np]) ? fill(NaN, np) : (1 .- (0:np - 1) ./ (np - 1)) .- (v .- v[np]) ./ (v[1] - v[np])
		append!(sorted, DataFrame(method = m, rank = 1:np, score = v, k = order, dchi2 = brute.dchi2[order],
		                          bf_accepted = bf[order], open_ci = case.open_ci[order], elbow_distance = below))
		for (τ, J) in zip(s.sweep.tau, s.sweep.jaccard)
			a = s.gated .> τ
			push!(curves, (method = m, tau = τ, n_accepted = count(a), jaccard = J, n_bf_accepted = count(a .& bf),
			               max_dchi2 = any(a) ? maximum(brute.dchi2[a]) : NaN, mean_dchi2 = any(a) ? mean(brute.dchi2[a]) : NaN))
		end
	end
	CSV.write(joinpath(sdir, "sorted_scores_gated_$file.csv"), sorted)
	CSV.write(joinpath(sdir, "threshold_curves_gated_$file.csv"), curves)

	# this case's rows of the tables shared by all cases (read by Fig 8 and the supplement)
	grid = gridLabel(case)
	stages = insertcols!(copy(case.stage_table), 2, :grid => grid); stages.case .= file
	ranks = insertcols!(copy(case.rank_table), 2, :grid => grid); ranks.case .= file
	elbow = DataFrame()
	for m in methodNames
		s = case.stages[m]
		nogate = elbowThreshold(s.raw)
		push!(elbow, (case = file, grid = grid, method = m, n_positive_raw = count(>(0), s.raw), n_positive_gated = s.elbow.n_positive,
		              tau_elbow = s.elbow.tau, elbow_rank = s.elbow.rank, forced_zero = !isempty(s.elbow.note), note = s.elbow.note,
		              best_jaccard = s.sweep.best_jaccard, best_tau_from = s.sweep.best_tau, best_tau_to = s.sweep.best_tau_to,
		              elbow_in_best_range = s.sweep.best_tau <= s.elbow.tau < s.sweep.best_tau_to, tau_elbow_nogate = nogate.tau,
		              jaccard_elbow_nogate = jaccardIndex(s.raw .> nogate.tau, case.brute.accepted)))
	end
	updateShared(joinpath(sdir, "stages.csv"), stages, file)
	updateShared(joinpath(sdir, "rank_agreement.csv"), ranks, file)
	updateShared(joinpath(sdir, "elbow.csv"), elbow, file)
	updateShared(joinpath(sdir, "fates.csv"), fatesRows(readCsv(joinpath(sdir, "grid_points_$(file).csv")), file), file)
	return select(examples, :letter, θ[1], θ[2], :cr_jaccard, :box_jaccard, :trace_score, :dchi2, :bf_accepted)
end

"""Which of the four cases have written their tables to `out_dir`."""
casesDone(out_dir) = [key for key in CASE_ORDER if isfile(joinpath(out_dir, "plot", key, "grid_points.csv"))]

############ internal helpers ############

# writing the tables
gridLabel(case) = join(length.(case.cm_sample.axes), "x")
caseDir(out_dir, case) = mkpath(joinpath(out_dir, "plot", case.key))
summaryDir(out_dir) = mkpath(joinpath(out_dir, "plot", "summary"))
orMissing(x) = something(x, missing)
ciBounds(plr, p) = (plr.profiles[p].ci_lower, plr.profiles[p].ci_upper)

# The data's CI box as the box bridge uses it (an open side runs to the edge of the profile range)
function profileBox(plr)
	lower = [something(pc.ci_lower, first(pc.profile_values)) for pc in plr.profiles]
	upper = [something(pc.ci_upper, last(pc.profile_values)) for pc in plr.profiles]
	return lower, upper
end

# The data's trace as the trace bridge uses it: the profile points inside the CIs, and the profile each comes from
function profileTrace(plr)
	inside = [findall(pc.log_likelihoods .>= pc.threshold) for pc in plr.profiles]
	points = reduce(vcat, [pc.optimal_parameters[rows, :] for (pc, rows) in zip(plr.profiles, inside)])
	return points, reduce(vcat, [fill(pc.parameter_name, length(rows)) for (pc, rows) in zip(plr.profiles, inside)])
end

# The three example grid points of panel b (A: every method accepts; B: every method rejects; C: methods disagree).
# A and C are chosen by different rules for the synthetic complex model and for the ABM. When a run leaves the
# preferred set of candidates empty (possible for a new, stochastic ABM run), the next set listed is used.
function exampleGridPoints(case)
	cr, box, trace = (case.stages[m].raw for m in methodNames)
	bf, chi2 = case.brute.accepted, case.brute.chi2
	all_accept = findall(bf .& (cr .> 0) .& (box .> 0) .& (trace .> 0))
	all_reject = findall(.!bf .& (cr .== 0) .& (box .== 0) .& (trace .== 0))
	H = case.cr.information_data
	φ_data = case.data_profiles.fit_result.parameters[1, :]
	distance(k) = (δ = case.fit.parameters[k, :] .- φ_data; sqrt(dot(δ, H * δ)))
	rejected = firstNonEmpty(all_reject, findall(.!bf))
	b = rejected[argmin(distance.(rejected))]
	if case.key != "ABM"
		a = case.brute.best in all_accept || isempty(all_accept) ? case.brute.best : all_accept[argmax(cr[all_accept])]
		both_reject = firstNonEmpty(findall(.!bf .& (cr .== 0)), setdiff(findall(.!bf), [b]))
		c = any(box[both_reject] .> 0) ? both_reject[argmax(box[both_reject])] : both_reject[argmax(trace[both_reject])]
	else
		accepted = firstNonEmpty(all_accept, findall(bf))
		a = accepted[argmin(chi2[accepted])]
		extra = firstNonEmpty(findall(.!bf .& .!case.open_ci .& (box .> 0)), findall(.!bf .& (box .> 0)),
		                      setdiff(findall(.!bf), [b]))
		c = extra[argmax(box[extra])]
	end
	return (letters = ["A", "B", "C"], roles = ["all", "none", "disagree"], rows = [a, b, c])
end

# the first of `sets` that is not empty (the last one if all are)
firstNonEmpty(sets...) = sets[something(findfirst(!isempty, sets), length(sets))]

# Confidence regions of the data and of grid points `rows`, on a lattice 4× finer than the CR-overlap lattice, in a
# window that holds every region, CI box and trace point with 8 cells of margin
function exampleRegions(case, rows)
	problem_grid, problem_data = case.problem_grid, case.problem_data
	fit, fit_data = case.fit, case.data_profiles.fit_result
	lattice = smLattice(problem_grid)
	bank = smBank(problem_grid, lattice)
	masks = [[regionMask(bank, problem_grid, fit, k) for k in rows]; [regionMask(bank, problem_data, fit_data, 1)]]
	cells = findall(reduce(.|, masks))
	box_lo, box_hi = profileBox(case.data_profiles)
	trace, _ = profileTrace(case.data_profiles)
	lo = [minimum([[lattice[d][I[d]] for I in cells]; box_lo[d]; case.post_box.lb_table[rows, d]; trace[:, d]]) for d in 1:2]
	hi = [maximum([[lattice[d][I[d]] for I in cells]; box_hi[d]; case.post_box.ub_table[rows, d]; trace[:, d]]) for d in 1:2]
	window = [max(1, searchsortedfirst(lattice[d], lo[d]) - 8):min(length(lattice[d]), searchsortedlast(lattice[d], hi[d]) + 8) for d in 1:2]
	fine = [collect(range(lattice[d][first(window[d])], lattice[d][last(window[d])]; length = 4 * (length(window[d]) - 1) + 1)) for d in 1:2]
	bank_fine = smBank(problem_grid, fine)
	return (r = fine[1], K = fine[2], mask_data = UInt8.(regionMask(bank_fine, problem_data, fit_data, 1)),
	        masks = [UInt8.(regionMask(bank_fine, problem_grid, fit, k)) for k in rows])
end

# Replace this case's rows in a table shared by all cases
function updateShared(path, rows, key)
	old = isfile(path) ? CSV.read(path, DataFrame; stringtype = String) : DataFrame()
	old = isempty(old) ? old : old[old.case .!= key, :]
	CSV.write(path, isempty(old) ? rows : vcat(old, rows; cols = :union))
end

# the fate of every grid point under each method
begin
    FATES = ["rejected outright", "rejected at gate", "rejected at threshold", "accepted"]
    BRUTE = "brute force"

    # fate (1-4, as in FATES) of every row of a grid_points table under one method, from its stage columns
    function gridFates(gp, m)
        s1, s2, s3 = (gp[!, "$(METHOD_KEY[m])_stage$s"] .== true for s in 1:3)
        all(s2 .<= s1) && all(s3 .<= s2) || error("$m: the stages are not nested")
        1 .+ s1 .+ s2 .+ s3
    end

    # number of grid points of one case by method, fate and brute-force status. Brute force has two fates only.
    function fatesRows(gp, case)
        t = DataFrame(case = String[], grid = String[], method = String[], fate = String[], bf = Bool[], n = Int[])
        bf = gp.bf_accepted .== true
        fates = [(BRUTE, ifelse.(bf, 4, 1), [1, 4]); [(m, gridFates(gp, m), 1:4) for m in METHODS]]
        for (m, fate, possible) in fates, f in possible, b in (true, false)
            push!(t, (case, CASES[case].grid, m, FATES[f], b, count((fate .== f) .& (bf .== b))))
        end
        t
    end
end;

# reading the exports
begin
    # a CSV export as a DataFrame, with plain String text columns
    function readCsv(file)
        t = CSV.read(file, DataFrame)
        for n in names(t)
            nonmissingtype(eltype(t[!, n])) <: AbstractString && (t[!, n] = [ismissing(v) ? v : String(v) for v in t[!, n]])
        end
        t
    end
    readTable(dir, file) = readCsv(joinpath(dir, file))
    rowByK(df, k) = df[findfirst(==(k), df.k), :]
    gridPointsFile(case) = "grid_points_$(case).csv"

    # rows of a cross-case table (stages, elbow, rank_agreement) for one case, on its paper grid
    function caseRows(paths, file, case)
        t = readTable(paths.W, file)
        t[t.case .== case, :]
    end
    methodRow(t, m) = t[findfirst(==(m), t.method), :]

    # letter, k (join key only) and θ = (x, y) of the three example grid points
    function readExamples(paths, case)
        c = CASES[case]
        e = readCsv(joinpath(paths.D[case], "examples.csv"))
        DataFrame(letter = e.letter, k = e.k, x = e[!, c.xcol], y = e[!, c.ycol])
    end

    # the examples with their CI boxes
    function readExampleBoxes(paths, case)
        ex = readExamples(paths, case)
        src = readTable(paths.D[case], "grid_points.csv")
        for col in ("box_r_lo", "box_r_hi", "box_K_lo", "box_K_hi")
            ex[!, col] = [rowByK(src, k)[col] for k in ex.k]
        end
        ex
    end

    # 95% confidence regions (group fine/): r, K and masks[name][i, j] at (r[i], K[j])
    function readRegions(paths, case, names)
        jldopen(joinpath(paths.D[case], "regions.jld2"), "r") do f
            r, K = f["fine/r"], f["fine/K"]
            masks = Dict(n => f["fine/" * n] for n in names)
            (; r, K, masks)
        end
    end
end;
