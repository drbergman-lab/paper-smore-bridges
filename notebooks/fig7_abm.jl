### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 00000002-7a1c-4d2e-8b5f-000000000000
begin
	import Pkg
	Pkg.activate(@__DIR__)
	Pkg.instantiate()
	cd(@__DIR__)   # PhysiCellModelManager.jl looks for a project in the working directory when it loads
	using Smore, PhysiCellModelManager, Statistics, DataFrames
	paper = include(joinpath(@__DIR__, "common_setup.jl"))
end;

# ╔═╡ 00000001-7a1c-4d2e-8b5f-000000000000
md"""
# Smore.jl bridge paper: the agent-based model (Fig 7)

This notebook reruns the paper's ABM case from start to finish: run an agent-based model (ABM) of a growing cell monolayer on a grid with PhysiCell, fit a surrogate model (SM) with Smore.jl, and find which ABM parameters are consistent with the data.

**The goal is to rerun the paper's analysis, not to reproduce its numbers bit for bit.** The ABM is stochastic and each simulation draws its own random seed, so every run of this notebook gives somewhat different numbers from the paper's.

The code shown here is focused on the Smore.jl API. Your own project will use a similar structure to utilize Smore.jl, but with your own CM and data. The paper's CM is a PhysiCell model, run below through PhysiCellModelManager.jl from the inputs in `abm_inputs/`; the paper's checks of the answer, its tables and its figure are in `common_setup.jl` and called as `paper.…`.
"""

# ╔═╡ 00000003-7a1c-4d2e-8b5f-000000000000
out_dir = normpath(joinpath(@__DIR__, "..", "notebook_out"))   # the simulations, tables and figures are written here

# ╔═╡ 00000004-7a1c-4d2e-8b5f-000000000000
md"""
## 1. Your choices

The CM parameter grid, how many simulations per grid point, and when to observe them. The two ABM parameters are the **cell division rate** (how fast cells divide when uncrowded; PhysiCell's cycle entry rate) and **contact inhibition** (how much pressure from neighbors it takes to halve that rate; the pressure half-max of the rule).
"""

# ╔═╡ 00000005-7a1c-4d2e-8b5f-000000000000
begin
	abm_rates = round.(exp.(range(log(0.0005), log(0.004); length = 11)); sigdigits = 4)   # cell division rate (1/min), log-spaced
	abm_half_maxes = round.(collect(range(0.1, 2.5; length = 11)); digits = 4)             # contact inhibition (half-max), linear
	n_rep = 4                                               # simulations per grid point
	obs_times = [24.0, 48.0, 72.0]                          # hours
	abm_workers = max(1, Sys.CPU_THREADS - 4)               # simulations run at once
end;

# ╔═╡ 00000006-7a1c-4d2e-8b5f-000000000000
md"""
## 2. Run the complex model

This step is upstream of Smore.jl: it runs the ABM.

**PhysiCell** is a C++ simulator of cells in tissue. **PhysiCellModelManager.jl (PCMM)** drives it from Julia: it downloads and compiles PhysiCell, writes one parameter file per grid point, runs the simulations in parallel, and records each one in a database so that a finished simulation is never run twice.

You need `git` and a C++ compiler with OpenMP. On macOS, install GCC with Homebrew (`brew install gcc`) and set the environment variable `PHYSICELL_CPP` to it (for example `g++-15`) before starting Julia.

The first run downloads and compiles PhysiCell and runs 488 simulations: about 20 minutes with 12 at a time. Later runs find the finished simulations and take about a minute.

**The project and the model's inputs.** PCMM keeps everything in one project folder. The model has four inputs, stored beside this notebook in `abm_inputs/` and copied into the project:

| input | what it sets |
|---|---|
| `configs/cm_hm` | the base configuration: a 300 µm × 300 µm domain in 2D, 72 h of simulated time, output saved every hour |
| `rulesets_collections/pressure_cycle` | one rule: pressure decreases cycle entry |
| `ics/cells/hex_disc_grid` | the initial cells: 19 cells on a hexagonal lattice |
| `custom_codes/cm` | PhysiCell's template project, with substrate diffusion switched off |
"""

# ╔═╡ 00000007-7a1c-4d2e-8b5f-000000000000
inputs = begin
	abm_project = joinpath(out_dir, "abm", "pcmm_project")
	isdir(joinpath(abm_project, "PhysiCell")) || createProject(abm_project)        # downloads PhysiCell
	for folder in ("configs/cm_hm", "rulesets_collections/pressure_cycle", "ics/cells/hex_disc_grid", "custom_codes/cm")
		target = joinpath(abm_project, "data", "inputs", folder)
		isdir(target) || (mkpath(dirname(target)); cp(joinpath(@__DIR__, "abm_inputs", folder), target))
	end
	initializeModelManager(abm_project)
	InputFolders("cm_hm", "cm"; rulesets_collection = "pressure_cycle", ic_cell = "hex_disc_grid")
end;

# ╔═╡ 00000008-7a1c-4d2e-8b5f-000000000000
md"""
**The parameter grid.** Each varied parameter is named by its path in the input file it lives in: the cell division rate is the cycle entry rate in the configuration, contact inhibition is the pressure half-max in the rule. `createTrial` builds every combination of the values, with `n_rep` simulations each.
"""

# ╔═╡ 00000009-7a1c-4d2e-8b5f-000000000000
begin
	rate_path = configPath("default", "cycle", "rate", 0)
	half_max_path = rulePath("default", "cycle entry", "decreasing_signals", "signal:name:pressure", "half_max")
end;

# ╔═╡ 0000000a-7a1c-4d2e-8b5f-000000000000
grid_trial = createTrial(inputs, DiscreteVariation(rate_path, abm_rates), DiscreteVariation(half_max_path, abm_half_maxes);
                         n_replicates = n_rep);

# ╔═╡ 0000000b-7a1c-4d2e-8b5f-000000000000
md"""
**The data.** In your project the data are measurements. In the paper they are ``n_{rep}`` more simulations, at a known ``θ^* = (0.0015, 1.1)`` that is not a grid point.
"""

# ╔═╡ 0000000c-7a1c-4d2e-8b5f-000000000000
data_trial = createTrial(inputs, DiscreteVariation(rate_path, paper.abm_theta_star[1]),
                         DiscreteVariation(half_max_path, paper.abm_theta_star[2]); n_replicates = n_rep);

# ╔═╡ 0000000d-7a1c-4d2e-8b5f-000000000000
runs = begin
	setNumberOfParallelSims(abm_workers)
	(grid = run(grid_trial), data = run(data_trial))     # finished simulations are not run again
end;

# ╔═╡ 0000000e-7a1c-4d2e-8b5f-000000000000
md"""
## 3. Hand the CM output to Smore.jl

SmoreBase.jl reads PCMM output directly, so each object is one call:

- `CMSample`: the grid points, one row per grid point;
- `CMData`: the mean and SD, over the replicates, of the live-cell count at the observation times.

The data are read the same way.
"""

# ╔═╡ 0000000f-7a1c-4d2e-8b5f-000000000000
cm_sample = CMSample(runs.grid)

# ╔═╡ 00000010-7a1c-4d2e-8b5f-000000000000
grid_data = CMData(runs.grid; cell_types = "default", time_unit = :h, obs_times);

# ╔═╡ 00000011-7a1c-4d2e-8b5f-000000000000
data = CMData(runs.data; cell_types = "default", time_unit = :h, obs_times);

# ╔═╡ 00000012-7a1c-4d2e-8b5f-000000000000
md"""
## 4. The surrogate model

A logistic curve with growth rate ``r`` and carrying capacity ``K``, starting from the ``N_0 = 19`` initial cells. You give Smore.jl the function, and the range each parameter may take (the prior range).
"""

# ╔═╡ 00000013-7a1c-4d2e-8b5f-000000000000
begin
	N0 = 19.0
	logistic(t, p, _condition) = reshape(p[2] ./ (1 .+ (p[2] / N0 - 1) .* exp.(-p[1] .* t)), :, 1)   # p = (r, K)
	sm = CustomSurrogateModel(fn = logistic)
	sm_prior = ParameterPrior([0.02, 20.0], [1.0, 2000.0]; names = ["r", "K"])
	profile_options = ProfileLikelihood(n_points = 201, confidence_level = 0.95)
end;

# ╔═╡ 00000014-7a1c-4d2e-8b5f-000000000000
md"""
## 5. Fit and profile the SM at every grid point

`fitSurrogate` fits the SM to the CM output at each grid point. `quantifyUncertainty` profiles ``r`` and ``K`` there, which gives a 95% confidence interval (CI) for each. A CI side is **open** when the profile never crosses its threshold inside the prior range.
"""

# ╔═╡ 00000015-7a1c-4d2e-8b5f-000000000000
problem = SMFitProblem(sm, grid_data, sm_prior);

# ╔═╡ 00000016-7a1c-4d2e-8b5f-000000000000
fit = fitSurrogate(problem, paper.startingValues(grid_data; N0));

# ╔═╡ 00000017-7a1c-4d2e-8b5f-000000000000
uq = quantifyUncertainty(profile_options, problem, fit);   # to run in parallel, add `executor = ThreadsX.map` (after `using ThreadsX`)

# ╔═╡ 00000018-7a1c-4d2e-8b5f-000000000000
md"""
## 6. Which CM parameters are consistent with the data?

`buildPosterior` fits and profiles the SM against the data, then gives every grid point a score in ``[0, 1]`` for how well its SM confidence region matches the data's. Two options turn the scores into an accepted set:

- `gate = IdentifiabilityMatchGate()`: a grid point passes only if each side of each of its CIs has the same shape as the data's (bounded or open). A grid point that fails counts as score 0.
- `min_score = :elbow`: the threshold τ_elbow is read off the sorted scores, at the point farthest below the straight line from the highest to the lowest. Grid points scoring above it are accepted.

The **box bridge** scores a grid point by the overlap of its CI box with the data's.
"""

# ╔═╡ 00000019-7a1c-4d2e-8b5f-000000000000
post = buildPosterior(sm, data, uq, cm_sample; bridge = :box_overlap, profile_options,
                      gate = IdentifiabilityMatchGate(), min_score = :elbow);

# ╔═╡ 0000001a-7a1c-4d2e-8b5f-000000000000
println(count(post.accepted), " of ", length(post.accepted), " grid points accepted; τ_elbow = ", round(post.min_score; digits = 3))

# ╔═╡ 0000001b-7a1c-4d2e-8b5f-000000000000
DataFrame(posteriorSamples(post), ["cell division rate", "contact inhibition (half-max)"])   # the accepted CM parameter sets

# ╔═╡ 0000001c-7a1c-4d2e-8b5f-000000000000
md"""
The **trace bridge** is the other scoring rule: the fraction of the data's profile points that fall inside the grid point's CI box.
"""

# ╔═╡ 0000001d-7a1c-4d2e-8b5f-000000000000
post_trace = buildPosterior(sm, data, uq, cm_sample; bridge = :data_trace_in_box, profile_options,
                            gate = IdentifiabilityMatchGate(), min_score = :elbow);

# ╔═╡ 0000001e-7a1c-4d2e-8b5f-000000000000
md"""
That is all of Smore.jl's part. The rest of the notebook is the paper's check of the answer.

## 7. The paper's check

The accepted set is compared with two reference methods, both computed in `common_setup.jl`:

- **Direct calibration** uses no surrogate. It scores each grid point's CM output directly against the data (``χ^2``), and keeps the grid points within ``Δχ^2 ≤ 5.99`` of the best one.
- **Confidence region (CR) overlap** is the reference level for the bridges: the Jaccard index of the data's joint 95% confidence region in SM-parameter space and the grid point's, on a fine lattice.

The figure also shows every replicate's full trajectory, which `paper.abmTrajectories` reads from the simulations.
"""

# ╔═╡ 0000001f-7a1c-4d2e-8b5f-000000000000
direct = paper.directCalibration(grid_data, data);

# ╔═╡ 00000020-7a1c-4d2e-8b5f-000000000000
cr = paper.crOverlap(problem, fit, post.data_problem, post.data_profiles);

# ╔═╡ 00000021-7a1c-4d2e-8b5f-000000000000
trajectories = paper.abmTrajectories(PhysiCellModelManager, runs; obs_times);

# ╔═╡ 00000022-7a1c-4d2e-8b5f-000000000000
case = paper.compare("ABM"; cm_sample, problem_grid = problem, fit, uq, problem_data = post.data_problem,
                     replicates = trajectories.data_at_obs, theta_star = paper.abm_theta_star,
                     post_box = post, post_trace, cr, direct);

# ╔═╡ 00000023-7a1c-4d2e-8b5f-000000000000
md"""
How many grid points fail the identifiability gate, and on which CI side:
"""

# ╔═╡ 00000024-7a1c-4d2e-8b5f-000000000000
paper.gateCounts(case)

# ╔═╡ 00000025-7a1c-4d2e-8b5f-000000000000
md"""
Each method at four stages: no filter (score > 0), gate only, gate + elbow (the method as used above), and gate + the threshold that agrees best with direct calibration. `jaccard_index` is the Jaccard index of the accepted set against the direct-calibration set.
"""

# ╔═╡ 00000026-7a1c-4d2e-8b5f-000000000000
paper.stagesTable(case)

# ╔═╡ 00000027-7a1c-4d2e-8b5f-000000000000
md"""
Rank agreement with direct calibration (r_s): the Spearman correlation between a method's score and ``−χ^2``.
"""

# ╔═╡ 00000028-7a1c-4d2e-8b5f-000000000000
paper.rankTable(case)

# ╔═╡ 00000029-7a1c-4d2e-8b5f-000000000000
md"""
## 8. Figure 7

`writePlotTables` writes the tables behind the figure to `plot/` in the output folder, and returns the three example grid points of panel b. The figure, and the supplement figure of the trajectories, are drawn from those tables and saved to `figures/`. Panel e shows the fate of every grid point under each method (rejected outright, at the gate, at the threshold, or accepted); the dark inner part of a bar is the direct-calibration points among them. Panel f shows the Jaccard index against τ.
"""

# ╔═╡ 0000002a-7a1c-4d2e-8b5f-000000000000
examples = paper.writePlotTables(case, out_dir; trajectories)

# ╔═╡ 0000002b-7a1c-4d2e-8b5f-000000000000
begin
	examples   # drawn after the tables are written
	paper.caseFigure(out_dir, "ABM")
end

# ╔═╡ 0000002c-7a1c-4d2e-8b5f-000000000000
begin
	examples
	paper.trajectoryFigure(out_dir, "ABM")   # supplement: mean trajectories of the accepted and rejected CM parameters
end

# ╔═╡ Cell order:
# ╟─00000001-7a1c-4d2e-8b5f-000000000000
# ╠═00000002-7a1c-4d2e-8b5f-000000000000
# ╠═00000003-7a1c-4d2e-8b5f-000000000000
# ╟─00000004-7a1c-4d2e-8b5f-000000000000
# ╠═00000005-7a1c-4d2e-8b5f-000000000000
# ╟─00000006-7a1c-4d2e-8b5f-000000000000
# ╠═00000007-7a1c-4d2e-8b5f-000000000000
# ╟─00000008-7a1c-4d2e-8b5f-000000000000
# ╠═00000009-7a1c-4d2e-8b5f-000000000000
# ╠═0000000a-7a1c-4d2e-8b5f-000000000000
# ╟─0000000b-7a1c-4d2e-8b5f-000000000000
# ╠═0000000c-7a1c-4d2e-8b5f-000000000000
# ╠═0000000d-7a1c-4d2e-8b5f-000000000000
# ╟─0000000e-7a1c-4d2e-8b5f-000000000000
# ╠═0000000f-7a1c-4d2e-8b5f-000000000000
# ╠═00000010-7a1c-4d2e-8b5f-000000000000
# ╠═00000011-7a1c-4d2e-8b5f-000000000000
# ╟─00000012-7a1c-4d2e-8b5f-000000000000
# ╠═00000013-7a1c-4d2e-8b5f-000000000000
# ╟─00000014-7a1c-4d2e-8b5f-000000000000
# ╠═00000015-7a1c-4d2e-8b5f-000000000000
# ╠═00000016-7a1c-4d2e-8b5f-000000000000
# ╠═00000017-7a1c-4d2e-8b5f-000000000000
# ╟─00000018-7a1c-4d2e-8b5f-000000000000
# ╠═00000019-7a1c-4d2e-8b5f-000000000000
# ╠═0000001a-7a1c-4d2e-8b5f-000000000000
# ╠═0000001b-7a1c-4d2e-8b5f-000000000000
# ╟─0000001c-7a1c-4d2e-8b5f-000000000000
# ╠═0000001d-7a1c-4d2e-8b5f-000000000000
# ╟─0000001e-7a1c-4d2e-8b5f-000000000000
# ╠═0000001f-7a1c-4d2e-8b5f-000000000000
# ╠═00000020-7a1c-4d2e-8b5f-000000000000
# ╠═00000021-7a1c-4d2e-8b5f-000000000000
# ╠═00000022-7a1c-4d2e-8b5f-000000000000
# ╟─00000023-7a1c-4d2e-8b5f-000000000000
# ╠═00000024-7a1c-4d2e-8b5f-000000000000
# ╟─00000025-7a1c-4d2e-8b5f-000000000000
# ╠═00000026-7a1c-4d2e-8b5f-000000000000
# ╟─00000027-7a1c-4d2e-8b5f-000000000000
# ╠═00000028-7a1c-4d2e-8b5f-000000000000
# ╟─00000029-7a1c-4d2e-8b5f-000000000000
# ╠═0000002a-7a1c-4d2e-8b5f-000000000000
# ╠═0000002b-7a1c-4d2e-8b5f-000000000000
# ╠═0000002c-7a1c-4d2e-8b5f-000000000000
