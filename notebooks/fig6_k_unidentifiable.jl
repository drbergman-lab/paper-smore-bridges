### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 00000001-7a1c-4d2e-8b5f-000000000000
md"""
# Smore.jl bridge paper: the K-unidentifiable regime (Fig 6)

This notebook reruns one case of the paper from start to finish: run a complex model (CM) on a grid, fit a surrogate model (SM) with Smore.jl, and find which CM parameters are consistent with the data.

**The goal is to rerun the paper's analysis, not to reproduce its numbers bit for bit.** Small numerical differences from the paper are expected.

The code shown here is focused on the Smore.jl API. Your own project will use a similar structure to utilize Smore.jl, but with your own CM and data. The CM and data for the paper are in `common_setup.jl` and called as `paper.…`.
"""

# ╔═╡ 00000002-7a1c-4d2e-8b5f-000000000000
begin
	import Pkg
	Pkg.activate(@__DIR__)
	Pkg.instantiate()
	using Smore, Statistics, DataFrames
	paper = include(joinpath(@__DIR__, "common_setup.jl"))
end;

# ╔═╡ 00000003-7a1c-4d2e-8b5f-000000000000
out_dir = normpath(joinpath(@__DIR__, "..", "notebook_out"))   # tables and figures are written here

# ╔═╡ 00000004-7a1c-4d2e-8b5f-000000000000
md"""
## 1. Your choices

The CM parameter grid, how many times to run the CM at each grid point, and when to observe it.
"""

# ╔═╡ 00000005-7a1c-4d2e-8b5f-000000000000
begin
	r_axis = 0.40 ./ 10 .^ ((78:-1:0) ./ 60)                # r_CM (1/h): 79 values from 0.020 to 0.40, log-spaced
	K_axis = collect(range(100.0, 1500.0; length = 61))     # K_CM (cells): 61 values from 100 to 1500
	n_rep = 4                                               # CM runs per grid point
	obs_times = [24.0, 48.0, 72.0]                          # hours
end;

# ╔═╡ 00000006-7a1c-4d2e-8b5f-000000000000
md"""
## 2. Run the complex model

This step is upstream of Smore.jl. In your project it is your own simulator. Here the CM is a toy: logistic growth at ``θ = (r_{CM}, K_{CM})`` plus noise, so it runs in a moment.

The result is two plain arrays: `cm.points`, the grid points in CM parameter space (one row each), and `cm.counts`, the CM output as `[observation times × replicates × grid points]`.
"""

# ╔═╡ 00000007-7a1c-4d2e-8b5f-000000000000
cm = paper.runSyntheticCM(r_axis, K_axis; times = obs_times, n_rep);

# ╔═╡ 00000008-7a1c-4d2e-8b5f-000000000000
md"""
**The data.** In your project the data are measurements. In the paper they are one more CM run, at a known ``θ^*``, so we know which CM parameters should be recovered. This regime's ``θ^*`` is ``(r_{CM}, K_{CM}) = (0.039, 490)``.
"""

# ╔═╡ 00000009-7a1c-4d2e-8b5f-000000000000
data_counts = paper.runSyntheticData("k_unidentified"; times = obs_times, n_rep);   # [observation times × replicates]

# ╔═╡ 0000000a-7a1c-4d2e-8b5f-000000000000
md"""
## 3. Hand the CM output to Smore.jl

Smore.jl needs two objects:

- a `GridCMSample`: the grid points, with the CM parameters' names;
- a `CMData`: the CM output at each grid point, as a mean `μ` and a noise SD `σ` per observation time.

The data are a `CMData` too, with a single parameter set. The noise SD of this toy CM is known (20 cells).
"""

# ╔═╡ 0000000b-7a1c-4d2e-8b5f-000000000000
cm_sample = GridCMSample(cm.points; names = ["r_CM", "K_CM"])

# ╔═╡ 0000000c-7a1c-4d2e-8b5f-000000000000
grid_data = CMData(μ = dropdims(mean(cm.counts; dims = 2); dims = 2),            # mean over replicates: [times × grid points]
                   σ = fill(paper.synthetic_sigma, length(obs_times), size(cm.points, 1)),
                   times = obs_times, cm_param_sets = size(cm.points, 1), dim_order = [:times, :cm_param_sets]);

# ╔═╡ 0000000d-7a1c-4d2e-8b5f-000000000000
data = CMData(μ = vec(mean(data_counts; dims = 2)), σ = fill(paper.synthetic_sigma, length(obs_times)), times = obs_times);

# ╔═╡ 0000000e-7a1c-4d2e-8b5f-000000000000
md"""
## 4. The surrogate model

A logistic curve with growth rate ``r`` and carrying capacity ``K``, starting from ``N_0 = 19`` cells. You give Smore.jl the function, and the range each parameter may take (the prior range).
"""

# ╔═╡ 0000000f-7a1c-4d2e-8b5f-000000000000
begin
	N0 = 19.0
	logistic(t, p, _condition) = reshape(p[2] ./ (1 .+ (p[2] / N0 - 1) .* exp.(-p[1] .* t)), :, 1)   # p = (r, K)
	sm = CustomSurrogateModel(fn = logistic)
	sm_prior = ParameterPrior([0.02, 20.0], [1.0, 2000.0]; names = ["r", "K"])
	profile_options = ProfileLikelihood(n_points = 201, confidence_level = 0.95)
end;

# ╔═╡ 00000010-7a1c-4d2e-8b5f-000000000000
md"""
## 5. Fit and profile the SM at every grid point

`fitSurrogate` fits the SM to the CM output at each grid point. `quantifyUncertainty` profiles ``r`` and ``K`` there, which gives a 95% confidence interval (CI) for each. A CI side is **open** when the profile never crosses its threshold inside the prior range.

This is the slow step: 4819 grid points, about 8 minutes.
"""

# ╔═╡ 00000011-7a1c-4d2e-8b5f-000000000000
problem = SMFitProblem(sm, grid_data, sm_prior);

# ╔═╡ 00000012-7a1c-4d2e-8b5f-000000000000
fit = fitSurrogate(problem, paper.startingValues(grid_data; N0));

# ╔═╡ 00000013-7a1c-4d2e-8b5f-000000000000
uq = quantifyUncertainty(profile_options, problem, fit);   # to run in parallel, add `executor = ThreadsX.map` (after `using ThreadsX`)

# ╔═╡ 00000014-7a1c-4d2e-8b5f-000000000000
md"""
## 6. Which CM parameters are consistent with the data?

`buildPosterior` fits and profiles the SM against the data, then gives every grid point a score in ``[0, 1]`` for how well its SM confidence region matches the data's. Two options turn the scores into an accepted set:

- `gate = IdentifiabilityMatchGate()`: a grid point passes only if each side of each of its CIs has the same shape as the data's (bounded or open). A grid point that fails counts as score 0.
- `min_score = :elbow`: the threshold τ_elbow is read off the sorted scores, at the point farthest below the straight line from the highest to the lowest. Grid points scoring above it are accepted.

The **box bridge** scores a grid point by the overlap of its CI box with the data's.
"""

# ╔═╡ 00000015-7a1c-4d2e-8b5f-000000000000
post = buildPosterior(sm, data, uq, cm_sample; bridge = :box_overlap, profile_options,
                      gate = IdentifiabilityMatchGate(), min_score = :elbow);

# ╔═╡ 00000016-7a1c-4d2e-8b5f-000000000000
println(count(post.accepted), " of ", length(post.accepted), " grid points accepted; τ_elbow = ", round(post.min_score; digits = 3))

# ╔═╡ 00000017-7a1c-4d2e-8b5f-000000000000
DataFrame(posteriorSamples(post), ["r_CM", "K_CM"])   # the accepted CM parameter sets

# ╔═╡ 00000018-7a1c-4d2e-8b5f-000000000000
md"""
The **trace bridge** is the other scoring rule: the fraction of the data's profile points that fall inside the grid point's CI box.
"""

# ╔═╡ 00000019-7a1c-4d2e-8b5f-000000000000
post_trace = buildPosterior(sm, data, uq, cm_sample; bridge = :data_trace_in_box, profile_options,
                            gate = IdentifiabilityMatchGate(), min_score = :elbow);

# ╔═╡ 0000001a-7a1c-4d2e-8b5f-000000000000
md"""
That is all of Smore.jl's part. The rest of the notebook is the paper's check of the answer.

## 7. The paper's check

The accepted set is compared with two reference methods, both computed in `common_setup.jl`:

- **Direct calibration** uses no surrogate. It scores each grid point's CM output directly against the data (``χ^2``), and keeps the grid points within ``Δχ^2 ≤ 5.99`` of the best one.
- **Confidence region (CR) overlap** is the reference level for the bridges: the Jaccard index of the data's joint 95% confidence region in SM-parameter space and the grid point's, on a fine lattice.
"""

# ╔═╡ 0000001b-7a1c-4d2e-8b5f-000000000000
direct = paper.directCalibration(grid_data, data);

# ╔═╡ 0000001c-7a1c-4d2e-8b5f-000000000000
cr = paper.crOverlap(problem, fit, post.data_problem, post.data_profiles);

# ╔═╡ 0000001d-7a1c-4d2e-8b5f-000000000000
case = paper.compare("k_unidentified"; cm_sample, problem_grid = problem, fit, uq, problem_data = post.data_problem,
                     replicates = data_counts, theta_star = paper.regimes["k_unidentified"].theta_star,
                     post_box = post, post_trace, cr, direct);

# ╔═╡ 0000001e-7a1c-4d2e-8b5f-000000000000
md"""
How many grid points fail the identifiability gate, and on which CI side:
"""

# ╔═╡ 0000001f-7a1c-4d2e-8b5f-000000000000
paper.gateCounts(case)

# ╔═╡ 00000020-7a1c-4d2e-8b5f-000000000000
md"""
Each method at four stages: no filter (score > 0), gate only, gate + elbow (the method as used above), and gate + the threshold that agrees best with direct calibration. `jaccard_index` is the Jaccard index of the accepted set against the direct-calibration set.
"""

# ╔═╡ 00000021-7a1c-4d2e-8b5f-000000000000
paper.stagesTable(case)

# ╔═╡ 00000022-7a1c-4d2e-8b5f-000000000000
md"""
Rank agreement with direct calibration (r_s): the Spearman correlation between a method's score and ``−χ^2``.
"""

# ╔═╡ 00000023-7a1c-4d2e-8b5f-000000000000
paper.rankTable(case)

# ╔═╡ 00000024-7a1c-4d2e-8b5f-000000000000
md"""
## 8. Figure 6

`writePlotTables` writes the tables behind the figure to `plot/` in the output folder, and returns the three example grid points of panel b. The figure, and the supplement figure of the trajectories, are drawn from those tables and saved to `figures/`. Panel e shows the fate of every grid point under each method (rejected outright, at the gate, at the threshold, or accepted); the dark inner part of a bar is the direct-calibration points among them. Panel f shows the Jaccard index against τ.
"""

# ╔═╡ 00000025-7a1c-4d2e-8b5f-000000000000
examples = paper.writePlotTables(case, out_dir)

# ╔═╡ 00000026-7a1c-4d2e-8b5f-000000000000
begin
	examples   # drawn after the tables are written
	paper.caseFigure(out_dir, "k_unidentified")
end

# ╔═╡ 00000027-7a1c-4d2e-8b5f-000000000000
begin
	examples
	paper.trajectoryFigure(out_dir, "k_unidentified")   # supplement: mean trajectories of the accepted and rejected CM parameters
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
# ╟─0000000a-7a1c-4d2e-8b5f-000000000000
# ╠═0000000b-7a1c-4d2e-8b5f-000000000000
# ╠═0000000c-7a1c-4d2e-8b5f-000000000000
# ╠═0000000d-7a1c-4d2e-8b5f-000000000000
# ╟─0000000e-7a1c-4d2e-8b5f-000000000000
# ╠═0000000f-7a1c-4d2e-8b5f-000000000000
# ╟─00000010-7a1c-4d2e-8b5f-000000000000
# ╠═00000011-7a1c-4d2e-8b5f-000000000000
# ╠═00000012-7a1c-4d2e-8b5f-000000000000
# ╠═00000013-7a1c-4d2e-8b5f-000000000000
# ╟─00000014-7a1c-4d2e-8b5f-000000000000
# ╠═00000015-7a1c-4d2e-8b5f-000000000000
# ╠═00000016-7a1c-4d2e-8b5f-000000000000
# ╠═00000017-7a1c-4d2e-8b5f-000000000000
# ╟─00000018-7a1c-4d2e-8b5f-000000000000
# ╠═00000019-7a1c-4d2e-8b5f-000000000000
# ╟─0000001a-7a1c-4d2e-8b5f-000000000000
# ╠═0000001b-7a1c-4d2e-8b5f-000000000000
# ╠═0000001c-7a1c-4d2e-8b5f-000000000000
# ╠═0000001d-7a1c-4d2e-8b5f-000000000000
# ╟─0000001e-7a1c-4d2e-8b5f-000000000000
# ╠═0000001f-7a1c-4d2e-8b5f-000000000000
# ╟─00000020-7a1c-4d2e-8b5f-000000000000
# ╠═00000021-7a1c-4d2e-8b5f-000000000000
# ╟─00000022-7a1c-4d2e-8b5f-000000000000
# ╠═00000023-7a1c-4d2e-8b5f-000000000000
# ╟─00000024-7a1c-4d2e-8b5f-000000000000
# ╠═00000025-7a1c-4d2e-8b5f-000000000000
# ╠═00000026-7a1c-4d2e-8b5f-000000000000
# ╠═00000027-7a1c-4d2e-8b5f-000000000000
