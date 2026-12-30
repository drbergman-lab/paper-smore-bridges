### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 00000002-7a1c-4d2e-8b5f-000000000000
begin
	import Pkg
	Pkg.activate(@__DIR__)
	Pkg.instantiate()
	paper = include(joinpath(@__DIR__, "common_setup.jl"))
end;

# ╔═╡ 00000001-7a1c-4d2e-8b5f-000000000000
md"""
# Smore.jl bridge paper: summary across the four cases (Fig 8)

This notebook draws the figures that span all four cases: Fig 8 and three supplement figures (the rank agreement with direct calibration, the sorted gated scores, and the raw score against direct-calibration ``χ^2``). It computes nothing. It reads the tables that the four case notebooks write to the output folder, so run those first: `fig4_round.jl`, `fig5_correlated.jl`, `fig6_k_unidentifiable.jl` and `fig7_abm.jl`.

Fig 3 (the models and the data) has its own short notebook, `fig3_models_data.jl`. Figs 1 and 2 of the paper are schematics and are not regenerated.
"""

# ╔═╡ 00000003-7a1c-4d2e-8b5f-000000000000
out_dir = normpath(joinpath(@__DIR__, "..", "notebook_out"))

# ╔═╡ 00000004-7a1c-4d2e-8b5f-000000000000
cases = let done = paper.casesDone(out_dir)
	length(done) == 4 || error("Tables found for $(isempty(done) ? "no case" : join(done, ", ")). Run the four case notebooks first.")
	done
end

# ╔═╡ 00000005-7a1c-4d2e-8b5f-000000000000
md"""
## The stages table, all four cases

Each row is one method at one stage. The three methods are the confidence region (CR) overlap, the box bridge and the trace bridge. `jaccard_index` is the Jaccard index of the accepted set against the direct-calibration set.
"""

# ╔═╡ 00000006-7a1c-4d2e-8b5f-000000000000
begin
	cases
	paper.allStages(out_dir)
end

# ╔═╡ 00000007-7a1c-4d2e-8b5f-000000000000
md"""
Rank agreement with direct calibration (r_s), on raw and on gated scores:
"""

# ╔═╡ 00000008-7a1c-4d2e-8b5f-000000000000
begin
	cases
	paper.allRanks(out_dir)
end

# ╔═╡ 00000009-7a1c-4d2e-8b5f-000000000000
md"""
## Fig 8

Rows: the Jaccard index with direct calibration after each stage; the CR overlap score against direct-calibration ``χ^2``; and ``Δχ^2`` of the accepted sets.
"""

# ╔═╡ 0000000a-7a1c-4d2e-8b5f-000000000000
begin
	cases
	paper.summaryFigure(out_dir)
end

# ╔═╡ 0000000b-7a1c-4d2e-8b5f-000000000000
md"""
## Supplement figures

Rank agreement with direct calibration (r_s) of each method, on raw and on gated scores.
"""

# ╔═╡ 0000000c-7a1c-4d2e-8b5f-000000000000
begin
	cases
	paper.rankAgreementFigure(out_dir)
end

# ╔═╡ 0000000d-7a1c-4d2e-8b5f-000000000000
md"""
The sorted gated scores of each method, with τ_elbow and the best τ.
"""

# ╔═╡ 0000000e-7a1c-4d2e-8b5f-000000000000
begin
	cases
	paper.sortedScoresFigure(out_dir)
end

# ╔═╡ 0000000f-7a1c-4d2e-8b5f-000000000000
md"""
The raw score of every method against direct-calibration ``χ^2``, colored by whether the method (after the gate and the elbow threshold) and direct calibration accept the grid point.
"""

# ╔═╡ 00000010-7a1c-4d2e-8b5f-000000000000
begin
	cases
	paper.scoreVsChi2Figure(out_dir)
end

# ╔═╡ Cell order:
# ╟─00000001-7a1c-4d2e-8b5f-000000000000
# ╠═00000002-7a1c-4d2e-8b5f-000000000000
# ╠═00000003-7a1c-4d2e-8b5f-000000000000
# ╠═00000004-7a1c-4d2e-8b5f-000000000000
# ╟─00000005-7a1c-4d2e-8b5f-000000000000
# ╠═00000006-7a1c-4d2e-8b5f-000000000000
# ╟─00000007-7a1c-4d2e-8b5f-000000000000
# ╠═00000008-7a1c-4d2e-8b5f-000000000000
# ╟─00000009-7a1c-4d2e-8b5f-000000000000
# ╠═0000000a-7a1c-4d2e-8b5f-000000000000
# ╟─0000000b-7a1c-4d2e-8b5f-000000000000
# ╠═0000000c-7a1c-4d2e-8b5f-000000000000
# ╟─0000000d-7a1c-4d2e-8b5f-000000000000
# ╠═0000000e-7a1c-4d2e-8b5f-000000000000
# ╟─0000000f-7a1c-4d2e-8b5f-000000000000
# ╠═00000010-7a1c-4d2e-8b5f-000000000000
