### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 00000002-7a1c-4d2e-8b5f-0000000000f3
begin
	import Pkg
	Pkg.activate(@__DIR__)
	Pkg.instantiate()
	paper = include(joinpath(@__DIR__, "common_setup.jl"))
end;

# ╔═╡ 00000001-7a1c-4d2e-8b5f-0000000000f3
md"""
# Smore.jl bridge paper: the models and the data (Fig 3)

This notebook draws Fig 3, which introduces the two complex models (CMs) and the surrogate model (SM), and shows what the data look like at each ``θ^*`` before any scoring. It computes nothing. It reads the tables that the four case notebooks write to the output folder, so run those first: `fig4_round.jl`, `fig5_correlated.jl`, `fig6_k_unidentifiable.jl` and `fig7_abm.jl`.

- **The synthetic complex model** is the logistic curve plus Gaussian noise. It makes the data of the three regimes (round, correlated, K-unidentifiable), which differ only in ``θ^*``.
- **The agent-based model (ABM)** is a PhysiCell model of a growing cell monolayer.
- **The SM** is logistic growth in both.
"""

# ╔═╡ 00000003-7a1c-4d2e-8b5f-0000000000f3
out_dir = normpath(joinpath(@__DIR__, "..", "notebook_out"))

# ╔═╡ 00000004-7a1c-4d2e-8b5f-0000000000f3
cases = let done = paper.casesDone(out_dir)
	length(done) == 4 || error("Tables found for $(isempty(done) ? "no case" : join(done, ", ")). Run the four case notebooks first.")
	done
end

# ╔═╡ 00000005-7a1c-4d2e-8b5f-0000000000f3
md"""
## Fig 3

One row per case. The columns:

1. **Where ``θ^*`` is**: the CM parameter space, with the sampled grid and ``θ^*``. The three regimes of the synthetic complex model share one grid; each row shows its own ``θ^*`` and the other two faintly.
2. **Time course**: the replicates at ``θ^*``, their mean ± SD at the observation times, and the SM fit to the data.
3. **Profiles**: the profile likelihood of ``r`` and of ``K`` for the data, with the 95% cutoff. A profile that stays below the cutoff runs to the edge of the prior range (dotted).
4. **Confidence region**: the data's joint 95% confidence region in ``(r, K)``, with the box of the profile confidence intervals (dashed).
"""

# ╔═╡ 00000006-7a1c-4d2e-8b5f-0000000000f3
begin
	cases
	paper.modelsDataFigure(out_dir)
end

# ╔═╡ Cell order:
# ╟─00000001-7a1c-4d2e-8b5f-0000000000f3
# ╠═00000002-7a1c-4d2e-8b5f-0000000000f3
# ╠═00000003-7a1c-4d2e-8b5f-0000000000f3
# ╠═00000004-7a1c-4d2e-8b5f-0000000000f3
# ╟─00000005-7a1c-4d2e-8b5f-0000000000f3
# ╠═00000006-7a1c-4d2e-8b5f-0000000000f3
