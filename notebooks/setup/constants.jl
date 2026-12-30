# What is fixed for the paper: where the data of each case are generated, the noise of the synthetic complex
# model, the cutoff of direct calibration, and the names of the methods and stages.
#
# Provides `paper.regimes`, `paper.abm_theta_star` and `paper.synthetic_sigma`, which the case notebooks use.

"""
The three regimes of the synthetic complex model: for each, its name in the paper, θ* = (r_CM, K_CM) where its
data are generated, and the data's random seed.
"""
const regimes = Dict(
	"round"          => (name = "round",            theta_star = [0.15, 490.0],  data_seed = 20261110),
	"correlated"     => (name = "correlated",       theta_star = [0.067, 490.0], data_seed = 20261120),
	"k_unidentified" => (name = "K-unidentifiable", theta_star = [0.039, 490.0], data_seed = 20261130))

"""θ* of the agent-based model's data: (cell division rate, contact inhibition half-max); in PhysiCell, the cycle entry rate and the pressure half-max."""
const abm_theta_star = [0.0015, 1.1]

"""Noise SD of one replicate of the synthetic complex model (cells). It is known, and the notebooks use it as the SD of the data."""
const synthetic_sigma = 20.0

const synthetic_N0 = 19.0                            # initial cell count of the synthetic complex model
const q_joint = quantile(Chisq(2), 0.95)             # 5.99: joint 95% cutoff for two parameters; direct-calibration cutoff in Δχ²
const methodNames = ["CR overlap", "box bridge", "trace bridge"]
const stageNames = ["no filter", "gate only", "gate + elbow", "gate + best τ"]
