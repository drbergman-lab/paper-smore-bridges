# paper-smore-bridges

Notebooks that produce the results and figures of the paper:

> D. R. Bergman, T. L. Jackson, H. V. Jain, K.-A. Norton and E. M. Rutter. Bridging Agent-Based Models and Data through Mechanistic Surrogates with Smore.jl. Submitted to the *Bulletin of Mathematical Biology*.
>
> Archive of this repository: <https://doi.org/10.5281/zenodo.25799398>

Repository: <https://github.com/drbergman-lab/paper-smore-bridges>

The paper tests how Smore.jl infers complex model (CM) parameters from data through a surrogate model (SM). It compares the box bridge and the trace bridge, each with the identifiability gate and the elbow threshold, against direct calibration and the CR overlap, in four cases: three regimes of a synthetic complex model and an agent-based model (ABM).

## Contents

| Notebook | What it does | Figure |
|---|---|---|
| `notebooks/fig4_round.jl` | synthetic complex model, round regime: runs the CM on the grid, fits and profiles the SM, scores every grid point and compares the result with direct calibration and the CR overlap | Fig 4 |
| `notebooks/fig5_correlated.jl` | the same for the correlated regime | Fig 5 |
| `notebooks/fig6_k_unidentifiable.jl` | the same for the K-unidentifiable regime | Fig 6 |
| `notebooks/fig7_abm.jl` | the same for the agent-based model, run with PhysiCell through PhysiCellModelManager.jl | Fig 7 |
| `notebooks/fig3_models_data.jl` | the models and the data of the four cases; reads the tables the four case notebooks write | Fig 3 |
| `notebooks/fig8_summary.jl` | the summary across the four cases and the supplement figures that span them; reads the same tables | Fig 8 |

Each case notebook also draws the supplement figures of its trajectories. Figs 1 and 2 are schematics and are not made here.

Other files:

- `notebooks/common_setup.jl`: the setup code specific to the paper, which every notebook includes and calls as `paper.<name>`. It is a short table of contents; the code is in `notebooks/setup/`:
  - `constants.jl`: the regimes and their θ*, the ABM's θ*, the noise SD;
  - `synthetic_cm.jl`: the synthetic complex model and its data;
  - `analysis.jl`: direct calibration, the CR overlap, and the comparison of the methods with direct calibration;
  - `abm.jl`: reading the ABM's replicate trajectories from the simulations;
  - `tables.jl`: the tables the figures are drawn from;
  - `figures/`: the figure code, which a reader can skip.
- `notebooks/abm_inputs/`: the PhysiCell inputs of the ABM (configuration, rule, initial cells, custom code).
- `notebooks/Project.toml`, `notebooks/Manifest.toml`: the Julia environment of the notebooks.

## Requirements

- Julia 1.13.5, the version `notebooks/Manifest.toml` was resolved with.
- The General registry and the BergmanLabRegistry, which holds the Smore packages and PhysiCellModelManager.jl. In a Julia session:

  ```julia
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(url = "https://github.com/drbergman-lab/BergmanLabRegistry")
  ```

- For the ABM notebook only: `git` and a C++ compiler with OpenMP. On macOS, install GCC with Homebrew (`brew install gcc`) and set the environment variable `PHYSICELL_CPP` to it (for example `g++-15`) before starting Julia.

Set up the environment once, from the repository root:

```
julia --project=notebooks -e 'using Pkg; Pkg.instantiate()'
```

## Run the notebooks

In Pluto, from the repository root:

```
julia --project=notebooks -e 'using Pluto; Pluto.run()'
```

and open a file under `notebooks/`. Each notebook activates `notebooks/` itself.

A notebook also runs as a plain Julia script, without a browser:

```
julia --project=notebooks --threads=auto notebooks/fig4_round.jl
```

**Order.** The four case notebooks (`fig4` to `fig7`) are independent of each other and can run in any order. `fig3_models_data.jl` and `fig8_summary.jl` compute nothing: they read the tables the four case notebooks write, and stop with a message naming the missing cases until all four have run.

The synthetic complex model and its data are generated with fixed random seeds. The agent-based model is stochastic and each simulation draws its own seed, so its results will not match the paper's to the last digit.

### Runtimes

Measured on one machine (Apple M4 Max, 16 cores, `--threads=auto`), each notebook run as a script from a fresh Julia depot with the packages already installed and precompiled:

| Notebook | Wall time (measured) |
|---|---|
| `fig4_round.jl`, `fig5_correlated.jl`, `fig6_k_unidentifiable.jl` | about 8–9 minutes each |
| `fig7_abm.jl`, first run (clones and compiles PhysiCell, runs 488 simulations, 12 at a time) | about 21 minutes |
| `fig7_abm.jl`, later runs (finds the finished simulations) | about 1–2 minutes |
| `fig3_models_data.jl`, `fig8_summary.jl` | under a minute each |

Installing and precompiling the environment the first time takes longer than any one notebook. The ABM notebook runs `max(1, Sys.CPU_THREADS - 4)` simulations at a time; with fewer cores it takes longer.

### The ABM: PhysiCell and PhysiCellModelManager.jl

The ABM notebook needs no separate installation of PhysiCell:

- **PhysiCellModelManager.jl** v0.6.4 comes from the BergmanLabRegistry and is pinned in `notebooks/Manifest.toml`.
- **PhysiCell**: on its first run the notebook calls `createProject`, which clones the latest release of the fork <https://github.com/drbergman/PhysiCell> into `notebook_out/abm/pcmm_project/PhysiCell` and compiles it there. The release used for the paper, and cloned at the time of writing, is `1.14.2-drbergman-3.2.1` (commit `0acd1ca55bbda55c31df9084c258f33fbf050c58`). The notebook does not pin it: a later first run clones whatever release is latest then.

The model's inputs (configuration, rule, initial cells and custom code) are in `notebooks/abm_inputs/` and are copied into the project on the first run.

## Outputs

Everything is written under `notebook_out/`:

- `notebook_out/plot/<case>/` and `notebook_out/plot/summary/`: the tables behind the figures. A case notebook writes its own case's tables and its own rows of the tables in `summary/` that all cases share.
- `notebook_out/figures/`: the figures, as PDF and PNG, each composite figure with its panels as separate files.
- `notebook_out/abm/pcmm_project/`: the ABM notebook's PhysiCellModelManager.jl project (the PhysiCell clone, the simulations and their database).

`notebook_out/` is not tracked by git.

## License

MIT; see `LICENSE`.
