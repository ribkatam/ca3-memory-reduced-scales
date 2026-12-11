# Pattern Storage and Retrieval in CA3-Inspired Spiking Neural Networks at Reduced Scales

Code for:

> Tiruneh R., Kilgore J. A., Adam G. C. *Pattern Storage and Retrieval in CA3-Inspired Spiking Neural Networks at Reduced Scales.*

Reduced versions of the mouse CA3 spiking network of Kopsick et al. (2024) are built at scale factors s = 10^-4, 10^-3 and 10^-2 (198, 904 and 3,750 neurons; pyramidal, basket and MFA ORDEN cells). The network downscaling and Bayesian optimization procedure of Kilgore et al. (2026) is extended with a firing-rate term and a memory term, so that the selected networks reproduce resting activity and store and complete patterns from partial cues. Simulations use CARLsim 6.

Author: Ribka Tiruneh (ribka.tiruneh@gwu.edu)

## Repository layout

| Path | Contents |
|---|---|
| `src/ca3_main_fixed.cpp` | CARLsim network: build, resting run, training, partial-cue test, spike output |
| `src/ca3_experiments.py` | Search (Optuna TPE), selection and evaluation runs |
| `src/ca3_optimizer_original.py`, `src/networkParams.py` | Network reduction, large-scale parameters and search ranges |
| `src/objective.py`, `src/original_params.py`, `src/score_original_resting_adapter.py`, `src/SimLogger.py` | Resting-state score and reading of the simulator output |
| `src/memory_metrics.py`, `src/memory_test.py`, `src/manual_memory.py`, `src/stdp_search.py` | Memory measures (strict reconstruction, precision, recall) and memory tests |
| `ca3_reference_params.json` | Simulation settings and parameters of the large-scale model |
| `run_B_joint_mfa.sh`, `run_B_joint_scale.sh` | Search at s = 10^-4 and at the other scales |
| `seeds_mfa.json`, `make_seeds_mfa.py`, `make_seeds_scale.py` | Starting networks of the searches |
| `paper_pipeline.sh`, `top_trials.py`, `validate_seeds.py`, `paper_experiments.py` | One procedure for every scale: search, ranking, selection, paper runs, archive |
| `figures/` | MATLAB code for Figures 1 to 5 and Supplementary Figures S1 and S2 |

## Requirements

- CARLsim 6.0.0 with the CA3 extensions (`JK_CA3_SNN`), CUDA 11.2. The exact build used for the paper is in the data archive; see `BUILD.md`.
- Python 3 with `optuna`, `numpy`, `scipy`, `matplotlib` (`pip install -r requirements.txt`)
- MATLAB for the figures

## Reproducing the results

Build the simulator into `build/ca3_main` as described in `BUILD.md`. Then, from the repository root, run each scale:

```bash
# s = 10^-4 (198 neurons); starts from the networks in seeds_mfa.json
SEEDS_FILE=seeds_mfa.json bash paper_pipeline.sh 0.0001

# s = 10^-3 and 10^-2: first make their starting networks from trials 124, 153 and 196
# of the 10^-4 search (study_dbs/ca3_joint_mfa_v1.db, from the run above or from the data archive)
python make_seeds_scale.py 0.001     # writes seeds_scale_s001.json
python make_seeds_scale.py 0.01      # writes seeds_scale_s01.json
bash paper_pipeline.sh 0.001         # 904 neurons
bash paper_pipeline.sh 0.01          # 3,750 neurons
```

Each pipeline run searches (200 trials), ranks the top three trials, selects one on seeds 6 to 10, runs the paper conditions (seeds 11 to 20 for the baseline, 11 to 15 for the protocol tests) and writes `paper_outputs_s<scale>.tar.gz`. Finished steps are skipped, so a run can be stopped and restarted.

To draw the figures (MATLAB), extract the three `paper_outputs_*.tar.gz` archives into folders `s0001`, `s001` and `s01`, and the large-scale spike files into `fullscale`:

```matlab
D = '/path/to/data';
addpath(genpath('figures'));
run_paper_figures({fullfile(D,'s0001'), fullfile(D,'s001'), fullfile(D,'s01')}, fullfile(D,'fullscale'), 'out');
```

## Data

The search databases, the simulation outputs of the three reduced networks and of the large-scale model, and the CARLsim build used for the simulations are archived at Zenodo (DOI: to be added). The archived outputs can be used directly to draw the figures and to check every reported value without rerunning the simulations.

## License and credits

The code in this repository is released under the MIT License (see `LICENSE`), copyright Ribka Tiruneh, except as noted below.

- `src/objective.py`, `src/original_params.py` and the function `scaleNet` in `src/networkParams.py` are by Joseph A. Kilgore (Kilgore et al., 2026) and are included unchanged with his permission.
- The large-scale CA3 model and its parameters are from Kopsick et al. (2024), with neuron and connection parameters from Hippocampome.org.
- Simulations use CARLsim 6 with the CA3 extensions of Kopsick et al. (`JK_CA3_SNN`); see `BUILD.md`.

## Funding

U.S. Department of Energy, Office of Science, Grant No. DE-SC0025567.
