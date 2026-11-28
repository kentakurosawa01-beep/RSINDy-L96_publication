# RSINDy-L96

Code accompanying **Sequential Identification of Missing Dynamics through
Sparse Regression and Data Assimilation**.

This package runs 15 Lorenz–96 twin experiments (Cases A, B, C × five
methods) and computes the results behind Figs. 3–9. It generates simple
figures showing the scientific results, not the visual design of the
manuscript figures. No saved experimental data are required.

## Experiments

The five methods are DA, DA + PE, DA + RSINDy, DA + RSINDy + CE, and
DA + RSINDy + CE + OL. PE estimates a shared constant correction; CE
estimates the coefficients of RSINDy-selected terms; OL re-identifies
terms monthly. Cases A, B, and C have constant, periodically varying,
and changing sets of missing terms, respectively (see `core/lorenz96.m`).

The paper settings are in `run_all.m`: 40 state variables, forcing 8,
40 ensemble members, five evaluation years, and 12 months of pretraining.
The ETKF assimilates 20 variables every 0.01 model time units (1.2 hours),
with observation error SD 1 and multiplicative inflation 1.05.

Each experiment starts with `rng(12345)`. All methods in a case share the
same truth. DA, DA + PE, and DA + RSINDy share observation noise; coefficient
ensemble draws in the CE methods shift the random stream, giving different
initial members and noise realizations from the same distributions.
Internal `pe` / `use_parameter_estimation` names mean CE;
`dape` / `use_constant_pe` mean DA + PE.

## Setup and execution

The reference environment is MATLAB R2026a Update 3 and Python 3.9.6 with
the versions in `requirements.txt`. No MATLAB toolboxes are required;
MATLAB's JVM must be enabled. Other environments have not been verified.

From this package directory, in a macOS/Linux shell:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
export RSINDY_PYTHON="$PWD/.venv/bin/python"
matlab -batch "run_all"
```

Use the reference Python version to match the verified environment.
`RSINDY_PYTHON` selects the interpreter; failure stops the run without
switching environments. It can also be set in MATLAB with
`setenv('RSINDY_PYTHON', '/path/to/python')` before calling `run_all`.

`run_all.m` runs the experiments, then the seven analysis scripts.
`core/` contains the numerical routines and Python regression script;
`analysis/` computes diagnostics and saves simple figures.
The full workflow before file consolidation took about 2.5 hours on a
14-core Apple M-series Mac. Runtime depends on the environment.

## Outputs and manuscript figures

All outputs are generated under `results/`, excluded from Git and absent
from this source package. Existing result files are overwritten.

- `experiments/`: 15 experiment MAT files.
- `analysis/`: processed MAT files.
- `figures/`: seven simple PNG figures, corresponding to:
  - Fig. 3: 1.2-hour forecast RMSE during data assimilation.
  - Figs. 4–5: learned-term contributions and estimated coefficients.
  - Fig. 6: true versus estimated missing dynamics in Case C.
  - Fig. 7: mean RMSE of 30-day forecasts.
  - Fig. 8: forecast distributions and temporal correlations at days 20–30.
  - Fig. 9: Case C spatial spectra and MSE decomposition at days 20–30.
- `run_info.txt`: software versions and experiment settings.
- `run_all.log`: console output.

Forecasts for Figs. 7–9 start from the saved truth and use the label
**Baseline**, rather than DA. Generated data, logs, and figures are not
distributed with the source code.

## Verification

Before file consolidation, all 15 five-year experiment results matched the
research code exactly when loaded in the reference environment, including
an execution from a separate directory with a fresh Python environment.
The 25 analysis outputs matched except for metadata and a renamed
description; simple-figure data were checked against the analysis outputs.

After consolidation, verification was limited to static checks and small
helper-function comparisons. The full experiments and analyses have not
been rerun on the consolidated code. The numerical source files in this
package are unchanged from that consolidated version.

## Citation and license

Author: **Kenta Kurosawa**, Center for Environmental Remote Sensing,
Chiba University, Chiba, Japan.

Please cite the accompanying manuscript:

> Kurosawa, Kenta. *Sequential Identification of Missing Dynamics through
> Sparse Regression and Data Assimilation*.

Software citation metadata are provided in `CITATION.cff`.
The archived source for **v1.0.0** is available on Zenodo:
[doi:10.5281/zenodo.24622542](https://doi.org/10.5281/zenodo.24622542).
This version-specific DOI identifies the code release used for citation;
publication details for the manuscript will be added when confirmed.

This code is distributed under the [MIT License](LICENSE).
