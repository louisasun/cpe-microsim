# cpe-microsim

**Version 1.0**

An individual-based stochastic model of carbapenemase-producing Enterobacterales
(CPE) transmission in an acute hospital, which compares whole-genome sequencing
against two conventional phenotypic outbreak detection strategies under
identical epidemiological conditions. Detection is applied after the fact to the
same simulated linelist, so no method influences transmission, and the cost and
health consequences of the difference between them are then evaluated.

Written in R, using only the base and `parallel` packages.

## The model

`R/`

| File | Contents |
|---|---|
| `00_load.R` | sources every model file below, in dependency order |
| `01_parameters.R` | fixed parameters, strain distributions, and the hospital configuration grid |
| `02_simulation.R` | the transmission engine: admission, transmission, progression to infection, mortality, discharge and readmission on a daily timestep |
| `03_detection.R` | the three detection methods and the metrics derived from them |
| `04_psa_parameters.R` | the twelve epidemiological parameters sampled in probabilistic analysis, and their distributions |
| `05_calibration.R` | calibration of the transmission parameter, including recalibration within each probabilistic draw |
| `06_cost_cea.R` | cost streams, cost sampling, discounting, life years gained, and the decision rules |
| `07_psa.R` | drivers for the probabilistic run and the fixed-parameter run |
| `08_dsa.R` | one-way sensitivity analysis, the tornado ranking, and parameter importance |

## The analysis scripts

`run/`

| File | Contents |
|---|---|
| `run_deterministic.R` | fixed-parameter sweep across the configuration grid |
| `run_psa.R` | probabilistic run, one configuration per invocation |
| `run_cea.R` | reads what has been run and produces the cost and cost-effectiveness tables |
| `run_dsa.R` | one-way sensitivity analysis over the cost and epidemiological parameters |
| `run_parameter_importance.R` | which parameters account for the variation in the probabilistic result, by regression across draws |
| `run_converged_check.R` | whether draws that missed the calibration tolerance change the result |
| `run_elasticity_check.R` | measures the local response of incidence to the transmission parameter |

`run_cea.R`, `run_parameter_importance.R` and `run_converged_check.R` run no
simulations, and neither does `run_dsa.R` in its default cost arm. They read
output already on disk. `run_dsa.R` re-simulates only when its epidemiological
arm is selected, and `run_elasticity_check.R` always simulates.

## Checks

| File | Contents |
|---|---|
| `RUN-CHECK.R` | parses, loads and exercises the whole pipeline on a small hospital, in under a minute |
| `RUN-PILOT.R` | a short end-to-end run of one configuration, with timings and a projected run time for the full analysis |

## Running it

Set the working directory to this folder first.

```r
setwd("<path to>/cpe-microsim")
source("RUN-CHECK.R")
source("RUN-PILOT.R")
```

Then, from the same folder:

```bash
Rscript run/run_deterministic.R
Rscript run/run_cea.R --in outputs/deterministic --out outputs/deterministic/cea --costs mean

Rscript run/run_psa.R C1300_HO8
Rscript run/run_cea.R
Rscript run/run_dsa.R --tornado-tat 4
```

Options are listed in the header of each script. `outputs/` is created on first
run and holds everything written.

Every random draw is made under an explicit seed, so results do not depend on
how the work is divided across cores or machines. A draw range can be run on its
own and merged with others, and rerunning any range reproduces it exactly.

## Licence

MIT. See `LICENSE`.
