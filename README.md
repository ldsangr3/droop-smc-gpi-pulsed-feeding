# Code and simulation data: intracellular nutrient storage buffers discrete feeding

Supporting material for the manuscript

> **How Intracellular Nutrient Storage Buffers Discrete Feeding in Continuous
> Microalgal Cultures: Quantification and Design with Sliding Mode Control**
> V. Sangregorio-Soto, E. Y. Mayorga Lancheros, L. Díaz-Muegue, R. de la Hoz.
> Submitted to *Fermentation* (MDPI), 2026. DOI: [to be added on acceptance]

This deposit contains everything needed to reproduce every figure and every number
reported in the paper: the Simulink model of the controlled photobioreactor, the
MATLAB scripts that run the scenarios and draw the figures, the resulting simulation
datasets, and the Python reference implementation used for the open-loop analysis.

## What is in here

| Folder | Contents |
|---|---|
| `matlab/` | Simulink model, scenario runner and figure scripts (closed loop) |
| `matlab/resultados/` | Simulation output, one `.mat` per scenario plus text summaries |
| `python/` | Independent reference implementation of the Droop and Monod models (open loop) |
| `diagrams/` | Scripts that draw the two schematic figures |

## Requirements

- **MATLAB R2026b with Simulink.** The model was last saved in R2026b. Opening it in an
  older release may fail; the `.slx` can be exported to an earlier version from MATLAB.
- **Python 3.8 or later** with `numpy`, `scipy` and `matplotlib`.
- The Python figure scripts typeset their labels with LaTeX (`text.usetex`), so a LaTeX
  installation providing `mathpazo` is needed to produce the PDFs. Turning `usetex` off
  in the style block at the top of each script gives the same figures with
  Matplotlib's own fonts.

## Reproducing the closed-loop results (MATLAB)

From the `matlab/` folder:

```matlab
escenarios                 % runs all scenarios; ~1 min each
escenarios('A1')           % or just one
```

Each run writes `resultados/<name>.mat` (time, x, x*, D, mu, S, q, I_in and the
parameters used) and `resultados/<name>_resumen.txt` with the steady-state figures.
The outputs of all eight scenarios are already included, so the figure scripts below
run without re-simulating.

Scenarios differ only in three variables of the model, set through
`Simulink.SimulationInput`:

| Scenario | `nDmax` (D_max / mu_max) | `f_falla` | `esc_Sin` | Description |
|---|---|---|---|---|
| A1  | 1  | 1   | 0 | Nominal operation, D_max = mu_max |
| A2  | 2  | 1   | 0 | D_max = 2 mu_max |
| A3  | 3  | 1   | 0 | D_max = 3 mu_max |
| A4  | 4  | 1   | 0 | D_max = 4 mu_max |
| A10 | 10 | 1   | 0 | D_max = 10 mu_max |
| A25 | 25 | 1   | 0 | D_max = 25 mu_max |
| A50 | 50 | 1   | 0 | D_max = 50 mu_max |
| B   | 1  | 0.5 | 1 | Steps in S_in (days 10, 15, 20) and a 50% actuator fault at day 10 |

All scenarios use mu_max = 2 day^-1 and an evaluation interval tau = 1e-3 day (86.4 s).
The solver is fixed-step RK4 (ode4) with step tau/10, and a zero-order hold of period
tau sits on the dilution rate, so each pump pulse lasts exactly one interval.

## Reproducing the open-loop reference analysis (Python)

From the `python/` folder:

```bash
python linear.py        # linearization and transfer functions  -> linear.npz
python sweep.py         # sweep of the pulse period             -> sweep.json  (~5 min)
python closedloop.py    # sampled switched control              -> closedloop.json
```

The three result files are included, so the figure scripts can be run directly.
`droop.py` holds the Droop model, the Monod model calibrated to the same steady state,
and the shooting method that finds the periodic orbits under pulsed feeding.

## Which script produces which figure

| Figure | File in the paper | Produced by |
|---|---|---|
| 1 | `sliding_manifold.pdf` | `diagrams/sliding_manifold_make.py` |
| 2 | `Fig_1.pdf` | `diagrams/Fig_1_make.py` |
| 3 | `droop_phase_portrait.pdf` | `python/fig_droop_phase_portrait.py` |
| 4 | `droop_existence_region.pdf` | `python/fig_droop_existence_region.py` |
| 5 | `I_in.pdf` | `matlab/fig_light_input.m` |
| 6 | `Fig_2a.pdf`, `Fig_2b.pdf` | `matlab/fig_closedloop_xD.m` |
| 7 | `Fig_3a.pdf`, `Fig_3b.pdf` | `matlab/fig_closedloop_Sq.m` |
| 8 | `Fig_4.pdf` | `matlab/fig_spectra.m` |
| 9 | `Fig_5.pdf` | `matlab/fig_spectra.m` |
| 10 | `Fig_Dmax_freq.pdf` | `matlab/fig_dmax.m` |
| 11 | `Fig_Dmax_buffer.pdf` | `matlab/fig_dmax.m` |
| 12 | `fig_droop_vs_monod.pdf` | `python/fig_droop_vs_monod.py` |
| 13 | `Fig_8a.pdf`, `Fig_8b.pdf`, `Fig_8c.pdf` | `matlab/fig_scenarioB.m` |
| 14 | `Fig_7a.pdf`, `Fig_7b.pdf` | `matlab/fig_scenarioB.m` |

The MATLAB figure scripts read the `.mat` files in `resultados/`; `fig_spectra` defaults
to scenario A1, `fig_dmax` reads all A scenarios, and `fig_scenarioB` reads B and A1.
Besides the PDFs, each script prints and writes the numbers quoted in the text:
`A1_espectros.txt` (Section 5.1.3), `Dmax_resumen.txt` (Section 5.1.4) and
`B_figuras.txt` (Sections 5.3 and 5.3.1).

## Licence

The code in this deposit is released under the MIT Licence (see `LICENSE`). The
simulation datasets in `matlab/resultados/` are released under CC BY 4.0. Please cite
the paper above when using either.
