# AE 370 Group Project 2 — Satellite insulation charging

This project compares four insulation configurations on a satellite in a
500 km polar orbit. The main figure shows where each 25 µm configuration
reaches a peak absolute panel-to-bus voltage of 75 V over 40 orbits.

**For the main figure**, open [p2_run.ipynb](p2_run.ipynb) and run the last
cell in Section 10. It works independently and saves
`output/figures/threshold_25um.png` and `output/figures/threshold_25um.pdf`.
The [original figure](output/sweep_40/threshold_25um.png) is also available.

## Setup

Use the repository root as the working directory. Both notebooks run with
Python 3.14, NumPy, SciPy, Matplotlib and an IPython kernel. Neither notebook
requires a C++ compiler. With [uv](https://docs.astral.sh/uv/), run

```sh
uv sync
uv run --with jupyterlab jupyter lab
```

In VS Code, you can instead run `uv sync` and select the project's
`.venv` as the notebook kernel. Keep the `data/` and `output/` folders
in place. Each notebook can run independently using **Restart Kernel and Run All**.

## Using the notebooks

### [p1_convergence_test.ipynb](p1_convergence_test.ipynb)

1. Compute the nonlinear Jacobian eigenvalues along an orbit and compare
   the convergence rates of the time integrators.
2. Select time and space steps using the 0.1 V tolerance. Section 3 reads
   [profile_errors.csv](output/3orbits/profile_errors.csv), transcribed
   from the original notebook's three-orbit tables at six decimal places.
   Each error is the maximum across 60 cases. Blank step fields indicate
   a fixed reference grid described in the notebook. The underlying profiles
   are unavailable, so this step applies the tolerance to saved errors.
3. Match the 720 baseline and refined cases by material, length and thickness
   and recompute differences in peak voltage and charge from the saved values.
4. Run the Python charge-balance and startup refinement tests.

### [p2_run.ipynb](p2_run.ipynb)

| Sections | What to look for |
| --- | --- |
| 1–5 | Three-orbit grid sizes, thickness comparisons and a 25 µm Kapton voltage history |
| 6–7 | Changing longitude compared with repeating the first orbit for 10 and 40 orbits |
| 8–9 | Peak voltage and charge versus length and thickness for all 720 configurations |
| 10 | Interpolated lengths at the 75 V limit for 25 µm insulation |

This notebook reads saved results and writes plots to `output/figures/`.
It leaves the original CSVs and figures untouched. If a CSV is missing,
restore it from the repository. Changing model inputs will not update saved
results. The 75 V crossings are interpolated estimates for this modeled orbit.

## Repository layout

| Path | Contents |
| --- | --- |
| `p0_functions.py` | Python panel model, current laws, spatial operator, time integrators and IRI interpolation |
| `data/` | Six IRI latitude profiles and the material properties in `materials.json` |
| `simulation_parameters.json` | Recorded model parameters, grid settings and convergence summary |
| `output/3orbits/` | 1 m panel inputs, both grid histories, peak summaries and profile errors |
| `output/10orbits/`, `output/40orbits/` | Moving and repeated tracks, plasma histories and orbit statistics |
| `output/sweep_40/` | Baseline `peaks.csv`, refined results in `refinement.csv`, extra 25 µm lengths and original plots |
| `output/legacy/` | Earlier resolution checks |
| `output/figures/` | Locally regenerated figures, ignored by Git |
| `sweep.py`, `sweep_solver.cpp` | Original batch solver retained for reference. Running it separately requires C++17 and can replace the baseline CSV. |
| `pyproject.toml`, `src/ae370gp2/` | Environment dependencies and package entry point |

## Reading the results

The model uses a frozen IRI snapshot from 3 December 2026 at 10 UT. The
track begins at the south magnetic pole on the 30° ascending meridian.
Longitude drifts west with Earth rotation and switches by 180° at each pole.
The bus is held at −100 V. The panel starts uncharged and carries its charge
across orbit boundaries.

For the three-orbit histories, grid 1 has 68 spatial intervals and 2,160
steps per orbit. Grid 2 has 136 intervals and 3,960 steps per orbit.
History columns give time in seconds, maximum absolute voltage in V,
maximum absolute surface charge density in C/m² and signed integrated
charge per unit width in C/m. Multiply the last quantity by the uniform
panel width in metres for total charge in coulombs.

In the orbit summaries, `peak_time_s` refers to peak local charge density.
`grid_change_V` measures the change in peak voltage between grids. The
40-orbit sweep records voltage and absolute charge peaks independently,
so they may occur at different times.
