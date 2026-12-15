# AE 370 Group Project 2 — Satellite insulation charging

This study compares four conductive coatings on a satellite in a 500 km
polar orbit. The final plot estimates the panel length at which each
25 µm insulation configuration reaches 75 V relative to the bus.

## Run the notebooks

Open the repository root in VS Code with Python 3.14 and the Jupyter
extension. Run `uv sync --python 3.14` and select the project's `.venv` kernel.
Alternatively, use `python -m pip install -r requirements.txt` in a
virtual environment and select that environment.

Run either notebook from the top with **Restart Kernel and Run All**.
For Figure 9 alone, run the last cell of [p2_run.ipynb](p2_run.ipynb).
It writes `threshold_25um.png` and `threshold_25um.pdf` to
`output/figures/`. All figure exports are local and ignored by Git.

## Reproduce the simulations

Run these commands from the project root with Python 3.14 and uv.

```sh
uv run --python 3.14 --extra reproduce python reproduce.py all
uv run --python 3.14 --extra reproduce python reproduce.py verify
```

With a pip environment, install `requirements.txt` and
`numba==0.68.1`, then use `python reproduce.py all` and
`python reproduce.py verify`. Numba is only needed for the regeneration
script. The saved-data notebooks can run without it.

The first command reads only the original inputs in `data/` and writes
fresh simulation CSVs to `reproduced/`. The second compares those files
with the checked-in results in `output/` and checks the startup study.
To plot the fresh results, change `results_dir = Path("output")` to
`results_dir = Path("reproduced")` in each notebook's first code cell,
then run both notebooks from the top. Figures go into the selected
directory's `figures/` subfolder. This also runs the live verification
tests for Tables 3, 4 and 6.

To regenerate a subset, replace `all` with one of the following commands.
The batch calculations use six threads by default. Add `--workers 2`
to use fewer. Use `--output PATH` to choose a different results folder.

| Command | Calculations |
| --- | --- |
| `histories` | Three-orbit thickness study and ten-orbit moving and repeated tracks for Figures 2–4 |
| `profiles` | All 60 three-orbit cases on successive grids (Table 5) and the common fine reference grids |
| `sweep` | 720 baseline runs, 80 extra lengths for Figure 9, 720 startup checks and 720 jointly refined runs |

[reproduce.py](reproduce.py) defines the cases and CSV outputs.
[batch_solver.py](batch_solver.py) implements the symmetric half-panel
version of the original batch algorithm in Python. Numba compiles the
loops locally. The code performs its own backward Euler startup, BDF2
updates, Newton iterations and tridiagonal solves. No C++ build is required.
The startup test subdivides the first interval into 512 steps and restarts
BDF2 at the normal orbital spacing. See `reproduced/sweep_40/startup.csv`
for its case-by-case comparison.

## Numerical methods

[p0_functions.py](p0_functions.py) contains the panel model, plasma
currents, Jacobian, time integrators and orbit interpolation.
`data/` contains four material configurations and six IRI profiles
from 3 December 2026 at 10 UT. The orbit starts at the south magnetic
pole on the 30° ascending meridian. The bus is held at −100 V.

[p1_convergence_test.ipynb](p1_convergence_test.ipynb) computes the
nonlinear stiffness estimates, convergence rates and charge balance.
The discrete charge residual helps interpret the independent current
integral and the effect of resolving the initial transient.

Two checks use saved simulation results.

- `output/3orbits/profile_errors.csv` contains the maximum differences
  from a common reference across 60 cases, saved to six decimal places.
  The notebook uses these to select steps within 0.1 V. Blank fields
  indicate a fixed grid described in the notebook. The six successive-grid
  comparisons are stored in `output/3orbits/table5.csv`. The `profiles`
  command computes the spatial profiles in memory and saves the maximum
  differences. For joint refinement, the actual even interval count doubles.
- `output/sweep_40/refinement.csv` contains baseline and refined peaks.
  The notebook checks all 720 cases against `peaks.csv` and computes
  the changes when both steps are halved.

## Report figures

[p2_run.ipynb](p2_run.ipynb) reads the saved CSVs under `output/`.
After changing the inputs, regenerate the results before plotting them.

| Figure | Comparison | Data under `output/` |
| --- | --- | --- |
| 2 | Three orbit peaks at nine thicknesses | `3orbits/matched_peaks.csv` |
| 3 | Voltage history of a 1 m unexposed Kapton panel | `3orbits/Kapton_unexposed_25um_grid2.csv` |
| 4 | Changing longitude versus repeating the first orbit | `10orbits/moving_track.csv` and `repeated_track.csv` |
| 5–8 | Peak voltage and charge across 40 orbits | `sweep_40/peaks.csv` |
| 9 | Interpolated 75 V crossings at 25 µm | `sweep_40/peaks.csv` and `threshold_25um_extra.csv` |

The sweep uses 3,960 steps per orbit (about 1.43135 s per step) and
a spacing cap of 0.0075 m. Peak voltage is the maximum absolute
panel-to-bus potential. Charge is integrated along the panel per metre
of width (C/m). The voltage and absolute charge peaks can occur at
different times. The 75 V crossings apply to the modeled conditions.
