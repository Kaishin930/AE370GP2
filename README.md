# AE 370 Group Project 2 — Satellite insulation charging

This study compares four conductive coatings on a satellite in a 500 km
polar orbit. The final plot estimates the panel length at which each
25 µm insulation configuration reaches 75 V relative to the bus.

## Run the notebooks

Open the repository root in VS Code with Python 3.14 and the Jupyter
extension. Run `uv sync` and select the project's `.venv` kernel.
Alternatively, use `python -m pip install -r requirements.txt` in a
virtual environment and select that environment.

Run either notebook from the top with **Restart Kernel and Run All**.
For Figure 9 alone, run the last cell of [p2_run.ipynb](p2_run.ipynb).
It writes `threshold_25um.png` and `threshold_25um.pdf` to
`output/figures/`. All figure exports are local and ignored by Git.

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
  indicate a fixed grid described in the notebook. The raw profiles for
  the successive-grid comparisons in Table 5 are unavailable.
- `output/sweep_40/refinement.csv` contains baseline and refined peaks.
  The notebook checks all 720 cases against `peaks.csv` and computes
  the changes when both steps are halved.

## Report figures

[p2_run.ipynb](p2_run.ipynb) reads the saved CSVs under `output/`.
Changing material or orbit inputs does not regenerate these simulations.
The original batch solver is no longer included.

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
