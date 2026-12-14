# AE370GP2

Open `p2_run.ipynb` from this directory to load the multi-orbit study. The notebook reuses cached histories and computes missing runs. A change to model code, IRI files, material properties or study inputs selects a new output folder.

- `data/` contains the six magnetic IRI latitude sweeps and `materials.json`. Both notebooks use the six 500 km IRI profiles.
- `p0_functions.py` contains the nonlinear solver, IRI interpolation and charge integration.
- `p1_convergence_test.ipynb` tests stability, convergence and charge conservation. The three-orbit comparison compiles the C++17 solver with `c++`. The full 40-orbit check reads `output/sweep_40/refinement.csv`. Set `recompute=True` in `check_sweep` after regenerating the baseline or changing the solver or IRI inputs. The round-step comparison does not overwrite the production settings.
- `output/1m_3orbits_626fb6eb86bc/` contains the 1 m study. Open `thickness_peaks.csv` for the maximum over three orbits and `orbit_peaks.csv` for each orbit, including signed start and end charge per unit width. No pass criterion is applied.

## Reading the runs

Use `*_grid2.csv` for the finer time histories. Grid 1 uses 68 spatial intervals and 2160 time steps per orbit. Grid 2 uses 136 and 3960. Each step records elapsed seconds, the maximum absolute panel-to-bus voltage, maximum absolute surface charge density in C/m², and signed integrated charge per metre of panel width in C/m. Multiply the last quantity by width in metres for total coulombs under the uniform-width assumption. The files contain spatial summaries at every step, not every interior node. Orbit endpoints are shared. The summary column `peak_time_s` refers to the peak local charge density. `grid_change_V` measures the change in the orbit peak between grids, not an exact error bound.

The 500 km idealized circular track starts at the south magnetic pole on a 30° ascending meridian. Longitude shifts west at one revolution per sidereal day and switches by 180° at each pole. This approximates rotation in magnetic coordinates. Linear interpolation uses the six 60°-spaced meridians with periodic wraparound. The profiles are a frozen 2026-12-03 10 UT IRI snapshot. They do not include evolving space weather. The bus remains at −100 V and only the initial state is zeroed.
