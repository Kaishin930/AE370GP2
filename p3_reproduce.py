"""Rebuild report data from IRI profiles and material properties."""

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np

from batch_solver import integrate
from p0_functions import intervals, orbit_profile, orbit_run, panel_charge

DATA = Path(__file__).resolve().parent / "data"
STACKS = list(json.loads((DATA / "materials.json").read_text())["stacks"])
SIZES = np.arange(25.0, 126.0, 12.5)
FIELDS = ["stack", "L_m", "d_um", "peak_V", "peak_abs_Q_per_width_C_m"]


def save(path, fields, rows):
    """Replace a CSV only after all its rows have been computed."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
    tmp.replace(path)
    print(path, flush=True)


def forcing(track):
    """Precompute the three voltage-independent plasma coefficients."""
    p = panel_charge.from_material(STACKS[0], 25, 1.0)
    ne, te, f, h = track[:, 1:5].T
    return np.column_stack(
        [
            p.ion_current(ne, f, h * 1000),
            p.e * ne * np.sqrt(p.kB * te / (2 * np.pi * p.me)),
            p.e / (p.kB * te),
        ]
    )


def solve(case, n, dt, plasma, last, startup=1):
    name, length, thickness = case
    p = panel_charge.from_material(name, thickness, length)
    return integrate(n, dt, length / n, p.C, p.D, p.lam, plasma, last, startup)


def sweep(folder, pool):
    """Run the baseline, threshold, startup and joint refinement studies."""
    track, _ = orbit_profile(DATA, 40, 1.5, 30.0)
    dt = track[1, 0]
    cases = [
        (s, length, d)
        for length in np.arange(5.0, 0.0, -0.25)
        for d in SIZES
        for s in reversed(STACKS)
    ]

    def batch(grid, keys, refine=1, startup=1):
        plasma = forcing(grid)
        step = dt / refine

        def run(case):
            n = 2 * intervals(case[1], 0.015) * refine
            v, q = solve(case, n, step, plasma, step, startup)
            return (*case, max(v), q)

        return list(pool.map(run, keys))

    base = batch(track, cases)
    save(folder / "peaks.csv", FIELDS, base)
    extra = []
    for name in STACKS:
        # Use the approximate L² scaling only to locate additional samples.
        v1 = next(
            v
            for s, length, d, v, q in base
            if s == name and length == 1 and d == 25
        )
        center = round(float(np.sqrt(75 / v1)), 3)
        lengths = [center + a for a in (-0.025, -0.005, 0.005, 0.025)]
        lengths.extend(
            np.arange(5.25, 12.01, 0.25)
            if name.startswith("Kapton")
            else [6.0, 8.0, 10.0, 12.0]
        )
        extra.extend((name, length, 25.0) for length in lengths)
    save(folder / "threshold_25um_extra.csv", FIELDS, batch(track, extra))

    def compare(filename, rows):
        changes = []
        for original, refined in zip(base, rows, strict=True):
            s, length, d, v, q = original
            vf, qf = refined[-2:]
            changes.append(
                (s, length, d, v, vf, abs(v - vf), q, qf, abs(q - qf))
            )
        save(
            folder / filename,
            FIELDS[:3]
            + ["V", "V_fine", "abs_dV", "Q_C_m", "Q_fine_C_m", "abs_dQ_C_m"],
            changes,
        )
        print(
            "Max changes (V, C/m)",
            max(row[5] for row in changes),
            max(row[8] for row in changes),
            flush=True,
        )

    start = np.linspace(track[0], track[1], 512, endpoint=False)
    refined = np.vstack((start, track[1:]))
    compare("startup.csv", batch(refined, cases, startup=512))
    fine, _ = orbit_profile(DATA, 40, dt * 0.500001, 30.0)
    compare("refinement.csv", batch(fine, cases, refine=2))


def profiles(folder, pool):
    """Recompute the 60-case reference comparisons and Table 5."""
    track, _ = orbit_profile(DATA, 3, 0.358, 30.0)
    fine_dt = track[1, 0]
    orbit_dt = 4 * fine_dt
    cases = [
        (s, length, d)
        for s in STACKS
        for length in (0.25, 1.0, 1.5, 3.5, 5.0)
        for d in (25, 75, 125)
    ]

    @cache
    def grid(dt, dx=None, n=400, refine=1):
        end = track[-1, 0]
        steps = int(np.ceil(end / dt - 1e-9))
        t = np.arange(steps + 1) * dt
        t[-1] = end
        last = dt if abs(steps * dt - end) < 1e-8 else end - t[-2]
        columns = [np.interp(t, track[:, 0], a) for a in track[:, 1:5].T]
        plasma = forcing(np.column_stack([t, *columns]))

        def run(case):
            count = n if dx is None else refine * intervals(case[1], dx)
            return solve(case, count, dt, plasma, last)[0]

        return list(pool.map(run, cases))

    def difference(coarse, fine):
        # Compare at the finer nodes, including both grounded ends.
        return max(
            np.max(
                abs(
                    np.interp(
                        np.linspace(0, 1, len(v)), np.linspace(0, 1, len(u)), u
                    )
                    - v
                )
            )
            for u, v in zip(coarse, fine, strict=True)
        )

    adjacent = []
    for dt in (2.0, 1.0):
        err = difference(grid(dt), grid(dt / 2))
        adjacent.append(("time", dt, dt / 2, "", "", 400, err))
    for dx in (0.075, 0.0375):
        err = difference(grid(1.0, dx), grid(1.0, dx / 2))
        adjacent.append(("space", 1, 1, dx, dx / 2, "", err))
    for dt in (2.0, 1.0):
        # Double the actual even interval count for the joint test.
        err = difference(grid(dt, 0.0375), grid(dt / 2, 0.0375, refine=2))
        adjacent.append(("both", dt, dt / 2, 0.0375, 0.01875, "", err))
    save(
        folder / "table5.csv",
        [
            "test",
            "dt_s",
            "fine_dt_s",
            "dx_cap_m",
            "fine_dx_cap_m",
            "fixed_N",
            "max_error_V",
        ],
        adjacent,
    )

    rows = []
    time_ref = grid(fine_dt)
    for dt in (30, 25, 20, 15, 10, 5, 3, 2, 1, 0.5):
        rows.append(("time", dt, "", difference(grid(dt), time_ref)))
    space_ref = grid(orbit_dt, n=1600)
    for dx in (
        0.1,
        0.05,
        0.0475,
        0.045,
        0.04,
        0.0375,
        0.035,
        0.03,
        0.025,
        0.02,
        0.018,
        0.016,
        0.015,
        0.0125,
        0.01,
        0.0075,
        0.005,
    ):
        rows.append(
            ("space", "", dx, difference(grid(orbit_dt, dx), space_ref))
        )
    reference = grid(fine_dt, n=1600)
    for dx in (0.0475, 0.045, 0.04, 0.0375):
        rows.append(("combined", 1, dx, difference(grid(1.0, dx), reference)))
    production = grid(orbit_dt, 0.015, refine=2)
    rows.append(
        ("orbit", f"{orbit_dt:.6f}", 0.0075, difference(production, reference))
    )
    save(
        folder / "profile_errors.csv",
        ["test", "dt_s", "dx_cap_m", "max_error_V"],
        [(test, dt, dx, f"{err:.6f}") for test, dt, dx, err in rows],
    )
    grid.cache_clear()


def histories(root):
    """Generate Figures 2–4 inputs with the full-panel Python solver."""
    n = 2 * intervals(1.0, 0.015)
    header = "time_s,max_abs_V,max_abs_q_C_m2,signed_Q_per_width_C_m"

    def run(track, name, d):
        p = panel_charge.from_material(name, d, 1.0)
        times = track[:, 0]
        ne, te, f, h = np.ascontiguousarray(track[:, 1:5].T)

        def env(t):
            return (
                -100.0,
                np.interp(t, times, ne),
                np.interp(t, times, te),
                np.interp(t, times, f),
                1000 * np.interp(t, times, h),
            )

        return orbit_run(p, n, track, env)

    def write(path, result, fmt="%.18e"):
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        np.savetxt(
            tmp, result, fmt=fmt, delimiter=",", comments="", header=header
        )
        tmp.replace(path)
        print(path, flush=True)

    folder = root / "3orbits"
    track, k = orbit_profile(DATA, 3, 1.5, 30.0)
    rows = []
    for d in SIZES:
        for name in STACKS:
            result = run(track, name, d)
            if name == "Kapton_unexposed" and d == 25:
                write(
                    folder / "Kapton_unexposed_25um_grid2.csv", result, "%.12g"
                )
            for j in range(3):
                peak = result[j * k : (j + 1) * k + 1, 1].max()
                rows.append((name, 1.0, f"{d:g}", j + 1, f"{peak:.12g}"))
    save(folder / "matched_peaks.csv", FIELDS[:3] + ["orbit", "peak_V"], rows)

    track, k = orbit_profile(DATA, 10, 1.5, 30.0)
    for label in ("moving", "repeated"):
        if label == "repeated":
            track[:, 1:] = track[np.arange(len(track)) % k, 1:]
        result = run(track, "Kapton_unexposed", 25)
        write(root / "10orbits" / f"{label}_track.csv", result)


def verify(root):
    """Compare freshly computed results with the checked-in report data."""
    original = DATA.parent / "output"
    if root.resolve() == original:
        raise ValueError("Use a separate results directory for verification.")
    files = (
        "3orbits/matched_peaks.csv",
        "3orbits/Kapton_unexposed_25um_grid2.csv",
        "3orbits/profile_errors.csv",
        "3orbits/table5.csv",
        "10orbits/moving_track.csv",
        "10orbits/repeated_track.csv",
        "sweep_40/peaks.csv",
        "sweep_40/refinement.csv",
        "sweep_40/threshold_25um_extra.csv",
    )

    def read(path):
        return np.genfromtxt(
            path, delimiter=",", names=True, dtype=None, encoding="utf-8"
        )

    for file in files:
        a, b = read(original / file), read(root / file)
        if a.shape != b.shape or a.dtype.names != b.dtype.names:
            raise ValueError(f"Unexpected rows or columns in {file}")
        for key in a.dtype.names:
            if a[key].dtype.kind in "US":
                np.testing.assert_array_equal(a[key], b[key])
            else:
                # Allow floating-point variation in the last digits.
                atol = 1e-14 if "_C_m" in key else 1e-9
                np.testing.assert_allclose(
                    a[key],
                    b[key],
                    atol=atol,
                    rtol=1e-10,
                    err_msg=f"{file} {key}",
                )
        print("Verified", file)

    startup = read(root / "sweep_40/startup.csv")
    baseline = read(root / "sweep_40/peaks.csv")
    if len(startup) != 720:
        raise ValueError("Incomplete startup comparison")
    for key in FIELDS[:3]:
        np.testing.assert_array_equal(startup[key], baseline[key])
    np.testing.assert_allclose(
        startup["V_fine"], baseline["peak_V"], atol=1e-9, rtol=0
    )
    np.testing.assert_allclose(
        startup["Q_fine_C_m"],
        baseline["peak_abs_Q_per_width_C_m"],
        atol=1e-14,
        rtol=0,
    )
    print("Verified startup peaks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "study", choices=["all", "histories", "profiles", "sweep", "verify"]
    )
    parser.add_argument("--output", type=Path, default=Path("reproduced"))
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.study == "verify":
        verify(args.output)
        return
    if args.study in ("histories", "all"):
        histories(args.output)
    with ThreadPoolExecutor(args.workers) as pool:
        if args.study in ("profiles", "all"):
            profiles(args.output / "3orbits", pool)
        if args.study in ("sweep", "all"):
            sweep(args.output / "sweep_40", pool)


if __name__ == "__main__":
    main()
