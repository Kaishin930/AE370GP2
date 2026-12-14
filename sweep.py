"""Run python sweep.py from the project root to save both peaks."""

import csv
import ctypes as ct
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from p0_functions import intervals, orbit_profile, panel_charge

folder = Path("output/sweep_40")
names = ["Kapton_unexposed", "Kapton_ram", "FEP_best", "FEP_worst"]
lengths = np.arange(0.25, 5.01, 0.25)
sizes = np.arange(25.0, 126.0, 12.5)
fields = ["stack", "L_m", "d_um", "peak_V", "peak_abs_Q_per_width_C_m"]


def prepare(tmp, refine=1):
    """Compile the solver and return a runner for individual sweep cases."""
    lib = Path(tmp) / "solver.so"
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-shared",
            "-fPIC",
            "sweep_solver.cpp",
            "-o",
            str(lib),
        ],
        check=True,
    )
    solve = ct.CDLL(str(lib)).sweep
    array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    solve.argtypes = [ct.c_int] * 2 + [ct.c_double] * 6 + [array, array]
    solve.restype = ct.c_int
    track, k = orbit_profile("data", 40, 1.5, 30.0)
    if refine > 1:
        track, k = orbit_profile(
            "data", 40, track[1, 0] * 1.000001 / refine, 30.0
        )
    t, ne, te, f, h = track[:, :5].T
    p = panel_charge.from_material(names[0], 25, 1.0)
    forcing = np.column_stack(
        [
            p.ion_current(ne, f, h * 1000),
            p.e * ne * np.sqrt(p.kB * te / (2 * np.pi * p.me)),
            p.e / (p.kB * te),
        ]
    )

    def run(case):
        name, L, d = case
        p = panel_charge.from_material(name, d, L)
        n = 2 * intervals(L, 0.015) * refine
        peaks = np.empty(2)
        err = solve(
            n, len(t) - 1, t[1], L / n, p.C, p.D, p.lam, -100.0, forcing, peaks
        )
        if err or not np.isfinite(peaks).all():
            raise RuntimeError((case, err))
        return (*case, *peaks)

    return run


def profile_study(cases, track):
    """Return a function for computing peak voltage profiles with BDF2."""
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "profile.so"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-shared",
                "-fPIC",
                "sweep_solver.cpp",
                "-o",
                str(lib),
            ],
            check=True,
        )
        solve = ct.CDLL(str(lib)).envelope
    array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    solve.argtypes = (
        [ct.c_int] * 2 + [ct.c_double] * 6 + [array, array, ct.c_double]
    )
    solve.restype = ct.c_int
    panels = [panel_charge.from_material(s, d, L) for s, L, d in cases]

    def profiles(dt, n=400, dx=None, refine=1):
        T = track[-1, 0]
        steps = int(np.ceil(T / dt - 1e-9))
        times = np.arange(steps + 1) * dt
        times[-1] = T
        ne, te, f, h = [
            np.interp(times, track[:, 0], row) for row in track[:, 1:5].T
        ]
        p = panels[0]
        forcing = np.column_stack(
            [
                p.ion_current(ne, f, h * 1000),
                p.e * ne * np.sqrt(p.kB * te / (2 * np.pi * p.me)),
                p.e / (p.kB * te),
            ]
        )

        def profile(p):
            m = n if dx is None else refine * intervals(p.Lp, dx)
            if m % 2 or m < 4:
                raise ValueError(
                    "Use an even mesh with at least four intervals."
                )
            peak = np.zeros(m // 2 + 1)
            last = dt if abs(steps * dt - T) < 1e-8 else T - times[-2]
            err = solve(
                m,
                steps,
                dt,
                p.Lp / m,
                p.C,
                p.D,
                p.lam,
                -100.0,
                forcing,
                peak,
                last,
            )
            if err:
                raise RuntimeError(f"Newton iteration failed at step {err}")
            return np.r_[peak, peak[-2::-1]]

        with ThreadPoolExecutor(max_workers=5) as pool:
            return list(pool.map(profile, panels))

    return profiles


def check_sweep(recompute=False):
    """Check the 40-orbit peaks on twice as many spatial and time intervals."""
    path = folder / "refinement.csv"
    with (folder / "peaks.csv").open() as f:
        original = list(csv.DictReader(f))
    keys = [(r["stack"], float(r["L_m"]), float(r["d_um"])) for r in original]
    assert set(keys) == {
        (s, L, d) for s in names for L in lengths for d in sizes
    }
    if recompute or not path.exists():
        with (
            tempfile.TemporaryDirectory() as tmp,
            ThreadPoolExecutor(max_workers=6) as pool,
        ):
            refined = prepare(tmp, refine=2)
            results = list(pool.map(refined, keys))
        with path.open("w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(
                [
                    "stack",
                    "L_m",
                    "d_um",
                    "V",
                    "V_fine",
                    "abs_dV",
                    "Q_C_m",
                    "Q_fine_C_m",
                    "abs_dQ_C_m",
                ]
            )
            for r, (s, L, d, v, q) in zip(original, results):
                v0, q0 = (
                    float(r["peak_V"]),
                    float(r["peak_abs_Q_per_width_C_m"]),
                )
                writer.writerow(
                    [s, L, d, v0, v, abs(v - v0), q0, q, abs(q - q0)]
                )
    rows = np.genfromtxt(
        path, delimiter=",", names=True, dtype=None, encoding="utf-8"
    )
    if list(zip(rows["stack"], rows["L_m"], rows["d_um"])) != keys or any(
        row["V"] != float(r["peak_V"])
        or row["Q_C_m"] != float(r["peak_abs_Q_per_width_C_m"])
        for row, r in zip(rows, original)
    ):
        raise ValueError(
            "Cached baseline differs from peaks.csv. Run "
            "check_sweep(recompute=True)."
        )
    return rows


if __name__ == "__main__":
    folder.mkdir(parents=True, exist_ok=True)
    cases = [
        (s, L, d) for L in lengths[::-1] for d in sizes for s in names[::-1]
    ]
    start = time.monotonic()
    with (
        tempfile.TemporaryDirectory() as tmp,
        ThreadPoolExecutor(max_workers=6) as pool,
    ):
        run = prepare(tmp)
        with (folder / "peaks.tmp").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(fields)
            for i, row in enumerate(pool.map(run, cases), 1):
                writer.writerow(row)
                if i % 24 == 0:
                    stream.flush()
                    print(i, round(time.monotonic() - start, 1), flush=True)
        (folder / "peaks.tmp").replace(folder / "peaks.csv")
