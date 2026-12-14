"""Model dielectric panel charging along a polar orbit."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal, solve_banded
from scipy.sparse import diags, eye
from scipy.sparse.linalg import spsolve


class panel_charge:
    """Compute panel voltages relative to the spacecraft bus."""

    def __init__(self, epsr, d, sigma, sigma_s, Lp):
        """Initialize the panel geometry and electrical properties.

        Args:
            epsr: Relative permittivity of the dielectric.
            d: Dielectric thickness in meters.
            sigma: Bulk electrical conductivity in S/m.
            sigma_s: Surface sheet conductance in S.
            Lp: Panel length in meters.
        """

        # Constants
        self.e = 1.602176634e-19  # [C]
        self.kB = 1.380649e-23  # [J/K]
        self.me = 9.10938e-31  # [kg]
        self.eps0 = 8.85419e-12  # [F/m]
        self.amu = 1.66054e-27  # [kg]

        # Geometric Properties
        self.Lp = Lp  # [m]
        self.d = d

        # Material Properties
        self.eps = self.eps0 * epsr
        self.C = self.eps / self.d
        self.G = sigma / self.d
        self.D = sigma_s / self.C
        self.lam = self.G / self.C

        self.mu = 3.986004418e14  # [m^3/s^2]
        self.Re = 6371e3  # [m]
        self.epsr = epsr
        self.sigma = sigma
        self.sigma_s = sigma_s

    @classmethod
    def from_material(cls, name, d_um, Lp):
        """Load one coating/substrate combination. Lp is in meters."""
        data = json.loads(
            Path(__file__)
            .with_name("data")
            .joinpath("materials.json")
            .read_text()
        )
        stack = data["stacks"][name]
        material = data["substrates"][stack["substrate"]]
        d_min, d_max = material["d_um"]

        if not d_min <= d_um <= d_max or not Lp > 0:
            raise ValueError("Check panel length and material thickness range.")

        sigma = 100 / material["rho_ohm_cm"]  # [S/m]
        sigma_s = 1 / stack["R_square"]  # [S]
        return cls(material["epsr"], d_um * 1e-6, sigma, sigma_s, Lp)

    def IRI_data(self, filename, psi_b=-100.0):
        """Return a time-dependent environment from a normalized CSV."""
        data = np.genfromtxt(filename, delimiter=",", names=True, ndmin=1)
        t, ne, Te, f_O, h = [
            data[key]
            for key in ("time_s", "ne_m3", "Te_K", "O_fraction", "h_km")
        ]

        if len(t) < 2 or t[0] != 0 or np.any(np.diff(t) <= 0):
            raise ValueError("Require increasing times starting at zero.")

        if (
            not np.isfinite([t, ne, Te, f_O, h]).all()
            or np.any(ne <= 0)
            or np.any(Te <= 0)
            or np.any((f_O < 0) | (f_O > 1))
            or np.any(h <= 0)
        ):
            raise ValueError(
                "Check missing IRI values, densities, temperatures "
                "and O+ fractions."
            )

        h = h * 1000  # [m]

        def environment(time):
            if not 0 <= time <= t[-1] + 1e-12 * max(1, t[-1]):
                raise ValueError("Time outside the supplied profile.")
            bus = psi_b(time) if callable(psi_b) else psi_b

            return bus, *(np.interp(time, t, a) for a in (ne, Te, f_O, h))

        return environment

    def build_A(self, n):
        """n intervals, n-1 unknowns. Both edge voltages are zero."""
        if n < 2:
            raise ValueError("Need at least one interior node.")

        dx = self.Lp / n
        r = self.D / (dx**2)
        A = diags([r, -2 * r - self.lam, r], [-1, 0, 1], (n - 1, n - 1), "csc")
        return A

    def electron_current(self, psi_s, ne, Te):
        """Signed current density at each node [A/m^2]."""
        JE0 = self.e * ne * np.sqrt(self.kB * Te / (2 * np.pi * self.me))
        alpha = self.e * np.asarray(psi_s) / (self.kB * Te)

        # Clip only the exponent so the unused branch cannot overflow.
        return -JE0 * np.where(
            alpha < 0, np.exp(np.minimum(alpha, 0)), 1 + alpha
        )

    def ion_current(self, ne, f_O, h):
        """O+ ram current density [A/m^2]. Altitude h in meters."""
        v_sc = np.sqrt(self.mu / (self.Re + h))
        return self.e * f_O * ne * v_sc

    def plasma_current(self, V, psi_b, ne, Te, f_O, h):
        """Return the net plasma current density in A/m²."""
        Je = self.electron_current(V + psi_b, ne, Te)
        Ji = self.ion_current(ne, f_O, h)
        return Je + Ji

    def rhs(self, V, t, A, env):
        """Return the time derivative of interior voltages [V/s]."""
        return A @ V + self.plasma_current(V, *env(t)) / self.C

    def jacobian(self, V, t, A, env, bands=None):
        """Return the RHS Jacobian. Ram current is independent of voltage."""
        psi_b, ne, Te, f_O, h = env(t)
        JE0 = self.e * ne * np.sqrt(self.kB * Te / (2 * np.pi * self.me))
        a = self.e / (self.kB * Te)
        dJe = -JE0 * a * np.exp(np.minimum(a * (V + psi_b), 0))
        if bands is not None:
            main, off = bands
            return main + dJe / self.C, off
        return A + diags(dJe / self.C, 0, format="csc")

    def _grid(self, V_start, t_end, dt):
        if dt <= 0 or t_end <= 0:
            raise ValueError("Times must be positive.")

        n = round(t_end / dt)

        if n < 1 or not np.isclose(n * dt, t_end, rtol=1e-12, atol=0):
            raise ValueError("Choose dt that divides t_end.")

        V = np.zeros((n + 1, len(V_start)))
        V[0] = V_start
        return V, np.linspace(0, t_end, n + 1)

    def forward_euler(self, f, V_start, t_end, dt):
        """Lecture 10. Use the slope at the current time."""
        V, times = self._grid(V_start, t_end, dt)
        for k in range(len(times) - 1):
            V[k + 1] = V[k] + dt * f(V[k], times[k])
        return V, times

    def ab2(self, f, V_start, t_end, dt):
        """Lectures 11 and 21. Explicit Adams-Bashforth with one Heun step."""
        V, times = self._grid(V_start, t_end, dt)

        # Heun startup (Lecture 10)
        f_prev = f(V[0], times[0])
        guess = V[0] + dt * f_prev
        V[1] = V[0] + dt / 2 * (f_prev + f(guess, times[1]))

        for k in range(1, len(times) - 1):
            f_now = f(V[k], times[k])
            V[k + 1] = V[k] + dt / 2 * (3 * f_now - f_prev)
            f_prev = f_now
        return V, times

    def _newton(self, residual, jac, guess, t, a, h, tol, max_iter):
        """Solve R(W) = 0 with derivative a*I - h*J_f via sparse updates."""
        W = guess.copy()
        I = None

        for m in range(max_iter):
            R = residual(W)
            J = jac(W, t)
            if isinstance(J, tuple):
                # Symmetric tridiagonal Jacobian stored as two diagonals.
                main, off = J
                JR = np.zeros((3, len(W)))
                JR[0, 1:] = JR[2, :-1] = -h * off
                JR[1] = a - h * main
                delta = solve_banded((1, 1), JR, -R)
            else:
                if I is None:
                    I = eye(len(W), format="csc")
                delta = spsolve(a * I - h * J, -R)
            W += delta
            if not np.isfinite(W).all():
                raise FloatingPointError(f"Nonfinite solution at t={t}")
            if np.max(abs(delta)) <= tol * (1 + np.max(abs(W))):
                return W
        raise RuntimeError(
            f"Newton failed at t={t} after {max_iter} iterations."
        )

    def _backward_step(self, f, jac, v, t, dt, tol, max_iter):
        # Lecture 10 residual at the new time. Use the previous state as
        # the guess because an explicit predictor can overshoot on a stiff grid.
        def residual(W):
            return W - v - dt * f(W, t)

        return self._newton(residual, jac, v, t, 1, dt, tol, max_iter)

    def backward_euler(
        self, f, jac, V_start, t_end, dt, tol=1e-10, max_iter=20
    ):
        """Lecture 10 backward Euler with the panel's sparse Newton solve."""
        V, times = self._grid(V_start, t_end, dt)

        for k in range(len(times) - 1):
            V[k + 1] = self._backward_step(
                f, jac, V[k], times[k + 1], dt, tol, max_iter
            )
        return V, times

    def bdf2(self, f, jac, V_start, t_end, dt, tol=1e-10, max_iter=20):
        """Lecture 13 BDF2 with the backward Euler startup from Lecture 21."""
        V, times = self._grid(V_start, t_end, dt)
        V[1] = self._backward_step(f, jac, V[0], times[1], dt, tol, max_iter)

        for k in range(1, len(times) - 1):
            t = times[k + 1]

            def residual(W):
                return 3 * W - 4 * V[k] + V[k - 1] - 2 * dt * f(W, t)

            V[k + 1] = self._newton(
                residual, jac, V[k], t, 3, 2 * dt, tol, max_iter
            )
        return V, times

    def exact_solution(self, n, t, V0=-10.0, semidiscrete=False):
        """No plasma. First sine mode at the interior nodes."""
        dx = self.Lp / n
        x = np.arange(1, n) * dx
        rate = self.D * (np.pi / self.Lp) ** 2 + self.lam

        if semidiscrete:
            rate = 4 * self.D / dx**2 * np.sin(np.pi / (2 * n)) ** 2 + self.lam
        return V0 * np.sin(np.pi * x / self.Lp) * np.exp(-rate * t)

    def solve_pass(self, n, steps, duration, env, *, dt=None):
        """Advance the IRI pass with BDF2 and the banded Jacobian."""
        A = self.build_A(n)
        bands = A.diagonal(), A.diagonal(1)
        # Newton evaluates the same atmosphere several times per step.
        from functools import lru_cache

        atmosphere = lru_cache(maxsize=1)(env)
        f = lambda v, t: self.rhs(v, t, A, atmosphere)
        jac = lambda v, t: self.jacobian(v, t, A, atmosphere, bands)
        if dt is None:
            dt = duration / steps
        if steps < 1 or not (steps - 1) * dt < duration <= steps * dt + 1e-10:
            raise ValueError("Use ceil(duration/dt) steps.")
        if np.isclose(steps * dt, duration, rtol=1e-12, atol=0):
            return self.bdf2(f, jac, np.zeros(n - 1), duration, dt, max_iter=40)
        if steps == 1:
            return self.bdf2(
                f, jac, np.zeros(n - 1), duration, duration, max_iter=40
            )

        # Only the last interval is shorter. Use variable-step BDF2 there.
        V, t = self.bdf2(
            f, jac, np.zeros(n - 1), (steps - 1) * dt, dt, max_iter=40
        )
        h = duration - t[-1]
        r = h / dt
        a = (1 + 2 * r) / (1 + r)

        def residual(W):
            return (
                a * W
                - (1 + r) * V[-1]
                + r**2 / (1 + r) * V[-2]
                - h * f(W, duration)
            )

        last = self._newton(residual, jac, V[-1], duration, a, h, 1e-10, 40)
        return np.vstack((V, last)), np.append(t, duration)

    def spectrum(self, V, times, env):
        """Return fast and slow eigenvalues along an already computed pass."""
        A = self.build_A(V.shape[1] + 1)
        bands = A.diagonal(), A.diagonal(1)
        eig = []
        for v, t in zip(V, times):
            main, off = self.jacobian(v, t, A, env, bands)
            lam = eigvalsh_tridiagonal(main, off)
            eig.append((lam[0], lam[-1]))
        return np.array(eig).T


def intervals(L, dx):
    """Return the smallest even interval count meeting the spacing limit."""
    return max(4, 2 * int(np.ceil(L / (2 * dx) - 1e-12)))


def orbit_profile(folder, orbits, dt_cap, start_lon=0.0):
    """Sample a frozen magnetic grid along a track from the south pole."""
    folder = Path(folder)
    fields = []
    for lon in range(0, 360, 60):
        path = folder / f"iri_output_{lon}.txt"
        lines = path.read_text().splitlines()
        header = next(line for line in lines if "geom Lat/Long/Alt=" in line)
        _, longitude, height = map(float, header.split("=")[-1].split("/"))
        if (
            longitude != lon
            or height != 500
            or "2026/1203/10.0UT" not in header
        ):
            raise ValueError(f"Unexpected IRI coordinates or epoch in {path}")
        first = next(
            i + 1 for i, line in enumerate(lines) if "GEOM Ne/cm-3" in line
        )
        lat, ne, Te, O = np.loadtxt(
            path, skiprows=first, usecols=(0, 1, 5, 6)
        ).T
        if not np.array_equal(lat, np.arange(-90, 91)):
            raise ValueError(f"Missing latitudes in {path}")
        fields.append(np.column_stack((ne * 1e6, Te, O / 1000)))

    grid = np.array(fields)
    if (
        not np.isfinite(grid).all()
        or (grid[:, :, :2] <= 0).any()
        or (grid[:, :, 2] < 0).any()
        or (grid[:, :, 2] > 1).any()
    ):
        raise ValueError("Invalid IRI values")

    period = 2 * np.pi * np.sqrt((6371e3 + height * 1000) ** 3 / 3.986004418e14)
    # Hit every latitude knot and every orbit boundary exactly.
    subdivisions = int(np.ceil(period / (360 * dt_cap)))
    steps = 360 * subdivisions
    k = np.arange(orbits * steps + 1)
    t = period * (k / steps)
    phase = (k % steps) / subdivisions
    latitude = 90 - abs(phase - 180)
    longitude = (start_lon + 180 * (phase >= 180) - 360 * t / 86164.1) % 360

    # Linear interpolation in latitude and periodic interpolation in longitude.
    i = np.floor(longitude / 60).astype(int)
    j = np.minimum(np.floor(latitude + 90).astype(int), 179)
    a = (longitude / 60 - i)[:, None]
    b = (latitude + 90 - j)[:, None]
    north = (1 - b) * grid[i, j] + b * grid[i, j + 1]
    other = (1 - b) * grid[(i + 1) % 6, j] + b * grid[(i + 1) % 6, j + 1]
    plasma = (1 - a) * north + a * other
    return np.column_stack(
        (t, plasma, np.full(len(t), height), latitude, longitude)
    ), steps


def orbit_run(panel, n, track, env):
    """One continuous BDF2 solve. No resets at the equator or poles."""
    V, t = panel.solve_pass(n, len(track) - 1, track[-1, 0], env)
    peak = np.max(abs(V), axis=1)
    # Zero boundary values leave only interior terms in the trapezoid sum.
    charge = panel.C * (panel.Lp / n) * V.sum(axis=1)
    return np.column_stack((t, peak, panel.C * peak, charge))
