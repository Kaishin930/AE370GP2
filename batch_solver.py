"""Accelerated Python implementation of the report's symmetric BDF2 solve."""

import math

import numpy as np
from numba import njit


@njit(nogil=True, cache=True)
def integrate(n, dt, dx, cap, diffusion, leakage, forcing, last, startup=1):
    """Return peak absolute voltage at each node and peak |Q| per metre.

    Forcing columns are ion current density, thermal electron current
    magnitude and e/(k_B T_e). Only the left half is needed for uniform
    plasma and identical grounded ends. The last unknown is the midpoint.
    """
    m = n // 2
    previous = np.zeros(m)
    older = np.zeros(m)
    peak = np.zeros(m + 1)
    rhs = np.empty(m)
    trial = np.empty(m)
    inverse = np.empty(m)
    linear = np.empty(m)
    update = np.empty(m)
    max_sum = 0.0
    bus = -100.0

    for k in range(1, len(forcing)):
        # Restart after the optional refined first interval.
        first = k == 1 or (startup > 1 and k == startup + 1)
        step = dt / startup if k <= startup else dt
        a, b, c, h = (
            (1.0, 1.0, 0.0, step) if first else (3.0, 4.0, 1.0, 2 * step)
        )
        shortened = k == len(forcing) - 1 and last < dt and k > 1
        if shortened:
            ratio = last / dt
            a = (1 + 2 * ratio) / (1 + ratio)
            b = 1 + ratio
            c = ratio**2 / (1 + ratio)
            h = last

        r = h * diffusion / dx**2
        diag = a + h * leakage + 2 * r
        ion = h * forcing[k, 0] / cap
        j0 = h * forcing[k, 1] / cap
        alpha = forcing[k, 2]

        # Thomas elimination. Reflection doubles the last subdiagonal.
        if (
            k <= 2
            or shortened
            or (startup > 1 and k in (startup + 1, startup + 2))
        ):
            linear[0] = 1 / diag
            for i in range(1, m):
                sub = 2 * r if i == m - 1 else r
                linear[i] = 1 / (diag - sub * r * linear[i - 1])

        # Test whether the linear solution suppresses electron collection.
        for i in range(m):
            rhs[i] = ion + (b * previous[i] - c * older[i])
            sub = 2 * r if i == m - 1 else r
            left = sub * trial[i - 1] if i else 0.0
            trial[i] = (rhs[i] + left) * linear[i]
        for i in range(m - 2, -1, -1):
            trial[i] += r * linear[i] * trial[i + 1]

        if alpha * (np.max(trial) + bus) >= -60:
            trial[:] = previous
            for iteration in range(40):
                # Solve directly for the next Newton iterate.
                for i in range(m):
                    x = alpha * (trial[i] + bus)
                    thermal = 0.0 if x < -60 else j0 * math.exp(min(x, 0.0))
                    slope = thermal * alpha
                    loss = thermal if x <= 0 else j0 * (1 + x)
                    sub = 2 * r if i == m - 1 else r
                    pivot = sub * r * inverse[i - 1] if i else 0.0
                    inverse[i] = 1 / (diag + slope - pivot)
                    left = sub * update[i - 1] if i else 0.0
                    update[i] = (
                        rhs[i] - loss + slope * trial[i] + left
                    ) * inverse[i]
                for i in range(m - 2, -1, -1):
                    update[i] += r * inverse[i] * update[i + 1]
                error = scale = 0.0
                for i in range(m):
                    error = max(error, abs(update[i] - trial[i]))
                    scale = max(scale, abs(update[i]))
                trial, update = update, trial
                if error <= 1e-10 * (1 + scale):
                    break
            else:
                raise RuntimeError("Newton iteration failed at step", k)

        total = 0.0
        for i in range(m):
            total += trial[i]
            peak[i + 1] = max(peak[i + 1], abs(trial[i]))
        if not math.isfinite(total):
            raise ValueError("Nonfinite voltage at step", k)
        max_sum = max(max_sum, abs(2 * total - trial[-1]))
        older, previous, trial = previous, trial, older

    return np.concatenate((peak, peak[-2::-1])), cap * dx * max_sum
