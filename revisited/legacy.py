"""The 2015 code, vectorised, with each of its bugs on a switch.

With every bug on, this matches the original pmExecutable.py particle for particle
(see test_pm.py). It exists to measure what each bug did.
"""

from dataclasses import dataclass

import numpy as np
from scipy import fft

import pm


@dataclass(frozen=True)
class Bugs:
    amplitude: bool = True  # curvature spectrum used as if it were the matter spectrum
    duplicates: bool = True  # particle list not cleared when retrying the starting a
    ngp: bool = True  # nearest-grid-point: sub-cell displacements are invisible
    momentum: bool = True  # p = a^2 S rather than a^2 (dD/dt) S
    late_factors: bool = True  # f(a) and a^-2 evaluated one full step early
    kz: bool = True  # kz = pi n / (N/2 + 1) rather than pi n / (N/2)


EDS = pm.Cosmology(om=1.0)
FIXED = Bugs(*[False] * 6)


def legacy_power(k):
    return 2 * np.pi**2 * 2e-9 * k / 0.05


def legacy_displacements(n, box, rng):
    """The original's S(q), including its normalisation: no 1/sqrt(V), k in mixed units."""
    fudge = np.sqrt(box**3) * (box / n) ** 2
    return pm.displacement_field(n, box, legacy_power, rng) * fudge


def eds_growth_rate(a):
    return a**-0.5


def density(x, n, ngp):
    if not ngp:
        return pm.density_contrast(x, n) * len(x) / n**3
    i = np.floor(x + 0.5).astype(np.int64) % n
    cell = (i[:, 0] * n + i[:, 1]) * n + i[:, 2]
    return np.bincount(cell, minlength=n**3).reshape(n, n, n) - 1.0


def acceleration(x, n, a, bugs):
    kx, ky, kz = pm.wavenumbers(n)
    if bugs.kz:
        kz = kz * (n / 2) / (n / 2 + 1)
    sin2 = np.sin(kx / 2) ** 2 + np.sin(ky / 2) ** 2 + np.sin(kz / 2) ** 2
    sin2[0, 0, 0] = 1
    phi_k = -3 / (8 * a) / sin2 * fft.rfftn(density(x, n, bugs.ngp), workers=-1)
    phi_k[0, 0, 0] = 0
    phi = fft.irfftn(phi_k, s=(n,) * 3, workers=-1)
    force = [(np.roll(phi, 1, d) - np.roll(phi, -1, d)).ravel() / 2 for d in range(3)]
    if bugs.ngp:
        i = np.floor(x + 0.5).astype(np.int64) % n
        cell = (i[:, 0] * n + i[:, 1]) * n + i[:, 2]
        return np.stack([g[cell] for g in force], axis=1)
    acc = np.zeros_like(x)
    for cell, w in pm.cic_cells(x, n):
        for d in range(3):
            acc[:, d] += w * force[d][cell]
    return acc


def start(psi, n, da, bugs):
    """The original's retry loop: nudge a until some cell holds enough particles."""
    a = round(0.5 / np.abs(psi).max(), 3)
    if a >= 1:
        raise ValueError(f"unable to start: a = {a}")
    offset = 0 if bugs.ngp else 0.5  # see pm.initial_conditions
    q, copies = pm.lattice(n) + offset, []
    while True:
        a += 0.001
        rate = 1.0 if bugs.momentum else eds_growth_rate(a - da / 2)
        copies.append((q + a * psi, psi * (a - da / 2) ** 2 * rate))
        if not bugs.duplicates:
            break
        if density(np.concatenate([x for x, _ in copies]) - offset, n, True).max() > 2:
            break
    x, p = (np.concatenate(part) for part in zip(*copies))
    return a, x, p


def evolve(x, p, n, a, da, bugs, on_step=None):
    if on_step:
        on_step(a, x, p)
    lag = da if bugs.late_factors else 0
    for _ in range(round((1 - a) / da)):
        acc = acceleration(x, n, a, bugs)
        half = a + da / 2 - lag
        p = p + acc * EDS.f(a - lag) * da
        x = (x + p * EDS.f(half) / half**2 * da) % n
        a += da
        if on_step:
            on_step(a, x, p)
    return a, x, p


def simulate(n, box, bugs=Bugs(), da=0.01, seed=1, on_step=None, cosmo=EDS):
    rng = np.random.default_rng(seed)
    if bugs.amplitude:
        psi = legacy_displacements(n, box, rng)
    else:
        psi = pm.displacement_field(n, box, cosmo.linear_power, rng)
    a, x, p = start(psi, n, da, bugs)
    return evolve(x, p, n, a, da, bugs, on_step)
