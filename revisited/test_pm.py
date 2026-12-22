from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import legacy
import pm

EDS = pm.Cosmology(om=1.0)


def wrapped(dx, n):
    return (dx + n / 2) % n - n / 2


def test_primordial_amplitude_gives_observed_sigma8():
    c = pm.Cosmology()
    assert 0.78 < c.sigma(8 / c.h) < 0.85


def test_growth_factor():
    assert EDS.growth(0.3) == pytest.approx(0.3, rel=1e-3)
    assert pm.Cosmology().growth(1) == pytest.approx(0.79, abs=0.01)


def test_displacements_reproduce_the_input_spectrum():
    n, box, c = 64, 400, pm.Cosmology()
    amp = 1e-3
    psi = pm.displacement_field(n, box, c.linear_power, np.random.default_rng(3))
    k, p = pm.power_spectrum((pm.lattice(n) + amp * psi) % n, n, box, bins=12)
    use = (k > 0.05) & (k < 0.2)
    assert np.mean(p[use] / (amp**2 * c.linear_power(k[use]))) == pytest.approx(1, abs=0.1)


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_plane_wave_force_matches_poisson_on_every_axis(axis):
    n, amp = 32, 1e-3
    k = 2 * np.pi / n
    q = pm.lattice(n) + 0.5
    x = q.copy()
    x[:, axis] += amp * np.sin(k * q[:, axis])
    acc = pm.acceleration(x % n, n, om=1.0)[:, axis]
    assert np.allclose(acc, 1.5 * amp * np.sin(k * q[:, axis]), atol=0.02 * 1.5 * amp)


def pancake_error(bugs=None, a0=0.1, a1=0.8, n=32):
    """Evolve a single wave that collapses at a = 1; Zel'dovich is exact until then."""
    k = 2 * np.pi / n
    q = pm.lattice(n) + 0.5
    s = np.zeros_like(q)
    s[:, 0] = -np.sin(k * q[:, 0]) / k
    if bugs is None:
        x, _ = pm.evolve((q + a0 * s) % n, a0**1.5 * s, n, EDS, np.geomspace(a0, a1, 60))
    else:
        da = 0.01
        half = a0 - da / 2
        p = s * half ** (2 if bugs.momentum else 1.5)
        steps = round((a1 - a0) / da)
        x = (q + a0 * s) % n
        lag = da if bugs.late_factors else 0
        a = a0
        for _ in range(steps):
            p = p + legacy.acceleration(x, n, a, bugs) * EDS.f(a - lag) * da
            h = a + da / 2 - lag
            x = (x + p * EDS.f(h) / h**2 * da) % n
            a += da
    err = wrapped(x - q - a1 * s, n)[:, 0]
    return np.sqrt(np.mean(err**2) / np.mean((a1 * s[:, 0]) ** 2))


def test_pancake_collapse_matches_exact_solution():
    assert pancake_error() < 0.03


def test_original_scheme_passes_once_fixed_and_fails_before():
    assert pancake_error(legacy.FIXED) < 0.03
    assert pancake_error(replace(legacy.FIXED, momentum=True)) > 0.2


def test_momentum_is_conserved():
    x, p = pm.simulate(24, 60, steps=30, seed=2)
    assert np.abs(p.mean(axis=0)).max() < 1e-10 * np.abs(p).max()


def test_large_scales_grow_linearly():
    # Only modes well above the mesh scale: closer to it, PM forces are softened.
    n, mesh, box, c, a0 = 48, 96, 1500, pm.Cosmology(), 0.05
    start = pm.initial_conditions(n, box, c, a0, np.random.default_rng(5), mesh)[0]
    end, _ = pm.simulate(n, box, c, a_start=a0, steps=40, seed=5, mesh=mesh)
    k, p0 = pm.power_spectrum(start, mesh, box, bins=12)
    _, p1 = pm.power_spectrum(end, mesh, box, bins=12)
    growth = np.sqrt(p1 / p0)[k < 0.01]
    assert growth.mean() == pytest.approx(c.growth(1) / c.growth(a0), rel=0.01)


def test_legacy_model_is_the_original_particle_for_particle():
    r = np.load(Path(__file__).with_name("original_run.npz"))
    n = int(r["n"])
    _, x, p = legacy.evolve(r["x0"] % n, r["p0"], n, float(r["a"]), float(r["da"]), legacy.Bugs())
    assert len(x) > n**3  # the duplicated particles
    assert np.abs(wrapped(x - r["x1"], n)).max() < 1e-6
    assert np.abs(p - r["p1"]).max() < 1e-6
