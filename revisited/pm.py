"""Particle-mesh simulation of structure formation: the 2015 project, corrected.

Units are the ones the original used: lengths in mesh cells, time in 1/H0, and
momentum p = a^2 dx/dt. Then, with f(a) = H0 / (da/dt):

    laplacian(phi) = 3/2 * Om * delta / a,   dp/da = -f grad(phi),   dx/da = f p / a^2
"""

from dataclasses import dataclass

import numpy as np
from scipy import fft
from scipy.integrate import quad

C_KM_S = 299792.458


@dataclass(frozen=True)
class Cosmology:
    """Flat LCDM. a_s is the amplitude of the *curvature* spectrum, at 0.05 / Mpc."""

    om: float = 0.31
    ob: float = 0.049
    h: float = 0.677
    ns: float = 0.965
    a_s: float = 2.1e-9

    def f(self, a):
        """H0 / (da/dt)."""
        return (self.om / a + (1 - self.om) * a**2) ** -0.5

    def growth(self, a):
        """Linear growth factor D, normalised so D = a during matter domination."""
        integral = quad(lambda x: self.f(x) ** 3, 0, a)[0]
        return 2.5 * self.om * integral / (a * self.f(a))

    def growth_rate(self, a):
        """dD/dt in units of H0."""
        eps = 1e-4 * a
        return (self.growth(a + eps) - self.growth(a - eps)) / (2 * eps) / self.f(a)

    def transfer(self, k):
        """Eisenstein & Hu (1998) zero-baryon-wiggle transfer function. k in 1/Mpc."""
        om_h2, ob_h2, fb = self.om * self.h**2, self.ob * self.h**2, self.ob / self.om
        theta = 2.7255 / 2.7
        s = 44.5 * np.log(9.83 / om_h2) / np.sqrt(1 + 10 * ob_h2**0.75)
        alpha = 1 - 0.328 * np.log(431 * om_h2) * fb + 0.38 * np.log(22.3 * om_h2) * fb**2
        gamma = self.om * self.h * (alpha + (1 - alpha) / (1 + (0.43 * k * s) ** 4))
        q = k / self.h * theta**2 / gamma
        l0 = np.log(2 * np.e + 1.8 * q)
        return l0 / (l0 + (14.2 + 731 / (1 + 62.5 * q)) * q**2)

    def linear_power(self, k):
        """Matter P(k) in Mpc^3, scaled to D = 1. Multiply by D(a)^2 for epoch a."""
        curvature = 2 * np.pi**2 / k**3 * self.a_s * (k / 0.05) ** (self.ns - 1)
        poisson = 0.4 * (k * C_KM_S / (100 * self.h)) ** 2 / self.om
        return curvature * (poisson * self.transfer(k)) ** 2

    def sigma(self, radius, a=1.0):
        """RMS linear density contrast in spheres of the given radius in Mpc."""
        k = np.geomspace(1e-4, 50 / radius, 6000)
        x = k * radius
        window = 3 * (np.sin(x) - x * np.cos(x)) / x**3
        integrand = self.linear_power(k) * window**2 * k**3 / (2 * np.pi**2)
        return self.growth(a) * np.sqrt(np.trapezoid(integrand, np.log(k)))


def wavenumbers(n):
    """kx, ky, kz of an rfftn mesh, in radians per cell."""
    kx = 2 * np.pi * np.fft.fftfreq(n)
    kz = 2 * np.pi * np.fft.rfftfreq(n)
    return kx[:, None, None], kx[None, :, None], kz[None, None, :]


def displacement_field(n, box, power, rng):
    """Zel'dovich displacement psi in cells, for a P(k) in Mpc^3. Shape (n^3, 3)."""
    noise = fft.rfftn(rng.standard_normal((n, n, n)), workers=-1)
    ks = wavenumbers(n)
    k2 = sum(k**2 for k in ks)
    k2[0, 0, 0] = 1
    cell = box / n
    delta = noise * np.sqrt(power(np.sqrt(k2) / cell) / cell**3)
    delta[0, 0, 0] = 0
    psi = np.empty((n**3, 3))
    for axis, k in enumerate(ks):
        # The Nyquist mode has no well-defined sign, so its gradient must be zero.
        odd = np.where(np.isclose(np.abs(k), np.pi), 0, k)
        psi[:, axis] = fft.irfftn(1j * odd / k2 * delta, s=(n,) * 3, workers=-1).ravel()
    return psi


def lattice(n):
    g = np.arange(n, dtype=float)
    return np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)


def cic_cells(x, n):
    """The 8 cells around each particle and their weights (cloud in cell)."""
    base = np.floor(x).astype(np.int64)
    frac = x - base
    lo, hi = base % n, (base + 1) % n
    for corner in np.ndindex(2, 2, 2):
        idx = [hi[:, d] if c else lo[:, d] for d, c in enumerate(corner)]
        w = np.prod([frac[:, d] if c else 1 - frac[:, d] for d, c in enumerate(corner)], axis=0)
        yield (idx[0] * n + idx[1]) * n + idx[2], w


def density_contrast(x, n):
    mesh = np.zeros(n**3)
    for cell, w in cic_cells(x, n):
        mesh += np.bincount(cell, weights=w, minlength=n**3)
    return mesh.reshape(n, n, n) * (n**3 / len(x)) - 1


def acceleration(x, n, om):
    """-grad(a * phi) at each particle. The 1/a belongs in the kick factor."""
    ks = wavenumbers(n)
    sin2 = sum(np.sin(k / 2) ** 2 for k in ks)
    sin2[0, 0, 0] = 1
    phi_k = -3 * om / 8 / sin2 * fft.rfftn(density_contrast(x, n), workers=-1)
    phi_k[0, 0, 0] = 0
    phi = fft.irfftn(phi_k, s=(n,) * 3, workers=-1)
    force = [(np.roll(phi, 1, d) - np.roll(phi, -1, d)).ravel() / 2 for d in range(3)]
    acc = np.zeros_like(x)
    for cell, w in cic_cells(x, n):
        for d in range(3):
            acc[:, d] += w * force[d][cell]
    return acc


def evolve(x, p, n, cosmo, a_steps, on_step=None):
    """Kick-drift-kick leapfrog through the scale factors in a_steps."""
    acc = acceleration(x, n, cosmo.om)
    if on_step:
        on_step(a_steps[0], x, p)
    for a0, a1 in zip(a_steps[:-1], a_steps[1:]):
        mid = np.sqrt(a0 * a1)
        p = p + acc * quad(lambda a: cosmo.f(a) / a, a0, mid)[0]
        x = (x + p * quad(lambda a: cosmo.f(a) / a**2, a0, a1)[0]) % n
        acc = acceleration(x, n, cosmo.om)
        p = p + acc * quad(lambda a: cosmo.f(a) / a, mid, a1)[0]
        if on_step:
            on_step(a1, x, p)
    return x, p


def initial_conditions(n, box, cosmo, a, rng, mesh=None):
    """Positions and momenta of n^3 particles at scale factor a, in mesh cells."""
    mesh = mesh or n
    psi = displacement_field(n, box, cosmo.linear_power, rng) * (mesh / n)
    # Half a cell off the mesh points: CIC weights have a kink exactly on them, which
    # would misplace the force from small displacements.
    x = (lattice(n) * (mesh / n) + 0.5 + cosmo.growth(a) * psi) % mesh
    return x, a**2 * cosmo.growth_rate(a) * psi


def simulate(n, box, cosmo=Cosmology(), a_start=0.02, steps=120, seed=1, mesh=None, on_step=None):
    mesh = mesh or n
    x, p = initial_conditions(n, box, cosmo, a_start, np.random.default_rng(seed), mesh)
    return evolve(x, p, mesh, cosmo, np.geomspace(a_start, 1, steps + 1), on_step)


def power_spectrum(x, n, box, bins=24):
    """Measured (k, P) in 1/Mpc and Mpc^3, corrected for CIC smoothing."""
    ks = wavenumbers(n)
    window = np.prod(np.broadcast_arrays(*(np.sinc(k / (2 * np.pi)) ** 2 for k in ks)), axis=0)
    dk = fft.rfftn(density_contrast(x, n), workers=-1) / window
    k = np.sqrt(sum(k**2 for k in ks)) * n / box
    weight = np.full(k.shape, 2.0)
    weight[..., 0] = weight[..., -1] = 1
    edges = np.geomspace(2 * np.pi / box * 0.9, np.pi * n / box, bins + 1)
    which = np.digitize(k.ravel(), edges)
    count = np.bincount(which, weight.ravel(), bins + 2)[1:-1]
    power = np.bincount(which, (weight * np.abs(dk) ** 2).ravel(), bins + 2)[1:-1]
    kmean = np.bincount(which, (weight * k).ravel(), bins + 2)[1:-1]
    ok = count > 0
    return kmean[ok] / count[ok], power[ok] / count[ok] * box**3 / n**6
