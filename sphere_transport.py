"""Exact one-speed transport for a bare 3D sphere, as an independent check of the 3D animation (docs/3d.html).

Solves the Peierls integral equation for isotropic scattering, which is exact transport theory, not diffusion:
    phi(r) = integral_0^R q(r') r' / (2 r) [E1(|r - r'|) - E1(r + r')] dr',   q = sigma_s phi + nu sigma_f phi / k
(lengths in mean free paths, sigma_t = 1). The flux is piecewise constant on N cells and the kernel is integrated over
each cell exactly, using integral u E1(u) du = u^2 E1 / 2 - (u + 1) e^-u / 2 and integral E1(u) du = u E1 - e^-u.
Checked against the published benchmark Ua-1-0-SP (Sood, Forster and Parsons, LA-13511, 1999): critical radius
2.4248249802 mean free paths for c = 1.30. Run (about 1.5 min): python sphere_transport.py
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import exp1

from chain_mc import ISOTOPES, Material, fuel

BENCHMARK = Material(sigma_s=0.76, sigma_c=0.04, sigma_f=0.2, nu=2.70)  # Ua-1-0-SP divided by its sigma_t = 0.3264 /cm
BENCHMARK_RC = 2.4248249802
BENCHMARK_FLUX = [0.93244907, 0.74553332, 0.48095413, 0.17177706]  # phi(r) / phi(0) at r / rc = 0.25, 0.5, 0.75, 1


def _F0(u):
    u = np.maximum(u, 1e-300)  # u E1(u) -> 0 as u -> 0
    return u * exp1(u) - np.exp(-u)


def _F1(u):
    u = np.maximum(u, 1e-300)
    return u * u * exp1(u) / 2 - (u + 1) * np.exp(-u) / 2


def kernel(points, edges):
    """A[i, j]: flux at radius points[i] from a unit isotropic source spread over the shell edges[j]..edges[j+1]."""
    r = np.asarray(points, float)[:, None]
    x0, x1 = edges[None, :-1], edges[None, 1:]
    left = lambda x: _F1(r - x) - r * _F0(r - x)    # antiderivative of x E1(r - x) for x < r
    right = lambda x: _F1(x - r) + r * _F0(x - r)   # antiderivative of x E1(x - r) for x > r
    near = np.where(x1 <= r, left(x1) - left(x0),
                    np.where(x0 >= r, right(x1) - right(x0), left(r) - left(x0) + right(x1) - right(r)))
    far = (_F1(r + x1) - r * _F0(r + x1)) - (_F1(r + x0) - r * _F0(r + x0))
    return (near - far) / (2 * r)


def sphere_k(radius, mat, n=400, flux=False):
    """k of a bare sphere and, if asked, its flux at any radii: a function phi(r) normalized to 1 at the centre."""
    edges = np.linspace(0, radius, n + 1)
    A = kernel(edges[:-1] / 2 + edges[1:] / 2, edges)
    M = np.linalg.solve(np.eye(n) - mat.sigma_s * A, A) * mat.nu * mat.sigma_f
    vals, vecs = np.linalg.eig(M)
    i = np.argmax(vals.real)
    if not flux:
        return vals[i].real
    q = np.abs(vecs[:, i].real) * (mat.sigma_s + mat.nu * mat.sigma_f / vals[i].real)  # source in each cell
    phi = lambda pts: kernel(pts, edges) @ q
    return vals[i].real, lambda pts: phi(pts) / phi([1e-9])


def critical_radius(mat, n=400):
    return brentq(lambda R: sphere_k(R, mat, n) - 1, 0.2, 60, xtol=1e-7)


if __name__ == "__main__":
    for n in (200, 400, 800):
        print(f"benchmark, {n} cells: rc = {critical_radius(BENCHMARK, n):.6f} (published {BENCHMARK_RC})")
    k, phi = sphere_k(BENCHMARK_RC, BENCHMARK, 800, flux=True)
    print(f"k at the published radius: {k:.6f}")
    print("flux / centre at r/rc = 0.25, 0.5, 0.75, 1:", np.round(phi(np.array([.25, .5, .75, 1]) * BENCHMARK_RC), 6),
          "published", BENCHMARK_FLUX)
    print("Critical radii of the 3D sphere (mean free paths), for docs/3d.html:")
    print(f"  generic: {critical_radius(Material(), 800):.4f}")
    for name in ISOTOPES:
        print(f"  {name}: {critical_radius(fuel(name), 800):.4f}")
