"""Sweep the disk radius, estimate k for each, and find the critical radius (k = 1).

Run: python sweep_radius.py   -> results/k_vs_radius.csv and results/k_vs_radius.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from chain_mc import Material, diffusion_critical_radius, diffusion_k, k_eff

RADII = [2, 3, 4, 4.4, 4.5, 4.6, 5, 6, 7, 8, 10, 12, 15, 20]  # mean free paths; dense near k = 1
OUT = Path(__file__).parent / "results"


def critical_radius(r, k, err):
    """Where k = 1, from a weighted quadratic fit to the radii around it: the bracketing pair and one neighbour on each
    side where they exist. Returns (R_c, its error), the error propagated from the fit's covariance.

    k(R) curves, so a straight line through radii 0.2 apart lands up to 0.006 high (tested on the exact transport
    formula); the quadratic's curvature bias is under 0.0002. On 40 replicate sweeps it is unbiased and its error
    is honest or slightly conservative. Plain interpolation between the bracketing pair, used before, divided by a
    slope from two noisy points, so its error bar ranged from about 0.01 to 0.03 depending on the noise.
    """
    r, k, err = map(np.asarray, (r, k, err))
    j = np.argmax(k > 1)
    if j == 0:  # no k > 1, or the first radius is already above 1: index j - 1 would silently wrap around
        raise ValueError("the radii do not bracket k = 1")
    pick = [i for i in (j - 2, j - 1, j, j + 1) if 0 <= i < len(k)]
    x0 = r[pick].mean()  # centring keeps the fit well conditioned
    coef, cov = np.polyfit(r[pick] - x0, k[pick] - 1, 2, w=1 / err[pick], cov="unscaled")
    roots = np.roots(coef)
    roots = roots[np.isreal(roots)].real
    root = roots[np.argmin(np.abs(roots - ((r[j - 1] + r[j]) / 2 - x0)))]  # the crossing between the bracketing pair
    grad = -np.array([root**2, root, 1.0]) / np.polyval(np.polyder(coef), root)  # d(root)/d(coefficients)
    return x0 + root, np.sqrt(grad @ cov @ grad)


def main():
    mat = Material()
    rows = []
    for r in RADII:
        k, err, _ = k_eff(r, mat, n=10_000, seed=int(100 * r))  # seeded by radius, so adding radii changes nothing else
        rows.append((r, k, err, diffusion_k(r, mat)))
        print(f"R = {r:5.1f}   k_MC = {k:.4f} +/- {err:.4f}   k_diffusion = {rows[-1][3]:.4f}")
    r, k, err, kd = map(np.array, zip(*rows))

    rc, rc_err = critical_radius(r, k, err)
    rc_diff = diffusion_critical_radius(mat)
    print(f"\nCritical radius  Monte Carlo: {rc:.3f} +/- {rc_err:.3f}   diffusion theory: {rc_diff:.2f}")
    print(f"k_inf (exact) = {mat.k_inf}")

    OUT.mkdir(exist_ok=True)
    np.savetxt(OUT / "k_vs_radius.csv", np.column_stack((r, k, err, kd)), delimiter=",",
               header="radius_mfp,k_mc,k_mc_stderr,k_diffusion", comments="", fmt="%.6f")

    fig, ax = plt.subplots(figsize=(7, 4.5))
    rr = np.linspace(min(RADII), max(RADII), 300)
    ax.plot(rr, diffusion_k(rr, mat), color="#f47230", lw=2, label="Diffusion theory")
    ax.errorbar(r, k, yerr=err, fmt="o", ms=6, color="#257de0", capsize=3, label="Monte Carlo")
    ax.axhline(1.0, color="#666666", lw=1, ls="--")
    ax.axhline(mat.k_inf, color="#999999", lw=1, ls=":")
    ax.text(min(RADII), 1.005, "k = 1 (critical)", va="bottom", color="#666666", fontsize=9)
    ax.text(min(RADII), mat.k_inf - 0.005, f"k∞ = {mat.k_inf} (exact, no leakage)", va="top",
            color="#666666", fontsize=9)
    ax.set_xlabel("Disk radius (mean free paths)")
    ax.set_ylabel("Multiplication factor k")
    ax.set_title(f"Critical radius: Monte Carlo {rc:.3f} ± {rc_err:.3f}, diffusion {rc_diff:.2f}")
    ax.grid(alpha=0.25)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "k_vs_radius.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
