"""Fit the extrapolation distance d so that diffusion theory, with zero flux at R + d, matches Monte Carlo.

Uses results/k_vs_radius.csv from sweep_radius.py.
Run: python fit_extrapolation.py   -> results/extrapolation_fit.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq, curve_fit

from chain_mc import Material, diffusion_critical_radius, diffusion_k

OUT = Path(__file__).parent / "results"


def fit_d(r, k, err, mat):
    """Weighted least squares for d. Returns (d, d_err, chi2 per degree of freedom)."""
    (d,), cov = curve_fit(lambda R, d: diffusion_k(R, mat, d), r, k, p0=[0.7], sigma=err, absolute_sigma=True)
    chi2 = np.sum(((k - diffusion_k(r, mat, d)) / err) ** 2) / (len(r) - 1)
    return d, np.sqrt(cov[0, 0]), chi2


def main():
    mat = Material()
    r, k, err, _ = np.loadtxt(OUT / "k_vs_radius.csv", delimiter=",", skiprows=1, unpack=True)

    fits = {}
    for r_min in (2, 5, 8):
        sel = r >= r_min
        fits[r_min] = fit_d(r[sel], k[sel], err[sel], mat)
        d, de, chi2 = fits[r_min]
        print(f"Fit to R >= {r_min:2d}: d = {d:.3f} +/- {de:.3f} mean free paths, chi2/dof = {chi2:.1f}")

    d = fits[5][0]
    rc_fit = brentq(lambda R: diffusion_k(R, mat, d) - 1, 1, 20)
    print(f"\nCritical radius  diffusion (d = 0): {diffusion_critical_radius(mat):.2f}   "
          f"diffusion (d = {d:.2f}): {rc_fit:.2f}   compare with Monte Carlo from sweep_radius.py")

    fig, (ax, axr) = plt.subplots(2, 1, figsize=(7, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
    rr = np.linspace(r.min(), r.max(), 300)
    ax.plot(rr, diffusion_k(rr, mat), color="#f47230", lw=2, ls="--", label="Diffusion, flux zero at the edge")
    ax.plot(rr, diffusion_k(rr, mat, d), color="#f47230", lw=2, label=f"Diffusion, flux zero at R + {d:.2f}")
    ax.errorbar(r, k, yerr=err, fmt="o", ms=6, color="#257de0", capsize=3, label="Monte Carlo")
    ax.axhline(1.0, color="#666666", lw=1, ls=":")
    ax.set_ylabel("Multiplication factor k")
    ax.set_title(f"Fitted extrapolation distance d = {d:.2f} ± {fits[5][1]:.2f} mean free paths (fit to R ≥ 5)")
    ax.legend(frameon=False, loc="lower right")

    axr.axhline(0, color="#666666", lw=1)
    axr.errorbar(r, k - diffusion_k(r, mat, d), yerr=err, fmt="o", ms=5, color="#257de0", capsize=3)
    axr.axvspan(r.min() - 0.5, 4.75, color="#999999", alpha=0.15, lw=0)
    axr.text(3.1, axr.get_ylim()[1], "not in fit", ha="center", va="top", color="#666666", fontsize=9)
    axr.set_ylabel("MC − fit")
    axr.set_xlabel("Disk radius (mean free paths)")
    for a in (ax, axr):
        a.grid(alpha=0.25)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "extrapolation_fit.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
