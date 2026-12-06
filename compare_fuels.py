"""Compare three fissile fuels: U-233, U-235 and Pu-239 in the same fuel mixture.

Only each isotope's nu and its fission share of absorptions change (see chain_mc.fuel), so any
difference in critical radius comes from eta = neutrons released per neutron absorbed in the fuel.

Run: python compare_fuels.py   (about 20 s)   -> results/fuel_comparison.csv and results/fuel_comparison.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from chain_mc import FUEL_ABSORPTION, ISOTOPES, OTHER_ABSORPTION, diffusion_critical_radius, fuel, k_eff
from sweep_radius import critical_radius

RADII = np.round(np.concatenate(([2.0, 2.5], np.arange(3.0, 6.01, 0.2), [7, 8, 10, 12, 15, 20])), 2)
D_FIT = 0.87  # extrapolation distance fitted for the default material (fit_extrapolation.py)
COLOURS = {"U-233": "#257de0", "U-235": "#f47230", "Pu-239": "#00b894"}
OUT = Path(__file__).parent / "results"


def main():
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    rows, summary = [], []
    for i, name in enumerate(ISOTOPES):
        mat, (nu, sf, sc) = fuel(name), ISOTOPES[name]
        ks = [k_eff(r, mat, n=10_000, seed=100_000 * (i + 1) + int(100 * r))[:2] for r in RADII]
        k, err = map(np.array, zip(*ks))
        rows += [(i, r, kk, e) for r, kk, e in zip(RADII, k, err)]
        rc, rc_err = critical_radius(RADII, k, err)
        eta = nu * sf / (sf + sc)
        summary.append((name, nu, sf / (sf + sc), eta, mat.k_inf, rc, rc_err, diffusion_critical_radius(mat) - D_FIT))
        ax.errorbar(RADII, k, yerr=err, fmt="o-", ms=4, lw=1.5, color=COLOURS[name], capsize=2,
                    label=f"{name}: η = {eta:.2f}, critical radius {rc:.2f}")

    share = FUEL_ABSORPTION / (FUEL_ABSORPTION + OTHER_ABSORPTION)
    print(f"Fuel mixture: the fuel makes {share:.0%} of all absorptions, so k_inf = eta x {share:.2f}\n")
    print(f"{'fuel':7} {'nu':>5} {'fission share':>14} {'eta':>6} {'k_inf':>7} {'R_c Monte Carlo':>18} "
          f"{'R_c diffusion (d=0.87)':>23}")
    for name, nu, p, eta, kinf, rc, rc_err, rcd in summary:
        print(f"{name:7} {nu:5.2f} {p:14.3f} {eta:6.3f} {kinf:7.4f} {rc:11.2f} +/- {rc_err:.2f} {rcd:23.2f}")

    OUT.mkdir(exist_ok=True)
    names = list(ISOTOPES)
    with open(OUT / "fuel_comparison.csv", "w") as f:
        f.write("fuel,radius_mfp,k_mc,k_mc_stderr\n")
        f.writelines(f"{names[i]},{r:.2f},{k:.6f},{e:.6f}\n" for i, r, k, e in rows)

    ax.axhline(1.0, color="#666666", lw=1, ls="--")
    ax.text(RADII[-1], 1.005, "k = 1 (critical)", va="bottom", ha="right", color="#666666", fontsize=9)
    ax.set_xlabel("Disk radius (mean free paths)")
    ax.set_ylabel("Multiplication factor k")
    ax.set_title("Same fuel mixture, three fissile isotopes: higher η goes critical smaller")
    ax.grid(alpha=0.25)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "fuel_comparison.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
