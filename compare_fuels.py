"""Compare three fissile fuels, U-233, U-235 and Pu-239, in the same fuel mixture, two ways.

Equal absorption rate: the fuel absorbs at the same rate whatever the isotope, so only nu and the
fission share of absorptions change. Any difference comes from eta = neutrons per neutron absorbed.
Equal atoms: the same number of fuel atoms as the U-235 mixture, so the fuel also absorbs in
proportion to its sigma_a. That changes the fuel's share of absorptions and the mean free path.
Lengths are in mean free paths of the U-235 mixture throughout (see chain_mc.fuel).
Critical fuel: fuel atoms in a critical disk (atom density x pi R_c^2) relative to U-235, the 2D critical mass.

Run: python compare_fuels.py   (about 40 s)   -> results/fuel_comparison.csv and results/fuel_comparison.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from chain_mc import ISOTOPES, OTHER_ABSORPTION, diffusion_critical_radius, fuel, k_eff
from sweep_radius import critical_radius

RADII = np.round(np.concatenate(([1.5], np.arange(1.8, 6.01, 0.2), [7, 8, 10, 12, 15, 20])), 2)
MODES = {"equal absorption rate": False, "equal atoms": True}
D_FIT = 0.87  # extrapolation distance in the mixture's own mean free paths, fitted for the default (fit_extrapolation.py)
COLOURS = {"U-233": "#257de0", "U-235": "#f47230", "Pu-239": "#00b894"}
OUT = Path(__file__).parent / "results"


def main():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    rows = []
    for m, ((mode, equal_atoms), ax) in enumerate(zip(MODES.items(), axes)):
        print(f"\n{mode.capitalize()}")
        print(f"{'fuel':7} {'eta':>6} {'fuel share':>11} {'mean free path':>15} {'k_inf':>7} {'R_c Monte Carlo':>18} "
              f"{'R_c diffusion':>14} {'critical fuel vs U-235':>23}")
        table = []
        for i, name in enumerate(ISOTOPES):
            mat, (nu, sf, sc) = fuel(name, equal_atoms), ISOTOPES[name]
            ks = [k_eff(r, mat, n=10_000, seed=1_000_000 * m + 100_000 * (i + 1) + int(100 * r))[:2] for r in RADII]
            k, err = map(np.array, zip(*ks))
            rows += [(mode, name, r, kk, e) for r, kk, e in zip(RADII, k, err)]
            rc, rc_err = critical_radius(RADII, k, err)
            rc_diff = diffusion_critical_radius(mat) - D_FIT / mat.sigma_t
            eta, share = nu * sf / (sf + sc), 1 - OTHER_ABSORPTION / mat.sigma_a
            # fuel atom density relative to U-235: equal atoms by construction, else the fixed rate N sigma_a needs
            # fewer atoms of a stronger absorber
            density = 1.0 if equal_atoms else (ISOTOPES["U-235"][1] + ISOTOPES["U-235"][2]) / (sf + sc)
            table.append((name, eta, share, mat, rc, rc_err, rc_diff, density * rc**2))
            ax.errorbar(RADII, k, yerr=err, fmt="o-", ms=3.5, lw=1.5, color=COLOURS[name], capsize=2,
                        label=f"{name}: k∞ = {mat.k_inf:.2f}, critical radius {rc:.2f}")
        ref = next(row[-1] for row in table if row[0] == "U-235")
        for name, eta, share, mat, rc, rc_err, rc_diff, amount in table:
            print(f"{name:7} {eta:6.3f} {share:11.3f} {1 / mat.sigma_t:15.3f} {mat.k_inf:7.4f} "
                  f"{rc:11.2f} +/- {rc_err:.2f} {rc_diff:14.2f} {amount / ref:23.2f}")
        ax.axhline(1.0, color="#666666", lw=1, ls="--")
        ax.text(RADII[-1], 1.005, "k = 1 (critical)", va="bottom", ha="right", color="#666666", fontsize=9)
        ax.set_title(mode.capitalize())
        ax.set_xlabel("Disk radius (mean free paths of the U-235 mixture)")
        ax.grid(alpha=0.25)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.legend(frameon=False, loc="lower right")
    axes[0].set_ylabel("Multiplication factor k")
    fig.suptitle("The fuel ranking depends on what is held fixed: η alone (left), or η plus how strongly the fuel absorbs (right)")

    OUT.mkdir(exist_ok=True)
    with open(OUT / "fuel_comparison.csv", "w") as f:
        f.write("mode,fuel,radius_mfp,k_mc,k_mc_stderr\n")
        f.writelines(f"{mode},{name},{r:.2f},{k:.6f},{e:.6f}\n" for mode, name, r, k, e in rows)
    fig.tight_layout()
    fig.savefig(OUT / "fuel_comparison.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
