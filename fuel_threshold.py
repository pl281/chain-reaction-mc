"""How little fuel still allows a chain reaction: critical radius as the fuel is diluted.

The fuel atoms are scaled by `amount` (1 = the reference U-235 mixture; equal-atoms mode, so each isotope absorbs
in proportion to its sigma_a). Scattering and the other absorbers stay fixed. Fewer fuel atoms means a smaller
share of absorptions in the fuel, so k_inf = eta * share falls; at share = 1 / eta it reaches 1 and the critical
radius grows without limit. Below that amount no size of disk is critical.
Prediction: the exact 2D transport formula (chain_mc.transport_k) with its extrapolation distance fitted to the
radius sweep, scaled to each mixture's mean free path. Monte Carlo then measures the critical radius around it.

Run: python fuel_threshold.py   (about 1 min; needs results/k_vs_radius.csv)   -> results/fuel_threshold.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter
from scipy.optimize import brentq

from chain_mc import FUEL_ABSORPTION, ISOTOPES, OTHER_ABSORPTION, Material, dominance_ratio, fuel, k_eff, transport_k
from settling import transport_d
from sweep_radius import critical_radius

ABOVE = [1.1, 1.2, 1.35, 1.6, 2, 3]  # Monte Carlo amounts, as multiples of each isotope's threshold
BRACKET = [0.96, 1.0, 1.04]          # radii around the predicted critical radius
COLOURS = {"U-233": "#257de0", "U-235": "#f47230", "Pu-239": "#00b894"}
OUT = Path(__file__).parent / "results"


def threshold(name):
    """Fuel amount where k_inf = 1: fuel absorption = other absorption / (eta - 1)."""
    nu, sf, sc = ISOTOPES[name]
    _, sf5, sc5 = ISOTOPES["U-235"]
    return OTHER_ABSORPTION / (nu * sf / (sf + sc) - 1) / (FUEL_ABSORPTION * (sf + sc) / (sf5 + sc5))


def predicted_rc(mat, d_t):
    """Radius where transport_k = 1, with the extrapolation distance in this mixture's mean free paths."""
    return brentq(lambda R: transport_k(R, mat, d_t / mat.sigma_t) - 1, 1e-3, 1e5)


def main():
    d_t, d_err = transport_d(Material())
    fig, ax = plt.subplots(figsize=(8, 5))
    print(f"{'fuel':7} {'threshold':>9} {'amount':>7} {'k_inf':>6} {'R_c predicted':>14} {'R_c Monte Carlo':>18} "
          f"{'difference (sigma)':>19}")
    # sigma includes the fitted d's error: the predicted R_c is (root of R + d / sigma_t) - d / sigma_t
    for i, name in enumerate(ISOTOPES):
        a0 = threshold(name)
        assert np.isclose(fuel(name, True, a0).k_inf, 1.0)
        curve = a0 * np.geomspace(1.02, 6, 200)
        ax.plot(curve, [predicted_rc(fuel(name, True, a), d_t) for a in curve], color=COLOURS[name], lw=1.5,
                label=f"{name}: no chain reaction below {a0:.2f}")
        ax.axvline(a0, color=COLOURS[name], lw=1, ls=":")
        for j, m in enumerate(ABOVE):
            mat = fuel(name, True, m * a0)
            rc_pred = predicted_rc(mat, d_t)
            radii = rc_pred * np.array(BRACKET)
            # start-up error must shrink 1000x: the dominance ratio approaches 1 as the disk grows
            rho = dominance_ratio(radii[-1], mat, d_t / mat.sigma_t, k=transport_k)
            skip = max(20, int(np.ceil(np.log(1e-3) / np.log(rho))))
            ks = [k_eff(r, mat, generations=skip + 100, skip=skip, seed=5_000_000 + 100_000 * i + 1000 * j + b)[:2]
                  for b, r in enumerate(radii)]
            k, err = map(np.array, zip(*ks))
            rc, rc_err = critical_radius(radii, k, err)
            print(f"{name:7} {a0:9.3f} {m * a0:7.2f} {mat.k_inf:6.3f} {rc_pred:14.2f} {rc:10.2f} +/- {rc_err:.3f}"
                  f"{(rc - rc_pred) / np.hypot(rc_err, d_err / mat.sigma_t):19.1f}")
            ax.errorbar(m * a0, rc, yerr=rc_err, fmt="o", ms=5, color=COLOURS[name], capsize=2,
                        label="Monte Carlo" if i == 2 and j == 0 else None)
    ax.axvline(1.0, color="#666666", lw=1, ls="--")
    ax.text(1.02, 0.97, "reference\nmixture", transform=ax.get_xaxis_transform(), va="top", fontsize=9,
            color="#666666")
    ax.set_xscale("log")
    ax.set_yscale("log")
    for axis, ticks in ((ax.xaxis, [0.4, 0.5, 0.6, 0.8, 1, 1.5, 2, 3, 4]), (ax.yaxis, [1, 2, 5, 10, 20])):
        axis.set_ticks(ticks, [f"{t:g}" for t in ticks])
        axis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Fuel atoms (1 = the reference U-235 mixture)")
    ax.set_ylabel("Critical radius (mean free paths of the U-235 mixture)")
    ax.set_title("Diluting the fuel: the critical size grows without limit at a threshold\n"
                 "(lines: transport formula; dotted: threshold where k∞ = 1)")
    ax.grid(alpha=0.25, which="both")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "fuel_threshold.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
