"""A reflector ring: how much fuel a scattering ring around the disk saves.

The fuel disk (default material) sits inside a ring of water-like material (chain_mc.REFLECTOR: same sigma_t,
98% of collisions scatter, 2% absorb, no fission). Some neutrons that would have leaked scatter back into the fuel,
so a smaller fuel disk is critical. For each ring thickness T this finds the critical fuel radius by Monte Carlo
(quadratic fit around k = 1, as sweep_radius.critical_radius) and by two-region diffusion theory
(chain_mc.reflected_diffusion_k, outer extrapolation distance d = 0.87 from fit_extrapolation.py).
Reflector savings = bare critical radius - reflected critical radius, using the main sweep's bare value (more radii,
so more precise); the T = 0 point here is an independent check of it.

Run: python reflector.py   (about 25 s; needs results/k_vs_radius.csv)
    -> results/reflector.png and results/reflector.csv
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from chain_mc import REFLECTOR, Material, k_eff, reflected_diffusion_k
from sweep_radius import critical_radius

THICKNESS = [0, 0.5, 1, 2, 3, 4, 6, 8]  # mean free paths
AROUND = [0.9, 0.95, 1.0, 1.05, 1.1]   # fuel radii, as multiples of the diffusion prediction
D_FIT = 0.87
OUT = Path(__file__).parent / "results"


def diffusion_rc(T, mat):
    return brentq(lambda a: reflected_diffusion_k(a, a + T, mat, REFLECTOR, D_FIT) - 1, 0.5, 20)


def main():
    mat = Material()
    r, k_sweep, err_sweep, _ = np.loadtxt(OUT / "k_vs_radius.csv", delimiter=",", skiprows=1).T
    bare, bare_err = critical_radius(r, k_sweep, err_sweep)
    print(f"Bare critical radius from the main sweep: {bare:.3f} +/- {bare_err:.3f}\n")
    rows = []
    print(f"{'T':>4} {'R_c Monte Carlo':>18} {'R_c diffusion':>14} {'savings MC':>11} {'fuel vs bare':>13}")
    for i, T in enumerate(THICKNESS):
        pred = diffusion_rc(T, mat)
        radii = pred * np.array(AROUND)
        # extra generations: a reflector adds slowly settling shapes (neutrons wander in the ring before returning)
        ks = [k_eff(a + T, mat, generations=140, skip=40, seed=6_000_000 + 10_000 * i + j, core_radius=a,
                    reflector=REFLECTOR)[:2] for j, a in enumerate(radii)]
        k, err = map(np.array, zip(*ks))
        rc, rc_err = critical_radius(radii, k, err)
        rows.append((T, rc, rc_err, pred))
        print(f"{T:4g} {rc:11.3f} +/- {rc_err:.3f} {pred:14.3f} {bare - rc:11.3f} {(rc / bare) ** 2:13.2f}")

    T, rc, rc_err, pred = map(np.array, zip(*rows))
    tt = np.linspace(0, max(THICKNESS), 100)
    fig, (ax, axf) = plt.subplots(1, 2, figsize=(12, 4.6))
    ax.plot(tt, [diffusion_rc(t, mat) for t in tt], color="#f47230", lw=1.5, label=f"two-region diffusion (d = {D_FIT})")
    ax.errorbar(T, rc, yerr=rc_err, fmt="o", ms=5, color="#257de0", capsize=2, label="Monte Carlo")
    ax.axhline(diffusion_rc(np.inf, mat), color="#999999", lw=1, ls=":")
    ax.text(max(THICKNESS), diffusion_rc(np.inf, mat) - 0.04, "infinitely thick reflector (diffusion)", ha="right",
            va="top", fontsize=9, color="#666666")
    ax.set_xlabel("Reflector thickness (mean free paths)")
    ax.set_ylabel("Critical fuel radius (mean free paths)")
    ax.set_title("A scattering ring shrinks the critical fuel disk")
    axf.errorbar(T, (rc / bare) ** 2, yerr=2 * rc * rc_err / bare**2, fmt="o", ms=5, color="#257de0", capsize=2,
                 label="Monte Carlo (bare: main sweep)")
    axf.plot(tt, (np.array([diffusion_rc(t, mat) for t in tt]) / diffusion_rc(0, mat)) ** 2, color="#f47230", lw=1.5,
             label="two-region diffusion")
    axf.set_ylim(0, 1.05)
    axf.set_xlabel("Reflector thickness (mean free paths)")
    axf.set_ylabel("Fuel needed (fraction of the bare disk)")
    axf.set_title("Fuel needed for a critical disk")
    for a in (ax, axf):
        a.grid(alpha=0.25)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
        a.legend(frameon=False)
    fig.tight_layout()
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "reflector.png", dpi=150, bbox_inches="tight")
    with open(OUT / "reflector.csv", "w") as f:
        f.write("thickness_mfp,rc_mc,rc_mc_stderr,rc_diffusion\n")
        f.writelines(f"{t:g},{r:.5f},{e:.5f},{p:.5f}\n" for t, r, e, p in rows)


if __name__ == "__main__":
    main()
