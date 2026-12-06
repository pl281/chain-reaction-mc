"""Reflector materials: water, heavy water, beryllium and graphite rings against the project's generic ring.

Each real material keeps its thermal diffusion coefficient D and diffusion length L (chain_mc.moderator; lengths in
cm with the fuel's mean free path = 1 cm), so flights in the ring differ from the fuel's; transport handles that with
delta tracking. For each material and ring thickness this finds the critical fuel radius by Monte Carlo (quadratic
fit around k = 1, as sweep_radius.critical_radius) and by two-region diffusion theory with each region's own D.

Run: python reflector_materials.py   (a few minutes, in parallel)
    -> results/reflector_materials.png and results/reflector_materials.csv
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

from chain_mc import REFLECTORS, Material, k_eff, reflected_diffusion_k
from sweep_radius import critical_radius

THICKNESS = [1, 2, 5, 10, 20, 40]  # cm
AROUND = [0.9, 0.95, 1.0, 1.05, 1.1]
D_FIT = 0.87
COLOURS = {"Generic (project default)": "#999999", "Water": "#257de0", "Heavy water": "#00b894",
           "Beryllium": "#f2a600", "Graphite": "#444444"}
OUT = Path(__file__).parent / "results"


def diffusion_rc(T, refl, mat=Material()):
    return brentq(lambda a: reflected_diffusion_k(a, a + T, mat, refl, D_FIT) - 1, 0.05, 20)


def mc_rc(job):
    """Critical fuel radius by Monte Carlo for one (material, thickness), widening the radii until k = 1 is bracketed."""
    name, T, seed = job
    mat, refl = Material(), REFLECTORS[name]
    radii = list(diffusion_rc(T, refl) * np.array(AROUND))
    k_of = lambda a, j: k_eff(a + T, mat, generations=160, skip=60, seed=seed + j, core_radius=a, reflector=refl)[:2]
    ks = [k_of(a, j) for j, a in enumerate(radii)]
    while min(k for k, _ in ks) > 1 or max(k for k, _ in ks) < 1:  # diffusion was too far off: extend the side
        low = min(k for k, _ in ks) > 1
        radii.insert(0, radii[0] * 0.9) if low else radii.append(radii[-1] * 1.1)
        ks.insert(0, k_of(radii[0], len(ks))) if low else ks.append(k_of(radii[-1], len(ks)))
    k, err = map(np.array, zip(*ks))
    return critical_radius(np.array(radii), k, err)


def main():
    jobs = [(name, T, 8_000_000 + 100_000 * i + 1000 * j) for i, name in enumerate(REFLECTORS)
            for j, T in enumerate(THICKNESS)]
    with ProcessPoolExecutor() as pool:
        results = dict(zip([(n, T) for n, T, _ in jobs], pool.map(mc_rc, jobs)))
    bare = 4.484  # main sweep (sweep_radius.py)
    print(f"Critical fuel radius (cm); bare disk {bare}. Monte Carlo / diffusion, and fuel needed vs bare (MC)")
    print(f"{'T (cm)':>7} " + " ".join(f"{n.split(' (')[0]:>22}" for n in REFLECTORS))
    rows = []
    for T in THICKNESS:
        cells = []
        for name, refl in REFLECTORS.items():
            rc, err = results[(name, T)]
            dif = diffusion_rc(T, refl)
            rows.append((name, T, rc, err, dif))
            cells.append(f"{rc:6.3f}±{err:.3f} / {dif:5.3f} {(rc / bare) ** 2:4.2f}")
        print(f"{T:7g} " + " ".join(f"{c:>22}" for c in cells))

    OUT.mkdir(exist_ok=True)
    with open(OUT / "reflector_materials.csv", "w") as f:
        f.write("material,thickness_cm,rc_mc,rc_mc_stderr,rc_diffusion\n")
        f.writelines(f"{n},{t:g},{r:.5f},{e:.5f},{d:.5f}\n" for n, t, r, e, d in rows)

    fig, ax = plt.subplots(figsize=(8, 5))
    tt = np.geomspace(0.5, 60, 80)
    for name, refl in REFLECTORS.items():
        sel = [r for r in rows if r[0] == name]
        T, rc, err = (np.array([r[i] for r in sel]) for i in (1, 2, 3))
        ax.errorbar(T, rc, yerr=err, fmt="o", ms=5, capsize=2, color=COLOURS[name], label=name)
        ax.plot(tt, [diffusion_rc(t, refl) for t in tt], color=COLOURS[name], lw=1, ls="--")
    ax.axhline(bare, color="#999999", lw=1, ls=":")
    ax.text(0.55, bare - 0.05, "bare disk", va="top", fontsize=9, color="#666666")
    ax.set_xscale("log")
    ax.set_xlabel("Reflector thickness (cm; fuel mean free path = 1 cm)")
    ax.set_ylabel("Critical fuel radius (cm)")
    ax.set_title("Reflector materials (points: Monte Carlo; dashed: two-region diffusion)\n"
                 "water works within a few cm; graphite and heavy water need tens of cm")
    ax.grid(alpha=0.25)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "reflector_materials.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
