"""How k settles over the first generations, and how correlated consecutive generations are.

Run: python generations.py   -> results/k_per_generation.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from chain_mc import Material, k_eff

R, N, GENS, SKIP = 5.0, 10_000, 200, 20
OUT = Path(__file__).parent / "results"


def batch_means_error(x, batch):
    """Standard error from the means of consecutive batches, which absorbs short-range correlation."""
    m = len(x) // batch
    means = x[: m * batch].reshape(m, batch).mean(axis=1)
    return means.std(ddof=1) / np.sqrt(m)


def main():
    mat = Material()
    _, _, k_uniform = k_eff(R, mat, n=N, generations=GENS, skip=SKIP, seed=7)
    _, _, k_centre = k_eff(R, mat, n=N, generations=GENS, skip=SKIP, seed=8, centre=True)

    for name, ks in (("uniform start", k_uniform), ("centre start", k_centre)):
        print(f"{name:14s} k, generations 1-5: {np.round(ks[:5], 3)}")
    settled = k_uniform[SKIP:]
    print(f"\nAfter discarding {SKIP}: uniform start k = {settled.mean():.4f}, "
          f"centre start k = {k_centre[SKIP:].mean():.4f}")

    # Correlation between consecutive generations, and what it does to the error bar
    lag1 = np.corrcoef(settled[:-1], settled[1:])[0, 1]
    naive = settled.std(ddof=1) / np.sqrt(len(settled))
    print(f"Lag-1 correlation between generations: {lag1:.2f}")
    print(f"Standard error  naive: {naive:.4f}")
    for b in (5, 10, 20):
        print(f"                batch means, batches of {b:2d}: {batch_means_error(settled, b):.4f}")

    OUT.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    g = np.arange(1, GENS + 1)
    ax.plot(g, k_centre, color="#f47230", lw=1.5, label="All neutrons start at the centre")
    ax.plot(g, k_uniform, color="#257de0", lw=1.5, label="Neutrons start spread uniformly")
    ax.axvspan(0.5, SKIP + 0.5, color="#999999", alpha=0.15, lw=0)
    ax.text(SKIP / 2 + 2, 1.17, f"discarded\n(first {SKIP})", ha="left", va="center",
            color="#666666", fontsize=9)
    ax.axhline(settled.mean(), color="#666666", lw=1, ls="--")
    ax.set_xlabel("Generation")
    ax.set_ylabel("k for that generation")
    ax.set_title(f"How k settles, disk radius {R:g} mean free paths")
    ax.grid(alpha=0.25)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "k_per_generation.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
