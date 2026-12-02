"""Are the reported error bars honest? Checks them against many independent runs.

Variance inflation: inflation(L) = L * Var(mean of L consecutive generations) / Var(one generation).
Independent generations give 1 for every L; correlated ones make it rise until it levels off.
Batch means with blocks of 10 captures inflation(10), and the sample std of only 10 block averages
is biased low by the factor c4(10) = 0.973. Together these predict how far the reported error falls short.

Run: python error_check.py   (about 3.5 minutes)   -> results/error_check.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gammaln

from chain_mc import Material, batch_means_error, k_eff

R, BATCH = 5.0, 10
CASES = [(2_000, 400, 70_000, "#257de0"), (20_000, 300, 90_000, "#f47230")]  # N, runs, first seed, colour
WINDOWS = [1, 2, 5, 10, 20, 50, 100]
OUT = Path(__file__).parent / "results"


def c4(m):
    """E[sample std] / true std for m independent normal values."""
    return np.sqrt(2 / (m - 1)) * np.exp(gammaln(m / 2) - gammaln((m - 1) / 2))


def inflation(K):
    """Inflation for each window length, with its standard error. K: runs x kept generations."""
    M, G = K.shape
    X = K - K.mean(axis=0)  # centre each generation on the ensemble mean, so the start-up transient adds nothing
    var1 = np.mean(X**2) * M / (M - 1)
    out = []
    for L in WINDOWS:
        w = G // L
        v = np.mean(X[:, : w * L].reshape(M, w, L).mean(axis=2) ** 2) * M / (M - 1)
        out.append((L * v / var1, L * v / var1 * np.sqrt(2 / (M * w))))
    return np.array(out)


def main():
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for n, runs, seed0, colour in CASES:
        K = np.array([k_eff(R, Material(), n=n, seed=seed0 + i)[2] for i in range(runs)])[:, 20:]
        inf = inflation(K)
        plateau, at_batch = inf[WINDOWS.index(100), 0], inf[WINDOWS.index(BATCH), 0]
        spread = K.mean(axis=1).std(ddof=1)
        reported = np.mean([batch_means_error(r, BATCH) for r in K])
        m = K.shape[1] // BATCH
        print(f"N = {n}, {runs} runs")
        print("  inflation by window: " + "  ".join(f"L={L}: {v:.3f}" for L, (v, _) in zip(WINDOWS, inf)))
        print(f"  true run-to-run spread {spread:.5f} +/- {spread / np.sqrt(2 * (runs - 1)):.5f}, "
              f"reported (batch means) {reported:.5f}, ratio {spread / reported:.3f}")
        print(f"  predicted ratio sqrt(inflation(100)/inflation({BATCH})) / c4({m}) = "
              f"{np.sqrt(plateau / at_batch) / c4(m):.3f}")
        ax.errorbar(WINDOWS, inf[:, 0], yerr=inf[:, 1], fmt="o-", ms=6, lw=1.5, color=colour, capsize=3,
                    label=f"N = {n:,} ({runs} runs)")
    ax.axhline(1, color="#666666", lw=1, ls="--")
    ax.text(100, 1.005, "independent generations", color="#666666", fontsize=9, va="bottom", ha="right")
    ax.axvline(BATCH, color="#999999", lw=1, ls=":")
    ax.text(BATCH * 1.08, 0.97, f"block size used\nfor error bars ({BATCH})", color="#666666",
            fontsize=9, va="top", transform=ax.get_xaxis_transform())
    ax.set_xscale("log")
    ax.set_xlabel("Averaging window L (generations)")
    ax.set_ylabel("Variance inflation")
    ax.set_title(f"Correlation between generations is short-range (disk radius {R:g})")
    ax.grid(alpha=0.25, which="both")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "error_check.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
