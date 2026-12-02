"""How the statistical error in k shrinks with the number of neutrons per generation N.

For each N, run REPEATS independent simulations (different seeds) at the same radius.
The spread of their k values is the true error of one run; Monte Carlo predicts it falls as 1/sqrt(N).
Run: python error_vs_n.py   -> results/error_vs_n.png and results/error_vs_n.csv
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from chain_mc import Material, k_eff

R, REPEATS = 5.0, 20
NS = [500, 1_000, 2_000, 5_000, 10_000, 20_000, 50_000]
OUT = Path(__file__).parent / "results"


def main():
    mat = Material()
    rows = []
    for n in NS:
        runs = [k_eff(R, mat, n=n, generations=60, skip=20, seed=1000 * n + i)[:2] for i in range(REPEATS)]
        k, reported = np.array(runs).T
        spread = k.std(ddof=1)  # true error of a single run
        rows.append((n, k.mean(), spread / np.sqrt(REPEATS), spread, spread / np.sqrt(2 * (REPEATS - 1)), reported.mean()))
        print(f"N = {n:6d}   mean k = {rows[-1][1]:.4f} +/- {rows[-1][2]:.4f}   "
              f"run-to-run spread = {spread:.4f}   error each run reports = {reported.mean():.4f}")
    n, k_mean, k_mean_err, spread, spread_err, reported = map(np.array, zip(*rows))

    (slope, _), cov = np.polyfit(np.log(n), np.log(spread), 1, cov=True)
    slope_err = np.sqrt(cov[0, 0])
    print(f"\nlog-log slope of spread vs N: {slope:.3f} +/- {slope_err:.3f}  (1/sqrt(N) predicts -0.5)")
    print(f"spread / reported error, averaged over N: {np.mean(spread / reported):.2f}")

    OUT.mkdir(exist_ok=True)
    np.savetxt(OUT / "error_vs_n.csv", np.column_stack((n, k_mean, k_mean_err, spread, spread_err, reported)),
               delimiter=",", comments="", fmt="%.6f",
               header="n,k_mean,k_mean_stderr,run_spread,run_spread_stderr,reported_error_mean")

    fig, (ax, axk) = plt.subplots(1, 2, figsize=(10, 4.2))
    nn = np.geomspace(n.min(), n.max(), 100)
    ax.plot(nn, spread[-1] * np.sqrt(n[-1] / nn), color="#999999", lw=1, ls="--", label="∝ 1/√N")
    ax.errorbar(n, spread, yerr=spread_err, fmt="o", ms=6, color="#257de0", capsize=3,
                label=f"Spread between {REPEATS} runs (true error)")
    ax.plot(n, reported, "s", ms=6, color="#f47230", label="Error each run reports")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Neutrons per generation N")
    ax.set_ylabel("Statistical error in k")
    ax.set_title(f"Error vs N: fitted slope {slope:.2f} ± {slope_err:.2f} (theory −0.5)")
    ax.legend(frameon=False, loc="lower left")

    axk.errorbar(n, k_mean, yerr=k_mean_err, fmt="o", ms=6, color="#257de0", capsize=3)
    axk.axhline(k_mean[-1], color="#666666", lw=1, ls="--")
    axk.set_xscale("log")
    axk.set_xlabel("Neutrons per generation N")
    axk.set_ylabel(f"Mean k over {REPEATS} runs")
    axk.set_title(f"Does N bias k? (R = {R:g})")
    for a in (ax, axk):
        a.grid(alpha=0.25, which="both")
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "error_vs_n.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
