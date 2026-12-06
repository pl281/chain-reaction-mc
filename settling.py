"""How fast power iteration settles, measured against the dominance ratio.

Every neutron starts at the centre. Each generation the neutron distribution is the settled shape plus
extra shapes (modes) that shrink by the factor k(mode 2) / k(mode 1) per generation: the dominance ratio.
The mean squared distance of the neutrons from the centre, <r^2>, tracks how far the distribution still is
from settled; it is far less noisy than k itself. Fitting its decay measures the ratio.
The prediction uses diffusion theory and the exact 2D transport formula (chain_mc.transport_k), each with
its own extrapolation distance fitted to the radius sweep.

Run: python settling.py   (about 30 s; needs results/k_vs_radius.csv)   -> results/settling.png
"""
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

from chain_mc import Material, dominance_ratio, transport, transport_k

RADII = [3, 5, 8, 12]
N, RUNS, GENERATIONS, TAIL = 10_000, 40, 70, 15  # the last TAIL generations give the settled values
D_FIT = 0.87  # diffusion extrapolation distance from fit_extrapolation.py
COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600"]
OUT = Path(__file__).parent / "results"


def run(radius, mat, seed):
    """Power iteration from a centre start, recording <r^2> of each generation's neutrons and its k."""
    rng = np.random.default_rng(seed)
    sites = np.zeros((N, 2))
    r2, ks = np.empty(GENERATIONS), np.empty(GENERATIONS)
    for g in range(GENERATIONS):
        r2[g] = np.mean(np.sum(sites**2, axis=1))
        _, _, births = transport(sites, radius, mat, rng)
        ks[g] = len(births) / N
        sites = births[rng.integers(len(births), size=N)]
    return r2, ks


def fit_ratio(dev, first):
    """Decay factor per generation of the mean distance from settled, fitted on a log scale from generation
    `first` on (dev: runs x generations)."""
    mean, se = dev.mean(axis=0), dev.std(axis=0, ddof=1) / np.sqrt(len(dev))
    g = np.arange(GENERATIONS)
    use = (g >= first) & (g < GENERATIONS - TAIL) & (mean > 5 * se)
    use &= np.cumprod(use | (g < first)).astype(bool)  # stop where the signal first drops into the noise
    slope, icpt = np.polyfit(g[use], np.log(mean[use]), 1, w=mean[use] / se[use])
    return np.exp(slope), icpt, use


def transport_d(mat):
    """Extrapolation distance that makes transport_k match the Monte Carlo sweep (R >= 5), like fit_extrapolation.py.

    Returns (d, its error). The error is scaled up by sqrt(chi2/dof) when the fit is worse than the error bars allow.
    Fitting other ranges gives 0.705 (R >= 8) to 0.764, a systematic spread larger than this error.
    """
    r, k, err, _ = np.loadtxt(OUT / "k_vs_radius.csv", delimiter=",", skiprows=1).T
    s = r >= 5
    model = lambda R, d: transport_k(R, mat, d)
    (d,), cov = curve_fit(model, r[s], k[s], p0=[0.7], sigma=err[s], absolute_sigma=True)
    chi2_dof = np.sum(((k[s] - model(r[s], d)) / err[s]) ** 2) / (s.sum() - 1)
    return d, np.sqrt(cov[0, 0] * max(1.0, chi2_dof))


def main():
    warnings.simplefilter("ignore", np.exceptions.RankWarning)  # jackknife fits on short windows
    mat = Material()
    d_t, d_err = transport_d(mat)
    print(f"Extrapolation distance: diffusion {D_FIT}, transport formula {d_t:.3f} +/- {d_err:.3f}\n")
    print(f"{'R':>4} {'ratio measured':>17} {'diffusion':>10} {'transport':>10} {'generations to shrink 100x':>28}")
    fig, (ax, axk) = plt.subplots(1, 2, figsize=(12, 4.6))
    for R, colour in zip(RADII, COLOURS):
        r2, ks = map(np.array, zip(*[run(R, mat, 7000 + 100 * R + i) for i in range(RUNS)]))
        settled = r2[:, -TAIL:].mean()
        dev = settled - r2  # how far each run is from the settled spread (positive: still too central)
        ratio_of = lambda runs: fit_ratio(runs[:, -TAIL:].mean() - runs, first)[0]
        mean, se = dev.mean(axis=0), dev.std(axis=0, ddof=1) / np.sqrt(RUNS)
        g = np.arange(GENERATIONS)
        # start the fit once the third shape (next fastest to die) is below 15% of its start, relative to the second
        rho3 = transport_k(R, mat, d_t, mode=3) / transport_k(R, mat, d_t, mode=2)
        first = max(2, int(np.ceil(np.log(0.15) / np.log(rho3))))
        ratio, icpt, use = fit_ratio(dev, first)
        # jackknife over runs: generations within a run are correlated, so a plain fit error would be too small.
        # Each sample recomputes the settled value too, so its noise counts (at R = 12 the error grows 0.0035 -> 0.005)
        jack = np.array([ratio_of(np.delete(r2, i, axis=0)) for i in range(RUNS)])
        ratio_err = np.sqrt((RUNS - 1) * np.mean((jack - jack.mean()) ** 2))
        diff, trans = dominance_ratio(R, mat, D_FIT), dominance_ratio(R, mat, d_t, k=transport_k)
        print(f"{R:4d} {ratio:10.3f} +/- {ratio_err:.3f} {diff:10.3f} {trans:10.3f} "
              f"{np.log(0.01) / np.log(ratio):28.1f}   (fit generations {g[use][0]}-{g[use][-1]})")

        shown = np.cumprod(mean > 2 * se).astype(bool)  # stop at the first point lost in the noise
        ax.errorbar(g[shown], mean[shown] / settled, yerr=se[shown] / settled, fmt="o", ms=3.5, color=colour,
                    capsize=2, label=f"R = {R}: measured {ratio:.3f} ± {ratio_err:.3f}, transport {trans:.3f}")
        g0 = g[use][0]  # anchor the prediction at the first fitted point
        gg = np.arange(g0, g[use][-1] + 1)
        ax.plot(gg, np.exp(icpt + np.log(ratio) * g0) * trans ** (gg - g0) / settled, color=colour, lw=1.2, ls="--")
        k_settled = ks[:, -TAIL:].mean()
        axk.plot(g[:25], ks.mean(axis=0)[:25] - k_settled, "o-", ms=3.5, lw=1.5, color=colour, label=f"R = {R}")

    ax.set_yscale("log")
    ax.set_xlabel("Generation")
    ax.set_ylabel("Distance from the settled shape (fraction of settled <r²>)")
    ax.set_title("Start-up error shrinks by the dominance ratio each generation\n"
                 "(dashed: slope predicted by the transport formula)")
    axk.axhline(0, color="#666666", lw=1, ls="--")
    axk.axvline(10, color="#999999", lw=1, ls=":")
    axk.text(10.4, 0.6, "animation discards\n10 generations", transform=axk.get_xaxis_transform(), va="top",
             fontsize=9, color="#666666")
    axk.set_xlabel("Generation")
    axk.set_ylabel("k minus its settled value")
    axk.set_title("The same start-up error in k: big disks settle slowly")
    for a in (ax, axk):
        a.grid(alpha=0.25)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
        a.legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "settling.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
