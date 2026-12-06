"""Growth in time: how fast the neutron population grows or dies, and how that follows from k.

k counts neutrons per generation; a reactor's power changes per second, n(t) ~ exp(alpha t). Here neutrons move
at SPEED mean free paths per second, as in the animation. The simulation follows them in time windows: each window
every neutron (children included) moves for WINDOW seconds, the survivors are counted and resampled back to N.
alpha = ln(survivors / N) / WINDOW. This is a true time-dependent simulation, unlike power iteration.

Predictions, all one-speed:
  exact with no leakage: alpha = v (nu sigma_f - sigma_a)
  transport formula:     alpha = v (sqrt((nu sigma_f + sigma_s)^2 - B^2) - sigma_t)   (chain_mc.transport_k with
                         sigma_t -> sigma_t + alpha / v, solved for k = 1)
  diffusion:             alpha = v (nu sigma_f - sigma_a - D B^2)
with B = 2.405 / (R + d) and each d fitted to the radius sweep.

Run: python growth.py   (about 1 min; needs results/k_vs_radius.csv)   -> results/growth.png
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from chain_mc import J0_ZERO, Material, batch_means_error, uniform_disk
from settling import D_FIT, transport_d

SPEED = 2.0  # mean free paths per second, the animation's BASE_SPEED
N, WINDOW, SKIP, WINDOWS = 10_000, 1.0, 30, 130  # WINDOW in seconds
OUT = Path(__file__).parent / "results"


def directions(n, rng):
    theta = rng.uniform(0.0, 2 * np.pi, n)
    return np.column_stack((np.cos(theta), np.sin(theta)))


def follow(pos, direc, radius, mat, rng):
    """Move every neutron for WINDOW seconds; return position and direction of those alive at the end."""
    left = np.full(len(pos), SPEED * WINDOW)  # distance each may still travel in this window
    out_pos, out_dir = [], []
    p_scatter, p_fission = mat.sigma_s / mat.sigma_t, mat.sigma_f / mat.sigma_t
    while len(pos):
        step = rng.exponential(1.0 / mat.sigma_t, len(pos))
        census = step >= left  # the window ends mid-flight; exponential flights have no memory, so cutting is exact
        step = np.minimum(step, left)
        new = pos + step[:, None] * direc
        inside = np.hypot(new[:, 0], new[:, 1]) <= radius  # the disk is convex, so a flight ending inside never left
        out_pos.append(new[census & inside])
        out_dir.append(direc[census & inside])
        u = rng.random(len(pos))
        collide = ~census & inside
        scatter = collide & (u < p_scatter)
        fission = collide & ~scatter & (u < p_scatter + p_fission)
        left = left - step
        count = int(mat.nu) + (rng.random(fission.sum()) < mat.nu - int(mat.nu))
        pos = np.concatenate((new[scatter], np.repeat(new[fission], count, axis=0)))
        left = np.concatenate((left[scatter], np.repeat(left[fission], count)))
        direc = directions(len(pos), rng)
    return np.concatenate(out_pos), np.concatenate(out_dir)


def alpha_mc(radius, mat=Material(), seed=0):
    """Growth rate per second, its batch-means error, and the per-window values."""
    rng = np.random.default_rng(seed)
    pos = uniform_disk(N, radius if np.isfinite(radius) else 0.0, rng)
    direc = directions(N, rng)
    alphas = np.empty(WINDOWS)
    for w in range(WINDOWS):
        pos, direc = follow(pos, direc, radius, mat, rng)
        alphas[w] = np.log(len(pos) / N) / WINDOW
        keep = rng.integers(len(pos), size=N)
        pos, direc = pos[keep], direc[keep]
    active = alphas[SKIP:]
    return active.mean(), batch_means_error(active, 10), alphas


def alpha_transport(radius, mat, d):
    B = J0_ZERO / (radius + d)
    return SPEED * (np.sqrt((mat.nu * mat.sigma_f + mat.sigma_s) ** 2 - B**2) - mat.sigma_t)


def alpha_diffusion(radius, mat, d):
    return SPEED * (mat.nu * mat.sigma_f - mat.sigma_a - (J0_ZERO / (radius + d)) ** 2 / (2 * mat.sigma_t))


def main():
    mat = Material()
    d_t, d_err = transport_d(mat)
    exact_inf = SPEED * (mat.nu * mat.sigma_f - mat.sigma_a)
    r, k, k_err, _ = np.loadtxt(OUT / "k_vs_radius.csv", delimiter=",", skiprows=1).T
    radii, k, k_err = np.append(r, np.inf), np.append(k, mat.k_inf), np.append(k_err, 0.0)
    print(f"{'R':>5} {'k (power iteration)':>20} {'alpha Monte Carlo (1/s)':>24} {'transport':>10} {'diffusion':>10} "
          f"{'MC - transport (sigma)':>23} {'doubling or halving time (s)':>29}")
    rows = []
    for i, R in enumerate(radii):
        a, a_err, _ = alpha_mc(R, mat, seed=9000 + i)
        at, ad = (alpha_transport(R, mat, d_t), alpha_diffusion(R, mat, D_FIT)) if np.isfinite(R) else (exact_inf,) * 2
        # sigma includes the fitted d's error, which moves the prediction most in small disks
        at_err = abs(alpha_transport(R, mat, d_t + d_err) - alpha_transport(R, mat, d_t - d_err)) / 2 if np.isfinite(R) else 0
        rows.append((R, k[i], k_err[i], a, a_err, at, ad))
        print(f"{R:5.1f} {k[i]:13.4f} +/- {k_err[i]:.4f} {a:15.4f} +/- {a_err:.4f} {at:10.4f} {ad:10.4f} "
              f"{(a - at) / np.hypot(a_err, at_err):23.1f} {np.log(2) / abs(a):29.1f}")
    print(f"\nNo leakage: Monte Carlo {rows[-1][3]:.4f} +/- {rows[-1][4]:.4f}, exact {exact_inf:.4f} per second")

    R, kk, kk_err, a, a_err, at, ad = map(np.array, zip(*rows))
    fig, (ax, axr) = plt.subplots(1, 2, figsize=(12, 4.6))
    ax.errorbar(kk, a, xerr=kk_err, yerr=a_err, fmt="o", ms=4, color="#257de0", capsize=2,
                label="Monte Carlo (time windows), one point per radius")
    kline = np.linspace(kk.min(), kk.max(), 2)
    lifetime = 1 / (SPEED * mat.sigma_a)  # mean time from birth to absorption with no leakage
    ax.plot(kline, (kline - 1) / lifetime, color="#666666", lw=1, ls="--",
            label=f"(k − 1) / Λ,  Λ = 1 / (vΣa) = {lifetime:.2f} s")
    ax.axhline(0, color="#999999", lw=1)
    ax.axvline(1, color="#999999", lw=1)
    ax.set_xlabel("Multiplication factor k (power iteration)")
    ax.set_ylabel("Growth rate α (per second)")
    ax.set_title("k sets the sign of growth; α = 0 exactly where k = 1\n"
                 "small disks die faster than k suggests: leaking neutrons are lost quickly")
    finite = np.isfinite(R)
    axr.axhline(0, color="#999999", lw=1)
    axr.errorbar(R[finite], a[finite] - at[finite], yerr=a_err[finite], fmt="o", ms=4, color="#257de0", capsize=2,
                 label=f"transport formula (d = {d_t:.2f})")
    axr.plot(R[finite], a[finite] - ad[finite], "s", ms=4, color="#f47230", label=f"diffusion (d = {D_FIT})")
    small = R == R.min()
    axr.set_ylim(-0.025, 0.025)
    axr.text(R[small][0] + 0.3, -0.023, f"R = {R[small][0]:g} off scale: transport {a[small][0] - at[small][0]:+.3f}, "
             f"diffusion {a[small][0] - ad[small][0]:+.3f}", fontsize=9, color="#666666")
    axr.set_xlabel("Disk radius (mean free paths)")
    axr.set_ylabel("Monte Carlo α minus prediction (per second)")
    axr.set_title("Predicting α from the disk size")
    for a_ in (ax, axr):
        a_.grid(alpha=0.25)
        for side in ("top", "right"):
            a_.spines[side].set_visible(False)
        a_.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / "growth.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
