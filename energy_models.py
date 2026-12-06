"""Energy-dependent neutrons: how slowing down changes the reactor, checked against exact results.

1. Collision kinematics against the exact 2D results (energy loss per collision, forward scattering).
2. Slowing down in an infinite medium: probability of reaching thermal against the narrow-resonance formula,
   the slowing-down distance (Fermi age), the time neutrons spend fast and slow, and the neutron spectrum.
3. Two-group constants collapsed from the continuous model; k with no leakage against the exact two-group formula.
4. k against disk radius for the one-speed, two-group and continuous models, critical radii, and the two-group
   transport formula with a fitted extrapolation distance.

Run: python energy_models.py   (about 2 min; needs results/k_vs_radius.csv)
    -> results/energy_models.png and results/energy_models.csv
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq, curve_fit

from chain_mc import k_eff
from energy import (E_CUT, FLUX_EDGES, V_THERMAL, SlowingDown, collapse, infinite_medium, resonance_escape_nr,
                    scatter, xi_2d)
from sweep_radius import critical_radius

RADII = [10, 20, 30, 40, 44, 48, 52, 56, 60, 70, 80, 100]  # cm
N_INF = 400_000
OUT = Path(__file__).parent / "results"


def kinematics_check(rng):
    print("1. Collision kinematics (1,000,000 collisions each)")
    print(f"{'A':>4} {'mean ln(E/E`) MC':>18} {'exact 2 ln((A+1)/A)':>20} {'3D value':>9}")
    for A in (1, 2, 12):
        E, d = np.ones(1_000_000), np.tile([1.0, 0.0], (1_000_000, 1))
        E2, d2 = scatter(E, d, A, rng)
        loss = -np.log(E2)
        a = ((A - 1) / (A + 1)) ** 2
        xi3 = 1 + a * np.log(a) / (1 - a) if A > 1 else 1.0
        print(f"{A:4d} {loss.mean():11.4f} +/- {loss.std() / 1000:.4f} {xi_2d(A):20.4f} {xi3:9.4f}")
        if A == 1:
            cos_mean = d2[:, 0].mean()
    print(f"Hydrogen, mean cosine of the deflection: {cos_mean:.4f} (exact 2/pi = {2 / np.pi:.4f})\n")


def main():
    rng = np.random.default_rng(1)
    kinematics_check(rng)
    model = SlowingDown()

    tally, n_births = infinite_medium(model, N_INF, seed=11, flux=True)
    p_mc = tally["thermalised"] / N_INF
    p_err = np.sqrt(p_mc * (1 - p_mc) / N_INF)
    tau = tally["r2"] / tally["thermalised"] / 4
    life = tally["absorbed_time"] / tally["absorbed"]
    print(f"2. Slowing down in an infinite medium ({N_INF:,} neutrons born at about 2 MeV)")
    print(f"Reach thermal: {p_mc:.4f} +/- {p_err:.4f}; narrow-resonance formula {resonance_escape_nr(model):.4f}")
    print(f"Absorbed while fast: capture {tally['fast_capture'] / N_INF:.4f}, fission {tally['fast_fission'] / N_INF:.4f}")
    print(f"Fermi age tau = <r^2> / 4 = {tau:.1f} cm^2 (rms slowing-down distance {np.sqrt(4 * tau):.1f} cm); "
          f"thermal diffusion length^2 = {1 / (2 * model.thermal.sigma_t) / model.thermal.sigma_a:.2f} cm^2")
    fast_time = tally["fast_time"] / N_INF
    print(f"Time: {fast_time * 1e6:.2f} us fast (per neutron), mean life to absorption {life * 1e6:.2f} us; "
          f"one-speed thermal life 1/(v sigma_a) = {1 / (V_THERMAL * model.thermal.sigma_a) * 1e6:.2f} us\n")

    two, tau2 = collapse(model, N_INF, seed=12)
    print("3. Two-group constants (per cm) collapsed from the continuous model")
    print(f"sigma_t1 {two.sigma_t1:.4f} (fast mean free path {1 / two.sigma_t1:.1f} cm), sigma_1->2 {two.sigma_12:.4f}, "
          f"sigma_c1 {two.sigma_c1:.4f}, sigma_f1 {two.sigma_f1:.4f}, fast speed {two.v1 / 100:.3g} m/s")
    k_inf_cont = k_eff(np.inf, model, generations=120, skip=20, seed=13)[:2]
    k_inf_two = k_eff(np.inf, two, generations=120, skip=20, seed=14)[:2]
    print(f"k with no leakage: continuous MC {k_inf_cont[0]:.4f} +/- {k_inf_cont[1]:.4f}, two-group MC "
          f"{k_inf_two[0]:.4f} +/- {k_inf_two[1]:.4f}, exact two-group formula {two.k_inf:.4f}, "
          f"single generation from step 2 {n_births / N_INF:.4f}; one-speed 1.25\n")

    print("4. k against radius")
    rows = []
    for i, R in enumerate(RADII):
        kc, ec, _ = k_eff(R, model, generations=120, skip=40, seed=20_000 + i)
        k2, e2, _ = k_eff(R, two, generations=120, skip=40, seed=30_000 + i)
        rows.append((R, kc, ec, k2, e2))
    R, kc, ec, k2, e2 = map(np.array, zip(*rows))
    fit = lambda r, d: two.transport_k(r, d)
    s = R >= 20  # one extrapolation distance cannot fit the smallest disk, as for one speed (fit_extrapolation.py)
    (d_fit,), cov = curve_fit(fit, R[s], k2[s], p0=[4.0], sigma=e2[s], absolute_sigma=True)
    print(f"{'R (cm)':>6} {'continuous':>17} {'two-group':>17} {'difference (sigma)':>19} {'formula':>8} {'diffusion':>10}")
    for r, a, ea, b, eb in rows:
        print(f"{r:6g} {a:9.4f} +/- {ea:.4f} {b:9.4f} +/- {eb:.4f} {(a - b) / np.hypot(ea, eb):19.1f} "
              f"{fit(r, d_fit):8.4f} {two.diffusion_k(r, d_fit):10.4f}")
    rc_c, rc_c_err = critical_radius(R, kc, ec)
    rc_2, rc_2_err = critical_radius(R, k2, e2)
    rc_f = brentq(lambda r: fit(r, d_fit) - 1, 1, 500)
    r1, k1, e1, _ = np.loadtxt(OUT / "k_vs_radius.csv", delimiter=",", skiprows=1).T
    rc_1, rc_1_err = critical_radius(r1, k1, e1)
    print(f"\nTwo-group formula extrapolation distance d = {d_fit:.2f} +/- {np.sqrt(cov[0, 0]):.2f} cm "
          f"({d_fit * two.sigma_t1:.2f} fast mean free paths)")
    print(f"Critical radius: one-speed {rc_1:.2f} +/- {rc_1_err:.2f} cm, two-group {rc_2:.2f} +/- {rc_2_err:.2f}, "
          f"continuous {rc_c:.2f} +/- {rc_c_err:.2f}, two-group formula {rc_f:.2f}")

    OUT.mkdir(exist_ok=True)
    with open(OUT / "energy_models.csv", "w") as f:
        f.write("radius_cm,k_continuous,k_continuous_stderr,k_two_group,k_two_group_stderr\n")
        f.writelines(f"{r:g},{a:.6f},{ea:.6f},{b:.6f},{eb:.6f}\n" for r, a, ea, b, eb in rows)

    fig, (ax, axk) = plt.subplots(1, 2, figsize=(12, 4.6))
    centres = np.exp((FLUX_EDGES[:-1] + FLUX_EDGES[1:]) / 2)
    per_lethargy = tally["flux"] / np.diff(FLUX_EDGES) / N_INF
    ax.step(centres, per_lethargy, where="mid", color="#257de0", lw=1.3)
    ax.axhline(1 / (xi_2d(model.A) * model.sigma_h), color="#f47230", lw=1, ls="--",
               label="steady slowing down, no absorption: 1 / (ξ Σs)")
    for er in model.resonances:
        ax.axvline(er, color="#999999", lw=0.8, ls=":")
    ax.text(model.resonances[0] * 0.8, 0.02, "capture\nresonances", ha="right", fontsize=9, color="#666666",
            transform=ax.get_xaxis_transform())
    ax.set_xscale("log")
    ax.set_xlim(E_CUT, 2e7)
    ax.set_xlabel("Neutron energy (eV)")
    ax.set_ylabel("Path length per unit ln E, per neutron born (cm)")
    ax.set_title("Neutron spectrum while slowing down\nhigh at MeV (long flights), flat below 10 keV, "
                 "dips at the resonances")
    axk.errorbar(r1, k1, yerr=e1, fmt="o", ms=4, color="#999999", capsize=2, label="one-speed (all neutrons slow)")
    axk.errorbar(R, k2, yerr=e2, fmt="s", ms=4, color="#f47230", capsize=2, label="two-group Monte Carlo")
    axk.errorbar(R, kc, yerr=ec, fmt="o", ms=4, color="#257de0", capsize=2, label="continuous slowing down")
    rr = np.linspace(2, 100, 200)
    axk.plot(rr, fit(rr, d_fit), color="#f47230", lw=1, label=f"two-group transport formula (d = {d_fit:.1f} cm)")
    axk.axhline(1, color="#666666", lw=1, ls="--")
    axk.set_xlabel("Disk radius (cm; fuel mean free path = 1 cm)")
    axk.set_ylabel("Multiplication factor k")
    axk.set_title(f"Slowing down makes the critical disk {rc_c / rc_1:.0f}× wider\n"
                  f"critical radius: one-speed {rc_1:.1f} cm, continuous {rc_c:.1f} cm")
    for a in (ax, axk):
        a.grid(alpha=0.25)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
        a.legend(frameon=False, fontsize=9, loc="upper left" if a is ax else "lower right")
    fig.tight_layout()
    fig.savefig(OUT / "energy_models.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
