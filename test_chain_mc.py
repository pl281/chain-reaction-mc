"""Checks against cases with exact answers. Run: python -m pytest -q"""
import numpy as np
import pytest
from scipy import stats

from chain_mc import (FISSION, FUEL_ABSORPTION, ISOTOPES, OTHER_ABSORPTION, Material, batch_means_error,
                      REFLECTOR, diffusion_critical_radius, diffusion_k, dominance_ratio, fuel, k_eff,
                      reflected_diffusion_k, transport, transport_k)
from fuel_threshold import threshold
from growth import SPEED, alpha_mc
from sweep_radius import critical_radius

MAT = Material()


def test_k_inf_matches_exact():
    # No leakage, so k must equal nu * sigma_f / sigma_a = 1.25
    k, err, _ = k_eff(np.inf, MAT, n=10_000, seed=1)
    assert abs(k - MAT.k_inf) < 4 * err, (k, err)


def test_fission_fraction_matches_cross_sections():
    # Scattering only delays a neutron; it ends in fission with probability sigma_f / sigma_a
    n = 50_000
    fate, _, _ = transport(np.zeros((n, 2)), np.inf, MAT, np.random.default_rng(2))
    p = MAT.sigma_f / MAT.sigma_a
    assert abs((fate == FISSION).mean() - p) < 4 * np.sqrt(p * (1 - p) / n)


def test_no_fission_survival_is_exponential_decay():
    # Fission off: distance travelled before absorption ~ Exponential(sigma_a), the decay law
    mat = Material(sigma_c=0.4, sigma_f=0.0)
    _, path, births = transport(np.zeros((20_000, 2)), np.inf, mat, np.random.default_rng(3))
    assert len(births) == 0
    assert stats.kstest(path, "expon", args=(0, 1 / mat.sigma_a)).pvalue > 0.01


def test_finite_disk_is_below_k_inf():
    k, err, _ = k_eff(3.0, MAT, n=5_000, seed=4)
    assert k + 4 * err < MAT.k_inf


def test_batch_means_error_handles_correlated_generations():
    # Correlated series like consecutive k values: x_t = rho * x_(t-1) + noise.
    # std/sqrt(n) would come out about (1 - rho)/(1 + rho) = 0.54 of the true variance; batch means must not.
    rng = np.random.default_rng(5)
    rho, length, series = 0.3, 100, 4000
    x = np.zeros((series, length))
    x[:, 0] = rng.normal(size=series) / np.sqrt(1 - rho**2)
    for t in range(1, length):
        x[:, t] = rho * x[:, t - 1] + rng.normal(size=series)
    true_var = x.mean(axis=1).var()
    estimated_var = np.mean([batch_means_error(s, 10) ** 2 for s in x])
    assert 0.8 < estimated_var / true_var < 1.2, estimated_var / true_var


def test_batch_means_error_is_unbiased_on_average():
    # Independent normal data, so the true error of the mean of 100 values is exactly 1/10.
    # A plain sample std of 10 block averages averages c4(10) = 0.973 of that; the reported error must not.
    x = np.random.default_rng(6).normal(size=(4000, 100))
    mean_error = np.mean([batch_means_error(s, 10) for s in x])
    assert abs(mean_error / 0.1 - 1) < 0.01, mean_error / 0.1


def test_fuel_k_inf_is_eta_times_fuel_share():
    # k_inf = eta * (fuel absorption / total absorption), and the simulation must reproduce it for each fuel.
    # Equal atoms: the fuel absorbs in proportion to its sigma_a, so Pu-239 (largest sigma_a) wins most neutrons.
    sa = {name: sf + sc for name, (_, sf, sc) in ISOTOPES.items()}
    for j, equal_atoms in enumerate((False, True)):
        for i, (name, (nu, sf, sc)) in enumerate(ISOTOPES.items()):
            mat = fuel(name, equal_atoms)
            fuel_absorption = FUEL_ABSORPTION * (sa[name] / sa["U-235"] if equal_atoms else 1)
            assert np.isclose(mat.sigma_a, fuel_absorption + OTHER_ABSORPTION)
            assert np.isclose(mat.k_inf, nu * sf / (sf + sc) * fuel_absorption / mat.sigma_a)
            k, err, _ = k_eff(np.inf, mat, n=5_000, seed=10 + 3 * j + i)
            assert abs(k - mat.k_inf) < 4 * err, (name, equal_atoms, k, err, mat.k_inf)


def test_diffusion_critical_radius_gives_k_one():
    assert np.isclose(diffusion_k(diffusion_critical_radius(MAT), MAT), 1.0)


def test_transport_formula_reduces_to_diffusion_and_orders_modes():
    # Gently curved shapes (large disk): the exact 2D transport formula and diffusion agree
    assert np.isclose(transport_k(200.0, MAT), diffusion_k(200.0, MAT), rtol=1e-4)
    # Higher modes are more curved, so they multiply less; the gap closes as the disk grows
    ratios = [dominance_ratio(r, MAT, k=transport_k) for r in (3.0, 8.0, 20.0)]
    assert 0 < ratios[0] < ratios[1] < ratios[2] < 1


def test_fuel_threshold_gives_k_inf_one():
    for name in ISOTOPES:
        assert np.isclose(fuel(name, True, threshold(name)).k_inf, 1.0)


def test_growth_rate_with_no_leakage_is_exact():
    # Time-dependent simulation: n(t) ~ exp(alpha t) with alpha = v (nu sigma_f - sigma_a) = 0.2 per second
    a, err, _ = alpha_mc(np.inf, MAT, seed=7)
    assert abs(a - SPEED * (MAT.nu * MAT.sigma_f - MAT.sigma_a)) < 4 * err, (a, err)


def test_critical_radius_finds_the_crossing_and_refuses_no_bracket():
    r = np.array([4.0, 4.4, 4.5, 4.6, 5.0])
    k = 1 + 0.07 * (r - 4.48)  # straight line crossing 1 at 4.48
    rc, err = critical_radius(r, k, np.full(5, 0.001))
    assert np.isclose(rc, 4.48) and 0 < err < 0.05
    with pytest.raises(ValueError):
        critical_radius(r, k - 0.2, np.full(5, 0.001))  # all below 1


def test_black_reflector_is_exactly_a_bare_disk():
    # A ring that absorbs every neutron that collides in it loses them just as leaking does; with equal sigma_t
    # and the same random numbers the generations must be identical, not just statistically equal.
    black = Material(sigma_s=0.0, sigma_c=1.0, sigma_f=0.0, nu=0.0)
    _, _, bare = k_eff(3.0, MAT, n=2_000, generations=30, skip=10, seed=8)
    _, _, ringed = k_eff(5.0, MAT, n=2_000, generations=30, skip=10, seed=8, core_radius=3.0, reflector=black)
    assert np.array_equal(bare, ringed)


def test_reflector_raises_k_and_matches_diffusion_trend():
    # A scattering ring returns some leaking neutrons, so k rises with its thickness, in simulation and theory
    k_bare, e_bare, _ = k_eff(3.0, MAT, n=5_000, seed=9)
    k_refl, e_refl, _ = k_eff(5.0, MAT, n=5_000, seed=10, core_radius=3.0, reflector=REFLECTOR)
    assert k_refl - k_bare > 4 * np.hypot(e_bare, e_refl)
    ks = [reflected_diffusion_k(3.0, 3.0 + t, MAT, REFLECTOR, 0.87) for t in (0, 1, 2, 4, 1e6)]
    assert np.isclose(ks[0], diffusion_k(3.0, MAT, 0.87)) and np.all(np.diff(ks) > 0)
    assert np.isclose(ks[-1], reflected_diffusion_k(3.0, np.inf, MAT, REFLECTOR, 0.87))


def test_delta_tracking_virtual_collisions_change_nothing():
    # A ring with three times the fuel's sigma_t but zero width: every fuel flight is drawn at sigma_max = 3 and
    # two thirds of the collisions are virtual. k must match the bare disk statistically.
    dense = Material(sigma_s=2.9, sigma_c=0.1, sigma_f=0.0, nu=0.0)
    k_bare, e_bare, _ = k_eff(4.0, MAT, n=5_000, seed=11)
    k_delta, e_delta, _ = k_eff(4.0, MAT, n=5_000, seed=12, core_radius=4.0, reflector=dense)
    assert abs(k_bare - k_delta) < 4 * np.hypot(e_bare, e_delta), (k_bare, k_delta)


def test_reflector_with_its_own_sigma_t_matches_diffusion():
    # Water ring (sigma_t 3.1 per cm): at the critical fuel radius diffusion predicts, Monte Carlo k is close to 1
    from scipy.optimize import brentq
    from chain_mc import REFLECTORS
    water = REFLECTORS["Water"]
    a = brentq(lambda a: reflected_diffusion_k(a, a + 5, MAT, water, 0.87) - 1, 0.5, 5)
    k, err, _ = k_eff(a + 5, MAT, n=5_000, seed=13, core_radius=a, reflector=water)
    assert abs(k - 1) < 0.03, k


def test_2d_collision_kinematics_are_exact():
    # Mean loss of ln E per collision is 2 ln((A+1)/A) in 2D; hydrogen deflects with mean cosine 2/pi
    from energy import scatter, xi_2d
    rng = np.random.default_rng(14)
    for A in (1, 12):
        E, d = scatter(np.ones(200_000), np.tile([1.0, 0.0], (200_000, 1)), A, rng)
        loss = -np.log(E)
        assert abs(loss.mean() - xi_2d(A)) < 4 * loss.std() / np.sqrt(len(loss))
        if A == 1:
            assert abs(d[:, 0].mean() - 2 / np.pi) < 4 * d[:, 0].std() / np.sqrt(len(d))


def test_two_group_k_inf_and_formulas():
    # No leakage: the two-group Monte Carlo must give the exact k_inf; diffusion is the large-disk limit of transport
    from energy import TwoGroup
    two = TwoGroup(sigma_s1=0.1, sigma_12=0.05, sigma_c1=0.007, sigma_f1=0.002, v1=2e7)
    k, err, _ = k_eff(np.inf, two, n=10_000, generations=80, skip=10, seed=15)
    assert abs(k - two.k_inf) < 4 * err, (k, two.k_inf)
    assert np.isclose(two.transport_k(1e4), two.diffusion_k(1e4), rtol=1e-6)
    assert two.transport_k(20) < two.transport_k(40) < two.k_inf


def test_slowing_down_matches_narrow_resonance_and_collapse():
    # Probability of reaching thermal is close to the narrow-resonance formula; the collapsed two-group model
    # keeps the continuous model's k_inf
    from energy import SlowingDown, collapse, infinite_medium, resonance_escape_nr
    model = SlowingDown()
    tally, births = infinite_medium(model, 100_000, seed=16)
    assert abs(tally["thermalised"] / 100_000 - resonance_escape_nr(model)) < 0.015
    two, tau = collapse(model, 100_000, seed=17)
    assert abs(two.k_inf - births / 100_000) < 0.01 and tau > 0


def test_sphere_transport_reproduces_published_benchmark():
    # Exact transport for a bare sphere (sphere_transport.py) against LA-13511 problem Ua-1-0-SP, which the 3D page uses
    from sphere_transport import BENCHMARK, BENCHMARK_FLUX, BENCHMARK_RC, critical_radius, sphere_k
    assert abs(critical_radius(BENCHMARK, 200) - BENCHMARK_RC) < 1e-4
    _, phi = sphere_k(BENCHMARK_RC, BENCHMARK, 200, flux=True)
    assert np.allclose(phi(np.array([0.25, 0.5, 0.75, 1]) * BENCHMARK_RC), BENCHMARK_FLUX, atol=2e-4)
