"""Checks against cases with exact answers. Run: python -m pytest -q"""
import numpy as np
from scipy import stats

from chain_mc import FISSION, Material, diffusion_critical_radius, diffusion_k, k_eff, transport

MAT = Material()


def test_k_inf_matches_exact():
    # No leakage, so k must equal nu * sigma_f / sigma_a = 1.25
    k, err, _ = k_eff(np.inf, MAT, n=20_000, generations=30, skip=5, seed=1)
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
    k, err, _ = k_eff(3.0, MAT, n=5_000, generations=30, skip=10, seed=4)
    assert k + 4 * err < MAT.k_inf


def test_diffusion_critical_radius_gives_k_one():
    assert np.isclose(diffusion_k(diffusion_critical_radius(MAT), MAT), 1.0)
