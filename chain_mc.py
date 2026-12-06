"""Monte Carlo neutron chain reaction in a 2D disk of fuel ("flatland" transport).

With the default material sigma_t = 1, so every length is in mean free paths.
"""
from dataclasses import dataclass

import numpy as np
from scipy.special import gammaln, i0e, i1e, j0, j1, jn_zeros, k0e, k1e
from scipy.optimize import brentq

J0_ZERO = 2.404825557695773  # first zero of the Bessel function J0
LEAK, CAPTURE, FISSION = 1, 2, 3


@dataclass(frozen=True)
class Material:
    sigma_s: float = 0.6  # scattering, per unit length
    sigma_c: float = 0.2  # capture: absorbed without fission
    sigma_f: float = 0.2  # fission
    nu: float = 2.5       # mean neutrons released per fission

    @property
    def sigma_a(self):
        return self.sigma_c + self.sigma_f

    @property
    def sigma_t(self):
        return self.sigma_s + self.sigma_a

    @property
    def k_inf(self):
        """Exact multiplication factor with no leakage: nu * P(absorption is a fission)."""
        return self.nu * self.sigma_f / self.sigma_a


# Slow-neutron (0.0253 eV) data per fissile isotope: (nu, sigma_fission, sigma_capture), cross sections in barns.
# Cross sections from JENDL-4.0; nu is the standard thermal total nu-bar.
ISOTOPES = {"U-233": (2.50, 531.3, 45.26), "U-235": (2.44, 585.1, 98.71), "Pu-239": (2.88, 747.4, 271.5)}
FUEL_ABSORPTION, OTHER_ABSORPTION = 0.24, 0.16  # per unit length; with sigma_s = 0.6, sigma_t = 1
# Reflector: a ring of moderator-like material (water-like: 2% of collisions absorb, no fission) around the fuel.
# Same sigma_t as the default fuel, so free flights need no tracing across the fuel-reflector boundary.
REFLECTOR = Material(sigma_s=0.98, sigma_c=0.02, sigma_f=0.0, nu=0.0)


def fuel(isotope, equal_atoms=False, amount=1.0):
    """Fuel mixture with the same scattering and the same other absorbers for every isotope.

    Default: the fuel also absorbs at the same rate, so only nu and the share of fuel absorptions that
    cause fission change. That isolates eta = nu * sigma_f / (sigma_f + sigma_c).
    equal_atoms: the same number of fuel atoms as the U-235 mixture instead, so the fuel's absorption
    scales with the isotope's sigma_a. Lengths stay in mean free paths of the U-235 mixture.
    amount scales the number of fuel atoms (1 = the reference mixture), e.g. to dilute the fuel.
    Absorption in everything else counts as capture.
    """
    nu, sf, sc = ISOTOPES[isotope]
    p = sf / (sf + sc)
    absorption = FUEL_ABSORPTION * amount
    if equal_atoms:
        _, sf5, sc5 = ISOTOPES["U-235"]
        absorption *= (sf + sc) / (sf5 + sc5)
    return Material(sigma_s=0.6, sigma_c=absorption * (1 - p) + OTHER_ABSORPTION, sigma_f=absorption * p, nu=nu)


def uniform_disk(n, radius, rng):
    r = radius * np.sqrt(rng.random(n))  # sqrt makes the density uniform in area
    t = rng.uniform(0.0, 2 * np.pi, n)
    return np.column_stack((r * np.cos(t), r * np.sin(t)))


def transport(sites, radius, mat, rng, core_radius=None, reflector=None):
    """Follow each neutron from its birth site until it leaks, is captured or causes fission.

    With a reflector, the fuel fills r < core_radius and the reflector the ring out to radius. The reflector must
    have the same sigma_t as the fuel (so a flight is the same whichever region it crosses) and no fission;
    the region at the collision point decides what happens there.
    Returns (fate, path_length, births): births are the next generation's starting points.
    """
    if reflector is not None:
        assert np.isclose(reflector.sigma_t, mat.sigma_t) and reflector.sigma_f == 0, "reflector needs equal sigma_t"
    n = len(sites)
    pos = np.array(sites, dtype=float)
    path = np.zeros(n)
    fate = np.zeros(n, dtype=np.int8)
    alive = np.arange(n)
    p_scatter = mat.sigma_s / mat.sigma_t
    p_fission = mat.sigma_f / mat.sigma_t
    births = []
    while alive.size:
        m = alive.size
        theta = rng.uniform(0.0, 2 * np.pi, m)
        step = rng.exponential(1.0 / mat.sigma_t, m)  # free flight: -ln(U) / sigma_t
        new = pos[alive] + step[:, None] * np.column_stack((np.cos(theta), np.sin(theta)))
        # shortcut: a leaked neutron is credited its whole flight, not the distance to the edge;
        # path length is only analysed for radius = inf
        path[alive] += step
        # the disk is convex, so a flight that ends inside never left it
        leaked = np.hypot(new[:, 0], new[:, 1]) > radius
        u = rng.random(m)
        ps, pf = p_scatter, p_fission
        if reflector is not None:
            in_refl = np.hypot(new[:, 0], new[:, 1]) > core_radius
            ps = np.where(in_refl, reflector.sigma_s / reflector.sigma_t, p_scatter)
            pf = np.where(in_refl, 0.0, p_fission)
        scatter = ~leaked & (u < ps)
        fission = ~leaked & ~scatter & (u < ps + pf)
        capture = ~leaked & ~scatter & ~fission
        fate[alive[leaked]] = LEAK
        fate[alive[fission]] = FISSION
        fate[alive[capture]] = CAPTURE
        if fission.any():
            # int(nu) or int(nu)+1 neutrons, so the mean is exactly nu
            count = int(mat.nu) + (rng.random(fission.sum()) < mat.nu - int(mat.nu))
            births.append(np.repeat(new[fission], count, axis=0))
        pos[alive] = new
        alive = alive[scatter]
    births = np.concatenate(births) if births else np.empty((0, 2))
    return fate, path, births


def c4(m):
    """E[sample std] / true std for m independent normal values (0.973 for m = 10)."""
    return np.sqrt(2 / (m - 1)) * np.exp(gammaln(m / 2) - gammaln((m - 1) / 2))


def batch_means_error(x, batch):
    """Standard error of the mean of a correlated series.

    Averages consecutive blocks of `batch` values; block averages are nearly independent
    when `batch` is much longer than the correlation, so their spread gives an honest error.
    Dividing by c4 removes the small-sample bias of the standard deviation.
    """
    m = len(x) // batch
    means = np.asarray(x)[: m * batch].reshape(m, batch).mean(axis=1)
    return means.std(ddof=1) / (c4(m) * np.sqrt(m))


def k_eff(radius, mat=Material(), n=10_000, generations=120, skip=20, seed=0, centre=False, batch=10,
          core_radius=None, reflector=None):
    """Generation-by-generation (power iteration) estimate of k.

    Each generation is resampled back to n neutrons, so the population never explodes.
    The first `skip` generations are discarded while the neutron distribution settles.
    Neutrons start spread uniformly over the disk (the fuel, with a reflector), or all at the centre if `centre`.
    With a reflector, radius is the outer radius and core_radius the fuel's (see transport).
    The error uses batch means, because consecutive generations are correlated.
    Returns (k_mean, k_stderr, k_per_generation).
    """
    rng = np.random.default_rng(seed)
    start_radius = 0.0 if centre or not np.isfinite(radius) else radius if reflector is None else core_radius
    sites = uniform_disk(n, start_radius, rng)
    ks = np.empty(generations)
    for g in range(generations):
        _, _, births = transport(sites, radius, mat, rng, core_radius, reflector)
        ks[g] = len(births) / n
        if len(births) == 0:
            return 0.0, 0.0, ks[: g + 1]
        sites = births[rng.integers(len(births), size=n)]
    active = ks[skip:]
    return active.mean(), batch_means_error(active, batch), ks


def diffusion_k(radius, mat=Material(), d=0.0, mode=1):
    """One-group 2D diffusion theory (D = 1 / (2 sigma_t)).

    The flux is set to zero at radius + d, where d is the extrapolation distance (0 = at the edge).
    mode 1 is the fundamental shape J0(2.405 r / (R + d)); mode n uses the n-th zero of J0 and has n - 1
    rings where the flux changes sign. Only mode 1 is a physical flux; the others set how fast it settles.
    """
    D = 1.0 / (2.0 * mat.sigma_t)
    zero = J0_ZERO if mode == 1 else jn_zeros(0, mode)[-1]
    return mat.nu * mat.sigma_f / (mat.sigma_a + D * (zero / (radius + d)) ** 2)


def transport_k(radius, mat=Material(), d=0.0, mode=1):
    """Exact one-speed 2D transport for a flux shape with buckling B = j_n / (radius + d), as in an infinite medium.

    Averaging a free flight over directions in 2D gives the factor 1 / sqrt(1 + (B / sigma_t)^2), so
    k = nu sigma_f / (sigma_t sqrt(1 + (B / sigma_t)^2) - sigma_s). Diffusion is its small-B limit; the two
    differ most for sharply curved shapes. The disk enters only through B, so the edge is still approximate.
    """
    zero = J0_ZERO if mode == 1 else jn_zeros(0, mode)[-1]
    B = zero / (radius + d)
    return mat.nu * mat.sigma_f / (mat.sigma_t * np.sqrt(1 + (B / mat.sigma_t) ** 2) - mat.sigma_s)


def dominance_ratio(radius, mat=Material(), d=0.0, k=diffusion_k):
    """k of the slowest-dying extra shape over k of the fundamental, from diffusion_k or transport_k:
    the factor by which a start-up error shrinks each generation of power iteration."""
    return k(radius, mat, d, mode=2) / k(radius, mat, d)


def diffusion_critical_radius(mat=Material()):
    """Radius where diffusion theory gives k = 1: B^2 = (nu sigma_f - sigma_a) / D, R = 2.405 / B."""
    D = 1.0 / (2.0 * mat.sigma_t)
    return J0_ZERO / np.sqrt((mat.nu * mat.sigma_f - mat.sigma_a) / D)


def reflected_diffusion_k(core_radius, outer_radius, mat=Material(), reflector=REFLECTOR, d=0.0):
    """One-group 2D diffusion k of a fuel disk inside a reflector ring (equal sigma_t, so equal D).

    Fuel: flux J0(B r) with B^2 = (nu sigma_f / k - sigma_a) / D. Reflector: no source, so the flux is
    I0(kappa r) K0(kappa b) - K0(kappa r) I0(kappa b), kappa^2 = sigma_a(reflector) / D, which is zero at the
    extrapolated outer edge b = outer_radius + d. k is where the two flux shapes have the same slope-to-value ratio
    at the boundary (flux and current both continuous). Bessel functions are exponentially scaled to avoid overflow.
    """
    if outer_radius <= core_radius:
        return diffusion_k(core_radius, mat, d)
    D = 1.0 / (2.0 * mat.sigma_t)
    kappa = np.sqrt(reflector.sigma_a / D)
    xa, xb = kappa * core_radius, kappa * (outer_radius + d)
    e = np.exp(2 * (xa - xb)) if np.isfinite(xb) else 0.0
    if np.isfinite(xb):
        num = i1e(xa) * k0e(xb) * e + k1e(xa) * i0e(xb)
        den = i0e(xa) * k0e(xb) * e - k0e(xa) * i0e(xb)
    else:  # infinitely thick reflector: K0 alone
        num, den = k1e(xa), -k0e(xa)
    reflector_ratio = kappa * num / den  # flux'/flux just outside the boundary (negative)

    def mismatch(k):
        B = np.sqrt((mat.nu * mat.sigma_f / k - mat.sigma_a) / D)
        return -B * j1(B * core_radius) / j0(B * core_radius) - reflector_ratio

    k_low = mat.nu * mat.sigma_f / (mat.sigma_a + D * (0.99999 * J0_ZERO / core_radius) ** 2)
    return brentq(mismatch, k_low, mat.k_inf * (1 - 1e-12))
