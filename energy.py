"""Neutron energy: born fast, slowed down by collisions, then thermal.

The one-speed model (chain_mc) treats every neutron as slow. Real fission neutrons are born at about 2 MeV and slow
down by bouncing off light nuclei before they cause most fissions. Two models add that, in front of the same fuel:

  SlowingDown  continuous energy. A neutron is born with a fission-spectrum energy and loses energy in elastic
               collisions with hydrogen (exact 2D kinematics). Above E_CUT its cross sections depend on energy:
               hydrogen scattering that falls at MeV energies (fast neutrons fly further), 1/v absorption, and three
               capture resonances. Below E_CUT it is thermal and behaves exactly like the one-speed default fuel.
  TwoGroup     a fast group and a thermal group. Its fast-group constants come from SlowingDown (collapse), so both
               describe the same reactor at two levels of detail.

The thermal group is chain_mc.Material(), so the one-speed model is this reactor with the slowing down removed.
Lengths are in cm, taking the fuel's thermal mean free path as 1 cm. Times are real: a thermal neutron moves at
2200 m/s, a fast one at v = 2200 m/s * sqrt(E / 0.0253 eV).
"""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad

from chain_mc import J0_ZERO, Material

E_THERMAL = 0.0253     # eV, thermal reference energy
V_THERMAL = 2.2e5      # cm/s at E_THERMAL
E_CUT = 0.625          # eV: below this a neutron is thermal (the usual cadmium cut-off)
FISSION_MEAN = 2.0e6   # eV, mean energy of a fission neutron
U238_RESONANCES = (6.67, 20.9, 36.7)  # eV, the lowest capture resonances of U-238


def speed(E):
    return V_THERMAL * np.sqrt(E / E_THERMAL)


def xi_2d(A):
    """Exact mean loss of ln(E) per elastic collision with a nucleus of mass A, isotropic in the centre-of-mass frame
    in 2D. The energy ratio is (A^2 + 2 A cos(phi) + 1) / (A + 1)^2 with phi uniform; averaging its log gives
    2 ln((A + 1) / A): 2 ln 2 = 1.386 for hydrogen, against 1 in 3D, where cos(phi) (not phi) is uniform."""
    return 2 * np.log((A + 1) / A)


def scatter(E, direc, A, rng):
    """Elastic collision with a nucleus of mass A at rest, isotropic in the centre-of-mass frame (2D).
    Returns the new energies and directions. For hydrogen the neutron turns by phi / 2, so it keeps going forward
    (mean cosine 2 / pi)."""
    phi = rng.uniform(0.0, 2 * np.pi, len(E))
    E_new = E * (A**2 + 2 * A * np.cos(phi) + 1) / (A + 1) ** 2
    turn = np.arctan2(A * np.sin(phi), 1 + A * np.cos(phi))  # lab-frame deflection
    c, s = np.cos(turn), np.sin(turn)
    return E_new, np.column_stack((c * direc[:, 0] - s * direc[:, 1], s * direc[:, 0] + c * direc[:, 1]))


def directions(n, rng):
    theta = rng.uniform(0.0, 2 * np.pi, n)
    return np.column_stack((np.cos(theta), np.sin(theta)))


def multiplicity(nu, n, rng):
    return int(nu) + (rng.random(n) < nu - int(nu))  # mean exactly nu


@dataclass(frozen=True)
class SlowingDown:
    thermal: Material = Material()
    A: float = 1.0                # the moderator: hydrogen
    sigma_h: float = 1.365        # hydrogen scattering below ~10 keV, per cm: water's 0.0669e24 H atoms/cm^3 x 20.4 b
    resonance_peak: float = 25.0  # capture per cm at the top of each resonance
    resonance_width: float = 0.1  # eV, full width at half maximum (an illustrative, Doppler-broadened width)
    resonances: tuple = U238_RESONANCES

    def sigma_s(self, E):
        """Hydrogen elastic scattering: flat at low energy, falling at MeV energies. The knee at 45.4 keV gives 4.25 b
        at 1 MeV and 3.0 b at 2 MeV, within 7% of the standard fit 4.83 / sqrt(E / MeV) - 0.578 b."""
        return self.sigma_h / np.sqrt(1 + E / 45.4e3)

    def sigma_c_f(self, E):
        """Capture and fission above E_CUT: the thermal values scaled by the 1/v law, plus resonance capture."""
        one_over_v = np.sqrt(E_THERMAL / E)
        res = sum(self.resonance_peak / (1 + (2 * (E - er) / self.resonance_width) ** 2) for er in self.resonances)
        return self.thermal.sigma_c * one_over_v + res, self.thermal.sigma_f * one_over_v

    def transport(self, sites, radius, rng, tally=None):
        """Follow each neutron from its birth site (energy from the fission spectrum) until it leaks or is absorbed.

        Returns (None, None, births) like chain_mc.transport. A dict `tally` collects, over all neutrons: fast_track
        and fast_time (path and time above E_CUT), fast_capture, fast_fission, thermalised (counts), r2 (sum of the
        squared distance from birth to where each neutron became thermal), absorbed and absorbed_time (count and sum
        of birth-to-absorption times), and, if tally has a 'flux' array, track length per bin of ln(E) (FLUX_EDGES).
        """
        th = self.thermal
        n = len(sites)
        pos, born = np.array(sites, dtype=float), np.array(sites, dtype=float)
        E = rng.gamma(1.5, FISSION_MEAN / 1.5, n)  # Maxwellian fission spectrum
        direc, t = directions(n, rng), np.zeros(n)
        births = []
        while len(E):
            fast = E >= E_CUT
            sc, sf = self.sigma_c_f(np.maximum(E, E_CUT))
            s_s = np.where(fast, self.sigma_s(E), th.sigma_s)
            s_f = np.where(fast, sf, th.sigma_f)
            s_t = s_s + s_f + np.where(fast, sc, th.sigma_c)
            step = rng.exponential(1.0, len(E)) / s_t
            new = pos + step[:, None] * direc
            dt = step / np.where(fast, speed(E), V_THERMAL)
            t = t + dt
            inside = np.hypot(new[:, 0], new[:, 1]) <= radius  # the disk is convex
            u = rng.random(len(E)) * s_t
            scat = inside & (u < s_s)
            fis = inside & ~scat & (u < s_s + s_f)
            absorbed = inside & ~scat
            if tally is not None:
                tally["fast_track"] += step[fast].sum()
                tally["fast_time"] += dt[fast].sum()
                tally["fast_fission"] += (fis & fast).sum()
                tally["fast_capture"] += (absorbed & ~fis & fast).sum()
                tally["absorbed"] += absorbed.sum()
                tally["absorbed_time"] += t[absorbed].sum()
                if "flux" in tally:
                    np.add.at(tally["flux"], np.searchsorted(FLUX_EDGES, np.log(E[fast])) - 1, step[fast])
            if fis.any():
                births.append(np.repeat(new[fis], multiplicity(th.nu, fis.sum(), rng), axis=0))
            pos, born, E, direc, t, fast = new[scat], born[scat], E[scat], direc[scat], t[scat], fast[scat]
            E_new, direc[fast] = scatter(E[fast], direc[fast], self.A, rng)
            direc[~fast] = directions((~fast).sum(), rng)  # thermal scattering: isotropic
            now_thermal = E_new < E_CUT
            E[fast] = np.where(now_thermal, 0.0, E_new)  # 0 marks a thermal neutron
            if tally is not None:
                d = pos[fast][now_thermal] - born[fast][now_thermal]
                tally["thermalised"] += now_thermal.sum()
                tally["r2"] += np.sum(d**2)
        births = np.concatenate(births) if births else np.empty((0, 2))
        return None, None, births


FLUX_EDGES = np.linspace(np.log(E_CUT), np.log(2e7), 121)  # bins of ln(E / eV) for the spectrum


def new_tally(flux=False):
    keys = ("fast_track", "fast_time", "fast_capture", "fast_fission", "thermalised", "r2", "absorbed",
            "absorbed_time")
    tally = dict.fromkeys(keys, 0.0)
    if flux:
        tally["flux"] = np.zeros(len(FLUX_EDGES) - 1)
    return tally


def infinite_medium(model, n=200_000, seed=0, flux=False):
    """Run n neutrons born at the origin of an infinite medium and return the tally (see SlowingDown.transport)
    and the number of fission neutrons they produce."""
    tally = new_tally(flux)
    _, _, births = model.transport(np.zeros((n, 2)), np.inf, np.random.default_rng(seed), tally)
    return tally, len(births)


def resonance_escape_nr(model):
    """Narrow-resonance estimate of the probability to slow down to E_CUT without being absorbed:
    p = exp(-integral of sigma_a / (xi sigma_t) d(ln E)). It assumes the slowing-down flux ~ 1 / (xi sigma_t E),
    valid when absorption is weak and resonances are narrow compared with the energy lost per collision."""
    xi = xi_2d(model.A)

    def rate(lnE):
        E = np.exp(lnE)
        sc, sf = model.sigma_c_f(E)
        return (sc + sf) / (xi * (model.sigma_s(E) + sc + sf))

    lo, hi = np.log(E_CUT), np.log(2e7)
    total = quad(rate, lo, hi, points=np.log(model.resonances), limit=500)[0]
    return np.exp(-total)


@dataclass(frozen=True)
class TwoGroup:
    sigma_s1: float   # fast group: scattering that stays fast
    sigma_12: float   # fast group: slowing down into the thermal group
    sigma_c1: float   # fast group: capture
    sigma_f1: float   # fast group: fission
    v1: float         # fast group: mean speed (cm/s)
    thermal: Material = Material()

    @property
    def sigma_r1(self):
        """Removal from the fast group: slowing down or absorption."""
        return self.sigma_12 + self.sigma_c1 + self.sigma_f1

    @property
    def sigma_t1(self):
        return self.sigma_s1 + self.sigma_r1

    @property
    def k_inf(self):
        """Exact with no leakage: nu (P(fast fission) + P(slow down) P(thermal absorption is a fission))."""
        th = self.thermal
        return th.nu * (self.sigma_f1 + self.sigma_12 * th.sigma_f / th.sigma_a) / self.sigma_r1

    def transport_k(self, radius, d=0.0, mode=1):
        """Exact two-group 2D transport for a flux shape with buckling B, as chain_mc.transport_k: each group's
        collision rate per neutron entering it is sigma_t / (sqrt(sigma_t^2 + B^2) - sigma_s)."""
        from scipy.special import jn_zeros
        B = (J0_ZERO if mode == 1 else jn_zeros(0, mode)[-1]) / (radius + d)
        th = self.thermal
        thermal_fission = self.sigma_12 * th.sigma_f / (np.sqrt(th.sigma_t**2 + B**2) - th.sigma_s)
        return th.nu * (self.sigma_f1 + thermal_fission) / (np.sqrt(self.sigma_t1**2 + B**2) - self.sigma_s1)

    def diffusion_k(self, radius, d=0.0):
        """Two-group 2D diffusion theory, D = 1 / (2 sigma_t) in each group (the small-B limit of transport_k)."""
        B2 = (J0_ZERO / (radius + d)) ** 2
        th = self.thermal
        fast = self.sigma_r1 + B2 / (2 * self.sigma_t1)
        return th.nu * (self.sigma_f1 + self.sigma_12 * th.sigma_f / (th.sigma_a + B2 / (2 * th.sigma_t))) / fast

    def transport(self, sites, radius, rng, tally=None):
        """Like SlowingDown.transport with two groups; every neutron is born fast. Scattering is isotropic.
        tally (optional) collects r2 (squared distance from birth to slowing down), thermalised and the absorption
        times, as in SlowingDown.transport."""
        th = self.thermal
        n = len(sites)
        pos, born = np.array(sites, dtype=float), np.array(sites, dtype=float)
        fast, t = np.ones(n, dtype=bool), np.zeros(n)
        births = []
        while len(pos):
            s_t = np.where(fast, self.sigma_t1, th.sigma_t)
            step = rng.exponential(1.0, len(pos)) / s_t
            new = pos + step[:, None] * directions(len(pos), rng)
            t = t + step / np.where(fast, self.v1, V_THERMAL)
            inside = np.hypot(new[:, 0], new[:, 1]) <= radius
            u = rng.random(len(pos)) * s_t
            stay = np.where(fast, self.sigma_s1, th.sigma_s)
            down = np.where(fast, self.sigma_12, 0.0)
            s_f = np.where(fast, self.sigma_f1, th.sigma_f)
            scat = inside & (u < stay + down)
            slowed = scat & (u >= stay)
            fis = inside & ~scat & (u < stay + down + s_f)
            absorbed = inside & ~scat
            if tally is not None:
                tally["thermalised"] += slowed.sum()
                tally["r2"] += np.sum((new[slowed] - born[slowed]) ** 2)
                tally["absorbed"] += absorbed.sum()
                tally["absorbed_time"] += t[absorbed].sum()
            if fis.any():
                births.append(np.repeat(new[fis], multiplicity(th.nu, fis.sum(), rng), axis=0))
            fast = fast & ~slowed
            pos, born, fast, t = new[scat], born[scat], fast[scat], t[scat]
        births = np.concatenate(births) if births else np.empty((0, 2))
        return None, None, births


def collapse(model, n=400_000, seed=0):
    """Two-group constants for the same reactor as `model` (a SlowingDown), from an infinite-medium run.

    Fast-group reaction rates per cm of fast path (slowing down, capture, fission) are the counted reactions over the
    track length, so the two-group model gives the same probabilities and the same k_inf. The fast group's sigma_t
    is set by the measured slowing-down distance: in 2D a neutron slows down at a mean squared distance <r^2> = 4 tau
    from its birth (tau, the Fermi age), and an isotropic two-group random walk gives <r^2> = 4 D1 / sigma_r1 with
    D1 = 1 / (2 sigma_t1). That is the usual way two-group constants use a measured age.
    Returns (TwoGroup, tau).
    """
    tally, _ = infinite_medium(model, n, seed)
    track = tally["fast_track"]
    s12, c1, f1 = tally["thermalised"] / track, tally["fast_capture"] / track, tally["fast_fission"] / track
    tau = tally["r2"] / tally["thermalised"] / 4
    sigma_t1 = 1 / (2 * tau * (s12 + c1 + f1))
    two = TwoGroup(sigma_s1=sigma_t1 - s12 - c1 - f1, sigma_12=s12, sigma_c1=c1, sigma_f1=f1,
                   v1=track / tally["fast_time"], thermal=model.thermal)
    return two, tau
