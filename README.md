# Neutron Chain Reaction: Monte Carlo Critical Radius

**▶ [Try the interactive animation](https://pl281.github.io/chain-reaction-mc/)** (runs in the browser, no install)

How big must a disk of fuel be before a neutron chain reaction sustains itself? This project answers that with a Monte Carlo simulation of neutrons in a 2D disk. It checks the code against cases with exact answers, then compares the result with diffusion theory.

![k vs radius](results/k_vs_radius.png)

## The physics

A neutron flies a random distance through the fuel, then hits a nucleus. Three things can happen:
- **Scatter:** it changes direction and keeps going.
- **Capture:** it is absorbed and lost.
- **Fission:** it is absorbed and releases ν new neutrons (2 or 3, mean 2.5), which form the next generation.

A neutron that flies past the edge of the disk **leaks** out and is lost.

The **multiplication factor** is k = (neutrons in the next generation) / (neutrons in this generation). If k < 1 the reaction dies out, if k = 1 it is critical, and if k > 1 it grows. Bigger disks leak less, so k rises with radius. The **critical radius** is where k = 1.

## The numerical method

- **Free flights:** the distance to the next collision is exponential, sampled as `-ln(U)/Σt`.
- **Collision type:** chosen with a second random number, using probabilities Σs/Σt, Σf/Σt and Σc/Σt.
- **Power iteration:** after each generation, the fission sites are resampled back to a fixed population of 10,000, so the population never explodes or dies out. The first 20 generations are discarded while the spatial distribution settles. k is then averaged over the remaining 40, and its standard error is std/√40.
- **Vectorised:** all neutrons in a generation advance together with numpy. The disk is convex, so checking whether a flight's end point lies outside the disk is enough to detect leakage.

The default material, per unit length, is Σs = 0.6, Σc = 0.2, Σf = 0.2 and ν = 2.5. That makes Σt = 1, so every length is measured in mean free paths.

## Validation

`test_chain_mc.py` checks the code against cases with exact answers:

| Check | Exact answer | Result |
|---|---|---|
| Infinite medium (no leakage) | k∞ = νΣf/Σa = 1.25 | 1.2472 ± 0.0015 |
| Fraction of absorptions that are fissions | Σf/Σa = 0.5 | within 4σ |
| Fission switched off: distance travelled before absorption | Exponential with rate Σa (the decay law) | KS test passes |
| Finite disk | k below k∞ | yes |

## Results

| | Critical radius (mean free paths) |
|---|---|
| Monte Carlo | **4.55 ± 0.03** |
| One-group 2D diffusion theory, R_c = 2.405/B | 5.38 |

Diffusion theory underestimates k at every radius, and the gap closes as the disk grows (see the plot). It sets the neutron flux to zero exactly at the edge, which overstates leakage. Real neutron flux reaches zero only a short *extrapolation distance* beyond the edge. The gap here, 5.38 − 4.55 ≈ 0.8 mean free paths, is roughly the size of that distance.

## Interactive visualisation

`docs/index.html` is a single-file browser animation with no installs and no internet needed. Open it in any browser. Each dot is a neutron, coloured by its generation. The sliders set the disk radius, ν, the starting number of neutrons and the playback speed. The page also shows a live plot of the neutron count on a log scale and the k it measures from finished generations.

It is an independent JavaScript version of the same physics, so it doubles as a cross-check:

| Radius | JavaScript k | Python k |
|---|---|---|
| ∞ (exact 1.25) | 1.250 ± 0.008 | 1.247 ± 0.002 |
| 4 | 0.971 ± 0.009 | 0.959 ± 0.002 |
| 5 | 1.029 ± 0.003 | 1.035 ± 0.002 |
| 8 | 1.146 ± 0.005 | 1.146 ± 0.002 |

With ν = 0 there is no fission, and in a very large disk the count follows N₀·e^(−Σa·v·t), which is the decay law.

The animation moves neutrons continuously in time rather than generation by generation. Above 2,500 dots it removes random neutrons and makes the survivors count for more (Russian roulette), so the true count and k stay unbiased.

## How to run

You need Python 3.10+ with numpy, scipy, matplotlib and pytest:

```
pip install numpy scipy matplotlib pytest
python -m pytest -q        # validation, about 2 s
python sweep_radius.py     # main result, about 2 s
```

The sweep prints the table and writes `results/k_vs_radius.csv` and `results/k_vs_radius.png`. Every run is seeded, so it reproduces exactly.

## Limitations

- The simulation is 2D ("flatland"), not a real 3D cylinder, so the numbers are not those of a real reactor. The method is the same as in real reactor codes.
- There is one neutron energy group, and scattering is isotropic.
- The standard error treats generations as independent. Consecutive generations are slightly correlated, so the true error is a little larger.
