# Neutron Chain Reaction: Monte Carlo Critical Radius

**▶ [Try the interactive animation](https://pl281.github.io/chain-reaction-mc/)** (runs in the browser, no install)

How big must a disk of fuel be before a neutron chain reaction sustains itself? This project answers that with a Monte Carlo simulation of neutrons in a 2D disk. It checks the code against cases with exact answers, then compares the result with diffusion theory.

![k vs radius](results/k_vs_radius.png)

## Project topic

**Topic:** the criticality of a neutron chain reaction, computed with Monte Carlo neutron transport. This is a final project for a computational methods course.

**The question.** A lump of fissile fuel holds a balance. Each fission releases new neutrons that can cause more fissions. Neutrons near the surface, though, can escape before they do. A small lump leaks too many and the reaction dies out. A large one keeps enough inside that each generation is bigger than the last. Somewhere in between is the **critical size**. The project finds that size for a disk of fuel and explains why it comes out where it does.

**The fuel: uranium-235.** The model stands in for uranium reactor fuel, where the chain reaction runs on the isotope uranium-235 (U-235).
- **Why U-235.** It is the only *fissile* isotope found in nature, meaning even a slow neutron can split it. Natural uranium is only 0.72% U-235, and the rest is mostly U-238. Reactor fuel is enriched to about 3–5% U-235.
- **One fission.** A neutron is absorbed and forms U-236, which splits into two lighter nuclei and releases 2–3 new neutrons and about 200 MeV of energy. One common split:

  n + ²³⁵U → ²³⁶U* → ¹⁴¹Ba + ⁹²Kr + 3n

  Other splits release 2 neutrons, which is why the average ν is not a whole number.
- **How the model's numbers map onto the fuel:**

  | Model | Value | Meaning in uranium fuel |
  |---|---|---|
  | ν | 2.5 | Neutrons released per U-235 fission. The standard value for slow neutrons is about 2.44. |
  | Σf | 0.2 | Absorptions in U-235 that cause fission. |
  | Σc | 0.2 | Absorptions that don't cause fission: capture in U-235 itself, in U-238 and in the surrounding material. |
  | Σs | 0.6 | Scattering, mostly off U-238 and the surrounding material. It only changes the neutron's direction. |

  Pure U-235 fissions on about 86% of the slow neutrons it absorbs; the other 14% are captured. Here only 50% of absorptions are fissions, because every other absorber in the fuel is lumped into Σc. The result is k∞ = 1.25: comfortably above 1, the way fresh reactor fuel is, but far below pure U-235 metal.
- **What the numbers are not.** They are illustrative, not measured nuclear data. Real cross sections change enormously with neutron speed, and the one-group model averages that away. A real reactor is also a lattice of fuel rods in coolant, not a uniform disk. So lengths are given in mean free paths rather than centimetres, and the critical radius is not the size of any real reactor. What carries over is the method and the physics of the balance between production and leakage.

**Where the idea came from.** It started from a popular animation of a circular chamber, where one ball splits into more balls, generation after generation, until the chamber fills. That is a chain reaction drawn as a picture. This project puts real physics behind the picture: random flight distances, three possible collision outcomes, and leakage through the edge.

**Why it needs a computer.** Each neutron follows a random path: how far it flies, which way it turns, and what happens when it hits a nucleus. Leakage depends on the whole shape of those paths, so there is no exact formula for k in a finite disk. Monte Carlo simulation follows many individual neutrons and averages them. Its result can then be judged against:
- **exact answers** where they exist: no leakage, fission fractions, and radioactive-decay-like survival with fission turned off;
- **one-group diffusion theory**, the standard pencil-and-paper approximation. Its failure near the edge is part of what the project measures.

**Scope and simplifications.**
- The problem is 2D ("flatland"). Neutrons move in a plane, so a disk plays the role of a sphere, and Bessel function J₀ takes the place of the sphere's sin(x)/x.
- There is one neutron energy group, with illustrative uranium-fuel cross sections (see *The fuel* above) chosen so that lengths are in mean free paths.
- Time is not modelled. The project computes k, the growth per generation, not how a reactor's power changes from second to second.

**What the project delivers.**
- The critical radius from simulation, with honest error bars.
- The diffusion-theory comparison, including a fitted extrapolation distance.
- Checks of how the simulation settles and how its error scales with the number of neutrons.
- A comparison of three fissile fuels (U-233, U-235, Pu-239), showing that η, not ν, sets the critical size.
- An interactive browser animation of the chain reaction, with a fuel selector.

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
- **Power iteration:** after each generation, the fission sites are resampled back to a fixed population of 10,000, so the population never explodes or dies out. The first 20 generations are discarded while the spatial distribution settles. k is then averaged over the remaining 100.
- **Error bars (batch means):** the 100 kept generations are split into 10 blocks of 10. The standard error comes from the spread of the block averages, which stays honest even if consecutive generations are correlated. It is divided by c₄(10) = 0.973, because the standard deviation of only 10 numbers comes out about 3% low on average.
- **Vectorised:** all neutrons in a generation advance together with numpy. The disk is convex, so checking whether a flight's end point lies outside the disk is enough to detect leakage.

The default material, per unit length, is Σs = 0.6, Σc = 0.2, Σf = 0.2 and ν = 2.5. That makes Σt = 1, so every length is measured in mean free paths.

## Validation

`test_chain_mc.py` checks the code against cases with exact answers:

| Check | Exact answer | Result |
|---|---|---|
| Infinite medium (no leakage) | k∞ = νΣf/Σa = 1.25 | 1.2499 ± 0.0004 (8 seeds) |
| Fraction of absorptions that are fissions | Σf/Σa = 0.5 | within 4σ |
| Fission switched off: distance travelled before absorption | Exponential with rate Σa (the decay law) | KS test passes |
| Error estimate on a correlated test series | True variance of the mean | batch means 0.96×, old std/√n 0.53× |
| Finite disk | k below k∞ | yes |
| Each fuel (U-233, U-235, Pu-239), no leakage | k∞ = 0.6 η = 1.382, 1.253, 1.268 | within 4σ |

## Results

| | Critical radius (mean free paths) |
|---|---|
| Monte Carlo | **4.47 ± 0.01** |
| Diffusion theory, flux zero at the edge (R_c = 2.405/B) | 5.38 |
| Diffusion theory, flux zero at R + d, with fitted d = 0.87 | 4.51 |

**Why plain diffusion theory is off.** It underestimates k at every radius, and the gap closes as the disk grows. It sets the neutron flux to zero exactly at the edge, which overstates leakage. The real flux reaches zero a short *extrapolation distance* d beyond the edge.

**Measuring d.** `fit_extrapolation.py` fits d to the Monte Carlo k values by weighted least squares. Fitting radii R ≥ 5 gives **d = 0.87 ± 0.02 mean free paths**. Fitting all radii or only R ≥ 8 gives 0.78–0.88. With that one fitted number, diffusion theory matches Monte Carlo to within about 0.004 in k over the whole range R = 2–20. The residuals show a slight trend (small disks a little above the fit, R = 8–12 a little below), so d is not perfectly constant, but the effect is small.

*Correction:* an earlier version said diffusion theory overshoots at R = 2 by 5σ. That ignored the uncertainty in the fitted d, which the prediction at R = 2 is very sensitive to. Including it, the old discrepancy was only about 2σ, and with the improved error bars it is now within 1σ.

![extrapolation fit](results/extrapolation_fit.png)

**How k settles.** `generations.py` runs 200 generations at R = 5 from two very different starting points: every neutron at the centre, or neutrons spread uniformly. Both settle within about 5–10 generations and agree afterwards (1.0341 vs 1.0345). Discarding 20 generations is therefore a safe margin. Measured precisely over 200 independent runs, consecutive generations are only weakly correlated (lag-1 correlation 0.03, nothing at longer lags). The 0.19 that `generations.py` prints for a single 180-generation run is mostly noise.

![k per generation](results/k_per_generation.png)

**How the error shrinks with the number of neutrons.** `error_vs_n.py` runs 20 independent simulations at R = 5 for each population size N from 500 to 50,000. The spread of their k values is the true error of a single run.
- On a log-log plot the spread falls with slope **−0.45 ± 0.04**. Monte Carlo theory predicts −0.5 (error ∝ 1/√N), so this is consistent. In practice, 4× more neutrons halves the error.
- **Are the reported error bars honest?** Checked with larger samples:
  - The old std/√n was 5–20% low. Batch means fixed most of that.
  - An earlier 100-run check at N = 20,000 suggested batch means was still 10–13% low. `error_check.py` settles it with 300 runs at N = 20,000 and 400 at N = 2,000:
    - The **variance inflation** (how much more the mean of L generations varies than independent generations would) rises over the first 5–10 generations, then levels off at about 1.13, the same at both N. So the correlation is short-range, with no slow drift and no dependence on N.
    - Before the c₄ correction, the gap was 4% at both N (spread/reported 1.036 and 1.046). The earlier 10–13% was partly a fluctuation.
    - Two known effects explained that 4%. First, the standard deviation of only 10 block averages is biased low by the factor **c₄(10) = 0.973**. `batch_means_error` now divides by c₄, which removes that 2.7% (a test checks the error is unbiased on independent data). Second, blocks of 10 capture inflation 1.09–1.12 of the full 1.13, which costs 1–2%.
    - After the correction, spread/reported is **1.007 ± 0.036** at N = 2,000 (true spread 0.00311, reported 0.00309) and **1.018 ± 0.04** at N = 20,000. The block-length effect alone predicts 1.007 and 1.016.
  - **Bottom line:** the reported error bars are now within about 1–2% of the true spread, which is well inside the uncertainty of the check itself.

![error check](results/error_check.png)
- No population-size bias in k is detectable at this precision.

![error vs N](results/error_vs_n.png)

**Comparing three fissile fuels.** `compare_fuels.py` puts uranium-233, uranium-235 and plutonium-239 into the same fuel mixture and runs the radius sweep for each.
- **What changes and what doesn't.** Scattering and the absorption rate are the same for every fuel: the fuel makes 60% of all absorptions and everything else the other 40%. Only two isotope numbers change: ν, and the share of the fuel's absorptions that cause fission. Both come from real slow-neutron data, using JENDL-4.0 cross sections at 0.0253 eV and standard thermal ν values (`ISOTOPES` in `chain_mc.py`). So any difference between the curves comes from the isotope alone.
- **The number that matters is η**, the neutrons released per neutron the fuel absorbs: η = ν × σf / (σf + σc). In this mixture k∞ = 0.6 η.

| Fuel | ν | Fission share | η | k∞ (exact) | Critical radius, Monte Carlo | Diffusion (d = 0.87) |
|---|---|---|---|---|---|---|
| U-233 | 2.50 | 0.921 | 2.30 | 1.382 | **3.45 ± 0.01** | 3.48 |
| U-235 | 2.44 | 0.856 | 2.09 | 1.253 | **4.43 ± 0.01** | 4.48 |
| Pu-239 | 2.88 | 0.734 | 2.11 | 1.268 | **4.31 ± 0.02** | 4.33 |

- **Result.** U-233 goes critical in the smallest disk. Pu-239 releases the most neutrons per fission (2.88), but it captures 27% of the neutrons it absorbs without splitting, so its η is only a little above U-235's. ν alone would predict the wrong order: **η decides the critical size, not ν**.
- The U-235 row is close to the project's default material (k∞ = 1.25, critical radius 4.47).
- A test checks that each fuel's simulated k∞ matches η × 0.6 exactly.
- This compares the isotopes, not real reactors: in a real core each fuel's cross sections also change how far neutrons travel, and they depend strongly on neutron energy.

![fuel comparison](results/fuel_comparison.png)

## Interactive visualisation

`docs/index.html` is a single-file browser animation with no installs and no internet needed. Open it in any browser. Each dot is a neutron, coloured by its generation. A **fuel selector** switches between the generic default, U-233, U-235 and Pu-239 (the same mixtures as `compare_fuels.py`), and shows each fuel's η. Moving the ν slider switches it to Custom. The sliders set the disk radius, ν, the starting number of neutrons and the playback speed. The page also shows a live plot of the neutron count on a log scale and the k it measures from finished generations.

It is an independent JavaScript version of the same physics, so it doubles as a cross-check:

| Radius | JavaScript k | Python k |
|---|---|---|
| ∞ (exact 1.25) | 1.250 ± 0.008 | 1.2499 ± 0.0004 |
| 4 | 0.971 ± 0.009 | 0.960 ± 0.002 |
| 5 | 1.029 ± 0.003 | 1.033 ± 0.002 |
| 8 | 1.146 ± 0.005 | 1.143 ± 0.001 |

The fuel selector agrees too. At radius 6, four runs per fuel give k = 1.206 (U-233), 1.087 (U-235) and 1.105 (Pu-239), with about ±0.006 each, against Python's 1.201, 1.087 and 1.101.

With ν = 0 there is no fission, and in a very large disk the count follows N₀·e^(−Σa·v·t), which is the decay law.

The animation moves neutrons continuously in time rather than generation by generation. Above 2,500 dots it removes random neutrons and makes the survivors count for more (Russian roulette), so the true count and k stay unbiased.

## How to run

You need Python 3.10+ with numpy, scipy, matplotlib and pytest:

```
pip install numpy scipy matplotlib pytest
python -m pytest -q        # validation, about 2 s
python sweep_radius.py     # main result, about 4 s
python fit_extrapolation.py  # needs the sweep's CSV, under 1 s
python generations.py      # about 5 s
python error_vs_n.py       # about 50 s
python error_check.py      # about 3.5 min
python compare_fuels.py    # about 20 s
```

The sweep prints the table and writes `results/k_vs_radius.csv` and `results/k_vs_radius.png`. The other scripts write `results/extrapolation_fit.png`, `results/k_per_generation.png`, `results/error_vs_n.png` (+ `.csv`) and `results/error_check.png`. Every run is seeded, so it reproduces exactly.

## Limitations

- The simulation is 2D ("flatland"), not a real 3D cylinder, so the numbers are not those of a real reactor. The method is the same as in real reactor codes.
- There is one neutron energy group, and scattering is isotropic.
- Error bars use batch means with the c₄ correction. They are 1–2% too small because blocks of 10 generations miss a little of the correlation (see `error_check.py` above).
