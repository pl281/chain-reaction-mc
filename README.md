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
- Most of the project counts per generation (k). Time enters only in `growth.py` and the animation, where neutrons move at 2 mean free paths per second and the population grows as e^(αt).

**What the project delivers.**
- The critical radius from simulation, with honest error bars.
- The diffusion-theory comparison, including a fitted extrapolation distance.
- Checks of how the simulation settles and how its error scales with the number of neutrons.
- A comparison of three fissile fuels (U-233, U-235, Pu-239), at equal absorption rate and at equal atoms. It shows that η, not ν, decides at equal absorption, and that the ranking changes once the fuel's absorption strength counts.
- How fast the simulation settles, predicted from the dominance ratio, and where diffusion theory fails for that.
- The minimum amount of each fuel below which no disk, however large, can sustain a chain reaction.
- The growth rate in time, α, and how it follows from k.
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
| Growth rate in time, no leakage (`growth.py`) | α = v(νΣf − Σa) = 0.2 per second | 0.2003 ± 0.0004 (12 seeds) |
| Exact 2D transport formula, large disk (R = 200) | equals diffusion theory | within 0.01% |
| Each fuel (U-233, U-235, Pu-239), no leakage, both comparisons | k∞ = η × fuel share: 1.382, 1.253, 1.268 (equal absorption rate); 1.287, 1.253, 1.460 (equal atoms) | within 4σ |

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

**How fast it settles: the dominance ratio.** Power iteration is a repeated multiplication. Any start is the settled shape plus extra shapes (modes), and each generation every extra shape shrinks by its k relative to the settled one. The slowest of them, with one ring where the flux changes sign, sets the pace: the factor k(mode 2) / k(mode 1), called the **dominance ratio**. `settling.py` starts 40 runs at each radius with every neutron at the centre and tracks the mean squared distance of the neutrons from the centre, which is far less noisy than k. Its distance from the settled value shrinks by a constant factor each generation, measured by a straight-line fit on a log scale (errors by jackknife over runs).

| Radius | Measured ratio | Diffusion (d = 0.87) | Exact 2D transport formula (d = 0.76) | Generations to shrink 100× |
|---|---|---|---|---|
| 3 | 0.478 ± 0.030 | 0.418 | 0.499 | 6 |
| 5 | 0.604 ± 0.019 | 0.575 | 0.616 | 9 |
| 8 | 0.741 ± 0.007 | 0.736 | 0.751 | 15 |
| 12 | 0.859 ± 0.003 | 0.849 | 0.853 | 30 |

- **Big disks settle slowly.** The extra shapes leak almost as little as the settled one, so the ratio approaches 1. At R = 12 it takes 30 generations to shrink a start-up error 100×, against 6 at R = 3.
- **Diffusion theory gets the ratio wrong in small disks** (0.418 against 0.478 at R = 3), because the second shape bends sharply and diffusion is only valid for gentle curvature. The exact one-speed 2D transport formula, k = νΣf / (Σt√(1 + (B/Σt)²) − Σs), is valid for any curvature B. With its own extrapolation distance fitted to the radius sweep (0.76), it matches within 1.5σ at R = 3–8 and 2σ at R = 12. Diffusion is its small-B limit (a test checks that).
- The main results start from a uniform spread instead, which is much closer to the settled shape, and discard 20 generations. At the slowest radius, R = 20 (ratio 0.94), 16 runs show k starting 0.03 low and settling to within 0.0015 by generation 20 (generations 20–40: 1.2276 ± 0.0009; 80–160: 1.2289 ± 0.0005). Averaged over the 100 kept generations, what remains is below the error bar.

![settling](results/settling.png)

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

**Comparing three fissile fuels.** `compare_fuels.py` puts uranium-233, uranium-235 and plutonium-239 into the same fuel mixture and runs the radius sweep for each, in two ways. Each isotope's data is real slow-neutron data: JENDL-4.0 cross sections at 0.0253 eV and standard thermal ν values (`ISOTOPES` in `chain_mc.py`). Scattering (0.6) and the absorption in everything other than the fuel (0.16) are the same in every case. All radii are in mean free paths of the U-235 mixture, so the two ways can be compared directly.

The number that matters for each isotope is **η**, the neutrons released per neutron the fuel absorbs: η = ν × σf / (σf + σc). k∞ = η × (the fuel's share of all absorptions).

*1. Equal absorption rate (isolates η).* The fuel absorbs at the same rate (0.24) whatever the isotope, so it always makes 60% of absorptions and k∞ = 0.6 η.

| Fuel | ν | Fission share | η | k∞ (exact) | Critical radius, Monte Carlo | Diffusion (d = 0.87) | Critical fuel (U-235 = 1) |
|---|---|---|---|---|---|---|---|
| U-233 | 2.50 | 0.921 | 2.30 | 1.382 | **3.45 ± 0.01** | 3.48 | 0.72 |
| U-235 | 2.44 | 0.856 | 2.09 | 1.253 | **4.43 ± 0.01** | 4.48 | 1.00 |
| Pu-239 | 2.88 | 0.734 | 2.11 | 1.268 | **4.31 ± 0.02** | 4.33 | 0.64 |

U-233 goes critical in the smallest disk. Pu-239 releases the most neutrons per fission (2.88), but it captures 27% of the neutrons it absorbs without splitting, so its η is only a little above U-235's. Ranking by ν would give the wrong order: **η decides, not ν**.

*2. Equal atoms (η plus how strongly the fuel absorbs).* The same number of fuel atoms as the U-235 mixture. Now the fuel absorbs in proportion to its absorption cross section σa = σf + σc: 577 barns for U-233, 684 for U-235 and 1019 for Pu-239. That changes two things:
- **The fuel's share of absorptions.** A stronger absorber wins more neutrons from the rest of the mixture, which raises k∞.
- **The mean free path.** More absorption means neutrons travel less far, so a disk of the same size leaks less.

| Fuel | Fuel's share of absorptions | Mean free path (U-235 = 1) | k∞ (exact) | Critical radius, Monte Carlo | Diffusion | Critical fuel (U-235 = 1) |
|---|---|---|---|---|---|---|
| U-233 | 0.558 | 1.04 | 1.287 | **4.46 ± 0.02** | 4.48 | 0.99 |
| U-235 | 0.600 | 1.00 | 1.253 | **4.47 ± 0.02** | 4.48 | 1.00 |
| Pu-239 | 0.691 | 0.89 | 1.460 | **2.51 ± 0.01** | 2.52 | 0.31 |

**The ranking changes.** With equal atoms, Pu-239 needs a disk only about half the radius of the others, because its large σa beats both other fuels on both effects. U-233 drops from best to level with U-235. Its higher η gives it a higher k∞, but it absorbs less strongly, so its neutrons travel further and more leak. The two effects cancel almost exactly at the critical size: the U-233 and U-235 curves cross close to k = 1.

**What to take from it:** whether one fuel beats another depends on what is held fixed. The isotope's own neutron economy (η) is only part of the story; how strongly it absorbs also sets how far neutrons travel and how many leak.

**Critical fuel** is the number of fuel atoms in a critical disk, atom density × πR_c², relative to U-235: the 2D version of a critical mass (±0.01). At equal absorption rate, Pu-239 needs a disk almost as large as U-235's but only 0.64 of the atoms, because each Pu-239 atom absorbs 1.5× as strongly, so fewer of them give the same absorption rate. At equal atoms, a Pu-239 disk holds less than a third of the fuel of a U-235 disk.

Notes:
- The U-235 mixture is identical in both ways, so its two critical radii (4.43 ± 0.01 and 4.47 ± 0.02) come from independent runs of the same thing. They differ by 1.8σ, slightly more than expected but plausible. The default material gives 4.47.
- In equal-atoms mode the diffusion column uses each mixture's own extrapolation distance, 0.87 of its own mean free paths.
- A test checks that each fuel's simulated k∞ matches η × the fuel's share, in both ways.
- This compares isotopes in a one-group model, not real reactors. Real cross sections depend strongly on neutron energy, and in a real core most of the distance a neutron travels is covered while it slows down in the moderator.

![fuel comparison](results/fuel_comparison.png)

**How little fuel still works: the threshold.** `fuel_threshold.py` dilutes each fuel (equal-atoms mode, scattering and other absorbers unchanged). With fewer fuel atoms, the fuel wins a smaller share of absorptions, so k∞ = η × share falls. Where it reaches 1, the critical radius grows without limit: below that amount no disk of any size is critical. The threshold is where the fuel absorbs 1/(η − 1) times as much as everything else: **0.61** of the reference atoms for U-233 and for U-235, and **0.40** for Pu-239.

The script predicts the critical radius with the exact transport formula, its extrapolation distance fitted once to the default sweep, then measures it by Monte Carlo at three radii around the prediction. Near the threshold the disks are large, so more generations are discarded there, enough to shrink the start-up error 1000× at the predicted dominance ratio.

| Fuel amount (× threshold) | Critical radius, predicted | Monte Carlo, U-235 | Difference |
|---|---|---|---|
| 1.1 | 13.11 | 13.15 ± 0.27 | 0.2σ |
| 1.2 | 8.92 | 8.88 ± 0.08 | −0.5σ |
| 1.35 | 6.44 | 6.42 ± 0.03 | −0.5σ |
| 1.6 | 4.61 | 4.61 ± 0.02 | 0.2σ |
| 2 | 3.27 | 3.30 ± 0.01 | 3.8σ |
| 3 | 1.94 | 2.00 ± 0.005 | 13σ |

- U-233 and Pu-239 behave the same (the script prints all 18 rows). Measured from each fuel's own threshold, the critical radius is nearly the same curve for all three.
- One fitted number predicts the critical radius from 4.6 to 13 mean free paths within about 1σ, as the fuel is diluted by a third. For small disks (R_c ≈ 2–3) the prediction is 1–3.5% too small: the formula treats the edge only through d, which works less well when the disk is a few mean free paths across. The extrapolation fit shows the same trend.

![fuel threshold](results/fuel_threshold.png)

**Growth in time.** k counts neutrons per generation, but a reactor's power changes per second: n(t) ∝ e^(αt). `growth.py` gives neutrons a speed (2 mean free paths per second, as in the animation) and follows every neutron and its children for 1-second windows. After each window it counts the survivors and resamples them back to 10,000, so α = ln(survivors / 10,000) per second. This is a genuinely time-dependent simulation, separate from power iteration.

| Radius | k (power iteration) | α Monte Carlo (per second) | Transport formula | Diffusion | Doubling or halving time (s) |
|---|---|---|---|---|---|
| 2 | 0.667 | −0.593 ± 0.002 | −0.654 | −0.502 | 1.2 |
| 4 | 0.960 | −0.047 ± 0.001 | −0.045 | −0.044 | 15 |
| 4.5 | 1.003 | 0.001 ± 0.002 | 0.001 | −0.001 | 700 |
| 6 | 1.086 | 0.082 ± 0.001 | 0.082 | 0.078 | 8.5 |
| 10 | 1.177 | 0.152 ± 0.002 | 0.154 | 0.151 | 4.6 |
| ∞ | 1.25 | 0.198 ± 0.001 | 0.2 (exact) | 0.2 (exact) | 3.5 |

- **α changes sign exactly where k = 1.** Both methods find the same critical radius, as they must.
- **Near critical, α ≈ (k − 1)/Λ**, with Λ about 1 s, the time from a neutron's birth to its absorption. Far below critical the disk empties faster than k suggests: at R = 2 many neutrons leak within their first flight, so a generation lasts less time.
- The transport formula (with Σt replaced by Σt + α/v, solved in closed form) predicts α within about 2σ for R ≥ 4, and 2.8σ at R = 3. Diffusion is a little low for R ≥ 4, and both fail at R = 2.

![growth](results/growth.png)

## Interactive visualisation

`docs/index.html` is a single-file browser animation with no installs and no internet needed. Open it in any browser. Each dot is a neutron, coloured by its generation. A **fuel selector** switches between the generic default, U-233, U-235 and Pu-239 (the same mixtures as `compare_fuels.py`), and shows each fuel's η and share of absorptions. A **Same number of fuel atoms as U-235** checkbox switches from equal absorption rate to equal atoms, as in the second comparison. Moving the ν slider switches the selector to Custom. The sliders set the disk radius, ν, the starting number of neutrons and the playback speed. The page also shows a live plot of the neutron count on a log scale and the k it measures from finished generations.

It is an independent JavaScript version of the same physics, so it doubles as a cross-check. Each JavaScript value below is the average of 32 runs of 55 generations, starting from 2,500 neutrons at the centre, with the first 10 generations discarded.

| Radius | JavaScript k | Python k |
|---|---|---|
| ∞ (exact 1.25) | 1.255 ± 0.002 | 1.2499 ± 0.0004 |
| 4 | 0.963 ± 0.001 | 0.960 ± 0.002 |
| 5 | 1.035 ± 0.001 | 1.033 ± 0.002 |
| 8 | 1.147 ± 0.001 | 1.143 ± 0.001 (8 more seeds: 1.1445 ± 0.0005) |

The fuel selector agrees too. At radius 6:

| Fuel | Equal absorption rate: JavaScript | Python | Equal atoms: JavaScript | Python |
|---|---|---|---|---|
| U-233 | 1.201 ± 0.002 | 1.201 | 1.099 ± 0.001 | 1.097 |
| U-235 | 1.086 ± 0.001 | 1.087 | 1.085 ± 0.001 | 1.087 |
| Pu-239 | 1.101 ± 0.001 | 1.101 | 1.317 ± 0.003 | 1.315 |

All ten agree within about 2σ. The largest gaps are R = ∞ (2.1σ) and R = 8 (2.2σ against the 8-seed Python value). At R = 8, Python started from the centre with the same 10 generations skipped gives 1.1453 ± 0.0007. So a trace of the start-up effect may remain in large disks, where the neutrons take longest to spread out, but it is about 0.001.

**Why 10 generations are skipped.** All neutrons start at the centre, where they leak less, so the first generations give k too high (at R = 6, generic fuel, generation 1 averages 1.23 against a settled 1.086). It takes about 10 generations to settle, as in `generations.py`. The animation used to skip only 3, which made Pu-239 at equal atoms read 0.014 too high (3.7σ); skipping 10 removed that. The cost is that the measured k appears after about 12 s instead of 5 s at normal speed. `settling.py` shows the limit: in the largest disks the slider allows (R = 12), a centre start settles 100× only after about 30 generations, and k is still about 0.02 high at generation 10. This is also the likely cause of the small R = 8 excess above.

**The time axis.** The animation's count grows as e^(αt), so its slope can be checked against `growth.py`. This check found a bug: children born during a frame waited for the next frame before moving, which delayed every generation by half a frame on average and made α about 2.5% low (R = 10: 0.148 against 0.152). Now children use the rest of the frame. Each value below is 24 runs, with the slope of the log count fitted from 15 to 60 s:

| Radius | JavaScript α (per second) | Python α |
|---|---|---|
| 6 | 0.081 ± 0.001 | 0.082 ± 0.001 |
| 10 | 0.155 ± 0.001 (0.154 with a 4× longer frame) | 0.152 ± 0.002 |
| ∞ (exact 0.2) | 0.199 ± 0.001 | 0.200 ± 0.0004 |

The frame length no longer matters, and all agree within about 1.6σ. k is unaffected, because it is counted per generation.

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
python compare_fuels.py    # about 40 s
python settling.py         # needs the sweep's CSV, about 25 s
python fuel_threshold.py   # needs the sweep's CSV, about 15 s
python growth.py           # needs the sweep's CSV, about 6 s
```

The sweep prints the table and writes `results/k_vs_radius.csv` and `results/k_vs_radius.png`. The other scripts write `results/extrapolation_fit.png`, `results/k_per_generation.png`, `results/error_vs_n.png` (+ `.csv`), `results/error_check.png`, `results/fuel_comparison.png` (+ `.csv`), `results/settling.png`, `results/fuel_threshold.png` and `results/growth.png`. Every run is seeded, so it reproduces exactly.

## Limitations

- The simulation is 2D ("flatland"), not a real 3D cylinder, so the numbers are not those of a real reactor. The method is the same as in real reactor codes.
- There is one neutron energy group, and scattering is isotropic.
- Error bars use batch means with the c₄ correction. They are 1–2% too small because blocks of 10 generations miss a little of the correlation (see `error_check.py` above).
