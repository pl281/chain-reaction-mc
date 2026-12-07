# Neutron Chain Reaction: Monte Carlo Critical Radius

**▶ [Open the interactive page](https://pl281.github.io/chain-reaction-mc/)**: the 2D and 3D simulations, a reactor fuel assembly, and the references behind them (runs in the browser, no install). The version submitted for the course on 12/7 is the tag [`assignment-10-submitted`](https://github.com/pl281/chain-reaction-mc/tree/assignment-10-submitted).

How big must a disk of fuel be before a neutron chain reaction sustains itself? This project answers that with a Monte Carlo simulation of neutrons in a 2D disk. It checks the code against cases with exact answers, then compares the result with diffusion theory.

![k vs radius](results/k_vs_radius.png)

## Key results

| Question | Answer | Details |
|---|---|---|
| Critical radius of the bare disk (one speed) | **4.484 ± 0.008** mean free paths | [Results](#results) |
| Does the code reproduce exact answers? | Yes: k∞ = 1.2499 ± 0.0004 against 1.25, and every other exact check | [Validation](#validation) |
| How good is diffusion theory? | 20% too large a radius with the flux zero at the edge; within 0.004 in k once an extrapolation distance d = 0.87 is fitted | [Results](#results) |
| Are the error bars honest? | Within 1–2% of the true run-to-run spread | [Results](#results) |
| Which fuel needs the smallest disk? | U-233 at equal absorption rate; Pu-239 (half the radius) at equal atoms. η decides, not ν | [Comparing three fissile fuels](#results) |
| How much does a reflector save? | A 5 cm water ring cuts the fuel needed to 15%; graphite and heavy water need tens of cm | [Reflector materials](#results) |
| What changes when neutrons are born fast? | k∞ drops from 1.25 to 1.133 and the critical disk is 10× wider (44 cm), because neutrons travel about 15 cm while slowing down | [Neutron energy](#neutron-energy-born-fast-then-slow) |
| Does the browser animation agree with Python? | Yes, within about 2σ in every mode checked | [Interactive visualisation](#interactive-visualisation) |
| And in 3D? | A bare sphere of the generic fuel is critical at **4.8727** mean free paths (exact transport). The solver reproduces a published Los Alamos benchmark to six digits, and the 3D animation gives k = 1 at each fuel's critical radius | [3D sphere](#3d-sphere-and-the-fuel-assembly) |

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
- **What the numbers are not.** They are illustrative, not measured nuclear data. Real cross sections change enormously with neutron speed, and the one-group model averages that away. A real reactor is also a lattice of fuel rods in coolant, not a uniform disk. So lengths are given in mean free paths rather than centimetres, and the critical radius is not the size of any real reactor. (The reflector-material and neutron-energy sections, and the animation, need real lengths for water or graphite, so they take one mean free path of this fuel as 1 cm.) What carries over is the method and the physics of the balance between production and leakage.

**Where the idea came from.** It started from a popular animation of a circular chamber, where one ball splits into more balls, generation after generation, until the chamber fills. That is a chain reaction drawn as a picture. This project puts real physics behind the picture: random flight distances, three possible collision outcomes, and leakage through the edge.

**Why it needs a computer.** Each neutron follows a random path: how far it flies, which way it turns, and what happens when it hits a nucleus. Leakage depends on the whole shape of those paths, so there is no exact formula for k in a finite disk. Monte Carlo simulation follows many individual neutrons and averages them. Its result can then be judged against:
- **exact answers** where they exist: no leakage, fission fractions, and radioactive-decay-like survival with fission turned off;
- **one-group diffusion theory**, the standard pencil-and-paper approximation. Its failure near the edge is part of what the project measures.

**Scope and simplifications.**
- The problem is 2D ("flatland"). Neutrons move in a plane, so a disk plays the role of a sphere, and Bessel function J₀ takes the place of the sphere's sin(x)/x.
- The main model has one neutron energy (one speed), with illustrative uranium-fuel cross sections (see *The fuel* above) chosen so that lengths are in mean free paths. `energy.py` adds neutrons that are born fast and slow down, in two groups and with continuous energy (see *Neutron energy* below).
- Most of the project counts per generation (k). Time enters only in `growth.py` and the animation, where neutrons move at 2 mean free paths per second and the population grows as e^(αt).

**What the project delivers.**
- The critical radius from simulation, with honest error bars.
- The diffusion-theory comparison, including a fitted extrapolation distance.
- Checks of how the simulation settles and how its error scales with the number of neutrons.
- A comparison of three fissile fuels (U-233, U-235, Pu-239), at equal absorption rate and at equal atoms. It shows that η, not ν, decides at equal absorption, and that the ranking changes once the fuel's absorption strength counts.
- How fast the simulation settles, predicted from the dominance ratio, and where diffusion theory fails for that.
- The minimum amount of each fuel below which no disk, however large, can sustain a chain reaction.
- The growth rate in time, α, and how it follows from k.
- How much fuel a reflector ring around the disk saves, against two-region diffusion theory, for a generic ring and for water, heavy water, beryllium and graphite.
- Neutrons born fast that slow down before causing fission, with two energy groups and with continuous energy, checked against exact results.
- An interactive browser animation of the chain reaction, with selectors for the fuel, the reflector material and the neutron energy model.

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
| Reflector ring that absorbs everything (`test_black_reflector_is_exactly_a_bare_disk`) | identical to a bare disk of the fuel's radius | identical, generation by generation |
| Each fuel (U-233, U-235, Pu-239), no leakage, both comparisons | k∞ = η × fuel share: 1.382, 1.253, 1.268 (equal absorption rate); 1.287, 1.253, 1.460 (equal atoms) | within 4σ |

## Results

| | Critical radius (mean free paths) |
|---|---|
| Monte Carlo | **4.484 ± 0.008** |
| Diffusion theory, flux zero at the edge (R_c = 2.405/B) | 5.38 |
| Diffusion theory, flux zero at R + d, with fitted d = 0.87 | 4.51 |

The Monte Carlo critical radius comes from a weighted quadratic fit to k at the radii around k = 1 (4.0, 4.4, 4.5, 4.6), with the error propagated from the fit. k(R) curves, so a quadratic is needed: on the exact transport curve a straight line through radii 0.2 apart lands up to 0.006 high, the quadratic under 0.0002. 40 independent replicate sweeps checked it: unbiased (4.4812 against 4.4807 from the averaged k), and the reported error matches the true spread (0.0123 vs 0.0133). An earlier version interpolated between the two bracketing radii. That was nearly unbiased, but it divided by a slope from two noisy points, so its error bar ranged from about 0.01 to 0.03 depending on the noise; it gave 4.47 ± 0.01.

**Why plain diffusion theory is off.** It underestimates k at every radius, and the gap closes as the disk grows. It sets the neutron flux to zero exactly at the edge, which overstates leakage. The real flux reaches zero a short *extrapolation distance* d beyond the edge.

**Measuring d.** `fit_extrapolation.py` fits d to the Monte Carlo k values by weighted least squares. Fitting radii R ≥ 5 gives **d = 0.87 ± 0.02 mean free paths**. Fitting all radii or only R ≥ 8 gives 0.78–0.88. With that one fitted number, diffusion theory matches Monte Carlo to within about 0.004 in k over the whole range R = 2–20. The residuals show a slight trend (small disks a little above the fit, R = 8–12 a little below), so d is not perfectly constant, but the effect is small.

*Correction:* an earlier version said diffusion theory overshoots at R = 2 by 5σ. That ignored the uncertainty in the fitted d, which the prediction at R = 2 is very sensitive to. Including it, the old discrepancy was only about 2σ, and with the improved error bars it is now within 1σ.

![extrapolation fit](results/extrapolation_fit.png)

**How k settles.** `generations.py` runs 200 generations at R = 5 from two very different starting points: every neutron at the centre, or neutrons spread uniformly. Both settle within about 5–10 generations and agree afterwards (1.0341 vs 1.0345). Discarding 20 generations is therefore a safe margin. Measured precisely over 200 independent runs, consecutive generations are only weakly correlated (lag-1 correlation 0.03, nothing at longer lags). The 0.19 that `generations.py` prints for a single 180-generation run is mostly noise.

![k per generation](results/k_per_generation.png)

**How fast it settles: the dominance ratio.** Power iteration is a repeated multiplication. Any start is the settled shape plus extra shapes (modes), and each generation every extra shape shrinks by its k relative to the settled one. The slowest of them, with one ring where the flux changes sign, sets the pace: the factor k(mode 2) / k(mode 1), called the **dominance ratio**. `settling.py` starts 40 runs at each radius with every neutron at the centre and tracks the mean squared distance of the neutrons from the centre, which is far less noisy than k. Its distance from the settled value shrinks by a constant factor each generation, measured by a straight-line fit on a log scale (errors by jackknife over runs, recomputing the settled value in each jackknife sample so its noise counts too).

| Radius | Measured ratio | Diffusion (d = 0.87) | Exact 2D transport formula (d = 0.76) | Generations to shrink 100× |
|---|---|---|---|---|
| 3 | 0.478 ± 0.031 | 0.418 | 0.499 | 6 |
| 5 | 0.604 ± 0.019 | 0.575 | 0.616 | 9 |
| 8 | 0.741 ± 0.008 | 0.736 | 0.751 | 15 |
| 12 | 0.859 ± 0.005 | 0.849 | 0.853 | 30 |

- **Big disks settle slowly.** The extra shapes leak almost as little as the settled one, so the ratio approaches 1. At R = 12 it takes 30 generations to shrink a start-up error 100×, against 6 at R = 3.
- **Diffusion theory gets the ratio wrong in small disks** (0.418 against 0.478 at R = 3), because the second shape bends sharply and diffusion is only valid for gentle curvature. The exact one-speed 2D transport formula, k = νΣf / (Σt√(1 + (B/Σt)²) − Σs), is valid for any curvature B. With its own extrapolation distance fitted to the radius sweep (0.76), it matches within 1.3σ at every radius, while diffusion is 2σ off at R = 3 and R = 12. Diffusion is its small-B limit (a test checks that).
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
| U-233 | 2.50 | 0.921 | 2.30 | 1.382 | **3.449 ± 0.005** | 3.48 | 0.72 |
| U-235 | 2.44 | 0.856 | 2.09 | 1.253 | **4.436 ± 0.008** | 4.48 | 1.00 |
| Pu-239 | 2.88 | 0.734 | 2.11 | 1.268 | **4.307 ± 0.015** | 4.33 | 0.63 |

U-233 goes critical in the smallest disk. Pu-239 releases the most neutrons per fission (2.88), but it captures 27% of the neutrons it absorbs without splitting, so its η is only a little above U-235's. Ranking by ν would give the wrong order: **η decides, not ν**.

*2. Equal atoms (η plus how strongly the fuel absorbs).* The same number of fuel atoms as the U-235 mixture. Now the fuel absorbs in proportion to its absorption cross section σa = σf + σc: 577 barns for U-233, 684 for U-235 and 1019 for Pu-239. That changes two things:
- **The fuel's share of absorptions.** A stronger absorber wins more neutrons from the rest of the mixture, which raises k∞.
- **The mean free path.** More absorption means neutrons travel less far, so a disk of the same size leaks less.

| Fuel | Fuel's share of absorptions | Mean free path (U-235 = 1) | k∞ (exact) | Critical radius, Monte Carlo | Diffusion | Critical fuel (U-235 = 1) |
|---|---|---|---|---|---|---|
| U-233 | 0.558 | 1.04 | 1.287 | **4.453 ± 0.018** | 4.48 | 0.99 |
| U-235 | 0.600 | 1.00 | 1.253 | **4.473 ± 0.013** | 4.48 | 1.00 |
| Pu-239 | 0.691 | 0.89 | 1.460 | **2.505 ± 0.006** | 2.52 | 0.31 |

**The ranking changes.** With equal atoms, Pu-239 needs a disk only about half the radius of the others, because its large σa beats both other fuels on both effects. U-233 drops from best to level with U-235. Its higher η gives it a higher k∞, but it absorbs less strongly, so its neutrons travel further and more leak. The two effects cancel almost exactly at the critical size: the U-233 and U-235 curves cross close to k = 1.

**What to take from it:** whether one fuel beats another depends on what is held fixed. The isotope's own neutron economy (η) is only part of the story; how strongly it absorbs also sets how far neutrons travel and how many leak.

**Critical fuel** is the number of fuel atoms in a critical disk, atom density × πR_c², relative to U-235: the 2D version of a critical mass (±0.01). At equal absorption rate, Pu-239 needs a disk almost as large as U-235's but only 0.63 of the atoms, because each Pu-239 atom absorbs 1.5× as strongly, so fewer of them give the same absorption rate. At equal atoms, a Pu-239 disk holds less than a third of the fuel of a U-235 disk.

Notes:
- The U-235 mixture is identical in both ways, so its two critical radii (4.436 ± 0.008 and 4.473 ± 0.013) come from independent runs of the same thing. They differ by 2.4σ. That is unusual (about 1 in 50) but the k values behind it differ by 2.4σ at R = 4.4 and about 1σ elsewhere, all in the same direction, which is how chance looks; the mixtures are identical by construction. The default material is slightly different (ν = 2.5, Σf = 0.2) and gives 4.484.
- In equal-atoms mode the diffusion column uses each mixture's own extrapolation distance, 0.87 of its own mean free paths.
- A test checks that each fuel's simulated k∞ matches η × the fuel's share, in both ways.
- This compares isotopes in a one-group model, not real reactors. Real cross sections depend strongly on neutron energy, and in a real core most of the distance a neutron travels is covered while it slows down in the moderator.

![fuel comparison](results/fuel_comparison.png)

**How little fuel still works: the threshold.** `fuel_threshold.py` dilutes each fuel (equal-atoms mode, scattering and other absorbers unchanged). With fewer fuel atoms, the fuel wins a smaller share of absorptions, so k∞ = η × share falls. Where it reaches 1, the critical radius grows without limit: below that amount no disk of any size is critical. The threshold is where the fuel absorbs 1/(η − 1) times as much as everything else: **0.61** of the reference atoms for U-233 and for U-235, and **0.40** for Pu-239.

The script predicts the critical radius with the exact transport formula, its extrapolation distance fitted once to the default sweep, then measures it by Monte Carlo at three radii around the prediction. Near the threshold the disks are large, so more generations are discarded there, enough to shrink the start-up error 1000× at the predicted dominance ratio.

| Fuel amount (× threshold) | Critical radius, predicted | Monte Carlo, U-235 | Difference (including d's error) |
|---|---|---|---|
| 1.1 | 13.11 | 13.15 ± 0.19 | 0.2σ |
| 1.2 | 8.92 | 8.88 ± 0.05 | −0.8σ |
| 1.35 | 6.44 | 6.42 ± 0.03 | −0.4σ |
| 1.6 | 4.61 | 4.61 ± 0.02 | 0.2σ |
| 2 | 3.27 | 3.30 ± 0.009 | 1.6σ |
| 3 | 1.94 | 2.00 ± 0.004 | 3.3σ |

- U-233 and Pu-239 behave the same (the script prints all 18 rows). Measured from each fuel's own threshold, the critical radius is nearly the same curve for all three.
- One fitted number predicts the critical radius from 3.3 to 13 mean free paths within 1.6σ (15 rows), as the fuel is diluted by a third. The σ includes the fitted d's own error, ±0.021 (scaled up because the fit's χ²/dof is 1.6), since the prediction moves one-for-one with d.
- For the smallest disks (R_c ≈ 2) the prediction is 3% too small, 3.2–3.6σ. The formula treats the edge only through d, which works less well when the disk is a few mean free paths across. Fitting d to other radius ranges gives 0.705–0.764, a systematic spread as large as this gap, so d is not quite a constant. The extrapolation fit shows the same trend.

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
- The transport formula (with Σt replaced by Σt + α/v, solved in closed form) predicts α within 1.5σ for every R ≥ 3, counting the fitted d's error, which matters most in small disks. Diffusion is a little low for R ≥ 4, and both fail at R = 2 (transport 3.5σ).

![growth](results/growth.png)

**A reflector ring.** Real cores are surrounded by a reflector, a layer of material such as water or graphite that scatters neutrons but hardly absorbs them. Some neutrons that would have leaked are scattered back into the fuel, so less fuel is needed. `reflector.py` surrounds the fuel disk (default material) with a ring of water-like material (`REFLECTOR` in `chain_mc.py`: 98% of collisions scatter, 2% absorb, no fission). For each ring thickness it finds the critical fuel radius by Monte Carlo (five radii around the prediction, same quadratic fit) and by two-region diffusion theory.

- **How the simulation handles two materials.** This generic reflector has the same total cross section as the fuel, so a neutron's flight is the same whichever region it crosses; only what happens at the collision point depends on where that point is. (Materials with a different cross section use delta tracking, below; with equal cross sections it reduces to exactly this, with the same random numbers.) A test checks the region logic exactly: a ring that absorbs every neutron colliding in it must give exactly the bare disk, because those neutrons are lost just as leaking ones are, and with the same random numbers the generations come out identical.
- **Two-region diffusion theory.** In the fuel the flux is J₀(Br); in the reflector there is no source, so it is a combination of the modified Bessel functions I₀(κr) and K₀(κr) with κ² = Σa/D, set to zero at the outer edge plus d = 0.87. Flux and current must match at the boundary, which fixes k (`reflected_diffusion_k`).

| Reflector thickness | Critical fuel radius, Monte Carlo | Diffusion | Savings | Fuel needed (bare = 1) |
|---|---|---|---|---|
| 0 | 4.456 ± 0.014 | 4.507 | — | 1 |
| 0.5 | 4.094 ± 0.014 | 4.172 | 0.39 | 0.83 |
| 1 | 3.754 ± 0.010 | 3.868 | 0.73 | 0.70 |
| 2 | 3.341 ± 0.007 | 3.450 | 1.14 | 0.56 |
| 4 | 2.954 ± 0.011 | 3.045 | 1.53 | 0.43 |
| 8 | 2.726 ± 0.008 | 2.812 | 1.76 | 0.37 |

Savings and fuel needed are relative to the main sweep's bare value, 4.484 ± 0.008; the T = 0 row is an independent check of it (1.7σ low; a rerun with other seeds gave 4.482 ± 0.016). The script also runs T = 3 and 6.

- **A ring 8 mean free paths thick cuts the fuel needed to 37%.** Most of the gain comes from the first 2 mean free paths. The reflector absorbs so little that neutrons wander about 5 mean free paths in it (1/κ) before being absorbed, so thicker rings keep helping, more slowly.
- **Diffusion theory gets the trend but puts the critical radius 0.08–0.11 too large** (about 3%), against 0.02–0.05 for the bare disk. So it overestimates the fuel needed by about 5%. To find out whether this is a fault of the simulation or of diffusion, a much larger core was tested (a more dilute fuel, k∞ = 1.0625, bare critical radius 9.9). There diffusion agrees with Monte Carlo to 0.3% with a 4-mean-free-path reflector, within the error bar. So the gap is diffusion's: near the boundary between two very different materials, and in a fuel disk only about 3 mean free paths across, the neutrons' directions are far from the nearly even spread diffusion assumes.

![reflector](results/reflector.png)

**Reflector materials.** `reflector_materials.py` compares rings of water, heavy water, beryllium and graphite with the generic ring. Each real material keeps its thermal diffusion coefficient D and diffusion length L (`moderator` in `chain_mc.py`; L from a standard table of moderator properties, D typical textbook values), taking the fuel's mean free path as 1 cm. In 2D, D = 1/(2Σt), so the ring gets Σt = 1/(2D) and Σa = D/L², and diffusion theory of the ring is that of the real material.

| Material | D (cm) | L (cm) | Σt (per cm) | Absorbed per collision |
|---|---|---|---|---|
| Generic | 0.5 | 5.0 | 1.0 | 2% |
| Water | 0.16 | 2.85 | 3.13 | 0.63% |
| Heavy water | 0.87 | 116 | 0.57 | 0.011% |
| Beryllium | 0.50 | 20.8 | 1.0 | 0.12% |
| Graphite | 0.84 | 54 | 0.60 | 0.048% |

- **Delta tracking.** A ring with its own Σt changes how far neutrons fly, so the shortcut above no longer works. Instead every flight is drawn with the larger Σt of the two regions, and a collision in a region with a smaller Σt is real with probability Σt/Σmax; otherwise it is virtual and the neutron flies on unchanged. That is exact (the flight to the next real collision has the right distribution in each region) and still needs no tracing across the boundary. A test checks it: a zero-width ring with three times the fuel's Σt makes two thirds of the fuel's collisions virtual, and k must not change. Two-region diffusion now uses each region's own D.

Critical fuel radius in cm, Monte Carlo (diffusion in brackets); bare disk 4.484:

| Ring (cm) | Generic | Water | Heavy water | Beryllium | Graphite |
|---|---|---|---|---|---|
| 1 | 3.789 (3.868) | 2.629 (2.638) | 4.068 (4.200) | 3.715 (3.821) | 4.053 (4.180) |
| 2 | 3.362 (3.450) | 2.077 (2.097) | 3.766 (3.897) | 3.274 (3.345) | 3.723 (3.867) |
| 5 | 2.851 (2.947) | 1.746 (1.770) | 3.176 (3.335) | 2.596 (2.659) | 3.169 (3.296) |
| 10 | 2.704 (2.781) | 1.726 (1.731) | 2.795 (2.899) | 2.201 (2.261) | 2.756 (2.862) |
| 20 | 2.679 (2.755) | 1.706 (1.730) | 2.440 (2.538) | 1.950 (2.012) | 2.429 (2.513) |
| 40 | 2.690 (2.754) | 1.723 (1.730) | 2.190 (2.268) | 1.864 (1.904) | 2.197 (2.271) |

Monte Carlo errors are 0.004–0.015.

- **Water works fastest.** A 2 cm ring cuts the fuel needed to 21% of the bare disk, and 5 cm to 15%. Thicker water adds nothing: with L = 2.85 cm, a neutron that wanders further is absorbed before it can come back.
- **Heavy water and graphite start weak and keep improving.** Their mean free path is 1.7 cm, so a thin ring hardly scatters, but they absorb so little (L = 54 and 116 cm) that the critical radius is still falling at 40 cm. Beryllium sits in between.
- **This ranking belongs to this small, very absorbing core.** The fuel disk is only 2–4 cm in radius and absorbs 40% of collisions, so a reflector must send neutrons back quickly. In a real reactor core metres across, graphite and heavy water are the better reflectors, and water also slows fast neutrons, which one speed cannot show.
- **Diffusion theory is within 0.3–5%**, best for water and worst for heavy water and graphite, where it puts the radius 0.07–0.16 cm too large. That is the same boundary effect as for the generic ring.

![reflector materials](results/reflector_materials.png)

## Neutron energy: born fast, then slow

Everything above uses one speed. Real fission neutrons are born at about 2 MeV, slow down by bouncing off light nuclei (here hydrogen), and cause most fissions only once slow. `energy.py` adds that in front of the same fuel. A neutron that has slowed below 0.625 eV (the usual thermal cut-off) behaves exactly like the one-speed default fuel, so the one-speed model is this reactor with the slowing down removed. Lengths are in cm, taking the fuel's thermal mean free path as 1 cm. Times are real: a slow neutron moves at 2200 m/s.

- **Continuous slowing down** (`SlowingDown`). Each neutron carries an energy, drawn from a fission spectrum (Maxwellian, mean 2 MeV). Each collision with hydrogen is elastic and isotropic in the centre-of-mass frame, using exact 2D kinematics: the energy falls to E(1 + cos φ)/2 and the neutron turns by φ/2. Above 0.625 eV the cross sections depend on energy:
  - Scattering: hydrogen at water's density, flat below about 10 keV (1.365 per cm) and falling at MeV energies (4.25 b at 1 MeV, within 7% of the standard fit 4.83/√E − 0.578 b). So a neutron just born flies about 11 cm between collisions, and a slow one 1 cm.
  - Absorption: the thermal values scaled by the 1/v law.
  - Three capture resonances at the energies of U-238's lowest (6.67, 20.9 and 36.7 eV), with an illustrative width (0.1 eV) and height (25 per cm).
- **Two groups** (`TwoGroup`): fast and slow. Its fast-group constants are collapsed from the continuous model, so both describe the same reactor. The reaction rates per cm of fast path are counted, which gives the same k∞ exactly. The fast-group cross section is set so that a fast neutron slows down at the same mean squared distance from its birth as in the continuous model, the textbook way to use a measured Fermi age.

Checks (`energy_models.py`; the tests check the first, third, fourth and sixth):

| Check | Monte Carlo | Exact or formula |
|---|---|---|
| ln E lost per collision, hydrogen | 1.3863 ± 0.0018 | 2 ln 2 = 1.3863 (3D: 1) |
| ln E lost per collision, A = 12 (carbon) | 0.1603 ± 0.0001 | 2 ln(13/12) = 0.1601 (3D: 0.158) |
| Mean cosine of hydrogen's deflection | 0.6367 | 2/π = 0.6366 |
| k with no leakage, two groups | 1.1327 ± 0.0015 | 1.1330, the two-group formula |
| k with no leakage, continuous | 1.1333 ± 0.0016 | the same reactor: 1.1330 |
| Probability of reaching thermal | 0.8344 ± 0.0006 | 0.828, narrow-resonance approximation |

- **2D slows neutrons faster per collision.** In 3D the collision angle is uniform in cos φ, which gives the textbook ξ = 1 for hydrogen. In 2D φ itself is uniform, and averaging gives ξ = 2 ln((A + 1)/A), 1.39 for hydrogen. About 11 collisions take a neutron from 2 MeV to thermal.
- The narrow-resonance formula assumes the steady 1/E spectrum of slowing down, so agreement to 0.7% is as expected for an approximation.

What slowing down changes:
- **k∞ drops from 1.25 to 1.133.** 13% of neutrons are captured while slowing down, mostly in the resonances; 3.6% cause a fission while still fast.
- **Neutrons travel 14.9 cm (rms) while slowing down** (Fermi age τ = ⟨r²⟩/4 = 55.9 cm²), against a slow neutron's diffusion length of 1.1 cm. That distance, not the 1 cm mean free path, sets how many leak. Real water's age is about 27–31 cm² in 3D, where ⟨r²⟩ = 6τ, so a rms distance of about 13 cm: similar.
- **The critical disk is 10× wider**: 44.2 ± 0.3 cm with continuous energy and 44.7 ± 0.2 cm with two groups, against 4.48 cm with one speed. That is 100× more fuel. One speed underestimates the size of a reactor badly, because it leaves out the distance covered while slowing down.
- **Neutrons spend 92% of their life slow.** Slowing down takes 0.8 µs; the mean life from birth to absorption is 10.3 µs (11.4 µs for a neutron that is slow all its life).

| Radius (cm) | Continuous | Two groups | Difference |
|---|---|---|---|
| 10 | 0.3959 ± 0.0004 | 0.4541 ± 0.0010 | −15% |
| 20 | 0.7415 ± 0.0009 | 0.7475 ± 0.0015 | −0.8% (−3.4σ) |
| 30 | 0.8978 ± 0.0018 | 0.8975 ± 0.0017 | 0.1σ |
| 44 | 0.9996 ± 0.0023 | 0.9957 ± 0.0013 | 1.5σ |
| 48 | 1.0167 ± 0.0017 | 1.0171 ± 0.0016 | −0.2σ |
| 70 | 1.0717 ± 0.0014 | 1.0726 ± 0.0014 | −0.4σ |
| 100 | 1.0998 ± 0.0017 | 1.1000 ± 0.0015 | −0.1σ |

- **Two groups are good near critical and fail in small disks.** From 30 cm up the two models agree: the differences have mixed signs and are mostly under 2σ, the largest 2.9σ at 56 cm out of nine radii (all twelve are in `results/energy_models.csv`). Below, two groups overestimate k: by 15% at 10 cm, and by 0.7% at 20 cm (rechecked with 6 independent runs of each: 6σ). Two groups match only the mean squared slowing-down distance. The real distribution has a long tail from neutrons that fly 11 cm at a time while still at MeV energies, and in a small disk that tail leaks.
- **The two-group transport formula** (like `transport_k`, with each group's collision factor) needs a fitted extrapolation distance too: 4.47 ± 0.06 cm, which is 0.70 fast mean free paths, close to the one-speed 0.76. It then gives a critical radius of 44.8 cm, against 44.7 ± 0.2 by two-group Monte Carlo. As for one speed, one extrapolation distance cannot fit the smallest disk, so the fit uses R ≥ 20.

![energy models](results/energy_models.png)

## Interactive visualisation

The [interactive page](https://pl281.github.io/chain-reaction-mc/) (`docs/index.html`) has four tabs: the 2D simulation, the 3D simulation, how a reactor works (with a fuel-assembly simulation), and references. Each simulation is its own single file in `docs/` and also opens on its own. `docs/2d.html` is the 2D animation, with no installs and no internet needed. Open it in any browser. Each dot is a neutron, coloured by its generation. A **fuel selector** switches between the generic default, U-233, U-235 and Pu-239 (the same mixtures as `compare_fuels.py`), and shows each fuel's η and share of absorptions. A **Same number of fuel atoms as U-235** checkbox switches from equal absorption rate to equal atoms, as in the second comparison. Moving the ν slider switches the selector to Custom. A **reflector material** selector picks the ring's material, and a **neutron energy** selector switches between one speed, two groups and continuous slowing down (big dots are fast neutrons). The sliders set the fuel disk radius, the thickness of a reflector ring around it, ν, the starting number of neutrons and the playback speed. Lengths are in cm, taking the fuel's mean free path as 1 cm, as in the Python scripts. The page also shows a live plot of the neutron count on a log scale and the k it measures from finished generations.

It is an independent JavaScript version of the same physics, so it doubles as a cross-check. Each JavaScript value below is the average of 32 runs starting from 2,500 neutrons at the centre, keeping 45 generations after the discarded ones (10 at R ≤ 5, 17 at R = 8, 11–15 at R = 6 depending on the fuel; see below).

| Radius | JavaScript k | Python k |
|---|---|---|
| ∞ (exact 1.25) | 1.2496 ± 0.0022 | 1.2499 ± 0.0004 |
| 4 | 0.9591 ± 0.0019 | 0.960 ± 0.002 |
| 5 | 1.0326 ± 0.0007 | 1.033 ± 0.002 |
| 8 | 1.1452 ± 0.0013 | 1.1445 ± 0.0005 (9 seeds) |

The fuel selector agrees too. At radius 6:

| Fuel | Equal absorption rate: JavaScript | Python | Equal atoms: JavaScript | Python |
|---|---|---|---|---|
| U-233 | 1.2014 ± 0.0023 | 1.201 | 1.0955 ± 0.0007 | 1.097 |
| U-235 | 1.0885 ± 0.0009 | 1.087 | 1.0879 ± 0.0008 | 1.087 |
| Pu-239 | 1.1004 ± 0.0010 | 1.101 | 1.3142 ± 0.0041 | 1.315 |

All ten agree within about 2σ of the JavaScript error alone; the Python values carry errors of 0.001–0.002 too. An earlier version of this table, with a fixed 10 generations discarded, had R = ∞ at 1.255 (a 2σ fluctuation, gone on rerun) and R = 8 at 1.147, 2.2σ high: the start-up effect described next.

**How many generations are skipped.** All neutrons start at the centre, where they leak less, so the first generations give k too high (at R = 6, generic fuel, generation 1 averages 1.23 against a settled 1.086). The animation used to skip only 3, which made Pu-239 at equal atoms read 0.014 too high (3.7σ); a fixed 10 removed that. `settling.py` then showed that a fixed number cannot suit every radius: a big disk settles slowly, and at R = 12 k is still about 0.02 high at generation 10. The animation now discards enough generations to shrink the start-up error 100× at its dominance ratio, from the exact transport formula: 10 up to R = 5, 12 at R = 6, 17 at R = 8, 29 at R = 12. At R = 12, 24 runs of 45 kept generations give 1.1982 ± 0.0016 against Python's 1.1965 ± 0.0021; with the old fixed 10 they gave 1.2024 ± 0.0024. Averaging over many generations dilutes the bias, so the bigger gain is in the first readings. The cost is a later first reading in big disks (about 35 s at normal speed at R = 12). The tables above use this rule.

**Small starting populations.** With few neutrons (the default start is 10), the first generations hold only a handful, whose ratios are mostly 0 or 2–3, and a run that dies out stops right after its low ones. Averaging those made the live k read low: 1,500 runs at R = 4.5 from 10 neutrons showed 0.913 on average, against a true 1.003, and called near-critical disks subcritical. The measured k now uses only generations of at least 200 neutrons. At R = 6 from 10 neutrons it shows 1.0868 ± 0.0024 (true 1.086). Near critical, most small runs die out before reaching 200, and the page says "too few neutrons to measure" instead of showing a biased number; the few that grow show 1.02 ± 0.02 at R = 4.5. From 2,500 neutrons nothing changes.

**The time axis.** The animation's count grows as e^(αt), so its slope can be checked against `growth.py`. This check found a bug: children born during a frame waited for the next frame before moving, which delayed every generation by half a frame on average and made α about 2.5% low (R = 10: 0.148 against 0.152). Now children use the rest of the frame. Each value below is 24 runs, with the slope of the log count fitted from 15 to 60 s:

| Radius | JavaScript α (per second) | Python α |
|---|---|---|
| 6 | 0.081 ± 0.001 | 0.082 ± 0.001 |
| 10 | 0.155 ± 0.001 (0.154 with a 4× longer frame) | 0.152 ± 0.002 |
| ∞ (exact 0.2) | 0.199 ± 0.001 | 0.200 ± 0.0004 |

The frame length no longer matters, and all agree within about 1.6σ. k is unaffected, because it is counted per generation.

**The reflector ring.** The ring is drawn in blue around the fuel. The generic material is that of `reflector.py` (same total cross section as the fuel, 98% of its collisions scatter and 2% absorb, no fission); the others are those of `reflector_materials.py`, with the same delta tracking. Each collision is decided by where it happens, and a neutron leaks only past the ring's outer edge. The generations discarded are set by the outer radius (fuel + ring), a shortcut that the checks below show is enough. Starting from 2,500 neutrons at the centre:

| Fuel radius | Ring | JavaScript k | Python k |
|---|---|---|---|
| 6 | none | 1.0856 ± 0.0013 | 1.0864 |
| 3 | 2 | 0.9670 ± 0.0014 | 0.9662 ± 0.0006 |
| 3 | 6 | 1.0199 ± 0.0009 | 1.0189 ± 0.0004 |
| 6 | 4 | 1.1480 ± 0.0015 (1.1482 ± 0.0022 discarding 60 generations) | 1.1479 ± 0.0004 |

All agree within about 1.1σ. The 3 + 6 case also shows the reflector's point: a fuel disk of radius 3 alone has k ≈ 0.85, but with the ring it is supercritical. The page's diffusion-theory k is for a bare disk, so it shows a dash when the ring is on.

The other materials, at the critical fuel radius `reflector_materials.py` found (so k should be 1), 16 runs each:

| Ring | Fuel radius (cm) | JavaScript k |
|---|---|---|
| Water, 5 cm | 1.746 | 0.9996 ± 0.0018 |
| Heavy water, 20 cm | 2.44 | 0.9981 ± 0.0017 |
| Beryllium, 20 cm | 1.95 | 0.9995 ± 0.0013 |

**Neutron energy in the animation.** Two groups and continuous slowing down use the same physics as `energy.py`, with the two-group constants from its collapse. These models use the generic fuel with no ring, so those controls are disabled, and the radius slider runs from 10 to 100 cm. The generations discarded come from the two-group formula's dominance ratio. Real fast neutrons move up to 9,000× faster than slow ones, too fast to watch, so the display speed is the real speed ratio to the power 1/3 (a 2 MeV neutron is shown about 20× faster than a slow one). That compresses the time axis but not k, which is counted per generation. Each JavaScript value is 16 runs from 2,500 neutrons:

| Model, radius | JavaScript k | Python k |
|---|---|---|
| Continuous, 40 cm | 0.9811 ± 0.0013 | 0.9793 ± 0.0013 |
| Continuous, 48 cm | 1.0184 ± 0.0009 | 1.0167 ± 0.0017 |
| Continuous, 70 cm | 1.0731 ± 0.0010 | 1.0717 ± 0.0014 |
| Two groups, 70 cm | 1.0703 ± 0.0013 | 1.0726 ± 0.0014 |

All within 1.2σ (two groups at 40 and 48 cm, 12 runs: 0.9746 and 1.0158 against 0.9744 and 1.0171). The first version read 1.053 at 40 cm with continuous energy. It turned each neutron by φ/2 with φ between 0 and 2π, so a glancing collision (φ near 2π, almost no energy lost) sent the neutron almost straight back. The deflection must be between −90° and 90° (φ between −π and π), as in Python, whose test checks the mean cosine 2/π.

With ν = 0 there is no fission, and in a very large disk the count follows N₀·e^(−Σa·v·t), which is the decay law.

The animation moves neutrons continuously in time rather than generation by generation. Above 2,500 dots it removes random neutrons and makes the survivors count for more (Russian roulette), so the true count and k stay unbiased.

### 3D sphere and the fuel assembly

**3D sphere (`docs/3d.html`).** The same one-speed Monte Carlo in a sphere: every flight leaves in a random direction in space (cos θ uniform in [−1, 1]), and the dots carry short trails whose corners are collisions. Drag to turn the sphere. Its check is exact transport theory. `sphere_transport.py` solves the one-speed Peierls integral equation for a bare sphere, integrating the E₁ kernel exactly over each of N shells, and finds the radius where k = 1. Against the published benchmark Ua-1-0-SP (Sood, Forster and Parsons, LA-13511, 1999: c = 1.30, critical at 2.4248249802 mean free paths) it gives 2.424786, 2.424814 and 2.424822 with 200, 400 and 800 shells, and the flux at r/rc = 0.25, 0.5, 0.75 and 1 within 2 × 10⁻⁵ of the published values; a test checks both. The exact critical radii it gives, in mean free paths:

| Fuel | 3D sphere (exact) | 2D disk (Monte Carlo) |
|---|---|---|
| Generic | 4.8727 | 4.484 ± 0.008 |
| U-233 | 3.7612 | |
| U-235 | 4.8419 | |
| Pu-239 | 4.6788 | |

At these radii the page's Monte Carlo gives k = 0.999 ± 0.002, 0.9996 ± 0.0016, 0.9989 ± 0.0020 and 0.9994 ± 0.0024 (320 generations of 2,500 neutrons), and for the benchmark 0.9996 ± 0.0007 (four runs of 900 generations). In an endless medium it matches k∞ within 2σ. A sphere needs a larger radius than a disk, because a neutron in 3D has more directions in which to escape.

**Fuel assembly (`docs/reactor.html`).** A top view of one 17 × 17 pressurized water reactor assembly with the real rod pitch (1.26 cm), rod radius (0.475 cm) and 24 guide tubes, from the CASL VERA benchmark specification. Neutrons are born at about 2 MeV, lose energy in collisions with hydrogen (the same kinematics as `energy.py`), meet three U-238 capture resonances, and cause fission as thermal neutrons. Control rods and dissolved boron can be added. The edges reflect, standing for identical neighbors, so k is the lattice's k∞. Delta tracking moves neutrons through rods and water. The cross sections are roughly those of 3% enriched UO₂ and room-temperature water. The model is illustrative rather than a design calculation: three resonances stand in for thousands, and fast fission is left out. Its check is internal: the four-factor product η f p from the tallied fates matches the k measured from generations (rods out 1.470 vs 1.454 ± 0.008; rods in 1.020 vs 1.020 ± 0.002; 1000 ppm boron 1.286 vs 1.283 ± 0.004). One finding along the way: tallying fates as they happen reads k about 3% low while the population grows, because short-lived neutrons (resonance captures) are over-represented. The page therefore tallies by generation and weights each generation equally.

## How to run

You need Python 3.10+ with numpy, scipy, matplotlib and pytest:

```
pip install numpy scipy matplotlib pytest
python -m pytest -q        # validation, about 8 s
python sweep_radius.py     # main result, about 4 s
python fit_extrapolation.py  # needs the sweep's CSV, under 1 s
python generations.py      # about 5 s
python error_vs_n.py       # about 50 s
python error_check.py      # about 3 min
python compare_fuels.py    # about 40 s
python settling.py         # needs the sweep's CSV, about 25 s
python fuel_threshold.py   # needs the sweep's CSV, about 15 s
python growth.py           # needs the sweep's CSV, about 6 s
python reflector.py        # needs the sweep's CSV, about 25 s
python reflector_materials.py  # about 2 min, uses all cores
python energy_models.py    # needs the sweep's CSV, about 40 s
python sphere_transport.py # 3D exact transport and the benchmark, about 1.5 min
```

The sweep prints the table and writes `results/k_vs_radius.csv` and `results/k_vs_radius.png`. The other scripts write `results/extrapolation_fit.png`, `results/k_per_generation.png`, `results/error_vs_n.png` (+ `.csv`), `results/error_check.png`, `results/fuel_comparison.png` (+ `.csv`), `results/settling.png`, `results/fuel_threshold.png`, `results/growth.png`, `results/reflector.png` (+ `.csv`), `results/reflector_materials.png` (+ `.csv`) and `results/energy_models.png` (+ `.csv`). Every run is seeded, so it reproduces exactly: a fresh clone in a new virtual environment (numpy 2.5, scipy 1.18, matplotlib 3.11) regenerated every CSV in `results/` byte for byte, and the tests pass (checked 2026-12-07).

## Quality check: what could skew the data

After the animation bugs above, the whole project was audited for anything that could bias a number or make an error bar dishonest. Each suspect was measured before anything was changed.

Fixed (each changed a result or an error bar):
- **Critical radius estimator** (`sweep_radius.critical_radius`): now a local weighted quadratic fit, tested for bias on the exact transport curve and for honest errors on 40 replicate sweeps (see Results). The main value moved from 4.47 ± 0.01 to 4.484 ± 0.008, and the fuel tables by 0.01 at most. A straight line, tried first, would have added a curvature bias of up to 0.006 in the fuel tables, about 1σ. It now also refuses radii that do not bracket k = 1, where it used to wrap around to the last radius silently.
- **Significance figures that ignored the fitted d's error** (`fuel_threshold.py`, `growth.py`): including it turned "13σ" and "3.8σ" in the threshold table into 3.3σ and 1.6σ, and "2.8σ" in the growth table into 0.8σ. `settling.transport_d` now returns d's error, scaled by √(χ²/dof).
- **Settling error bars** (`settling.py`): the jackknife kept the settled value from all runs, so its noise was not counted. At R = 12 the error grew from 0.003 to 0.005.
- **The animation**: generations discarded now scale with radius; children move in the frame they are born; k ignores generations of fewer than 200 neutrons.

Checked and negligible:
- The log of a noisy count in `growth.py`: bias about 0.0001 per second, against errors of 0.001–0.002.
- Start-up of `growth.py` at R = 20 (0.0002) and of the main sweep at R = 20 (below its error bar, see Results).
- Random seeds: no two results that are compared share seeds.
- Russian roulette in the animation: no bias in k (R = ∞ agrees with the exact 1.25).
- Units across fuel mixtures (cross sections, d scaled by each mixture's mean free path) agree between Python and JavaScript.

Not changed:
- `fit_extrapolation.py` quotes d = 0.87 ± 0.02 without scaling by √(χ²/dof) = 1.3; scaled, it is ±0.022, so the quoted value stands. The spread across fit ranges (0.78–0.88) is larger and is stated with it.
- The animation's live error bar is the plain std/√n; consecutive generations are almost uncorrelated (0.03), so this matters little.

## Limitations

- The simulation is 2D ("flatland"), not a real 3D cylinder, so the numbers are not those of a real reactor. The method is the same as in real reactor codes.
- The main model has one neutron energy, and its scattering is isotropic. The energy models (`energy.py`) slow neutrons down with hydrogen only (no oxygen, and no scattering off the fuel), treat all slow neutrons as one speed (no Maxwellian spread or thermal upscattering), use a Maxwellian fission spectrum, and have three illustrative resonances rather than real resonance data. They have no reflector.
- Reflector materials are one-speed: a real reflector also slows fast neutrons. Each keeps its real thermal D and L, with the fuel's mean free path taken as 1 cm, which is an assumption about the fuel's density.
- Error bars use batch means with the c₄ correction. They are 1–2% too small because blocks of 10 generations miss a little of the correlation (see `error_check.py` above).
