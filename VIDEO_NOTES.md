# Video notes

A running log of the decisions and results to show. The video covers the problem, how the computation works, how it was checked, and what the analysis taught.

## 1. The problem
- **Inspiration:** a clip of balls in a circular chamber. One red ball multiplies into thousands, changing colour each generation, until the chamber bursts. That's a chain reaction, not decay. Decay can only shrink or swap particles, never multiply them.
- **Question:** how large must a disk of fuel be for the chain reaction to sustain itself (k = 1)?

## 2. Decisions (and why)
| Decision | Why |
|---|---|
| Neutron chain reaction instead of radioactive decay | It matches the clip's growth. Decay still appears as a special case (fission off). |
| 2D disk | Matches the clip and is fast. Diffusion constant D = λ/2 in 2D. |
| Lengths in mean free paths (Σt = 1) | Results don't depend on a particular fuel. |
| Power iteration with a fixed 10,000 neutrons per generation | Exponential growth can't be simulated directly. This is how real reactor codes estimate k. |
| Skip 20 generations, average 40 | Neutrons start spread uniformly. It takes some generations for them to settle into the natural (Bessel-shaped) distribution. `generations.py` shows they settle in about 5–10 generations, so 20 is a safe margin. |
| Seeded random numbers, one seed per radius | Every plot reproduces exactly, and adding a radius doesn't change the others. |
| Extra radii at 4.4, 4.5, 4.6 | The straight-line estimate of where k = 1 needs closely spaced points (see the correction below). |

## 3. How it was checked
- Infinite medium: k = **1.2472 ± 0.0015**, exact answer **1.25**.
- Fission switched off: the distance travelled before absorption follows the exponential decay law (KS test).
- Fission fraction matches Σf/Σa = 0.5.
- An independent JavaScript implementation (the animation) agrees with Python within the error bars.

## 4. Results
- Critical radius: Monte Carlo **4.48 ± 0.02** mean free paths. Plain diffusion theory gives **5.38**, and diffusion theory with the fitted extrapolation distance gives **4.46**.
- Plain diffusion theory underestimates k everywhere. The gap is large for small disks (R = 2: 0.67 vs 0.45) and almost gone by R = 20 (1.229 vs 1.228).
- **Extrapolation distance**, measured by fitting: **d = 0.92 ± 0.03 mean free paths** (fit to R ≥ 5). Fits over other ranges give 0.80–0.88.
- With d included, diffusion theory matches Monte Carlo down to R ≈ 3, but overshoots at R = 2 by 0.011 (about 5σ): a disk 2 mean free paths across is too small for diffusion theory's assumption that neutrons spread evenly.
- **Settling:** starting from the centre or spread uniformly, k converges within about 5–10 generations to the same value (1.0341 vs 1.0345).
- **Error bars:** consecutive generations are correlated (0.19), so batch means give errors up to 25% larger than std/√n.
- **Error vs N** (20 independent runs per N, R = 5): the run-to-run spread falls with log-log slope **−0.43 ± 0.04**, against −0.5 for 1/√N (within 2σ, χ²/dof = 1.3 for a pure 1/√N curve). So 4× the neutrons halves the error.
  - The error each run reports is 10–30% too small at large N, because consecutive generations are correlated. This is the second, independent confirmation of the batch-means finding.
  - There is no detectable bias in k from small N (a 0.0010 difference is only 1.3σ).
- Shots to show: `results/k_vs_radius.png`, `results/extrapolation_fit.png` (the residual panel), `results/k_per_generation.png`, `results/error_vs_n.png`.

## 4b. Interactive visualisation (`docs/index.html`, live at https://pl281.github.io/chain-reaction-mc/)
- Good opening shot: it looks like the clip. Start with 10 neutrons at R = 6 and watch the colours (generations) spread as the count grows.
- Live demo of criticality: R = 4 dies out, R = 6 grows. The critical radius is in between (Monte Carlo 4.48). The disk is drawn to scale, so a bigger radius is visibly bigger.
- Set ν = 0: the log plot becomes a straight falling line, the exponential decay law.
- Second implementation as a check: the JavaScript k agrees with Python within the error bars (R = 4, 5, 8, and ∞ = 1.25).
- Russian roulette above 2,500 dots: removes random neutrons and makes survivors count more, so the true count stays unbiased. Worth one sentence in the video.

## 5. What I learned / to explain
- Why diffusion fails near the edge: it puts zero flux right at the boundary, while real flux reaches zero about one *extrapolation distance* (here 0.92 mean free paths) beyond it.
- Diffusion theory is a large-system approximation. Even corrected, it fails once the system is only a couple of mean free paths across.
- **A correction worth telling** (good "how I checked my results" moment): the first sweep gave a critical radius of 4.55 ± 0.03. The extrapolation fit disagreed (4.44), so I ran the simulation directly at R = 4.40–4.55 and found k = 1 at about 4.48. The 4.55 was a bias, not noise: k(R) curves, and a straight line drawn between R = 4 and R = 5 crosses k = 1 too late. Its error bar only counted random noise. Adding radii 0.1 apart fixed it.

## Possible next steps (not done yet)
- ~~Error vs N~~ done, section 4.
- ~~Fit the extrapolation distance~~ done, section 4.
- ~~Plot k per generation~~ done, section 4.
- ~~HTML/JS animation~~ done, see section 4b.
