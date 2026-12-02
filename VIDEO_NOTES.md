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
| Skip 20 generations, average 100 | Neutrons start spread uniformly. It takes some generations for them to settle into the natural (Bessel-shaped) distribution. `generations.py` shows they settle in about 5–10 generations, so 20 is a safe margin. |
| Seeded random numbers, one seed per radius | Every plot reproduces exactly, and adding a radius doesn't change the others. |
| Error bars from batch means (10 blocks of 10 generations) | The simple std/√n assumes generations are independent. Batch means stays honest if they aren't, and matched the true spread at N = 2,000. |
| Extra radii at 4.4, 4.5, 4.6 | The straight-line estimate of where k = 1 needs closely spaced points (see the correction below). |

## 3. How it was checked
- Infinite medium: k = **1.2499 ± 0.0004** (8 seeds), exact answer **1.25**.
- Fission switched off: the distance travelled before absorption follows the exponential decay law (KS test).
- Fission fraction matches Σf/Σa = 0.5.
- An independent JavaScript implementation (the animation) agrees with Python within the error bars.

## 4. Results
- Critical radius: Monte Carlo **4.47 ± 0.01** mean free paths. Plain diffusion theory gives **5.38**, and diffusion theory with the fitted extrapolation distance gives **4.51**.
- Plain diffusion theory underestimates k everywhere. The gap is large for small disks (R = 2: 0.67 vs 0.45) and almost gone by R = 20 (1.229 vs 1.228).
- **Extrapolation distance**, measured by fitting: **d = 0.87 ± 0.02 mean free paths** (fit to R ≥ 5). Fits over other ranges give 0.78–0.88.
- With that one fitted number, diffusion theory matches Monte Carlo within about 0.004 in k over the whole range R = 2–20. There is a slight trend in the residuals, so d isn't perfectly constant.
- **Settling:** starting from the centre or spread uniformly, k converges within about 5–10 generations to the same value (1.0341 vs 1.0345).
- **Correlation between generations:** measured precisely over 200 runs, it is small (lag-1 = 0.03, nothing at longer lags). The 0.19 from a single run was mostly noise.
- **Error vs N** (20 independent runs per N, R = 5): the run-to-run spread falls with log-log slope **−0.45 ± 0.04**, against −0.5 for 1/√N. So 4× the neutrons halves the error.
  - **Are the error bars honest?** At N = 20,000 a first 100-run check looked 10–13% low. With 300–400 runs (`error_check.py`), the gap was 4% at both N = 2,000 and N = 20,000.
  - The variance-inflation curve (`results/error_check.png`) levels off after 5–10 generations at 1.13 for both N. So the correlation is short-range, with no slow drift.
  - That 4% came from two effects: blocks of 10 being slightly short (1–2%), and the known bias of a standard deviation computed from only 10 numbers (c₄ = 0.973, 2.7%).
  - **c₄ correction applied:** the error now divides by c₄. Spread/reported is **1.007** (N = 2,000) and **1.018** (N = 20,000), against 1.007 and 1.016 predicted from block length alone.
  - No detectable bias in k from small N.
- Shots to show: `results/k_vs_radius.png`, `results/extrapolation_fit.png` (the residual panel), `results/k_per_generation.png`, `results/error_vs_n.png`.

## 4b. Interactive visualisation (`docs/index.html`, live at https://pl281.github.io/chain-reaction-mc/)
- Good opening shot: it looks like the clip. Start with 10 neutrons at R = 6 and watch the colours (generations) spread as the count grows.
- Live demo of criticality: R = 4 dies out, R = 6 grows. The critical radius is in between (Monte Carlo 4.47). The disk is drawn to scale, so a bigger radius is visibly bigger.
- Set ν = 0: the log plot becomes a straight falling line, the exponential decay law.
- Second implementation as a check: the JavaScript k agrees with Python within the error bars (R = 4, 5, 8, and ∞ = 1.25).
- Russian roulette above 2,500 dots: removes random neutrons and makes survivors count more, so the true count stays unbiased. Worth one sentence in the video.

## 5. What I learned / to explain
- Why diffusion fails near the edge: it puts zero flux right at the boundary, while real flux reaches zero about one *extrapolation distance* (here 0.87 mean free paths) beyond it.
- Diffusion theory is a large-system approximation, but with the extrapolation distance it holds up surprisingly well, even for a disk only 2 mean free paths in radius.
- **A correction worth telling** (good "how I checked my results" moment): the first sweep gave a critical radius of 4.55 ± 0.03. The extrapolation fit disagreed (4.44), so I ran the simulation directly at R = 4.40–4.55 and found k = 1 at about 4.48. The 4.55 was a bias, not noise: k(R) curves, and a straight line drawn between R = 4 and R = 5 crosses k = 1 too late. Its error bar only counted random noise. Adding radii 0.1 apart fixed it.
- **Second correction, about error bars** (also good for the video): the reported errors were checked against the true spread of many independent runs.
  - The old formula was 5–20% low. Switching to batch means fixed most of that, verified at N = 2,000.
  - The investigation also overturned two earlier claims. The "strong correlation" (0.19) was noise; the precise value is 0.03. The "diffusion fails at R = 2 by 5σ" claim ignored the uncertainty in the fitted d; it was only about 2σ, and is now within 1σ.
  - Then I chased the remaining 10% gap at large N. Three explanations predicted different shapes for the variance-inflation curve: a fluke, slow long-memory drift, or short-range correlation. The curve showed short-range correlation, and the gap shrank to 4%, fully explained by two textbook effects. Correcting the larger one (c₄, the small-sample bias of a standard deviation) brought the error bars to within 1–2% of the true spread.
  - Lesson: an error bar must include every uncertainty that feeds into it, should be checked against independent runs, and a surprising discrepancy is worth a targeted experiment before you believe it.
  - Shot to show: `results/error_check.png`.

## Possible next steps (not done yet)
- ~~Error vs N~~ done, section 4.
- ~~Fit the extrapolation distance~~ done, section 4.
- ~~Plot k per generation~~ done, section 4.
- ~~HTML/JS animation~~ done, see section 4b.
