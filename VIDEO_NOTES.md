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
| Skip 20 generations, average 40 | Neutrons start spread uniformly. It takes some generations for them to settle into the natural (Bessel-shaped) distribution. |
| Seeded random numbers | Every plot reproduces exactly. |

## 3. How it was checked
- Infinite medium: k = **1.2472 ± 0.0015**, exact answer **1.25**.
- Fission switched off: the distance travelled before absorption follows the exponential decay law (KS test).
- Fission fraction matches Σf/Σa = 0.5.

## 4. Results
- Critical radius: Monte Carlo **4.55 ± 0.03** mean free paths, diffusion theory **5.38**.
- Diffusion theory underestimates k everywhere. The gap is large for small disks (R = 2: 0.67 vs 0.45) and almost gone by R = 20 (1.232 vs 1.228).
- Shot to show: `results/k_vs_radius.png`.

## 5. What I learned / to explain
- Why diffusion fails near the edge: it puts zero flux right at the boundary, while real flux reaches zero about one *extrapolation distance* beyond it. The gap here is about 0.8 mean free paths.

## Possible next steps (not done yet)
- Fit the extrapolation distance d so that diffusion with R + d matches the Monte Carlo results.
- Watch k settle over the first generations (plot k per generation).
- Show how the error shrinks with the number of neutrons (about 1/√N).
- Optional: an HTML/JS animation of the chamber, with one colour per generation, like the clip.
