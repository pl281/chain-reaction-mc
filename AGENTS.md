# AGENTS.md

Monte Carlo neutron chain reaction in a 2D disk of fuel. A computational methods final project, due in about a week and a half. Python first. HTML/JS only for an optional visualization.

## Files
- `chain_mc.py`: the one-speed physics (material, transport, k estimate, diffusion theory, reflector materials). Keep one-speed physics here.
- `energy.py`: neutron energy models built on `chain_mc` (`SlowingDown` continuous energy, `TwoGroup`, `collapse` from one to the other). `k_eff` runs them through their own `transport` method; they take no reflector.
- `test_chain_mc.py`: checks against exact answers. Must always pass.
- `sweep_radius.py`: main result, k vs radius and the critical radius. Writes `results/`.
- `fit_extrapolation.py`: fits the diffusion extrapolation distance to the sweep's CSV.
- `generations.py`: how k settles per generation, and how correlated generations are.
- `compare_fuels.py`: U-233 vs U-235 vs Pu-239 in the same mixture, at equal absorption rate and at equal atoms (`fuel(name, equal_atoms)` and `ISOTOPES` in `chain_mc.py`; the JS copies them).
- `settling.py`: how fast power iteration settles vs the dominance ratio (diffusion and the exact transport formula `transport_k`).
- `fuel_threshold.py`: critical radius as the fuel is diluted (`fuel(name, True, amount)`), down to the k_inf = 1 threshold.
- `growth.py`: time-dependent simulation, growth rate alpha per second vs k. Speed 2 mfp/s, as in the animation.
- `reflector.py`: critical fuel radius vs reflector ring thickness (`k_eff(..., core_radius, reflector)`, `REFLECTOR`, `reflected_diffusion_k`).
- `reflector_materials.py`: the same for water, heavy water, beryllium and graphite (`REFLECTORS`, `moderator(D, L)`). A ring with its own sigma_t uses delta tracking in `transport`; with equal sigma_t the random numbers are unchanged.
- `energy_models.py`: energy models against exact results, k vs radius and critical radii for one speed, two groups and continuous energy.
- `error_vs_n.py`, `error_check.py`: how the error shrinks with N, and whether reported error bars are honest.
- `sphere_transport.py`: exact one-speed transport for a bare 3D sphere (Peierls equation), checked against the LA-13511 benchmark; gives the critical radii hard-coded in `docs/3d.html`.
- `docs/`: served by GitHub Pages. `index.html` is the tabbed page (2D, 3D, how a reactor works, references); `2d.html` the 2D animation, `3d.html` the 3D sphere, `reactor.html` the illustrative 17x17 fuel assembly. Tag `assignment-10-submitted` is the version submitted on 12/7; leave it alone.
- `VIDEO_NOTES.md`: local log of decisions and results for the final video, kept out of Git (.gitignore). Append to it when a result changes.

## Commands
- Tests (about 8 s): `python -m pytest -q`
- Main result (about 4 s): `python sweep_radius.py`, then `python fit_extrapolation.py` (reads its CSV)
- Settling and error check (about 5 s): `python generations.py`
- Fuel comparison (about 40 s): `python compare_fuels.py`
- Settling, fuel threshold, growth (about 25 s, 15 s, 6 s; read the sweep's CSV): `python settling.py`, `python fuel_threshold.py`, `python growth.py`
- Reflector (about 25 s, reads the sweep's CSV): `python reflector.py`
- Reflector materials (about 2 min, all cores): `python reflector_materials.py`
- Energy models (about 40 s, reads the sweep's CSV): `python energy_models.py`
- Error vs N (about 50 s, rerun only if `k_eff` changes): `python error_vs_n.py`
- Error-bar check (about 3 min, ask before running): `python error_check.py`

## Conventions
- Lengths are in mean free paths (default sigma_t = 1). Reflector materials and energy models read them as cm, taking the fuel's mean free path as 1 cm. The geometry is 2D, so diffusion uses D = 1/(2 sigma_t), not 1/(3 sigma_t), and slowing down uses the 2D kinematics (xi = 2 ln((A+1)/A)).
- The JS copies constants from Python (fuels, reflector materials, two-group constants from `collapse(SlowingDown(), 400000, seed=12)`). Change both together and recheck JS k against Python.
- Random numbers come only from a seeded `np.random.default_rng`, so results reproduce exactly.
- Mark known approximations with a `# shortcut: <limit>, <when to upgrade>` comment.

## Working within the credit budget ($100)
- Make focused edits to the function that needs changing. Reuse `transport` and `k_eff`; don't rewrite them.
- Run the tests after any change to `chain_mc.py`. Rerun the sweep only when physics or parameters change.
- Don't reread files or rerun work whose result is already in `VIDEO_NOTES.md` or `results/`.
- Ask before larger changes: new geometry or 3D, changing the default material, a refactor, new dependencies, the JS visualization, or any run longer than a minute.

## Git
- Make small commits with messages that say what changed and why. Push after each commit.
- This repo uses the GitHub no-reply email. Don't change `user.email`.
- Never commit secrets, large data files, or anything under `.venv/`.
