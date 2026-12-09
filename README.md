## Point 1 — Design choices

| Item | Choice | Rationale |
|---|---|---|
| Energy drift δE | Standard deviation of total energy after thermalization, normalized by \|⟨E⟩\| | Measures fluctuations, as in the course notes; (E_max − E_min) would be 3–6× stricter |
| Timesteps tested | 1, 2, 3, 5, 7, 10, 15, 20, 25 fs | Dense where the optimum is expected, sparse where integration fails |
| Thermalization | 5000 steps per run; first 3000/dt steps discarded (t_th = 3 ps) | Follows the exercise text; at dt = 1 fs, 2000 steps remain for averages |
| Degrees of freedom | 3N, i.e. K = (3/2) N k_B T | Course convention; 3N−6 differs by ~2% |
| Neighbour list | Rebuilt every step (loop version); cutoff mask r < r_c (vectorized version) | Simplest correct choice with a sharp cutoff |
| Ag mass | 107.8682 amu | |
| Constants | k_B = 8.617333e-5 eV/K; 1 amu·Å²/fs² = 103.6427 eV | Units: eV, Å, fs, amu |
| Random seed | Fixed, same for all runs | Runs at different dt are comparable |