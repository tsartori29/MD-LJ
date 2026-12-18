# Molecular dynamics of a Lennard-Jones silver cluster

Personal study project: a molecular dynamics code in Python/numpy for silver described by a Lennard-Jones potential (ε = 0.345 eV, σ = 2.644 Å), written from scratch.

The project is based on a standard exercise from a university course in computational materials science. It is not a course submission: I am redoing it on my own to learn scientific programming properly.

What the code covers:
- velocity Verlet integration of a 256-atom fcc cluster, with the timestep
  chosen from energy conservation
- sharp cutoff vs. a 7th-order polynomial junction between 4.2 and 4.5 Å
- steepest-descent relaxation
- periodic boundary conditions in a slab, and adatom diffusion on Ag(100)
  and Ag(111)

**Status:** Point 1 in progress.

The position files (`fcc100a256.txt`, `fcc111a336+1.txt`) and `poly7.py` were provided with the exercise.

## Point 1 — Design choices

| Item | Choice | Rationale |
|---|---|---|
| Energy drift δE | Standard deviation of total energy after thermalization, normalized by \|⟨E⟩\| | Measures fluctuations, as in the course notes; (E_max − E_min) would be 3–6× stricter |
| Timesteps tested | 1, 2, 3, 5, 7, 10, 15, 20, 25 fs | Dense where the optimum is expected, sparse where integration fails |
| Thermalization | 5000 steps per run; first 3000/dt steps discarded (t_th = 3 ps) | Follows the exercise text; at dt = 1 fs, 2000 steps remain for averages |
| Degrees of freedom | 3N, i.e. K = (3/2) N k_B T | Course convention; 3N−6 differs by ~1% |
| Neighbour list | Rebuilt every step (loop version); cutoff mask r < r_c (vectorized version) | Simplest correct choice with a sharp cutoff |
| Ag mass | 107.8682 amu | |
| Constants | k_B = 8.617333e-5 eV/K; 1 amu·Å²/fs² = 103.6427 eV | Units: eV, Å, fs, amu |
| Random seed | Fixed, same for all runs | Runs at different dt are comparable |

## Performance (256 atoms, one energy+force evaluation)
| Version | Time per evaluation | Notes |
|---|---|---|
| Loops + neighbour list | ~95 ms | reference implementation, used for tests |
| Vectorized (NumPy broadcasting) | ~2.3 ms | ~40× faster; agrees to 1e-11 eV (energy), 0 (forces) |