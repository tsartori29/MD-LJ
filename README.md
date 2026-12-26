# Molecular dynamics of a Lennard-Jones silver cluster

Personal study project: a molecular dynamics code in Python/numpy for silver described by a Lennard-Jones potential (ε = 0.345 eV, σ = 2.644 Å), written from scratch.

The project is based on a standard exercise from a university course in computational materials science. It is not a course submission: I am redoing it on my own to learn scientific programming properly.

What the code covers:
- [x] Point 1: velocity Verlet, timestep from energy conservation (sharp cutoff)
- [ ] Point 2: 7th-order polynomial junction between 4.2 and 4.5 Å
- [ ] Point 3: steepest-descent relaxation
- [ ] Points 4–5: slab with periodic boundaries, adatom diffusion on Ag(100) and Ag(111)

**Status:** Point 2 in progress.

The position files (`fcc100a256.txt`, `fcc111a336+1.txt`) and `poly7.py` were provided with the exercise.

## Point 1 — Design choices

| Item | Choice | Rationale |
|---|---|---|
| Energy fluctuation δE | Standard deviation of total energy after thermalization, normalized by \|⟨E⟩\| | Measures fluctuations, as in the course notes; (E_max − E_min) would be 3–6× stricter |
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

## Validation

Before the timestep scan, the MD engine was checked on a short run
(256 atoms, T_ini = 50 K, dt = 5 fs, 1000 steps = 5 ps).

| Temperature | Total energy |
|---|---|
| ![T(t)](figures/temperature_50K_dt5.png) | ![E(t)](figures/energy_50K_dt5.png) |

- **Temperature.** Atoms start at their lattice sites, so kinetic energy is converted into potential energy and T drops from 50 K, then
  fluctuates around ⟨T⟩ = 28.3 K (averaged after 3 ps). This is above
  T_ini/2 = 25 K because the starting cluster is not relaxed: surface
  relaxation releases extra energy.
- **Total energy.** After the initial transient, E oscillates within about
  ±0.5 meV around −451.79 eV, with no visible drift over 5 ps.

## Point 1 — Results: optimal timestep with a sharp cutoff

![Energy fluctuation vs timestep](figures/scan_dt_comparison.png)

**Optimal timestep at 50 K.** The optimal timestep for 50 K is 20 fs. At this timestep the relative energy fluctuation value is 9.5e-6 so below the treshold value dictated by the exercise test. This was the limit since at the very next timestep (25 fs) the energy fluctuation is 1.6e-5 so above the treshold.

**Scaling of the error.** To check the validity of the result, the behaviour of the fluctuation was plotted vs the timestep, to find that the values follow the expected behaviour of dt^2. So doubling dt the error increase 4 times. In the data, for example, dt=5 and dt=10, 2.118e-6 / 5.09e-7 = 4.16. This means that our exponent for dt is 2.06.

**No optimal timestep at 500 K.** Increasing the temperature to 500K means that the atoms vibrate more, so some pairs of atoms exceed the cutoff radius of the potential. This means that the energy that those atoms feel has a jump, that depend on the chosen rc and not on the dt. This is shown numerically in the simulation obtaining 3.6e-4 at 20 fs and 1.6e-4 at 1 fs. The value at 1 fs is 16 times above the treshold, so an optimal dt cannot be found. So reducing the dt does not cancel the error related to rc.