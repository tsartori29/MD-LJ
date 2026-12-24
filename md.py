import numpy as np
import matplotlib.pyplot as plt
from m_positions import read_positions
from costants import EPS, SIGMA, R_C, MASS_AG, KB, AMU_A2_FS2_TO_EV, SEED, T_TH
from m_neighbours import calc_nbrs
from m_potential import phi_LJ, calc_epot, calc_epot_vec
from m_forces import force_factor, calc_forces, calc_forces_vec
from m_kin import kinetic_en_calc, temp_calc
from m_init import init_vel
from m_verlet import verlet_step
from m_md import run_md
from m_analysis import analyze_run
import time

# Read the file saved in the repo
file_name = "fcc100a256.txt"
pos,natoms = read_positions(file_name)
print("shape:", pos.shape, "number of atoms:", natoms)

#Compute the minimum distance
diff = pos[:, None, :] - pos[None, :, :]
r=np.sqrt(np.sum(diff**2, axis=2))
r_min = np.min(r[r>0])
print("minimum distance:",r_min)

#Check if the value is in accordance with what we expected for the system
tolerance = 1e-5
r_min_expected = 2.941847 #Å
if np.abs(r_min - r_min_expected)<=tolerance:
    print("ok")
else:
    print("not good")

# We apply the function calc_nbrs to compute the number of neighbours and the indexes of the neighbours for the selected file
nnbrs, whichnbr = calc_nbrs(pos, natoms, R_C)
# print("Number of neighbours:", nnbrs)
# print("Which neigbours:", whichnbr)
#Show for each atom its neighbours
# for i in range(natoms):
#     print("Atom:", i, "neighbours:", whichnbr[i, :nnbrs[i]])

# Run some tests to see if the results are aligned to the expected results
print(np.max(nnbrs)) #It must be equal to 18: 12 first neighbours and 6 second.

print(nnbrs[1], whichnbr[1, :nnbrs[1]]) #It must be 6: we are looking to the (0, 0,0 atom)       

# Test to show that the atom i is a enighbour of all his neighbours
n_false = 0
for i in range(natoms):
    for k in range(nnbrs[i]):         # k = position in the row of i: 0, 1, ..., nnbrs[i]-1
        j = whichnbr[i, k]                  # label stored at position k of row i
        if i not in whichnbr[j, :nnbrs[j]]:      
            n_false += 1
print("asymmetric pairs:", n_false)   # expected: 0

# POTENTIAL ENERGY (loop)
# Now we use the epot module to compute the total energy between in the cluster, we use a loop approach again.
epot = calc_epot(pos, natoms, nnbrs, whichnbr, EPS, SIGMA)
print("epot:", epot)     #epot is the sum of all the potential energy of all the pairs.
# Run some tests
epot_expected = -453.4502   # eV, independent vectorized calculation
print("epot/natoms:", epot/natoms)
print("ok?", abs(epot - epot_expected) < 1e-4)

# FORCES (loop)
# We use the function to compute the forces on the atoms of the cluster
forces = calc_forces(pos, natoms, nnbrs, whichnbr, EPS, SIGMA)
#print("forces:", forces)
# As before we run some tests:
# First of all we can check if the Newton's third law is fulfilled.
third_law = np.sum(forces, axis=0)      # The 3 components must be < 1e-10 in absolute value.
print("Check of the Newton's third law:", third_law)
# Check the maximum force
max_force = np.max(np.abs(forces))          # This must be equal to 0.1138 eV/Å
print("Check the maximum force:", max_force)
# Compute the numerical derivative in order to check both the sign of the forces and the correctness of the formula.
h = 1e-4
a = np.argmax(np.abs(forces[:, 0]))         # Extract the atom with the maximum force in x.
pos_p = pos.copy()                          # Create a copy of the pos array in order to not modify pos itself.
pos_p[a, 0] += h                       # Change the position of the a atom adding a small value.
pos_m = pos.copy()
pos_m[a, 0] -= h                      # The same as before but subtracting the small value.
epot_p = calc_epot(pos_p, natoms, nnbrs, whichnbr, EPS, SIGMA)      # Compute the potential energy for the new two arrays 
epot_m = calc_epot(pos_m, natoms, nnbrs, whichnbr, EPS, SIGMA)
f_num = -(epot_p - epot_m)/(2*h)

print("analytic:", forces[a, 0], "numerical:", f_num)
print("Test ok?", abs(f_num - forces[a, 0]) < 1e-6)


# VECTORIZED VERSION FOR THE POTENTIAL ENERGY
e_pot_vec = calc_epot_vec(pos, EPS, SIGMA, R_C)
print("energy difference:", abs(epot-e_pot_vec))

# Vectorization of the forces calculation
forces_vec = calc_forces_vec(pos, EPS, SIGMA, R_C)
print("max forces difference:", np.max(np.abs(forces - forces_vec)))

# TIMING: one energy+force evaluation, loop vs vectorized
t0 = time.perf_counter()
nnbrs, whichnbr = calc_nbrs(pos, natoms, R_C)
e_loop = calc_epot(pos, natoms, nnbrs, whichnbr, EPS, SIGMA)
f_loop = calc_forces(pos, natoms, nnbrs, whichnbr, EPS, SIGMA)
t1 = time.perf_counter()
e_vec = calc_epot_vec(pos, EPS, SIGMA, R_C)
f_vec = calc_forces_vec(pos, EPS, SIGMA, R_C)
t2 = time.perf_counter()
print("time loop [s]:", t1 - t0, " time vec [s]:", t2 - t1, " ratio:", (t1 - t0)/(t2 - t1))

print("ok?", abs(epot - e_pot_vec) < 1e-8, np.max(np.abs(forces - forces_vec)) < 1e-10)


# Compute the total kinetic energy and the instant temperature
vel = np.zeros((natoms, 3))
vel[:, 0] = 0.01          # All the atoms in 0.01 Å/fs along the x axis
kinetic_energy = kinetic_en_calc(vel, MASS_AG)
temperature = temp_calc(kinetic_energy, natoms)

print("Kinetic energy:", kinetic_energy)
print("Temperature:", temperature)
print("ok?", abs(kinetic_energy - 143.1008) < 1e-3, abs(temperature - 4324.52) < 1e-2)

# Random velocities
t_initial=50    # K
velocities = init_vel(natoms, MASS_AG, t_initial, SEED)

# Test to check if all the three components are < 1e-12
print("test CM:", np.all(np.abs(np.sum(velocities, axis=0)) < 1e-12))

# Test to check if the temperature computed from vel is equal to t_initial
kinetic_en_random = kinetic_en_calc(velocities, MASS_AG)
temperature_extracted = temp_calc(kinetic_en_random, natoms)
print("test temperature:", np.abs(temperature_extracted - t_initial) < 1e-8)

# Test to check two calls with the same seed
vel1 = init_vel(natoms, MASS_AG, t_initial, SEED)
vel2 = init_vel(natoms, MASS_AG, t_initial, SEED)
print("test seed:", np.max(np.abs(vel1 - vel2)) == 0)


# Verlet Algorithm test. Two Ag atoms in (0, 0, 0) and (3.1, 0, 0) Å that vibrate, with 0 velocity.
for dt in [5, 2.5]:
    n_steps = int(10000/dt)     # 10 ps in total
    pos_d = np.array([[0, 0, 0], [3.1, 0, 0]])      # atoms at (0, 0, 0) and (3.1, 0, 0)
    vel_d = np.zeros((2, 3))                        # both atoms at rest, shape (2, 3)
    force_d = calc_forces_vec(pos_d, EPS, SIGMA, R_C)   # forces at t = 0
    e_tot = np.zeros(n_steps)                           # one total energy per step
    dist = np.zeros(n_steps)                            # one distance per step
    for step in range(n_steps):
        pos_d, vel_d, force_d = verlet_step(pos_d, vel_d, force_d, dt, MASS_AG, calc_forces_vec, EPS, SIGMA, R_C)
        e_tot[step] = calc_epot_vec(pos_d, EPS, SIGMA, R_C) + kinetic_en_calc(vel_d, MASS_AG)
        dist[step] = pos_d[1, 0] - pos_d[0, 0]
    print("dt", dt, "<E>:", np.mean(e_tot), " dE/|E|:", np.std(e_tot)/abs(np.mean(e_tot)))
    print("min/max distance:", np.min(dist), np.max(dist))


# Test on reliability of the Verlet algorithm on the whole cluster, from m_md.py module.

# Test 1: check the total energy after the first step
dt_test = 5.0        # fs
n_steps_test = 1000  # 5 ps in total
e_expected = -451.7957   # eV: U + K at 50 K
time_axis, e_total, temp_md = run_md(pos, velocities, dt_test, n_steps_test, MASS_AG, calc_forces_vec, calc_epot_vec, EPS, SIGMA, R_C)
print("Total energy after one step of the algorithm:", np.abs(e_total[0]-e_expected)<1e-2)     # The number was computed before, and since the total energy must be conserved, we can make the test

# Test 2: Check on the fulctuations of e_total, it must be under 1e-5. Parameters of the simulation are the same of the test 1.
teshold = 1e-5
print("Fluctuation of the total energy:", np.std(e_total)/abs(np.mean(e_total)),"Below the treshold?", np.std(e_total)/abs(np.mean(e_total)) < teshold)

#Test 3: Check of the average temperature, discarding the first 3 ps.
print("Average temperature after the first 3 ps:", np.mean(temp_md[600:]))   # expected 28 K

# # Plot of the simulation temperature vs the time
# plt.plot(time_axis/1000, temp_md)
# plt.xlabel("time (ps)")
# plt.ylabel("simulation temperature (K)")
# plt.tight_layout()
# plt.savefig("figures/temperature_50K_dt5.png", dpi=200)
# plt.show()
# # Plot of the total energy vs the time
# plt.plot(time_axis/1000, (e_total - np.mean(e_total))*1000)
# plt.xlabel("time (ps)")
# plt.ylabel("E - <E> (meV)")
# plt.tight_layout()
# plt.savefig("figures/energy_50K_dt5.png", dpi=200)
# plt.show()


# Analysis on fluctuations and mean temperature

e_fake = np.array([0.0, 0.0, 0.0, -10.0, -12.0, -10.0, -12.0])
t_fake = np.array([50.0, 50.0, 50.0, 20.0, 30.0, 20.0, 30.0])
print(analyze_run(e_fake, t_fake, 1.0, 3.0))          # expected: 0.0909, 25, 5
print(analyze_run(e_total, temp_md, dt_test, T_TH))   # expected <T>: 28.3077