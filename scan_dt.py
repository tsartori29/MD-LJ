# New main file to run the simulation, md.py remain as a test main file.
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

# Read the atoms positions
file_name = "fcc100a256.txt"
pos,natoms = read_positions(file_name)

# Extract the random velocities from a seed
t_initial=500    # K
velocities = init_vel(natoms, MASS_AG, t_initial, SEED)

# Parameters of the simulation
dt_list= np.array([1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 25.0])     #fs
n_steps= 5000
treshold = 1e-5

# Containers for the exit values
fluctuations_e_tot = np.zeros(len(dt_list))
temperature_avg = np.zeros(len(dt_list))

for i in range(len(dt_list)):
    time, total_energy, temperature = run_md(pos, velocities, dt_list[i], n_steps, MASS_AG, calc_forces_vec, calc_epot_vec, EPS, SIGMA, R_C)
    fluctuations_e_tot[i], temperature_avg[i], std_temperature = analyze_run(total_energy, temperature, dt_list[i], T_TH)
    print("dt", dt_list[i],"fluctuation of the total energy:", fluctuations_e_tot[i], "Average temperature:", temperature_avg[i])

# Search for the maximum value
ok = fluctuations_e_tot < treshold
if np.any(ok):
    print("highest dt below threshold:", np.max(dt_list[ok]))
else:
    print("no timestep satisfies the criterion")

# Save the values of the simulation for the plot
np.savetxt(f"scan_dt_{t_initial}K.txt", np.column_stack((dt_list, fluctuations_e_tot, temperature_avg)), header="dt[fs] dE/|E| <T>[K]")

# Plot of the fluctuation of the energy vs dt, log-log scale 
plt.loglog(dt_list, fluctuations_e_tot, "o-", label=f"T_ini = {t_initial} K")
plt.axhline(treshold, color="red", linestyle="--", label="threshold")
plt.loglog(dt_list, fluctuations_e_tot[3]*(dt_list/dt_list[3])**2, "k:", label="dt² law")
plt.xlabel("timestep dt (fs)")
plt.ylabel("δE / |<E>|")
plt.legend()
plt.tight_layout()
plt.savefig(f"figures/scan_dt_{t_initial}K.png", dpi=200)
plt.show()