import numpy as np
from m_verlet import verlet_step
from m_kin import temp_calc, kinetic_en_calc

def run_md(pos, vel, dt, n_steps, mass, force_func, epot_func, eps, sigma, rc):
    force = force_func(pos, eps, sigma, rc)      # Initial state
    natoms = pos.shape[0]
    time_axis = np.zeros(n_steps)                   # Container for the time variable
    e_tot = np.zeros(n_steps)                       # Container for the total energy for each time step
    temp_md = np.zeros(n_steps)                        # Container for the temperatures for each time step
    for step in range(n_steps):
        pos, vel, force = verlet_step(pos, vel, force, dt, mass, force_func, eps, sigma, rc)
        e_kin = kinetic_en_calc(vel, mass)
        time_axis[step] = (step + 1)*dt
        e_tot[step] = epot_func(pos, eps, sigma, rc) + e_kin
        temp_md[step] = temp_calc(e_kin, natoms)
    return time_axis, e_tot, temp_md


