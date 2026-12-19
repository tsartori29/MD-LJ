import numpy as np
from costants import KB, AMU_A2_FS2_TO_EV

def kinetic_en_calc(vel, mass):
    # vel (natoms, 3) in Å/fs, mass in amu. We compute the kinetic energy with the usual form.
    v_sq = np.sum(vel**2, axis = 1)         # axis = 1, since in the equation for the kinetic energy we need the summation of the three squared velocity components.
    e_kin = 0.5 * np.sum(mass*v_sq)*AMU_A2_FS2_TO_EV            # Compute the kinetic energy and then convert it in eV
    return e_kin

def temp_calc(ekin, natoms,):
    temp = (2*ekin)/(3*natoms*KB)
    return temp

