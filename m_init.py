import numpy as np
from m_kin import kinetic_en_calc, temp_calc

def init_vel(natoms, mass, t_ini, seed):
    np.random.seed(seed)
    vel = np.random.uniform(-1.0, 1.0, (natoms, 3))
    v_cm = np.mean(vel, axis=0)
    vel -= v_cm
    e_now = kinetic_en_calc(vel, mass)
    t_now = temp_calc(e_now, natoms)
    vel *= np.sqrt(t_ini/t_now)
    return vel
