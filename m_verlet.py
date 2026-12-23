import numpy as np
from costants import AMU_A2_FS2_TO_EV

def verlet_step(pos, vel, force, dt, mass, force_func, eps, sigma, rc):
    a = force/(mass*AMU_A2_FS2_TO_EV)
    pos_new = pos + vel*dt + 0.5*a*dt**2
    force_new = force_func(pos_new, eps, sigma, rc)
    a_new = force_new/(mass*AMU_A2_FS2_TO_EV)
    vel_new = vel + 0.5*(a + a_new)*dt
    return pos_new, vel_new, force_new