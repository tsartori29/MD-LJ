import numpy as np

def analyze_run(e_tot, temp, dt, t_th):
    n_steps_dis = int(np.ceil(t_th/dt))
    e_tot_eq = e_tot[n_steps_dis:]
    temp_eq = temp[n_steps_dis:]
    fluctuation_e_tot = np.std(e_tot_eq)/abs(np.mean(e_tot_eq))
    temp_test_avg = np.mean(temp_eq)
    temp_test_std = np.std(temp_eq)
    return fluctuation_e_tot, temp_test_avg, temp_test_std