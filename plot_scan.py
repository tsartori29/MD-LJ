import numpy as np
import matplotlib.pyplot as plt

data_50 = np.loadtxt("scan_50K.txt")
dt_50 = data_50[:, 0]               # same timesteps in both files
fluct_50 = data_50[:, 1]

data_500 = np.loadtxt("scan_dt_500K.txt")
fluct_500 = data_500[:, 1]

plt.loglog(dt_50, fluct_50, "o-", label="T_ini = 50 K")
plt.loglog(dt_50, fluct_500, "o-", label="T_ini = 500 K")
plt.loglog(dt_50, fluct_50[3]*(dt_50/dt_50[3])**2, "k:", label="dt² law")
plt.axhline(1e-5, color="red", linestyle="--", label="threshold")
plt.xlabel("timestep dt (fs)")
plt.ylabel("δE / |<E>|")
plt.legend(loc="lower right")
plt.tight_layout()
plt.savefig("figures/scan_dt_comparison.png", dpi=200)
plt.show()

# xlabel, ylabel, legend, tight_layout, savefig, show: as in scan_dt.py