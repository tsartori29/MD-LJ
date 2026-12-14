import numpy as np

# Here we define the Lennard-Jones potential energy.
def phi_LJ(r,eps,sigma):
    phi=4*eps*((sigma/r)**12-(sigma/r)**6)
    return phi

# Here we compute the energy between each atom and its negihbours. We use a similar method seen in the simmetry test in md.py.
def calc_epot(pos, natoms, nnbrs, whichnbr, eps, sigma):
    epot = 0
    for i in range(natoms):
        for k in range(nnbrs[i]):    #k = position in the neighbour list of atoms
            j = whichnbr[i, k]       # j = label for the neighbour atom 
            dx = pos[i, 0] - pos[j,0]
            dy = pos[i, 1] - pos[j,1]
            dz = pos[i, 2] - pos[j,2]
            r=np.sqrt(dx**2 + dy**2+ dz**2)
            epot +=phi_LJ(r, eps, sigma)
    return epot/2               # each pair is counted twice