import numpy as np

# I start by defining a function that computes the -phi'/r term present in the equation for the forces, for the Lennard-Jones phi. Repulsion on long distances, and attraction on long distances.
def force_factor(r, eps, sigma):
    return 24*eps*(sigma**6/r**8)*(2*sigma**6/r**6-1)

# define a function to compute the forces on each atom
def calc_forces(pos, natoms, nnbrs, whichnbr, eps, sigma):
    # I create an array of zeros with the shape (natoms, 3), loop over atoms i and over their neighbours j (k = position in the list). 
    # The distance between the i and j atom is computed and theough the function before also the LJ contribution to the force.
    force = np.zeros((natoms, 3))
    for i in range(natoms):
        for k in range(nnbrs[i]):
            j = whichnbr[i, k]
            dx= pos[i, 0] - pos[j, 0]
            dy= pos[i, 1] - pos[j, 1]
            dz= pos[i, 2] - pos[j, 2]
            r = np.sqrt(dx**2 + dy**2 + dz**2)
            f = force_factor(r, eps, sigma)
            # In order to compute the force, the value from the function must be multiplied by dx, dy and dz to obtain the 3 components of the force acting on the atom i. 
            force[i, 0] += f*dx
            force[i, 1] += f*dy
            force[i, 2] += f*dz
    return force 


# Vectorized version of the loop for the forces
def calc_forces_vec(pos, eps, sigma, rc):
    d = pos[:, None, :] - pos[None, :, :]
    r = np.sqrt(np.sum(d**2, axis = 2))
    mask = (r>0) & (r<rc)    
    fac = np.zeros(r.shape)             # (natoms, natoms): zero for non-neighbours
    fac[mask] = force_factor(r[mask], eps, sigma)   # -phi'/r only where the mask is true
    return np.sum(fac[:, :, None]*d, axis=1)        # sum over j -> (natoms, 3)