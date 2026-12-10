import numpy as np

def calc_nbrs(pos, natoms, r_c):
    #pos is always (natoms, 3)
    #Here I create the variables that I want to get out the function. The first nnbrs is the number of neighboring atoms given the atom i, the second one stores the indexes of the neighbours of i
    nnbrs = np.zeros(natoms, int)
    whichnbr = np.zeros((natoms,natoms), int)
    #Now we compute the distances between an atom i with an atom j, with two for loops that run on all the atoms in the file.
    for i in range(natoms):
        for j in range(natoms):
            dx = pos[i, 0] - pos[j, 0]
            dy = pos[i, 1] - pos[j, 1]
            dz = pos[i, 2] - pos[j, 2]
            dist = np.sqrt(dx**2 + dy**2 + dz**2) 
            #Now we take just the atoms that fall into the cutoff radius and are not identical to i. 
            if dist < r_c and i != j:
                whichnbr[i, nnbrs[i]] = j
                nnbrs[i]+=1
    return nnbrs, whichnbr
