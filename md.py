import numpy as np
from m_positions import read_positions
from costants import EPS, SIGMA, R_C, MASS_AG, KB, AMU_A2_FS2_TO_EV
from m_neighbours import calc_nbrs
from m_potential import phi_LJ, calc_epot

# Read the file saved in the repo
file_name = "fcc100a256.txt"
pos,natoms = read_positions(file_name)
print("shape:", pos.shape, "number of atoms:", natoms)

#Compute the minimum distance
diff = pos[:, None, :] - pos[None, :, :]
r=np.sqrt(np.sum(diff**2, axis=2))
r_min = np.min(r[r>0])
print("minimum distance:",r_min)

#Check if the value is in accordance with what we expected for the system
tolerance = 1e-5
r_min_expected = 2.941847 #Å
if np.abs(r_min - r_min_expected)<=tolerance:
    print("ok")
else:
    print("not good")

# We apply the function calc_nbrs to compute the number of neighbours and the indexes of the neighbours for the selected file
nnbrs, whichnbr = calc_nbrs(pos, natoms, R_C)
# print("Number of neighbours:", nnbrs)
# print("Which neigbours:", whichnbr)
#Show for each atom its neighbours
# for i in range(natoms):
#     print("Atom:", i, "neighbours:", whichnbr[i, :nnbrs[i]])

# Run some tests to see if the results are aligned to the expected results
print(np.max(nnbrs)) #It must be equal to 18: 12 first neighbours and 6 second.

print(nnbrs[1], whichnbr[1, :nnbrs[1]]) #It must be 6: we are looking to the (0, 0,0 atom)       

# Test to show that the atom i is a enighbour of all his neighbours
n_false = 0
for i in range(natoms):
    for k in range(nnbrs[i]):         # k = position in the row of i: 0, 1, ..., nnbrs[i]-1
        j = whichnbr[i, k]                  # label stored at position k of row i
        if i not in whichnbr[j, :nnbrs[j]]:      
            n_false += 1
print("asymmetric pairs:", n_false)   # expected: 0

# Now we use the epot module to compute the total energy between in the cluster, we use a loop approach again.
epot = calc_epot(pos, natoms, nnbrs, whichnbr, EPS, SIGMA)
print("epot:", epot)
epot_expected = -453.4502   # eV, independent vectorized calculation
print("epot/natoms:", epot/natoms)
print("ok?", abs(epot - epot_expected) < 1e-4)