import numpy as np

def read_positions(file_name):
    pos = np.loadtxt(file_name)
    natoms = pos.shape[0]
    return pos,natoms