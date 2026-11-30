import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def ReadPhi(PhiData):

    L = open(PhiData).read().splitlines()
    
    nx0,Nx,ny0,Ny = [int(x) for x in L[0].split()]
    Nx,Ny = Nx-nx0, Ny-ny0

    ix = 2
    iy = ix + Nx + 1
    ip = iy + Ny + 1 + 6

    X = np.array([float(x) for x in L[ix:ix+Nx].split()]) 
    Y = np.array([float(x) for x in L[iy:iy+Ny].split()])
    Phi = np.array([float(x) for x in L[ip:ip+(Nx+1)*(Ny+1)].split()]).reshape(Ny+1,Nx+1)
    return X,Y,Phi

def ReadMaterial(GridFile,EpsFile):
    L = open(GridFile).readlines().splitlines()
    nx,ny,z = [int(x) for x in L[0].split()]

Gd = (1/(2*np.pi))

Ex, Ey = -dx, -dy                             # E = -grad(Phi)
X, Y = 1000*X, 1000*Y                         # convert to mm
# Deep-metal nodes are exactly 0 in both components: hide them
mask = (dx == 0) & (dy == 0)
Phi = np.ma.array(Phi, mask=mask) 
Ex = np.ma.array(Ex, mask=mask)
Ey = np.ma.array(Ey, mask=mask)