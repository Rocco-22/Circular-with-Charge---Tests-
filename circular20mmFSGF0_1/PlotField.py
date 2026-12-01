import numpy as np
import matplotlib.pyplot as plt

def ReadFile(name):
    d = np.loadtxt(name)
    return d[0, 1:], d[1:, 0], d[1:, 1:]     # X, Y, M[j, i]


def ReadPhi(PhiData):

    L = open(PhiData).read().splitlines()
    
    nx0,Nx,ny0,Ny = [int(x) for x in L[0].split()[0:4]]
    Nx,Ny = Nx-nx0, Ny-ny0

    ix = 2
    iy = ix + Nx + 1
    ip = iy + Ny + 1 + 6
    X = np.array([float(x.split()[0]) for x in L[ix:ix+Nx+1]]) 
    Y = np.array([float(x.split()[0]) for x in L[iy:iy+Ny+1]])
    Phi = np.array([float(x.split()[0]) for x in L[ip:ip+(Nx+1)*(Ny+1)]]).reshape(Ny+1,Nx+1)
    return X,Y,Phi


X, Y, Phi = ReadFile('PhiMatrix.dat')
_, _, dx  = ReadFile('dxPhiMatrix.dat')
_, _, dy  = ReadFile('dyPhiMatrix.dat')


#X,Y,Phi=ReadPhi('PhiData')

Ex, Ey = -dx, -dy                             # E = -grad(Phi)
X, Y = 1000*X, 1000*Y                         # convert to mm
# Deep-metal nodes are exactly 0 in both components: hide them
mask = (dx == 0) & (dy == 0)
Phi = np.ma.array(Phi, mask=mask) 
Ex = np.ma.array(Ex, mask=mask)
Ey = np.ma.array(Ey, mask=mask)

fig, ax = plt.subplots(figsize=(7, 7))
ax.contour(X, Y, Phi, 20, colors='black', linewidths=0.5)
ax.streamplot(X, Y, Ex, Ey, density=0.6, color='b', linewidth=0.7,broken_streamlines=False,arrowstyle='-')
ax.set_xlabel('x [mm]'); ax.set_ylabel('y [mm]')
ax.ticklabel_format(style='plain', axis='both', scilimits=(0, 0))
plt.savefig('fieldlines.png', dpi=200)