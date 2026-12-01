import numpy as np
import matplotlib.pyplot as plt
import scipy as sp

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

def read_gitterfuellung(grid_file, eps_file):
    """
    Port of MakeMaterial. Returns (Xp, Yp, Metal): grid planes X[0..nx+1],
    Y[0..ny+1] and Metal[j,i] (cells 0..nx, 0..ny) of the plane iz = nz/2.
    """
    with open(grid_file) as f:
        L = f.read().splitlines()
    nx, ny, nz = (int(t) for t in L[0].split()[:3])
    p = 2
    Xp = np.array([float(L[p+i].split()[0]) for i in range(nx+2)]); p += nx+2
    Yp = np.array([float(L[p+i].split()[0]) for i in range(ny+2)]); p += ny+2
    p += nz+2                                        # z planes, not used
    Mat = np.zeros((ny+1, nx+1), int)
    for k in range(nz//2 + 1):
        for j in range(ny+1):
            i = 0
            while i <= nx:
                nrun, mat = (int(t) for t in L[p].split()[:2]); p += 1
                if i + nrun - 1 > nx:
                    raise ValueError("run exceeds row")
                if k == nz//2:
                    Mat[j, i:i+nrun] = mat
                i += nrun
    epsr = np.ones(11)
    with open(eps_file) as f:
        E = f.read().splitlines()
    for line in E[1:1+int(E[0].split()[0])]:
        t = line.split()
        epsr[int(t[0])] = float(t[1])
    return Xp, Yp, epsr[Mat] > 1e10

def node_masks(M):
    Mp = np.pad(M, ((1, 0), (1, 0)))
    fixed = Mp[1:, 1:] | Mp[1:, :-1] | Mp[:-1, :-1] | Mp[:-1, 1:]
    fixed[:, -1] = True
    fixed[-1, :] = True
    Fp = np.pad(fixed, 1, constant_values=True)
    deep = fixed & Fp[1:-1, 2:] & Fp[1:-1, :-2] & Fp[2:, 1:-1] & Fp[:-2, 1:-1]
    deep[:, -1] = True
    deep[-1, :] = True
    return fixed, deep

def _diff(P, dp, h, axis):
    lo = np.zeros_like(dp)
    hi = np.zeros_like(dp)
    if axis == 1:
        lo[:, 1:] = ~dp[:, :-1]
        hi[:, :-1] = ~dp[:, 1:]
    else:
        lo[1:, :] = ~dp[:-1, :]
        hi[:-1, :] = ~dp[1:, :]
    Pp = np.roll(P, -1, axis=axis)
    Pm = np.roll(P, 1, axis=axis)
    d = np.where(lo & hi, (Pp - Pm) / (2*h),
        np.where(hi, (Pp - P) / h,
        np.where(lo, (P - Pm) / h, 0.0)))
    d[dp] = 0.0
    return d
 
 
def gradient(Phi, deep, h):
    """One-sided/central differences that never use a deep-metal node."""
    return _diff(Phi, deep, h, 1), _diff(Phi, deep, h, 0)     # dPhi/dx, dPhi/dy