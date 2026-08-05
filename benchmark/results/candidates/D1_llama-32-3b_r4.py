import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, y, params):
    # Unpack parameters
    u, L, k, CAin, CBin = params['u'], params['L'], params['k'], params['CAin'], params['CBin']
    
    # Discretize space into N=20 equal cell-centered nodes with spacing dz=L/N
    N = 20
    dz = L / N
    
    # Unpack state vector y
    C_A, C_B = y[:N], y[N:]
    
    # Compute spatial derivatives using first-order upwind finite difference
    dC_A_dz = np.zeros(N)
    for i in range(1, N):
        dC_A_dz[i] = (C_A[i] - C_A[i-1]) / dz
    
    # Compute time derivative of C_A at node 0 using the inlet value as upwind neighbor
    dC_A_dt_0 = -(u * CAin) / dz
    
    # Compute time derivatives of C_B at all nodes
    dC_B_dz = np.zeros(N)
    for i in range(1, N):
        dC_B_dz[i] = (C_B[i] - C_B[i-1]) / dz
    
    # Compute time derivative of C_A and C_B using the given PDEs
    dC_A_dt = -(u * dC_A_dz) - k * C_A
    dC_B_dt = -(u * dC_B_dz) + k * C_A
    
    # Return time derivatives as a vector in the same order as state vector y
    return np.concatenate((dC_A_dt_0, dC_A_dt[1:], dC_B_dt))