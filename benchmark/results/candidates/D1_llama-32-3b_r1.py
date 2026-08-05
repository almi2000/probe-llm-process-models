import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, y, params):
    # Unpack parameters from input dictionary
    u, L, k, CAin, CBin = params['u'], params['L'], params['k'], params['CAin'], params['CBin']
    
    # Discretize space into N=20 equal cell-centered nodes with spacing dz=L/N
    N = 20
    dz = L / N
    
    # Unpack state vector y
    C_A, C_B = y[:N], y[N:]
    
    # Calculate convective terms using first-order upwind finite difference
    dC_A_dt = -u * (np.roll(C_A, -1) - C_A) / dz  # Inlet value is the upwind neighbor of node 0
    dC_B_dt = u * (np.roll(C_B, -1) - C_B) / dz
    
    # Calculate reaction terms
    dC_A_dt += k * C_A
    dC_B_dt -= k * C_A
    
    # Return time derivatives as a vector of shape (2*N,)
    return np.concatenate((dC_A_dt, dC_B_dt))