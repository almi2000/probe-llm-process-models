import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, y, params):
    # Unpack parameters and state vector
    u, L, k, CAin, CBin = params['u'], params['L'], params['k'], params['CAin'], params['CBin']
    
    # Discretize space into N=20 equal cell-centered nodes with spacing dz=L/N
    N = 20
    dz = L / N
    
    # Unpack state vector y = [C_A at nodes 0..N-1, then C_B at nodes 0..N-1]
    CA, CB = y[:N], y[N:]
    
    # Calculate convective terms using FIRST-ORDER UPWIND (backward) finite difference
    dCA_dt = -u * np.diff(CA) / dz + u * CA[0]  # Upwind term at node 0 is inlet value
    dB_dt = -u * np.diff(CB) / dz + u * CB[0]
    
    # Return time derivatives of state vector components
    return [dCA_dt, dB_dt]