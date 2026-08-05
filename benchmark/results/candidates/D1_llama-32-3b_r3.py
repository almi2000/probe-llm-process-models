import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, y, params):
    # Unpack parameters and state vector
    u, L, k, CAin, CBin = params['u'], params['L'], params['k'], params['CAin'], params['CBin']
    
    # Discretize space into N=20 equal cell-centered nodes with spacing dz=L/N
    N = 20
    dz = L / N
    
    # Calculate the time derivatives of C_A and C_B at each node i
    dC_A_dt = np.zeros(N)
    dC_B_dt = np.zeros(N)
    
    for i in range(N):
        if i == 0:  # Inlet boundary condition, use upwind value from node -1
            dC_A_dt[i] = -u * (CAin - y[-2]) / dz - k * y[0]
        else:
            dC_A_dt[i] = -u * (y[i-1] - y[i]) / dz - k * y[i]
        
        if i == 0:  # Inlet boundary condition, use upwind value from node -1
            dC_B_dt[i] = u * (CBin - y[-2]) / dz + k * y[0]
        else:
            dC_B_dt[i] = u * (y[i-1] - y[i]) / dz + k * y[i]
    
    # Return the time derivatives as a vector
    return np.concatenate((dC_A_dt, dC_B_dt))