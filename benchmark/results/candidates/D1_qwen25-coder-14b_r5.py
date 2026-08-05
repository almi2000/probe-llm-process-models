import numpy as np

def rhs(t, y, params):
    u = params['u']  # interstitial velocity in m/s
    L = params['L']  # length of the reactor in meters
    k = params['k']  # reaction rate constant in 1/s
    CAin = params['CAin']  # inlet concentration of A in mol/m^3
    CBin = params['CBin']  # inlet concentration of B in mol/m^3
    
    N = 20  # number of nodes
    dz = L / N  # spatial step size
    
    CA = y[:N]  # concentrations of A at each node
    CB = y[N:]  # concentrations of B at each node
    
    dCA_dt = np.zeros_like(CA)
    dCB_dt = np.zeros_like(CB)
    
    for i in range(N):
        if i == 0:
            # Use inlet values as upwind neighbors for the first node
            CA_upwind = CAin
            CB_upwind = CBin
        else:
            CA_upwind = CA[i-1]
            CB_upwind = CB[i-1]
        
        dCA_dt[i] = -u * (CA[i] - CA_upwind) / dz - k * CA[i]
        dCB_dt[i] = -u * (CB[i] - CB_upwind) / dz + k * CA[i]
    
    return np.concatenate((dCA_dt, dCB_dt))