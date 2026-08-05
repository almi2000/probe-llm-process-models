def rhs(t, y, params):
    u = params['u']  # Interstitial velocity (m/s)
    L = params['L']  # Length of the reactor (m)
    k = params['k']  # Reaction rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    N = 20  # Number of nodes
    dz = L / N  # Spatial discretization step
    
    dCAdt = [0] * N
    dCbdt = [0] * N
    
    for i in range(N):
        if i == 0:
            # Use inlet value as upwind neighbor for node 0
            CA_i_minus_1 = CAin
            CB_i_minus_1 = CBin
        else:
            CA_i_minus_1 = y[i-1]
            CB_i_minus_1 = y[N + i-1]
        
        dCAdt[i] = -u * (y[i] - CA_i_minus_1) / dz - k * y[i]
        dCbdt[i] = -u * (y[N + i] - CB_i_minus_1) / dz + k * y[i]
    
    return dCAdt + dCbdt