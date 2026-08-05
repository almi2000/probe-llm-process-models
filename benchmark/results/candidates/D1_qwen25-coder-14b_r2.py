def rhs(t, y, params):
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    N = 20
    dz = L / N
    
    # Initialize derivative arrays for C_A and C_B
    dCAdt = [0] * N
    dCbdt = [0] * N
    
    # Loop over nodes to compute derivatives using first-order upwind scheme
    for i in range(N):
        if i == 0:
            # Use inlet conditions as upwind values at node 0
            C_A_upwind = CAin
            C_B_upwind = CBin
        else:
            C_A_upwind = y[i-1]
            C_B_upwind = y[N+i-1]
        
        # Compute derivatives for species A and B
        dCAdt[i] = -u * (y[i] - C_A_upwind) / dz - k * y[i]
        dCbdt[i] = -u * (y[N+i] - C_B_upwind) / dz + k * y[i]
    
    # Concatenate derivatives for both species
    dydt = dCAdt + dCbdt
    
    return dydt