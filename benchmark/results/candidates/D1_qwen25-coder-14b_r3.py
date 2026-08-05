def rhs(t, y, params):
    u = params['u']  # Velocity in m/s
    L = params['L']  # Length of reactor in meters
    k = params['k']  # Reaction rate constant in 1/s
    CAin = params['CAin']  # Inlet concentration of A in mol/m^3
    CBin = params['CBin']  # Inlet concentration of B in mol/m^3
    
    N = len(y) // 2  # Number of nodes for each species
    dz = L / N  # Node spacing
    
    dCAdt = [0] * N
    dCbdt = [0] * N
    
    # Boundary conditions
    CA_upwind = CAin
    CB_upwind = CBin
    
    # Loop over all nodes for species A and B
    for i in range(N):
        if i == 0:
            # Use inlet concentration as upwind value at node 0
            dCAdt[i] = -u * (y[i] - CA_upwind) / dz - k * y[i]
            dCbdt[i] = -u * (y[N + i] - CB_upwind) / dz + k * y[i]
        else:
            # Use previous node as upwind value for interior nodes
            dCAdt[i] = -u * (y[i] - y[i-1]) / dz - k * y[i]
            dCbdt[i] = -u * (y[N + i] - y[N + i-1]) / dz + k * y[i]
    
    # Concatenate derivatives for A and B
    dydt = dCAdt + dCbdt
    
    return dydt