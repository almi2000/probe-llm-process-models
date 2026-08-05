def rhs(t, y, params):
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    N = 20  # Number of nodes
    dz = L / N
    
    dCAdt = [0] * N
    dBdt = [0] * N
    
    for i in range(N):
        if i == 0:
            C_A_prev = CAin  # Inlet boundary condition for A
            C_B_prev = CBin  # Inlet boundary condition for B
        else:
            C_A_prev = y[i-1]
            C_B_prev = y[N+i-1]
        
        dCAdt[i] = -u * (y[i] - C_A_prev) / dz - k * y[i]
        dBdt[i] = -u * (y[N+i] - C_B_prev) / dz + k * y[i]
    
    return dCAdt + dBdt