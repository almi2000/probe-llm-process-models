def rhs(t, y, params):
    # Extract parameters
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    N = 20
    dz = L / N

    # Initialize derivative vector
    dydt = [0.0] * (2 * N)

    # Discretize state vector: first N elements are C_A, next N are C_B
    C_A = y[:N]
    C_B = y[N:]

    # Compute dC_A/dt for each node i (0 to N-1)
    for i in range(N):
        # First-order upwind (backward) for dC/dz: (C_i - C_{i-1})/dz
        # For i=0, use inlet value as C_{-1}
        if i == 0:
            dC_A_dz = (C_A[0] - CAin) / dz
        else:
            dC_A_dz = (C_A[i] - C_A[i-1]) / dz

        # Reaction term: -k * C_A
        dydt[i] = -u * dC_A_dz - k * C_A[i]

    # Compute dC_B/dt for each node i (0 to N-1)
    for i in range(N):
        # First-order upwind (backward) for dC/dz
        if i == 0:
            dC_B_dz = (C_B[0] - CBin) / dz
        else:
            dC_B_dz = (C_B[i] - C_B[i-1]) / dz

        # Reaction term: +k * C_A
        dydt[N + i] = -u * dC_B_dz + k * C_A[i]

    return dydt