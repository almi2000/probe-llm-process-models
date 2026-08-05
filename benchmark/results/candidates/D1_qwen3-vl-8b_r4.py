def rhs(t, y, params):
    # Extract parameters
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    N = 20
    dz = L / N

    # Initialize derivative vector (2N elements: first N for dC_A/dt, next N for dC_B/dt)
    dydt = [0.0] * (2 * N)

    # Discretize state vector: y[0:N] = C_A, y[N:2*N] = C_B
    C_A = y[:N]
    C_B = y[N:]

    # For each node i from 0 to N-1, compute dC_A/dt and dC_B/dt
    for i in range(N):
        # First-order upwind (backward) for dC/dz: (C_i - C_{i-1}) / dz
        # For node 0, use inlet value as upwind neighbor
        if i == 0:
            dC_A_dz = (C_A[0] - CAin) / dz
        else:
            dC_A_dz = (C_A[i] - C_A[i-1]) / dz

        # Reaction term: -k * C_A
        dydt[i] = -u * dC_A_dz - k * C_A[i]

        # For dC_B/dt
        if i == 0:
            dC_B_dz = (C_B[0] - CBin) / dz
        else:
            dC_B_dz = (C_B[i] - C_B[i-1]) / dz

        dydt[N + i] = -u * dC_B_dz + k * C_A[i]

    return dydt