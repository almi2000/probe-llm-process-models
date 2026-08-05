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

    # Discretize C_A and C_B: y[0:N] = C_A, y[N:2*N] = C_B
    C_A = y[:N]
    C_B = y[N:]

    # First-order upwind (backward) for dC/dz: (C_i - C_{i-1})/dz
    # For node i=0, use inlet value as upwind neighbor
    for i in range(N):
        # dC_A/dt = -u * dC_A/dz - k * C_A
        # dC_B/dt = -u * dC_B/dz + k * C_A
        if i == 0:
            # Upwind neighbor for node 0 is inlet value
            dC_A_dz = (C_A[0] - CAin) / dz
            dC_B_dz = (C_B[0] - CBin) / dz
        else:
            # Use backward difference: (C_i - C_{i-1}) / dz
            dC_A_dz = (C_A[i] - C_A[i-1]) / dz
            dC_B_dz = (C_B[i] - C_B[i-1]) / dz

        # Compute time derivatives
        dydt[i] = -u * dC_A_dz - k * C_A[i]
        dydt[i + N] = -u * dC_B_dz + k * C_A[i]

    return dydt