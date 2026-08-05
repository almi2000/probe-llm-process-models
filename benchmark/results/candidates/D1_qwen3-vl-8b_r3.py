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

    # Extract C_A and C_B arrays
    CA = y[:N]
    CB = y[N:]

    # Compute dC_A/dt and dC_B/dt for each node
    for i in range(N):
        # First-order upwind (backward) for dC/dz: (C_i - C_{i-1})/dz
        # For node 0, use inlet value as C_{-1}
        if i == 0:
            dC_A_dz = (CA[i] - CAin) / dz
            dC_B_dz = (CB[i] - CBin) / dz
        else:
            dC_A_dz = (CA[i] - CA[i-1]) / dz
            dC_B_dz = (CB[i] - CB[i-1]) / dz

        # Reaction terms
        dC_A_dt = -u * dC_A_dz - k * CA[i]
        dC_B_dt = -u * dC_B_dz + k * CA[i]

        # Assign to derivative vector
        dydt[i] = dC_A_dt
        dydt[N + i] = dC_B_dt

    return dydt