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

    # Define upwind neighbor for node 0 (backward first-order upwind)
    # C_A[-1] = CAin, C_B[-1] = CBin
    C_A_prev = CAin
    C_B_prev = CBin

    # Compute dC_A/dt for each node i (0 to N-1)
    for i in range(N):
        # Get current C_A and C_B at node i
        C_A = y[i]
        C_B = y[N + i]  # C_B at node i is at index N + i

        # Forward difference for convective term: (C_i - C_{i-1})/dz
        # For i=0, use upwind neighbor C_A_prev
        if i == 0:
            dC_A_conv = (C_A - C_A_prev) / dz
        else:
            dC_A_conv = (C_A - y[i-1]) / dz

        # Reaction term: -k * C_A
        dC_A_react = -k * C_A

        # Total derivative: dC_A/dt = -u * dC_A/dz - k * C_A
        dydt[i] = -u * dC_A_conv - k * C_A

    # Compute dC_B/dt for each node i (0 to N-1)
    for i in range(N):
        # Get current C_A and C_B at node i
        C_A = y[i]
        C_B = y[N + i]

        # Forward difference for convective term: (C_i - C_{i-1})/dz
        # For i=0, use upwind neighbor C_B_prev
        if i == 0:
            dC_B_conv = (C_B - C_B_prev) / dz
        else:
            dC_B_conv = (C_B - y[N + i - 1]) / dz

        # Reaction term: +k * C_A
        dC_B_react = k * C_A

        # Total derivative: dC_B/dt = -u * dC_B/dz + k * C_A
        dydt[N + i] = -u * dC_B_conv + k * C_A

    return dydt