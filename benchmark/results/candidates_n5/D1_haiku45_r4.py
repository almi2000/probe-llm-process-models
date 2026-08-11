def rhs(t, y, params):
    """
    PFR with first-order reaction A -> B, first-order upwind (backward) difference.
    State: y = [C_A[0..N-1], C_B[0..N-1]].
    """
    N = len(y) // 2

    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dz = L / N

    C_A = y[:N]
    C_B = y[N:2*N]

    dydt = [0.0] * (2 * N)

    for i in range(N):
        if i == 0:
            dC_A_dz = (C_A[i] - CAin) / dz
        else:
            dC_A_dz = (C_A[i] - C_A[i-1]) / dz
        dydt[i] = -u * dC_A_dz - k * C_A[i]

    for i in range(N):
        if i == 0:
            dC_B_dz = (C_B[i] - CBin) / dz
        else:
            dC_B_dz = (C_B[i] - C_B[i-1]) / dz
        dydt[N + i] = -u * dC_B_dz + k * C_A[i]

    return dydt
