def rhs(t, y, params):
    """
    RHS for isothermal PFR with first-order upwind discretization.
    Assumptions: constant u, first-order A->B, no axial dispersion, inlet as upwind neighbour.
    """
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    N = 20
    dz = L / N

    CA = y[:N]
    CB = y[N:2*N]

    dydt = [0.0] * (2 * N)

    for i in range(N):
        CA_upstream = CAin if i == 0 else CA[i-1]
        dydt[i] = -u * (CA[i] - CA_upstream) / dz - k * CA[i]

    for i in range(N):
        CB_upstream = CBin if i == 0 else CB[i-1]
        dydt[N + i] = -u * (CB[i] - CB_upstream) / dz + k * CA[i]

    return dydt
