def rhs(t, y, params):
    # Assumptions:
    # - N = 20 cell-centered nodes, uniform spacing dz = L / N
    # - State vector: y[0:N] = C_A at nodes 0..N-1, y[N:2N] = C_B at nodes 0..N-1
    # - First-order upwind (backward) differencing for convection since flow is +z
    #   (u > 0), using the given inlet boundary values as the "ghost" upwind
    #   neighbour of node 0 (Dirichlet inlet BC): C_A[-1] = CAin, C_B[-1] = CBin
    # - Reaction A -> B is first-order irreversible: rate = k * C_A, consuming A
    #   and producing B at the same molar rate (no volume change, isothermal,
    #   constant density/velocity u along the reactor)
    # - No diffusion/dispersion term (pure convection-reaction PDE as given)
    # - params supplies SI-consistent units

    import numpy as np

    N = 20
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dz = L / N

    y = np.asarray(y)
    CA = y[0:N]
    CB = y[N:2 * N]

    dCA_dt = np.empty(N)
    dCB_dt = np.empty(N)

    # Node 0: upwind neighbour is the inlet boundary value
    dCA_dz_0 = (CA[0] - CAin) / dz
    dCB_dz_0 = (CB[0] - CBin) / dz
    dCA_dt[0] = -u * dCA_dz_0 - k * CA[0]
    dCB_dt[0] = -u * dCB_dz_0 + k * CA[0]

    # Interior/remaining nodes: upwind neighbour is the previous node
    if N > 1:
        dCA_dz = (CA[1:] - CA[:-1]) / dz
        dCB_dz = (CB[1:] - CB[:-1]) / dz
        dCA_dt[1:] = -u * dCA_dz - k * CA[1:]
        dCB_dt[1:] = -u * dCB_dz + k * CA[1:]

    return np.concatenate([dCA_dt, dCB_dt])
