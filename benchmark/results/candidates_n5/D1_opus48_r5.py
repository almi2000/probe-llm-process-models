def rhs(t, y, params):
    # First-order irreversible reaction A -> B in an isothermal PFR,
    # discretized with N cell-centered nodes and first-order upwind
    # (backward) finite differences for the convective term.
    # Assumptions:
    #   - Flow is strictly in +z with u >= 0, so the upwind neighbour of
    #     node i is node i-1 (backward difference); this matches the
    #     stated inlet/upwind BC without needing to check the sign of u.
    #   - Inlet (Dirichlet) BC is imposed as the upwind ghost value of
    #     node 0: C_A[-1] = CAin, C_B[-1] = CBin (constant in time).
    #   - N is fixed at 20 as specified; dz = L / N (uniform spacing).
    #   - The reaction is first order in C_A with rate k*C_A (mol/m^3/s);
    #     it consumes A and produces B stoichiometrically 1:1.
    #   - State ordering: y = [C_A[0..N-1], C_B[0..N-1]] (mol/m^3).
    #   - No axial diffusion/dispersion (pure convection-reaction).
    import numpy as np

    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    N = 20
    dz = L / N

    y = np.asarray(y, dtype=float)
    CA = y[:N]
    CB = y[N:2 * N]

    # Upwind (backward) neighbour values: node i uses node i-1,
    # with the inlet value acting as the ghost neighbour of node 0.
    CA_up = np.empty(N)
    CB_up = np.empty(N)
    CA_up[0] = CAin
    CB_up[0] = CBin
    CA_up[1:] = CA[:-1]
    CB_up[1:] = CB[:-1]

    # Convective term dC/dz ~ (C_i - C_{i-1}) / dz
    dCA_dz = (CA - CA_up) / dz
    dCB_dz = (CB - CB_up) / dz

    # Reaction rate at each node
    r = k * CA

    dCA_dt = -u * dCA_dz - r
    dCB_dt = -u * dCB_dz + r

    dydt = np.empty(2 * N)
    dydt[:N] = dCA_dt
    dydt[N:2 * N] = dCB_dt
    return dydt
