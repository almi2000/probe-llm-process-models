def rhs(t, y, params):
    # Assumptions:
    #  - y is a flat array/list of length 2N: first N entries are C_A at nodes
    #    0..N-1, next N entries are C_B at nodes 0..N-1 (mol/m^3).
    #  - N is fixed at 20 cell-centered nodes; dz = L/N.
    #  - Isothermal, constant interstitial velocity u > 0 in +z, so first-order
    #    UPWIND (backward) differencing is used for dC/dz: (C_i - C_{i-1})/dz.
    #  - Upwind neighbour of node 0 is the inlet: C_A[-1]=CAin, C_B[-1]=CBin
    #    (Dirichlet inlet). Outlet needs no BC with pure backward upwinding.
    #  - Irreversible first-order reaction A->B with rate k*C_A (k>=0).
    #  - SI units throughout (m, s, mol/m^3, 1/s).
    import numpy as np

    N = 20
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dz = L / N

    y = np.asarray(y, dtype=float)
    CA = y[:N]
    CB = y[N:2 * N]

    # Upwind (backward) neighbour concentrations: shift by one, inject inlet at node 0.
    CA_up = np.empty(N)
    CB_up = np.empty(N)
    CA_up[0] = CAin
    CB_up[0] = CBin
    CA_up[1:] = CA[:-1]
    CB_up[1:] = CB[:-1]

    # Convective term (first-order upwind) and reaction source/sink.
    dCA_dz = (CA - CA_up) / dz
    dCB_dz = (CB - CB_up) / dz

    rA = k * CA
    dCA_dt = -u * dCA_dz - rA
    dCB_dt = -u * dCB_dz + rA

    return np.concatenate((dCA_dt, dCB_dt))
