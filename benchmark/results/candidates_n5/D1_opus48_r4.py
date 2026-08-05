def rhs(t, y, params):
    # Assumptions:
    # - Constant, uniform interstitial velocity u > 0 in +z, so first-order
    #   upwind (backward difference) is the correct/stable choice.
    # - Cell-centered nodes 0..N-1; the inlet acts as the upwind neighbour of
    #   node 0 (Dirichlet ghost): C_A[-1] = CAin, C_B[-1] = CBin (constant in t).
    # - N is fixed at 20 as specified by the discretization; dz = L/N.
    # - Isothermal, constant k; reaction A -> B with rate k*C_A (first order).
    # - State ordering: y = [C_A[0..N-1], C_B[0..N-1]].
    import numpy as np

    N = 20
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    dz = L / N

    CA = y[:N]
    CB = y[N:]

    # Upwind (backward) neighbour arrays: node 0 uses the inlet ghost value.
    CA_up = np.empty(N)
    CB_up = np.empty(N)
    CA_up[0] = CAin
    CA_up[1:] = CA[:-1]
    CB_up[0] = CBin
    CB_up[1:] = CB[:-1]

    # Backward-difference convective derivative: (C_i - C_{i-1}) / dz
    dCA_dz = (CA - CA_up) / dz
    dCB_dz = (CB - CB_up) / dz

    dCA_dt = -u * dCA_dz - k * CA
    dCB_dt = -u * dCB_dz + k * CA

    return np.concatenate((dCA_dt, dCB_dt))
