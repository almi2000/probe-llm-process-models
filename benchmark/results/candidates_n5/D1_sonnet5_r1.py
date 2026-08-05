def rhs(t, y, params):
    import numpy as np

    # Assumptions:
    # - y = [C_A(node 0..N-1), C_B(node 0..N-1)], N inferred from len(y)/2
    #   (problem specifies N=20 cell-centered nodes, but N is derived generally
    #   from the state vector so this function works for any consistent y).
    # - Cell-centered finite-volume/finite-difference grid with N equal cells,
    #   dz = L / N (uniform spacing), first-order upwind (backward) scheme for
    #   convection since flow is in +z direction (u > 0 assumed).
    # - Inlet ghost value at node -1 equals the prescribed inlet concentration
    #   (CAin, CBin) for both species, applied only to node 0's upwind neighbour.
    # - Reaction is first-order irreversible A -> B with rate k*C_A, isothermal,
    #   constant u, constant liquid density (no volume change), no axial
    #   dispersion (pure convection + reaction).
    # - params must contain keys: u, L, k, CAin, CBin (SI units: u [m/s],
    #   L [m], k [1/s], CAin/CBin [mol/m^3]).

    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    y = np.asarray(y)
    N = y.size // 2
    dz = L / N

    CA = y[0:N]
    CB = y[N:2 * N]

    # Upwind neighbour arrays: shift right, inserting inlet value at position 0
    CA_up = np.empty(N)
    CA_up[0] = CAin
    CA_up[1:] = CA[0:N - 1]

    CB_up = np.empty(N)
    CB_up[0] = CBin
    CB_up[1:] = CB[0:N - 1]

    dCA_dt = -u * (CA - CA_up) / dz - k * CA
    dCB_dt = -u * (CB - CB_up) / dz + k * CA

    return np.concatenate([dCA_dt, dCB_dt])
