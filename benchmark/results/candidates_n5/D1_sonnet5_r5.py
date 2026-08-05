def rhs(t, y, params):
    import numpy as np

    # --- Assumptions ---
    # 1) y = [CA_0..CA_{N-1], CB_0..CB_{N-1}] with N inferred from len(y)//2
    #    (N=20 per problem statement; cell-centered nodes, dz = L/N).
    # 2) First-order upwind (backward) FD for convection: dC/dz|_i ~= (C_i - C_{i-1})/dz.
    # 3) Node 0's upstream neighbour is the inlet boundary value (ghost node),
    #    i.e. C_A[-1] = CAin, C_B[-1] = CBin (Dirichlet inlet BC).
    # 4) u, k are constant (isothermal, incompressible liquid, first-order
    #    homogeneous reaction A -> B), no axial dispersion/diffusion term.
    # 5) params supplies SI-consistent values.

    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    y = np.asarray(y, dtype=float)
    N = y.size // 2
    dz = L / N

    CA = y[:N]
    CB = y[N:]

    # Upwind (upstream) neighbour arrays, inlet BC feeds node 0's ghost value
    CA_up = np.empty(N)
    CA_up[0] = CAin
    CA_up[1:] = CA[:-1]

    CB_up = np.empty(N)
    CB_up[0] = CBin
    CB_up[1:] = CB[:-1]

    dCA_dt = -u * (CA - CA_up) / dz - k * CA
    dCB_dt = -u * (CB - CB_up) / dz + k * CA

    return np.concatenate([dCA_dt, dCB_dt])
