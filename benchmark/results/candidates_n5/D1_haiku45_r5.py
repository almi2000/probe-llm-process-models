def rhs(t, y, params):
    """
    RHS for isothermal PFR with first-order reaction A -> B.
    State: y = [C_A[0:N], C_B[0:N]]. First-order upwind on convective term.
    """
    import numpy as np

    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    N = 20
    dz = L / N

    CA = y[:N]
    CB = y[N:2*N]

    dCA_dt = np.zeros(N)
    dCB_dt = np.zeros(N)

    for i in range(N):
        CA_upwind = CAin if i == 0 else CA[i-1]
        CB_upwind = CBin if i == 0 else CB[i-1]

        conv_CA = -u * (CA[i] - CA_upwind) / dz
        conv_CB = -u * (CB[i] - CB_upwind) / dz
        reaction = k * CA[i]

        dCA_dt[i] = conv_CA - reaction
        dCB_dt[i] = conv_CB + reaction

    return np.concatenate([dCA_dt, dCB_dt])
