import numpy as np

def rhs(t, y, params):
    """
    PFR with first-order reaction A -> B, first-order upwind spatial scheme.
    State: y = [C_A[0..N-1], C_B[0..N-1]]. Inlet C_A[-1]=CAin, C_B[-1]=CBin.
    """
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    N = len(y) // 2
    dz = L / N

    CA = y[:N]
    CB = y[N:2*N]

    dCA_dt = np.zeros(N)
    dCB_dt = np.zeros(N)

    for i in range(N):
        CA_upwind = CAin if i == 0 else CA[i-1]
        CB_upwind = CBin if i == 0 else CB[i-1]

        dCA_conv = -u * (CA[i] - CA_upwind) / dz
        dCB_conv = -u * (CB[i] - CB_upwind) / dz
        reaction = k * CA[i]

        dCA_dt[i] = dCA_conv - reaction
        dCB_dt[i] = dCB_conv + reaction

    return np.concatenate([dCA_dt, dCB_dt])
