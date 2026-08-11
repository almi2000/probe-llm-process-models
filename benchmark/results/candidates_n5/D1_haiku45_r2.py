import numpy as np

def rhs(t, y, params):
    """
    PFR with first-order reaction A -> B, first-order upwind FD, N=20 nodes.
    State: y = [C_A[0:N], C_B[0:N]].
    """
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    N = 20
    dz = L / N

    C_A = y[:N]
    C_B = y[N:2*N]

    dC_A_dt = np.zeros(N)
    dC_B_dt = np.zeros(N)

    for i in range(N):
        if i == 0:
            dC_A_dt[i] = -u * (C_A[i] - CAin) / dz - k * C_A[i]
            dC_B_dt[i] = -u * (C_B[i] - CBin) / dz + k * C_A[i]
        else:
            dC_A_dt[i] = -u * (C_A[i] - C_A[i-1]) / dz - k * C_A[i]
            dC_B_dt[i] = -u * (C_B[i] - C_B[i-1]) / dz + k * C_A[i]

    return np.concatenate([dC_A_dt, dC_B_dt])
