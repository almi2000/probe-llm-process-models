import numpy as np

def rhs(t, y, params):
    u = params['u']  # m/s
    L = params['L']  # m
    N = len(y) // 2  # number of nodes
    k = params['k']  # 1/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    dz = L / N  # m, spacing between nodes
    dC_A_dt = np.zeros(N)
    dC_B_dt = np.zeros(N)

    for i in range(N):
        C_A_i = y[i]
        C_A_ip1 = y[i+1] if i < N-1 else CAin  # upwind neighbour of node i
        C_B_i = y[N+i]
        C_B_ip1 = y[N+i+1] if i < N-1 else CBin

        dC_A_dt[i] = -u * (C_A_i - C_A_ip1) / dz - k * C_A_i  # convective-reaction term
        dC_B_dt[i] = -u * (C_B_i - C_B_ip1) / dz + k * C_A_i

    return np.concatenate((dC_A_dt, dC_B_dt))