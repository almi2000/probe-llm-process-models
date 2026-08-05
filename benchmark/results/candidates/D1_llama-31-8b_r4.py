import numpy as np

def rhs(t, y, params):
    u = params['u']  # m/s
    L = params['L']  # m
    k = params['k']  # s^-1
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3
    N = len(y) // 2  # number of nodes

    dz = L / N  # m, cell spacing
    C_A = y[:N]  # mol/m^3, A concentrations at nodes
    C_B = y[N:]  # mol/m^3, B concentrations at nodes

    dCdt_A = np.zeros(N)  # time derivatives of A concentrations
    dCdt_B = np.zeros(N)  # time derivatives of B concentrations

    for i in range(1, N):  # skip node 0 (inlet)
        dCdt_A[i] = -u * (C_A[i] - C_A[i-1]) / dz - k * C_A[i]
        dCdt_B[i] = -u * (C_B[i] - C_B[i-1]) / dz + k * C_A[i]

    # apply inlet boundary conditions for time derivatives at node 0
    dCdt_A[0] = -k * CAin
    dCdt_B[0] = k * CAin

    return np.concatenate((dCdt_A, dCdt_B))