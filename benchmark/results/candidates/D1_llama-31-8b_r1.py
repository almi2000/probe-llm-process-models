import numpy as np

def rhs(t, y, params):
    u = params['u']  # m/s
    L = params['L']  # m
    k = params['k']  # 1/s
    CAin = params['CAin']  # mol/m^3
    CBin = params['CBin']  # mol/m^3

    N = int(L / (params['dz']))  # number of nodes
    dz = L / N  # m
    C_A = y[:N]  # mol/m^3
    C_B = y[N:]  # mol/m^3

    dCdt_A = np.zeros(N)
    dCdt_B = np.zeros(N)

    for i in range(N):
        if i == 0:  # inlet boundary condition
            dCdt_A[i] = -u * (CAin - C_A[0]) / dz - k * C_A[0]
            dCdt_B[i] = -u * (CBin - C_B[0]) / dz + k * C_A[0]
        else:
            dCdt_A[i] = -u * (C_A[i] - C_A[i-1]) / dz - k * C_A[i]
            dCdt_B[i] = -u * (C_B[i] - C_B[i-1]) / dz + k * C_A[i]

    return np.concatenate((dCdt_A, dCdt_B))