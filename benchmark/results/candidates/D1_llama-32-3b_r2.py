import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, y, params):
    # Define parameters
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Discretize space into N=20 equal cell-centered nodes with spacing dz=L/N
    N = 20
    dz = L / N

    # Unpack state vector y
    C_A, C_B = y[:N], y[N:]

    # Compute the time derivatives using finite differences
    dC_A_dt = np.zeros(N)
    dC_B_dt = np.zeros(N)

    for i in range(1, N):
        # Use FIRST-ORDER UPWIND (backward) finite difference for convective term at node i
        C_i_upwind = CAin  # Inlet value as upwind neighbor of node 0

        dC_A_dt[i] = -u * (C_A[i] - C_i_upwind) / dz - k * C_A[i]

    for i in range(N):
        # Use FIRST-ORDER UPWIND (backward) finite difference for convective term at node i
        C_B[i_upwind] = CBin  # Inlet value as upwind neighbor of node 0

        dC_B_dt[i] = -u * (C_B[i] - C_i_upwind) / dz + k * C_A[i]

    return np.concatenate((dC_A_dt, dC_B_dt))