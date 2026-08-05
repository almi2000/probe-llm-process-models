import numpy as np

def rhs(t, y, params):
    # assume N=20 equal nodes in space with spacing dz=L/N
    N = 20
    
    u, L, k, CAin, CBin = params.values()
    
    # calculate cell spacings
    dz = L / (N - 1)
    
    # unpack state vector y into C_A and C_B arrays
    C_A = np.array(y[:N])  # mol/m^3 at nodes 0..N-1
    C_B = np.array(y[N:])  # mol/m^3 at nodes 0..N-1
    
    # create arrays for convective terms (using FIRST-ORDER UPWIND)
    dC_A_dz = np.zeros(N)  # convective term at each node i
    dC_B_dz = np.zeros(N)  # convective term at each node i
    
    # calculate convective terms at interior nodes (1..N-2)
    dC_A_dz[1:-1] = (C_A[1:-1] - C_A[:-2]) / dz
    dC_B_dz[1:-1] = (C_B[1:-1] - C_B[:-2]) / dz
    
    # handle convective term at node 0 using inlet values as upwind neighbours
    dC_A_dz[0] = (C_A[0] - CAin) / dz
    dC_B_dz[0] = (C_B[0] - CBin) / dz
    
    # calculate time derivatives of C_A and C_B at each node i
    dC_A_dt = -u * dC_A_dz - k * C_A  # mol/m^3/s at nodes 0..N-1
    dC_B_dt = -u * dC_B_dz + k * C_A  # mol/m^3/s at nodes 0..N-1
    
    # combine time derivatives into a single array
    dydt = np.concatenate((dC_A_dt, dC_B_dt))
    
    return dydt