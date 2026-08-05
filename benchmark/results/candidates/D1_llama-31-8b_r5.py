import numpy as np

def rhs(t, y, params):
    N = int(len(y)/2)  # number of nodes in PFR
    u, L, k, CAin, CBin = params['u'], params['L'], params['k'], params['CAin'], params['CBin']
    
    # discretize space into N equal cell-centered nodes with spacing dz=L/N
    dz = L / N
    
    # initialize arrays to store derivatives of C_A and C_B at each node
    dC_Adz = np.zeros(N)
    dC_Bdz = np.zeros(N)
    
    for i in range(1, N):  # loop over nodes 1..N-1 (skip inlet node)
        dC_Adz[i] = -u * (y[N+i] - y[N+i-1]) / dz  # first-order upwind finite difference
        dC_Bdz[i] = u * (y[N+i] - y[N+i-1]) / dz
    
    # add reaction term to derivatives at each node
    for i in range(N):
        dC_Adz[i] -= k * y[N+i]
        dC_Bdz[i] += k * y[N+i]
    
    # set inlet boundary conditions (upwind neighbours of node 0)
    dC_Adz[0] = -u * CAin / dz
    dC_Bdz[0] = u * CBin / dz
    
    # assemble derivatives into output vector dydt
    dydt = np.concatenate((dC_Adz, dC_Bdz))
    
    return dydt