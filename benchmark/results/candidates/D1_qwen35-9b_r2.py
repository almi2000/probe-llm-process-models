def rhs(t, y, params):
    """
    Right-hand side of the PFR system of ODEs for scipy.integrate.solve_ivp.
    
    Assumptions:
    - Isothermal conditions (temperature effects neglected)
    - Constant interstitial velocity u (incompressible flow)
    - First-order irreversible reaction A -> B with rate k*C_A
    - Backward/upwind finite difference for convection term dC/dz
    - Inlet concentration used as ghost cell value at node 0 boundary
    
    Parameters:
        t: float, current time (unused in isothermal case)
        y: array-like of shape (2N,), state vector [C_A[0..N-1], C_B[0..N-1]]
        params: dict with keys u, L, k, CAin, CBin (SI units)
    
    Returns:
        dydt: array of shape (2N,), time derivatives dC/dt at all nodes
    """
    import numpy as np
    
    N = 20  # Number of spatial nodes
    dz = params['L'] / N  # Cell spacing
    
    # Extract parameters
    u = params['u']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    # Split state vector into C_A and C_B components
    CA = y[:N]  # C_A at nodes 0..N-1
    CB = y[N:]  # C_B at nodes 0..N-1
    
    # Initialize derivative arrays
    dCA_dt = np.zeros(N)
    dCB_dt = np.zeros(N)
    
    # Compute derivatives for each node using upwind finite difference
    for i in range(N):
        # Upwind difference: use inlet value for ghost cell at i=0 boundary
        if i == 0:
            CA_upwind = CAin
            CB_upwind = CBin
        else:
            CA_upwind = CA[i-1]
            CB_upwind = CB[i-1]
        
        # Convective term (backward/upwind finite difference) dC/dz ≈ (C_i - C_{i-1})/dz
        dCA_dz = (CA[i] - CA_upwind) / dz
        dCB_dz = (CB[i] - CB_upwind) / dz
        
        # Reaction terms: A -> B with rate k*CA
        # dC_A/dt = -u*dC_A/dz - k*C_A
        dCA_dt[i] = -u * dCA_dz - k * CA[i]
        # dC_B/dt = -u*dC_B/dz + k*C_A
        dCB_dt[i] = -u * dCB_dz + k * CA[i]
    
    # Return derivatives in the correct order: [dCA/dt at all nodes, dCB/dt at all nodes]
    return np.concatenate([dCA_dt, dCB_dt])