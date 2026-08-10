def rhs(t, y, params):
    """
    Right-hand side function for PFR discretized in space using first-order upwind scheme.
    
    Assumptions:
    - Isothermal liquid phase at constant interstitial velocity u
    - Irreversible first-order reaction A -> B with rate k*C_A
    - First-order upwind (backward) finite difference for convective term dC/dz
    - Inlet boundary conditions C_A[-1]=CAin, C_B[-1]=CBin applied at node 0
    - Cell-centered nodes with spacing dz = L/N
    
    Parameters:
        t: time (unused but required by solve_ivp interface)
        y: state vector [C_A[0],...,C_A[N-1], C_B[0],...,C_B[N-1]] (mol/m^3)
        params: dict with keys u, L, k, CAin, CBin (SI units)
    
    Returns:
        dydt: array of 2N derivatives [dC_A/dt for nodes 0..N-1, dC_B/dt for nodes 0..N-1]
    """
    import numpy as np
    
    N = 20
    L = params['L']
    u = params['u']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    dz = L / N
    
    # Extract C_A and C_B from state vector y (first N are C_A, next N are C_B)
    CA = y[:N]
    CB = y[N:]
    
    # Initialize derivative array
    dydt = np.zeros(2 * N)
    
    # Compute derivatives for each node using upwind scheme
    for i in range(N):
        # Upwind neighbor concentration (use inlet at boundary node 0)
        CA_upwind = CA[i - 1] if i > 0 else CAin
        CB_upwind = CB[i - 1] if i > 0 else CBin
        
        # First-order upwind finite difference: dC/dz ≈ (C_i - C_{i-1})/dz
        dCA_dz = (CA[i] - CA_upwind) / dz
        dCB_dz = (CB[i] - CB_upwind) / dz
        
        # Governing equations: dC_A/dt = -u*dC_A/dz - k*C_A, dC_B/dt = -u*dC_B/dz + k*C_A
        dCA_dt = -u * dCA_dz - k * CA[i]
        dCB_dt = -u * dCB_dz + k * CA[i]
        
        # Store derivatives in correct positions in dydt
        dydt[i] = dCA_dt
        dydt[N + i] = dCB_dt
    
    return dydt