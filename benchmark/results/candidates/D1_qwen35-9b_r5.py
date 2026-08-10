def rhs(t, y, params):
    """
    RHS function for PFR convection-reaction equations.
    
    Assumptions:
    - Isothermal conditions (T constant)
    - Constant density and velocity (u constant)
    - First-order irreversible reaction A -> B
    - Upwind spatial discretization with N=20 cell-centered nodes
    - dz = L/N
    - State vector y[0:N] = C_A at nodes 0..N-1, y[N:2N] = C_B at nodes 0..N-1
    """
    import numpy as np
    
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']
    
    N = 20
    dz = L / N
    
    # Extract concentration arrays from state vector
    CA = y[:N]
    CB = y[N:]
    
    derivatives = np.zeros(2 * N)
    
    for i in range(N):
        # Upwind difference for dC/dz at node i (backward/first-order upwind)
        if i == 0:
            # Inlet boundary condition for upwind neighbor of node 0
            C_upwind_A = CAin
            C_upwind_B = CBin
        else:
            C_upwind_A = CA[i - 1]
            C_upwind_B = CB[i - 1]
        
        # First-order upwind finite difference: (C_i - C_{i-1})/dz
        dCA_dz = (CA[i] - C_upwind_A) / dz
        dCB_dz = (CB[i] - C_upwind_B) / dz
        
        # Reaction terms from PDEs:
        # dC_A/dt = -u*dC_A/dz - k*C_A
        # dC_B/dt = -u*dC_B/dz + k*C_A
        dCA_dt = -u * dCA_dz - k * CA[i]
        dCB_dt = -u * dCB_dz + k * CA[i]
        
        derivatives[i] = dCA_dt
        derivatives[N + i] = dCB_dt
    
    return derivatives