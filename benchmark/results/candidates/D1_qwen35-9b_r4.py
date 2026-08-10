def rhs(t, y, params):
    """
    RHS function for PFR convection-reaction system (A -> B first-order irreversible).
    
    State vector y = [C_A[0], ..., C_A[N-1], C_B[0], ..., C_B[N-1]] (all mol/m^3)
    
    Assumptions:
    - Isothermal conditions (T constant, k constant)
    - Constant density and interstitial velocity u (incompressible liquid)
    - First-order irreversible reaction A -> B with rate = k*C_A
    - Backward upwind finite difference for convective term dC/dz
    - Boundary condition: C[-1] = CAin/CBin at node 0 for upwind neighbor
    """
    import numpy as np
    
    u = params['u']      # interstitial velocity (m/s)
    L = params['L']      # reactor length (m)
    k = params['k']      # reaction rate constant (1/s)
    CAin = params['CAin']  # inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # inlet concentration of B (mol/m^3)
    
    N = 20  # number of spatial nodes
    dz = L / N  # cell spacing (m)
    
    # Split state vector: first N elements are C_A, next N are C_B
    CA = y[:N]      # C_A concentrations at nodes 0..N-1
    CB = y[N:]      # C_B concentrations at nodes 0..N-1
    
    # Initialize derivative arrays
    dCA_dt = np.zeros(N)
    dCB_dt = np.zeros(N)
    
    # Compute derivatives for each node i = 0 to N-1
    for i in range(N):
        # Upwind neighbor concentration (backward difference)
        if i == 0:
            CA_upwind = CAin
            CB_upwind = CBin
        else:
            CA_upwind = CA[i-1]
            CB_upwind = CB[i-1]
        
        # Convective term: -u * dC/dz = -u * (C_i - C_{i-1})/dz
        conv_A = -u * (CA[i] - CA_upwind) / dz
        conv_B = -u * (CB[i] - CB_upwind) / dz
        
        # Reaction term: A -> B, rate = k*C_A
        reaction_A = -k * CA[i]  # consumption of A
        reaction_B = +k * CA[i]  # production of B
        
        dCA_dt[i] = conv_A + reaction_A
        dCB_dt[i] = conv_B + reaction_B
    
    # Combine into single output vector [dC_A/dt..., dC_B/dt...]
    return np.concatenate([dCA_dt, dCB_dt])