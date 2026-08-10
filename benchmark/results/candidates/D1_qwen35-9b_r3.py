def rhs(t, y, params):
    """
    Right-hand side function for PFR ODE system.
    
    State vector y = [CA[0], CA[1], ..., CA[N-1], CB[0], CB[1], ..., CB[N-1]]
    
    Assumptions:
    - N = 20 fixed number of spatial nodes (cell-centered discretization)
    - First-order upwind/backward difference for convection at all nodes
    - Inlet values used as ghost cell values for node 0 boundary condition
    - Isothermal, constant density, constant velocity flow
    - No axial dispersion/diffusion terms included
    """
    import math
    
    N = 20  # Fixed number of spatial nodes
    u = params['u']       # Interstitial velocity (m/s)
    L = params['L']       # Reactor length (m)
    k = params['k']       # First-order rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)
    
    dz = L / N  # Cell spacing
    
    # Extract concentrations from state vector
    CA = y[:N]      # First N elements: CA at nodes 0..N-1
    CB = y[N:]      # Next N elements: CB at nodes 0..N-1
    
    # Initialize derivative arrays
    dCA_dt = np.zeros(N)
    dCB_dt = np.zeros(N)
    
    for i in range(N):
        # Upwind finite difference for convective term
        if i == 0:
            CA_upwind = CAin
            CB_upwind = CBin
        else:
            CA_upwind = CA[i-1]
            CB_upwind = CB[i-1]
        
        # Convective-diffusive terms (upwind first-order)
        conv_CA = -u * (CA[i] - CA_upwind) / dz
        conv_CB = -u * (CB[i] - CB_upwind) / dz
        
        # Reaction terms: A -> B with rate k*CA
        react_A = -k * CA[i]   # Consumption of A
        react_B = +k * CA[i]   # Production of B
        
        dCA_dt[i] = conv_CA + react_A
        dCB_dt[i] = conv_CB + react_B
    
    return np.concatenate([dCA_dt, dCB_dt])