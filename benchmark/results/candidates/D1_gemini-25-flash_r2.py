import numpy as np

def rhs(t, y, params):
    # N is the number of spatial nodes, fixed as per problem statement.
    N = 20
    
    # Read parameters from the params dictionary.
    u = params['u']       # Interstitial velocity (m/s)
    L = params['L']       # Reactor length (m)
    k = params['k']       # Reaction rate constant (1/s)
    CAin = params['CAin'] # Inlet concentration of A (mol/m^3)
    CBin = params['CBin'] # Inlet concentration of B (mol/m^3)
    
    # Calculate spatial step size.
    dz = L / N
    
    # Initialize the array for time derivatives.
    # dydt will have the same structure as y: [dCA/dt_nodes, dCB/dt_nodes]
    dydt = np.zeros_like(y)
    
    # Extract current concentrations for A and B from the state vector y.
    # C_A values are y[0] to y[N-1]
    # C_B values are y[N] to y[2*N-1]
    C_A = y[0:N]
    C_B = y[N:2*N]
    
    # --- Assumptions made for this model: ---
    # 1. Isothermal conditions: Reaction rate constant 'k' is constant and not a function of temperature. (Explicitly stated in problem)
    # 2. Constant density: Interstitial velocity 'u' is constant along the reactor, implying constant density.
    # 3. Plug flow: No radial gradients, perfect radial mixing, and no axial dispersion.
    # 4. Irreversible reaction: A -> B, no reverse reaction. (Explicitly stated in problem)
    # 5. First-order upwind scheme: As specified by the problem, for convective terms.
    # 6. Cell-centered nodes: Concentrations C_i represent the concentration at the center of cell i.
    
    # --- Calculate time derivatives for Species A (dC_A/dt) ---
    for i in range(N):
        # Determine the upwind neighbor concentration for C_A.
        # For the first node (i=0), the upwind neighbor is the inlet concentration CAin.
        # For subsequent nodes (i>0), the upwind neighbor is the concentration at the previous node (i-1).
        if i == 0:
            C_A_upwind = CAin
        else:
            C_A_upwind = C_A[i-1]
        
        # Governing equation for A: dC_A/dt = -u * dC_A/dz - k * C_A
        # dC_A/dz is approximated by (C_A[i] - C_A_upwind) / dz using first-order upwind.
        dydt[i] = -u * (C_A[i] - C_A_upwind) / dz - k * C_A[i]
        
    # --- Calculate time derivatives for Species B (dC_B/dt) ---
    for i in range(N):
        # Determine the upwind neighbor concentration for C_B.
        # Similar to C_A, for the first node (i=0), the upwind neighbor is the inlet concentration CBin.
        # For subsequent nodes (i>0), the upwind neighbor is the concentration at the previous node (i-1).
        if i == 0:
            C_B_upwind = CBin
        else:
            C_B_upwind = C_B[i-1]
            
        # Governing equation for B: dC_B/dt = -u * dC_B/dz + k * C_A
        # dC_B/dz is approximated by (C_B[i] - C_B_upwind) / dz using first-order upwind.
        # The +k*C_A term represents production of B from A.
        dydt[N+i] = -u * (C_B[i] - C_B_upwind) / dz + k * C_A[i]
        
    return dydt