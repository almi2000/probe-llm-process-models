import numpy as np

def rhs(t, y, params):
    """
    Calculates the time derivatives for a discretized plug-flow reactor (PFR) model.

    Assumptions:
    1.  The reactor is isothermal, and the liquid phase has constant density and velocity.
    2.  The reaction A -> B is irreversible and first-order with respect to A.
    3.  Spatial discretization uses N=20 cell-centered nodes.
    4.  Convective terms are discretized using a first-order upwind (backward) finite difference.
    5.  The inlet concentrations (CAin, CBin) serve as the upwind neighbors for the first node (node 0).
    6.  The state vector `y` is ordered as [C_A_0, ..., C_A_N-1, C_B_0, ..., C_B_N-1].
        Therefore, the length of `y` is 2*N.
    """
    # Extract parameters from the params dictionary
    u = params['u']    # Interstitial velocity (m/s)
    L = params['L']    # Reactor length (m)
    k = params['k']    # Reaction rate constant (1/s)
    CAin = params['CAin'] # Inlet concentration of A (mol/m^3)
    CBin = params['CBin'] # Inlet concentration of B (mol/m^3)

    # Number of spatial nodes as specified in the problem statement
    N = 20

    # Calculate the spatial step size
    dz = L / N

    # Initialize the array for time derivatives
    dydt = np.zeros_like(y)

    # Separate the concentration arrays for species A and B from the state vector y
    # C_A values are in the first N elements of y
    C_A = y[0:N]
    # C_B values are in the next N elements of y
    C_B = y[N:2*N]

    # Loop through each spatial node to calculate the time derivatives
    for i in range(N):
        # Determine the upwind neighbor concentration for the current node i
        # For the first node (i=0), the upwind neighbor is the inlet concentration.
        # For subsequent nodes (i>0), the upwind neighbor is the concentration at the previous node (i-1).
        if i == 0:
            C_A_upwind = CAin
            C_B_upwind = CBin
        else:
            C_A_upwind = C_A[i-1]
            C_B_upwind = C_B[i-1]

        # Calculate dC_A/dt for node i
        # Governing equation: dC_A/dt = -u * dC_A/dz - k * C_A
        # Using first-order upwind (backward) finite difference for dC_A/dz: (C_A[i] - C_A_upwind) / dz
        dydt[i] = -u * (C_A[i] - C_A_upwind) / dz - k * C_A[i]

        # Calculate dC_B/dt for node i
        # Governing equation: dC_B/dt = -u * dC_B/dz + k * C_A
        # Using first-order upwind (backward) finite difference for dC_B/dz: (C_B[i] - C_B_upwind) / dz
        dydt[N+i] = -u * (C_B[i] - C_B_upwind) / dz + k * C_A[i]

    return dydt