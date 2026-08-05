import numpy as np

def rhs(t, y, params):
    """
    Calculates the time derivatives for a discretized plug-flow reactor (PFR)
    with an irreversible first-order reaction A -> B.

    Assumptions:
    1. The reactor is isothermal.
    2. Liquid density and velocity are constant (incompressible flow).
    3. Plug flow conditions (no radial gradients, no axial dispersion).
    4. Spatial discretization uses N=20 cell-centered nodes.
    5. Convective term is approximated by a first-order upwind (backward) finite difference.
    6. Inlet concentrations are used as the upwind neighbor for the first node (i=0).

    Args:
        t (float): Current time (s).
        y (np.ndarray): State vector of concentrations [C_A_0..C_A_N-1, C_B_0..C_B_N-1] (mol/m^3).
        params (dict): Dictionary of parameters with keys:
                       'u': interstitial velocity (m/s)
                       'L': reactor length (m)
                       'k': reaction rate constant (1/s)
                       'CAin': inlet concentration of A (mol/m^3)
                       'CBin': inlet concentration of B (mol/m^3)

    Returns:
        np.ndarray: Array of time derivatives [dC_A_0/dt..dC_A_N-1/dt, dC_B_0/dt..dC_B_N-1/dt] (mol/(m^3*s)).
    """
    # Unpack parameters
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Discretization parameters
    N = 20  # Number of spatial nodes
    dz = L / N  # Spatial step size (m)

    # Split the state vector y into C_A and C_B concentrations
    # y = [C_A_0, ..., C_A_{N-1}, C_B_0, ..., C_B_{N-1}]
    C_A = y[0:N]
    C_B = y[N:2*N]

    # Initialize the array for time derivatives
    dydt = np.zeros(2 * N)
    dC_A_dt = dydt[0:N]  # Slice for C_A derivatives
    dC_B_dt = dydt[N:2*N]  # Slice for C_B derivatives

    # Loop through each spatial node to calculate the derivatives
    for i in range(N):
        # Determine the upwind neighbor concentration for C_A
        # For the first node (i=0), the upwind neighbor is the inlet concentration.
        # For subsequent nodes (i>0), the upwind neighbor is the concentration at the previous node (i-1).
        if i == 0:
            C_A_upwind = CAin
            C_B_upwind = CBin
        else:
            C_A_upwind = C_A[i-1]
            C_B_upwind = C_B[i-1]

        # Discretized equation for dC_A/dt:
        # dC_A/dt = -u * dC_A/dz - k*C_A
        # Using first-order upwind (backward) difference for dC_A/dz: (C_A[i] - C_A_upwind) / dz
        dC_A_dt[i] = -u * (C_A[i] - C_A_upwind) / dz - k * C_A[i]

        # Discretized equation for dC_B/dt:
        # dC_B/dt = -u * dC_B/dz + k*C_A
        # Using first-order upwind (backward) difference for dC_B/dz: (C_B[i] - C_B_upwind) / dz
        # The reaction term uses the local concentration of A, C_A[i].
        dC_B_dt[i] = -u * (C_B[i] - C_B_upwind) / dz + k * C_A[i]

    return dydt