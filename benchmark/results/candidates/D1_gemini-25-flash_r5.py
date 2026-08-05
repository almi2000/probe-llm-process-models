import numpy as np

def rhs(t, y, params):
    """
    Calculates the time derivatives for a discretized plug-flow reactor (PFR) model.

    The model describes an isothermal liquid-phase reaction A -> B in a PFR
    with first-order kinetics. Spatial discretization uses N cell-centered nodes
    and a first-order upwind finite difference scheme for convection.

    Args:
        t (float): Current time (s). (Not used in this time-invariant RHS, but required by solve_ivp).
        y (np.ndarray): State vector of concentrations [C_A_0...C_A_N-1, C_B_0...C_B_N-1] (mol/m^3).
        params (dict): Dictionary of model parameters:
            - 'u': Interstitial velocity (m/s)
            - 'L': Reactor length (m)
            - 'k': Reaction rate constant (1/s)
            - 'CAin': Inlet concentration of A (mol/m^3)
            - 'CBin': Inlet concentration of B (mol/m^3)

    Returns:
        np.ndarray: Array of time derivatives [dC_A_0/dt...dC_A_N-1/dt, dC_B_0/dt...dC_B_N-1/dt] (mol/(m^3*s)).
    """
    # Parameters
    u = params['u']
    L = params['L']
    k = params['k']
    CAin = params['CAin']
    CBin = params['CBin']

    # Determine number of nodes from the length of the state vector
    # Assumption: N is the number of spatial nodes for *each* species.
    # The problem statement specifies N=20, so len(y) should be 40.
    N = len(y) // 2
    
    # Spatial discretization
    dz = L / N

    # Split the state vector into C_A and C_B concentrations
    C_A = y[0:N]
    C_B = y[N:2*N]

    # Prepare extended concentration arrays for upwind differencing.
    # The inlet boundary conditions (CAin, CBin) act as the upwind neighbor
    # for the first node (index 0).
    # C_X_extended[0] corresponds to C_X[-1] (inlet), C_X_extended[1] corresponds to C_X[0], etc.
    C_A_extended = np.concatenate(([CAin], C_A))
    C_B_extended = np.concatenate(([CBin], C_B))

    # Calculate time derivatives for C_A
    # dC_A/dt = -u * dC_A/dz - k*C_A
    # Using first-order upwind (backward) difference: dC_A/dz approx (C_A[i] - C_A[i-1])/dz
    # In the extended array: C_A[i] is C_A_extended[i+1], C_A[i-1] is C_A_extended[i]
    dC_A_dt = -u * (C_A_extended[1:] - C_A_extended[:-1]) / dz - k * C_A

    # Calculate time derivatives for C_B
    # dC_B/dt = -u * dC_B/dz + k*C_A
    # Using first-order upwind (backward) difference: dC_B/dz approx (C_B[i] - C_B[i-1])/dz
    # In the extended array: C_B[i] is C_B_extended[i+1], C_B[i-1] is C_B_extended[i]
    dC_B_dt = -u * (C_B_extended[1:] - C_B_extended[:-1]) / dz + k * C_A

    # Combine the derivatives into a single vector in the specified order
    dydt = np.concatenate((dC_A_dt, dC_B_dt))

    return dydt