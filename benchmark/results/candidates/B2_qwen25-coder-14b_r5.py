def rhs(t, y, params):
    """
    Right-hand side of the ODE system for the semi-batch reactor.

    Parameters:
    t (float): Time.
    y (list): State vector [C_A, C_B, V].
    params (dict): Dictionary with parameters {'Fin', 'k', 'CAin', 'CBin'}.

    Returns:
    list: Time derivatives [dC_A/dt, dC_B/dt, dV/dt].
    """
    # Unpack state vector
    C_A, C_B, V = y
    
    # Unpack parameters
    Fin = params['Fin']  # Inlet volumetric flow rate (m^3/s)
    k = params['k']      # Rate constant (1/s)
    CAin = params['CAin']  # Inlet concentration of A (mol/m^3)
    CBin = params['CBin']  # Inlet concentration of B (mol/m^3)

    # Assumptions:
    # - The reactor is perfectly mixed and isothermal.
    # - No outflow, only inflow.
    # - Liquid density is constant.

    # Time derivatives
    dC_A_dt = Fin * CAin / V - k * C_A  # Mass balance for A
    dC_B_dt = Fin * CBin / V + k * C_A   # Mass balance for B
    dV_dt = Fin                         # Volume increase due to inflow

    return [dC_A_dt, dC_B_dt, dV_dt]